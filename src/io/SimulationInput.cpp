#include "SimulationInput.h"
#include "nlohmann/json.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <set>
#include <stdexcept>

using json = nlohmann::json;

namespace {

void require(bool condition, const std::string &message) {
	if (!condition) throw std::runtime_error(message);
}

const json &required(const json &value, const std::string &key) {
	if (!value.is_object() || !value.contains(key)) throw std::runtime_error("missing required field '" + key + "'");
	return value.at(key);
}

void rejectUnknownKeys(const json &value, std::initializer_list<const char *> allowed, const std::string &field) {
	require(value.is_object(), "field '" + field + "' must be an object");
	std::set<std::string> keys;
	for (const char *key : allowed) keys.insert(key);
	for (const auto &[key, unused] : value.items()) {
		require(keys.count(key) == 1, "field '" + field + "' contains unsupported property '" + key + "'");
	}
}

double number(const json &value, const std::string &field) {
	require(value.is_number(), "field '" + field + "' must be a number");
	const double result = value.get<double>();
	require(std::isfinite(result), "field '" + field + "' must be finite");
	return result;
}

int integer(const json &value, const std::string &field) {
	require(value.is_number_integer(), "field '" + field + "' must be an integer");
	return value.get<int>();
}

std::string jsonString(const json &value, const std::string &field) {
	require(value.is_string(), "field '" + field + "' must be a string");
	return value.get<std::string>();
}

int component(const json &value, const std::string &field) {
	const std::string name = jsonString(value, field);
	if (name == "x") return 0;
	if (name == "y") return 1;
	throw std::runtime_error("field '" + field + "' must be 'x' or 'y'");
}

std::vector<int> nodeIds(const json &value, int nodeCount, const std::string &field) {
	require(value.is_array() && !value.empty(), "field '" + field + "' must be a non-empty array");
	std::vector<int> result;
	std::set<int> unique;
	for (const json &entry : value) {
		const int id = integer(entry, field);
		require(id >= 0 && id < nodeCount, "field '" + field + "' references unknown node " + std::to_string(id));
		require(unique.insert(id).second, "field '" + field + "' contains duplicate node " + std::to_string(id));
		result.push_back(id);
	}
	return result;
}

}

SimulationConfig SimulationInput::load(const std::string &filename) {
	std::ifstream stream(filename);
	if (!stream) throw std::runtime_error("cannot open simulation input '" + filename + "'");

	json root;
	try {
		stream >> root;
	} catch (const json::exception &error) {
		throw std::runtime_error("invalid JSON in '" + filename + "': " + std::string(error.what()));
	}

	rejectUnknownKeys(root, {"schema_version", "case_id", "units", "mesh", "material", "solver", "initial_conditions", "boundary_conditions", "loading", "output"}, "root");
	SimulationConfig result;
	require(jsonString(required(root, "schema_version"), "schema_version") == "1.0", "unsupported schema_version");
	require(jsonString(required(root, "units"), "units") == "SI", "unsupported units");
	result.caseId = jsonString(required(root, "case_id"), "case_id");
	require(!result.caseId.empty(), "field 'case_id' must not be empty");

	const json &mesh = required(root, "mesh");
	rejectUnknownKeys(mesh, {"nodes", "triangles"}, "mesh");
	require(required(mesh, "nodes").is_array(), "field 'mesh.nodes' must be an array");
	for (const json &node : required(mesh, "nodes")) {
		require(node.is_array() && node.size() == 2, "each mesh node must contain exactly two coordinates");
		result.nodes.push_back(Vector2d(number(node[0], "mesh.nodes[][0]"), number(node[1], "mesh.nodes[][1]")));
	}
	require(result.nodes.size() >= 3, "mesh must contain at least three nodes");
	require(required(mesh, "triangles").is_array(), "field 'mesh.triangles' must be an array");
	for (const json &ids : required(mesh, "triangles")) {
		require(ids.is_array() && ids.size() == 3, "each triangle must contain exactly three node ids");
		Vector3i triangle(integer(ids[0], "mesh.triangles[][0]"), integer(ids[1], "mesh.triangles[][1]"), integer(ids[2], "mesh.triangles[][2]"));
		for (int id : triangle) require(id >= 0 && id < static_cast<int>(result.nodes.size()), "triangle references unknown node");
		require(triangle[0] != triangle[1] && triangle[1] != triangle[2] && triangle[0] != triangle[2], "triangle contains repeated node ids");
		const Vector2d a = result.nodes[triangle[1]] - result.nodes[triangle[0]];
		const Vector2d b = result.nodes[triangle[2]] - result.nodes[triangle[0]];
		require(a.x() * b.y() - a.y() * b.x() > 1e-14, "triangles must be non-degenerate and counter-clockwise");
		result.triangles.push_back(triangle);
	}
	require(!result.triangles.empty(), "mesh must contain at least one triangle");

	const json &material = required(root, "material");
	rejectUnknownKeys(material, {"young_modulus", "poisson_ratio", "density", "thickness", "fracture_toughness", "length_scale", "residual_stiffness", "failure_fade_start", "failure_fade_end"}, "material");
	result.youngModulus = number(required(material, "young_modulus"), "material.young_modulus");
	result.poissonRatio = number(required(material, "poisson_ratio"), "material.poisson_ratio");
	result.density = number(required(material, "density"), "material.density");
	result.thickness = number(required(material, "thickness"), "material.thickness");
	result.fractureToughness = number(required(material, "fracture_toughness"), "material.fracture_toughness");
	result.lengthScale = number(required(material, "length_scale"), "material.length_scale");
	result.residualStiffness = number(required(material, "residual_stiffness"), "material.residual_stiffness");
	result.failureFadeStart = number(required(material, "failure_fade_start"), "material.failure_fade_start");
	result.failureFadeEnd = number(required(material, "failure_fade_end"), "material.failure_fade_end");
	require(result.youngModulus > 0 && result.density >= 0 && result.thickness > 0 && result.fractureToughness > 0 && result.lengthScale > 0, "material parameters are outside supported ranges");
	require(result.poissonRatio >= -1 && result.poissonRatio < 0.5, "material.poisson_ratio is outside supported range");
	require(result.residualStiffness >= 0 && result.failureFadeStart >= 0 && result.failureFadeStart <= 1 && result.failureFadeEnd >= 0 && result.failureFadeEnd <= 1, "phase-field material parameters are outside supported ranges");

	const json &solver = required(root, "solver");
	rejectUnknownKeys(solver, {"analysis_type", "delta_time", "total_time", "max_iterations", "relative_tolerance", "force_tolerance", "displacement_viscosity", "phase_field_viscosity", "gravity"}, "solver");
	require(jsonString(required(solver, "analysis_type"), "solver.analysis_type") == "quasi_static", "unsupported solver.analysis_type");
	result.deltaTime = number(required(solver, "delta_time"), "solver.delta_time");
	result.totalTime = number(required(solver, "total_time"), "solver.total_time");
	result.maxIterations = integer(required(solver, "max_iterations"), "solver.max_iterations");
	result.relativeTolerance = number(required(solver, "relative_tolerance"), "solver.relative_tolerance");
	result.forceTolerance = number(required(solver, "force_tolerance"), "solver.force_tolerance");
	result.displacementViscosity = number(required(solver, "displacement_viscosity"), "solver.displacement_viscosity");
	result.phaseFieldViscosity = number(required(solver, "phase_field_viscosity"), "solver.phase_field_viscosity");
	const json &gravity = required(solver, "gravity");
	require(gravity.is_array() && gravity.size() == 3, "solver.gravity must contain exactly three values");
	result.gravity = Vector3d(number(gravity[0], "solver.gravity[0]"), number(gravity[1], "solver.gravity[1]"), number(gravity[2], "solver.gravity[2]"));
	require(result.deltaTime > 0 && result.totalTime > 0 && result.maxIterations >= 1 && result.relativeTolerance > 0 && result.forceTolerance > 0 && result.displacementViscosity >= 0 && result.phaseFieldViscosity >= 0, "solver parameters are outside supported ranges");

	const json &output = required(root, "output");
	rejectUnknownKeys(output, {"snapshot_frequency"}, "output");
	result.snapshotFrequency = integer(required(output, "snapshot_frequency"), "output.snapshot_frequency");
	require(result.snapshotFrequency >= 1, "output.snapshot_frequency must be positive");

	const json &initialConditions = required(root, "initial_conditions");
	rejectUnknownKeys(initialConditions, {"phi"}, "initial_conditions");
	const json &phi = required(initialConditions, "phi");
	rejectUnknownKeys(phi, {"default", "overrides"}, "initial_conditions.phi");
	result.initialPhi.assign(result.nodes.size(), number(required(phi, "default"), "initial_conditions.phi.default"));
	require(result.initialPhi[0] >= 0 && result.initialPhi[0] <= 1, "initial phase-field default value must be in [0, 1]");
	require(required(phi, "overrides").is_array(), "field 'initial_conditions.phi.overrides' must be an array");
	for (const json &entry : required(phi, "overrides")) {
		rejectUnknownKeys(entry, {"node_ids", "value"}, "initial_conditions.phi.overrides[]");
		const double value = number(required(entry, "value"), "initial_conditions.phi.overrides[].value");
		require(value >= 0 && value <= 1, "initial phase-field value must be in [0, 1]");
		for (int id : nodeIds(required(entry, "node_ids"), result.nodes.size(), "initial_conditions.phi.overrides[].node_ids")) result.initialPhi[id] = value;
	}

	const json &boundaryConditions = required(root, "boundary_conditions");
	rejectUnknownKeys(boundaryConditions, {"displacement", "phase_field"}, "boundary_conditions");
	std::set<std::string> displacementIds;
	require(required(boundaryConditions, "displacement").is_array(), "field 'boundary_conditions.displacement' must be an array");
	for (const json &entry : required(boundaryConditions, "displacement")) {
		rejectUnknownKeys(entry, {"id", "node_ids", "components", "value"}, "boundary_conditions.displacement[]");
		DisplacementBoundaryCondition bc;
		bc.id = jsonString(required(entry, "id"), "boundary_conditions.displacement[].id");
		require(!bc.id.empty() && displacementIds.insert(bc.id).second, "displacement boundary condition ids must be unique and non-empty");
		bc.nodeIds = nodeIds(required(entry, "node_ids"), result.nodes.size(), "boundary_conditions.displacement[].node_ids");
		require(required(entry, "components").is_array() && required(entry, "value").is_array(), "displacement boundary condition components and values must be arrays");
		for (const json &item : required(entry, "components")) bc.components.push_back(component(item, "boundary_conditions.displacement[].components[]"));
		for (const json &item : required(entry, "value")) bc.values.push_back(number(item, "boundary_conditions.displacement[].value[]"));
		require(!bc.components.empty() && bc.components.size() == bc.values.size(), "displacement boundary condition components and values must have matching non-zero lengths");
		require(std::set<int>(bc.components.begin(), bc.components.end()).size() == bc.components.size(), "displacement boundary condition components must be unique");
		result.displacementBoundaryConditions.push_back(bc);
	}
	require(required(boundaryConditions, "phase_field").is_array(), "field 'boundary_conditions.phase_field' must be an array");
	for (const json &entry : required(boundaryConditions, "phase_field")) {
		rejectUnknownKeys(entry, {"id", "node_ids", "value"}, "boundary_conditions.phase_field[]");
		PhaseFieldBoundaryCondition bc;
		bc.id = jsonString(required(entry, "id"), "boundary_conditions.phase_field[].id");
		bc.nodeIds = nodeIds(required(entry, "node_ids"), result.nodes.size(), "boundary_conditions.phase_field[].node_ids");
		bc.value = number(required(entry, "value"), "boundary_conditions.phase_field[].value");
		require(bc.value >= 0 && bc.value <= 1, "phase-field boundary condition value must be in [0, 1]");
		result.phaseFieldBoundaryConditions.push_back(bc);
	}

	require(required(root, "loading").is_array(), "field 'loading' must be an array");
	for (const json &entry : required(root, "loading")) {
		rejectUnknownKeys(entry, {"id", "type", "boundary_condition_id", "component", "rate", "start_time", "end_time"}, "loading[]");
		LoadingStage stage;
		stage.id = jsonString(required(entry, "id"), "loading[].id");
		require(!stage.id.empty(), "loading stage id must not be empty");
		require(jsonString(required(entry, "type"), "loading[].type") == "displacement_rate", "unsupported loading stage type");
		stage.boundaryConditionId = jsonString(required(entry, "boundary_condition_id"), "loading[].boundary_condition_id");
		require(displacementIds.count(stage.boundaryConditionId) == 1, "loading stage references unknown displacement boundary condition");
		stage.component = component(required(entry, "component"), "loading[].component");
		bool constrained = false;
		for (const DisplacementBoundaryCondition &bc : result.displacementBoundaryConditions) {
			if (bc.id == stage.boundaryConditionId) constrained = std::find(bc.components.begin(), bc.components.end(), stage.component) != bc.components.end();
		}
		require(constrained, "loading stage component is not constrained by its displacement boundary condition");
		stage.rate = number(required(entry, "rate"), "loading[].rate");
		stage.startTime = number(required(entry, "start_time"), "loading[].start_time");
		stage.endTime = number(required(entry, "end_time"), "loading[].end_time");
		require(stage.startTime >= 0 && stage.endTime > stage.startTime, "loading stage time range is invalid");
		result.loadingStages.push_back(stage);
	}
	return result;
}
