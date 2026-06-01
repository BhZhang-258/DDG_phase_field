#include "SimulationStateJson.h"
#include "nlohmann/json.hpp"

using json = nlohmann::json;

std::string SimulationStateJson::serialize(const SimulationState &state)
{
	json value;
	value["case_id"] = state.caseId;
	value["schema_version"] = state.schemaVersion;
	value["step"] = state.step;
	value["time"] = state.time;
	value["status"] = state.status;
	value["nodes"] = state.nodes;
	value["triangles"] = state.triangles;
	value["phi"] = state.phi;
	value["failed_elements"] = state.failedElements;
	value["reaction_force"] = state.reactionForce;
	value["metrics"] = {
		{"max_element_phi", state.metrics.maxElementPhi},
		{"failed_element_count", state.metrics.failedElementCount},
		{"displacement_iterations", state.metrics.displacementIterations},
		{"phase_field_iterations", state.metrics.phaseFieldIterations}
	};
	return value.dump(2) + "\n";
}
