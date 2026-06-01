#ifndef SIMULATIONCONFIG_H
#define SIMULATIONCONFIG_H

#include "eigenIncludes.h"
#include <string>
#include <vector>

struct DisplacementBoundaryCondition {
	std::string id;
	std::vector<int> nodeIds;
	std::vector<int> components;
	std::vector<double> values;
};

struct PhaseFieldBoundaryCondition {
	std::string id;
	std::vector<int> nodeIds;
	double value;
};

struct LoadingStage {
	std::string id;
	std::string boundaryConditionId;
	int component;
	double rate;
	double startTime;
	double endTime;
};

struct SimulationConfig {
	std::string caseId;
	std::vector<Vector2d> nodes;
	std::vector<Vector3i> triangles;

	double youngModulus;
	double poissonRatio;
	double density;
	double thickness;
	double fractureToughness;
	double lengthScale;
	double residualStiffness;
	double failureFadeStart;
	double failureFadeEnd;

	double deltaTime;
	double totalTime;
	int maxIterations;
	double relativeTolerance;
	double forceTolerance;
	double displacementViscosity;
	double phaseFieldViscosity;
	Vector3d gravity;
	int snapshotFrequency;

	std::vector<double> initialPhi;
	std::vector<DisplacementBoundaryCondition> displacementBoundaryConditions;
	std::vector<PhaseFieldBoundaryCondition> phaseFieldBoundaryConditions;
	std::vector<LoadingStage> loadingStages;
};

#endif
