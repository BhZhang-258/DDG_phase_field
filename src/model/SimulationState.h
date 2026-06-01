#ifndef SIMULATIONSTATE_H
#define SIMULATIONSTATE_H

#include <array>
#include <map>
#include <string>
#include <vector>

struct SimulationMetrics {
	double maxElementPhi = 0.0;
	int failedElementCount = 0;
	int displacementIterations = 0;
	int phaseFieldIterations = 0;
};

struct SimulationState {
	std::string caseId;
	std::string schemaVersion = "1.0";
	int step = 0;
	double time = 0.0;
	std::string status;
	std::vector<std::array<double, 2>> nodes;
	std::vector<std::array<int, 3>> triangles;
	std::vector<double> phi;
	std::vector<bool> failedElements;
	std::map<std::string, std::array<double, 2>> reactionForce;
	SimulationMetrics metrics;
};

#endif
