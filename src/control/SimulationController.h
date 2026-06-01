#ifndef SIMULATIONCONTROLLER_H
#define SIMULATIONCONTROLLER_H

#include "SimulationConfig.h"
#include "SimulationOutput.h"
#include "world.h"

#include <filesystem>
#include <string>

class SimulationController
{
public:
	SimulationController(const SimulationConfig &config, const std::filesystem::path &outputDirectory);

	void initialize();
	void advanceOneStep();
	void runSteps(int requestedSteps);

	bool isRunning() const;
	const std::string &currentStateJson() const;

private:
	world simulation;
	SimulationOutput output;
	std::string frontendState;

	void refreshCurrentState(bool initialState);
};

#endif
