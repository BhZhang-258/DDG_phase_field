#include "SimulationController.h"
#include "SimulationStateJson.h"

SimulationController::SimulationController(const SimulationConfig &config, const std::filesystem::path &outputDirectory)
	: simulation(config), output(outputDirectory, config.snapshotFrequency)
{
}

void SimulationController::initialize()
{
	simulation.setPlateStepper();
	refreshCurrentState(true);
}

void SimulationController::advanceOneStep()
{
	if (!isRunning()) return;
	simulation.updateTimeStep();
	refreshCurrentState(false);
}

void SimulationController::runSteps(int requestedSteps)
{
	int executedSteps = 0;
	while (isRunning() && (requestedSteps < 0 || executedSteps < requestedSteps)) {
		advanceOneStep();
		executedSteps++;
	}
}

bool SimulationController::isRunning() const
{
	return simulation.simulationRunning() > 0;
}

const std::string &SimulationController::currentStateJson() const
{
	return frontendState;
}

void SimulationController::refreshCurrentState(bool initialState)
{
	frontendState = SimulationStateJson::serialize(simulation.currentState());
	if (initialState) {
		output.writeInitialState(frontendState);
	} else {
		output.writeStep(simulation.currentStep(), simulation.completed(), frontendState);
	}
}
