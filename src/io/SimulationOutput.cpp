#include "SimulationOutput.h"

#include <fstream>
#include <stdexcept>

SimulationOutput::SimulationOutput(const std::filesystem::path &directory, int snapshotFrequency)
	: directory(directory), snapshotFrequency(snapshotFrequency)
{
	std::filesystem::create_directories(directory / "snapshots");
}

void SimulationOutput::writeInitialState(const std::string &state)
{
	writeFile(directory / "current-state.json", state);
	writeFile(directory / "snapshots" / "step_0.json", state);
}

void SimulationOutput::writeStep(int step, bool completed, const std::string &state)
{
	writeFile(directory / "current-state.json", state);
	if (completed || step % snapshotFrequency == 0) {
		writeFile(directory / "snapshots" / ("step_" + std::to_string(step) + ".json"), state);
	}
}

void SimulationOutput::writeFile(const std::filesystem::path &filename, const std::string &state)
{
	const std::filesystem::path temporary = filename.string() + ".tmp";
	{
		std::ofstream output(temporary);
		if (!output) throw std::runtime_error("cannot open output file '" + temporary.string() + "'");
		output << state;
		if (!output) throw std::runtime_error("cannot write output file '" + temporary.string() + "'");
	}
	std::filesystem::rename(temporary, filename);
}
