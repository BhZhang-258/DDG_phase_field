#ifndef SIMULATIONOUTPUT_H
#define SIMULATIONOUTPUT_H

#include <filesystem>
#include <string>

class SimulationOutput
{
public:
	SimulationOutput(const std::filesystem::path &directory, int snapshotFrequency);

	void writeInitialState(const std::string &state);
	void writeStep(int step, bool completed, const std::string &state);

private:
	std::filesystem::path directory;
	int snapshotFrequency;

	void writeFile(const std::filesystem::path &filename, const std::string &state);
};

#endif
