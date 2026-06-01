#ifndef SIMULATIONINPUT_H
#define SIMULATIONINPUT_H

#include "SimulationConfig.h"
#include <string>

class SimulationInput
{
public:
	static SimulationConfig load(const std::string &filename);
};

#endif
