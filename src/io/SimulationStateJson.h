#ifndef SIMULATIONSTATEJSON_H
#define SIMULATIONSTATEJSON_H

#include "SimulationState.h"
#include <string>

class SimulationStateJson
{
public:
	static std::string serialize(const SimulationState &state);
};

#endif
