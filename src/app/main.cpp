#include "SimulationInput.h"
#include "SimulationController.h"

#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

void usage(const char *program) {
	std::cerr << "Usage: " << program << " <simulation-input.json> [--steps N] [--output-dir path]\n";
}

std::string safeDirectoryName(const std::string &caseId) {
	std::string result;
	for (char c : caseId) {
		const bool safe = (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') ||
			(c >= '0' && c <= '9') || c == '-' || c == '_';
		result += safe ? c : '_';
	}
	return result;
}

}

int main(int argc, char *argv[])
{
	if (argc < 2) {
		usage(argv[0]);
		return 2;
	}

	try {
		int requestedSteps = -1;
		std::filesystem::path outputDirectory;
		for (int i = 2; i < argc; i++) {
			const std::string argument = argv[i];
			if (argument == "--steps" && i + 1 < argc) {
				requestedSteps = std::stoi(argv[++i]);
				if (requestedSteps < 0) throw std::runtime_error("--steps must not be negative");
			} else if (argument == "--output-dir" && i + 1 < argc) {
				outputDirectory = argv[++i];
			} else {
				throw std::runtime_error("unknown or incomplete argument '" + argument + "'");
			}
		}

		const SimulationConfig config = SimulationInput::load(argv[1]);
		if (outputDirectory.empty()) outputDirectory = std::filesystem::path("outputs") / safeDirectoryName(config.caseId);
		SimulationController controller(config, outputDirectory);
		controller.initialize();
		controller.runSteps(requestedSteps);

		return 0;
	} catch (const std::exception &error) {
		std::cerr << "Error: " << error.what() << "\n";
		return 1;
	}
}
