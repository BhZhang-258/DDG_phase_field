#ifndef WORLD_H
#define WORLD_H

#include "eigenIncludes.h"

#include "SimulationConfig.h"
#include "SimulationState.h"

// include elastic Plate class
#include "elasticPlate.h"

// include time stepper
#include "timeStepper.h"

// include force
#include "inertialForce.h"
#include "externalGravityForce.h"
#include "elasticForce.h"
#include "dampingForce.h"
#include <memory>

class world
{
public:
	explicit world(const SimulationConfig &config);
	~world();
	
	void setPlateStepper();

	void updateTimeStep();
	SimulationState currentState() const;
	int currentStep() const;
	bool completed() const;

	int simulationRunning() const;

	int numPair();
	MatrixXd getScaledCoordinate(int i);

	double getPhi(int i);
	bool isElementFailed(int i);
		
private:

	// physical parameters
	SimulationConfig config;
	double deltaTime;
	double totalTime;
	double YoungM;
	double density;
	double thickness;
	double Possion;
	double stol;
	double forceTol;
	int maxIter;
	Vector3d gVector;
	double viscosity;
	double viscosityPhi;
	
	double Gc;
	double ell;
	double eta;
	double fadeStart;
	double fadeEnd;

	int Nstep;
	int timeStep;

	double characteristicForce;

	double currentTime;

	void updateFailedElements();
	int countFailedElements() const;
	double getMaxElementPhi();

	// Plate
	std::unique_ptr<elasticPlate> plate;

	// stepper
	std::unique_ptr<timeStepper> stepper_e;
	std::unique_ptr<timeStepper> stepper_phi;

	// force
	std::unique_ptr<inertialForce> m_inertialForce;
	std::unique_ptr<externalGravityForce> m_gravityForce;
	std::unique_ptr<elasticForce> m_elasticForce;
	std::unique_ptr<dampingForce> m_dampingForce;

	void applyBoundaryConditions();
	void applyLoading(double time);
	std::vector<double> reactionForce;
	double maxVal = 0.0;
	int displacementIterations = 0;
	int phaseFieldIterations = 0;
	bool converged = true;
};

#endif
