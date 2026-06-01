#include "world.h"
#include <algorithm>
#include <chrono>

world::world(const SimulationConfig &simulationConfig) : config(simulationConfig)
{
	deltaTime = config.deltaTime;
	totalTime = config.totalTime;
	YoungM = config.youngModulus;
	density = config.density;
	thickness = config.thickness;
	Possion = config.poissonRatio;
	stol = config.relativeTolerance;
	forceTol = config.forceTolerance;
	maxIter = config.maxIterations;
	gVector = config.gravity;
	viscosity = config.displacementViscosity;
	viscosityPhi = config.phaseFieldViscosity;
	Gc = config.fractureToughness;
	ell = config.lengthScale;
	eta = config.residualStiffness;
	fadeStart = config.failureFadeStart;
	fadeEnd = config.failureFadeEnd;
}

world::~world()
{
	;
}

void world::setPlateStepper()
{
	// Create the plate 
	plate = std::make_unique<elasticPlate>(YoungM, density, Possion, deltaTime, config.nodes, config.triangles, config.initialPhi);
	applyBoundaryConditions();

	plate->setup();
	plate->updateTimeStep();

	// set up stepper
	SolverConfig config_e;
	config_e.total_dof = plate->ndof_u;
	config_e.unconstrained_dof =  plate->uncons_u;
	config_e.fullToUncons = plate->fullToUnconsMap_u;
	config_e.isConstrained = plate->isConstrained_u;
	stepper_e = std::make_unique<timeStepper>(config_e);

	SolverConfig config_phi;
	config_phi.total_dof = plate->ndof_phi;
	config_phi.unconstrained_dof =  plate->uncons_phi;
	config_phi.fullToUncons = plate->fullToUnconsMap_phi;
	config_phi.isConstrained = plate->isConstrained_phi;
	stepper_phi = std::make_unique<timeStepper>(config_phi);

	// set up force
	// m_inertialForce = new inertialForce(*plate);
	// m_gravityForce = new externalGravityForce(*plate, gVector);
	m_elasticForce = std::make_unique<elasticForce>(*plate, Gc, ell, eta, fadeStart, fadeEnd);
	m_dampingForce = std::make_unique<dampingForce>(*plate, viscosity, viscosityPhi);
	

	// set up first jacobian
	// m_inertialForce->setFirstJacobian(*stepper_e);
	if (plate->uncons_u > 0)
	{
		m_elasticForce->setFirstJacobian(*stepper_e);
		m_dampingForce->setFirstJacobian(*stepper_e);
		stepper_e->finalizePattern();
		// set up pardiso
		stepper_e->first_time_PARDISO_setup();
	}

	if (plate->uncons_phi > 0)
	{
		m_elasticForce->setFirstJacobian_phi(*stepper_phi);
		m_dampingForce->setFirstJacobian_phi(*stepper_phi);
		stepper_phi->finalizePattern();
		stepper_phi->first_time_PARDISO_setup();
	}

	Nstep = totalTime / deltaTime;
	timeStep = 0;
	currentTime = 0.0;

	reactionForce.assign(config.displacementBoundaryConditions.size() * 2, 0.0);

	cerr << "Simulation initialized: nodes=" << plate->nv
		 << " elements=" << plate->ne
		 << " steps=" << Nstep
		 << " deltaTime=" << deltaTime
		 << " totalTime=" << totalTime << endl;
}

void world::applyBoundaryConditions()
{
	for (const DisplacementBoundaryCondition &bc : config.displacementBoundaryConditions) {
		for (int nodeId : bc.nodeIds) {
			for (size_t i = 0; i < bc.components.size(); i++) {
				const int component = bc.components[i];
				plate->setOneVertexBoundaryCondition(config.nodes[nodeId](component) + bc.values[i], nodeId, component);
			}
		}
	}
	for (const PhaseFieldBoundaryCondition &bc : config.phaseFieldBoundaryConditions) {
		for (int nodeId : bc.nodeIds) plate->setPhiBoundaryCondition(bc.value, nodeId);
	}
}

void world::applyLoading(double time)
{
	for (const LoadingStage &stage : config.loadingStages) {
		const double activeTime = std::max(0.0, std::min(time, stage.endTime) - stage.startTime);
		for (const DisplacementBoundaryCondition &bc : config.displacementBoundaryConditions) {
			if (bc.id != stage.boundaryConditionId) continue;
			for (int nodeId : bc.nodeIds) {
				double baseValue = 0.0;
				for (size_t i = 0; i < bc.components.size(); i++) {
					if (bc.components[i] == stage.component) baseValue = bc.values[i];
				}
				plate->setOneVertexBoundaryCondition(config.nodes[nodeId](stage.component) + baseValue + stage.rate * activeTime, nodeId, stage.component);
			}
		}
	}
}

void world::updateTimeStep()
{
	applyLoading(currentTime + deltaTime);
	converged = true;
	
	double normf = forceTol * 10.0;
	double normf0 = 0;
	
	bool solved = false;
	
	int iter = 0;
	int iter_phi = 0;


	const double armijo_c = 1e-4;
	const int    max_ls   = 4;
		
	while (solved == false)
	{
		plate->prepareForIteration();

		stepper_e->setZero();

		// m_inertialForce->computeFi(*stepper_e);
		m_elasticForce->computeFe(*stepper_e);
		// m_dampingForce->computeFd(*stepper_e); 
		normf = stepper_e->GlobalForceVec.norm();

		if (iter == 0) 
		{
			normf0 = normf;
		}
		
		if (normf <= forceTol)
		{
			solved = true;
		}
		else if(iter > 0 && normf <= normf0 * stol)
		{
			solved = true;
		}

		if (solved == false)
		{
			double R0 = normf;  // residual before step

			// m_inertialForce->computeJi(*stepper_e);
			m_elasticForce->computeJe(*stepper_e);
			// m_dampingForce->computeJd(*stepper_e);

			stepper_e->integrator(); // Solve equations of motion
			VectorXd direction = stepper_e->GlobalMotionVec;

			// --- Backtracking line search ---
			plate->backupState_u();
			double alpha = 1.0;
			bool ls_ok = false;
			for (int ls = 0; ls < max_ls; ls++)
			{
				plate->restoreState_u();
				plate->updateNewtonMethod(direction, alpha);

				stepper_e->setZero();
				// m_inertialForce->computeFi(*stepper_e);
				m_elasticForce->computeFe(*stepper_e);
				// m_dampingForce->computeFd(*stepper_e);
				double Rnew = stepper_e->GlobalForceVec.norm();

				if (Rnew <= (1.0 - armijo_c * alpha) * R0)
				{
					ls_ok = true;
					break;
				}
				alpha *= 0.5;
			}
			// If no sufficient decrease, still keep last trial (best effort)
			if (!ls_ok)
			{
				plate->restoreState_u();
				cerr << "Error. Displacement line search failed. Exiting.\n";
				break;
			}
			
			iter++;
		}

		if (iter > maxIter)
		{
			cerr << "Error. Could not converge. Exiting.\n";
			break;
		}
	}

	if (solved == false)
	{
		converged = false;
		timeStep = Nstep;
		return;
	}

	for (size_t bcIndex = 0; bcIndex < config.displacementBoundaryConditions.size(); bcIndex++) {
		for (int component = 0; component < 2; component++) reactionForce[2 * bcIndex + component] = 0.0;
		for (int nodeId : config.displacementBoundaryConditions[bcIndex].nodeIds) {
			for (int component = 0; component < 2; component++) reactionForce[2 * bcIndex + component] += stepper_e->GlobalFullForceVec(2 * nodeId + component);
		}
	}

	if (plate->uncons_phi > 0)
	{
		m_elasticForce->updateHistoryField();

		double normphi = forceTol * 10.0;
		double normphi0 = 0.0;
		bool solved_phi = false;
		iter_phi = 0;

		while (solved_phi == false)
		{
			plate->prepareForIteration();

			stepper_phi->setZero();
			m_elasticForce->computeFphi(*stepper_phi);
			m_dampingForce->computeFd_phi(*stepper_phi);

			normphi = stepper_phi->GlobalForceVec.norm();

			if (iter_phi == 0)
			{
				normphi0 = normphi;
			}

			if (normphi <= forceTol)
			{
				solved_phi = true;
			}
			else if (iter_phi > 0 && normphi <= normphi0 * stol)
			{
				solved_phi = true;
			}

			if (solved_phi == false)
			{
				double R0_phi = normphi;

				m_dampingForce->computeJd_phi(*stepper_phi);
				stepper_phi->integrator();
				VectorXd direction_phi = stepper_phi->GlobalMotionVec;

				// --- Backtracking line search for phase-field ---
			plate->backupState_phi();
			double alpha_phi = 1.0;
			bool ls_ok_phi = false;
			for (int ls = 0; ls < max_ls; ls++)
			{
				plate->restoreState_phi();
					plate->updateNewtonMethod_phi(direction_phi, alpha_phi);

					stepper_phi->setZero();
					m_elasticForce->computeFphi(*stepper_phi);
					m_dampingForce->computeFd_phi(*stepper_phi);
				double Rnew_phi = stepper_phi->GlobalForceVec.norm();
				if (Rnew_phi <= (1.0 - armijo_c * alpha_phi) * R0_phi)
				{
					ls_ok_phi = true;
					break;
				}
				alpha_phi *= 0.5;
			}
			if (!ls_ok_phi)
			{
				plate->restoreState_phi();
				cerr << "Error. Phase-field line search failed. Exiting.\n";
				break;
			}

			iter_phi++;
		}
			
			if (iter_phi > maxIter)
			{
				cerr << "Error. Phase-field could not converge. Exiting.\n";
			break;
		}
	}

	if (plate->uncons_phi > 0 && solved_phi == false)
	{
		converged = false;
		timeStep = Nstep;
		return;
	}
	}

	plate->updateTimeStep();
	updateFailedElements();
	maxVal = getMaxElementPhi();

	currentTime += deltaTime;
	displacementIterations = iter;
	phaseFieldIterations = iter_phi;
	timeStep++;

	cerr << "step=" << timeStep << "/" << Nstep
		 << " time=" << currentTime
		 << " iter_u=" << displacementIterations
		 << " iter_phi=" << phaseFieldIterations
		 << " maxElementPhi=" << maxVal
		 << " failedElements=" << countFailedElements() << endl;
}

int world::simulationRunning() const
{
	if (timeStep < Nstep) 
	{
		return 1;
	}
	else 
	{
		return -1;
	}
}

MatrixXd world::getScaledCoordinate(int i)
{
	MatrixXd xCurrent;

	xCurrent = MatrixXd::Zero(2,3);
	
	xCurrent.col(0) = plate->getVertex(plate->v_triangularElement[i].nv_1);
	xCurrent.col(1) = plate->getVertex(plate->v_triangularElement[i].nv_2);
	xCurrent.col(2) = plate->getVertex(plate->v_triangularElement[i].nv_3);

	xCurrent(0,0) = xCurrent(0,0) -0.5;
	xCurrent(0,1) = xCurrent(0,1) -0.5;
	xCurrent(0,2) = xCurrent(0,2) -0.5;
	xCurrent(1,0) = xCurrent(1,0) -0.5;
	xCurrent(1,1) = xCurrent(1,1) -0.5;
	xCurrent(1,2) = xCurrent(1,2) -0.5;
	
	return xCurrent;
}

int world::numPair()
{
	return plate->ne;
}

void world::updateFailedElements()
{
	for (int i = 0; i < plate->ne; i++)
	{
		if (getPhi(i) >= fadeEnd)
		{
			plate->v_triangularElement[i].failed = true;
		}
	}
}

int world::countFailedElements() const
{
	int failedCount = 0;

	for (int i = 0; i < plate->ne; i++)
	{
		if (plate->v_triangularElement[i].failed)
		{
			failedCount++;
		}
	}

	return failedCount;
}



double world::getPhi(int i)
{
	double phi_1 = plate->getPhi(plate->v_triangularElement[i].nv_1);
	double phi_2 = plate->getPhi(plate->v_triangularElement[i].nv_2);
	double phi_3 = plate->getPhi(plate->v_triangularElement[i].nv_3);

	return (phi_1 + phi_2 + phi_3) / 3;
}

bool world::isElementFailed(int i)
{
	return plate->v_triangularElement[i].failed;
}

double world::getMaxElementPhi()
{
	double maxElementPhi = 0.0;

	for (int i = 0; i < plate->ne; i++)
	{
		maxElementPhi = max(maxElementPhi, getPhi(i));
	}

	return maxElementPhi;
}

int world::currentStep() const
{
	return timeStep;
}

bool world::completed() const
{
	return converged && timeStep >= Nstep;
}

SimulationState world::currentState() const
{
	SimulationState state;
	state.caseId = config.caseId;
	state.step = timeStep;
	state.time = currentTime;
	state.status = !converged ? "failed" : (completed() ? "completed" : "ready");
	for (int i = 0; i < plate->nv; i++) {
		const Vector2d node = plate->getVertex(i);
		state.nodes.push_back({node.x(), node.y()});
	}
	for (int i = 0; i < plate->ne; i++) {
		const basicElement &element = plate->v_triangularElement[i];
		state.triangles.push_back({element.nv_1, element.nv_2, element.nv_3});
	}
	for (int i = 0; i < plate->nv; i++) state.phi.push_back(plate->getPhi(i));
	for (int i = 0; i < plate->ne; i++) state.failedElements.push_back(plate->v_triangularElement[i].failed);
	for (size_t i = 0; i < config.displacementBoundaryConditions.size(); i++) {
		state.reactionForce[config.displacementBoundaryConditions[i].id] = {reactionForce[2 * i], reactionForce[2 * i + 1]};
	}
	state.metrics.maxElementPhi = maxVal;
	state.metrics.failedElementCount = countFailedElements();
	state.metrics.displacementIterations = displacementIterations;
	state.metrics.phaseFieldIterations = phaseFieldIterations;
	return state;
}
