#include "timeStepper.h"

timeStepper::timeStepper(const SolverConfig& cfg)
{
	config = cfg;
	

	total_dof = config.total_dof;
	uncon_dof = config.unconstrained_dof;

	GlobalForceVec.setZero(uncon_dof, 1);
    GlobalMotionVec.setZero(uncon_dof, 1);
	ReForceVec.setZero(total_dof, 1);
    //GlobalJacobianMax.setZero(uncon_dof, uncon_dof);

	rowPattern.resize(uncon_dof);

    sm1.resize(uncon_dof, uncon_dof);

    n = uncon_dof;
}

timeStepper::~timeStepper()
{
/* -------------------------------------------------------------------- */
/* .. Termination and release of memory. */
/* -------------------------------------------------------------------- */
    phase = -1;           /* Release internal memory. */
    PARDISO (pt, &maxfct, &mnum, &mtype, &phase,
             &n, &ddum, ia1, ja1, &idum, &nrhs,
             iparm, &msglvl, &ddum, &ddum, &error);
}

void timeStepper::addForce(int ind, double p)
{
	if (config.isConstrained[ind] == 0) // free dof
	{
		mappedInd = config.fullToUncons[ind];
		GlobalForceVec[mappedInd] = GlobalForceVec[mappedInd] + p; // subtracting elastic force
	}
}
void timeStepper::addFirstJacobian(int ind1, int ind2)
{
	mappedInd1 = config.fullToUncons[ind1];
	mappedInd2 = config.fullToUncons[ind2];
	if (config.isConstrained[ind1] == 0 && config.isConstrained[ind2] == 0) // both are free
	{
		rowPattern[mappedInd1].insert(mappedInd2);
	}
    
}

void timeStepper::finalizePattern()
{
    std::vector<Eigen::Triplet<double>> triplets;

	int n = rowPattern.size();

	if (n == 0)	{
		std::cout << "stiffness matrix sm1 size = " << n << " x " << n << std::endl;
		std::cerr << "Error: No free degrees of freedom. The system is fully constrained." << std::endl;
		return;
	}
    

    for (int i = 0; i < rowPattern.size(); ++i)
    {
        for (auto j : rowPattern[i])
        {
            triplets.emplace_back(i, j, 1);
        }
    }

    sm1.resize(rowPattern.size(), rowPattern.size());
    sm1.setFromTriplets(triplets.begin(), triplets.end());
}

void timeStepper::addJacobian(int ind1, int ind2, double p)
{
	mappedInd1 = config.fullToUncons[ind1];
	mappedInd2 = config.fullToUncons[ind2];

	if (config.isConstrained[ind1] == 0 && config.isConstrained[ind2] == 0) // both are free
	{
		//GlobalJacobianMax(mappedInd1, mappedInd2) = GlobalJacobianMax(mappedInd1, mappedInd2) + p;
		sm1.coeffRef(mappedInd1, mappedInd2) += p;
	}
}

void timeStepper::setZero()
{
	GlobalForceVec.setZero(uncon_dof, 1);
    GlobalMotionVec.setZero(uncon_dof, 1);

    for (MKL_INT i = 0; i < total_num; i++)
	{
		sm1.coeffRef(num11(i), num22(i)) = 0.0;
		//GlobalJacobianMax(num1(i), num2(i)) = 0.0;
	}
}

void timeStepper::integrator()
{
	pardisoSolver();
}

void timeStepper::first_time_PARDISO_setup()
{
	/*
	for (int i = 0; i < sm1.nonZeros(); i++)
	{
		auto* inner_index_start = sm1.innerIndexPtr();
		cout << inner_index_start[i] << endl;
	}
	*/

	total_num = sm1.nonZeros() + 1;

	ia1 = new int[n+1];
	ia1[0] = 1;

	ja1 = new int[total_num];

	num11 = VectorXi::Zero(total_num);
	num22 = VectorXi::Zero(total_num);

	a = new double[total_num];

	int temp1 = 0;

	for (int k=0; k<sm1.outerSize(); ++k)
	{
		for (SparseMatrix<double>::InnerIterator it(sm1,k); it; ++it)
		{
			//cout << it.value() << " ";
			//cout << it.row() << " ";   // row index
			//cout << it.col() << " ";   // col index (here it is equal to k)
			//cout << it.index() << endl; // inner index, here it is equal to it.row()

			ja1[temp1] = it.row() + 1;

			a[temp1] = it.value();

			num11(temp1) = it.col();
			num22(temp1) = it.row();

			temp1 = temp1 + 1;
		}

		ia1[k+1] = temp1 + 1;
	}

	/*
	for (int k=0; k<sm1.outerSize(); ++k)
		for (SparseMatrix<double>::InnerIterator it(sm1,k); it; ++it)
		{
			it.value();
			it.row();   // row index
			it.col();   // col index (here it is equal to k)
			it.index(); // inner index, here it is equal to it.row()
		}
	}
	*/

	/*
	ia = new int[n+1];
	ia[0] = 1;

	int temp = 0;
	for (int i = 0; i < n; i++)
	{
		for (int j = 0; j < n; j++)
		{
			//cout << i << " " << j << " " << sm1.coeffRef(i,j) << endl;

			//if (sm1.coeffRef(i,j) != 0 || i == j)
			//if (GlobalJacobianMax(i,j) != 0 || i == j)
			if (GlobalJacobianMax(i,j) != 0)
			{
				temp = temp + 1;
			}
		}
		ia[i+1] = temp+1;
	}


	// prepare for ja and a
	total_num = ia[n];
	ja = new int[total_num];

	num1 = VectorXi::Zero(total_num);
	num2 = VectorXi::Zero(total_num);

	int temp2 = 0;
	for (int i = 0; i < n; i++)
	{
		for (int j = 0; j < n; j++)
		{
			//if( sm1.coeffRef(i,j) != 0 || i == j)
			//if (GlobalJacobianMax(i,j) != 0 || i == j)
			if (GlobalJacobianMax(i,j) != 0)
			{
				ja[temp2] = j + 1;
				a[temp2] = sm1.coeffRef(i,j);

				num1(temp2) = i;
				num2(temp2) = j;

				temp2 = temp2 + 1;
			}
		}
	}
	*/

	/*

	cout << "total num " << total_num << endl;

	cout << sm1 << endl;

	cout << GlobalJacobianMax << endl;

	cout << "ia " << endl;

	for (int i = 0; i < n+1; i++)
	{
		cout << ia[i] << " ";
	}

	cout << endl;

	cout << "ia1 " << endl;

	for (int i = 0; i < n+1; i++)
	{
		cout << ia1[i] << " ";
	}

	cout << endl;

	cout << "ja " << endl;

	for (int i = 0; i < total_num; i++)
	{
		cout << ja[i] << " ";
	}

	cout << endl;

	cout << "ja1 " << endl;

	for (int i = 0; i < total_num; i++)
	{
		cout << ja1[i] << " ";
	}

	cout << endl;

	cout << " num1 " << endl;
	cout << num1.transpose() << endl;

	cout << " num11 " << endl;
	cout << num11.transpose() << endl;

	cout << " num2 " << endl;
	cout << num2.transpose() << endl;

	cout << " num22 " << endl;
	cout << num22.transpose() << endl;

	cout << endl;

	*/

    //mtype = -2;       /* Real unsymmetric matrix */
    mtype = 11;       /* Real unsymmetric matrix */

    /* RHS and solution vectors. */
    b = new double[n];
    x = new double[n];

    nrhs = 1;     /* Number of right hand sides. */
   
	/* Setup Pardiso control parameters. */
    for (MKL_INT i = 0; i < 64; i++ )
    {
        iparm[i] = 0;
    }

    iparm[0] = 0;         /* No solver default */
    iparm[1] = 2;         /* Fill-in reordering from METIS */
    iparm[3] = 0;         /* No iterative-direct algorithm */
    iparm[4] = 0;         /* No user fill-in reducing permutation */
    iparm[5] = 0;         /* Write solution into x */
    iparm[6] = 0;         /* Not in use */
    iparm[7] = 2;         /* Max numbers of iterative refinement steps */
    iparm[8] = 0;         /* Not in use */
    iparm[9] = 13;        /* Perturb the pivot elements with 1E-13 */
    iparm[10] = 1;        /* Use nonsymmetric permutation and scaling MPS */
    iparm[11] = 0;        /* Conjugate transposed/transpose solve */
    iparm[12] = 1;        /* Maximum weighted matching algorithm is switched-on (default for non-symmetric) */
    iparm[13] = 0;        /* Output: Number of perturbed pivots */
    iparm[14] = 0;        /* Not in use */
    iparm[15] = 0;        /* Not in use */
    iparm[16] = 0;        /* Not in use */
    iparm[17] = -1;       /* Output: Number of nonzeros in the factor LU */
    iparm[18] = -1;       /* Output: Mflops for LU factorization */
    iparm[19] = 0;        /* Output: Numbers of CG Iterations */


    maxfct = 1;           /* Maximum number of numerical factorizations. */
    mnum = 1;             /* Which factorization to use. */
    msglvl = 0;           /* Print statistical information  */
    error = 0;            /* Initialize error flag */

	/* -------------------------------------------------------------------- */
	/* .. Initialize the internal solver memory pointer. This is only */
	/* necessary for the FIRST call of the PARDISO solver. */
	/* -------------------------------------------------------------------- */
    for (MKL_INT i = 0; i < 64; i++ )
    {
        pt[i] = 0;
    }
	/* -------------------------------------------------------------------- */
	/* .. Reordering and Symbolic Factorization. This step also allocates */
	/* all memory that is necessary for the factorization. */
	/* -------------------------------------------------------------------- */
    phase = 11;
    PARDISO (pt, &maxfct, &mnum, &mtype, &phase,
             &n, a, ia1, ja1, &idum, &nrhs, iparm, &msglvl, &ddum, &ddum, &error);
    if ( error != 0 )
    {
        printf ("\nERROR during symbolic factorization: " IFORMAT, error);
        exit (1);
    }
    printf ("\nReordering completed ... ");
    printf ("\nNumber of nonzeros in factors = " IFORMAT, iparm[17]);
    printf ("\nNumber of factorization MFLOPS = " IFORMAT, iparm[18]);

    cout << endl;

    cout << "total num: " << total_num << "; n: " << n << endl;
}

void timeStepper::pardisoSolver()
{
    for (MKL_INT i = 0; i < total_num; i++)
	{
		a[i] = sm1.coeffRef(num11(i), num22(i));
	}

	for (MKL_INT i = 0; i < n; i++)
	{
		b[i] = GlobalForceVec(i);
	}

	/* -------------------------------------------------------------------- */
	/* .. Numerical factorization. */
	/* -------------------------------------------------------------------- */
    phase = 22;
    PARDISO (pt, &maxfct, &mnum, &mtype, &phase,
             &n, a, ia1, ja1, &idum, &nrhs, iparm, &msglvl, &ddum, &ddum, &error);
    
    if ( error != 0 )
    {
        printf ("\nERROR during numerical factorization: " IFORMAT, error);
        exit (2);
    }
    //printf ("\nFactorization completed ... ");

	/* -------------------------------------------------------------------- */
	/* .. Back substitution and iterative refinement. */
	/* -------------------------------------------------------------------- */
    phase = 33;

  	//  Loop over 3 solving steps: Ax=b, AHx=b and ATx=b
  	PARDISO (pt, &maxfct, &mnum, &mtype, &phase,
  			&n, a, ia1, ja1, &idum, &nrhs, iparm, &msglvl, b, x, &error);

    for (int i = 0; i < n; i++)
    {
    	GlobalMotionVec(i) = x[i];
    }
}

void timeStepper::setupLBFGS(int memory)
{
    lbfgs.setup(uncon_dof, memory);
}

bool timeStepper::computeLBFGSDirection()
{
    return lbfgs.computeDirection(GlobalForceVec, GlobalMotionVec);
}

bool timeStepper::updateLBFGS(const VectorXd& s_full, const VectorXd& y_full)
{
    // Map full DOF vectors to unconstrained subspace
    VectorXd s(uncon_dof), y(uncon_dof);
    for (int i = 0; i < total_dof; ++i) {
        if (config.isConstrained[i] == 0) {
            int u = config.fullToUncons[i];
            s(u) = s_full(i);
            y(u) = y_full(i);
        }
    }
    return lbfgs.update(s, y);
}