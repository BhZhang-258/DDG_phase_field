#include "elasticPlate.h"

elasticPlate::elasticPlate(double m_YoungM, double m_density, double m_Possion, double m_dt)
{
	YoungM = m_YoungM;
	density = m_density;
	Possion = m_Possion;
	dt = m_dt;

	setupGeometry();

	ndof_u = 2 * nv;
	ndof_phi = nv;

	x = VectorXd::Zero(ndof_u);
	x0 = VectorXd::Zero(ndof_u);
	u = VectorXd::Zero(ndof_u);

	phi = VectorXd::Zero(ndof_phi);
	phi_old = VectorXd::Zero(ndof_phi);
	phi_prev = VectorXd::Zero(ndof_phi);

	for (int i = 0; i < nv; i++)
	{
		x(2 * i + 0) = v_nodes[i](0);
		x(2 * i + 1) = v_nodes[i](1);
	}
	x0 = x;
	xStart = x;

	buildElemet();

	setupMass();

	//set up constraint map
	isConstrained_u = VectorXi::Zero(ndof_u);
	isConstrained_phi = VectorXi::Zero(ndof_phi);
}

elasticPlate::~elasticPlate()
{
	;
}

void elasticPlate::setup()
{
	ncons_u = 0;
	ncons_phi = 0;
    for (int i=0; i < ndof_u; i++)
    {
		if (isConstrained_u[i] > 0)
		{
			ncons_u++;
		}
	}
	for (int i=0; i < ndof_phi; i++)
    {
		if (isConstrained_phi[i] > 0)
		{
			ncons_phi++;
		}
	}
	uncons_u = ndof_u - ncons_u;
	uncons_phi = ndof_phi - ncons_phi;
	
	fullToUnconsMap_u = VectorXi::Constant(ndof_u, -1);
	unconstrainedMap_u = VectorXi::Constant(uncons_u, -1);
	
	fullToUnconsMap_phi = VectorXi::Constant(ndof_phi, -1);
	unconstrainedMap_phi = VectorXi::Constant(uncons_phi, -1);

	setupMap();
}

void elasticPlate::setupMap()
{
	int c = 0;
	for (int i=0; i < ndof_u; i++)
	{
		if (isConstrained_u[i] == 0)
		{
			unconstrainedMap_u[c] = i;
			fullToUnconsMap_u[i] = c;
			c++;
		}
	}
	c = 0;
	for (int i=0; i < ndof_phi; i++)
	{
		if (isConstrained_phi[i] == 0)
		{
			unconstrainedMap_phi[c] = i;
			fullToUnconsMap_phi[i] = c;
			c++;
		}
	}
}

void elasticPlate::setupMass()
{

	massArray = VectorXd::Zero(ndof_u);

	for (int i = 0; i < ne; i++)
	{
		int nv1 = v_triangularElement[i].nv_1;
		int nv2 = v_triangularElement[i].nv_2;
		int nv3 = v_triangularElement[i].nv_3;

		Vector2d x1 = getVertex(nv1);
		Vector2d x2 = getVertex(nv2);
		Vector2d x3 = getVertex(nv3);

		double cross = (x2 - x1).x() * (x3 - x1).y() - (x2 - x1).y() * (x3 - x1).x();
		double area = 0.5 * std::abs(cross);
		double deltaMass = area * density / 3;

		massArray(2 * nv1 + 0) = massArray(2 * nv1 + 0) + deltaMass;
		massArray(2 * nv1 + 1) = massArray(2 * nv1 + 1) + deltaMass;

		massArray(2 * nv2 + 0) = massArray(2 * nv2 + 0) + deltaMass;
		massArray(2 * nv2 + 1) = massArray(2 * nv2 + 1) + deltaMass;

		massArray(2 * nv3 + 0) = massArray(2 * nv3 + 0) + deltaMass;
		massArray(2 * nv3 + 1) = massArray(2 * nv3 + 1) + deltaMass;
	}

}

int elasticPlate::getIfConstrained(int k)
{
	return isConstrained_u[k];
}
int elasticPlate::getIfConstrained_phi(int k)
{
	return isConstrained_phi[k];
}

void elasticPlate::setVertexBoundaryCondition(Vector2d position, int k)
{
	isConstrained_u[2 * k + 0] = 1;
	isConstrained_u[2 * k + 1] = 1;

	// Store in the constrained dof vector
	x(2 * k + 0) = position(0);
	x(2 * k + 1) = position(1);
}

void elasticPlate::setConstraint(double position, int k)
{
	isConstrained_u[k] = 1;

	// Store in the constrained dof vector
	x(k) = position;
}

void elasticPlate::setOneVertexBoundaryCondition(double position, int i, int k)
{
	isConstrained_u[2 * i + k] = 1;

	// Store in the constrained dof vector
	x(2 * i + k) = position;
}

void elasticPlate::setPhiBoundaryCondition(double position, int i)
{
	isConstrained_phi[i] = 1;

	// Store in the constrained dof vector
	phi(i) = position;
	phi_old(i) = position;
	phi_prev(i) = position;
}

Vector2d elasticPlate::getVertex(int i)
{
	Vector2d xCurrent;

	xCurrent(0) = x(2 * i + 0);
	xCurrent(1) = x(2 * i + 1);

	return xCurrent;
}

double elasticPlate::getPhi(int i)
{
	return phi(i);
}

Vector2d elasticPlate::getVertexStart(int i)
{
	Vector2d xCurrent;

	xCurrent(0) = xStart(2 * i + 0);
	xCurrent(1) = xStart(2 * i + 1);

	return xCurrent;

}

Vector2d elasticPlate::getVertexOld(int i)
{
	Vector2d xCurrent;

	xCurrent(0) = x0(2 * i + 0);
	xCurrent(1) = x0(2 * i + 1);

	return xCurrent;
}

Vector2d elasticPlate::getVelocity(int i)
{
	Vector2d uCurrent;

	uCurrent(0) = ( x(2 * i + 0) - x0(2 * i + 0) ) / dt;
	uCurrent(1) = ( x(2 * i + 1) - x0(2 * i + 1) ) / dt;

	return uCurrent;
}

void elasticPlate::prepareForIteration()
{
	;
}

void elasticPlate::updateTimeStep()
{
	prepareForIteration();

	// compute velocity
	u = (x - x0) / dt;

	x0 = x;

	for (int c=0; c < uncons_phi; c++)
	{
		int gid = unconstrainedMap_phi[c];
		if (phi[gid] < phi_old[gid])
		{
			phi[gid] = phi_old[gid];
		}
		
		if (phi[gid] > 1.0) phi[gid] = 1.0;
		if (phi[gid] < 0.0) phi[gid] = 0.0;
	}

	// phi_prev = phi_old;
	u_phi = phi - phi_old;
	dp = u_phi.norm() / phi.norm();
	phi_old = phi;
	
	
	
	
}

void elasticPlate::updateGuess()
{
	for (int c=0; c < uncons_u; c++)
	{
		x[unconstrainedMap_u[c]] = x[unconstrainedMap_u[c]] + u[unconstrainedMap_u[c]] * dt;
	}
}

void elasticPlate::updateNewtonMethod(VectorXd m_motion, double alpha)
{
	for (int c=0; c < uncons_u; c++)
	{
		x[unconstrainedMap_u[c]] -= alpha * m_motion[c];
	}
}
void elasticPlate::updateNewtonMethod_phi(VectorXd m_motion, double alpha)
{
	for (int c=0; c < uncons_phi; c++)
	{
		int gid = unconstrainedMap_phi[c];
		phi[gid] -= alpha * m_motion[c];

		// Clamp phi to [0,1]
		// if (phi[gid] < 0.0) phi[gid] = 0.0;
		// if (phi[gid] > 1.0) phi[gid] = 1.0;
	}
}

void elasticPlate::backupState_u()  { x_backup = x; }
void elasticPlate::restoreState_u() { x = x_backup; }
void elasticPlate::backupState_phi()  { phi_backup = phi; }
void elasticPlate::restoreState_phi() { phi = phi_backup; }

void elasticPlate::setupGeometry()
{
	ifstream inFile1;
	inFile1.open("inputdata/nodesInput.txt");
	v_nodes.clear();
	double a, b;
	while(inFile1 >> a >> b)
	{
		Vector2d xCurrent;

		xCurrent(0) = a;
		xCurrent(1) = b;
		v_nodes.push_back(xCurrent);
	}
	nv = v_nodes.size();
	inFile1.close();

	ifstream inFile2;
	inFile2.open("inputdata/elementInput.txt");
	v_element.clear();
	int aa, bb, cc;
	while(inFile2 >> aa >> bb >> cc)
	{
		aa = aa;
		bb = bb;
		cc = cc;

		Vector3i elementCurrent;
		elementCurrent(0) = aa - 1;
		elementCurrent(1) = bb - 1;
		elementCurrent(2) = cc - 1;

		v_element.push_back(elementCurrent);
	}
	ne = v_element.size();
	inFile2.close();

	F.resize(ne, 3);
	for (int i = 0; i < ne; i++)
	{
		F.row(i) = v_element[i];
	}
	halfedgeMesh.build(F, nv);
}

void elasticPlate::buildElemet()
{

	v_triangularElement.clear();

	for (int i = 0; i < ne; i++)
	{
		Vector3i elementCurrent = v_element[i];

		basicElement m_basicElement;

		m_basicElement.nv_1 = elementCurrent(0);
		m_basicElement.nv_2 = elementCurrent(1);
		m_basicElement.nv_3 = elementCurrent(2);
		m_basicElement.historyH = 0.0;

		Vector2d x1 = getVertex(m_basicElement.nv_1);
		Vector2d x2 = getVertex(m_basicElement.nv_2);
		Vector2d x3 = getVertex(m_basicElement.nv_3);

		Vector2d e1 = x2 - x1;
		Vector2d e2 = x3 - x1;
		double A0 = 0.5 * std::abs(e1.x() * e2.y() - e1.y() * e2.x());
		m_basicElement.area = A0;
		m_basicElement.abar = Geometry::firstFundamentalForm( x1 , x2 , x3 , nullptr,  nullptr );
		m_basicElement.abarinv = m_basicElement.abar.inverse();
		
		double fib_theta = 0.0;  // Local material coordinate system
		Vector2d u; // fiber direction 1
		u << cos(fib_theta), sin(fib_theta);

		Vector2d v; // fiber direction 2
		v << -sin(fib_theta), cos(fib_theta);

		// The rotation matrix of edge coordinate system(e1,e2) to material (u,v)
		m_basicElement.M << e1.dot(u), e2.dot(u),
     		e1.dot(v), e2.dot(v);

		
		double d = 0;  // fiber stiffness ratio


		double E_1 = YoungM * (1+d);
		double E_2 = YoungM;
		double nu12 = Possion;
		double G12 = E_2 / ( 2 * (1 + Possion) );
		double nu21 = nu12 * (E_2 / E_1);
		double denom = 1 - nu12 * nu21;
		double C11 = E_1 / denom;
		double C22 = E_2 / denom;
		double C12 = (nu12 * E_2) / denom;  // or (nu21 * E_1) / denom
		double mu_shear = G12;

		m_basicElement.C << 
		C11, 0,           0,           C12,
		0,   0,           2*mu_shear,  0,
		0,   2*mu_shear,  0,           0,
		C12, 0,           0,           C22;

		double lambda = YoungM * Possion / ( 1 - Possion * Possion );
		double mu = YoungM / ( 2 * (1 + Possion) );

		m_basicElement.C1 << 
		lambda, 0,      0,      lambda,
		0,   	0,      0,  	0,
		0,   	0,  	0,      0,
		lambda, 0,      0,      lambda;
		m_basicElement.C2 << 
		2*mu,	0, 		0,      0,
		0,   	0,   	2*mu,  	0,
		0,   	2*mu,  	0,   	0,
		0, 		0,      0,      2*mu;

		m_basicElement.C_vol << 
        lambda + mu, 0, 0, lambda + mu,
        0,           0, 0, 0,
        0,           0, 0, 0,
        lambda + mu, 0, 0, lambda + mu;
		m_basicElement.C_dev << 
        mu,  0,    0,   -mu,
        0,   0,    2*mu, 0,
        0,   2*mu, 0,    0,
        -mu, 0,    0,    mu;

		// cerr << "C1: " << m_basicElement.C1 << endl;
		// cerr << "C2: " << m_basicElement.C2 << endl;
		// cerr << "C: " << m_basicElement.C << endl;
		// cerr << "C1+C2: " << m_basicElement.C1 + m_basicElement.C2 << endl;

		//
		// Mphi
		// --------------------------
		Matrix3d Mphi;
		Mphi << 2.0, 1.0, 1.0,
				1.0, 2.0, 1.0,
				1.0, 1.0, 2.0;
		Mphi *= (A0 / 12.0);
		m_basicElement.Mphi = Mphi;

		// --------------------------
		// Bphi
		// --------------------------
		Vector2d gradN1, gradN2, gradN3;
		gradN1 << (x2.y() - x3.y()), (x3.x() - x2.x());
		gradN2 << (x3.y() - x1.y()), (x1.x() - x3.x());
		gradN3 << (x1.y() - x2.y()), (x2.x() - x1.x());

		gradN1 /= (2.0 * A0);
		gradN2 /= (2.0 * A0);
		gradN3 /= (2.0 * A0);

		Eigen::Matrix<double, 2, 3> Bphi;
		Bphi.col(0) = gradN1;
		Bphi.col(1) = gradN2;
		Bphi.col(2) = gradN3;

		m_basicElement.Bphi = Bphi;

		// --------------------------
		// Kphi
		// --------------------------
		Matrix3d Kphi = A0 * (Bphi.transpose() * Bphi);
		m_basicElement.Kphi = Kphi;

	//
		
		m_basicElement.arrayIndex = VectorXi::Zero(6);

		m_basicElement.arrayIndex(0) = 2 * m_basicElement.nv_1 + 0;
		m_basicElement.arrayIndex(1) = 2 * m_basicElement.nv_1 + 1;

		m_basicElement.arrayIndex(2) = 2 * m_basicElement.nv_2 + 0;
		m_basicElement.arrayIndex(3) = 2 * m_basicElement.nv_2 + 1;

		m_basicElement.arrayIndex(4) = 2 * m_basicElement.nv_3 + 0;
		m_basicElement.arrayIndex(5) = 2 * m_basicElement.nv_3 + 1;
		
		m_basicElement.arrayIndex_phi = Vector3i(
			m_basicElement.nv_1,
			m_basicElement.nv_2,
			m_basicElement.nv_3
		);
		// m_basicElement.arrayIndex(6) = 2 * nv + m_basicElement.nv_1;
		// m_basicElement.arrayIndex(7) = 2 * nv + m_basicElement.nv_2;
		// m_basicElement.arrayIndex(8) = 2 * nv + m_basicElement.nv_3;

		v_triangularElement.push_back(m_basicElement);	
	}


}
void elasticPlate::buildMeshConnectivity(MatrixXi F) 
{
		mesh.F = F;

    	std::map<std::pair<int, int>, Eigen::Vector2i > edgeFaces;

        int nfaces = (int)F.rows();
        mesh.nfaces = nfaces;

        
        for (int i = 0; i < nfaces; i++)
        {
            for (int j = 0; j < 3; j++)
            {
                int v0 = F(i, (j + 1) % 3);
                int v1 = F(i, (j + 2) % 3);
                int idx = 0;
                if (v0 > v1)
                {
                    std::swap(v0, v1);
                    idx = 1;
                }

                std::pair<int, int> p(v0, v1);
                auto it = edgeFaces.find(p);
                if (it == edgeFaces.end())
                {
                    edgeFaces[p][idx] = i;
                    edgeFaces[p][1 - idx] = -1;
                }
                else
                {
                    edgeFaces[p][idx] = i;
                }
            }
        }

        

        int nedges = (int)edgeFaces.size();
        mesh.nedges = nedges;

        mesh.FE.resize(nfaces, 3);
        mesh.FEorient.resize(nfaces, 3);
        mesh.EV.resize(nedges, 2);
        mesh.EF.resize(nedges, 2);
        mesh.EOpp.resize(nedges, 2);
        std::map<std::pair<int, int>, int> edgeIndices;

        int idx = 0;
        for (auto it : edgeFaces)
        {
            edgeIndices[it.first] = idx;
            mesh.EV(idx, 0) = it.first.first;
            mesh.EV(idx, 1) = it.first.second;

            if (it.second[0] < it.second[1] )
            {
            	mesh.EF(idx, 0) = it.second[0];
            	mesh.EF(idx, 1) = it.second[1];
            }
            else
            {
            	mesh.EF(idx, 0) = it.second[1];
            	mesh.EF(idx, 1) = it.second[0];
            }

            if (mesh.EF(idx, 0) < 0)
            {
            	int temp = mesh.EF(idx, 0);
            	mesh.EF(idx, 0) = mesh.EF(idx, 1);
            	mesh.EF(idx, 1) = temp;
            }
       
            idx++;
        }

        for (int i = 0; i < nfaces; i++)
        {
            for (int j = 0; j < 3; j++)
            {
                int v0 = F(i, (j + 1) % 3);
                int v1 = F(i, (j + 2) % 3);
                if (v0 > v1) std::swap(v0, v1);
                mesh.FE(i, j) = edgeIndices[std::pair<int, int>(v0, v1)];
            }
        }

        for (int i = 0; i < nedges; i++)
        {
            for (int j = 0; j < 2; j++)
            {
                mesh.EOpp(i, j) = oppositeVertex(i, j);
            }
        }

        for (int i = 0; i < nfaces; i++)
        {
            for (int j = 0; j < 3; j++)
            {
                int edgeID = mesh.FE(i, j);
        		Vector2i edgeVerts = mesh.EV.row(edgeID);
        
        		int v1 = mesh.F(i, (j+1) % 3);
        		int v2 = mesh.F(i, (j+2) % 3);

        		if ( v1 == edgeVerts(0) && v2 == edgeVerts(1) )
        		{
        			mesh.FEorient(i, j) = 0;
        		}
        		else
        		{
        			mesh.FEorient(i, j) = 1;
        		}
            }
        }

        mesh.Fbendvert = MatrixXi::Constant(nfaces, 6, -1);
    	mesh.Fbenddof  = MatrixXi::Constant(nfaces, 18, -1);

    	for (int i = 0; i < nfaces; ++i) 
    	{
        	std::vector<int> verts = {F(i, 0), F(i, 1), F(i, 2)};

        	for (int j = 0; j < 3; ++j) 
        	{
            	mesh.Fbendvert(i, j) = verts[j];
            	mesh.Fbenddof(i, j * 3 + 0) = 3 * verts[j] + 0;
            	mesh.Fbenddof(i, j * 3 + 1) = 3 * verts[j] + 1;
            	mesh.Fbenddof(i, j * 3 + 2) = 3 * verts[j] + 2;
        	}

        	for (int j = 0; j < 3; ++j) 
        	{
            	int edgeID = mesh.FE(i, j);
            	std::vector<int> eOppVerts = {mesh.EOpp(edgeID, 0), mesh.EOpp(edgeID, 1)};
            	// Remove any that are in face verts
            	for (int v : verts) 
            	{
                	eOppVerts.erase(std::remove(eOppVerts.begin(), eOppVerts.end(), v), eOppVerts.end());
           	 	}
            	if (!eOppVerts.empty()) 
            	{
                	int opp = eOppVerts[0];
                	mesh.Fbendvert(i, 3 + j) = opp;

                	mesh.Fbenddof(i, 9 + j * 3 + 0) = 3 * opp + 0;
               	 	mesh.Fbenddof(i, 9 + j * 3 + 1) = 3 * opp + 1;
                	mesh.Fbenddof(i, 9 + j * 3 + 2) = 3 * opp + 2;
            }
        }
    }

        

    mesh.cEOpp = VectorXi::Zero(mesh.nedges);
}
Vector3d elasticPlate::faceNormal(const Vector3d& q0, const Vector3d& q1, const Vector3d& q2)
{
	Vector3d n = (q1 - q0).cross(q2 - q0);

	return n;
}

int elasticPlate::edgeVertex(int edge, int vertidx) 
{ 
	return mesh.EV(edge, vertidx); 
}

int elasticPlate::edgeFace(int edge, int faceidx)
{ 
	return mesh.EF(edge, faceidx); 
}

int elasticPlate::edgeOppositeVertex(int edge, int faceidx) 
{ 
	return mesh.EOpp(edge, faceidx); 
}

int elasticPlate::faceVertex(int face, int vertidx)
{ 
	return mesh.F(face, vertidx); 
}

int elasticPlate::faceEdge(int face, int vertidx)
{ 
	return mesh.FE(face, vertidx);
} 

int elasticPlate::faceEdgeOrientation(int face, int vertidx)
{
	return mesh.FEorient(face, vertidx);
}


int elasticPlate::oppositeVertexIndex(int edge, int faceidx)
{
    int face = edgeFace(edge, faceidx);

    if (face == -1)
    {
        return -1;
    }

    for (int j = 0; j < 3; j++)
    {
        if (F(face, j) != edgeVertex(edge, 0) && F(face, j) != edgeVertex(edge, 1))
        return j;
    }

    return -1;
}

int elasticPlate::oppositeVertex(int edge, int faceidx)
{
    int face = edgeFace(edge, faceidx);
    int idx = oppositeVertexIndex(edge, faceidx);

    if (idx == -1)
    {
        return -1;
    }

    return F(face, idx);
}

int elasticPlate::vertexOppositeFaceEdge(int face, int vertidx)
{
    int edge = faceEdge(face, vertidx);
    int edgeorient = faceEdgeOrientation(face, vertidx);

    return edgeOppositeVertex(edge, 1 - edgeorient);
}
