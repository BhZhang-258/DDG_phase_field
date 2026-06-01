#ifndef ELASTICPLATE_H
#define ELASTICPLATE_H

#include "eigenIncludes.h"
#include "GeometryUtils.h"
#include "HalfedgeMesh.h"
#include <fstream>

struct basicElement
{
	int nv_1;
	int nv_2;
	int nv_3;

	Matrix4d C;
	Matrix4d C1; // Volume term
	Matrix4d C2; // Shear energy term
	Matrix4d C_dev; // Deviatoric part of the stiffness matrix
	Matrix4d C_vol; // Volumetric part of the stiffness matrix
	Matrix2d M;

	Matrix2d abar;
	Matrix2d abarinv;

	double area; // Initial Geometry area

	Matrix3d Mphi;
	Matrix<double, 2, 3> Bphi;
	Matrix3d Kphi;
	double historyH = 0;
	bool failed = false;

	VectorXi arrayIndex;
	Vector3i arrayIndex_phi;
};

struct Mesh 
{
    int nfaces;
    int nedges;

    MatrixXi F;          // (nfaces x 3)
    MatrixXi EV;         // (nedges x 2) unique edges (vmin, vmax)
    MatrixXi EF;         // (nedges x 2) incident faces, -1 if none
    MatrixXi EOpp;       // (nedges x 2) opposite vertex in each incident face, -1 if none
    MatrixXi FE;         // (nfaces x 3) edge id of each face edge
    MatrixXi FEorient;   // (nfaces x 3) 0 if (vj,vj+1)==EV order, else 1
    MatrixXi Fbendvert;  // (nfaces x 6)
    MatrixXi Fbenddof;   // (nfaces x 18)
    VectorXi cEOpp;
};

class elasticPlate
{
	public:
	elasticPlate(double m_YoungM, double m_density, double m_Possion, double m_dt,
		const std::vector<Vector2d> &nodes, const std::vector<Vector3i> &elements,
		const std::vector<double> &initialPhi);
	~elasticPlate();

	double YoungM;
	double Possion;
	double dt;
	double density;

	double alpha;
	double beta;

	Vector2d getVertex(int i);
	Vector2d getVertexOld(int i);
	Vector2d getVertexStart(int i);
	Vector2d getVelocity(int i);

	double getPhi(int i);

	void setOneVertexBoundaryCondition(double position, int i, int k);
	void setPhiBoundaryCondition(double position, int i);

	std::vector<Vector2d> v_nodes;
	std::vector<Vector3i> v_element;
	Mesh mesh;
	HalfedgeMesh halfedgeMesh;
	MatrixXi F;

	std::vector<basicElement> v_triangularElement;

	int nv;
	int ne;

	int ndof_u;
	int uncons_u;
	int ncons_u;

	int ndof_phi;
	int uncons_phi;
	int ncons_phi;

	VectorXd x;
	VectorXd x0;
	VectorXd u;
	VectorXd xStart;

	VectorXd phi;       
	VectorXd phi_old;
	VectorXd u_phi;
	VectorXd phi_prev;
	VectorXd x_backup;
	VectorXd phi_backup;  
	double dp;
	// VectorXd dphi;      

	void setupGeometry(const std::vector<Vector2d> &nodes, const std::vector<Vector3i> &elements);

	void setVertexBoundaryCondition(Vector2d position, int k);
	void setConstraint(double position, int k);

	// boundary conditions
	VectorXi isConstrained_u;
	VectorXi isConstrained_phi;
	int getIfConstrained(int k);
    int getIfConstrained_phi(int k);
    VectorXi unconstrainedMap_u;
    VectorXi unconstrainedMap_phi;
	VectorXi fullToUnconsMap_u;
	VectorXi fullToUnconsMap_phi;

	void setup();
	void setupMap();

	void updateTimeStep();
	void updateGuess();
	void updateNewtonMethod(VectorXd m_motion, double alpha = 1.0);
    void updateNewtonMethod_phi(VectorXd m_motion, double alpha = 1.0);
    void prepareForIteration();

    void backupState_u();
    void restoreState_u();
    void backupState_phi();
    void restoreState_phi();

    VectorXd massArray;
	void setupMass();

	void buildElemet();
	void buildMeshConnectivity(MatrixXi F);

    
private:
    int oppositeVertexIndex(int edge, int faceidx);
    int oppositeVertex(int edge, int faceidx);
    int vertexOppositeFaceEdge(int face, int vertidx);
    Vector3d faceNormal(const Vector3d &q0, const Vector3d &q1, const Vector3d &q2);
    int edgeVertex(int edge, int vertidx);
    int edgeFace(int edge, int faceidx);
    int edgeOppositeVertex(int edge, int faceidx);
    int faceVertex(int face, int vertidx);
    int faceEdge(int face, int vertidx);
    int faceEdgeOrientation(int face, int vertidx);
};

#endif
