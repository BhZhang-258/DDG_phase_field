#ifndef HALFEDGEMESH_H
#define HALFEDGEMESH_H

#include "eigenIncludes.h"
#include <vector>

struct HalfedgeMesh
{
    Eigen::MatrixXi F;

    int nverts = 0;
    int nfaces = 0;
    int nhalfedges = 0;
    int nedges = 0;

    std::vector<int> heFrom;
    std::vector<int> heTo;
    std::vector<int> heFace;
    std::vector<int> heNext;
    std::vector<int> hePrev;
    std::vector<int> heTwin;
    std::vector<int> heEdge;

    std::vector<int> faceHe;
    std::vector<int> vertHe;

    Eigen::MatrixXi edgeHe;
    Eigen::MatrixXi EV;
    Eigen::MatrixXi EF;

    std::vector<bool> isBoundaryHe;
    std::vector<bool> isCrackedEdge;

    void build(const Eigen::MatrixXi& faces, int vertexCount);
    bool isBoundaryEdge(int edge) const;
};

#endif
