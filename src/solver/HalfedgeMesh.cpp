#include "HalfedgeMesh.h"

#include <algorithm>
#include <array>
#include <map>
#include <stdexcept>

namespace
{
    std::pair<int, int> undirectedEdgeKey(int a, int b)
    {
        if (a > b) std::swap(a, b);
        return std::make_pair(a, b);
    }
}

void HalfedgeMesh::build(const Eigen::MatrixXi& faces, int vertexCount)
{
    F = faces;
    nverts = vertexCount;
    nfaces = static_cast<int>(F.rows());

    heFrom.clear();
    heTo.clear();
    heFace.clear();
    heNext.clear();
    hePrev.clear();
    heTwin.clear();
    heEdge.clear();
    faceHe.assign(nfaces, -1);
    vertHe.assign(nverts, -1);
    isBoundaryHe.clear();
    isCrackedEdge.clear();

    std::map<std::pair<int, int>, int> edgeIndex;
    std::map<std::pair<int, int>, int> directedHe;
    std::vector<std::pair<int, int>> edgeVerts;
    std::vector<std::array<int, 2>> edgeHalfedges;

    auto addHalfedge = [&](int from, int to, int face) {
        const int he = static_cast<int>(heFrom.size());
        heFrom.push_back(from);
        heTo.push_back(to);
        heFace.push_back(face);
        heNext.push_back(-1);
        hePrev.push_back(-1);
        heTwin.push_back(-1);
        heEdge.push_back(-1);
        isBoundaryHe.push_back(face < 0);
        if (from >= 0 && from < nverts && vertHe[from] < 0)
        {
            vertHe[from] = he;
        }
        return he;
    };

    for (int f = 0; f < nfaces; f++)
    {
        int localHe[3];
        for (int j = 0; j < 3; j++)
        {
            const int from = F(f, j);
            const int to = F(f, (j + 1) % 3);
            if (from < 0 || from >= nverts || to < 0 || to >= nverts)
            {
                throw std::runtime_error("HalfedgeMesh::build received a face with an invalid vertex index.");
            }

            const auto directedKey = std::make_pair(from, to);
            if (directedHe.find(directedKey) != directedHe.end())
            {
                throw std::runtime_error("HalfedgeMesh::build received duplicate oriented halfedges.");
            }

            const int he = addHalfedge(from, to, f);
            directedHe[directedKey] = he;
            localHe[j] = he;

            const auto edgeKey = undirectedEdgeKey(from, to);
            auto edgeIt = edgeIndex.find(edgeKey);
            int edge = -1;
            if (edgeIt == edgeIndex.end())
            {
                edge = static_cast<int>(edgeVerts.size());
                edgeIndex[edgeKey] = edge;
                edgeVerts.push_back(edgeKey);
                edgeHalfedges.push_back({{-1, -1}});
            }
            else
            {
                edge = edgeIt->second;
            }

            heEdge[he] = edge;
            if (edgeHalfedges[edge][0] < 0)
            {
                edgeHalfedges[edge][0] = he;
            }
            else if (edgeHalfedges[edge][1] < 0)
            {
                edgeHalfedges[edge][1] = he;
            }
            else
            {
                throw std::runtime_error("HalfedgeMesh::build only supports manifold triangle meshes.");
            }
        }

        for (int j = 0; j < 3; j++)
        {
            heNext[localHe[j]] = localHe[(j + 1) % 3];
            hePrev[localHe[j]] = localHe[(j + 2) % 3];
        }
        faceHe[f] = localHe[0];
    }

    for (int he = 0; he < static_cast<int>(heFrom.size()); he++)
    {
        const auto twinKey = std::make_pair(heTo[he], heFrom[he]);
        auto twinIt = directedHe.find(twinKey);
        if (twinIt != directedHe.end())
        {
            heTwin[he] = twinIt->second;
        }
    }

    for (int edge = 0; edge < static_cast<int>(edgeHalfedges.size()); edge++)
    {
        const int he0 = edgeHalfedges[edge][0];
        const int he1 = edgeHalfedges[edge][1];
        if (he0 >= 0 && he1 >= 0)
        {
            heTwin[he0] = he1;
            heTwin[he1] = he0;
            continue;
        }

        const int interiorHe = he0 >= 0 ? he0 : he1;
        const int boundaryHe = addHalfedge(heTo[interiorHe], heFrom[interiorHe], -1);
        heEdge[boundaryHe] = edge;
        heTwin[interiorHe] = boundaryHe;
        heTwin[boundaryHe] = interiorHe;

        if (he0 < 0)
        {
            edgeHalfedges[edge][0] = boundaryHe;
        }
        else
        {
            edgeHalfedges[edge][1] = boundaryHe;
        }
    }

    std::map<int, int> boundaryOutgoing;
    for (int he = 0; he < static_cast<int>(heFrom.size()); he++)
    {
        if (!isBoundaryHe[he]) continue;
        boundaryOutgoing[heFrom[he]] = he;
        if (heFrom[he] >= 0 && heFrom[he] < nverts)
        {
            vertHe[heFrom[he]] = he;
        }
    }

    for (int he = 0; he < static_cast<int>(heFrom.size()); he++)
    {
        if (!isBoundaryHe[he]) continue;

        auto nextIt = boundaryOutgoing.find(heTo[he]);
        if (nextIt != boundaryOutgoing.end())
        {
            heNext[he] = nextIt->second;
            hePrev[nextIt->second] = he;
        }
    }

    nhalfedges = static_cast<int>(heFrom.size());
    nedges = static_cast<int>(edgeVerts.size());

    edgeHe = Eigen::MatrixXi::Constant(nedges, 2, -1);
    EV = Eigen::MatrixXi::Constant(nedges, 2, -1);
    EF = Eigen::MatrixXi::Constant(nedges, 2, -1);
    isCrackedEdge.assign(nedges, false);

    for (int edge = 0; edge < nedges; edge++)
    {
        EV(edge, 0) = edgeVerts[edge].first;
        EV(edge, 1) = edgeVerts[edge].second;
        edgeHe(edge, 0) = edgeHalfedges[edge][0];
        edgeHe(edge, 1) = edgeHalfedges[edge][1];

        for (int side = 0; side < 2; side++)
        {
            const int he = edgeHe(edge, side);
            if (he >= 0)
            {
                EF(edge, side) = heFace[he];
            }
        }
    }
}

bool HalfedgeMesh::isBoundaryEdge(int edge) const
{
    if (edge < 0 || edge >= nedges) return false;
    const int he0 = edgeHe(edge, 0);
    const int he1 = edgeHe(edge, 1);
    return (he0 >= 0 && isBoundaryHe[he0]) || (he1 >= 0 && isBoundaryHe[he1]);
}
