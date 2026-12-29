#pragma once

#include "ViewerTypes.hxx"

#include <vector>

#include "geom/PlanarDomain.hxx"
#include "mesh/Mesh.hxx"

namespace viewer {

Bounds computeBounds(const Mesh &m);

Point triangleCentroid(const Mesh &m, const Triangle &t);

double averageTriangleEdgeLength(const Mesh &m);

// One curve of a planar domain, sampled for drawing, with the materials of the
// two regions it separates: `otherMaterial` is 0 on dS, where there is only one.
struct DomainCurve {
    std::vector<Point> points;
    int material = 1;
    int otherMaterial = 0;
};

// Every curve bounding a region, a curve two regions share once.
std::vector<DomainCurve> domainCurves(const geom::PlanarDomain &domain);

} // namespace viewer
