#include "BLOOM/BoundaryNodes.hxx"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <unordered_map>

#include "mesh/BoundaryFeatures.hxx"

namespace bloom {

namespace {

// int_0^s dt / h along an edge of length L whose log h runs from l0 to l1, s
// the fraction of the edge covered: L exp(-l0) (1 - exp(-g s)) / g, g = l1 - l0.
double edgeMeasure(double L, double l0, double l1, double s) {
    const double g = l1 - l0;
    const double f = std::fabs(g) < 1e-12 ? s : -std::expm1(-g * s) / g;
    return L * std::exp(-l0) * f;
}

// The s at which that integral is m.
double edgeFraction(double L, double l0, double l1, double m) {
    const double g = l1 - l0, f = m * std::exp(l0) / L;
    const double s = std::fabs(g) < 1e-12 ? f : -std::log1p(-g * f) / g;
    return std::min(1.0, std::max(0.0, s));
}

// Whether vertex i of a loop turns because the background mesh samples a curve
// with few edges there, and not because the model has a corner. A hole of
// fifteen edges turns by 24 degrees at each vertex and the end of a slot by 45,
// past the corner rule both of them; taken for corners, they give a hole that
// has room for six segments fifteen, and thirty in all-quad mode. What gives a
// sampled curve away is that the vertices next to this one turn the same way,
// and as much between them. Beyond 45 degrees, fewer than eight edges to the
// circle, it is a polygon all the same.
bool sampledCurve(const std::vector<double> &turn, int i) {
    const int n = static_cast<int>(turn.size());
    const double sign = turn[i] < 0.0 ? -1.0 : 1.0, here = sign * turn[i];
    const double before = std::max(0.0, sign * turn[(i + n - 1) % n]), after = std::max(0.0, sign * turn[(i + 1) % n]);
    return here < 45.5 * M_PI / 180.0 && here < 1.01 * (before + after);
}

// The mesh vertices of one curve, both ends included (a closed one repeats its
// first at the end).
struct Chain {
    std::vector<int> v;
    std::vector<double> measure;   // int ds / h up to each vertex
    int loopCurves = 1;            // the curves of its loop
};

} // namespace

BoundaryNodes::BoundaryNodes(const Mesh &mesh, const std::vector<double> &sizes, const Options &options) {
    // BoundaryFeatures walks the boundary of each material region, interfaces
    // included. dS alone is the boundary of the same mesh in one material.
    std::unique_ptr<Mesh> plain;
    const auto &mat = mesh.triangleMatId;
    if (std::adjacent_find(mat.begin(), mat.end(), std::not_equal_to<int>()) != mat.end())
        plain = std::make_unique<Mesh>(mesh.vertices, mesh.triangles);
    BoundaryFeatures::Options fo;
    fo.cornerAngle = options.cornerAngle;
    const BoundaryFeatures features(plain ? *plain : mesh, fo);

    std::unordered_map<MeshEdgeKey, int, MeshEdgeKeyHash> triangleOf;
    for (const int e : mesh.boundaryEdges)
        triangleOf[MeshEdgeKey(mesh.edges[e][0], mesh.edges[e][1])] = mesh.edgeTriangles[e][0];

    // The curves, as runs of mesh vertices.
    std::vector<Chain> chains;
    for (const auto &loop : features.loops()) {
        const int n = static_cast<int>(loop.vertices.size());
        std::vector<int> cut;
        for (int i = 0; i < n; ++i)
            if (std::fabs(loop.turn[i]) > options.cornerAngle * M_PI / 180.0 && !sampledCurve(loop.turn, i)) cut.push_back(i);
        const int nc = std::max<int>(1, static_cast<int>(cut.size()));
        const bool closed = cut.empty();
        if (closed) cut.push_back(0);
        for (int c = 0; c < nc; ++c) {
            const int from = cut[c];
            int to = cut[(c + 1) % nc];
            if (to <= from) to += n;
            Chain chain;
            chain.loopCurves = nc;
            for (int i = from; i <= to; ++i) chain.v.push_back(loop.vertices[i % n]);
            chain.measure.assign(chain.v.size(), 0.0);
            for (size_t i = 1; i < chain.v.size(); ++i) {
                const int a = chain.v[i - 1], b = chain.v[i];
                chain.measure[i] = chain.measure[i - 1] + edgeMeasure(normP(mesh.vertices[b] - mesh.vertices[a]),
                                                                      std::log(sizes[a]), std::log(sizes[b]), 1.0);
            }
            Curve curve;
            curve.closed = closed;
            curve.measure = chain.measure.back();
            chains.push_back(std::move(chain));
            curves_.push_back(curve);
        }
    }

    // Segment counts, in pairs of segments under EvenCurves: whatever holds of
    // the pairs then holds of the segments of halved(). A loop needs three to
    // bound anything, so its curves need ceil(3 / curves) each.
    const int unit = options.parity == Parity::EvenCurves ? 2 : 1;
    auto fewest = [&](size_t c) { return (2 + chains[c].loopCurves) / chains[c].loopCurves; };
    int total = 0;
    for (size_t c = 0; c < curves_.size(); ++c) {
        curves_[c].segments = std::max(fewest(c), static_cast<int>(std::lround(curves_[c].measure / unit)));
        total += curves_[c].segments;
    }
    if (options.parity != Parity::Free && total % 2) {
        // One curve changes by one: the one whose spacing that takes the least
        // far from h, which is a long one or one whose measure was near a half
        // to begin with.
        size_t best = 0;
        int step = 1;
        double least = std::numeric_limits<double>::infinity();
        for (size_t c = 0; c < curves_.size(); ++c)
            for (const int s : {1, -1}) {
                const int n = curves_[c].segments + s;
                if (n < fewest(c)) continue;
                const double cost = std::fabs(std::log(curves_[c].measure / (unit * n)));
                if (cost < least) { least = cost; best = c; step = s; }
            }
        curves_[best].segments += step;
    }
    for (Curve &c : curves_) c.segments *= unit;

    // The nodes. A corner is shared by the curve it ends and the one it starts,
    // and by both loops where dS touches itself, so vertices are looked up.
    std::unordered_map<int, int> nodeAt;
    auto addVertex = [&](int v) {
        const auto found = nodeAt.emplace(v, static_cast<int>(nodes_.size()));
        if (found.second) nodes_.push_back({mesh.vertices[v], *mesh.vertexTriangles.trianglesForVertex(v).first, v, 0.0});
        return found.first->second;
    };
    for (size_t c = 0; c < curves_.size(); ++c) {
        const Chain &chain = chains[c];
        Curve &curve = curves_[c];
        curve.nodes.push_back(addVertex(chain.v.front()));
        size_t i = 1;
        for (int s = 1; s < curve.segments; ++s) {
            const double target = curve.measure * s / curve.segments;
            while (i + 1 < chain.v.size() && chain.measure[i] < target) ++i;
            const int a = chain.v[i - 1], b = chain.v[i];
            const double t = edgeFraction(normP(mesh.vertices[b] - mesh.vertices[a]), std::log(sizes[a]),
                                          std::log(sizes[b]), target - chain.measure[i - 1]);
            // On a vertex to rounding is on the vertex: FrameField::walk needs
            // to know, since a vertex is in more triangles than one.
            if (t < 1e-9 || t > 1.0 - 1e-9) {
                curve.nodes.push_back(addVertex(t < 0.5 ? a : b));
                continue;
            }
            curve.nodes.push_back(static_cast<int>(nodes_.size()));
            nodes_.push_back({mesh.vertices[a] * (1.0 - t) + mesh.vertices[b] * t, triangleOf.at(MeshEdgeKey(a, b)), -1, 0.0});
        }
        if (!curve.closed) curve.nodes.push_back(addVertex(chain.v.back()));
    }

    // The angles, loop by loop. Where dS touches itself a node is on two loops
    // and keeps the wider one.
    for (size_t c = 0; c < curves_.size(); c += chains[c].loopCurves) {
        std::vector<int> ring;
        for (int i = 0; i < chains[c].loopCurves; ++i) {
            const Curve &curve = curves_[c + i];
            ring.insert(ring.end(), curve.nodes.begin(), curve.nodes.end() - (curve.closed ? 0 : 1));
        }
        const size_t n = ring.size();
        for (size_t i = 0; i < n; ++i) {
            Node &at = nodes_[ring[i]];
            const Point a = nodes_[ring[(i + 1) % n]].p - at.p, b = nodes_[ring[(i + n - 1) % n]].p - at.p;
            const double angle = std::atan2(cross2(a, b), dotP(a, b));
            at.angle = std::max(at.angle, angle > 0.0 ? angle : angle + 2.0 * M_PI);
        }
    }
}

BoundaryNodes BoundaryNodes::halved() const {
    BoundaryNodes half;
    std::unordered_map<int, int> kept;
    for (const Curve &c : curves_) {
        if (c.segments % 2) throw std::logic_error("bloom::BoundaryNodes: halved() needs every curve even");
        Curve h;
        h.closed = c.closed;
        h.measure = 0.5 * c.measure;
        h.segments = c.segments / 2;
        for (size_t i = 0; i < c.nodes.size(); i += 2) {
            const auto found = kept.emplace(c.nodes[i], static_cast<int>(half.nodes_.size()));
            if (found.second) {
                half.nodes_.push_back(nodes_[c.nodes[i]]);
                half.origin_.push_back(c.nodes[i]);
            }
            h.nodes.push_back(found.first->second);
        }
        half.curves_.push_back(std::move(h));
    }
    return half;
}

} // namespace bloom
