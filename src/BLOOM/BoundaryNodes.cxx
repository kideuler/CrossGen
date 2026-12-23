#include "BLOOM/BoundaryNodes.hxx"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <unordered_map>

#include "BLOOM/MinCostMatching.hxx"
#include "BLOOM/PointIndex.hxx"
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
    int fewest = 1;                // segments, for its loops to bound anything
};

// Which curves to change by one so that every region has an even number of
// segments, at the least sum of `cost`: the T-join of the header. Vertex
// `regions` of the graph is the outside. Every curve has two sides, so the odd
// vertices are even in number whatever the counts, the outside being one of
// them when that is what it takes.
std::vector<char> evenRegions(const std::vector<BoundaryNodes::Curve> &curves, const std::vector<double> &cost,
                              int regions) {
    auto side = [&](int region) { return region < 0 ? regions : region; };
    std::vector<int> total(regions + 1, 0), odd;
    for (const auto &c : curves) {
        total[side(c.left)] += c.segments;
        total[side(c.right)] += c.segments;
    }
    for (int r = 0; r <= regions; ++r)
        if (total[r] % 2) odd.push_back(r);

    // The cheapest chain of curves from each odd vertex to every other, by the
    // curve it arrives through. The graph has a few dozen edges.
    std::vector<std::vector<int>> through(odd.size());
    std::vector<MinCostMatching::Edge> pairs;
    for (size_t i = 0; i < odd.size(); ++i) {
        std::vector<double> d(regions + 1, std::numeric_limits<double>::infinity());
        d[odd[i]] = 0.0;
        through[i].assign(regions + 1, -1);
        for (bool nearer = true; nearer;) {
            nearer = false;
            for (size_t c = 0; c < curves.size(); ++c)
                for (const auto &e : {std::array<int, 2>{side(curves[c].left), side(curves[c].right)},
                                      std::array<int, 2>{side(curves[c].right), side(curves[c].left)}})
                    if (d[e[0]] + cost[c] < d[e[1]]) {
                        d[e[1]] = d[e[0]] + cost[c];
                        through[i][e[1]] = static_cast<int>(c);
                        nearer = true;
                    }
        }
        for (size_t j = 0; j < i; ++j)
            pairs.push_back({static_cast<int>(j), static_cast<int>(i), std::llround(1e6 * d[odd[j]])});
    }

    std::vector<char> change(curves.size(), 0);
    const MinCostMatching M(static_cast<int>(odd.size()), std::move(pairs));
    for (int i = 0; i < static_cast<int>(odd.size()); ++i) {
        if (M.partner(i) < i) continue;
        for (int r = odd[M.partner(i)]; r != odd[i];) {
            const int c = through[i][r];
            change[c] ^= 1;
            r = side(curves[c].left) == r ? side(curves[c].right) : side(curves[c].left);
        }
    }
    return change;
}

// By the crossings of the ray from x along the first axis.
bool insidePolygon(const std::vector<Point> &polygon, const Point &x) {
    bool inside = false;
    for (size_t i = 0, j = polygon.size() - 1; i < polygon.size(); j = i++) {
        const Point &a = polygon[i], &b = polygon[j];
        if ((a[1] > x[1]) == (b[1] > x[1])) continue;
        if (x[0] < a[0] + (b[0] - a[0]) * (x[1] - a[1]) / (b[1] - a[1])) inside = !inside;
    }
    return inside;
}

// BoundaryNodes::crowded(): the mesh vertices of every stretch of curve, `unit`
// segments long, with a vertex of another wall in its cap or the cap's mirror
// image. For the cap vertices are enough to look at: a wall is straight between
// two of them and does not cross the curve, so it cannot pass through without
// leaving one inside. The mirror image it can clip between two of them, but that
// one is there for the margin.
std::vector<int> crowdedStretches(const Mesh &mesh, const std::vector<int> &degree, const std::vector<Chain> &chains,
                                  const std::vector<BoundaryNodes::Curve> &curves,
                                  const std::vector<BoundaryNodes::Node> &nodes, int unit, double h) {
    std::vector<int> wall, crowded;
    for (size_t v = 0; v < degree.size(); ++v)
        if (degree[v]) wall.push_back(static_cast<int>(v));
    Point lo = mesh.vertices[wall.front()], hi = lo;
    auto extend = [](Point &low, Point &high, const Point &p) {
        for (int a = 0; a < 2; ++a) { low[a] = std::min(low[a], p[a]); high[a] = std::max(high[a], p[a]); }
    };
    for (const int v : wall) extend(lo, hi, mesh.vertices[v]);
    PointIndex index(lo, hi, unit * h);
    for (const int v : wall) index.insert(mesh.vertices[v]);

    for (size_t c = 0; c < curves.size(); ++c) {
        const BoundaryNodes::Curve &curve = curves[c];
        const std::vector<double> &m = chains[c].measure;
        for (int s = 0; s < curve.segments; s += unit) {
            // The stretch: its own vertices, and the one before and after.
            const auto first = std::upper_bound(m.begin(), m.end(), curve.measure * s / curve.segments);
            const auto last = std::lower_bound(m.begin(), m.end(), curve.measure * (s + unit) / curve.segments);
            const int from = std::max<int>(0, static_cast<int>(first - m.begin()) - 1);
            const int to = std::min<int>(static_cast<int>(m.size()) - 1, static_cast<int>(last - m.begin()));
            const std::vector<int> own(chains[c].v.begin() + from, chains[c].v.begin() + to + 1);

            const Point a = nodes[curve.nodes[s]].p, b = nodes[curve.nodes[(s + unit) % curve.nodes.size()]].p;
            std::vector<Point> cap{b, a};
            for (size_t i = 1; i + 1 < own.size(); ++i) cap.push_back(mesh.vertices[own[i]]);
            double height = 0.0;
            for (const Point &p : cap) height = std::max(height, std::fabs(cross2(b - a, p - a)));
            if (height <= 1e-9 * dotP(b - a, b - a)) continue;   // the wall is straight
            const Point normal = rotateVector(normalizeP(b - a), 1);
            auto mirror = [&](const Point &p) { return p - normal * (2.0 * dotP(p - a, normal)); };
            Point low = a, high = a;
            for (const Point &p : cap) { extend(low, high, p); extend(low, high, mirror(p)); }
            if (index.any((low + high) * 0.5, 0.5 * std::max(high[0] - low[0], high[1] - low[1]), [&](int w) {
                    const Point &x = index.points()[w];
                    return (insidePolygon(cap, x) || insidePolygon(cap, mirror(x))) &&
                           std::find(own.begin(), own.end(), wall[w]) == own.end();
                }))
                crowded.insert(crowded.end(), own.begin(), own.end());
        }
    }
    return crowded;
}

} // namespace

BoundaryNodes::BoundaryNodes(const Mesh &mesh, const std::vector<double> &sizes, const Options &options) {
    BoundaryFeatures::Options fo;
    fo.cornerAngle = options.cornerAngle;
    const BoundaryFeatures features(mesh, fo);

    // The network: every edge with a region on one side only, or a different one
    // on each, and how many of them meet at each vertex.
    std::unordered_map<MeshEdgeKey, std::array<int, 2>, MeshEdgeKeyHash> network;
    std::vector<int> degree(mesh.vertices.size(), 0);
    for (size_t e = 0; e < mesh.edges.size(); ++e) {
        const auto &t = mesh.edgeTriangles[e];
        if (t[0] < 0 || (t[1] >= 0 && mesh.triangleComponent[t[0]] == mesh.triangleComponent[t[1]])) continue;
        network[MeshEdgeKey(mesh.edges[e][0], mesh.edges[e][1])] = {t[0], t[1]};
        ++degree[mesh.edges[e][0]];
        ++degree[mesh.edges[e][1]];
    }

    // Where curves end. An interface is walked from both its sides and has to be
    // cut the same way from either. How far it turns at a vertex is the same
    // from both but for the sign; at a junction it is not even that, the two
    // sides leaving it on different edges, so no vertex is judged by its turn
    // there.
    std::vector<char> end(mesh.vertices.size(), 0);
    for (const auto &loop : features.loops()) {
        std::vector<double> turn = loop.turn;
        for (size_t i = 0; i < turn.size(); ++i)
            if (degree[loop.vertices[i]] != 2) turn[i] = 0.0;
        for (size_t i = 0; i < turn.size(); ++i)
            if (degree[loop.vertices[i]] != 2 || (std::fabs(turn[i]) > options.cornerAngle * M_PI / 180.0 &&
                                                  !sampledCurve(turn, static_cast<int>(i))))
                end[loop.vertices[i]] = 1;
    }

    // The curves, as runs of mesh vertices, and the sides each loop is made of.
    struct Side { int curve; bool reversed; };
    std::vector<Chain> chains;
    std::vector<std::vector<Side>> sides;
    std::unordered_map<MeshEdgeKey, int, MeshEdgeKeyHash> curveOf;   // the interface edges walked so far
    for (const auto &loop : features.loops()) {
        const int n = static_cast<int>(loop.vertices.size());
        std::vector<int> cut;
        for (int i = 0; i < n; ++i)
            if (end[loop.vertices[i]]) cut.push_back(i);
        const int nc = std::max<int>(1, static_cast<int>(cut.size()));
        const bool closed = cut.empty();
        if (closed) cut.push_back(0);
        sides.emplace_back();
        for (int c = 0; c < nc; ++c) {
            const int from = cut[c];
            int to = cut[(c + 1) % nc];
            if (to <= from) to += n;
            const auto met = curveOf.find(MeshEdgeKey(loop.vertices[from], loop.vertices[(from + 1) % n]));
            if (met != curveOf.end()) {
                curves_[met->second].right = loop.region;
                sides.back().push_back({met->second, true});
                continue;
            }
            Chain chain;
            for (int i = from; i <= to; ++i) chain.v.push_back(loop.vertices[i % n]);
            chain.measure.assign(chain.v.size(), 0.0);
            for (size_t i = 1; i < chain.v.size(); ++i) {
                const int a = chain.v[i - 1], b = chain.v[i];
                chain.measure[i] = chain.measure[i - 1] + edgeMeasure(normP(mesh.vertices[b] - mesh.vertices[a]),
                                                                      std::log(sizes[a]), std::log(sizes[b]), 1.0);
                if (!loop.onBoundary[(from + i - 1) % n]) curveOf[MeshEdgeKey(a, b)] = static_cast<int>(curves_.size());
            }
            Curve curve;
            curve.closed = closed;
            curve.measure = chain.measure.back();
            curve.left = loop.region;
            sides.back().push_back({static_cast<int>(curves_.size()), false});
            chains.push_back(std::move(chain));
            curves_.push_back(curve);
        }
    }

    // Segment counts, in pairs of segments under EvenCurves: whatever holds of
    // the pairs then holds of the segments of halved(). A loop needs three to
    // bound anything, so its curves need ceil(3 / curves) each. That goes for the
    // loops of dS too, which are no region's where several share one: the rim of
    // a hole with one material above it and another below is two curves, and with
    // a segment each it would be shut.
    const int unit = options.parity == Parity::EvenCurves ? 2 : 1;
    auto bounds = [&](const std::vector<Side> &loop) {
        const int n = static_cast<int>(loop.size());
        for (const Side &s : loop) chains[s.curve].fewest = std::max(chains[s.curve].fewest, (2 + n) / n);
    };
    for (const auto &loop : sides) bounds(loop);
    std::unordered_map<int, std::vector<int>> leaving;   // the curves of dS, by the vertex they start at
    for (size_t c = 0; c < curves_.size(); ++c)
        if (curves_[c].right < 0) leaving[chains[c].v.front()].push_back(static_cast<int>(c));
    for (size_t c = 0; c < curves_.size(); ++c) {
        std::vector<Side> loop;
        for (int v = chains[c].v.front(); leaving.count(v) && !leaving[v].empty();
             v = chains[loop.back().curve].v.back()) {
            loop.push_back({leaving[v].back(), false});
            leaving[v].pop_back();
        }
        bounds(loop);
    }
    for (size_t c = 0; c < curves_.size(); ++c)
        curves_[c].segments = std::max(chains[c].fewest, static_cast<int>(std::lround(curves_[c].measure / unit)));
    if (options.parity != Parity::Free) {
        // What it costs a curve to change by one is how far that takes its
        // spacing from h, so it falls to long ones, or ones whose measure was
        // near a half to begin with.
        std::vector<double> cost(curves_.size(), std::numeric_limits<double>::infinity());
        std::vector<int> step(curves_.size(), 1);
        for (size_t c = 0; c < curves_.size(); ++c)
            for (const int s : {1, -1}) {
                const int n = curves_[c].segments + s;
                if (n < chains[c].fewest) continue;
                const double off = std::fabs(std::log(curves_[c].measure / (unit * n)));
                if (off < cost[c]) { cost[c] = off; step[c] = s; }
            }
        const std::vector<char> change = evenRegions(curves_, cost, static_cast<int>(mesh.materialComponents.size()));
        for (size_t c = 0; c < curves_.size(); ++c)
            if (change[c]) curves_[c].segments += step[c];
    }
    for (Curve &c : curves_) c.segments *= unit;

    // The nodes. A corner is shared by all the curves that end there, so
    // vertices are looked up.
    std::unordered_map<int, int> nodeAt;
    auto addVertex = [&](int v) {
        const auto found = nodeAt.emplace(v, static_cast<int>(nodes_.size()));
        if (found.second) {
            Node n;
            n.p = mesh.vertices[v];
            n.triangle = *mesh.vertexTriangles.trianglesForVertex(v).first;
            n.vertex = v;
            n.onBoundary = mesh.isBoundaryVertex[v];
            nodes_.push_back(n);
        }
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
            const auto &triangles = network.at(MeshEdgeKey(a, b));
            Node n;
            n.p = mesh.vertices[a] * (1.0 - t) + mesh.vertices[b] * t;
            n.triangle = triangles[0];
            n.across = triangles[1];
            n.onBoundary = triangles[1] < 0;
            curve.nodes.push_back(static_cast<int>(nodes_.size()));
            nodes_.push_back(n);
        }
        if (!curve.closed) curve.nodes.push_back(addVertex(chain.v.back()));
    }

    crowded_ = crowdedStretches(mesh, degree, chains, curves_, nodes_, unit,
                                *std::max_element(sizes.begin(), sizes.end()));

    // The loops, and the angles of their polygons.
    for (size_t l = 0; l < sides.size(); ++l) {
        Loop loop;
        loop.region = features.loops()[l].region;
        for (const Side &s : sides[l]) {
            std::vector<int> run = curves_[s.curve].nodes;
            if (s.reversed) std::reverse(run.begin(), run.end());
            loop.nodes.insert(loop.nodes.end(), run.begin(), run.end() - (curves_[s.curve].closed ? 0 : 1));
        }
        const size_t n = loop.nodes.size();
        for (size_t i = 0; i < n; ++i) {
            const Point at = nodes_[loop.nodes[i]].p;
            const Point a = nodes_[loop.nodes[(i + 1) % n]].p - at, b = nodes_[loop.nodes[(i + n - 1) % n]].p - at;
            const double angle = std::atan2(cross2(a, b), dotP(a, b));
            loop.angle.push_back(angle > 0.0 ? angle : angle + 2.0 * M_PI);
        }
        loops_.push_back(std::move(loop));
    }
}

BoundaryNodes BoundaryNodes::halved() const {
    BoundaryNodes half;
    std::unordered_map<int, int> kept;
    for (const Curve &c : curves_) {
        if (c.segments % 2) throw std::logic_error("bloom::BoundaryNodes: halved() needs every curve even");
        Curve h = c;
        h.nodes.clear();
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
    for (const Loop &l : loops_) {
        Loop h;
        h.region = l.region;
        for (size_t i = 0; i < l.nodes.size(); ++i) {
            const auto found = kept.find(l.nodes[i]);
            if (found == kept.end()) continue;
            h.nodes.push_back(found->second);
            h.angle.push_back(l.angle[i]);
        }
        half.loops_.push_back(std::move(h));
    }
    return half;
}

} // namespace bloom
