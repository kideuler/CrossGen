// Run BLOOM (src/BLOOM) on models: ZIPLINE's P1 cross field, dS discretised at
// the target size, the points frontal packing grows from it, their constrained
// Delaunay triangulation, and the quads an exact matching makes of it. With
// --all-quad, all that at twice the size, then split into quads and smoothed.
//
//   TestBLOOM <mesh.obj>... [--h f] [--all-quad] [--tmop n] [--k f] [--rho f] [--parity free|total|curves]
//             [--triangle-cost f] [--points f.csv] [--triangles f.obj] [--split f.obj] [--mesh f.obj]
//   TestBLOOM --selftest
//
// --h is the target edge length over the bounding box's diagonal, --tmop the
// smoothing sweeps of the all-quad mode (1000; 0 for none). --points writes one
// model's points (x, y, d1, h, layer, parent, inherited), --triangles its
// triangulation, --split the all-quad mesh before smoothing and --mesh the final
// mesh, quads and leftover triangles in the default mode.
//
// A model fails if two of its points are closer than the packing promises, if
// the triangulation has not the count Euler's formula gives or does not cover
// the boundary polygon, or if the matching is not proved optimal. In all-quad
// mode it also fails if the split mesh is not conforming, bounded by exactly
// the segments of dS, of the right Euler number and area and with the irregular
// nodes Split promises, or if a quad is inverted after smoothing. How regular
// the lattice and how good the quads came out is printed, not asserted.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "BLOOM/BLOOM.hxx"
#include "BLOOM/MinCostMatching.hxx"
#include "BLOOM/PointIndex.hxx"
#include "ZIPLINE/TriangleLocator.hxx"
#include "ZIPLINE/ZIPLINE.hxx"

namespace {

double seconds(std::chrono::steady_clock::time_point from) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - from).count();
}

struct Quality {
    // Over interior points: the least L-infinity distance to an earlier point,
    // in the later one's frame and over its h. The packing promises k.
    double separation = std::numeric_limits<double>::infinity();
    // The share of interior points with a neighbour within h / 4 of each of
    // their four lattice positions.
    double lattice = 0.0;
    // The farthest a background triangle's centroid is from a point, over h.
    // The centre of a perfect cell is at 0.71.
    double gap = 0.0;
};

Quality measure(const BLOOM &b) {
    const auto &nodes = b.getPacking().nodes();
    const Mesh &m = b.getMesh();
    Point lo = nodes[0].p, hi = lo;
    for (const auto &n : nodes)
        for (int a = 0; a < 2; ++a) { lo[a] = std::min(lo[a], n.p[a]); hi[a] = std::max(hi[a], n.p[a]); }
    bloom::PointIndex index(lo, hi, b.getFrameField().maxSize());
    for (const auto &n : nodes) index.insert(n.p);

    Quality q;
    int interior = 0, regular = 0;
    for (int i = 0; i < static_cast<int>(nodes.size()); ++i) {
        const auto &n = nodes[i];
        if (n.parent < 0) continue;
        ++interior;
        const Point d1 = n.frame.d1;
        index.any(n.p, 2.0 * n.frame.h, [&](int j) {
            if (j < i) q.separation = std::min(q.separation, bloom::linf(n.p - nodes[j].p, d1) / n.frame.h);
            return false;
        });
        int found = 0;
        for (int s = 0; s < 4; ++s) {
            const Point x = n.p + rotateVector(d1, s) * n.frame.h;
            found += index.any(x, 0.5 * n.frame.h,
                               [&](int j) { return bloom::linf(x - nodes[j].p, d1) < 0.25 * n.frame.h; });
        }
        regular += found == 4;
    }
    if (interior) q.lattice = static_cast<double>(regular) / interior;

    for (int t = 0; t < static_cast<int>(m.triangles.size()); ++t) {
        const Triangle &tri = m.triangles[t];
        const Point x = (m.vertices[tri[0]] + m.vertices[tri[1]] + m.vertices[tri[2]]) / 3.0;
        const double h = b.getFrameField().at(t, x).h;
        double nearest = std::numeric_limits<double>::infinity();
        for (double r = h; nearest > r; r *= 2.0)
            index.any(x, r, [&](int j) { nearest = std::min(nearest, normP(x - nodes[j].p)); return false; });
        q.gap = std::max(q.gap, nearest / h);
    }
    return q;
}

bool writePoints(const BLOOM &b, const std::string &path) {
    std::ofstream out(path);
    out << std::setprecision(12) << "x,y,d1x,d1y,h,layer,parent,inherited\n";
    for (const auto &n : b.getPacking().nodes())
        out << n.p[0] << ',' << n.p[1] << ',' << n.frame.d1[0] << ',' << n.frame.d1[1] << ',' << n.frame.h << ','
            << n.layer << ',' << n.parent << ',' << (n.parent >= 0 && !n.frame.reliable) << '\n';
    return static_cast<bool>(out);
}

struct Elements {
    double meanQuality = 0.0, minQuality = 1.0, minJacobian = 1.0;
    int irregular = 0;   // interior nodes of all-quad stars with other than four quads
    std::string fault;   // what is wrong with the mesh, empty if nothing
};

Elements inspect(const BLOOM &b) {
    const auto &T = b.getTriangulation();
    const auto &R = b.getRecombination();
    const auto &P = T.points();
    Elements e;
    auto corners = [&](const std::array<int, 4> &q) { return std::array<Point, 4>{P[q[0]], P[q[1]], P[q[2]], P[q[3]]}; };
    for (size_t i = 0; i < R.quads().size(); ++i) {
        e.meanQuality += R.quality()[i] / R.quads().size();
        e.minQuality = std::min(e.minQuality, R.quality()[i]);
        e.minJacobian = std::min(e.minJacobian, bloom::scaledJacobian(corners(R.quads()[i])));
    }

    std::vector<int> valence(P.size(), 0);
    for (const auto &q : R.quads()) for (const int v : q) ++valence[v];
    for (const auto &t : R.triangles()) for (const int v : t) valence[v] = -1000;
    for (size_t v = b.getSeeds().nodes().size(); v < P.size(); ++v) e.irregular += valence[v] > 0 && valence[v] != 4;

    // The areas: of the boundary polygon, the triangulation, the mesh.
    auto area = [&](int a, int c, int d) { return 0.5 * cross2(P[c] - P[a], P[d] - P[a]); };
    double polygon = 0.0, triangles = 0.0, mesh = 0.0, least = std::numeric_limits<double>::infinity();
    int walls = 0;
    for (const auto &c : b.getSeeds().curves())
        for (int i = 0; i < c.segments; ++i, ++walls)
            polygon += 0.5 * cross2(P[c.nodes[i]], P[c.nodes[(i + 1) % c.nodes.size()]]);
    for (const auto &t : T.triangles()) { const double a = area(t[0], t[1], t[2]); triangles += a; least = std::min(least, a); }
    for (const auto &q : R.quads()) mesh += area(q[0], q[1], q[2]) + area(q[0], q[2], q[3]);
    for (const auto &t : R.triangles()) mesh += area(t[0], t[1], t[2]);

    const int nv = static_cast<int>(P.size()) - T.report().outside;
    if (static_cast<int>(T.triangles().size()) != 2 * (nv - T.report().euler) - walls) e.fault = "triangle count";
    else if (!(least > 0.0)) e.fault = "inverted triangle";
    else if (std::fabs(triangles - polygon) > 1e-9 * polygon) e.fault = "triangulation does not cover";
    else if (std::fabs(mesh - polygon) > 1e-9 * polygon) e.fault = "mesh does not cover";
    else if (R.quads().size() * 2 + R.triangles().size() != T.triangles().size()) e.fault = "element count";
    else if (!R.report().optimal) e.fault = "matching not optimal";
    return e;
}

struct AllQuad {
    int irregular = 0;   // interior nodes with other than four quads
    std::string fault;
};

// The all-quad mesh, against what it was split out of and dS as cut at h.
AllQuad inspectSplit(const BLOOM &b) {
    const auto &V = b.getSplit().vertices();
    const auto &Q = b.getSplit().quads();
    const auto &R = b.getRecombination();
    const auto &T = b.getTriangulation();
    const size_t walls = b.getBoundary().nodes().size();
    AllQuad e;

    // Each side of a quad with the domain on its left, and how often. A mesh of
    // consistently wound quads uses each once, and the one the other way once
    // too unless it is on dS.
    std::map<std::pair<int, int>, int> sides;
    double area = 0.0, polygon = 0.0;
    std::vector<int> valence(V.size(), 0);
    for (const auto &q : Q)
        for (int k = 0; k < 4; ++k) {
            ++sides[{q[k], q[(k + 1) % 4]}];
            ++valence[q[k]];
            area += 0.5 * cross2(V[q[k]], V[q[(k + 1) % 4]]);
        }
    bool once = true;
    size_t open = 0;
    for (const auto &s : sides) {
        once = once && s.second == 1;
        open += !sides.count({s.first.second, s.first.first});
    }
    size_t segments = 0;
    bool onWall = true;
    for (const auto &c : b.getBoundary().curves())
        for (int i = 0; i < c.segments; ++i, ++segments) {
            const int v = c.nodes[i], w = c.nodes[(i + 1) % c.nodes.size()];
            onWall = onWall && sides.count({v, w}) && !sides.count({w, v});
            polygon += 0.5 * cross2(V[v], V[w]);
        }
    const long edges = (sides.size() + open) / 2;
    const long euler = static_cast<long>(V.size()) - edges + static_cast<long>(Q.size());

    for (size_t v = walls; v < V.size(); ++v) e.irregular += valence[v] != 4;
    std::vector<int> elements(T.points().size(), 0);
    for (const auto &q : R.quads()) for (const int v : q) ++elements[v];
    for (const auto &t : R.triangles()) for (const int v : t) ++elements[v];
    int promised = static_cast<int>(R.triangles().size());
    for (size_t v = b.getSeeds().nodes().size(); v < elements.size(); ++v) promised += elements[v] > 0 && elements[v] != 4;

    if (Q.size() != 4 * R.quads().size() + 3 * R.triangles().size()) e.fault = "split: element count";
    else if (!once) e.fault = "split: not conforming";
    else if (!onWall || open != segments) e.fault = "split: boundary is not dS";
    else if (euler != T.report().euler) e.fault = "split: Euler number";
    else if (std::fabs(area - polygon) > 1e-9 * polygon) e.fault = "split: does not cover";
    else if (e.irregular != promised) e.fault = "split: irregular nodes";
    else if (b.hasSmoothedMesh() && b.getTMOPReport().invertedAfter > 0) e.fault = "inverted after smoothing";
    return e;
}

bool writeOBJ(const std::vector<Point> &P, const std::vector<std::array<int, 4>> &quads,
              const std::vector<Triangle> &triangles, const std::string &path) {
    std::ofstream out(path);
    out << std::setprecision(12);
    for (const Point &p : P) out << "v " << p[0] << ' ' << p[1] << " 0\n";
    for (const auto &q : quads) out << "f " << q[0] + 1 << ' ' << q[1] + 1 << ' ' << q[2] + 1 << ' ' << q[3] + 1 << '\n';
    for (const auto &t : triangles) out << "f " << t[0] + 1 << ' ' << t[1] + 1 << ' ' << t[2] + 1 << '\n';
    return static_cast<bool>(out);
}

// ---------------------------------------------------------------------------
// --selftest: domains whose lattice is known, and the two search structures
// against exhaustive search.
// ---------------------------------------------------------------------------
namespace selftest {

int failures = 0;

void check(bool ok, const std::string &what, const std::string &detail = "") {
    std::cout << (ok ? "  ok    " : "  FAIL  ") << what << (detail.empty() ? "" : "  (" + detail + ")") << '\n';
    failures += !ok;
}

// [0, w] x [0, h] in n x m cells of two triangles, those `inside` rejects by
// their cell's centre left out, turned by `angle`.
std::shared_ptr<Mesh> grid(int n, int m, double w, double h, double angle,
                           const std::function<bool(double, double)> &inside) {
    std::vector<int> id((n + 1) * (m + 1), -1);
    std::vector<Point> V;
    std::vector<Triangle> T;
    auto vertex = [&](int i, int j) {
        int &v = id[j * (n + 1) + i];
        if (v < 0) {
            v = static_cast<int>(V.size());
            const double x = w * i / n, y = h * j / m;
            V.push_back({x * std::cos(angle) - y * std::sin(angle), x * std::sin(angle) + y * std::cos(angle)});
        }
        return v;
    };
    for (int j = 0; j < m; ++j)
        for (int i = 0; i < n; ++i) {
            if (!inside(w * (i + 0.5) / n, h * (j + 0.5) / m)) continue;
            const int a = vertex(i, j), b = vertex(i + 1, j), c = vertex(i + 1, j + 1), d = vertex(i, j + 1);
            if ((i + j) % 2) { T.push_back({a, b, c}); T.push_back({a, c, d}); }
            else { T.push_back({a, b, d}); T.push_back({b, c, d}); }
        }
    return std::make_shared<Mesh>(V, T);
}

bool whole(double, double) { return true; }

Eigen::VectorXcd constantField(const Mesh &m, double angle) {
    return Eigen::VectorXcd::Constant(static_cast<Eigen::Index>(m.vertices.size()), std::polar(1.0, 4.0 * angle));
}

// Every point of the lattice of pitch s inside the shape, once, and no other.
void checkLattice(const std::string &name, std::shared_ptr<Mesh> m, double angle, double s, int expected) {
    BLOOM::Options o;
    o.sizes.assign(m->vertices.size(), s);
    BLOOM b(m, o);
    b.run(constantField(*m, angle));
    double worst = 0.0;
    for (const auto &n : b.getPacking().nodes()) {
        const double x = n.p[0] * std::cos(angle) + n.p[1] * std::sin(angle);
        const double y = -n.p[0] * std::sin(angle) + n.p[1] * std::cos(angle);
        worst = std::max({worst, std::fabs(x / s - std::round(x / s)), std::fabs(y / s - std::round(y / s))});
    }
    const int got = static_cast<int>(b.getPacking().nodes().size());
    check(got == expected && worst < 1e-9, name + ": exactly the square lattice",
          std::to_string(got) + " of " + std::to_string(expected) + " points");
    // Every cell of it is one square quad, whichever diagonal Delaunay drew.
    const Elements e = inspect(b);
    const auto &R = b.getRecombination();
    check(e.fault.empty() && R.triangles().empty() && e.minQuality > 1.0 - 1e-6,
          name + ": every cell a square quad", std::to_string(R.quads().size()) + " quads" + (e.fault.empty() ? "" : ", " + e.fault));
}

// The same shapes in all-quad mode: packed at 2 s, so that the split mesh is the
// lattice of pitch s itself and smoothing it moves nothing.
void checkAllQuad(const std::string &name, std::shared_ptr<Mesh> m, double angle, double s, int expected) {
    BLOOM::Options o;
    o.sizes.assign(m->vertices.size(), s);
    o.allQuad = true;
    BLOOM b(m, o);
    b.run(constantField(*m, angle));
    double worst = 0.0, moved = 0.0;
    const auto &V = b.getSplit().vertices();
    for (size_t i = 0; i < V.size(); ++i) {
        const double x = V[i][0] * std::cos(angle) + V[i][1] * std::sin(angle);
        const double y = -V[i][0] * std::sin(angle) + V[i][1] * std::cos(angle);
        worst = std::max({worst, std::fabs(x / s - std::round(x / s)), std::fabs(y / s - std::round(y / s))});
        moved = std::max(moved, normP(b.getSmoothedMesh().vertices[i] - V[i]) / s);
    }
    const AllQuad e = inspectSplit(b);
    check(static_cast<int>(V.size()) == expected && worst < 1e-9 && moved < 1e-6 && e.irregular == 0 && e.fault.empty(),
          name + ": all-quad, the same lattice, and TMOP leaves it be",
          std::to_string(b.getSplit().quads().size()) + " quads" + (e.fault.empty() ? "" : ", " + e.fault));
}

// The solver against every matching there is, on small random graphs: sparse
// and dense, costs with many ties and with few, perfect or not, and with a
// price on leaving a vertex out. Then larger ones by the certificate alone.
void testMatching() {
    std::mt19937 rng(3);
    auto upTo = [&](int k) { return static_cast<int>(rng() % static_cast<unsigned>(k)); };
    int wrong = 0, uncertified = 0, imperfect = 0;
    const int trials = 20000;
    for (int trial = 0; trial < trials; ++trial) {
        const int n = 1 + upTo(11), density = 15 + upTo(85), range = trial % 2 ? 4 : 1000;
        std::vector<bloom::MinCostMatching::Edge> E;
        std::vector<std::vector<long>> c(n, std::vector<long>(n, -1));
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                if (upTo(100) < density) { c[i][j] = upTo(range); E.push_back({j, i, c[i][j]}); }
        std::shuffle(E.begin(), E.end(), rng);
        const long price = trial % 3 ? -1 : upTo(range);
        const long out = price < 0 ? 1000000 : price;
        std::vector<long> best(size_t(1) << n, 0);
        for (size_t s = 1; s < best.size(); ++s) {
            int i = 0;
            while (!(s >> i & 1)) ++i;
            best[s] = best[s ^ (size_t(1) << i)] + out;
            for (int j = i + 1; j < n; ++j)
                if ((s >> j & 1) && c[i][j] >= 0) best[s] = std::min(best[s], best[s ^ (size_t(1) << i) ^ (size_t(1) << j)] + c[i][j]);
        }
        const bloom::MinCostMatching M(n, E, price);
        wrong += M.cost() + out * M.unmatched() != best.back();
        uncertified += !M.certified();
        imperfect += M.unmatched() > n % 2;
    }
    check(wrong == 0 && uncertified == 0, "matching: the optimum of every small graph, and proved so",
          std::to_string(trials) + " graphs, " + std::to_string(imperfect) + " with no perfect matching");

    uncertified = 0;
    for (int trial = 0; trial < 60; ++trial) {
        const int n = 200 + upTo(400), degree = 2 + upTo(6), range = trial % 2 ? 5 : 100000;
        std::vector<bloom::MinCostMatching::Edge> E;
        for (int i = 0; i < n * degree / 2; ++i) {
            const int a = upTo(n), b = trial % 3 ? upTo(n) : std::min(n - 1, a + 1 + upTo(6));
            if (a != b) E.push_back({a, b, upTo(range)});
        }
        uncertified += !bloom::MinCostMatching(n, E, trial % 4 ? -1 : range / 3).certified();
    }
    check(uncertified == 0, "matching: 60 graphs of up to 600 vertices proved optimal");
}

void testIndex() {
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    // Clustered by the cube, so cells split many levels deep in one corner.
    bloom::PointIndex index({0.0, 0.0}, {1.0, 1.0}, 0.2);
    int wrong = 0, queries = 0;
    for (int i = 0; i < 4000; ++i) {
        index.insert({std::pow(U(rng), 3.0), std::pow(U(rng), 3.0)});
        const Point c{U(rng) * U(rng), U(rng) * U(rng)};
        const double r = 0.3 * std::pow(U(rng), 3.0);
        int visited = 0, truth = 0;
        index.any(c, r, [&](int) { ++visited; return false; });
        for (const Point &p : index.points()) truth += std::fabs(p[0] - c[0]) <= r && std::fabs(p[1] - c[1]) <= r;
        wrong += visited != truth;
        ++queries;
    }
    for (int i = 0; i < 50; ++i) index.insert({0.5, 0.5});   // the depth limit
    int same = 0;
    index.any({0.5, 0.5}, 1e-9, [&](int) { ++same; return false; });
    check(wrong == 0 && same == 50, "point index: every box query agrees with a scan of all points",
          std::to_string(queries) + " queries");
}

// On a square with a square hole: a walk succeeds exactly when the segment
// misses the hole and ends in the domain.
void testWalk() {
    const auto m = grid(30, 30, 3.0, 3.0, 0.0, [](double x, double y) { return !(x > 1 && x < 2 && y > 1 && y < 2); });
    const bloom::FrameField F(*m, constantField(*m, 0.0), std::vector<double>(m->vertices.size(), 0.1), 0.15);
    const TriangleLocator locator(*m);
    std::mt19937 rng(11);
    std::uniform_real_distribution<double> U(-0.2, 3.2);
    int wrong = 0, blocked = 0, reached = 0;
    for (int i = 0; i < 20000; ++i) {
        const Point a{U(rng), U(rng)}, b{U(rng), U(rng)};
        const int t = locator.locate(a);
        if (t < 0) continue;
        // Liang-Barsky against the hole.
        double t0 = 0.0, t1 = 1.0;
        const Point d = b - a;
        for (int k = 0; k < 2; ++k) {
            const double u = (1.0 - a[k]) / d[k], v = (2.0 - a[k]) / d[k];
            t0 = std::max(t0, std::min(u, v));
            t1 = std::min(t1, std::max(u, v));
        }
        const bool sees = t0 >= t1 && b[0] >= 0 && b[0] <= 3 && b[1] >= 0 && b[1] <= 3;
        const int at = F.walk(t, a, b);
        // The right triangle, not just some triangle: its barycentrics hold b.
        bool holds = at >= 0;
        if (holds) {
            const Triangle &T = m->triangles[at];
            for (int k = 0; k < 3; ++k)
                holds = holds && cross2(m->vertices[T[(k + 1) % 3]] - m->vertices[T[k]], b - m->vertices[T[k]]) > -1e-9;
        }
        wrong += sees != holds || (at >= 0) != sees;
        (sees ? reached : blocked)++;
    }
    check(wrong == 0, "walk: succeeds exactly when the segment stays in the domain",
          std::to_string(reached) + " reached, " + std::to_string(blocked) + " blocked");

    // From mesh vertices, through mesh vertices and along mesh edges: every
    // degenerate case at once. The hole's corner (1, 1) sees all but the hole.
    int v = -1;
    for (size_t i = 0; i < m->vertices.size(); ++i)
        if (normP(m->vertices[i] - Point{1.0, 1.0}) < 1e-12) v = static_cast<int>(i);
    int bad = 0;
    for (int i = -9; i <= 9; ++i)
        for (int j = -9; j <= 9; ++j) {
            if (!i && !j) continue;
            const bool sees = !(i > 0 && j > 0);
            bad += (F.walkFromVertex(v, {1.0 + 0.1 * i, 1.0 + 0.1 * j}) >= 0) != sees;
        }
    check(bad == 0, "walk: from a reflex corner, through vertices and along edges", std::to_string(bad) + " wrong");
}

void testSpacing() {
    // h from 0.02 to 0.2 across the unit square, linear in log h as the
    // interpolation is, so the exact measures are known.
    const auto m = grid(20, 20, 1.0, 1.0, 0.0, whole);
    BLOOM::Options o;
    for (const Point &p : m->vertices) o.sizes.push_back(0.02 * std::pow(10.0, p[0]));
    BLOOM b(m, o);
    b.run(constantField(*m, 0.0));
    const double exact = (1.0 / 0.02 - 1.0 / 0.2) / std::log(10.0);
    bool ok = b.getBoundary().curves().size() == 4;
    double share = 0.0;
    for (const auto &c : b.getBoundary().curves()) {
        const Point p = b.getBoundary().nodes()[c.nodes.front()].p, q = b.getBoundary().nodes()[c.nodes.back()].p;
        if (std::fabs(p[0] - q[0]) < 0.5) continue;
        ok = ok && std::fabs(c.measure - exact) < 1e-9;
        for (size_t i = 1; i < c.nodes.size(); ++i) {
            const double x0 = b.getBoundary().nodes()[c.nodes[i - 1]].p[0], x1 = b.getBoundary().nodes()[c.nodes[i]].p[0];
            const double part = std::fabs(std::pow(10.0, -x0) - std::pow(10.0, -x1)) / (0.02 * std::log(10.0));
            share = std::max(share, std::fabs(part * c.segments / exact - 1.0));
        }
    }
    check(ok && share < 1e-9, "graded sides: four curves, each segment the same share of int ds/h");
    const Quality q = measure(b);
    check(q.separation >= o.packing.k - 1e-9 && q.gap < 1.5, "graded square (h x10 across): separation and coverage",
          "separation " + std::to_string(q.separation) + ", gap " + std::to_string(q.gap));
    const Elements e = inspect(b);
    check(e.fault.empty(), "graded square: triangulated and paired",
          e.fault.empty() ? std::to_string(b.getRecombination().triangles().size()) + " triangles left, mean quality " +
                                std::to_string(e.meanQuality) : e.fault);

    for (const auto parity : {bloom::BoundaryNodes::Parity::EvenTotal, bloom::BoundaryNodes::Parity::EvenCurves}) {
        BLOOM::Options p;
        p.sizes.assign(m->vertices.size(), 1.0 / 7.0);
        p.boundary.parity = parity;
        for (int i = 0; i < 20; ++i) p.sizes[i] = 0.07;   // one side wants more than the others
        BLOOM e(m, p);
        e.run(constantField(*m, 0.0));
        bool even = e.getBoundary().nodes().size() % 2 == 0;
        if (parity == bloom::BoundaryNodes::Parity::EvenCurves)
            for (const auto &c : e.getBoundary().curves()) even = even && c.segments % 2 == 0;
        if (parity == bloom::BoundaryNodes::Parity::EvenCurves) even = even && e.getBoundary().halved().nodes().size() % 2 == 0;
        check(even, parity == bloom::BoundaryNodes::Parity::EvenTotal ? "parity: an even boundary"
                                                                      : "parity: even curves, and an even half of them");
    }

    // The all-quad mode on the graded square: smoothing is to keep the grading,
    // and one mean size for all would flatten it.
    o.allQuad = true;
    BLOOM a(m, o);
    a.run(constantField(*m, 0.0));
    const AllQuad f = inspectSplit(a);
    double worst = 1.0;
    const mesh::QuadMesh &q4 = a.getSmoothedMesh();
    for (int i = 0; i < static_cast<int>(q4.quads.size()); ++i) {
        double x = 0.0;
        for (const int v : q4.quads[i]) x += 0.25 * q4.vertices[v][0];
        const double r = std::sqrt(q4.signedArea(i)) / (0.02 * std::pow(10.0, x));
        worst = std::max({worst, r, 1.0 / r});
    }
    check(f.fault.empty() && worst < 2.0, "graded square: all-quad, and still graded after TMOP",
          f.fault.empty() ? "a quad's size is within " + std::to_string(worst) + " of h" : f.fault);
}

// A ring between two regular polygons, one background edge to a side: the
// corners of the inner one are a circle's samples or a polygon's own, and only
// their turning says which.
void testCorners() {
    for (const int n : {15, 6}) {
        std::vector<Point> V;
        std::vector<Triangle> T;
        const int layers = 6;
        for (int l = 0; l <= layers; ++l)
            for (int i = 0; i < n; ++i) V.push_back(Point{std::cos(2 * M_PI * i / n), std::sin(2 * M_PI * i / n)} * (1.0 + 0.4 * l));
        for (int l = 0; l < layers; ++l)
            for (int i = 0; i < n; ++i) {
                const int a = l * n + i, b = l * n + (i + 1) % n;
                T.push_back({a, a + n, b});
                T.push_back({b, a + n, b + n});
            }
        const auto m = std::make_shared<Mesh>(V, T);
        bloom::BoundaryNodes::Options o;
        o.parity = bloom::BoundaryNodes::Parity::EvenCurves;
        const bloom::BoundaryNodes B(*m, std::vector<double>(V.size(), 1.0), o);
        int curves = 0, segments = 0;
        for (const auto &c : B.curves())
            if (normP(B.nodes()[c.nodes[0]].p) < 1.5) { ++curves; segments += c.segments; }
        check(n == 15 ? curves == 1 && segments == 6 : curves == 6 && segments == 12,
              n == 15 ? "corners: a hole of 15 edges is a circle" : "corners: a hole of 6 edges is a hexagon",
              std::to_string(curves) + " curves, " + std::to_string(segments) + " segments");
    }
}

int run() {
    std::cout << "BLOOM self-test\n";
    testIndex();
    testWalk();
    testMatching();
    checkLattice("unit square", grid(17, 17, 1.0, 1.0, 0.0, whole), 0.0, 0.1, 121);
    checkLattice("unit square turned 0.4", grid(17, 17, 1.0, 1.0, 0.4, whole), 0.4, 0.1, 121);
    checkLattice("L-shape", grid(20, 20, 2.0, 2.0, 0.0, [](double x, double y) { return x < 1 || y < 1; }), 0.0, 0.1,
                 21 * 21 - 100);
    checkLattice("square ring", grid(30, 30, 3.0, 3.0, 0.0,
                 [](double x, double y) { return !(x > 1 && x < 2 && y > 1 && y < 2); }), 0.0, 0.1, 31 * 31 - 81);
    checkAllQuad("unit square", grid(17, 17, 1.0, 1.0, 0.0, whole), 0.0, 0.05, 441);
    checkAllQuad("L-shape", grid(20, 20, 2.0, 2.0, 0.0, [](double x, double y) { return x < 1 || y < 1; }), 0.0, 0.05,
                 41 * 41 - 400);
    checkAllQuad("square ring turned 0.4", grid(30, 30, 3.0, 3.0, 0.4,
                 [](double x, double y) { return !(x > 1 && x < 2 && y > 1 && y < 2); }), 0.4, 0.05, 61 * 61 - 361);
    testSpacing();
    testCorners();
    std::cout << (failures ? "FAILED\n" : "all passed\n");
    return failures ? 1 : 0;
}

} // namespace selftest

} // namespace

int main(int argc, char **argv) {
    BLOOM::Options options;
    std::vector<std::string> meshes;
    std::string points, triangles, splitMesh, finalMesh;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        auto next = [&]() -> std::string { return (i + 1 < argc) ? argv[++i] : ""; };
        if (a == "--selftest") return selftest::run();
        else if (a == "--h") options.spacing = std::atof(next().c_str());
        else if (a == "--all-quad") options.allQuad = true;
        else if (a == "--tmop") options.tmop.maxSweeps = std::atoi(next().c_str());
        else if (a == "--k") options.packing.k = std::atof(next().c_str());
        else if (a == "--rho") options.rhoMin = std::atof(next().c_str());
        else if (a == "--triangle-cost") options.recombination.triangleCost = std::atof(next().c_str());
        else if (a == "--points") points = next();
        else if (a == "--triangles") triangles = next();
        else if (a == "--split") splitMesh = next();
        else if (a == "--mesh") finalMesh = next();
        else if (a == "--parity") {
            const std::string p = next();
            using Parity = bloom::BoundaryNodes::Parity;
            options.boundary.parity = p == "free" ? Parity::Free : p == "curves" ? Parity::EvenCurves : Parity::EvenTotal;
        }
        else meshes.push_back(a);
    }
    if (meshes.empty()) {
        std::cerr << "Usage: " << argv[0] << " [--h f] [--all-quad] [--tmop n] [--k f] [--rho f] [--parity free|total|curves] "
                     "[--triangle-cost f] [--points f.csv] [--triangles f.obj] [--split f.obj] [--mesh f.obj] <mesh.obj> [more.obj ...]\n"
                     "       " << argv[0] << " --selftest\n";
        return 1;
    }
    if (meshes.size() > 1 && !(points.empty() && triangles.empty() && splitMesh.empty() && finalMesh.empty()))
        std::cerr << "note: --points/--triangles/--split/--mesh are written for one model only\n";

    std::printf("%-14s %6s %6s %5s %7s %8s %5s %7s %5s %7s %6s %6s %6s %7s %8s %6s %7s", "model", "bound", "inter",
                "sing", "min sep", "lattice", "gap", "quads", "tris", "mean q", "min q", "min J", "irreg", "pack ms",
                "Delau ms", "loose", "pair ms");
    // All of that is then about the mesh at 2 h, and this about what became of it.
    if (options.allQuad)
        std::printf(" | %6s %6s %16s %16s %6s %7s", "split", "irreg", "min J", "mean J", "sweeps", "TMOP ms");
    std::printf("\n");
    int failed = 0;
    for (const std::string &path : meshes) {
        std::string name = path.substr(path.find_last_of('/') + 1);
        name = name.substr(0, name.find_last_of('.'));
        try {
            const auto mesh = std::make_shared<Mesh>(path);
            ZIPLINE zipline(mesh);
            zipline.finishField();
            BLOOM b(mesh, options);
            const auto t0 = std::chrono::steady_clock::now();
            b.run(zipline.getField().u_k);
            const auto &T = b.getTriangulation().report();
            const auto &R = b.getRecombination();
            const auto &S = b.getTMOPReport();
            const double packing = seconds(t0) - T.seconds - R.report().seconds - S.seconds -
                                   (options.allQuad ? b.getSplit().report().seconds : 0.0);
            const Quality q = measure(b);
            const Elements e = inspect(b);
            const AllQuad a = options.allQuad ? inspectSplit(b) : AllQuad();
            const auto &r = b.getPacking().report();
            const std::string fault = q.separation < options.packing.k * (1.0 - 1e-9) ? "points too close"
                                      : e.fault.empty() ? a.fault : e.fault;
            failed += !fault.empty();
            std::printf("%-14s %6d %6d %5zu %7.3f %7.1f%% %5.2f %7zu %5zu %7.3f %6.3f %6.3f %6d %7.1f %8.1f %6d %7.1f",
                        name.c_str(), r.boundary, r.interior, zipline.getField().singularTriangles.size(), q.separation,
                        100.0 * q.lattice, q.gap, R.quads().size(), R.triangles().size(), e.meanQuality, e.minQuality,
                        e.minJacobian, e.irregular, 1e3 * packing, 1e3 * T.seconds, R.report().startUnmatched,
                        1e3 * R.report().seconds);
            if (options.allQuad) std::printf(" | %6zu %6d", b.getSplit().quads().size(), a.irregular);
            if (b.hasSmoothedMesh())
                std::printf(" %6.3f -> %6.3f %6.3f -> %6.3f %6d %7.0f", S.minScaledJacobianBefore, S.minScaledJacobianAfter,
                            S.meanScaledJacobianBefore, S.meanScaledJacobianAfter, S.sweeps, 1e3 * S.seconds);
            std::printf("%s%s\n", T.outside ? "  points outside" : "", fault.empty() ? "" : ("  FAIL: " + fault).c_str());
            if (meshes.size() == 1) {
                const auto &P = b.getTriangulation().points();
                const bool split = options.allQuad;
                const std::vector<Point> &F = b.hasSmoothedMesh() ? b.getSmoothedMesh().vertices : split ? b.getSplit().vertices() : P;
                if ((!points.empty() && !writePoints(b, points)) ||
                    (!triangles.empty() && !writeOBJ(P, {}, b.getTriangulation().triangles(), triangles)) ||
                    (split && !splitMesh.empty() && !writeOBJ(b.getSplit().vertices(), b.getSplit().quads(), {}, splitMesh)) ||
                    (!finalMesh.empty() && !(split ? writeOBJ(F, b.getSplit().quads(), {}, finalMesh)
                                                   : writeOBJ(P, R.quads(), R.triangles(), finalMesh)))) {
                    std::cerr << "could not write an output file\n";
                    ++failed;
                }
            }
        } catch (const std::exception &e) {
            std::printf("%-14s FAIL  %s\n", name.c_str(), e.what());
            ++failed;
        }
    }
    return failed ? 1 : 0;
}
