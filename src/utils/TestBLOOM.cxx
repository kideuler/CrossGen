// Run BLOOM (src/BLOOM) on models: ZIPLINE's P1 cross field, dS discretised at
// the target size, and the points frontal packing grows from it.
//
//   TestBLOOM <mesh.obj>... [--h f] [--k f] [--rho f] [--parity free|total|curves] [--points f.csv]
//   TestBLOOM --selftest
//
// --h is the target edge length over the bounding box's diagonal. --points
// writes one model's points: x, y, d1, h, layer, parent, inherited.
//
// A model fails if two of its points are closer than the packing promises.
// How regular the lattice came out is printed, not asserted.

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
#include <memory>
#include <random>
#include <string>
#include <vector>

#include "BLOOM/BLOOM.hxx"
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
        check(even, parity == bloom::BoundaryNodes::Parity::EvenTotal ? "parity: an even boundary" : "parity: even curves");
    }
}

int run() {
    std::cout << "BLOOM self-test\n";
    testIndex();
    testWalk();
    checkLattice("unit square", grid(17, 17, 1.0, 1.0, 0.0, whole), 0.0, 0.1, 121);
    checkLattice("unit square turned 0.4", grid(17, 17, 1.0, 1.0, 0.4, whole), 0.4, 0.1, 121);
    checkLattice("L-shape", grid(20, 20, 2.0, 2.0, 0.0, [](double x, double y) { return x < 1 || y < 1; }), 0.0, 0.1,
                 21 * 21 - 100);
    checkLattice("square ring", grid(30, 30, 3.0, 3.0, 0.0,
                 [](double x, double y) { return !(x > 1 && x < 2 && y > 1 && y < 2); }), 0.0, 0.1, 31 * 31 - 81);
    testSpacing();
    std::cout << (failures ? "FAILED\n" : "all passed\n");
    return failures ? 1 : 0;
}

} // namespace selftest

} // namespace

int main(int argc, char **argv) {
    BLOOM::Options options;
    std::vector<std::string> meshes;
    std::string points;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        auto next = [&]() -> std::string { return (i + 1 < argc) ? argv[++i] : ""; };
        if (a == "--selftest") return selftest::run();
        else if (a == "--h") options.spacing = std::atof(next().c_str());
        else if (a == "--k") options.packing.k = std::atof(next().c_str());
        else if (a == "--rho") options.rhoMin = std::atof(next().c_str());
        else if (a == "--points") points = next();
        else if (a == "--parity") {
            const std::string p = next();
            using Parity = bloom::BoundaryNodes::Parity;
            options.boundary.parity = p == "free" ? Parity::Free : p == "curves" ? Parity::EvenCurves : Parity::EvenTotal;
        }
        else meshes.push_back(a);
    }
    if (meshes.empty()) {
        std::cerr << "Usage: " << argv[0] << " [--h f] [--k f] [--rho f] [--parity free|total|curves] [--points f.csv] "
                     "<mesh.obj> [more.obj ...]\n       " << argv[0] << " --selftest\n";
        return 1;
    }
    if (meshes.size() > 1 && !points.empty()) std::cerr << "note: --points is written for one model only\n";

    std::printf("%-22s %8s %8s %7s %5s %5s %7s %8s %6s %9s %9s\n", "model", "boundary", "interior", "layers", "sing",
                "inh.", "min sep", "lattice", "gap", "field ms", "BLOOM ms");
    int failed = 0;
    for (const std::string &path : meshes) {
        const std::string name = path.substr(path.find_last_of('/') + 1);
        try {
            const auto mesh = std::make_shared<Mesh>(path);
            auto t0 = std::chrono::steady_clock::now();
            ZIPLINE zipline(mesh);
            zipline.finishField();
            const double fieldTime = seconds(t0);
            BLOOM b(mesh, options);
            t0 = std::chrono::steady_clock::now();
            b.run(zipline.getField().u_k);
            const double time = seconds(t0);
            const Quality q = measure(b);
            const auto &r = b.getPacking().report();
            const bool ok = q.separation >= options.packing.k * (1.0 - 1e-9);
            failed += !ok;
            std::printf("%-22s %8d %8d %7d %5zu %5d %7.3f %7.1f%% %6.2f %9.0f %9.2f%s\n", name.c_str(), r.boundary,
                        r.interior, r.layers, zipline.getField().singularTriangles.size(), r.inherited, q.separation,
                        100.0 * q.lattice, q.gap, 1e3 * fieldTime, 1e3 * time, ok ? "" : "  FAIL");
            if (meshes.size() == 1 && !points.empty() && !writePoints(b, points)) {
                std::cerr << "could not write " << points << '\n';
                ++failed;
            }
        } catch (const std::exception &e) {
            std::printf("%-22s FAIL  %s\n", name.c_str(), e.what());
            ++failed;
        }
    }
    return failed ? 1 : 0;
}
