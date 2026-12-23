#include "BLOOM/Recombination.hxx"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>

#include "BLOOM/MinCostMatching.hxx"

namespace bloom {

double quadQuality(const std::array<Point, 4> &q) {
    double worst = 0.0;
    for (int i = 0; i < 4; ++i) {
        const Point a = q[(i + 1) % 4] - q[i], b = q[(i + 3) % 4] - q[i];
        const double angle = std::atan2(cross2(a, b), dotP(a, b));
        if (!(angle > 0.0)) return 0.0;
        worst = std::max(worst, std::fabs(M_PI_2 - angle));
    }
    return std::max(0.0, 1.0 - 2.0 * worst / M_PI);
}

double scaledJacobian(const std::array<Point, 4> &q) {
    double least = std::numeric_limits<double>::infinity();
    for (int i = 0; i < 4; ++i) {
        const Point a = q[(i + 1) % 4] - q[i], b = q[(i + 3) % 4] - q[i];
        least = std::min(least, cross2(a, b) / (normP(a) * normP(b)));
    }
    return least;
}

Recombination::Recombination(const Triangulation &T, const BoundaryNodes &seeds, const Options &options) {
    const auto start = std::chrono::steady_clock::now();
    // The solver works in integers. The guide's thousandths would do, but finer
    // steps cost nothing and tell more near-square cells apart.
    constexpr double kUnit = 1e6;
    // Three nodes in line, to rounding. Two such quads can meet at a node with
    // nothing else around it, each the other's half turn, and rounding can call
    // both of them convex.
    constexpr double kFlat = 1e-6;

    const auto &tri = T.triangles();
    const auto &P = T.points();
    const auto &across = T.neighbours();
    auto alone = [&](int v) { return seeds.nodes()[v].angle < 0.75 * M_PI; };
    std::vector<MinCostMatching::Edge> edges;
    std::vector<std::array<int, 4>> quadOf;
    std::vector<double> qualityOf;
    for (int t = 0; t < static_cast<int>(tri.size()); ++t)
        for (int k = 0; k < 3; ++k) {
            const int o = across[t][k];
            if (o < t) continue;
            // t = (a, b, c) and o = (b, a, d) make (a, d, b, c).
            const int a = tri[t][k], b = tri[t][(k + 1) % 3], c = tri[t][(k + 2) % 3];
            const int m = across[o][0] == t ? 0 : across[o][1] == t ? 1 : 2, d = tri[o][(m + 2) % 3];
            // Both sides at a, or at b, on dS: nothing else is there.
            if (across[t][(k + 2) % 3] < 0 && across[o][(m + 1) % 3] < 0 && !alone(a)) continue;
            if (across[t][(k + 1) % 3] < 0 && across[o][(m + 2) % 3] < 0 && !alone(b)) continue;
            const std::array<int, 4> quad{a, d, b, c};
            const double q = quadQuality({P[a], P[d], P[b], P[c]});
            if (!(q > kFlat)) continue;
            edges.push_back({t, o, std::llround(kUnit * (1.0 - q))});
            quadOf.push_back(quad);
            qualityOf.push_back(q);
        }
    report_.pairs = static_cast<int>(edges.size());

    const MinCostMatching M(static_cast<int>(tri.size()), std::move(edges),
                            options.triangleCost < 0.0 ? -1 : std::llround(kUnit * options.triangleCost));
    for (int t = 0; t < static_cast<int>(tri.size()); ++t) {
        const int e = M.edgeOf(t);
        if (e < 0) {
            triangles_.push_back(tri[t]);
        } else if (M.partner(t) > t) {
            quads_.push_back(quadOf[e]);
            quality_.push_back(qualityOf[e]);
            report_.cost += 1.0 - qualityOf[e];
        }
    }
    report_.startUnmatched = M.startUnmatched();
    report_.optimal = M.certified();
    report_.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

} // namespace bloom
