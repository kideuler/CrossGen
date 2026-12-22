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

Recombination::Recombination(const Triangulation &T, const Options &options) {
    const auto start = std::chrono::steady_clock::now();
    // The solver works in integers. The guide's thousandths would do, but finer
    // steps cost nothing and tell more near-square cells apart.
    constexpr double kUnit = 1e6;
    // Two triangles side by side on a straight wall make a quad with a corner of
    // 180 degrees, and rounding makes it a hair convex as often as not. That is
    // a triangle with a fourth node on its side, and no smoothing can open it.
    constexpr double kFlat = 1e-6;

    const auto &tri = T.triangles();
    const auto &P = T.points();
    std::vector<MinCostMatching::Edge> edges;
    std::vector<std::array<int, 4>> quadOf;
    std::vector<double> qualityOf;
    for (int t = 0; t < static_cast<int>(tri.size()); ++t)
        for (int k = 0; k < 3; ++k) {
            const int o = T.neighbours()[t][k];
            if (o < t) continue;
            // t = (a, b, c) and o = (b, a, d) make (a, d, b, c).
            const int a = tri[t][k], b = tri[t][(k + 1) % 3], c = tri[t][(k + 2) % 3];
            const int d = tri[o][0] + tri[o][1] + tri[o][2] - a - b;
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
