#include "viewer/Geometry.hxx"

#include <algorithm>
#include <cmath>

namespace viewer {

Bounds computeBounds(const Mesh &m) {
    Bounds b;
    bool first = true;
    for (const auto &p : m.vertices) {
        if (first) {
            b.minx = b.maxx = p[0];
            b.miny = b.maxy = p[1];
            first = false;
            continue;
        }
        b.minx = std::min(b.minx, p[0]);
        b.maxx = std::max(b.maxx, p[0]);
        b.miny = std::min(b.miny, p[1]);
        b.maxy = std::max(b.maxy, p[1]);
    }
    if (first) {
        b.minx = b.miny = 0;
        b.maxx = b.maxy = 1;
    }
    return b;
}

Point triangleCentroid(const Mesh &m, const Triangle &t) {
    const Point &a = m.vertices[t[0]];
    const Point &b = m.vertices[t[1]];
    const Point &c = m.vertices[t[2]];
    return Point{(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0};
}

double averageTriangleEdgeLength(const Mesh &m) {
    if (m.triangles.empty()) return 1.0;

    auto elen = [&](const Point &p, const Point &q) {
        double dx = q[0] - p[0];
        double dy = q[1] - p[1];
        return std::sqrt(dx * dx + dy * dy);
    };

    double sum = 0.0;
    for (const auto &t : m.triangles) {
        const Point &a = m.vertices[t[0]];
        const Point &b = m.vertices[t[1]];
        const Point &c = m.vertices[t[2]];
        double l0 = elen(a, b);
        double l1 = elen(b, c);
        double l2 = elen(c, a);
        sum += (l0 + l1 + l2) / 3.0;
    }

    return sum / static_cast<double>(m.triangles.size());
}

bool encloses(const std::vector<Point> &outline, const Point &c) {
    int wind = 0;
    for (size_t i = 0; i < outline.size(); ++i) {
        const Point &a = outline[i], &b = outline[(i + 1) % outline.size()];
        if (a[1] <= c[1]) {
            if (b[1] > c[1] && cross2(b - a, c - a) > 0.0) ++wind;
        } else if (b[1] <= c[1] && cross2(b - a, c - a) < 0.0) {
            --wind;
        }
    }
    return wind != 0;
}

std::vector<int> trianglesWithoutBlock(const Mesh &m, const BlockDecomposition &decomp) {
    std::vector<Point> centroids;
    centroids.reserve(m.triangles.size());
    for (const Triangle &t : m.triangles) centroids.push_back(triangleCentroid(m, t));

    std::vector<char> covered(centroids.size(), 0);
    for (const BlockDecomposition::Block &b : decomp.blocks) {
        std::vector<Point> outline;
        for (int s = 0; s < 4; ++s) {
            std::vector<Point> side = decomp.edges[b.edges[s]].points;
            if (side.empty()) continue;
            if (b.flip[s]) std::reverse(side.begin(), side.end());
            outline.insert(outline.end(), side.begin(), side.end() - 1);
        }
        if (outline.size() < 3) continue;
        Point lo = outline[0], hi = outline[0];
        for (const Point &p : outline)
            for (int k = 0; k < 2; ++k) {
                lo[k] = std::min(lo[k], p[k]);
                hi[k] = std::max(hi[k], p[k]);
            }
        for (size_t t = 0; t < centroids.size(); ++t) {
            const Point &c = centroids[t];
            if (covered[t] || c[0] < lo[0] || c[0] > hi[0] || c[1] < lo[1] || c[1] > hi[1]) continue;
            covered[t] = encloses(outline, c);
        }
    }
    std::vector<int> without;
    for (size_t t = 0; t < covered.size(); ++t)
        if (!covered[t]) without.push_back(static_cast<int>(t));
    return without;
}

std::vector<DomainCurve> domainCurves(const geom::PlanarDomain &domain) {
    std::vector<DomainCurve> curves;
    std::vector<geom::Edge> edges;   // edges[i] is what curves[i] samples
    for (const geom::PlanarDomain::Region &region : domain.regions()) {
        for (const geom::Edge &e : region.face.edges()) {
            const auto seen = std::find_if(edges.begin(), edges.end(),
                                           [&](const geom::Edge &o) { return o.isSame(e); });
            if (seen != edges.end()) {
                curves[seen - edges.begin()].otherMaterial = region.material;
                continue;
            }
            DomainCurve c;
            c.material = region.material;
            // By length, in a frame where the model is 2 across: round to the eye,
            // and no piece so short that the smoothing of its ends fades the line.
            const int pieces = e.kind() == geom::CurveKind::Line
                                   ? 1
                                   : std::clamp(static_cast<int>(std::ceil(e.length() / 0.025)), 16, 256);
            const double u0 = e.parameterBegin(), u1 = e.parameterEnd();
            for (int i = 0; i <= pieces; ++i) {
                const geom::Vec<3> p = e.evaluate(u0 + (u1 - u0) * i / pieces);
                c.points.push_back(Point{p[0], p[1]});
            }
            curves.push_back(std::move(c));
            edges.push_back(e);
        }
    }
    return curves;
}

} // namespace viewer
