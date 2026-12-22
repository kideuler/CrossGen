#include "BLOOM/FrameField.hxx"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace bloom {

FrameField::FrameField(const Mesh &m, const Eigen::VectorXcd &field, const std::vector<double> &sizes, double rho)
    : mesh(&m), rhoMin(rho) {
    const size_t nV = m.vertices.size();
    if (static_cast<size_t>(field.size()) != nV || sizes.size() != nV)
        throw std::invalid_argument("bloom::FrameField: the field and the sizes need one value per mesh vertex");

    u.resize(nV);
    logH.assign(nV, 0.0);
    for (size_t v = 0; v < nV; ++v) u[v] = {field[v].real(), field[v].imag()};

    hMin = std::numeric_limits<double>::infinity();
    cells.resize(m.triangles.size());
    for (size_t t = 0; t < cells.size(); ++t) {
        Cell &c = cells[t];
        c.v = m.triangles[t];
        c.nb = m.triangleAdjacency[t];
        double twice = cross2(m.vertices[c.v[1]] - m.vertices[c.v[0]], m.vertices[c.v[2]] - m.vertices[c.v[0]]);
        if (twice < 0.0) {
            // (0, 1, 2) -> (0, 2, 1): edge 0-2 was edge 2, 2-1 was 1, 1-0 was 0.
            std::swap(c.v[1], c.v[2]);
            std::swap(c.nb[0], c.nb[2]);
            twice = -twice;
        }
        for (int k = 0; k < 3; ++k) {
            const double h = sizes[c.v[k]];
            if (!(h > 0.0) || !std::isfinite(h))
                throw std::invalid_argument("bloom::FrameField: every target size must be positive");
            c.p[k] = m.vertices[c.v[k]];
            logH[c.v[k]] = std::log(h);
            hMin = std::min(hMin, h);
            hMax = std::max(hMax, h);
        }
        c.tolerance = 1e-10 * twice;
    }
}

int FrameField::walk(int t, const Point &a, const Point &b) const {
    if (t < 0) return -1;
    const Point d = b - a;
    // A segment crosses a triangle once, so this many steps is only reached if
    // rounding has the walk circling a vertex it runs through.
    for (size_t step = 0; step <= cells.size(); ++step) {
        const Cell &c = cells[t];
        std::array<bool, 3> out;
        int count = 0, exit = -1;
        for (int k = 0; k < 3; ++k) {
            out[k] = cross2(c.p[(k + 1) % 3] - c.p[k], b - c.p[k]) < -c.tolerance;
            if (out[k]) { ++count; exit = k; }
        }
        if (count == 0) return t;
        if (count == 2) {
            // b is beyond both edges at one vertex; the segment leaves through
            // the edge on the side of that vertex it passes.
            int e = 0;
            while (!(out[e] && out[(e + 1) % 3])) ++e;
            const int f = (e + 1) % 3;                     // they meet at p[f]
            exit = cross2(d, c.p[f] - a) > 0.0 ? e : f;
        }
        t = c.nb[exit];
        if (t < 0) return -1;
    }
    return -1;
}

int FrameField::walkFromVertex(int v, const Point &b) const {
    const Point &a = mesh->vertices[v];
    const Point d = b - a;
    const auto fan = mesh->vertexTriangles.trianglesForVertex(v);
    for (const int *it = fan.first; it != fan.second; ++it) {
        const Cell &c = cells[*it];
        const int k = (c.v[0] == v) ? 0 : (c.v[1] == v) ? 1 : 2;
        const Point e0 = c.p[(k + 1) % 3] - a, e1 = c.p[(k + 2) % 3] - a;
        const double eps = 1e-12 * normP(d);
        if (cross2(e0, d) >= -eps * normP(e0) && cross2(d, e1) >= -eps * normP(e1)) return walk(*it, a, b);
    }
    return -1;   // the segment starts out of the domain
}

Frame FrameField::at(int t, const Point &x) const {
    const Cell &c = cells[t];
    const Point e1 = c.p[1] - c.p[0], e2 = c.p[2] - c.p[0], r = x - c.p[0];
    const double twice = cross2(e1, e2);
    const double l1 = cross2(r, e2) / twice, l2 = cross2(e1, r) / twice, l0 = 1.0 - l1 - l2;

    const Point w = u[c.v[0]] * l0 + u[c.v[1]] * l1 + u[c.v[2]] * l2;
    const double theta = 0.25 * std::atan2(w[1], w[0]);
    Frame f;
    f.d1 = {std::cos(theta), std::sin(theta)};
    f.h = std::exp(l0 * logH[c.v[0]] + l1 * logH[c.v[1]] + l2 * logH[c.v[2]]);
    f.reliable = normP(w) >= rhoMin;
    f.triangle = t;
    return f;
}

} // namespace bloom
