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

    logH.assign(nV, 0.0);
    std::vector<char> onInterface(nV, 0);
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
            if (c.nb[k] >= 0 && m.triangleComponent[c.nb[k]] != m.triangleComponent[t]) {
                c.nb[k] = -1;
                onInterface[c.v[k]] = onInterface[c.v[(k + 1) % 3]] = 1;
            }
            const double h = sizes[c.v[k]];
            if (!(h > 0.0) || !std::isfinite(h))
                throw std::invalid_argument("bloom::FrameField: every target size must be positive");
            c.p[k] = m.vertices[c.v[k]];
            c.u[k] = {field[c.v[k]].real(), field[c.v[k]].imag()};
            logH[c.v[k]] = std::log(h);
            hMin = std::min(hMin, h);
            hMax = std::max(hMax, h);
        }
        c.tolerance = 1e-10 * twice;
    }

    // Every side of an interface vertex on its own, as CrossField does dS: the
    // cross with an arm on the sector's bisector if the sector is an even number
    // of quads wide, and turned half a quarter from it if odd.
    for (size_t v = 0; v < nV; ++v) {
        if (!onInterface[v]) continue;
        for (const std::vector<int> &sector : sectors(static_cast<int>(v))) {
            const Cell &first = cells[sector.front()];
            const int k = first.cornerAt(static_cast<int>(v));
            const Point from = first.p[(k + 1) % 3] - first.p[k];
            double angle = 0.0;
            for (const int t : sector) {
                const Cell &c = cells[t];
                const int i = c.cornerAt(static_cast<int>(v));
                const Point a = c.p[(i + 1) % 3] - c.p[i], b = c.p[(i + 2) % 3] - c.p[i];
                angle += std::atan2(cross2(a, b), dotP(a, b));
            }
            const bool odd = angle < 0.75 * M_PI || (angle > 1.25 * M_PI && angle <= 1.75 * M_PI);
            const double turn = 4.0 * (std::atan2(from[1], from[0]) + 0.5 * angle) + (odd ? M_PI : 0.0);
            for (const int t : sector)
                cells[t].u[cells[t].cornerAt(static_cast<int>(v))] = {std::cos(turn), std::sin(turn)};
        }
    }
}

std::vector<std::vector<int>> FrameField::sectors(int v) const {
    const auto fan = mesh->vertexTriangles.trianglesForVertex(v);
    std::vector<int> left(fan.first, fan.second);
    std::vector<std::vector<int>> found;
    while (!left.empty()) {
        // Clockwise to a wall, or all the way round if there is none; then
        // counter-clockwise from there.
        int first = left.front();
        for (;;) {
            const int next = cells[first].nb[cells[first].cornerAt(v)];
            if (next < 0) break;
            first = next;
            if (first == left.front()) break;
        }
        found.emplace_back();
        for (int t = first; t >= 0;) {
            found.back().push_back(t);
            left.erase(std::find(left.begin(), left.end(), t));
            t = cells[t].nb[(cells[t].cornerAt(v) + 2) % 3];
            if (t == first) break;
        }
    }
    return found;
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

int FrameField::walkFromVertex(int v, const std::vector<int> &sector, const Point &b) const {
    const Point &a = mesh->vertices[v];
    const Point d = b - a;
    const double eps = 1e-12 * normP(d);
    for (const int t : sector) {
        const Cell &c = cells[t];
        const int k = c.cornerAt(v);
        const Point e0 = c.p[(k + 1) % 3] - a, e1 = c.p[(k + 2) % 3] - a;
        if (cross2(e0, d) >= -eps * normP(e0) && cross2(d, e1) >= -eps * normP(e1)) return walk(t, a, b);
    }
    return -1;   // the segment starts out of the sector
}

Frame FrameField::at(int t, const Point &x) const {
    const Cell &c = cells[t];
    const Point e1 = c.p[1] - c.p[0], e2 = c.p[2] - c.p[0], r = x - c.p[0];
    const double twice = cross2(e1, e2);
    const double l1 = cross2(r, e2) / twice, l2 = cross2(e1, r) / twice, l0 = 1.0 - l1 - l2;

    const Point w = c.u[0] * l0 + c.u[1] * l1 + c.u[2] * l2;
    const double theta = 0.25 * std::atan2(w[1], w[0]);
    Frame f;
    f.d1 = {std::cos(theta), std::sin(theta)};
    f.h = std::exp(l0 * logH[c.v[0]] + l1 * logH[c.v[1]] + l2 * logH[c.v[2]]);
    f.reliable = normP(w) >= rhoMin;
    f.triangle = t;
    return f;
}

} // namespace bloom
