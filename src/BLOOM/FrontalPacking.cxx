#include "BLOOM/FrontalPacking.hxx"

#include <algorithm>
#include <cmath>
#include <limits>

#include "BLOOM/PointIndex.hxx"

namespace bloom {

FrontalPacking::FrontalPacking(const FrameField &field, const std::vector<BoundaryNodes::Node> &seeds,
                               const Options &options) {
    if (seeds.empty()) return;
    Point lo = seeds.front().p, hi = lo;
    for (const auto &s : seeds)
        for (int a = 0; a < 2; ++a) {
            lo[a] = std::min(lo[a], s.p[a]);
            hi[a] = std::max(hi[a], s.p[a]);
        }

    // A cell as wide as half the widest query box, so a query on a uniform size
    // field reads at most nine.
    PointIndex index(lo, hi, std::sqrt(2.0) * options.k * field.maxSize());

    for (const auto &s : seeds) {
        Node n;
        n.p = s.p;
        n.frame = field.at(s.triangle, s.p);
        nodes_.push_back(n);
        index.insert(s.p);
    }
    report_.boundary = static_cast<int>(seeds.size());

    // The four proposals of node `parent` from a frame of its; reach(x) is the
    // triangle holding x if the way there is clear, else -1.
    auto propose = [&](size_t parent, const Frame &frame, auto &&reach) {
        const Point p = nodes_[parent].p, d1 = frame.d1, d2 = frame.d2();
        for (const Point &s : {d1, d1 * -1.0, d2, d2 * -1.0}) {
            const Point c0 = p + s * frame.h;
            const int t0 = reach(c0);
            const double spacing = t0 < 0 ? frame.h : 0.5 * (frame.h + field.at(t0, c0).h);
            const Point c = p + s * spacing;
            const int t = spacing == frame.h ? t0 : reach(c);
            if (t < 0) { ++report_.outside; continue; }

            Frame f = field.at(t, c);
            if (!f.reliable) f.d1 = d1;
            const double r = options.k * f.h;
            // The axis-aligned box about the turned square.
            const double box = r * (std::fabs(f.d1[0]) + std::fabs(f.d1[1]));
            if (index.any(c, box,
                          [&](int q) { return linf(c - index.points()[q], f.d1) < r; })) {
                ++report_.excluded;
                continue;
            }
            const Point a = f.d1 * (0.5 * f.h), b = f.d2() * (0.5 * f.h);
            if (field.walk(t, c, c + a) < 0 || field.walk(t, c, c - a) < 0 || field.walk(t, c, c + b) < 0 ||
                field.walk(t, c, c - b) < 0) {
                ++report_.nearWall;
                continue;
            }

            Node n;
            n.p = c;
            n.frame = f;
            n.parent = static_cast<int>(parent);
            n.layer = nodes_[parent].layer + 1;
            nodes_.push_back(n);
            index.insert(c);
            ++report_.interior;
            report_.inherited += !f.reliable;
            report_.layers = std::max(report_.layers, n.layer);
        }
    };

    for (size_t i = 0; i < seeds.size(); ++i) {
        const BoundaryNodes::Node &s = seeds[i];
        if (s.vertex >= 0) {
            for (const std::vector<int> &sector : field.sectors(s.vertex))
                propose(i, field.at(sector.front(), s.p),
                        [&](const Point &x) { return field.walkFromVertex(s.vertex, sector, x); });
        } else {
            for (const int side : {s.triangle, s.across})
                if (side >= 0)
                    propose(i, field.at(side, s.p), [&](const Point &x) { return field.walk(side, s.p, x); });
        }
    }
    // nodes_ is its own queue: points are appended as they are accepted, and
    // everything before `head` has had its turn.
    for (size_t head = seeds.size(); head < nodes_.size(); ++head) {
        const Node n = nodes_[head];
        propose(head, n.frame, [&](const Point &x) { return field.walk(n.frame.triangle, n.p, x); });
    }
}

} // namespace bloom
