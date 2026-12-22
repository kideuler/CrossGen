#include "BLOOM/MinCostMatching.hxx"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <utility>

namespace bloom {

MinCostMatching::MinCostMatching(int vertices, std::vector<Edge> list, std::int64_t unmatchedCost)
    : n(vertices), edges(std::move(list)) {
    std::int64_t dearest = 0;
    first.assign(n + 1, 0);
    for (Edge &e : edges) {
        if (e.u < 0 || e.v < 0 || e.u >= n || e.v >= n || e.u == e.v || e.cost < 0)
            throw std::invalid_argument("bloom::MinCostMatching: bad edge");
        e.cost *= 2;
        dearest = std::max(dearest, e.cost);
        ++first[e.u + 1];
        ++first[e.v + 1];
    }
    // An augmenting path swaps at most n / 2 edges in for as many out, so
    // matching one pair more never costs as much as this.
    limit = unmatchedCost < 0 ? (dearest + 2) * (n / 2 + 1) : 2 * unmatchedCost;

    for (int v = 0; v < n; ++v) first[v + 1] += first[v];
    around.resize(2 * edges.size());
    std::vector<int> at(first.begin(), first.end() - 1);
    for (int e = 0; e < static_cast<int>(edges.size()); ++e) {
        around[at[edges[e].u]++] = 2 * e + 1;
        around[at[edges[e].v]++] = 2 * e;
    }

    // Blossoms are odd, nested or disjoint, so there are fewer than n / 2 + 1.
    const int ids = n + n / 2 + 1;
    mate.assign(n, -1);
    y.assign(n, 0);
    z.assign(ids, 0);
    slot.resize(n);
    holder.resize(n);
    shift.assign(n, 0);
    slotOf.assign(ids, -1);
    size.assign(ids, 1);
    base.assign(ids, -1);
    parent.assign(ids, -1);
    joined.assign(ids, -1);
    child.resize(ids);
    link.resize(ids);
    label.assign(ids, Free);
    from.assign(ids, -1);
    mark.assign(ids, 0);
    for (int v = 0; v < n; ++v) slot[v] = holder[v] = slotOf[v] = base[v] = v;
    for (int b = ids - 1; b >= n; --b) spare.push_back(b);

    start();
    for (int v = 0; v < n; ++v)
        if (mate[v] < 0 && dual(v) < limit) search(v);
    for (int v = 0; v < n; ++v) y[v] = dual(v);
    shift.assign(n, 0);
}

// Every edge gives half its cost to each end, a vertex takes the least it is
// offered, and then as much more as its neighbours leave it; an edge that goes
// tight between two unmatched vertices is matched.
void MinCostMatching::start() {
    for (int v = 0; v < n; ++v) {
        y[v] = limit;
        for (int i = first[v]; i < first[v + 1]; ++i) y[v] = std::min(y[v], edges[around[i] >> 1].cost / 2);
    }
    for (int v = 0; v < n; ++v) {
        if (mate[v] >= 0) continue;
        std::int64_t most = limit;
        for (int i = first[v]; i < first[v + 1]; ++i)
            most = std::min(most, edges[around[i] >> 1].cost - y[endpoint(around[i])]);
        y[v] = most;
        for (int i = first[v]; i < first[v + 1]; ++i) {
            const int p = around[i], w = endpoint(p);
            if (mate[w] >= 0 || edges[p >> 1].cost != y[v] + y[w]) continue;
            mate[v] = p;
            mate[w] = p ^ 1;
            break;
        }
    }
    initial = static_cast<int>(std::count(mate.begin(), mate.end(), -1));
}

void MinCostMatching::push(std::int64_t time, int kind, int id) {
    heap.push_back({time, kind, id});
    std::push_heap(heap.begin(), heap.end());
}

int MinCostMatching::outermost(int v) {
    int b = holder[slot[v]];
    while (joined[b] >= 0) b = joined[b];
    for (int c = holder[slot[v]]; c != b;) {
        const int up = joined[c];
        joined[c] = b;
        c = up;
    }
    return b;
}

// Blossoms can nest thousands deep, so nothing that walks them recurses.
void MinCostMatching::leavesOf(int b, std::vector<int> &out) const {
    if (b < n) { out.push_back(b); return; }
    std::vector<int> open;
    open.push_back(b);
    while (!open.empty()) {
        const int c = open.back();
        open.pop_back();
        if (c < n) out.push_back(c);
        else open.insert(open.end(), child[c].begin(), child[c].end());
    }
}

// ---------------------------------------------------------------------------
// The clock. As it runs, y rises with it at every Outer vertex and falls at
// every Inner one, and z changes twice as fast the same way; nothing else
// moves. So a label is given by shifting the stored duals back to what they
// would have been at clock 0, and the present value is
//
//     Outer: y + clock, z + 2 clock      Inner: y - clock, z - 2 clock.
//
// Everything on the heap is a time worked out from two such lines. Nothing is
// ever taken off it early: an event is looked at again when it comes up, and
// one overtaken by events -- its ends in one blossom by now, or its slack not
// zero -- is dropped, because whatever changed it pushed a new one.
// ---------------------------------------------------------------------------
void MinCostMatching::assign(int b, Label l, int remote) {
    label[b] = l;
    from[b] = remote;
    touched.push_back(b);
    const std::int64_t back = l == Outer ? -clock : clock;
    shift[slotOf[b]] += back;
    if (b >= n) z[b] += 2 * back;
    if (l == Inner) {
        if (b >= n) push(z[b] / 2, -1, b);
    } else {
        std::vector<int> leaves;
        leavesOf(b, leaves);
        for (const int v : leaves) scan(v);
    }
}

// The events of a vertex that has just become Outer.
void MinCostMatching::scan(int v) {
    push(limit - dual(v), -2, v);
    for (int i = first[v]; i < first[v + 1]; ++i) {
        const int p = around[i], w = endpoint(p);
        if (outermost(w) == outermost(v)) continue;
        const std::int64_t gap = edges[p >> 1].cost - dual(v) - dual(w);
        if (label[outermost(w)] == Outer) push(gap / 2, 0, p);
        else if (label[outermost(w)] == Free) push(gap, 0, p);
    }
}

void MinCostMatching::search(int root) {
    clock = 0;
    done = false;
    heap.clear();
    assign(outermost(root), Outer, -1);
    while (!done) {
        // The root itself can always be left out, so the heap cannot run dry.
        std::pop_heap(heap.begin(), heap.end());
        const Event e = heap.back();
        heap.pop_back();
        clock = e.time;
        if (e.kind == -1) {
            if (parent[e.id] < 0 && label[e.id] == Inner && z[e.id] == 2 * clock) expand(e.id);
        } else if (e.kind == -2) {
            if (label[outermost(e.id)] == Outer && dual(e.id) + clock == limit) {
                flip(e.id, -1);
                done = true;
            }
        } else {
            const int v = endpoint(e.id ^ 1), w = endpoint(e.id);
            if (outermost(v) == outermost(w) || label[outermost(v)] != Outer) continue;
            const std::int64_t gap = edges[e.id >> 1].cost - dual(v) - dual(w);
            if (label[outermost(w)] == Outer && gap == 2 * clock) shrink(e.id);
            else if (label[outermost(w)] == Free && gap == clock) grow(e.id);
        }
    }
    finish();
}

// A tight edge out of the tree. Its far end is unmatched, and the search is
// over, or joins as Inner with its partner as Outer.
void MinCostMatching::grow(int p) {
    const int b = outermost(endpoint(p)), m = mate[base[b]];
    if (m < 0) {
        const int w = endpoint(p);
        flip(endpoint(p ^ 1), p);
        if (b >= n) rotate(b, w);
        mate[w] = p ^ 1;
        done = true;
        return;
    }
    assign(b, Inner, p ^ 1);
    assign(outermost(endpoint(m)), Outer, m ^ 1);
}

// A tight edge between two Outer nodes of the tree closes an odd cycle, which
// becomes one Outer node.
void MinCostMatching::shrink(int p) {
    const int e = p >> 1;
    auto up = [&](int b) { return from[b] < 0 ? -1 : outermost(endpoint(from[outermost(endpoint(from[b]))])); };

    // Where the ways to the root from the two ends meet, stepping them in turn
    // so that the cost is the cycle's length and not the tree's depth.
    ++marks;
    int s = outermost(endpoint(2 * e)), t = outermost(endpoint(2 * e + 1));
    while (s < 0 || mark[s] != marks) {
        if (s >= 0) { mark[s] = marks; s = up(s); }
        std::swap(s, t);
    }
    const int root = s;

    const int b = spare.back();
    spare.pop_back();
    std::vector<int> &kids = child[b], &ends = link[b];
    kids.clear();
    ends.clear();
    for (int c = outermost(endpoint(2 * e)); c != root; c = outermost(endpoint(from[c]))) {
        kids.push_back(c);
        ends.push_back(from[c]);
    }
    kids.push_back(root);
    std::reverse(kids.begin(), kids.end());
    std::reverse(ends.begin(), ends.end());
    ends.push_back(2 * e);
    for (int c = outermost(endpoint(2 * e + 1)); c != root; c = outermost(endpoint(from[c]))) {
        kids.push_back(c);
        ends.push_back(from[c] ^ 1);
    }

    base[b] = base[root];
    parent[b] = joined[b] = -1;
    label[b] = Outer;
    from[b] = from[root];
    z[b] = -2 * clock;   // nothing, now
    touched.push_back(b);

    size[b] = 0;
    slotOf[b] = -1;
    std::vector<int> turned;
    for (const int c : kids) {
        parent[c] = b;
        const bool inner = label[c] == Inner;
        if (c >= n) z[c] += inner ? -2 * clock : 2 * clock;   // z stops moving inside b
        label[c] = Free;
        joined[c] = b;
        size[b] += size[c];
        if (!inner) continue;
        shift[slotOf[c]] -= 2 * clock;                        // from falling to rising
        leavesOf(c, turned);
    }
    for (const int v : turned) scan(v);
}

// An Inner blossom whose dual has run out is opened. The tree goes on through
// the even way round it, from the child it came in by to the one with the base;
// the children on the odd way leave the tree in matched pairs.
void MinCostMatching::expand(int b) {
    const std::vector<int> kids = child[b], ends = link[b];
    const int count = static_cast<int>(kids.size());
    int p = from[b];
    const int entryVertex = endpoint(p ^ 1);
    label[b] = Free;
    shift[slotOf[b]] -= clock;
    dissolve(b);

    int j = static_cast<int>(std::find(kids.begin(), kids.end(), outermost(entryVertex)) - kids.begin());
    const bool forward = j & 1;                 // children 1-2, 3-4, ... are the matched pairs
    const int step = forward ? 1 : -1, side = forward ? 0 : 1;
    if (forward) j -= count;
    auto at = [&](const std::vector<int> &x, int i) { return x[i < 0 ? i + count : i]; };
    while (j != 0) {
        const int c = outermost(endpoint(p ^ 1)), m = mate[base[c]];
        assign(c, Inner, p);
        assign(outermost(endpoint(m)), Outer, m ^ 1);
        j += step;
        p = at(ends, j - side) ^ side;
        j += step;
    }
    assign(kids[0], Inner, p);

    std::vector<int> leaves;
    for (const int c : kids) {
        if (label[c] != Free) continue;
        leaves.clear();
        leavesOf(c, leaves);
        for (const int v : leaves)
            for (int i = first[v]; i < first[v + 1]; ++i) {
                const int w = endpoint(around[i]);
                if (label[outermost(w)] == Outer) push(edges[around[i] >> 1].cost - dual(v) - dual(w), 0, around[i] ^ 1);
            }
    }
}

// Outer vertex s is matched through remote endpoint p from now on, or left out
// if p is -1; every pair on the way from it to the root shifts by one.
void MinCostMatching::flip(int s, int p) {
    for (;;) {
        const int b = outermost(s);
        if (b >= n) rotate(b, s);
        mate[s] = p;
        if (from[b] < 0) return;
        const int t = outermost(endpoint(from[b]));
        const int q = from[t], w = endpoint(q ^ 1);
        if (t >= n) rotate(t, w);
        mate[w] = q;
        s = endpoint(q);
        p = q ^ 1;
    }
}

// Re-match the inside of b so that v is the vertex left over: its base. Every
// blossom around v up to b is turned to put the child holding v first, and that
// asks the same of the children passed on the way, each about the vertex its
// new edge comes in at. The order does not matter: turning one writes only the
// edges between its own children.
void MinCostMatching::rotate(int b, int v) {
    std::vector<std::pair<int, int>> open(1, {b, v});
    while (!open.empty()) {
        const std::pair<int, int> next = open.back();
        open.pop_back();
        const int stop = parent[next.first];
        for (int c = next.second, o = parent[c]; o != stop; c = o, o = parent[o]) {
            std::vector<int> &kids = child[o], &ends = link[o];
            const int count = static_cast<int>(kids.size());
            const int i = static_cast<int>(std::find(kids.begin(), kids.end(), c) - kids.begin());
            const bool forward = i & 1;
            const int step = forward ? 1 : -1, side = forward ? 0 : 1;
            int j = forward ? i - count : i;
            auto at = [&](const std::vector<int> &x, int k) { return x[k < 0 ? k + count : k]; };
            while (j != 0) {
                j += step;
                const int p = at(ends, j - side) ^ side;
                if (at(kids, j) >= n) open.push_back({at(kids, j), endpoint(p)});
                j += step;
                if (at(kids, j) >= n) open.push_back({at(kids, j), endpoint(p ^ 1)});
                mate[endpoint(p)] = p ^ 1;
                mate[endpoint(p ^ 1)] = p;
            }
            std::rotate(kids.begin(), kids.begin() + i, kids.end());
            std::rotate(ends.begin(), ends.begin() + i, ends.end());
            base[o] = next.second;
        }
    }
}

// Move the vertices under c to slot k, their duals unchanged.
void MinCostMatching::move(int c, int k) {
    std::vector<int> leaves;
    leavesOf(c, leaves);
    for (const int v : leaves) {
        y[v] += shift[slot[v]] - shift[k];
        slot[v] = k;
    }
}

// Take the outermost blossom b apart. Its largest child keeps its slot, so only
// the vertices of the others are touched.
void MinCostMatching::dissolve(int b) {
    if (slotOf[b] >= 0) {
        int large = child[b][0];
        for (const int c : child[b]) if (size[c] > size[large]) large = c;
        for (const int c : child[b]) {
            if (c == large) continue;
            const int k = spareSlots.back();
            spareSlots.pop_back();
            shift[k] = 0;
            move(c, k);
            holder[k] = c;
            slotOf[c] = k;
        }
        holder[slotOf[b]] = large;
        slotOf[large] = slotOf[b];
        slotOf[b] = -1;
    }
    for (const int c : child[b]) parent[c] = -1;
    child[b].clear();
    link[b].clear();
    spare.push_back(b);
}

// Write the duals and the outermost blossoms back as of now, and take the
// labels off. An outermost blossom whose dual is nothing constrains nothing and
// is dissolved: kept, a later search that enters it as Inner would have to open
// it first.
void MinCostMatching::finish() {
    // The slots first: each rose or fell with whatever it ended up in.
    std::vector<int> tops;
    for (const int t : touched) {
        if (label[t] != Free) {
            const std::int64_t forward = label[t] == Outer ? clock : -clock;
            if (t >= n) z[t] += 2 * forward;
            if (slotOf[t] >= 0) shift[slotOf[t]] += forward;
            tops.push_back(t);
            label[t] = Free;
        } else if (joined[t] >= 0 && slotOf[t] >= 0) {
            shift[slotOf[t]] += clock;   // inside an Outer blossom of this search
            joined[t] = -1;
        }
    }
    for (const int t : touched) joined[t] = -1;
    touched.clear();

    std::vector<int> open, pieces;
    for (const int t : tops) {
        open.assign(1, t);
        while (!open.empty()) {
            const int b = open.back();
            open.pop_back();
            if (b >= n && z[b] == 0) {
                open.insert(open.end(), child[b].begin(), child[b].end());
                dissolve(b);
                continue;
            }
            if (slotOf[b] >= 0) continue;
            // Made by this search: the pieces below it that have slots go into
            // the largest one's.
            pieces.assign(1, b);
            int large = -1;
            for (size_t i = 0; i < pieces.size(); ++i) {
                const int c = pieces[i];
                if (slotOf[c] < 0) pieces.insert(pieces.end(), child[c].begin(), child[c].end());
                else if (large < 0 || size[c] > size[large]) large = c;
            }
            const int k = slotOf[large];
            for (const int c : pieces) {
                if (slotOf[c] < 0) continue;
                if (c != large) { move(c, k); spareSlots.push_back(slotOf[c]); }
                slotOf[c] = -1;
            }
            holder[k] = b;
            slotOf[b] = k;
        }
    }
}

int MinCostMatching::unmatched() const { return static_cast<int>(std::count(mate.begin(), mate.end(), -1)); }

std::int64_t MinCostMatching::cost() const {
    std::int64_t twice = 0;
    for (int v = 0; v < n; ++v)
        if (mate[v] >= 0) twice += edges[mate[v] >> 1].cost / 2;
    return twice / 2;
}

bool MinCostMatching::certified() const {
    // A matching: every matched vertex's partner agrees.
    for (int v = 0; v < n; ++v) {
        if (y[v] > limit) return false;
        if (mate[v] < 0) {
            if (y[v] != limit) return false;
        } else if (endpoint(mate[v] ^ 1) != v || mate[endpoint(mate[v])] != (mate[v] ^ 1)) {
            return false;
        }
    }
    // The blossoms as a forest, parents before children, cut into heavy paths:
    // the smallest blossom around both ends of an edge is then a few steps up
    // however deep they nest.
    const int ids = static_cast<int>(parent.size());
    std::vector<int> order;
    for (int b = 0; b < ids; ++b)
        if (parent[b] < 0 && (b < n || !child[b].empty())) order.push_back(b);
    for (size_t i = 0; i < order.size(); ++i)
        if (order[i] >= n) order.insert(order.end(), child[order[i]].begin(), child[order[i]].end());
    std::vector<int> weight(ids, 0), heavy(ids, -1), head(ids), depth(ids, 0), inside(ids, 0);
    std::vector<std::int64_t> around_z(ids, 0);   // z summed from b outwards
    for (size_t i = order.size(); i-- > 0;) {
        const int b = order[i], o = parent[b];
        if (b < n) weight[b] = 1;
        if (o < 0) continue;
        weight[o] += weight[b];
        if (heavy[o] < 0 || weight[b] > weight[heavy[o]]) heavy[o] = b;
    }
    for (const int b : order) {
        const int o = parent[b];
        head[b] = o >= 0 && heavy[o] == b ? head[o] : b;
        depth[b] = o < 0 ? 0 : depth[o] + 1;
        around_z[b] = (b < n ? 0 : z[b]) + (o < 0 ? 0 : around_z[o]);
    }
    auto smallestAround = [&](int u, int v) {
        while (head[u] != head[v]) {
            if (depth[head[u]] < depth[head[v]]) std::swap(u, v);
            u = parent[head[u]];
            if (u < 0) return -1;
        }
        return depth[u] < depth[v] ? u : v;
    };

    // Slack: none negative, none at all on a matched edge.
    for (int e = 0; e < static_cast<int>(edges.size()); ++e) {
        const int u = edges[e].u, v = edges[e].v, b = smallestAround(u, v);
        const std::int64_t slack = edges[e].cost - y[u] - y[v] + (b < 0 ? 0 : around_z[b]);
        const bool matched = mate[u] >= 0 && mate[u] >> 1 == e;
        if (slack < 0 || (matched && slack != 0)) return false;
        if (matched && b >= 0) ++inside[b];
    }
    // Blossoms: odd, not negative, and full inside if they count.
    for (size_t i = order.size(); i-- > 0;) {
        const int b = order[i];
        if (b >= n && (z[b] < 0 || weight[b] % 2 == 0 || (z[b] > 0 && 2 * inside[b] + 1 != weight[b]))) return false;
        if (parent[b] >= 0) inside[parent[b]] += inside[b];
    }
    return true;
}

} // namespace bloom
