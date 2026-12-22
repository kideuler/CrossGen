#ifndef __BLOOM_MIN_COST_MATCHING_HXX__
#define __BLOOM_MIN_COST_MATCHING_HXX__

#include <cstdint>
#include <vector>

namespace bloom {

// Exact minimum-cost matching in a general graph, by Edmonds' blossom algorithm:
//
//     minimise  sum of cost(e) over matched edges  +  unmatchedCost * (vertices left out).
//
// With the default unmatchedCost no saving on edges is worth leaving out a
// vertex that could have been matched, so the result is the cheapest among the
// matchings of maximum size: the minimum-cost perfect matching when there is
// one, and the guide's "maximum matching" fallback when there is not, without
// having to know beforehand which.
//
// ### The linear program behind it
//
// Every vertex has a dual y_v <= unmatchedCost, and every odd set B the search
// has shrunk to a point (a blossom) a dual z_B >= 0. The slack of an edge,
//
//     cost(e) - y_u - y_v + sum of z_B over the blossoms holding both ends,
//
// never goes negative; matched edges have none, a blossom is always matched
// inside in all but one vertex, and a vertex left out has y_v = unmatchedCost.
// Those conditions are what optimality *is*, so certified() checks them from
// the graph alone and proves the answer without trusting how it was found.
//
// ### Why one tree at a time
//
// The textbook algorithm grows alternating trees from all unmatched vertices at
// once and moves every dual in the graph at each step, O(n^3) in all. Here one
// tree is grown at a time and only the duals in it move, by offsets from a
// running clock that are written back when it is done; the next thing to happen
// (an edge going tight, a blossom to open, a vertex worth leaving out) comes
// off a heap. A search therefore costs what the part of the graph it reaches
// costs. On the dual graph of a triangulated lattice that is the whole point:
// the start pairs every triangle with a best partner that agrees, which leaves
// the seams, and each search there ends at another loose triangle a few cells
// away. It is the guide's "greedy pre-pass", except that the pairs it makes
// come with duals, so the searches can undo them and the optimum is still the
// global one.
class MinCostMatching {
public:
    struct Edge {
        int u = -1, v = -1;
        std::int64_t cost = 0;   // >= 0
    };

    // unmatchedCost < 0 is the default described above.
    MinCostMatching(int vertices, std::vector<Edge> edges, std::int64_t unmatchedCost = -1);

    // The edge v is matched by, or -1.
    int edgeOf(int v) const { return mate[v] < 0 ? -1 : mate[v] >> 1; }
    int partner(int v) const { return mate[v] < 0 ? -1 : endpoint(mate[v]); }
    int unmatched() const;
    std::int64_t cost() const;   // of the matched edges

    int startUnmatched() const { return initial; }   // left to the searches by the start

    // The optimality conditions above, checked in full.
    bool certified() const;

private:
    enum Label : char { Free = 0, Outer = 1, Inner = 2 };   // S and T in the literature

    // Ids below n are vertices, from n on blossoms. An "endpoint" 2 e or 2 e + 1
    // is an end of edge e; "remote" is seen from the thing that stores it.
    int endpoint(int p) const { return (p & 1) ? edges[p >> 1].v : edges[p >> 1].u; }

    void start();
    void search(int root);
    void assign(int b, Label l, int remote);
    void scan(int v);
    void grow(int p);
    void shrink(int p);
    void expand(int b);
    void flip(int s, int p);
    void rotate(int b, int v);
    void finish();
    void dissolve(int b);
    void move(int c, int k);
    std::int64_t dual(int v) const { return y[v] + shift[slot[v]]; }
    int outermost(int v);
    void leavesOf(int b, std::vector<int> &out) const;

    struct Event {
        std::int64_t time;
        int kind;   // -1: open blossom id; -2: leave out vertex id; else endpoint id, seen from an Outer vertex
        int id;
        bool operator<(const Event &o) const { return time > o.time; }   // std::push_heap keeps the earliest first
    };
    void push(std::int64_t time, int kind, int id);

    int n;
    std::vector<Edge> edges;               // costs doubled, which keeps every dual an integer
    std::vector<int> first, around;        // vertex -> remote endpoints of its edges
    std::int64_t limit = 0;                // unmatchedCost, doubled
    int initial = 0;

    std::vector<int> mate;                 // remote endpoint of the matched edge
    std::vector<std::int64_t> y, z;        // y before its slot's shift; while labelled, as of clock 0 (see assign)
    // Vertex -> slot -> outermost blossom as of the start of a search, the slot
    // carrying what its blossom's vertices have in common: the shift of their
    // duals. A blossom gets a label, or is opened, without a visit to every
    // vertex in it; when blossoms merge or split the largest piece keeps the
    // slot and the others move.
    //
    // What a search shrinks hangs on the new blossom through `joined`, a
    // union-find: nothing it shrinks is opened again before it ends. finish()
    // merges the slots then.
    std::vector<int> slot, holder, slotOf, spareSlots;
    std::vector<std::int64_t> shift;
    std::vector<int> joined;
    std::vector<int> size;                 // vertices under a blossom
    std::vector<int> parent, base;
    std::vector<std::vector<int>> child;   // in cyclic order, the one with the base first
    std::vector<std::vector<int>> link;    // link[b][i]: the endpoint in child i of its edge to child i + 1
    std::vector<int> spare;                // unused blossom ids

    // One search.
    std::int64_t clock = 0;
    bool done = false;
    std::vector<char> label;
    std::vector<int> from;                 // remote endpoint of the edge a label came by, -1 at the root
    std::vector<int> touched;
    std::vector<int> mark;
    int marks = 0;
    std::vector<Event> heap;
};

} // namespace bloom

#endif // __BLOOM_MIN_COST_MATCHING_HXX__
