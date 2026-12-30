#ifndef SWE3D_COARSE_H
#define SWE3D_COARSE_H

// (#6504 step 3) DIAG, stand-alone: a coarse-level solver for cure C's pressure system. Nothing in the game calls it.
//
// The system (coordinator-7's note 2026-12-27-c-flip-6504.md): one unknown Y per cell, um.
//   level cell (lvl):  Y = head over the cube's floor, holds min(Y - sh, cc), Y >= sh; the face above it feels max(0, Y - cap)
//   pressure cell:     Y = pressure >= 0, holds at most cc
//   face c (between c - stride and c): s = s0 + g (Y behind - Y ahead), transfer s * (s > 0 ? up : dn), taken from one, given to the other
//   leftover r = f + inflow - held: 0 where Y is above its lower bound, <= 0 where Y stands on it.
// r is minus the slope of ONE convex function, piecewise quadratic. So: fix which cells stand on their bound and which way every
// face flows, solve that linear system by conjugate gradients with blocks of 2x2x2 cells (split where no face joins them) as
// coarse levels, project, recheck. A step is taken only if the function cannot have risen: for a convex function
// J(new) <= J(old) - sum r(new) (new - old), so sum r(new) (new - old) >= 0 is enough; it needs no value of J.
//
// Thread count never changes the bits: red-black order, fixed chunks, sums added in chunk order.
#include <atomic>
#include <cstdint>
#include <functional>
#include <vector>

class JobSystem;

namespace swe {

struct CoarseSystem {                                  // all arrays padded: (nx + 2)(ny + 2)(nz + 2), x fastest
    int nx = 0, ny = 0, nz = 0;
    double cap = 1e6;
    std::vector<uint8_t> on, lvl;                      // on: solved; other cells keep their Y
    std::vector<double> f, cc, sh, ht, s0[3], g[3], up[3], dn[3], Y;
    std::vector<int> span, own;                        // (#5887) span / owner (bottom slot) of a slot; ht: cell height
    int layerBase = 0;                                 // layer of cut index 0 (headTerm constant)
    size_t stride(int a) const { return a == 0 ? 1 : a == 1 ? (size_t)nx + 2 : (size_t)(nx + 2) * (ny + 2); }
    size_t size() const { return (size_t)(nx + 2) * (ny + 2) * (nz + 2); }
};

struct CoarseStats {
    int steps = 0, rounds = 0, halvings = 0, sweeps = 0, levels = 0, refreshes = 0; // rounds: conjugate-gradient rounds, all steps
    size_t cells = 0, coarse = 0;
    int dares = 0, backs = 0;                          // runs of unproven full steps that ended well / were taken back
    double left = 0, setupMs = 0, loadMs = 0, refreshMs = 0, linearMs = 0, checkMs = 0, solveMs = 0; // setup: cells, neighbours, blocks; load: this step's numbers; solve: all the rest = refresh (slopes, blocks' sums) + linear (conjugate gradients) + check (leftovers of trial steps)
    bool ok = false;
};

// Many tiny loops shared with whoever has time: the owner publishes a loop, helpers call take(). The owner takes chunks too, so a
// helper that comes late or never only costs time. It owns no threads: CoarseBoxes() below sends helpers.
class CoarseTeam {
public:
    template <class F> void run(int chunks, const F& fn) {
        if (!shared || chunks < 2) { for (int c = 0; c < chunks; ++c) fn(c); return; }
        start([](const void* p, int c) { (*(const F*)p)(c); }, &fn, chunks);
    }
    bool take();                                       // one chunk of the loop now running; false: nothing to do
    bool shared = false;                               // set before the boxes start
private:
    using Call = void (*)(const void*, int);
    void start(Call c, const void* p, int chunks);
    alignas(64) std::atomic<uint64_t> state{ 0 };      // generation << 32 | chunks << 16 | next
    alignas(64) std::atomic<int> done{ 0 };
    Call call = nullptr; const void* arg = nullptr;
    uint64_t gen = 0;
};

// Runs box(0) .. box(n - 1) side by side on the calling thread and up to threads - 1 JobSystem jobs; put the largest first. A thread
// that finds no box left helps the ones still running (teams[b]). Returns when all boxes are done and no helper is inside any more.
void CoarseBoxes(JobSystem* js, int threads, const std::vector<CoarseTeam*>& teams, const std::function<void(int)>& box);

class CoarseSolver {
public:
    CoarseTeam team;                                   // for CoarseBoxes()
    int cycleTimes = 1;                                // visits of each coarser level per cycle, below the first
    double over = 1.6;                                 // coarse corrections are this much larger (blocks are stiffer than the water)
    double inner = 0.05;                               // a step's linear solve stops at this part of the leftover
    double stale = 0;                                  // > 0: the blocks' sums stay until this part of the cells changed state. Cheaper a step, but a few stale cells at a shaft make the rounds grow with depth
    bool splitBlocks = true;                           // false (test only): blocks ignore rock
    bool noCoarse = false;                             // (15204 test) precondition() skips the coarse correction
    int denseLimitOverride = 0;                        // (15233 test only) smaller kDense, so the last level skips the exact solve
    bool hitLastLevelNoDense = false;                  // (15233 test) set when cycle() takes the no-exact-solve last level
    int tallColumnFaults = 0;                          // (15244) setups with two tall cells in one column (rule: one per column)
    int dare = 4;                                      // full steps in a row that may go without proof of descent before the search returns
    bool trace = false;                                // print every step of the search
    void setup(const CoarseSystem& s);                 // due when the cells solved or the faces between them change
    CoarseStats solve(CoarseSystem& s, double tolUm, int maxSteps = 60);  // s must match the last setup(): same cells, no new faces
    // The plain sweeps of the prototype (red-black, one cell exactly, over-relaxed), as reference
    int sweep(CoarseSystem& s, double tolUm, int most, bool overRelax, double& left);
    // (#5887 step 4) relative |x.(Ay) - y.(Ax)| for two fixed vectors on the linearised system
    double symmetryError(const CoarseSystem& s);
    // (15204) worst |u.M(v) - v.M(u)| / sqrt(u.M(u) * v.M(v)) over 20 fixed pairs, M = precondition()
    double preconditionSymmetryError(const CoarseSystem& s, bool withCoarse);
    double cycleSymmetryError(const CoarseSystem& s);   // (15204) same probe for cycle(0)
    // (15233) worst |dg - sum(C.val)| / sum(C.val) over level-0 blocks with no outside face (no ex, no face to a
    // neighbour without a block); -1 when no such block. Inner faces must not add to dg.
    double blockDiagError(const CoarseSystem& s);
private:
    struct Slot { double t0; float g, in, out, pad; };            // flow into me: t = t0 + g (other - me), times in or out
    struct Level {
        int n = 0, red = 0;                            // red cells first
        std::vector<int> ptr, col, map, childPtr, child, to; // to: entry of the coarser matrix each entry adds to, -1 inside a block
        std::vector<int> blk;                          // block coordinates i | j << 10 | k << 20
        std::vector<uint8_t> tall;                     // (15093 p.5) 1 = a block of tall cells only
        int gB[4] = {};                                // (15093 p.5) end index of each of the four groups
        std::vector<float> val, ex, inv, x, b, r;     // the linear part only corrects: the leftover itself is always taken in doubles
    };
    int m = 0, red = 0, tallFrom = 0, tallSplit = 0; bool hasTall = false;
    std::vector<int> cellOf, nodeOf, nb;               // nb: 6 a cell, m = none (six-slot path only)
    std::vector<Slot> slot;                            // six-slot path only (15115)
    // nodeOf: bottom slot -> node, -1 otherwise
    // (#5887 step 4) one face list per node (cubes: 6 entries, behind then ahead per axis; tall: one per layer slot)
    std::vector<int> faBeg, faCnt, faNb, faA, faF;     // faNb: neighbour node, m = none; faF: the face's ahead slot
    std::vector<uint8_t> faBehind, faJoined;
    std::vector<Slot> faSlot;
    std::vector<double> f, cc, lo, Y, P, Yn, Pn, Yref, r, rn, htNode;
    std::vector<float> d, z, p, Ap, a, a0, ex, inv, res, aNew;
    std::vector<uint8_t> lv, act;
    int changedSince = 0;
    std::vector<int> map0, to0;
    std::vector<Level> L;
    std::vector<double> chol, cholInv, cholX;
    double cap = 1e6, refresh = 0; int refreshes = 0; bool first = true;
    void applyA(const std::vector<double>& v, std::vector<double>& out) const;
    template <class F> void each(int from, int to, const F& fn);
    template <class F> double most(const F& fn);
    template <class F> double sum(const F& fn);
    std::vector<double> part;
    void load(const CoarseSystem& s);
    double evaluate(const std::vector<double>& y, const std::vector<double>& pt, std::vector<double>& out, bool weights);
    void linearise();
    void factor();
    void cycle(size_t l);
    void precondition();
    double relaxOne(int i, double omega);
    // (15115) six-slot path, boxes without a tall cell (setup dispatches)
    void setup6(const CoarseSystem& s);
    void load6(const CoarseSystem& s);
    double evaluate6(const std::vector<double>& y, const std::vector<double>& pt, std::vector<double>& out, bool weights);
    void linearise6();
    void factor6();
    void cycle6(size_t l);
    void precondition6();
    CoarseStats solve6(CoarseSystem& s, double tol, int maxSteps = 60);
    double relaxOne6(int i, double omega);
    int sweep6(CoarseSystem& s, double tol, int mostSweeps, bool overRelax, double& left);
};

} // namespace swe
#endif
