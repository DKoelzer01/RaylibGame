#ifndef S0SITES_H
#define S0SITES_H

// (#4176 S0 slice 10, #5655) S0 water round the player: ONE square swe::Hybrid window over a flat grid of 1 m columns (the
// region), and a store of each column's water for everything outside it. When the player is Config::moveAt columns from the
// window's centre, the window moves: the new one is built from the ColumnSource on a job while the old one keeps running,
// and at the swap the new one takes over the columns both have with their momentum, 3D boxes and falling water included
// (swe::Hybrid::carry). The columns left behind go to the store as water at rest; those that come in are loaded from it, or
// generated on their first visit, and a river's start with the speed that carries its discharge (Section).
// Water volume is exact. Single player only (NetRole::Offline).
// Where the window cannot keep up (fast travel) covers() is false: the caller uses the old water everywhere then.
// Nothing in the game calls it yet: there is no terrain adapter, no chunk cache and no save hook.
//
// Columns are region columns (i east, j north), heights micrometres above the region's floor, water volumes column
// micrometres (swe::Ledger).

#include "swe_tier.h"

#include <array>
#include <atomic>
#include <bitset>
#include <cstdint>
#include <map>
#include <memory>
#include <vector>

class JobSystem;

namespace s0sites {

constexpr int kChunk = 64; // columns a side of a ColumnSource chunk

enum class Flow : uint8_t { None, West, East, South, North }; // the side of the region a river column flows toward

struct Column {
    int64_t bedUm = 0;                // the true ground height
    int32_t depthUm = 0;              // generated water over it (lake or river): what a column never visited starts with
    int16_t roofK0 = 0, roofK1 = 0;   // rock layers [k0, k1) above the bed; empty: open sky
    // river facts, read only at the window's edges
    Flow flow = Flow::None;
    int32_t widthMm = 0;              // visible width of the river
    int32_t carvedUm = 0;             // depth of its carved channel here
    int32_t slopeE6 = 0;              // its slope * 1e6
};

struct ColumnSource {
    virtual ~ColumnSource() = default;
    // Columns [cx * kChunk, (cx + 1) * kChunk) x [cy * kChunk, ...), row by row (j, then i). Called from a job: it must
    // be safe beside the main thread, and give the same answer every time.
    virtual void chunk(int cx, int cy, Column* out) const = 0;
};

struct Config {
    int regionNx = 4096, regionNy = 4096; // multiples of 16
    int layers = 64;                      // cells up from the region's floor, 1 m each
    int window = 256;                     // columns a side, a multiple of 16
    int moveAt = 64;                      // the window moves when the player is this far from its centre (either axis)
};

// (#4176) The source rule: an inflowing river's discharge, mm^3/s: min(0.25 w, w d^(5/3) sqrt(S) / 0.035) m^3/s, w the
// visible width, d the carved depth, S the slope held to 0.001..0.01.
int64_t InflowMm3s(int32_t widthMm, int32_t carvedUm, int32_t slopeE6);

// Water made and unmade, over every window so far. totalUm() == generated + sourced - sunk - leftEdges - evaporated + edits.
struct Ledger {
    int64_t generated = 0;  // put into columns on their first visit
    int64_t sourced = 0, sunk = 0, leftEdges = 0, evaporated = 0;
    int64_t edits = 0;      // drops (receiveDrop)
};

class Site {
public:
    Site(const Config& cfg, std::shared_ptr<const ColumnSource> source, JobSystem* js = nullptr);
    ~Site();

    // The player's column, once per frame: swaps in a finished window and starts a build when the player has walked far
    // enough. Without a job system the build runs here and swaps at once. Does nothing unless NetRole::Offline.
    void update(int px, int py);
    void tick(); // one 25 ms tick of the window (NetRole::Offline only)
    // swe::Hybrid::receiveDrop over region columns [i0, i1] x [j0, j1]. -1, nothing done: a column is not loaded, or a
    // built window is waiting for earlier drops to land (try again). The window does not move before a drop has landed.
    int64_t receiveDrop(int i0, int j0, int i1, int j1, int32_t depthUm);

    // Take or add a column's water outside the window, through the store. takeUm returns what it took. -1 and nothing done:
    // the column is loaded (swe::Hybrid has no take or pour yet) or was never visited (its water is not generated yet).
    int64_t takeUm(int i, int j, int64_t um);
    int64_t pourUm(int i, int j, int64_t um); // returns what it added: a column holds at most INT32_MAX um

    // A whole, swapped-in window holds (px, py) at least window / 8 inside it (less at the region's edge). False: no S0
    // water here yet, the caller uses the old water everywhere.
    bool covers(int px, int py) const { return h && covers(ox, oy, px, py); }
    const swe::Hybrid* window() const { return h.get(); } // null before the first build is in
    int originX() const { return ox; }
    int originY() const { return oy; }
    bool building() const { return pend != nullptr; }
    int moves() const { return nMoves; }
    int staleBuilds() const { return nStale; }          // built windows dropped: the player had left them
    double lastBuildMs() const { return buildMs; }      // wall time of the last swapped-in window's build (the job)
    double lastSwapMs() const { return swapMs; }        // and of its swap (the caller's thread)
    int64_t sourceRateMm3s() const { return srcRate; }   // the window's inflow
    bool loaded(int i, int j) const;                     // the window simulates this column
    int64_t waterUm(int i, int j) const;                 // the window's, else the store's; -1: never visited
    bool visited(int i, int j) const { return waterUm(i, j) >= 0; }

    Ledger ledger() const;
    int64_t totalUm() const;          // stored columns the window has not loaded + the window
    int64_t massErrorUm() const;      // totalUm() against the ledger: 0
    int64_t worstMoveErrorUm() const { return worstErr; } // largest |massErrorUm| seen right after a swap

private:
    struct Built {
        int ox = 0, oy = 0;
        std::unique_ptr<swe::Hybrid> h;
        std::vector<int32_t> genUm;   // window * window: the generated depth over the solver's bed
        std::vector<uint8_t> wall;    // window * window: not loaded (an open side's column the river does not leave by)
        struct Src { int i, j; int64_t rate; };
        std::vector<Src> srcs;        // window columns
        // a river's cross-section: n columns from (i, j) across the flow (axis 0: along x, sign), with its discharge
        struct Section { int i, j, n, axis, sign; int64_t rate; };
        std::vector<Section> sections; // only while the window has an inflow
        double ms = 0;                // the build's wall time (not sim state)
    };
    struct Pending { Built b; std::atomic<bool> done{ false }; };
    struct Tile {                     // 16 x 16 columns of the store
        std::array<int64_t, 256> um{};
        std::bitset<256> seen;
    };

    bool covers(int x0, int y0, int px, int py) const; // a window at (x0, y0)
    static Built Build(const Config& cfg, const ColumnSource& src, int ox, int oy,
                       const std::vector<std::array<int, 4>>& cut);
    std::vector<std::array<int, 4>> cutBoxes(int nx, int ny) const; // the window's boxes a window at (nx, ny) makes again
    void swapIn(Built b);
    // the window's columns to the store, but those a window at (nx, ny) carries over (keep; empty: none); ledger to `past`
    void close(int nx, int ny, const std::vector<uint8_t>& keep);
    void startFlow(const std::vector<Built::Section>& s, const std::vector<uint8_t>& keep);
    int64_t* stored(int i, int j);        // null: never visited
    const int64_t* stored(int i, int j) const;

    Config cfg;
    std::shared_ptr<const ColumnSource> source;
    JobSystem* jobs;
    std::unique_ptr<swe::Hybrid> h;
    std::shared_ptr<Pending> pend;
    int ox = 0, oy = 0;
    std::vector<uint8_t> wall;
    int64_t loadedUm = 0;     // what the window was given (its ledger counts that as edits)
    int64_t dropTick = -1;    // the window's tick the last drop lands at
    bool swapWaits = false;   // the last update() held a move back for a drop: no new drops
    int64_t srcRate = 0;
    int nMoves = 0, nStale = 0;
    double buildMs = 0, swapMs = 0;
    int64_t worstErr = 0;
    Ledger past;              // closed windows', and every window's generated
    std::map<uint32_t, Tile> store;
};

} // namespace s0sites

#endif
