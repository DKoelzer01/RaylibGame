#ifndef S0SITES_H
#define S0SITES_H

// (#4176 S0 slice 10, #5655) S0 water round the player: ONE square swe::Hybrid window over a flat grid of 1 m columns (the
// region), and a store of each column's water for everything outside it. When the player is Config::moveAt columns from the
// window's centre, the window moves: the new one is built from the ColumnSource on a job while the old one keeps running,
// and at the swap the old one's water goes to the store and the new one takes it (and generates the columns never visited).
// Water volume is exact; flow speed, waves and the films' clock restart at each move. Single player only (NetRole::Offline).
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
    // swe::Hybrid::receiveDrop over region columns [i0, i1] x [j0, j1]. -1, nothing done: a column is not loaded. The
    // window does not move before the drop has landed.
    int64_t receiveDrop(int i0, int j0, int i1, int j1, int32_t depthUm);

    const swe::Hybrid* window() const { return h.get(); } // null before the first build is in
    int originX() const { return ox; }
    int originY() const { return oy; }
    bool building() const { return pend != nullptr; }
    int moves() const { return nMoves; }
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
    };
    struct Pending { Built b; std::atomic<bool> done{ false }; };
    struct Tile {                     // 16 x 16 columns of the store
        std::array<int64_t, 256> um{};
        std::bitset<256> seen;
    };

    static Built Build(const Config& cfg, const ColumnSource& src, int ox, int oy);
    void swapIn(Built b);
    void close(); // the window's water to the store, its ledger to `past`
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
    int64_t srcRate = 0;
    int nMoves = 0;
    int64_t worstErr = 0;
    Ledger past;              // closed windows', and every window's generated
    std::map<uint32_t, Tile> store;
};

} // namespace s0sites

#endif
