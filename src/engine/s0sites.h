#ifndef S0SITES_H
#define S0SITES_H

// (#4176 S0 slice 10, #5655) S0 water round the player: ONE square swe::Hybrid window over a flat grid of 1 m columns (the
// region), and a store of each column's water for everything outside it. When the player is Config::moveAt columns from the
// window's centre, the window moves: the new one is built from the ColumnSource on a job while the old one keeps running,
// and at the swap the new one takes over the columns both have with their momentum, 3D boxes and falling water included
// (swe::Hybrid::carry). The columns left behind go to the store as water at rest; those that come in are loaded from it, or
// generated on their first visit. A river's new columns start from its computed steady flow (s0profile.h) and are settled on
// the job before the swap: the whole window when it is the first, else only the strip that came in (SettleStrip).
// Water volume is exact. Single player only (NetRole::Offline).
//
// The window's edge (#6047): the store does not flow. After each tick a column of the window's outer ring evens its
// surface with the water outside, both ways, at most to level; a river column only takes back, never gives, and where the
// river leaves the window by that side it does neither (#6643).
// What leaves goes downhill from the column just
// outside to the lowest connected columns (a hollow, standing water, or kBasinCols columns), no further than kEdgeReach
// columns from the window; reaching the sea it is sunk (and the sea gives it back). On a river it is held in the store over
// the river's own water, and only that excess comes back. Where a river leaves the window, what leaves by the window beyond
// the river's inflow is not booked as left: it goes into the store down the river outside. That water
// outside is kept level and its level is what the ring is compared with. No waves or momentum cross. A column outside that
// was never visited has its generated water, and is visited once its water changes.
//
// A river comes in over the window's edge with the discharge of its source, as far as the water just outside that edge has
// it: all of it while the river columns there hold at least 1/4 of the water they hold untouched at the least (the normal
// depth at n = 0.03, at most the generated water; or were never visited), nothing at 1/8 or less (a dam further up),
// linear between. Read when a window is built. The store does not
// flow: a reach that was left dry stays so until a window holds it again.
//
// The depth cap (S0's 3D water blows up in lakes hundreds of metres deep, #5804). The window holds at most Config::capUm of a
// column's water; the rest is COUNTED, an integer per column (a stored column's total includes it). The simulated column
// stands on a FLOOR of rock raised to a whole metre, about capUm - kRoomUm under the surface: the counted water is what
// lies under it (SimFloorUm). Where that no longer fits (drained to within kSlackUm, or filled past the cap), the window
// is built again in place with new floors: every column keeps its level, those whose floor stays keep their flow. Water over
// the cap is counted at the end of the tick it arrives in, and the floor follows with that build.
//
// Digging, dams and placed parts (#5863) come in through setColumns and are kept here, ground and parts apart: the
// ColumnSource stays the generated terrain, or may show the edits too. A floor over a changed column stays while it is over the new ground.
// A player's cut into the side of a deep lake: where the ground has an open cut below the floor, the lake drains into it
// and the counted water comes back up as the floors go down. A roofed column beside a floor raised to its roof or past it (a tunnel's
// mouth under the simulated water) is REFUSED: not simulated, what it held stays in the store, and the lake and the mass
// stand. It opens when the floor beside it goes below its roof. (Simulated, it would swallow the lake: its floor cannot
// rise to meet the surface.) A mouth dug at run time stays shut in the window until the next build, which refuses or opens it.
// Where the window cannot keep up (fast travel) covers() is false: the caller uses the old water everywhere then.
// Saving (SaveSite, below): the water and bed of the columns that DIFFER from what their first visit generated, the ledger, and
// which columns were visited (#6244). "Differs" is EXACT, with no tolerance: a column is left out only if its water in integer um
// equals the generated level over the bed, its bed is the source's as the solver snaps it, it is no river column, the terrain
// there is not edited, and it was never taken from, poured on, dropped on or given rock (setColumns) and no water from the
// window's edge was written to it while it was not loaded (a loaded column the edge gave to or took from is left out if it ends
// at that integer again). A left-out column is generated again after a load, to the same integer, and its water is taken
// out of the file's Ledger::generated and put back when it is generated: the account balances at every point. Until a window
// holds it again, takeUm / pourUm / waterUm answer -1 for it (never visited). This needs the same generator: the game stamps it
// (s0world::Region::gen) and refuses a region saved with another.
// A loaded site starts with all its water at rest in the
// store: momentum, 3D boxes, falling water, where water stood in a column, film drying clocks and the tick are lost.
// Changed rock (setColumns) is not saved either: after a load its owner sends it again, before the first update().
// A stored column whose ground has risen since its water was kept (a wall built while S0 was off, as when hosting) is loaded
// with that much less, up to all of it, and the rest goes to the water round it (swe::Hybrid::pourAroundUm). A dug one keeps
// its water.
// Nothing in the game calls it yet: there is no terrain adapter and no chunk cache.
//
// Columns are region columns (i east, j north), heights micrometres above the region's floor, water volumes column
// micrometres (swe::Ledger).

#include "s0save.h"
#include "swe_state.h"
#include "swe_tier.h"

#include <unordered_map>
#include <raylib.h>
#include <array>
#include <atomic>
#include <bitset>
#include <cstdint>
#include <deque>
#include <map>
#include <memory>
#include <mutex>
#include <queue>
#include <set>
#include <unordered_map>
#include <vector>

class JobSystem;

namespace s0sites {

constexpr int kChunk = 64; // columns a side of a ColumnSource chunk
constexpr int64_t kRoomUm = 4000000;   // a floor is set this far under the cap: room for drops and waves
constexpr int64_t kSlackUm = 10000000; // and lowered once the water over it is this much less than it was set for
constexpr int kRefloorTicks = 40;      // at least 1 s of ticks between builds for new floors: waves cross the thresholds
// (#6047) The window's edge (GUESSES): water moves once the surfaces differ by this; how far from the window it goes and how
// many columns one level water outside holds; and what one tick may add to those and walk downhill, so no step is long.
constexpr int64_t kEvenUm = 20000;
constexpr int kEdgeReach = 64, kBasinCols = 4096, kJoinsPerTick = 256;
// No new walk downhill from the ring starts once a tick has walked this far; a started one finishes, and pour's own walks and
// the exits' are not held back.
constexpr int kWalkPerTick = 256;
// What has left by a river's exits beyond the window's inflow goes into the store, kExitUm at a time. An outflow short of
// the inflow is remembered up to kExitSlackUm, so the river's own ups and downs cancel.
constexpr int64_t kExitUm = 200000, kExitSlackUm = 5000000;
constexpr int kEdgeSlices = 4; // a tick takes every kEdgeSlices-th ring column
// (#6417) Generated sea on ground no edit changed takes away the water standing over the sea's surface: a tick takes every
// kSeaSlices-th row, at most kSeaSinkUm a column (10 mm/s at 40 ticks a second), once it stands over kEvenUm too high
constexpr int kSeaSlices = 4;
constexpr int64_t kSeaSinkUm = 1000;
// (#6231) A column left shut (swe::ColumnsDone::shut) is sent again after kShutRetryTicks, the wait doubling, kShutRetries
// times; then not until its next setColumns (as s0spot's, for the test spot)
constexpr int kShutRetryTicks = 40, kShutRetries = 5;

enum class Flow : uint8_t { None, West, East, South, North }; // the side of the region a river column flows toward

struct Column {
    int64_t bedUm = 0;                // the true ground height
    int32_t depthUm = 0;              // generated water over it (lake or river): what a column never visited starts with
    int16_t roofK0 = 0, roofK1 = 0;   // rock layers [k0, k1) above the bed; empty: open sky
    // river facts
    int64_t riverMm3s = 0;            // the river's natural discharge at this place, mm^3/s; 0: no river, or none that flows
    Flow flow = Flow::None;
    Flow cross = Flow::None;          // a river at a slant: the side of its minor direction (None: none worth counting)
    int32_t widthMm = 0;              // visible width of the river (read at the window's inflow edges)
    int32_t carvedUm = 0;             // depth of its carved channel here
    int32_t slopeE6 = 0;              // its slope * 1e6 (read at the window's inflow edges)
    // (#6008) Where the player's edits moved the bed: how far the generated one is over bedUm, and the generated water's depth over
    // that one. The river's friction is of the generated ground, the same before a dig, after it and after a load
    int32_t cutUm = 0;
    int32_t naturalDepthUm = -1;      // -1: the bed is the generated one, depthUm its water
    bool head = false;                // (#6008) a stream starts here: inside a window it is a source of its own
    bool underSea = false;            // (#5854) the meshed ground is under sea level, also where the snap raised bedUm to it
};

// A further rock run [k0, k1) of a chunk's column q (j * kChunk + i), above Column's roof (stacked roofs, #5863).
struct ExtraRock {
    int32_t q = 0;
    int16_t k0 = 0, k1 = 0;
};

struct ColumnSource {
    virtual ~ColumnSource() = default;
    // Columns [cx * kChunk, (cx + 1) * kChunk) x [cy * kChunk, ...), row by row (j, then i). Called from a job: it must
    // be safe beside the main thread and beside itself (a build samples chunks on several threads), and give the same
    // answer every time.
    virtual void chunk(int cx, int cy, Column* out) const = 0;
    // chunk(), and the rock a Column cannot hold (more: replaced). Site builds its windows from this one.
    virtual void chunkRock(int cx, int cy, Column* out, std::vector<ExtraRock>& more) const {
        more.clear();
        chunk(cx, cy, out);
    }
};

struct Config {
    Config() {
        tier.plainIn2D = true; // rapids and steps under 1 m stay on the 2D grid
        tier.fallTicks = 40;   // so do the steps a wave passes: a fall lasts a second (GUESS; the troughs seen: 0.2 s)
        tier.fallMinDepthUm = 100000; // nor does a film a few cm thin on a bank's step make a river 3D (GUESS: a tenth of a cell)
    }
    int regionNx = 4096, regionNy = 4096; // multiples of 16
    int layers = 64;                      // cells up from the region's floor, 1 m each
    int window = 256;                     // columns a side, a multiple of 16
    int moveAt = 32;                      // the window moves when the player is this far from its centre (either axis). covers()
                                          // ends 96 m out: 64 m to build in, 10.7 s at a walk (6 m/s), 5.3 s at a run
    int sampleThreads = 0;                // threads that sample a window's ground; 0: half the job pool, at most 8. No
                                          // job system: 1. The window is the same whatever the number
    int64_t capUm = 30000000;             // the most water the window holds in a column; over kRoomUm + kSlackUm
    swe::TierConfig tier;                 // the window's 2D/3D switching
    int64_t seaUm = INT64_MIN;            // (#6047) the sea's surface; generated water standing at it is the sea
    int settleMaxTicks = 72000;           // new river columns start from the river's steady profile and are run to their steady
                                          // flow on the build job, at most this many ticks (30 min); not steady by then: the
                                          // window is not used (except a first window out of its tick budget, below). 0: no
                                          // settling, they start with the generated water
    int budget2D = 4800, budget3D = 2400; // (#5854) a window that shares no column with the live one (first, load, teleport)
                                          // goes live, steady or not, after at most this many settle ticks on the 2D grid and
                                          // then with the 3D boxes, and settles on while live. Ticks, never the wall clock.
                                          // budget2D 0: none
    int swapTicks = 40;                   // a window built while another is in swaps no sooner than this many ticks after the
                                          // build began (1 s). Not done by then: the live window runs on and swaps when it
                                          // is; it stops only while the player is past what it covers()
    bool pinSwap = false;                 // (determinism tests) swap exactly at that tick: no tick from it until the build is in,
                                          // wherever the player is. Without it the swap tick depends on the pool
};

// The floor the window simulates a column from: totalUm of water over the true bed trueUm, no higher than topUm; prevUm is
// the floor it has now (-1: none). prevUm is kept while it still fits. Never below 0, the box floor, also where trueUm is.
int64_t SimFloorUm(int64_t trueUm, int64_t topUm, int64_t totalUm, int64_t prevUm, int64_t capUm);

// (#4176) The steady flow of a channel w wide and d deep, mm^3/s: Manning's w d^(5/3) sqrt(S) / n with the solver's own
// n = 0.03, S the slope held to 0.001..0.01, and no faster than its waves (Froude 1, w d sqrt(g d): a guard against blow-ups).
int64_t InflowMm3s(int32_t widthMm, int32_t depthUm, int32_t slopeE6);
// The width a river's discharge alone gives it, from its carved depth (rivers.cpp: 6 + 8 s m wide, 1 + 0.7 s m deep), at most
// its width here: the drawn one also fills 0.8 of the valley floor and swings from 13 to 57 m with it on one river.
int32_t DischargeWidthMm(int32_t widthMm, int32_t carvedUm);
// (#4176) The source rule: a natural river's discharge from its own size at a place, so it is the same whichever window asks.
// InflowMm3s over the water of the generated channel (rivers.cpp carve: a parabola 0.8 to 1 m deep in the middle) on its
// discharge width, at a slope of 1%: what a river falls on the mean is that or more, in flat pools and steep drops, and its
// slope at one place says nothing about its flow. In a head (carved under 1 m, ramped up from a trickle) the water is as much
// shallower. A lowland river flatter than 1% for longer than its window stands higher than the river table with it.
int64_t RiverMm3s(int32_t widthMm, int32_t carvedUm);

// Water made and unmade, over every window so far.
// totalUm() == generated + sourced - sunk - seaSunk - leftEdges - evaporated + edits.
struct Ledger {
    int64_t generated = 0;  // put into columns on their first visit
    int64_t sourced = 0, sunk = 0, leftEdges = 0, evaporated = 0;
    int64_t edits = 0;      // drops (receiveDrop)
    int64_t seaSunk = 0;    // (#6417) taken by the sea where it stood too high; a save holds it within sunk
};

// (#5991) The bed and generated water of a region's source, a chunk at a time, kept: the source gives the same ones every
// time. One thread calls it; a chunk (some 0.4 s to sample) can be on its way on a worker.
struct GeneratedColumns {
    struct Chunk {
        std::atomic<bool> done{ false };
        std::vector<std::pair<int32_t, int32_t>> col; // bedUm, depthUm of the source
    };
    std::map<std::pair<int, int>, std::shared_ptr<Chunk>> chunks;
    // true: at() answers (i, j) without sampling. Else a job on `js` samples its chunk (null: sampled here, true)
    bool ready(const std::shared_ptr<const ColumnSource>& source, int i, int j, JobSystem* js);
    // the water a window would start column (i, j) with and its true bed, um over the region's floor; samples if not ready
    void at(const ColumnSource& source, int layers, int i, int j, int64_t& um, int64_t& bedUm);
    void wait() const; // until no chunk is on a worker
};

// (#5991) The water of 16 x 16 columns as they were when copied, for reads beside a step (Site::farDelta)
struct FarTile {
    std::array<int64_t, 256> um{}, bed{}, under{}; // under: (#6427) the water in the column's cellar, beside um
    std::bitset<256> seen; // the site holds the column (window or store)
    // (#6427) {floor, ceiling} of the dug closed cavity the window chose for a column (Site::closedGap), um over the floor,
    // kept when the window has left. Not saved: a column no window has held since the load has none
    std::map<uint8_t, std::array<int64_t, 2>> rooms;
};
using FarTiles = std::vector<std::pair<uint32_t, std::shared_ptr<const FarTile>>>;

// (#5991) One thread's copy of a site: Site::columnWater without the site. Fed by the site's farDelta / farTiles, in order.
struct FarCopy {
    std::map<uint32_t, std::shared_ptr<const FarTile>> tiles;
    std::shared_ptr<const ColumnSource> source;
    int layers = 0;
    std::shared_ptr<GeneratedColumns> generated = std::make_shared<GeneratedColumns>(); // the site's, where there is one
    bool holds(int i, int j) const;
    bool farReady(int i, int j, JobSystem* js) const { return holds(i, j) || generated->ready(source, i, j, js); }
    void put(const FarTiles& changed) {
        for (const auto& [key, t] : changed) tiles[key] = t;
    }
    bool columnWater(int i, int j, int64_t& um, int64_t& bedUm) const;
    int64_t cellarUm(int i, int j) const; // (#6427) 0: none, or a column the copy does not hold
    bool cellarRoom(int i, int j, std::array<int64_t, 2>& out) const; // (#6427) FarTile::rooms; false: none known
};

// (#6368) The window's motion as captured between two ticks: copies, encoded into bytes once, on whichever thread asks first.
class Motion {
public:
    std::vector<uint8_t>& bytes() {
        std::call_once(once, [this] {
            if (later.empty()) return;
            out = swe::Packed(out, later);
            later = {};
        });
        return out;
    }

private:
    friend class Site;
    std::once_flag once;
    std::vector<uint8_t> out;
    std::vector<swe::StateLater> later;
};

// diag (#6913, never merge): one-swap control switches
struct Diag {
    bool depth = false, depthAll = false, seam = false, inflow = false, log = false, vel = false;
    bool srcPos = false; // the old window's sources, at the same region columns
    std::unordered_map<uint64_t, int64_t> start; // level (bed + um) by (j << 32 | i), wet columns of the settled start
};
inline Diag gDiag;
inline std::unordered_map<uint64_t, std::array<int64_t, 2>> gDiagVel; // the first window's face speeds, by column

class Cavities; // s0sites.cpp

class Site {
public:
    Site(const Config& cfg, std::shared_ptr<const ColumnSource> source, JobSystem* js = nullptr);
    ~Site();

    // The player's column, once per frame: swaps in a finished window and starts a build when the player has walked far
    // enough. Without a job system the build runs here and swaps at once. Does nothing unless NetRole::Offline.
    void update(int px, int py);
    bool tick(); // one 25 ms tick of the window (NetRole::Offline only); none while overdue(). Returns whether it ran
    // The window is past its swap tick, the new one is not in (update() swaps a built one) and the window must wait for it:
    // the player of the last update() is past its edge (covers) and not past the new one's too. With Config::pinSwap: always.
    bool overdue() const;
    // swe::Hybrid::receiveDrop over region columns [i0, i1] x [j0, j1]. -1, nothing done: a column is not loaded, or a
    // window on its way is ready to swap (with Config::pinSwap: has reached its swap tick), or a move waits for earlier drops to land (try again). The window does not
    // move before a drop has landed.
    int64_t receiveDrop(int i0, int j0, int i1, int j1, int32_t depthUm);

    // Take or add a column's water, in the window or in the store. takeUm takes from the top (the simulated water, then the
    // counted) and returns what it took; pourUm counts what the window cannot hold. -1 and nothing done: the column was
    // never visited (its water is not generated yet).
    int64_t takeUm(int i, int j, int64_t um);
    int64_t pourUm(int i, int j, int64_t um); // returns what it added: a column holds at most INT32_MAX um, one of the window
                                              // under a roof at most what is free under it (#6552)
    // (#6427) Cellars. waterUm is the column's own water (what stands on its bed, the roof of a cellar); a cellar's water is
    // apart, in cellarUm. A closed cavity of dug columns: pourHeightUm at zUm (um over the floor) puts water into it when
    // zUm is under its roof and over the roof when it is above. That boxes a wet cellar, and takeUm never takes its water;
    // an edit that opens the cavity joins the two. whole: all of um or nothing.
    struct Gap { int64_t floorUm = 0, ceilUm = 0, topUm = 0; }; // the cellar's floor, its roof's underside and top
    int64_t pourHeightUm(int i, int j, int64_t zUm, int64_t um, bool whole = false);
    int64_t cellarUm(int i, int j) const;
    // A take by the taker's height: at (x, y) in region columns, zUm over the floor, at most wantUm from the window's columns
    // as s0spot::ReachColumns orders them; nothing when less than leastUm is there. A column over a closed cavity gives its
    // cellar's water to a taker under its roof and the water on the roof to one above it, never through floor, roof or wall
    // (a straight line over the ground, column by column). Returns the um taken
    int64_t takeHeightUm(float x, float y, float z, float reachM, int64_t wantUm, int64_t leastUm = 0);
    const std::map<size_t, Gap>& cellarGaps() const { return gaps; } // by window column: the dug closed cavities
    int64_t sourceUm(int i, int j, int64_t um); // pourUm of water that is new to the world (a spring): Ledger::sourced

    // (#5863) These columns' rock is now this, at once, water volume exact (swe::ColumnRock, swe::Hybrid::setColumns). Ground: the
    // whole ground of each column after a terrain edit. Parts: everything placed that is solid in the column now (an empty
    // list: none left). Neither call needs to know what the other said. A column the window does not simulate keeps its
    // stored water, which stands on the new ground when it is loaded. Works before the first window, too. The result counts
    // simulated columns only. All zero and nothing done unless NetRole::Offline. Not saved yet.
    swe::ColumnsDone setColumns(swe::RockOf what, const std::vector<swe::ColumnRock>& cols);
    size_t changedColumns() const { return edits.size(); }
    // (#6231) Columns left shut that wait to be sent again, and how often one was given up (each logged)
    int shutWaiting() const;
    int shutGivenUp() const { return nGivenUp; }
    bool depthAlarmed() const { return deep; } // (#6427) a column was deeper than any water there is

    // A whole, swapped-in window holds (px, py) at least window / 8 inside it (less at the region's edge). False: no S0
    // water here yet, the caller uses the old water everywhere.
    bool covers(int px, int py) const { return h && covers(ox, oy, px, py); }
    const swe::Hybrid* window() const { return h.get(); } // null before the first build is in
    int originX() const { return ox; }
    int originY() const { return oy; }
    bool building() const { return pend != nullptr; }
    int moves() const { return nMoves; }
    int staleBuilds() const { return nStale; }          // built windows dropped: the player had left them
    int unsteadyBuilds() const { return nUnsteady; }    // built windows dropped: their river did not settle in time
    int lastSettleTicks() const { return settleT; }     // the ticks the last swapped-in window was settled for
    int lastTicks3D() const { return settle3D; }        // of those, the ticks run with the 3D boxes
    bool lastLate() const { return lateT; }              // the last swapped-in window went live out of its tick budget
    double lastBuildMs() const { return buildMs; }      // wall time of the last swapped-in window's build (the job)
    double lastSwapMs() const { return swapMs; }        // and of its swap (the caller's thread)
    double lastEdgeMs() const { return edgeMs; }        // (#6047) the last tick's exchange over the edge (the step's thread)
    int64_t sourceRateMm3s() const { return srcRate; }   // the window's inflow
    struct SourceAt { int i, j; int64_t rate; };         // region column
    std::vector<SourceAt> sources() const;               // the window's, column by column
    bool loaded(int i, int j) const;                     // the window simulates this column
    int64_t waterUm(int i, int j) const;                 // simulated + counted, else the store's; -1: never visited
    int64_t countedUm(int i, int j) const;               // of a loaded column: the part the window does not simulate
    int64_t underUm(int i, int j) const;                 // of a loaded column: its true bed under the window's floor, >= countedUm
    int64_t rockScans() const { return nRockScans; }     // (#6776) columns whose rock was read to keep their water: lidded ones
    // The ground as drawn: the source's bed, or the top of the ground a terrain edit set (not snapped to the solver's
    // steps); (#5854) where placed parts stand on it, the solver's bed over them, so water on a floor of blocks is drawn on
    // the blocks. -1: outside the window.
    int64_t groundUm(int i, int j) const;
    int rebuilds() const { return nRebuilds; }           // windows built again in place for new floors
    bool visited(int i, int j) const { return waterUm(i, j) >= 0; }
    // (#5991) waterUm and the true bed it stands on (um over the region's floor), loaded or stored: true. Else false, and
    // the source's generated water and bed: what a window would start the column with, so a column the store does not hold
    // answers as one that holds its generated water (#6244).
    bool columnWater(int i, int j, int64_t& um, int64_t& bedUm) const;
    bool holds(int i, int j) const { return waterUm(i, j) >= 0; }
    // (#5991) columnWater answers without sampling the source; false: a job is at it
    bool farReady(int i, int j, JobSystem* js) const { return holds(i, j) || generated->ready(source, i, j, js); }
    const std::shared_ptr<GeneratedColumns>& generatedColumns() const { return generated; }
    // (#5991) takeUm, but a column never visited is visited first (its generated water), so a far take gets real water
    int64_t takeFar(int i, int j, int64_t um);
    // (#5991) Into `out` (cleared): the tiles that differ from what was last handed out. Everything that can have changed
    // since: the window and kEdgeReach round it (also where it was at the last call), what takeUm and pourUm wrote to the
    // store, and at the first call the whole store. One receiver a site.
    void farDelta(FarTiles& out);
    void farTiles(const std::vector<std::pair<int, int>>& columns, FarTiles& out); // the same for the tiles of these columns
    // (#6079) Per region column, row by row: 1 where the store has it. Of a loaded save before the first update().
    std::vector<uint8_t> storedColumns() const;

    // The saved state (SaveSite): the store with the window's water written into it, and the ledger, both with the drops
    // that have not landed yet. Saving changes nothing. Loading is into a site that has had no update().
    // Returns the water in the file: of the columns that differ (see the top), the drops in the air with it.
    int64_t saveIo(s0save::Io& io);
    // (#6368) Saving only: saveIo without the window's motion, which is returned in `moving` (null: none) as copies of the
    // solver's arrays, independent of the site, for a worker to encode. io.list(moving->bytes()) then completes the words.
    int64_t saveWords(s0save::Io& io, std::shared_ptr<Motion>& moving);
    int savesBuilt() const { return nBuilt; } // saves that went over the site, not its cached words (#6244)
    int64_t savedTotalUm() const; // totalUm() + the drops in the air
    uint64_t savedHash() const;   // of every visited column's water and the ledger (not of the file)
    const Config& config() const { return cfg; }

    Ledger ledger() const;
    int64_t totalUm() const;          // stored columns the window has not loaded + the window
    int64_t massErrorUm() const;      // totalUm() against the ledger: 0
    int64_t worstMoveErrorUm() const { return worstErr; } // largest |massErrorUm| seen right after a swap

    // Face speeds (1e-9 m/s) of columns leaving the window, west and south faces, by region column. In memory only.
    struct LastVel {
        std::unordered_map<int64_t, std::array<int64_t, 2>> byKey;
        std::deque<int64_t> order; // insertion order, front is oldest; stale keys allowed
        static int64_t key(int i, int j) { return (int64_t)(uint32_t)i << 32 | (uint32_t)j; }
        bool get(int i, int j, int64_t& vx, int64_t& vy) const {
            auto it = byKey.find(key(i, j));
            if (it == byKey.end()) return false;
            vx = it->second[0];
            vy = it->second[1];
            return true;
        }
        void erase(int i, int j) { byKey.erase(key(i, j)); } // deque entry becomes stale
        void put(int i, int j, int64_t vx, int64_t vy, size_t cap = 200000) {
            if (vx == 0 && vy == 0) { // a zero speed erases its old entry
                erase(i, j);
                return;
            }
            const int64_t k = key(i, j);
            auto it = byKey.find(k);
            if (it != byKey.end()) { // update only, keep its original order position
                it->second = {vx, vy};
                return;
            }
            // Evict the oldest live entry once the queue holds cap entries, popping stale keys on the way.
            bool evicting = cap > 0 && (byKey.size() >= cap || order.size() >= cap);
            while (evicting && !order.empty()) {
                const bool live = byKey.erase(order.front()) > 0; // stale key: skip it, keep popping
                order.pop_front();
                if (live) break;
            }
            byKey[k] = {vx, vy};
            order.push_back(k);
        }
        size_t size() const { return byKey.size(); }
    };

private:
    // (#6047) One place a river leaves by: side, the middle of its columns along it, and every open column of that side
    // nearest to it (window column, generated depth). What left beyond the river's flow is credited by what each passed.
    struct Exit {
        int side = 0, p = 0;
        std::vector<std::pair<int32_t, int64_t>> cols;
        uint64_t passed = 0, over = 0; // sums of Rating over ticks: all, and over the generated depth's
    };
    struct Built {
        int ox = 0, oy = 0;
        std::unique_ptr<swe::Hybrid> h;
        std::vector<int64_t> genUm;   // window * window: the generated water over the true bed
        // (#6244) window * window: the water a column may be left out of a save with: what its first visit generates where
        // nothing was edited and no river runs; -1: it is always saved
        std::vector<int64_t> plainUm;
        struct Left { int32_t q; int64_t um, bed; bool open; }; // (#6244) a column a loaded save left out: the water and bed it
                                                               // had; (#6776) open: generated with no roof
        std::vector<Left> left;
        std::vector<int64_t> trueUm;  // window * window: the true bed, as the solver would snap it
        std::vector<int64_t> topUm;   // window * window: the highest floor the column can have
        struct Ground {               // the source's column, as spans() gives it to RockEdits
            int64_t bedUm = 0;
            int16_t roofK0 = 0, roofK1 = 0;
            std::vector<swe::SolidSpan> spans() const;
        };
        std::vector<Ground> ground;   // window * window
        // (#6047) the window and kEdgeReach columns round it, (window + 2 kEdgeReach) a side from (ox, oy) - kEdgeReach
        struct Land {
            Ground ground;            // the source's, as for a window column
            int32_t depthUm = 0;      // its generated water
            bool river = false, underSea = false; // Column::underSea
            int32_t cutUm = 0;                    // Column::cutUm
        };
        std::vector<Land> land;       // beyond the region: not set, and never read
        std::vector<uint8_t> wall;    // window * window: not loaded (an open side's column the river does not leave by)
        std::vector<uint8_t> river;   // window * window: a loaded river column
        std::vector<uint8_t> outCross; // window * window: bit s set where the column's flow or cross leaves by side s
        std::vector<Exit> exits;      // (#6047) where rivers leave
        // a source: a window column, and the most velocity (1e-9 m/s) its water arrives with, 0: none of its own (PushSources).
        // Poured in at rest it stood 0.4 m high at the edge, the head that brings it up to speed
        struct Src { int i, j; int64_t rate, velX = 0, velY = 0, lowRate = -1; }; // lowRate >= 0: the live rate, see Build
        std::vector<Src> srcs;
        std::vector<int32_t> sea; // (#6916) a mouth window's generated sea: what its settle takes water from, see Settle
        // a river's cross-section: n columns from (i, j) across the flow (axis 0: along x, sign), with its discharge
        struct Section { int i, j, n, axis, sign; int64_t rate; };
        std::vector<Section> sections; // only while the window has an inflow
        // settled: the steady flow's velocity on every column's west face and south face; empty: not settled. (Between
        // StartProfile and Settle: the profile's)
        std::vector<int64_t> velX, velY;
        bool whole = false;           // h is the settled run itself (no column of the window was visited before)
        int settleTicks = 0;          // ticks run; steady: it stopped changing in time (true where nothing had to settle)
        bool steady = true, stopped = false; // stopped: given up, the player had gone
        bool late = false;            // (#5854) not steady when its tick budget ran out: goes live all the same
        int ticks3D = 0;              // of settleTicks, those with the 3D boxes
        double ms = 0;                // the build's wall time (not sim state)
    };
    // A column the site already knows: its total water, its floor in the window (-1: not in it), and there its west and south
    // faces' velocity.
    struct Known { int64_t total = -1, floor = -1, velX = 0, velY = 0; bool raised = false, plain = false, pinned = false; int64_t rock = -1, bed = -1; bool kept = false; }; // raised: floor is over the rock; kept: kept speed from lastVel
                                                                                // plain: visited, left out of the save
    // (pinned, #6368: a resume; floor is then the saved floor less the true bed, and rock the saved true bed)
    struct Pending {                  // the build's inputs as they were at the request, kept for a job dropped unrun
        Built b;
        int ox = 0, oy = 0;
        int64_t at = 0;               // the live window's first tick to swap at
        bool left = false;            // the player left it behind: dropped at `at`, or once the drops have landed
        std::vector<Known> known;
        std::vector<int64_t> above; // see aboveEdges
        swe::RockEdits edits;
        std::vector<std::array<int, 4>> cut;
        std::atomic<bool> done{ false }, stop{ false }; // stop: do not settle on
        bool resume = false;          // (#6368) the saved window, to put `motion` into
    };
    struct Tile {                     // 16 x 16 columns of the store
        std::array<int64_t, 256> um{};
        std::bitset<256> seen;
        std::array<int64_t, 256> bed{}; // the true bed um was last kept over
        std::bitset<256> plain;         // (#6244) um is still what a first visit generates: not saved (only of seen ones)
        std::array<int64_t, 256> under{}; // (#6427) the water in the column's cellar, beside um
        // (#6776) surfaced: um was kept by a window, so bed + um + rockUnder (0 without an entry) is the surface it had, and
        // over a lid it comes back no higher. Not set (an old save, a far first visit): up to bed + the cap. rockUnder: the
        // rock between the bed and that surface, nonzero only. takeAt / pourAt leave both as stored: the surface moves with um.
        std::bitset<256> surfaced;
        std::map<int, int64_t> rockUnder;
    };
    using Bits = std::map<uint32_t, std::bitset<256>>; // per column, by TileKey
    static bool Has(const Bits& b, int i, int j);
    void unplain(Tile& t, int c);      // before um[c] changes
    void touch(int i, int j);          // the player, a source or an edit reached the column: always saved from now on
    int64_t takeAt(int i, int j, int64_t um); // takeUm / pourUm without the touch: the window's own edge exchange
    int64_t pourAt(int i, int j, int64_t um);

    bool covers(int x0, int y0, int px, int py) const; // a window at (x0, y0)
    void keepSurface(Tile& t, int c, int x, int y, int64_t um, int64_t trueBed) const; // (#6776) x, y: window column
    mutable int64_t nRockScans = 0;
    std::map<uint32_t, Tile> savedTiles() const;
    Ledger savedLedger() const;
    std::vector<Known> known(int nx, int ny) const; // of the window at (nx, ny), row by row
    friend struct GroundGolden; // (#6244) the test that pins what Build derives from a column
    static Built Build(const Config& cfg, const ColumnSource& src, int ox, int oy, const std::vector<Known>& known, const std::vector<int64_t>& above,
                       const swe::RockEdits& edits, const std::vector<std::array<int, 4>>& cut, JobSystem* js, const std::atomic<bool>* stop);
    // The water of the columns just outside a window at (nx, ny), side * window + along (swe::Side): -1: never visited
    std::vector<int64_t> aboveEdges(int nx, int ny) const;
    std::vector<std::array<int, 2>> WithCavities(const std::vector<std::array<int, 2>>& cols, Cavities& cavities, int atX, int atY,
                                                 const std::vector<uint8_t>& walls) const;
    // region column (i, j) as `edits` has it, for a window h where it is column (x, y): on its raised floor while that is over the new
    // ground. Updates the column's trueUm and topUm. (#6092) Its parts are cut open (RockEdits::column) unless its floor is raised or
    // totalUm of water over the ground would raise it: then the parts fill their columns, as a raised floor does.
    swe::ColumnRock rockOf(int i, int j, int x, int y, const swe::Hybrid& w, const Built::Ground& g, int64_t& trueBed, int64_t& top,
                           int64_t totalUm, Cavities& cavities) const;
    // Region columns (some outside the window or a wall: skipped) as `edits` has them now, into the window `h`
    swe::ColumnsDone applyEdits(const std::vector<std::array<int, 2>>& cols);
    // (#6427) the dug ground of window column (x, y) is rock at zUm; whether the straight line from a to b (x, y in window
    // columns, z in metres over the floor) meets none past its start
    bool groundAt(int x, int y, int64_t zUm) const;
    bool clearLine(Vector3 a, Vector3 b) const;
    // (#6427) the gap of window column (x, y) from the rock as the edits have it now; false: no closed cavity there
    bool closedGap(Cavities& cavities, int x, int y, Gap& out) const;
    swe::RockRuns cellarRock(int x, int y, const Gap& gap) const; // the column's true rock, all under the gap filled
    bool onRoof(int x, int y, const Gap& gap) const;             // the column's 2D bed is the gap's roof
    void findGaps(const std::vector<std::array<int, 2>>& cols, Cavities& cavities); // region columns into `gaps`
    void scanGaps(Cavities& cavities); // `gaps` anew for a window just built or restored
    // um of cellar water from column (i, j) that its own cellar has no room for: into the other columns of its cavity (of
    // the cavities beside it where the column is rock now). Returns what is left
    int64_t shareCellar(Cavities& cavities, int i, int j, int64_t um);
    void surfaceCellar(int i, int j, int64_t um); // what is left of it: onto the column, over its roof
    std::map<size_t, Gap> gaps;
    // (#6231) the shut columns that are due, sent again
    void retryShut();
    // a loaded column (window coordinates): water over the cap to the count; sets refloor when its floor no longer fits
    void settle(int i, int j);
    // (#6047) see the top. A column outside is its index k in `land`; a Basin is level water outside the window.
    struct Outside {
        int64_t bed = 0, um = 0, generated = 0;
        bool blocked = true, river = false, sea = false;
        int64_t surface() const { return bed + um; }
    };
    struct Basin {
        int64_t level = 0;
        bool sea = false;                // a sink: no columns of its own
        std::vector<int32_t> cells;
        std::vector<int64_t*> um;        // each cell's water in the store; null until it first changes
        std::vector<int64_t> at;         // the level each cell's water is written up to (flush)
        bool raised = false;             // level has gone up since the last flush
        std::priority_queue<std::pair<int64_t, int32_t>, std::vector<std::pair<int64_t, int32_t>>, std::greater<>> next; // round it, by surface
        int64_t in = 0;                  // this tick's water from the ring
        std::vector<std::pair<std::array<int, 2>, int64_t>> want; // ring columns it gives water back to
    };
    void evenEdge();
    void sinkSea(); // (#6417) see kSeaSinkUm
    void sourceSea(); // (#6433)
    void findEnclosed();
    Outside outside(int k) const;
    int neighbour(int k, int side) const; // -1: off `land`
    int walkDown(int k);
    Basin& basinAt(int k);
    void join(int id, int k);
    void around(int id, int k);
    void merge(int into, int from);
    void write(int id, size_t n, int64_t um);
    void flush(int id); // a raised level into the store, once however many steps it rose in
    void pour(int id, int64_t um);
    int64_t drain(int id, int64_t um);
    void dropBasins();
    // at a load: per window column, the water that leaves it and the surface it had; moved aside (empties `off`)
    void pourOff(std::map<size_t, std::pair<int64_t, int64_t>>& off);
    std::vector<std::array<int, 4>> cutBoxes(int nx, int ny) const; // the window's boxes a window at (nx, ny) makes again
    void submit();               // pend's build, on a job
    void trySwap(int px, int py); // from pend's tick on, once built: swaps it in, or drops it
    void swapIn(Built b);
    // (#6368) The window's moving state between two ticks, after the save's words. A load keeps it in `motion` until the
    // first update() builds the saved window again and puts it in (resume, restoreMotion). Anything that does not fit, or a
    // window column's stored water changed meanwhile: dropped, and the window is built from the water at rest.
    std::shared_ptr<Motion> captureMotion() const;
    void resume(int px, int py);
    bool restoreMotion(Built& b); // false: b is to be thrown away
    void staleMotion(int i, int j); // this column's stored water changes
    std::vector<uint8_t> motion;
    void refuse(const Built& b); // a build whose river did not settle
    void changedAt(const std::vector<std::array<int, 2>>& cols); // region columns: the refused origin is forgotten if one is in it
    // the window's columns to the store, but those a window at (nx, ny) carries over (keep; empty: none); ledger to `past`
    void close(int nx, int ny, const std::vector<uint8_t>& keep, std::map<std::array<int, 2>, int64_t>& stray);
    static void PushSources(swe::Grid& g, const std::vector<Built::Src>& s, int64_t ticks); // before each step of that many ticks: their water's velocity
    // dead: per column, bit `axis` set where its face toward -axis takes the new speed although both its columns are carried
    static void StartFlow(swe::Hybrid& w, int W, const std::vector<Built::Section>& s, const std::vector<uint8_t>& keep,
                          const std::vector<uint8_t>& dead);
    static int64_t FaceVel(const swe::Hybrid& w, int axis, int i, int j); // 1e-9 m/s; in 3D the two columns' mean
    // (#6008) The window's river bed (RiverRoughness), from the generated river. Null: the solver's own everywhere
    static std::shared_ptr<const swe::RiverBed> Roughness(const std::vector<Column>& col);
    // What the river's columns never visited start with: its steady profile (s0profile.h) down to `outlets` and to the water
    // that is there already. Into genUm, velX and velY
    static void StartProfile(Built& b, const std::vector<Column>& col, const std::vector<Known>& known, const std::vector<int64_t>& floor,
                             const std::vector<int>& outlets, std::shared_ptr<const swe::RiverBed> rough);
    // Runs a copy of the built window (known: what the site knows of its columns; floor: the floors) to its steady flow, and
    // makes that the generated water of the columns never visited
    // parts: the window's columns with placed parts (#6092), for that copy too
    static void Settle(Built& b, const Config& cfg, const swe::Config& c2, const swe::Terrain3& rock, const std::vector<swe::ColumnRock>& parts, const std::vector<Column>& col,
                       const std::vector<Known>& known, const std::vector<int64_t>& floor, JobSystem* js, const std::atomic<bool>* stop);
    static bool Fresh(const std::vector<Known>& known); // no column of it is in the live window
    // The same for a window that moved: only the river columns that came in and kNear tiles round them run, on the 2D grid.
    // One tile further the water is held as it is in the live window, which goes on unchanged.
    static void SettleStrip(Built& b, const Config& cfg, const swe::Config& c2, const std::vector<Column>& col, const std::vector<Known>& known,
                            const std::vector<int64_t>& floor, JobSystem* js, const std::atomic<bool>* stop);
    int64_t* stored(int i, int j);        // null: never visited
    const int64_t* stored(int i, int j) const;

    Config cfg;
    std::shared_ptr<const ColumnSource> source;
    JobSystem* jobs;
    std::unique_ptr<swe::Hybrid> h;
    std::shared_ptr<Pending> pend;
    LastVel lastVel;
    void rememberLeaving(int nx, int ny);
    int ox = 0, oy = 0;
    int atX = 0, atY = 0; // the player at the last update()
    std::vector<uint8_t> wall;
    std::vector<uint8_t> enclosed; // window * window: sea the player walled off (findEnclosed)
    bool enclosedStale = true;     // the window or the edits changed since
    std::vector<int64_t> counted, trueUm, topUm; // window * window, with wall
    int64_t countedSum = 0;
    bool refloor = false;     // a floor no longer fits: build again
    swe::RockEdits edits;                        // region columns
    std::vector<Built::Ground> ground;           // window * window, with wall
    std::vector<uint8_t> river;                  // window * window, with wall
    std::vector<uint8_t> outCross;               // window * window, with wall: bit s where the column leaves by side s
    std::vector<Exit> exits;                     // see Built
    // (#6047) the window ledger's left and sourced at the last tick, and what left by the exits beyond the river's flow
    int64_t seenLeftUm = 0, seenSourcedUm = 0, exitUm = 0;
    std::vector<Built::Land> land;               // (#6047) see Built
    // The water outside, found again after anything else changed it (a cache of the store: not saved).
    std::vector<std::unique_ptr<Basin>> basins;  // null: given up
    std::vector<int32_t> owner;                  // by column of `land`: its basin, -1: none
    std::vector<int32_t> target;                 // by ring column (side * window + along): where it drains to, -1: not found yet
    bool basinsStale = true;
    int joins = 0, walked = 0;                   // this tick
    std::vector<std::array<int, 2>> sinceBuild;  // changed while `pend` was building: it does not have them
    // (#6231) By region column (j, i). Not saved, as the edits and their shut pins are not: after a load the owner sends the
    // rock again. A window move keeps them.
    struct Shut {
        int sent = 0;    // times sent again
        int64_t due = 0; // the value of `ticked` to send it at; kSending: being sent now; kGivenUp: no more
    };
    static constexpr int64_t kSending = -1, kGivenUp = INT64_MAX;
    std::map<std::pair<int, int>, Shut> shutCols;
    int64_t ticked = 0; // ticks run, over every window (the window's own tickNo starts again after a move with no overlap)
    int nGivenUp = 0;
    bool deep = false;
    void checkDepth();
    int64_t builtAt = 0;      // the window's tick at its swap
    std::vector<Built::Src> srcs; // the window's
    std::vector<uint8_t> tiles; // scratch: the tiles whose water changed
    int nRebuilds = 0;
    int64_t loadedUm = 0;     // what the window was given (its ledger counts that as edits)
    int64_t dropTick = -1;    // the window's tick the last drop lands at
    struct Drop { int i0, j0, i1, j1; int32_t depthUm; int64_t apply; }; // region columns
    std::vector<Drop> dropped; // those that have not landed, for a save (and some that have, until the next drop)
    bool swapWaits = false;   // the last update() held a move back for a drop: no new drops
    int64_t srcRate = 0;
    int nMoves = 0, nStale = 0, nUnsteady = 0, settleT = 0, settle3D = 0;
    bool lateT = false;
    int badX = -1, badY = -1; // refused (its river did not settle): waits for a window to go live or rock in it to change
    double buildMs = 0, swapMs = 0, edgeMs = 0;
    int64_t worstErr = 0;
    Ledger past;              // closed windows', and every window's generated
    std::map<uint32_t, Tile> store;
    int64_t plainSum = 0;              // (#6244) the sum of um over the store's plain columns
    std::vector<int64_t> plainUm;      // window * window, see Built
    Bits touched;                      // see touch(); kept in the file for the columns it stores
    Bits skipped;                      // columns a loaded save visited and left out
    // (#6244) A save keeps every region's site: one nothing has happened to since the last save gives the same words again
    // instead of going over its window and store (16 regions after 10 km). `changes` is bumped by all that writes state.
    int64_t writeSave(s0save::Io& io);
    uint64_t changes = 0, wordsAt = ~0ull;
    int nBuilt = 0;
    std::vector<uint8_t> words;
    std::shared_ptr<Motion> wordsMotion; // of the same save as words (#6368)
    int64_t wordsUm = 0;
    std::shared_ptr<GeneratedColumns> generated = std::make_shared<GeneratedColumns>(); // columnWater's
    // (#5991) see farDelta
    void farTile(uint32_t key, FarTiles& out);
    std::map<uint32_t, std::shared_ptr<const FarTile>> farSent;
    std::set<uint32_t> farDirty;
    bool farBegun = false;
    int farOx = -1, farOy = -1; // the window's origin at the last farDelta; -1: no window
};

// (#5739) The site's water as the sidecar file keeps it. The key is the world seed, the body and the region's size: not the
// window. The game's glue holds one beside its Site and returns it from s0save::gHost.current. To load: build a Site, and
// before its first update() call s0save::Load(s0save::PathFor(worldSave), saveSite); on any result but Ok build the Site
// again (it fills as new).
// The version the words of a save (Site::saveIo) need: s0save::kRockVersion with rock under water (#6776), else
// kCellarVersion with cellar water (#6427), else kPlainVersion.
uint32_t WordsVersion(const std::vector<uint8_t>& words);

class SaveSite final : public s0save::Site {
public:
    SaveSite(s0sites::Site& site, uint32_t worldSeed, uint64_t bodyId) : site(site), seed(worldSeed), body(bodyId) {}
    uint64_t key() const override;
    void io(s0save::Io& io) override { site.saveIo(io); }
    uint32_t version() override;
    // (#6244) of the file's content, not of every column the site knows: a load gives back exactly that
    int64_t totalUm() const override;
    uint64_t stateHash() const override;

private:
    s0sites::Site& site;
    uint32_t seed;
    uint64_t body;
};

} // namespace s0sites

#endif
