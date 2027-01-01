#ifndef SWE_TIER_H
#define SWE_TIER_H

// (#4176 l) Hybrid 2D/3D switching, slice A: the tier mask and its triggers on the existing S0 voxel cells (no
// particles). Design: Z:\claude-media\notes\water\2026-12-15-hybrid-2d3d-switching-design.md (sections 1, 2.1, 6 S-A),
// with the user's answers of board 2495 (promote at receipt and apply 4 ticks later; caves layered 2D by default).
//
// TierMask (the decision, sim state, hashed)
// - One tier per sleep tile of tileSize x tileSize columns: D2 (shallow water, swe.h), D3 (voxel cells, swe3d.h), Sum
//   (reserved for slice C's link and stream objects; never set here).
// - Once per tick, after the step, decide() reads one ColumnProbe per column (from whichever side owns it) and returns
//   the tiles to promote and demote; the caller may veto demotes or add promotes (a region that must stay one box) and
//   then commit()s. Everything is integer and walks tiles and faces in index order: no clock, no thread count.
// - Promote (2D -> 3D), per tile; a triggering tile also promotes its 8 neighbours (halo, "refine early"):
//     G1 roof: a wet column with freeboard under its lid < 0.5 m (and depth >= min(0.5 m, half the headroom))
//     G2 fall: a face where the bed steps down and the water below lies > 1 m under the upwind surface, the throw u sqrt(2 db / g) > 0.5 dx and
//        q > 0.05 m^2/s (both tiles), TierConfig::fallTicks in a row, from fallMinDepthUm of water
//     (K1, K2 skip faces of bed-level sources and of columns full to their lid: a head there, not a surface)
//     K1 slope: |d eta| / dx > 0.5 on a face of wet columns, the deeper >= 0.5 m, on 3 consecutive ticks
//     K2 jump: flow from shallow to deep with Fr1 > 3 and dh > 0.5 m
//     K3 speed: a column at the 2D speed cap (20 m/s)
//     E1 event: receiveEvent() at tick T promotes, in the first decide() at or after T, every tile within the AABB dilated by the
//        radius plus one tile that is wet or within 2 columns of wet; the edit itself is applied at T + 4 (eventDelay)
//        by the caller. Events are never queued or capped.
//   G and K tiles are queued (persistent) in the order geometric, kinematic, tile index; at most 16 promote per tick.
// - Demote (3D -> 2D): every tick of a window W = 120 ticks, on every column and face of the tile: max |vz| < 0.3 m/s,
//   no airborne or hidden water (below the bed, or not one run from it), freeboard > 1 m, slope < 0.15, Fr < 2, no
//   supercritical (Fr > 1) flow into water > 0.2 m deeper, the tile's largest speed within 0.1 m/s of the window's
//   start; no promote trigger and no event in the tile or its 8 neighbours; and the tile 3D for at least W ticks.
//   The bands (0.5 / 0.15 slope, Fr 3 / 2, freeboard 0.5 / 1 m) are the hysteresis.
// - Not here (slice A): the K1 count is in ticks (the design says substeps); the per-column |u(t) - u(t - W)| test is
//   the tile's largest speed against the window's start; G2' and E2/E3 are slices B/C. G1 promotes because layered 2D
//   (Preissmann slot, study 3.5, the user's default for caves) does not exist yet; with it, only falling or splashing
//   water under a roof promotes.
//
// Hybrid (slice A's region on the voxel cells)
// - A 2D grid over the whole domain, the rock as voxels (Terrain3), and any number of 3D boxes (pass n; pass l had one,
//   the bounding rectangle of all D3 tiles). The region: the 8-connected components of the D3 tiles, each component's
//   bounding rectangle, and rectangles that overlap or touch (closer than one tile, diagonals included) merged until
//   none do, so at least one tile of 2D columns lies between two boxes (a port always reaches a 2D column). Each box is
//   full height, joined by Coupled with lateral ports (its faces are the mask's boundary). Every tile inside a box is
//   D3 (decide's demotes inside it are vetoed, 2D tiles inside it promoted). Boxes are walked in (y0, x0) order.
// - Sources (pass n): a tile holding a running source is never D3 (its triggers and its neighbours' halos are vetoed,
//   and a rectangle that would cover it is cut, below), so a source always pours into 2D outside the boxes. Pass l's
//   bounding box took G's 30 m^3/s source in, and it poured into a full bottom cell under 5 m of water.
// - Outlets (#4176): a tile with water on an outflow edge is never D3 either (cut along the edge): a box's side on
//   the grid's edge is a wall, so a box there dammed the river (measured: outflow 4.4 to 0 m^3/s once one stood there).
// - Placed parts (#6092): a tile near a wall that is open to the sky is never D3, nor one at a cut column (Hybrid::partTiles): 3D
//   cells pass about half of the weir law's flow over a crest and two thirds of it through a breach, and know no cuts. Roofed
//   places (Hybrid::roofTiles) go 3D as ever, and their walls stand in whole columns: also a dam's in a tile with a bridge.
// - Hold (pass n): a box keeps its rectangle (decide's demotes inside it vetoed) until it has been quiet for
//   TierConfig::regionHoldTicks (10 s): not grown, and none of its tiles with a K1/K2/K3/G2 trigger or airborne water
//   (G1, a roof, is geometry and does not count); then it shrinks to the rectangles of the tiles still D3 (or goes). Pass l's one
//   bounding box shrank as soon as its edge tiles demoted, so tiles that only filled it followed a moving bore in and
//   out within seconds (scene G: 7.12 s between two changes of one tile, against the 10 s flip-flop gate).
// - Conditional shrink (G seam): a box whose hold ran out shrinks only if the columns it gives back would stand within
//   TierConfig::shrinkStepUm (1 cm) of their neighbours; else it keeps its rectangle (checked again every tick). Pass n
//   shrank regardless and the box grew back within seconds (scene G: 23 box changes in 240-400 s, 13 now; the
//   flip-flop gate passes). The probe's depth is the column's volume from the bed (an underfilled cell no longer ends
//   the run), as the 2D depth a demoted column gets (its cells' total water).
// - Steady close (#4176): a box's columns may never stand within that 1 cm (a stream falling 2 cm a metre). So a box in which
//   nothing needs 3D (no trigger, roof, water over a gap, edit, take or pour) and no column's depth has moved by
//   steadyUm for steadyCloseTicks (60 s) closes whatever the step, all its columns to 2D as in a shrink (mass exact).
// - Cap (#4176): the boxes together hold at most maxCells3 cells, counting the layers the solver computes
//   (Cells::activeCells: up to two over the water, not the empty ones above). Joining tiles may fill 9/10 of it, the rest
//   is for water that rises in open boxes. Tiles that would pass that stay 2D: first the longest-steady boxes close to
//   make room, and if that is not enough the tiles are refused. An edit there still lands, on the 2D water, and is counted
//   The last 1/10 also serves the boxes an edit must open (a new opening under water, setColumns): they may fill the whole
//   cap, and if that is not enough, other boxes close for them, a fall's too, the longest without a trigger first;
//   never a box with a roofed column (2D has no roof) and none whose room is not needed. With the cap used up the
//   opening under the water stays shut (ColumnsDone::shut)
//   (capRefusedEdits, a log line). Boxes that pass the cap by themselves close, busy or not (not water 2D cannot hold).
// - (#6588) What joins an over-full region, where a fall is in play (in the group, or a fall's box standing): first the tiles of each event's own columns (a box with a fall and no roof is
//   dropped for them if that is what it takes), then the other tiles of the events, group by group, then the rest. A group
//   with a fall that does not fit whole is served seed by seed: roofs and airborne water first (what is left of them is
//   refused), then the other triggers, then the falls, the strongest first (discharge x drop, then tile index), each with
//   its halo; what is left of those stays 2D by choice. A dropped box keeps the tiles of earlier edits, and no box with
//   such tiles closes to make room for a fall group. Only tiles still in 2D are ranked, so a served one never loses its
//   place to a change of order; one that left 3D is not served in part again for regionHoldTicks.
// - A source's tile is cut out along its tile column: the column's D3 tiles inside the rectangle go back to 2D (and a
//   held rectangle is split there).
// - When the region changes only the boxes whose rectangle changed are rebuilt (the others keep their cells, ports and
//   port velocities): water of columns that leave every box goes to their 2D columns (sum of the fills, mass-weighted
//   velocity onto the faces), the cells a new box shares with old ones are copied (fill and momentum), columns that
//   enter are filled from their bed up with their 2D depth and velocity. Every move is one integer applied to both
//   sides through Ledger::seam and Ledger3::ports: g.seam + the boxes' ports (with those of boxes gone, kept in a
//   retired ledger) == 0 holds across rebuilds, and the mass of 2D + 3D never changes (a lake at rest round-trips
//   bit-exact, unit test). Port velocities of a rebuilt box restart at 0.
// - The 2D bed of a column is the top of the rock run from the bottom, plus the solid share of the cell on it (#5334,
//   Terrain3::setBedUm: the true ground height; none set: whole cells, as before); its lid the next rock above. 2D and 3D
//   use the same integer (bedUm), so a level and a depth are the same on both sides of a switch. A box's cells carry the
//   shares (Cells::setShareUm). While a column has a share the state hash also covers the beds; without one it is as before.

#include "swe3d.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <functional>
#include <map>
#include <set>
#include <memory>
#include <utility>
#include <vector>

class JobSystem;

namespace swe {

// (#6588) For the scenario runner's print only, over every Hybrid of the process: no water reads it, and it is in no state
// hash and no save. peak is cells3() of one Hybrid after an evaluate, cap that Hybrid's maxCells3 (-1: none evaluated).
// tiles: tile-ticks, each tile capRegion refused (an edit's, or of a group without a fall) counted again on every evaluate
// (openBoxes not counted). kept: the same count for tiles of falls that stay 2D by choice.
// out and in: water (um) the ledgers booked away or added across a terrain or roof change, summed change by change.
struct PrintStats {
    std::atomic<int64_t> peak{ 0 }, cap{ -1 }, refused{ 0 }, tiles{ 0 }, kept{ 0 }, outUm{ 0 }, inUm{ 0 };
    void booked(int64_t um) { if (um < 0) outUm -= um; else inUm += um; }
};
inline PrintStats gPrintStats;

enum class Tier : uint8_t { D2 = 0, D3 = 1, Sum = 2 };

// What the triggers see of one column, from the side that owns it.
struct ColumnProbe {
    int64_t bedUm = 0;
    int64_t lidUm = INT64_MAX;  // floor of the first rock above the bed (cave roof, overhang, lintel); INT64_MAX: sky
    int64_t depthUm = 0;        // water over the bed, volume per footprint (min(f, cap) per cell in 3D)
    int32_t uMmS = 0, vMmS = 0; // depth-averaged velocity
    int32_t vzMaxMmS = 0;       // largest |vertical speed| of the column's water (3D; 0 in 2D)
    bool airborne = false;      // unsupported water (3D)
    bool hidden = false;        // water a 2D column cannot hold: below the bed (a cave), or not one run from the bed
    bool source = false;        // a bed-level source: its pile-up is a boundary condition, not a surface (no K1/K2;
                                // a pour from height is E3, slice C)
    int64_t surfUm() const { return bedUm + depthUm; }
};

struct TierConfig {
    int tileSize = 16;            // columns per tile edge (the 2D sleep tile)
    int cellMm = 1000;            // column size
    int halo = 1;                 // tiles round a triggering tile that promote with it
    int margin = 1;               // (#6588) the same round an edit's tiles and a roof-only (G1) tile
    int windowTicks = 120;        // W: demote after W steady ticks, never within W of promoting
    int eventDelayTicks = 4;      // E1: apply at receipt + this
    int maxPromotePerTick = 16;   // queued G/K tiles promoted per tick
    int wetUm = 10000;            // 1 cm: thinner is a film
    int minDepthUm = 500000;      // K1/K2 need this much water (2 particle layers)
    // promote
    int roofFreeboardUm = 500000;
    int fallDropUm = 1000000;
    int throwPermilleDx = 500;
    // (#4176) G2 in a 2D tile counts once it has lasted this many ticks. Over 1 for rivers: the trough of a wave that runs down
    // rapids meets the rule for 3 to 8 ticks at each step, and the box it opened there held the river up for good
    int fallTicks = 1;
    int fallMinDepthUm = 0; // and only from water this deep at the lip
    int64_t fallMinQE9 = 50000000; // q > 0.05 m^2/s (depth um * mm/s = 1e-9 m^2/s)
    int slopePermille = 500;
    int slopeTicks = 3;
    int jumpFrPermille = 3000;
    int jumpDhUm = 500000;
    int speedCapMmS = 20000;
    // (#4176) true: a steep surface (K1) and a jump (K2) alone open no 3D box; roofs, falls, edits, drops, airborne water and
    // the speed cap (K3) do. For rivers: 3D cells hold a plain channel up (0.26 m in a 13 m wide one)
    bool plainIn2D = false;
    // demote (hysteresis)
    int demoteSlopePermille = 150;
    int demoteFrPermille = 2000;
    int demoteDhUm = 200000;
    int demoteVzMmS = 300;
    int demoteFreeboardUm = 1000000;
    int demoteDuMmS = 100;
    // (pass n, Hybrid) a box keeps its rectangle until it has been quiet this long (no growth, and no kinematic trigger,
    // fall or airborne water in it); then it shrinks to what its tiles still need. 10 s: the flip-flop gate's span
    int regionHoldTicks = 400;
    // (#4176 G seam, Hybrid) a box whose hold ran out shrinks (or goes) only if the columns it gives back to 2D would
    // stand within this of their neighbours (the S0 seam-step gate, 1 cm): each leaving column's level after demote
    // (bed + its 3D water, columnWaterUm) against every 4-neighbour's level (2D surface, the 3D volume level of a column
    // that stays in a box, or another leaving column's), both wet, neither a source or at its lid. Over it the box
    // keeps its rectangle this tick (shrinkRefusals counts them). 0: off
    int shrinkStepUm = 10000;
    // (#4176, Hybrid) the steady close: a box whose columns' depths all stayed within steadyUm of what they were
    // steadyCloseTicks ago, with nothing in it that needs 3D, goes back to 2D over any step. steadyCloseTicks 0: never
    int steadyCloseTicks = 2400;
    int steadyUm = 20000;
    // (#4176, Hybrid) the most cells (Cells::activeCells) all boxes together may hold; 0: no limit. At the limit a box that
    // has been steady for capCloseTicks may close early for a new one, the longest-steady first
    // 20,000: about 5 ms (the 8 ms of all water less about 3 ms of 2D) at 230 ns a cell and tick on 4 threads for a thin
    // stream (SweHybrid.BoxCostStudy at -O3: 507 ns on 1 thread, 2.2 times faster on 4, both on a busy machine: to be
    // confirmed on a quiet one). Deep moving water costs about 3 times as much a cell (two substeps, more of them full)
    int64_t maxCells3 = 20000;
    int capCloseTicks = 120;
};

// What the triggers found in one tile this tick (decide's scratch; reads for tests and the debug view).
enum TierWhy : uint8_t { WhyG1 = 1, WhyG2 = 2, WhyK1 = 4, WhyK2 = 8, WhyK3 = 16, WhyAir = 32, WhyEvent = 64 };

struct TierDecision {
    std::vector<int> promote, demote; // tile indices, ascending
};

// (#4903) The probes Hybrid keeps across ticks (#4901) and decide() reads, per tile (tileSize columns a side): a tile
// holds a block of its columns' probes (w x h, row-major in the tile) only while one of them differs from its column's
// dry probe; the probe of every other column is its dry probe, derived on read and not stored. A dry probe is what a 2D
// column without water gives: its bed and lid (the layers kb, kl times cellUm; kl == nz: sky), its source flag, and
// zero for the rest. at() returns exactly the probe last set() (or the dry one, before any). A tile without water costs
// 8 B (its block pointer) and 4 B (its count), not 40 B per column. set() and trim() on tile t touch only tile t: the
// tiles can be set on the pool, one thread per tile.
class ProbeStore {
public:
    struct Dry { const int32_t* kb = nullptr; const int32_t* kl = nullptr; const uint8_t* src = nullptr; int nz = 0; int64_t cellUm = 0;
                 const int32_t* share = nullptr; };   // (#5334) share: um of rock over layer kb's floor; nullptr: none
    void reset(int nx, int ny, int tileSize);           // every tile dry, no blocks
    void bind(const Dry& d) { dry = d; }                // where the dry probes come from (the caller's per-column tables)
    bool sized(int nx_, int ny_, int tileSize) const { return nx == nx_ && ny == ny_ && S == tileSize && !blk.empty(); }
    int tileOf(int i, int j) const { return (j / S) * tx + i / S; }
    ColumnProbe dryProbe(size_t q) const {
        ColumnProbe p;
        p.bedUm = dry.kb[q] * dry.cellUm + (dry.share ? dry.share[q] : 0);
        p.lidUm = dry.kl[q] < dry.nz ? dry.kl[q] * dry.cellUm : INT64_MAX;
        p.source = dry.src[q] != 0;
        return p;
    }
    ColumnProbe at(int i, int j) const {
        const int t = tileOf(i, j);
        const ColumnProbe* b = blk[(size_t)t].get();
        if (!b) return dryProbe((size_t)j * nx + i);
        const int x0 = (t % tx) * S, y0 = (t / tx) * S;
        return b[(size_t)(j - y0) * std::min(S, nx - x0) + (i - x0)];
    }
    const ColumnProbe* block(int t) const { return blk[(size_t)t].get(); }  // nullptr: every probe of t is dry
    // column (i, j) of tile t := p; true when it changed. The block is made (filled with the dry probes) on the first
    // probe that is not dry
    bool set(int t, int i, int j, const ColumnProbe& p);
    void trim(int t);           // frees t's block when every probe in it is dry
    void materialize(int t);    // gives t a block (of its current probes) if it has none: before its dry probes change
    void recount(int t);        // after the dry probes of t changed: its count of probes that are not dry
    // a test's dense field (every tile with a block)
    void assignDense(int nx, int ny, int tileSize, const std::vector<ColumnProbe>& P);
    size_t bytes() const;       // the blocks, their pointers and counts
    int blocks() const;         // tiles holding a block
private:
    int nx = 0, ny = 0, S = 1, tx = 0, ty = 0;
    std::vector<std::unique_ptr<ColumnProbe[]>> blk;
    std::vector<int32_t> wet;  // per tile: probes in its block that are not dry
    Dry dry;
    size_t tileCols(int t) const {
        const int x0 = (t % tx) * S, y0 = (t / tx) * S;
        return (size_t)std::min(S, nx - x0) * std::min(S, ny - y0);
    }
};

class TierMask {
public:
    TierMask(int nx, int ny, const TierConfig& cfg);
    const TierConfig& config() const { return cfg; }
    void setMaxCells3ForTest(int64_t v) { cfg.maxCells3 = v; }   // set-up only (tests): lower the cap once boxes stand
    int tilesX() const { return tx; }
    int tilesY() const { return ty; }
    int tileCount() const { return tx * ty; }
    int tileOf(int i, int j) const { return (j / cfg.tileSize) * tx + i / cfg.tileSize; }
    Tier tier(int t) const { return (Tier)tierV[t]; }
    int count(Tier w) const;
    // E1: an edit or blast over columns [i0, i1] x [j0, j1] (inclusive) with this radius in columns, received at
    // tick. Its tiles promote in that tick's decide(); returns the tick the caller applies the edit at.
    int64_t receiveEvent(int64_t tick, int i0, int j0, int i1, int j1, int radius);
    // The triggers and the window over probes[j * nx + i] (all columns), at tick.
    // (#4901) What a tile's columns and faces give (the G1, G2, K2, K3 and airborne bits, the K1 face, the per-column
    // and per-face demote tests, the largest speed) depends only on the probes of its columns and of the columns beside
    // its edges, so it is kept per tile. changed (one entry per tile, 1: a probe of the tile changed since the last
    // decide) lets decide scan only the changed tiles and their 4 neighbours and reuse the rest; nullptr scans every tile
    // (and the next call with changed scans every tile again: these probes may not be the caller's). The same decision
    // either way.
    TierDecision decide(int64_t tick, const std::vector<ColumnProbe>& probes, const std::vector<uint8_t>* changed = nullptr);
    // (#4903) the same over a ProbeStore with this mask's tiles (Hybrid's)
    TierDecision decide(int64_t tick, const ProbeStore& probes, const std::vector<uint8_t>* changed = nullptr);
    int64_t tilesScanned() const { return nScanned; }  // (#4901) tiles decide() has scanned since set-up
    // (#4901) the tiles' scans run on the pool (each tile writes only its own values: the same decision for any thread
    // count); nullptr: on the calling thread
    void setJobs(JobSystem* js) { jobs = js; }
    // Applies the decision (possibly edited by the caller) and this tick's counters.
    void commit(int64_t tick, const TierDecision& d);
    void forceTier(int t, Tier w) { tierV[t] = (uint8_t)w; } // set-up only (tests)
    void promoteNow(int64_t tick, int t);                    // (#5863) a D2 tile to D3, outside decide and commit
    void demoteNow(int64_t tick, int t);                     // (#4176) a D3 tile to D2, the same way
    // (#4903, Sites) copies mask o's tiles (tier, queue, window, counters) into this one, o's tile (a, b) at (a + dtx,
    // b + dty), appends o's events shifted by as many columns and adds its counts. Same tileSize; o inside this mask.
    // The next decide() scans every tile (the same decision as the cached scan).
    // Returns false, touching nothing, when those preconditions fail.
    bool absorb(const TierMask& o, int dtx, int dty);
    // (#4903, Sites slice 3) this fresh mask takes o's tiles from (dtx, dty) on, as many as it has, with all of o's events
    // and counts. Refused (false, nothing touched) when a tile left out is 3D or queued, or an event reaches out of the
    // kept columns. The history of the tiles left out (ages, last change, last event) goes: a D2 tile's decisions do not
    // read it.
    bool crop(const TierMask& o, int dtx, int dty);
    // (#4176, swe_carry.cpp) this fresh mask takes the tiles it shares with o, o's tile (a + tx0, b + ty0) at (a, b)
    void carry(const TierMask& o, int tx0, int ty0);
    // sets live[t] = 1 for every tile that is 3D or queued, or that a received event not yet processed reaches
    void markLive(std::vector<uint8_t>& live) const;
    // (#6368, swe_state.cpp) the tiles' tiers, queue, windows and counters, the events; into a mask of the same tiles
    void captureState(StateOut& w) const;
    bool restoreState(StateIn& r);
    uint64_t hash() const;
    // reads
    uint8_t why(int t) const { return whyV[t]; }       // last decide()'s triggers in the tile
    int changes(int t) const { return changesV[t]; }   // promotions + demotions since set-up
    int64_t lastChange(int t) const { return lastChangeV[t]; }
    // (#6588) 3D, and an event reached it since it became 3D or made it so
    bool edited(int t) const { return tierV[t] == (uint8_t)Tier::D3 && lastEventV[t] > INT64_MIN / 2 && lastEventV[t] >= lastChangeV[t]; }
    int steadyTicks(int t) const { return steadyV[t]; }
    int pending() const;                               // queued G/K tiles
    // (#4176) a wet column of the tile has its lid within demoteFreeboardUm, or water a 2D column cannot hold (last decide)
    bool needs3D(int t) const { return cNeed[t] != 0; }
    // (#6588) the tile's strongest fall face (discharge x drop) of the last decide; 0 without G2
    int64_t fallStrength(int t) const { return whyV[t] & WhyG2 ? cFall[t] : 0; }
    struct Edit { int i0, j0, i1, j1; };               // columns, inclusive
    const std::vector<Edit>& lastEdits() const { return edits; }   // the events the last decide() took
    int64_t promotions() const { return nProm; }
    int64_t demotions() const { return nDem; }

private:
    TierConfig cfg;
    int nx, ny, tx, ty;
    std::vector<uint8_t> tierV, whyV, pendV;  // pend: 0 none, 1 geometric, 2 kinematic
    std::vector<int32_t> ageV, steadyV, k1V, fallV, baseSpeedV, changesV;
    std::vector<int64_t> lastEventV, lastChangeV;
    // decide's scratch, applied by commit
    std::vector<int32_t> nSteady, nK1, nFall, nBase;
    std::vector<uint8_t> nPend;
    std::vector<int64_t> nLastEvent;
    struct Event { int i0, j0, i1, j1, radius; int64_t receipt, apply; };
    std::vector<Event> events;
    void copyFrom(const TierMask& o, int sx, int sy, int w, int d, int dtx, int dty);   // absorb and crop
    int64_t nProm = 0, nDem = 0;
    // (#4901) per tile, from the last scan of its columns and faces: trigger bits, demote-calm, a K1 face, largest speed
    void scanTile(int t, const ProbeStore& P);
    std::vector<uint8_t> cWhy, cCalm, cK1, cNeed;
    std::vector<Edit> edits;
    std::vector<int32_t> cSpd;
    std::vector<int64_t> cFall;
    bool cOk = false;      // the per-tile values are from the probes the caller passes with `changed`
    int64_t nScanned = 0;
    std::vector<int> scanList;
    JobSystem* jobs = nullptr;
};

// Rock voxels over the whole domain, 1 cell (cellMm) per column and layer, layer 0 at z = 0. (#5334) The ground's true height
// is set per column with setBedUm; a column without one has its bed on the top of its rock, a whole layer.
struct Terrain3 {
    int nx = 0, ny = 0, nz = 0;
    std::vector<uint8_t> rock;  // column after column: what reads it walks a column up (#6503)
    Terrain3() = default;
    Terrain3(int nx_, int ny_, int nz_) : nx(nx_), ny(ny_), nz(nz_), rock((size_t)nx_ * ny_ * nz_, 0) {}
    bool solid(int i, int j, int k) const { return rock[((size_t)j * nx + i) * nz + k] != 0; }
    void set(int i, int j, int k, bool s) { rock[((size_t)j * nx + i) * nz + k] = s ? 1 : 0; }
    int groundK(int i, int j) const;  // first open layer from the bottom (nz: all rock)
    int lidK(int i, int j) const;     // first rock layer above groundK (nz: none)
    // (#5334) The bed of column (i, j) at bedUm, micrometres above z = 0, not rounded to layers. Kept as SnapBedUm(bedUm)
    // (swe3d.h): moved by at most cellUm / 8, only where under a quarter of the bed's cell would stay open, so that 2D and
    // 3D share one height. Below 0: 0; at or over the top layer's top: all rock. The rock from the bottom then ends at the
    // bed's layer: layers under it become rock, layers from it up to the old ground open; rock above (a roof) stays. Returns
    // the height kept. A set() that afterwards moves the column's groundK drops the part of a layer. cellUm is the cell edge
    // (Config::cellMm * 1000): change it before the first setBedUm.
    int64_t setBedUm(int i, int j, int64_t bedUm);
    int64_t bedUm(int i, int j) const { return groundK(i, j) * cellUm + shareUm(i, j); }
    int32_t shareUm(int i, int j) const;   // um of rock in the open layer groundK: 0 to 3/4 of a cell
    int64_t cellUm = 1000000;
private:
    std::vector<int64_t> bedTop;      // per column the last setBedUm's height (0: none); empty until one has a share
};

// ---- Rock that changes at run time (#5863): digging, dams, placed parts ----

struct SolidSpan { int64_t z0Um = 0, z1Um = 0; };   // solid from z0 up to z1, um above z = 0

// (#6092) A solid part cell seen from above: a convex four-cornered area, corners in order (either way round), and its height. um
// in the caller's columns: column (i, j) is [i, i + 1) x [j, j + 1) metres.
struct Footprint {
    std::array<int64_t, 4> x{}, y{};
    int64_t z0 = 0, z1 = 0;
};

// Everything solid in column (i, j), in any order; spans may touch or overlap. The ground is { 0, its height }; a roof, a wall
// or a floor over it is one more span. No span: open down to z = 0. A part that fills only some of the column's square
// metre is the caller's choice: solid here means no water passes.
struct ColumnRock {
    int i = 0, j = 0;
    std::vector<SolidSpan> solid;
    // (#6092) Placed parts stand in the column. If it is open to the sky, the water round it stays 2D, and `solid`'s top is
    // the bed as given, not SnapBedUm's. Not set: as any rock.
    bool placed = false;
    Cut cut;                      // (#6092) what the parts leave open of it (s0parts::OpeningOf); `solid` is then the ground and roofs
    // (#6092) The ground and every part over its whole square (s0parts::Tracker::Column), as without #6092: how the column stands at
    // a roofed place, where water is 3D (Hybrid::partTiles). Empty: `solid`, and rock up to the cut's top. A caller that has the parts'
    // spans gives at least the ground here ({ 0, 0 } if none): a part that just reaches into a column can cut it and be in no span.
    // To RockEdits (RockOf::Parts) the parts alone, always with a cut
    std::vector<SolidSpan> whole;
    // (#6092) To RockEdits (RockOf::Parts): the part cells over the column, in the owner's columns; `solid` is then their spans
    // (s0parts::Tracker::Next gives both). RockEdits::column makes placed, cut, solid and whole of them over the ground there is.
    std::shared_ptr<const std::vector<Footprint>> cells;
    // (#5854) RockOf::Ground: the ground's height before SnapBedUm is under sea level, also where `solid` holds it snapped up to it
    bool underSea = false;
};

// Who says a column is solid. The two are kept apart (RockEdits) so that a terrain edit and a placed part need not know of
// each other: a column is solid where either is.
enum class RockOf : uint8_t { Ground, Parts };

// What a setColumns call did.
struct ColumnsDone {
    int changed = 0;       // columns whose rock is now another
    int64_t movedUm = 0;   // water the new rock pushed out: to the neighbours, else up onto the rock
    int shut = 0;          // columns whose new opening UNDER their water stays rock, for want of a 3D box (TierConfig::maxCells3)
    int64_t lostUm = 0;    // water with no open column left anywhere to go to (all rock): taken off as an edit
    std::vector<int> shutColumns; // the shut ones, j * nx + i
};

// One column as RockColumns stores it: the solid layers as runs k0, k1 and the solid share of the ground's layer.
struct RockRuns {
    std::vector<int32_t> runs;
    int32_t share = 0;
    int groundK() const { return !runs.empty() && runs[0] == 0 ? runs[1] : 0; }
};
// Clips the spans to [0, nz * cellUm], drops the empty ones, sorts them, and gives the ground's height as given, before
// SnapBedUm: what is drawn. used (if asked): the ground is the first `used` of the sorted spans.
int64_t GroundTopUm(std::vector<SolidSpan>& solid, int nz, int64_t cellUm, size_t* used = nullptr);
// The runs of these spans. The ground (the spans that reach down to z = 0) keeps its height as Terrain3::setBedUm does. A
// span over it is rounded to whole layers, at least one. A gap under it of less than a quarter cell, or that rounds away,
// is shut.
// exact (#6092): the ground's height as given; only for a column no box ever covers (3D cells need a quarter of the cell open).
RockRuns RunsOf(std::vector<SolidSpan> solid, int nz, int64_t cellUm, bool exact = false);

// (#4903) The rock as Hybrid keeps it: each column's solid layers as maximal runs [k0, k1), ascending. Memory grows with
// the columns and their runs (4 B per column + 8 B per run), not with nx * ny * nz as Terrain3's voxels (1 B per
// layer). solid, groundK, lidK and shareUm answer exactly as Terrain3's. (#5334) 4 B more per column if any has a share.
struct RockColumns {
    int nx = 0, ny = 0, nz = 0;
    RockColumns() = default;
    explicit RockColumns(const Terrain3& t);
    bool solid(int i, int j, int k) const;
    int groundK(int i, int j) const;  // first open layer from the bottom (nz: all rock)
    int lidK(int i, int j) const;     // first rock layer above groundK (nz: none)
    // column (i, j)'s runs: runs[2 r] (k0), runs[2 r + 1] (k1) for r in [first(i, j), first(i, j) + count(i, j))
    uint32_t first(int i, int j) const { return off[(size_t)j * nx + i]; }
    uint32_t count(int i, int j) const { const size_t q = (size_t)j * nx + i; return off[q + 1] - off[q]; }
    int32_t shareUm(int i, int j) const { return share.empty() ? 0 : share[(size_t)j * nx + i]; }
    RockRuns column(int i, int j) const;
    std::vector<SolidSpan> spans(int i, int j) const;           // as ColumnRock::solid
    void replace(const std::map<size_t, RockRuns>& cols);       // by column j * nx + i; reads every column once
    size_t bytes() const { return off.size() * sizeof(uint32_t) + runs.size() * sizeof(int32_t) + share.size() * sizeof(int32_t); }
    std::vector<uint32_t> off;        // nx * ny + 1, in runs
    std::vector<int32_t> runs;        // k0, k1 per run
    std::vector<int32_t> share;       // (#5334) nx * ny: um of rock over groundK's floor; empty: none has any
    int64_t cellUm = 1000000;         // Terrain3::cellUm
};

// The changed columns of a terrain, ground and parts apart, for an owner of a Hybrid. Columns are the owner's.
class RockEdits {
public:
    void set(RockOf what, const ColumnRock& c);
    bool has(int i, int j) const { return cols.count({ j, i }) > 0; } // rock was sent for the column
    // the column's opening under its water had no room (ColumnsDone::shut): solid up to bedUm until the next set of it
    void shut(int i, int j, int64_t bedUm) { cols[{ j, i }].shutUm = bedUm; }
    void unshut(int i, int j); // the pin off again, for a column to be sent once more
    // everything solid in column (i, j): the ground set, or `ground` if none was, and the parts. (#6092) Parts sent with their
    // cells are cut open over that ground (s0parts::OpeningOf, tens of microseconds); not with open = false: the column is
    // solid over the parts' whole height, as where the water knows no cuts (a raised floor, the store outside a window)
    ColumnRock column(int i, int j, std::vector<SolidSpan> ground, bool open = true) const;
    // (#6433) any part is in column (i, j), also one with no cut or cells
    bool builtOn(int i, int j) const {
        const auto it = cols.find({ j, i });
        return it != cols.end() && !it->second.parts.empty();
    }
    // (#6092) parts are in the column that can stand cut or whole there: column() gives ColumnRock::whole
    bool hasParts(int i, int j) const {
        const auto it = cols.find({ j, i });
        return it != cols.end() && (it->second.cells || !it->second.whole.empty() || !(it->second.cut == Cut{}));
    }
    // the ground set for column (i, j), no parts; null: none was
    const std::vector<SolidSpan>* dug(int i, int j) const {
        const auto it = cols.find({ j, i });
        return it != cols.end() && it->second.dug ? &it->second.ground : nullptr;
    }
    // (#5854) ColumnRock::underSea of the ground set for column (i, j); false: none was
    bool dugUnderSea(int i, int j) const {
        const auto it = cols.find({ j, i });
        return it != cols.end() && it->second.underSea;
    }
    // fn(i, j) for every changed column in [x0, x1) x [y0, y1), by row
    template <class F> void each(int x0, int y0, int x1, int y1, F&& fn) const {
        for (auto it = cols.lower_bound({ y0, x0 }); it != cols.end() && it->first.first < y1; ++it)
            if (it->first.second >= x0 && it->first.second < x1) fn(it->first.second, it->first.first);
    }
    size_t size() const { return cols.size(); }
private:
    struct Both { bool dug = false; std::vector<SolidSpan> ground, parts, whole; int64_t shutUm = 0; bool placed = false; Cut cut;
                  std::shared_ptr<const std::vector<Footprint>> cells; bool underSea = false; };
    std::map<std::pair<int, int>, Both> cols;               // by (j, i)
};

class Hybrid {
public:
    // c3 gives the 3D model's settings (nx, ny, nz are set from the box and the terrain); c2 the grid (nx, ny must
    // match the terrain). The 2D bed is set from the terrain (its cellUm must be c2.cellMm * 1000 if it has shares).
    Hybrid(const Config& c2, const Config3& c3, const Terrain3& terr, const TierConfig& tc);
    ~Hybrid();
    void setJobs(JobSystem* js);
    // set-up and sources: in the 2D column, or the column's bottom open cell while it is in the box
    void setDepthUm(int i, int j, int32_t depthUm);   // 2D only (set-up before the first evaluate)
    void setSourceMm3s(int i, int j, int64_t rateMm3s);
    // E1: a block of water depthUm deep dropped over columns [i0, i1] x [j0, j1], received now and applied
    // eventDelay ticks later (in 2D: onto the column; in 3D: into the highest open cell, falling). Returns the apply
    // tick.
    int64_t receiveDrop(int i0, int j0, int i1, int j1, int32_t depthUm);
    // (#4176) Pumps and buckets: applied at once, between ticks (main thread), in 2D and in a box alike, counted in edits. No
    // event: the ordinary triggers decide the tier. Both return the um moved; 0 outside the grid or for um <= 0.
    // take: min(um, columnWaterUm), in a box from the top cell down. pour: onto the column's water (its bed when dry), at
    // rest; no higher than the lid, or the top layer under open sky, so it never overfills a cell: what does not fit is not added.
    int64_t takeUm(int i, int j, int64_t um);
    int64_t pourUm(int i, int j, int64_t um);
    // (#5863, swe_columns.cpp) These columns' rock is now this, applied at once, between ticks (main thread). Each entry is
    // the whole column; of two for one column the last counts, columns outside the grid or unchanged do nothing. A dam, a dig
    // and a placed or removed part are all this call.
    // - Water where rock comes in goes to the wet columns round it (a few cm each), else up onto the new rock. All other
    //   water stays, so a dug column's level drops and its neighbours flow in. Exact integers: totalUm() stays (but lostUm).
    // - A box over a changed column gets the rock in its cells; its ports are made again where its edge changed.
    // - An edit that touches water is an E1 event: the wet tiles round it go 3D at the next evaluate, within maxCells3.
    // - As at set-up a 2D column stands for its LOWEST opening: list a cave under dry ground only if this water may reach it,
    //   else leave its height solid. An opening under a column's own water needs a 3D box, made here; without room for
    //   one the opening stays shut (ColumnsDone::shut; send the column again later).
    // The state follows from the state and the list, for any thread count. Not for a Hybrid of swe::Sites (its world's rock
    // would differ).
    ColumnsDone setColumns(const std::vector<ColumnRock>& cols);
    // Pours um of water that something under column (i, j) pushed out: over the wet columns round it, as setColumns does. Counted in
    // edits; returns the um poured
    int64_t pourAroundUm(int i, int j, int64_t um);
    // (#6092) Per tile, from the rock alone (never the water, so only an edit changes it): 1 = no box may cover it. That is a tile with
    // a cut column in it or within one column of it (a box there would be a hole in the wall, or shut the opening), or with a placed
    // column under open sky in it or within kPartHalo columns. Never a roofed place (roofTiles): there 3D wins, and its columns and
    // those one column round it stand whole (ColumnRock::whole), as without #6092.
    static constexpr int kPartHalo = 4;   // GUESS from one 2D run: the surface starts to fall 3 to 4 columns before a 4 m breach
    const std::vector<uint8_t>& partTiles() const { return partT; }
    // (#6092) 1 = a roofed place: a tile with a roof in it (of ground, or of parts, `whole` deciding) or with a wall that holds a roof
    // of parts beside it; and every tile in the rectangle round such tiles with a roof of parts that touch, as one box covers them (a
    // pipe at an angle). Empty while nothing is placed
    const std::vector<uint8_t>& roofTiles() const { return roofT; }
    // The same for a group of columns (j * nx + i) sharing um, each with the surface the water had there
    int64_t pourAroundUm(const std::map<size_t, int64_t>& levels, int64_t um);
    void evaluate();   // triggers, mask and box at the current tick (tick() does it after the step)
    void tick();       // one 25 ms tick: due edits, the step (substeps checking the ledgers), evaluate
    // reads
    Grid g;
    TierMask mask;
    int boxCount() const { return (int)boxes.size(); }
    int boxAt(int i, int j) const;                       // the box holding column (i, j), -1: 2D
    std::array<int, 4> boxRect(int b) const { const Rect& r = boxes[(size_t)b].r; return { r.x0, r.y0, r.x1, r.y1 }; }
    bool isDigBox(size_t b) const;   // (#6626) an edit opened some tile of the box (mask.edited: from saved state)
    Cells* cells(int b = 0) { return b < (int)boxes.size() ? boxes[b].c.get() : nullptr; }
    const Cells* cells(int b = 0) const { return b < (int)boxes.size() ? boxes[b].c.get() : nullptr; }
    Coupled* coupled(int b = 0) { return b < (int)boxes.size() ? boxes[b].s.get() : nullptr; }
    bool hasBox() const { return !boxes.empty(); }
    int boxX(int b = 0) const { return b < (int)boxes.size() ? boxes[b].r.x0 : 0; }
    int boxY(int b = 0) const { return b < (int)boxes.size() ? boxes[b].r.y0 : 0; }
    int64_t tickNo() const { return tickN; }
    int rebuilds() const { return nRebuild; }
    int64_t worstLedgerUm() const { return worstLedger; }   // worst |2D mass| + |3D mass| + |seam| error, per substep
    int64_t totalUm() const;
    int64_t massErrorUm() const;
    int64_t seamErrorUm() const;
    uint64_t stateHash() const;                              // 2D, 3D, the mask and the boxes (one box: as pass l)
    uint64_t stateHashFull() const;                          // (#4908) the same from the full walks (tests: the memos)
    ColumnProbe probe(int i, int j) const;
    int64_t bedUm(int i, int j) const { return bedOf((size_t)j * g.nx() + i); }
    // the water column (i, j) holds, um per footprint: its 2D depth, or in a box the sum of its cells' fills (overfill
    // and water above a gap included): exactly the 2D depth it gets when its box gives it back (demote)
    int64_t columnWaterUm(int i, int j) const;
    std::pair<int, int> runK6504(int i, int j) const { const size_t q = (size_t)j * g.nx() + i; return { kb2[q], kl2[q] }; } // (#6504, print only)
    // (#6504) the part of it that shows: in a box each cell's fill up to what the cell holds, the compressed surplus not
    int64_t columnDrawnUm(int i, int j) const;
    // (#6427) A cellar column: rock under a roof that holds water apart from the column's own. The 2D column (and
    // columnWaterUm, takeUm, pourUm, probe) stands on the roof; the cellar's water is in a box's cells under the roof, or,
    // without a box, held as a number (totalUm has it). A box that closes for any reason gives each part back where it was.
    // `rock`: the column's true rock, the cellar its lowest gap. The 2D bed stays; a column that stood on the cellar's floor
    // moves up to the roof and its water becomes the cellar's. Not where the column's water stands in a room under the cellar
    // (stacked rooms): that room is not filled with rock, nothing changes (canCellar is false).
    bool canCellar(int i, int j, const RockRuns& rock) const;
    void setCellar(int i, int j, const RockRuns& rock);
    int64_t takeRockLostUm() { return std::exchange(rockLostUm, 0); } // for ColumnsDone::lostUm
    int64_t takeCellar(int i, int j); // the mark off: rock up to the 2D bed again; returns the cellar's water, taken out
    int64_t pourCellarUm(int i, int j, int64_t um); // returns what found room
    int64_t takeCellarUm(int i, int j, int64_t um); // from the top; returns what it took. The mark stays
    int64_t cellarUm(int i, int j) const;           // 0: not a cellar column, or a dry one
    int64_t cellarRoomUm(int i, int j) const;
    bool cellared(int i, int j) const { return cellar((size_t)j * g.nx() + i) != nullptr; }
    bool openCellarBoxes(const std::vector<std::array<int, 2>>& cols); // boxes over these now; false: the cap held one back
    // the part of columnWaterUm that lies above height zUm: takeUm of this much takes nothing from below zUm
    int64_t columnWaterAboveUm(int i, int j, int64_t zUm) const;
    int64_t shrinkRefusals() const { return nShrinkRefused; }  // ticks x boxes a shrink was refused (TierConfig::shrinkStepUm)
    // the cells every box computes a substep (Cells::activeCells). After an evaluate at most maxCells3, unless what is left over it
    // are boxes with water a 2D column cannot hold (under a roof, over a gap): those stay open
    int64_t cells3() const { int64_t n = 0; for (const Box& b : boxes) n += b.c->activeCells(); return n; }
    int64_t steadyCloses() const { return nSteadyClosed; }     // boxes closed by steadyCloseTicks
    int64_t capCloses() const { return nCapClosed; }           // boxes closed early to make room under maxCells3
    int64_t capRefusedEdits() const { return nCapRefused; }    // edits left on 2D water by maxCells3
    int64_t steadyTicks(int b) const { return boxes[(size_t)b].ref.empty() ? 0 : tickN - boxes[(size_t)b].stillAt; }
    int64_t grownAt(int b) const { return boxes[(size_t)b].grownAt; }
    const RockColumns& terrain() const { return terr; }
    // (#4901) evaluate() keeps the probes across ticks and probes again only the columns of tiles whose 2D state may have
    // changed (Grid::takeChangedBlocks), the columns of a box whose row of cells changed (Cells::takeChangedRows), tiles
    // whose source was set, and every column after a rebuild; decide() then scans only tiles a changed probe touches.
    // Probes and scans run per tile on the pool (setJobs). Off: every column probed and every tile scanned per evaluate,
    // as before (tests compare the two). The decisions and the state are the same either way and for any thread count.
    void setEvalCache(bool on) { evalCache = on; probesOk = false; }
    int64_t probedColumns() const { return nProbed; }       // columns evaluate() has probed since set-up
    ColumnProbe lastProbe(int i, int j) const { return probes.at(i, j); }  // the probe the last evaluate() decided on
    // (#4903) bytes of the kept probes (blocks only for tiles with a probe that is not dry) and the tiles holding one
    size_t probeBytes() const { return probes.bytes(); }
    int probeBlocks() const { return probes.blocks(); }
    // (#4903) bytes of the per-column tables Hybrid keeps beside the grid: the rock runs and the column caches
    size_t columnBytes() const { return terr.bytes() + (kb2.size() + kl2.size()) * sizeof(int32_t) + src2.size(); }
    // (#4903, Sites) a fresh Hybrid (no tick, no box) starts at this tick: a site made beside sites already running
    // (its films' windows end with theirs)
    void startAt(int64_t tick) { tickN = tick; g.startFilmClock(tick * 25000); }
    // (#4903, Sites) copies Hybrid o into this one, o's column (i, j) at (i + di, j + dj): the grid (Grid::absorb), the
    // mask (TierMask::absorb), each box (its cells and ledger, Cells::adoptState; port velocities restart at 0 as in a
    // rebuild), the retired ledger, sources, pending drops, the tick and the counters. This Hybrid is new (built over a
    // terrain whose columns under o are o's, never ticked) or has only absorbed others, over columns disjoint from o's;
    // di, dj are multiples of both tile sizes. Mass, the mass ledger and the seam ledger carry over exactly; the next
    // evaluate() probes every column.
    // Returns false when di, dj or the sizes break those rules (nothing is copied then).
    bool absorb(const Hybrid& o, int di, int dj);
    // (#4903, Sites slice 2) the tiles (this mask's) whose water may have changed since the last call: out[t] = 1 for a
    // tile evaluate() probed (its grid blocks or box rows were written, or its source was set), a tile setDepthUm or a
    // due drop wrote, and every tile after a rebuild, an absorb or set-up; then the marks clear. A tile left 0 holds the
    // same columnWaterUm in every column as at the last call (Sites' margin scan reads only the marked tiles again).
    void takeWaterTiles(std::vector<uint8_t>& out);
    // (#4903, Sites slice 3) copies o's columns [x0, x0 + nx) x [y0, y0 + ny) (nx, ny: this one's) into this new Hybrid,
    // with everything absorb copies: o's whole ledger, boxes, sources, drops, tick and counters. x0, y0 are multiples of
    // both tile sizes and the terrain is o's. Whatever o holds must lie in the kept columns: returns false, with this
    // Hybrid not to be used, when water, a face's velocity or discharge, a source or sink, a pending drop or event, a box or
    // a queued tile would be cut off (Grid::crop, TierMask::crop).
    bool crop(const Hybrid& o, int x0, int y0);
    // sets live[t] = 1 (this mask's tiles; the rest is left) for each tile that holds something other than 2D water that a
    // crop may not cut off: a box, a source or sink of any rate, a pending drop, and TierMask::markLive's
    void markLive(std::vector<uint8_t>& live) const;
    // nothing here holds or can make water: no box, source, sink, pending drop, event, 3D or queued tile; every depth, face
    // velocity and discharge 0 (reads every column)
    bool still() const;
    // (#4176, swe_carry.cpp) A window that moves with its water flowing: this Hybrid is new (never ticked), o the one it
    // replaces, this column (i, j) being o's (i + x0, j + y0); x0, y0 may be negative.
    // carryColumns: 1 for each own column that o has over the same rock; empty when nothing can be carried (no overlap, x0
    // or y0 not a multiple of both tile sizes, other tiles or layers, a sponge, a drop still pending).
    // carry: those columns' water with its momentum, in 2D and in boxes, falling water included; the mask, the tick and the
    // films' clock go on. A box wholly inside both windows is moved, cells and ports; one at an edge of either is made
    // again and its shared part copied. Columns not in keep hold what setDepthUm gave them before. No source is carried.
    // The water is counted as edits here, o's ledger stays with o; returns the um taken. o is then only fit to be deleted.
    std::vector<uint8_t> carryColumns(const Hybrid& o, int x0, int y0) const;
    // (#6562) What column (i, j)'s open cells over its bed hold, those over its lid too, up to surfaceUm (#6588). setStackedUm: setDepthUm for a column
    // whose water may stand over its lid as well: the box that takes it in puts there what the run under the lid cannot hold.
    int64_t openRoomUm(int i, int j, int64_t surfaceUm) const;
    void setStackedUm(int i, int j, int32_t depthUm);
    int64_t carry(Hybrid& o, int x0, int y0, const std::vector<uint8_t>& keep);
    // Work done ahead, off the main thread: cutBoxes lists o's boxes that a window (nx x ny columns at x0, y0) would have to
    // make again, as { x0, y0, x1, y1 } in its columns; prepareBox makes such a box's empty cells. carry uses those that fit
    std::vector<std::array<int, 4>> cutBoxes(int x0, int y0, int nx, int ny) const;
    void prepareBox(const std::array<int, 4>& r);
    // (#6368, swe_state.cpp) The whole moving state between two ticks, appended to out: the grid, the mask, the boxes (cells,
    // ports, steady clocks), sources, pending drops, the tick, the ledgers. restoreState puts it into a Hybrid made over the
    // same ground (columns changed by setColumns: changed there first) with the same configs, whatever water it held: the next
    // tick is the one that would have followed the capture, bit for bit, for any thread count (unit test).
    // The ground is not in the bytes, only a hash of it. False: other ground, sizes or damaged bytes; this Hybrid is then
    // unusable and must be deleted.
    // With `later`, the large arrays are copied there and not encoded: Packed(out, later) gives the same bytes on any thread.
    void captureState(std::vector<uint8_t>& out, std::vector<StateLater>* later = nullptr) const;
    bool restoreState(const uint8_t* data, size_t size);
    // the grid's ledger with the boxes' (and retired boxes') added; seam is then seamErrorUm
    Ledger massLedger() const;

private:
    struct Rect { int x0 = 0, y0 = 0, x1 = 0, y1 = 0; bool empty() const { return x1 <= x0 || y1 <= y0; }
                  bool in(int i, int j) const { return i >= x0 && i < x1 && j >= y0 && j < y1; }
                  bool operator==(const Rect& o) const { return x0 == o.x0 && y0 == o.y0 && x1 == o.x1 && y1 == o.y1; } };
    struct Box { Rect r; std::unique_ptr<Cells> c; std::unique_ptr<Coupled> s; int64_t grownAt = 0; // grownAt: last active tick
                 // (#4176) the steady clock: each column's depth (row by row) at tick stillAt, since when none moved by
                 // steadyUm and nothing needed 3D. Empty: not steady. Follows from the hashed state's history, not hashed (as grownAt)
                 std::vector<int32_t> ref; int64_t stillAt = 0; };
    void watchSteady(Box& b);     // the steady clock, from this evaluate's probes and triggers
    // evaluate's region (tiles, inclusive) for these D3 tiles: closing boxes give everything back, the others keep their
    // rectangle while held or while a shrink would leave a step. held: the rectangles kept; refused: how many for the step
    std::vector<Rect> settle(const std::vector<uint8_t>& is3, const std::vector<uint8_t>& closing, std::vector<Rect>& held, int& refused,
                             const std::vector<uint8_t>& loose = {}) const;   // loose (per box): holds no rectangle
    int64_t regionCells(const std::vector<Rect>& tr) const;
    void capRegion(std::vector<uint8_t>& is3, std::vector<uint8_t>& closing, std::vector<uint8_t>& loose, std::vector<uint8_t>& refusedT,
                   std::vector<uint8_t>& keptT) const;
    void rebuild(const std::vector<Rect>& n);
    std::unique_ptr<Cells> boxCells(const Rect& r) const;   // a fresh box's cells over r: the terrain's rock, no water
    void addBox(Box&& nb);                                  // ports (Coupled) for nb's cells, then nb joins the boxes
    uint64_t hashOf(bool full) const;
    // the largest step the columns of box b leaving the region `tr` (in tiles, inclusive) would stand at against their
    // neighbours after demote (TierConfig::shrinkStepUm), from this tick's probes P; 0 when none leaves
    int64_t shrinkStepUm(const Box& b, const std::vector<Rect>& tr, const ProbeStore& P) const;
    void adopt(const Hybrid& o, int di, int dj);   // absorb and crop: what o keeps beside its grid and mask
    // (swe_columns.cpp) setColumns' parts
    // these tiles 3D now, where sources and the cap allow. An edit may fill the whole cap (other tiles: 9/10 of it), and closes
    // other boxes for room, but none holding a tile of keep, a roofed column or water 2D cannot hold
    void openBoxes(const std::vector<int>& tiles, const std::vector<int>& keep);
    int64_t setBoxColumn(Box& b, int i, int j, const RockRuns& r, bool& edge);     // returns the water pushed out
    int64_t spreadUm(const std::vector<size_t>& from, int64_t um, const std::vector<uint8_t>& edited,
                     const std::map<size_t, int64_t>& levels);      // returns what found no place
    int64_t levelUm(int i, int j) const;                            // the column's highest water, or its bed
    void hashBeds();
    void applySources();
    // (#6092) a column with parts: what was given for it (`cut` only if it is over the ground), and what follows from that
    struct Placed {
        std::vector<SolidSpan> solid, whole;
        Cut cut;
        bool stands = false;                                         // not only a part on the column's edge
        bool roof = false;                                           // as it stands at a roofed place
    };
    void findPartTiles(const std::map<size_t, RockRuns>& want);      // partT and roofT for `placed`, and other columns as in want or as they are
    bool byRoof(size_t q) const;                                     // column q is in or within one column of a roofed place
    void leaveParts();                                               // boxes over partT give those tiles back to 2D, at once
    // cuts the region of is3 and held (tiles) until no rectangle covers a tile with src: along its column (1), its row (2), or
    // the one of the two with fewer roofed places (3); if both have some, first all tiles but those go. Returns the rectangles
    std::vector<Rect> cutRegion(std::vector<uint8_t>& is3, std::vector<Rect>& held, const std::vector<uint8_t>& src) const;
    std::vector<Rect> regionRects(const std::vector<uint8_t>& is3, std::vector<Rect> held) const;
    Ledger3 ledgerSum() const;    // retired + every box's
    Config3 c3;
    RockColumns terr;             // (#4903) runs per column, not Terrain3's nx * ny * nz voxels
    // (#4901) per column, from the terrain (it changes only in setColumns): the bed's layer (groundK) and the lid's
    // (lidK, nz: sky); and whether a source with rate > 0 sits on it (kept by setSourceMm3s). probe() reads these
    // instead of walking the terrain's layers (a cache miss per layer) and the source list for every column. (#4903)
    // The bed and lid in um are the layers times the cell (bedOf, lidOf), not stored: 9 B per column, not 21
    std::vector<int32_t> kb2, kl2;
    std::vector<uint8_t> src2;
    std::map<size_t, Placed> placed;   // (#6092) by column: those with parts
    std::vector<uint8_t> partT, roofT; // partTiles, roofTiles; empty while there are none
    int64_t bedOf(size_t q) const {
        if (const Cellar* c = cellar(q)) return c->bedUm;
        return kb2[q] * ((int64_t)c3.cellMm * 1000) + (terr.share.empty() ? 0 : terr.share[q]);
    }
    struct Cellar { int64_t bedUm = 0, heldUm = 0; }; // the 2D bed on the roof; the water held while no box has it
    std::set<size_t> stacked;                         // (#6562) 2D columns with water over their lid (setStackedUm), until a box takes them in; saved
    std::map<size_t, Cellar> cellars;                 // by column; kb2 of one is the layer over its roof
    int64_t heldEditUm = 0;                           // held water that came or went as an edit (massLedger)
    int64_t rockLostUm = 0;                           // cellarRock's pushed-out water with nowhere to go, not yet reported
    const Cellar* cellar(size_t q) const {
        if (cellars.empty()) return nullptr;
        const auto it = cellars.find(q);
        return it == cellars.end() ? nullptr : &it->second;
    }
    int64_t heldUm() const { int64_t n = 0; for (const auto& [q, c] : cellars) n += c.heldUm; return n; }
    void foldHeld() { // the last cellar gone: heldEditUm is saved only with the cellars
        if (cellars.empty()) { g.seamToEdits(heldEditUm); heldEditUm = 0; }
    }
    void cellarRock(size_t q, const RockRuns& r, int kTop); // the column's rock and layers, in a box's cells too
    // (#6568) a cellar's roof ends between two layers: the solid part of layer kb2, as the ground's share is (0: none)
    int32_t roofShareUm(size_t q) const {
        const Cellar* c = cellar(q);
        const int64_t cell = (int64_t)c3.cellMm * 1000, part = c ? c->bedUm - kb2[q] * cell : 0;
        return part > 0 && part <= cell - cell / 4 ? (int32_t)part : 0;
    }
    int64_t lidOf(size_t q) const { return kl2[q] < terr.nz ? kl2[q] * ((int64_t)c3.cellMm * 1000) : INT64_MAX; }
    ProbeStore probes;   // (#4901) kept across ticks (see setEvalCache); (#4903) blocks only for tiles that are not dry
    ProbeStore::Dry dryTables() const { return ProbeStore::Dry{ kb2.data(), kl2.data(), src2.data(), terr.nz, (int64_t)c3.cellMm * 1000,
                                                                      terr.share.empty() ? nullptr : terr.share.data() }; }
    uint64_t bedHash = 0;         // (#5334) of every column's bed when one has a share, else 0 (not in the state hash)
    std::vector<uint8_t> chgBlk, reprobeT, chgT; // grid blocks changed; tiles to probe again (sources); tiles whose probes changed
    std::vector<std::vector<uint8_t>> boxRows;   // per box: its rows of cells changed since the last evaluate
    std::vector<int> probeList, tileBox;         // tiles to probe this evaluate; the box holding each tile (-1: none)
    std::vector<uint8_t> probeMode;              // per tile: 0 kept, 1 every column, 2 the columns of changed box rows
    std::vector<uint8_t> waterT;                 // (#4903) per tile: its water may have changed (takeWaterTiles)
    std::vector<int32_t> probeN;                 // per tile: columns probed this evaluate
    bool probesOk = false, evalCache = true;
    int64_t nProbed = 0;
    std::vector<Box> spare;       // (#4176) prepareBox: cells without water or ports, until carry
    std::vector<Box> boxes;       // disjoint, at least a tile apart, in (y0, x0) order
    JobSystem* jobs = nullptr;
    Ledger3 retired;  // the 3D ledgers of boxes rebuilt or gone (new boxes start from zero)
    struct Src { int i, j; int64_t rate; };
    std::vector<Src> srcs;
    bool onGrid(const Src& q) const { return q.i >= 0 && q.j >= 0 && q.i < terr.nx && q.j < terr.ny; }
    struct Drop { int i0, j0, i1, j1; int32_t depth; int64_t apply; };
    std::vector<Drop> drops;
    int64_t tickN = 0, worstLedger = 0;
    int nRebuild = 0;
    int64_t nShrinkRefused = 0;
    int64_t nSteadyClosed = 0, nCapClosed = 0, nCapRefused = 0;
    int64_t nCapLogged = 0, capLogAt = INT64_MIN / 2;   // the refused edits' log line, at most one in 10 s
};

// (#4903; user ruling 12-21: the region unit is B, one solver per water site) Sites: the world's water as a list of
// sites, each a Hybrid over its own rectangle of the world (its own dense grid, mask, probes and boxes), sampling the
// world's terrain for it. Slice 1 (this): the container, growth, merge, the hash fold. Rulings (board #5829):
// - A site's edge that is not the world's edge is a wall water must never reach (no outflow to "unsimulated"): the
//   site grows first. After every tick each site's bands of SiteConfig::marginTiles site tiles along its inner edges
//   are scanned; any water there (any um: 2D depth, or the cells of a box) grows that side by growTiles (> margin:
//   the water then lies at least growTiles site tiles from the moved edge, so the next growth of that side needs it
//   to cross growTiles - marginTiles tiles first). Sides and sites are walked in a fixed order: deterministic, no
//   thread count.
//   (Slice 2) The scan keeps, per site and mask tile, whether the tile holds water, and reads again only the tiles the
//   site's Hybrid marks as possibly changed (Hybrid::takeWaterTiles); the bands are whole mask tiles (a site's inner
//   edges sit on the site-tile grid), so the decision is the full scan's (setGrowCheck compares the two every tick).
// - (Slice 2) The sites tick in parallel on the pool, one part per site (each Hybrid nests its own passes): sites are
//   disjoint and each writes only its own Hybrid, so the state is the same for any thread count. Growth and merges
//   run after every site's tick, on the calling thread, in site order.
// - Two sites mergeGapTiles site tiles apart or closer (Chebyshev, diagonals count; overlapping too) merge into one
//   site over their bounding rectangle, repeated until no two are that close (as the boxes merge). Growth and merges
//   build the new site fresh and copy every old site into it (Hybrid::absorb): integer copies, the mass and the
//   ledgers exact (unit tests).
// - A site tile is unit() columns: lcm(the grid's tile, the mask's tile, Grid::kHashBlock), so every site's origin is
//   a multiple of all three (sites clipped at the world's edge may end in a partial tile).
// - (Slice 3) Dropping and shrinking, after growth, in site order. A site tile is live when a column of it holds any water
//   (> 0 um, as the margin scan) or it holds what could make water or must not be lost (Hybrid::markLive).
//   A site with no live tile for dropHoldTicks ticks in a row, and Hybrid::still, goes. Only an edit (cover) makes a site
//   again, so a drop cannot flip-flop. The dropped site's ledger is kept (ledger(), massErrorUm, seamErrorUm).
//   A side whose outer growTiles + marginTiles rows of site tiles have had no live tile for shrinkHoldTicks ticks in a row
//   gives rows back until growTiles rows are left beyond the outermost live row seen in that time (Hybrid::crop; it aborts
//   if anything would be lost). A growth leaves at most growTiles + marginTiles - 1 rows without water, so it never
//   starts the hold by itself; and to grow a side again after it shrank, the water must come growTiles - marginTiles
//   rows nearer than it was in the whole hold. A site that was grown or merged starts its holds again.
//   Water is exact: any film keeps its tiles live until it has dried up (swe.h, kFilmDryUm). Films inside a 3D box do
//   not dry (Cells has no such rule); they do once the box has given its columns back to 2D.
// - Hash: one site covering the whole world hashes as its Hybrid (so every pinned single-domain hash stays); any other
//   state folds, in site order ((y0, x0)), each site's rectangle and Hybrid hash (and its holds, when one is running): a
//   new definition, independent of the thread count and of the order sites were made in. Exception: the single
//   world-covering site's running holds are not folded, so two such states that differ only in them hash the same.
// The remaining steps:
// - building a site's terrain from rock runs (RockColumns), not a temporary columns x layers Terrain3;
// - splitting a site whose water separated;
// - wiring Sites into the server and the scenes;
// - lazily allocated pages inside a site, only if sites turn out mostly dry.
struct SiteConfig {
    int marginTiles = 2;    // water within this many site tiles of an inner edge grows that side ...
    int growTiles = 4;      // ... by this many site tiles (more than the margin: the hysteresis)
    int mergeGapTiles = 1;  // sites this many site tiles apart or closer merge
    int coverTiles = 3;     // a site made round an edit spans the edit's site tiles and this many round them
    // (slice 3) ticks in a row, 10 s as TierConfig::regionHoldTicks; <= 0: never
    int shrinkHoldTicks = 400; // a side whose outer growTiles + marginTiles site tiles were not live this long gives back
    int dropHoldTicks = 400;   // a site without a live tile this long goes
};

class Sites {
public:
    struct Rect { int x0 = 0, y0 = 0, x1 = 0, y1 = 0;     // world columns, [x0, x1) x [y0, y1)
                  bool in(int i, int j) const { return i >= x0 && i < x1 && j >= y0 && j < y1; }
                  bool operator==(const Rect& o) const { return x0 == o.x0 && y0 == o.y0 && x1 == o.x1 && y1 == o.y1; } };
    // c2's edges and sponge are ignored (a site's edges are walls); c2.nx, ny come from the world
    Sites(const Config& c2, const Config3& c3, const Terrain3& world, const TierConfig& tc, const SiteConfig& sc = SiteConfig{});
    ~Sites();
    void setJobs(JobSystem* js);
    int unit() const { return U; }
    // columns [i0, i1] x [j0, j1] (inclusive) are simulated afterwards, at least marginTiles site tiles from every inner
    // edge: nothing, a site grown, a new site (coverTiles round them), merges. Until they are given back: an area with no
    // water or anything else live in it shrinks away or is dropped after the holds
    void cover(int i0, int j0, int i1, int j1);
    // world columns: cover them, then the holding site's call
    void setDepthUm(int i, int j, int32_t depthUm);
    void setSourceMm3s(int i, int j, int64_t rateMm3s);
    int64_t receiveDrop(int i0, int j0, int i1, int j1, int32_t depthUm);
    void evaluate();                 // every site's
    void tick();                     // every site's tick (site order), then growth and merges, then drops and shrinks
    // reads
    int count() const { return (int)sites.size(); }
    Hybrid& site(int k) { return *sites[(size_t)k].h; }
    const Hybrid& site(int k) const { return *sites[(size_t)k].h; }
    Rect rect(int k) const { return sites[(size_t)k].r; }
    int siteAt(int i, int j) const;  // -1: no site holds the column
    int64_t tickNo() const { return tickN; }
    int64_t totalUm() const;
    int64_t massErrorUm() const;
    int64_t seamErrorUm() const;
    uint64_t stateHash() const;
    int grows() const { return nGrow; }       // sites rebuilt larger by growth
    int merges() const { return nMerge; }     // sites folded into another
    // water (um) in the columns along every site's inner edges (the ruling: must stay 0)
    int64_t edgeWaterUm() const;
    int shrinks() const { return nShrink; }   // sites rebuilt smaller
    int drops() const { return nDrop; }       // sites dropped
    Ledger ledger() const;                    // every site's massLedger, the dropped sites' included
    int64_t worstLedgerUm() const;            // the largest Hybrid::worstLedgerUm, the dropped sites' included
    // a site made, grown or merged (members: the old sites in it), shrunk (its new rectangle, 1) or dropped (its last, 0)
    enum class What : uint8_t { Placed, Shrunk, Dropped };
    struct Change { int64_t tick; Rect r; int members; What what = What::Placed; };   // log for tests
    const std::vector<Change>& changes() const { return log; }
    // (slice 2) the margin scan: off reads every column of every band each tick (slice 1's scan; the same decisions)
    void setGrowCache(bool on) { growCache = on; }
    // tests: every tick also run the full scan and count the sides where it disagrees with the one used
    void setGrowCheck(bool on) { growCheck = on; }
    int64_t growMismatches() const { return nGrowMis; }
    int64_t growChecks() const { return nGrowChk; }   // sides compared
    int64_t scannedColumns() const { return nScanCols; }   // columns the scan used read (columnWaterUm calls)
    int64_t fullScanColumns() const { return nFullCols; }  // columns the check's full scan read
    // (slice 3) the shrink scan shares the kept tiles and both switches; its counts are apart
    int64_t shrinkMismatches() const { return nShrinkMis; }
    int64_t shrinkChecks() const { return nShrinkChk; }
    int64_t shrinkColumns() const { return nShrinkCols; }  // columns it read

private:
    // wetT: per mask tile of the site, 0 dry, 1 water in a column, 2 not known (read again when a band needs it)
    // (slice 3) dryTicks: ticks in a row without a live tile. Per side, holdT: ticks in a row with at least growTiles +
    // marginTiles rows of site tiles not live; holdRows: the fewest such rows in that time
    struct Site { Rect r; std::unique_ptr<Hybrid> h; std::vector<uint8_t> wetT;
                  int dryTicks = 0; int holdT[4] = { 0, 0, 0, 0 }, holdRows[4] = { 0, 0, 0, 0 }; };
    Config c2;
    Config3 c3;
    TierConfig tc;
    SiteConfig sc;
    RockColumns world;
    int U = 16;
    std::vector<Site> sites;   // disjoint, more than mergeGapTiles apart, in (y0, x0) order
    JobSystem* jobs = nullptr;
    int64_t tickN = 0;
    int nGrow = 0, nMerge = 0, nShrink = 0, nDrop = 0;
    Ledger dropped;                 // the dropped sites' ledgers
    int64_t droppedWorst = 0;
    std::vector<Change> log;
    bool growCache = true, growCheck = false;
    int64_t nGrowMis = 0, nGrowChk = 0, nScanCols = 0, nFullCols = 0;
    int64_t nShrinkMis = 0, nShrinkChk = 0, nShrinkCols = 0;
    std::vector<uint8_t> marks, live;   // scratch (Hybrid::takeWaterTiles, Hybrid::markLive)
    void refreshWet(Site& s);     // the tiles whose water may have changed: not known
    bool tileWet(Site& s, int t, bool cached, int64_t& cols) const;   // water in a column of mask tile t
    // rows of site tiles from this side of s inwards before the first with a tile in `live` or with water (all: none has)
    int dryRows(Site& s, int side, bool cached, int64_t& cols) const;
    // the inner sides (bit West..North) of site s with water in their margin band: from the cached tiles (cached) or by
    // reading every band column
    int wetSides(Site& s, bool cached, int64_t& cols);
    Rect snap(int i0, int j0, int i1, int j1, int pad) const;  // the site tiles over columns, pad tiles round, clipped
    bool inner(const Rect& r, int side) const;                // side (West..North) of r is not the world's edge
    // the sites become the rectangles `want` (one per site, never smaller than the site, then extra new ones):
    // clustered and merged, every changed site rebuilt fresh with its members absorbed
    void place(std::vector<Rect> want);
    void grow();
    void shrink();   // drops and shrinks
    std::unique_ptr<Hybrid> make(const Rect& r) const;
};

} // namespace swe

#endif
