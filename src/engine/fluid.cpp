#include "fluid.h"
#include "envflag.h"
#include "cubemarch.h"
#include "jobsystem.h"
#include "object.h"
#include "plots.h"
#include "rivers.h"
#include "s0world.h"
#include "terraindeltas.h"
#include "tools.h"
#include "voxel.h"
#include "waterfield.h"
#include "watersurface.h"
#include "fluidkernel.h"
#include "fluid_tilebuf.h"
#include "simclock.h"
#include "headless.h"
#include "plantedfault.h"
#include "utils/cputhreads.h"
#include "world.h"
#include "worldtypes.h"

#include <raymath.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <cstdlib>
#include <cmath>
#include <deque>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <thread>
#include <tuple>

namespace {

constexpr int B = 16, B3 = B * B * B;
using WaterField::kSolid; using WaterField::kSource; using WaterField::kStatic; // kStatic: inside infinite generated water
using WaterField::kDug; using WaterField::kSink; // kDug: open only because of an edit: generated infinite water may flow into it
using WaterField::kKindShift;          // flag bits 5-7: the cell's fluid kind (0 water .. 7; Fluid::Kind, fluids.txt)
using WaterField::kKindMask;
using WaterField::CellKind;
// The kind table, read by the step job (written only at startup): sideways divisor and film limit per kind.
std::vector<Fluid::Kind> kinds(1);
int kindVisc[8] = { 5, 5, 5, 5, 5, 5, 5, 5 }, kindMinSpread[8] = { 10, 10, 10, 10, 10, 10, 10, 10 };
constexpr float kSiteReach = 256.0f;   // m: a site reaches this far from its origin (16 bricks of 1 m cells, 64 of 0.25 m cells)
// Tests only: RAYLIBGAME_FLUID_SITE_BRICKS=N shrinks a site so a pond straddles its edge (#384).
inline int SiteBricks() {
    static const int n = getenv("RAYLIBGAME_FLUID_SITE_BRICKS") ? std::max(1, atoi(getenv("RAYLIBGAME_FLUID_SITE_BRICKS")))
                                                                 : (int)lroundf(kSiteReach / (16.0f * WaterField::CellSize()));
    return n;
}
constexpr float kSiteJoin = 180.0f;    // a disturbance within this of a site's origin joins it
constexpr int kEvaporate = 2;          // resting specks this thin (~8 mm) dry up (user 2026-11-16: puddles should last a while)
// Drying (#454, #1944 user 2026-11-27: "slow water film drying down to minutes"): a resting film (under the spread limit, ~1 cm)
// thins a unit (~1 mm) every 20 s, so a fresh pour spread flat keeps ~2/3 at 60 s and is gone in ~3 min; specks (1-2 units,
// too thin to draw) still go within 2 s in sleeping bricks, so slopes clear. (Was a unit every 2 s: half a pour gone in 10 s.)
constexpr unsigned kEvapEvery = 2400;   // awake bricks: films thin on one substep in this many (~20 s): only cells that stay put (#454)
constexpr int kFilmDryTicks = 80; // ticks (25 ms): every 2 s sleeping bricks' resting specks dry (#454)
constexpr int kFilmThinEvery = 10; // of those passes: every 20 s their films (3 units to the spread limit) lose a unit (#1944)
// Shallow puddles dry too (#1944: "dry gradually"; 5 cm and the rate are the user's ruling, 2026-11-26): standing water
// one cell deep on the ground, no water over it, thinner than this, loses a unit every 20 s with the films (a 2 cm
// puddle: ~7 min). Deeper pools and ponds never dry.
constexpr float kPuddleDryDepth = 0.05f; // m
long long gFilmDryScanned = 0, gFilmDrySkipped = 0; // (#4882) sleeping bricks the film-dry pass walked cell by cell / skipped on the recount's summary (publish job only)
int gDryPasses = 0;                                 // (#1944) film-dry passes so far (every kFilmThinEvery-th thins films); tests reset it
int gFilmDryTicks = 0;                              // fluid ticks towards the next film-dry pass
bool gFilmDryNoSkip = false;                        // (#4882) tests: walk every brick, to compare against the skip
std::atomic<bool> gFilmDryDue{ false }; // (#454) set by Update, taken by the next publish
constexpr int kSubsteps = 3;           // CPU simulation steps per 50 ms (water moves a cell a step)
constexpr double kTickSeconds = 0.025; // a tick (a job + meshes) every 25 ms: water moved in 1-3 cell jumps every 50-100 ms, hard to follow (#366)
constexpr float kSubstepSeconds = 0.05f / (2 * kSubsteps); // 120 substeps a second
// (#1425) A tick's job can start only when the last one has finished, so a frame longer than a tick (under ~40 FPS) used to
// drop the time beyond the one tick it ran. The job now runs the ticks that fell due (at most kMaxCatchUp, 0.2 s): one job,
// that many ticks' substeps. Set by Update before the job starts; the job and the flow readout read it.
constexpr int kMaxCatchUp = 8;
int gTickMul = 1;
// The ticks due at `accum` seconds of unspent time (0 when less than one), taken off it. What stays is capped at 0.1 s: a
// hitch longer than kMaxCatchUp ticks is dropped rather than replayed.
int TicksDue(double& accum) {
    if (accum < kTickSeconds) return 0;
    const int due = std::min((int)(accum / kTickSeconds), kMaxCatchUp);
    accum = std::min(accum - due * kTickSeconds, 0.1);
    return due;
}
// Smaller cells take shorter substeps (W4c #642): a cell gives at most what it holds a substep, so a quarter-metre surface
// cell capped a deep channel at ~4 m/s with 120 a second. 1 at 1 m, 4 at 0.25 m.
inline int SubstepScale() {
    // The column model (#680) moves a run's top two cells a pair a substep, at any speed the limiter allows: it needs no
    // extra substeps at small cells (the gravity-wave limit, cs / sqrt(g h), is ~56 ms for 2 m of water at 0.25 m). At
    // 0.25 m one scale ran a quarter of the work and a dam break's front came closer to Ritter: 0.86x to 10 m (4x the
    // substeps: 1.50x), conservation exact (#747). RAYLIBGAME_FLUID_SUBSTEP_SCALE=N forces N (A/B).
    static const int forced = getenv("RAYLIBGAME_FLUID_SUBSTEP_SCALE") ? atoi(getenv("RAYLIBGAME_FLUID_SUBSTEP_SCALE")) : 0;
    static const bool columns = EnvFlagOr("FLUID_COLUMNS", true); // on by default (#2291), as fluidkernel.h's Params
    if (forced > 0) return forced;
    return columns ? 1 : std::max(1, (int)lroundf(1.0f / WaterField::CellSize()));
}
// How far down a surface cell's column depth looks (the momentum flow's wetted height): ~8 m, at most 32 cells (W4c #642).
inline int ColumnCells() { return std::clamp((int)lroundf(8.0f / WaterField::CellSize()), 1, 32); }
// Face-flow friction per kind (#642), from its viscosity (water 5): linear (1/s: a pool's last ripples die out) and
// quadratic (drag on the speed: a river's speed levels out with its slope; water ~1.4 m/s on a 1:1000 slope 1 m deep).
inline void KindFriction(int kind, float& lin, float& quad) {
    const float v = (float)kindVisc[kind] / 5.0f;
    lin = 0.05f * v;
    quad = 0.005f * v * v;
}
constexpr int kSleepSteps = 120;       // 120 substeps (~1 s at 120 a second) without change: a brick sleeps
constexpr int kSettleSteps = 180;      // 3 s window: a brick whose cells all moved less than kSettleDiff in it sleeps (#366)
// Fill units for 1.6 cm (4 at 1 m, 16 at 0.25 m: in units a quarter-metre cell's resting water never settled, W4c #674).
const int kSettleDiff = std::max(4, (int)lroundf(0.016f * 255.0f / WaterField::CellSize()));
constexpr int kSettleOutliers = 16; // cells of a brick (of 4096) that may swing more and still let it sleep (#855)
// A brick with its levels held is steady flow (kept running) only with a net current of at least this (cm/s, #680); below it,
// at rest. RAYLIBGAME_STEADY_NET=0: any GPU change counts as flow (the old rule), for A/B.
constexpr int kFlatSleepSteps = 120; // #2762: a flat surface this many sim steps sleeps the brick (~1 s, as kSleepSteps; a GUESS)
const int kFlatDiff = std::max(4, (int)lroundf(0.05f * 255.0f / WaterField::CellSize())); // 5 cm in fill units (51 at 0.25 m cells)
// (#333 step 2) Lockstep pins the gate to the default: a differing RAYLIBGAME_STEADY_NET would settle bricks
// a tick apart and no handshake compares the two.
// Read on first use, not at static init: a scenario sets the environment after that (#5525).
static bool LockstepOn() { static const bool v = EnvFlag("RAYLIBGAME_FLUID_LOCKSTEP"); return v; }
static float SteadyNetFrom(const char* e, bool lockstep) { return lockstep || !e ? 5.0f : (float)atof(e); }
static float SteadyNet() { static const float v = SteadyNetFrom(getenv("RAYLIBGAME_STEADY_NET"), LockstepOn()); return v; }
constexpr long long kFilmHoldSteps = 300; // 5 s of steps: a brick's films stay drawn this long after it stops moving (#660)
inline long long FilmHoldSteps() { static const long long h = getenv("RAYLIBGAME_FILM_HOLD") && atoi(getenv("RAYLIBGAME_FILM_HOLD")) == 0 ? 1 : kFilmHoldSteps; return h; } // A/B: =0 no hold
// Levelling pass interval (steps), by how much water is awake: 4x a second for a few hundred bricks (a dug channel fills
// at W4a's speed), down to once a second for thousands (a big pool's nudges cost ~10 ms a tick, #669).
int awakeBricksLast = 0; // as of the last publish
inline int LevelEvery() { return awakeBricksLast < 300 ? 15 : awakeBricksLast < 1500 ? 30 : 60; }
// Bricks classified per step, in parallel on the worker pool (each a few ms). A count, not a time budget: which
// bricks are ready after a step must not depend on the machine (CPU and GPU lockstep, the state hash). A dig that
// wakes a big body queues ~1350 bricks; 24 at once stalled the step ~70 ms (#3618), so a big queue drains at 4 a
// step (~12 ms); a small queue (a pour, a small dig) drains at the old 24 (#3635: at 4 a step poured water waited
// unclassified behind the queue and did not pool). Counts only, never wall time; the order is unchanged.
constexpr int kInitPerStepDefault = 4; // a big queue: bricks a step
constexpr int kInitPerStepFast = 24;   // a small queue: the pre-#3618 pace
constexpr int kInitSmallQueue = 48;    // bricks waiting: at or below this, the fast pace
inline int InitPace(int pending) {     // bricks a step while `pending` wait (RAYLIBGAME_FLUID_INIT=<n> forces n)
    static const int forced = [] { const char* e = getenv("RAYLIBGAME_FLUID_INIT"); return e ? std::max(1, atoi(e)) : 0; }();
    return forced ? forced : (pending <= kInitSmallQueue ? kInitPerStepFast : kInitPerStepDefault);
}
// Bricks per site: 4096 at 1 m cells (the base of the formula; 0.25 m cells give 65536, capped below); smaller cells need more for the same water surface (1/cell^2), at most 32768 (~1.2 GB
// of CPU bricks: W4c #642).
inline int MaxBricks() { static const int n = std::min(32768, (int)lroundf(4096.0f / (WaterField::CellSize() * WaterField::CellSize()))); return n; }

inline int Idx(int x, int y, int z) { return x + y * B + z * B * B; }
inline int64_t Key(int i, int j, int k) { return ((int64_t)(i + 1024) << 22) | ((int64_t)(j + 1024) << 11) | (int64_t)(k + 1024); } // bricks (+-1024)
// A cell's key by site cell coordinates (#1855 M9): a site reaches 256 m, +-1024 cells of 0.25 m and past them at its edge, so
// Key's 11-bit fields overflowed into the next one and cells merged in the levelling pass (Key(0, 0, 1030) == Key(0, 1, -1018)).
inline int64_t CellKey(int i, int j, int k) { return ((int64_t)(i + (1 << 20)) << 42) | ((int64_t)(j + (1 << 20)) << 21) | (int64_t)(k + (1 << 20)); }
inline int FloorDiv(int a, int b) { return a >= 0 ? a / b : -((-a + b - 1) / b); }
// Partly solid cells (#454): RAYLIBGAME_WATER_SHUT=0 treats every open cell as wholly open (the old model, for A/B).
inline bool ShutOn() { static const bool on = !(getenv("RAYLIBGAME_WATER_SHUT") && getenv("RAYLIBGAME_WATER_SHUT")[0] == '0'); return on; }
constexpr int kMaxShut = 240;          // a cell keeps at least ~6% room

struct Brick {
    int bi = 0, bj = 0, bk = 0;
    std::array<uint8_t, B3> fill{}, flags{}, target{};
    // The share of an open cell that is ground (0-240 of 255, #454), taken as lying at the cell's bottom: the cell holds
    // 255 - shut, and its water stands at shut + fill. Measured at classification; not saved (reclassified on load).
    std::array<uint8_t, B3> shut{};
    Brick* nbr[6] = {};             // -x +x -y +y -z +z
    bool ready = false;             // cells classified (solid / source)
    bool keepFill = false;          // loaded from a save: the classification keeps the stored water
    // Water a keepFill classification took out of cells that are ground now or no longer fit (#3394): cell, fill units and the
    // fluid kind of the cell. Classify (parallel, own brick only) lists it; the step job moves it into neighbouring cells.
    struct Lost { uint16_t cell; uint8_t units, kind; };
    std::vector<Lost> lost;
    // Set by an edit that ADDS ground (a dig, a lava crust or a removed part give none): only then is the water displaced. Lava
    // cooling to rock (CrustLava) consumes its cell's lava: the rock is the lava. Cleared by the classification.
    bool displace = false;
    bool basin = false;             // holds finite generated water (a pond): saved even once drained (#360)
    bool reach = false;             // inside a released river reach (#361): saved even once drained
    bool active = true;
    int idle = 0;
    bool changed = true;            // since the last publish
    bool flowing = false; // (#747) planned column flow ran in this brick last tick (RAYLIBGAME_FLUID_FLOW_SPLIT): the wake edge compares against it. Runtime state: never saved.
    bool cpuLodSkip = false;       // RAYLIBGAME_CPU_LOD (#3650): skipped this tick - keeps its slot, g.processed is 0
    bool cpuFarSkip = false;  // (#3757) skipped by distance, not quiet: splits the skip counters
    int cpuFarAge = 0;        // (#3757) ticks counted while ready+active; stepped when cpuFarAge % 4 == 0
    std::array<uint8_t, B3> check{}; long long checkStep = -1; // the cells a settle window ago (#366: resting water sleeps)
    long long flatSince = -1; // #2762: the stepCount when its surface last stopped being flat to within kFlatDiff (-1: no flat streak now)
    bool settled = false;           // put to sleep resting (#366): small changes (the GPU step at its edge) do not wake it
    uint64_t censusHash = 0;   // (#747) FNV-1a of the previous tick's fill, flags and shut bytes: census-only, never saved
    uint16_t censusStreak = 0; // (#747) consecutive ticks the hash held, saturated at 60000: census-only
    // CPU mode's dry-cell skip (#747): the wet groups of its last two substeps, kept across ticks (the kernel's masks belong
    // to slots, handed out afresh each tick). Without them a group that dried in a tick's last substep was skipped from the
    // next tick on and kept a stale momentum in its face records.
    uint32_t cpuMask[4] = { ~0u, ~0u, ~0u, ~0u }; // last substep (2 words), the one before; all set until first run
    std::array<uint8_t, B3> drawn{}, drawnFlags{}; // the cells as the chunks last redrew them (visible changes only)
    bool drawnSet = false;
    bool drawnMoving = false;       // published as moving (#649: its thin films are drawn while it is awake)
    std::array<uint8_t, B3> disp{}; // the cells as published: easing toward fill (#366)
    bool dispSet = false, easing = false;
    long long movingStep = -1000000; // the last step it was awake or easing (#660: its films stay drawn a while after)
    // Its counts for the stats (#669: recounted only when it changes - every brick's 4096 cells every tick cost ~10 ms at 3000 bricks).
    bool statSet = false;
    uint8_t statKinds = 0;
    float statWet = 0.0f, statVolume = 0.0f, statOther = 0.0f;
    int statSolid = 0; // solid cells (all solid: nothing to run, #669)
    // (#4882) Per cell kind, the least fill of a wet cell that is neither solid nor a source, as the last recount saw it (256: none).
    // The film-dry pass skips a sleeping brick whose cells cannot dry; set only by that recount, so a hand-set statSet never skips.
    bool thinSet = false;
    uint16_t statMinFill[8] = { 256, 256, 256, 256, 256, 256, 256, 256 };
    int slot = -1;                  // GPU mode: its place in the GPU brick pool (-1: none yet)
    std::vector<FluidKernel::Vec4> faces; // CPU mode: the face flows as applied (#654: momentum between ticks; empty: at rest)
    std::vector<int16_t> carry;           // CPU mode (#2762, FLUID_CARRY): the column pairs' sub-unit carries between ticks, 4 a cell as Grid::carry (empty: none)
    std::vector<int32_t> press;           // the pressure pass (#1168): each cell's head between ticks (CPU), or while its GPU slot is given back (empty: none)
    std::vector<int16_t> colFlow;         // the drawn current (#677): per column (x + 16 y) its flow along east, north (cm/s); empty: none yet
    std::vector<int16_t> drawnFlow; int flowStep = -100000; // the current the chunks last drew, and when (#677: a steady stream's levels never change, so it redraws on its flow)
    int cpuSlot = -1;               // CPU mode: its place in this tick's grid
    bool cpuDirty = false;          // a host writer touched fill/flags/target/shut since the last pack
    // (#4883) StateHash's per-brick cache: hashCache is valid while hashDirty is false. EVERY write to a hashed field sets
    // hashDirty (fill, flags, target, shut, check and the state fields StateHash lists); RAYLIBGAME_FLUID_HASHCHECK (and
    // unit-test builds) re-walks every clean brick and counts a cache that disagrees.
    bool hashDirty = true;
    uint64_t hashCache = 0;
    int cpuSlotNeeded = -1;         // the tick CpuTick last needed this brick
    bool upload = false;            // GPU mode: the whole brick (cells, flags, targets) goes up next tick
    int sinkRelease = -1;           // its cells hold a released reach's downstream sink: that release's index (river flow, #656)
    int blockRelease = -1, blocked = 0; // cells of ground added into that released reach's river (the dam: #656 follow-up)
    bool hadSlot = false;           // GPU mode: it held a slot before (back from release: uploaded without waking)
    bool zeroFaces = false;         // GPU mode: its slot's momentum is cleared before the next step (an inactive brick holds none, #855)
    // Steady flow (#674): levels stable over a settle window while water keeps moving through (the GPU reported changes in at
    // least half its ticks). It keeps running - the water still reaches what is downstream - but is read back and published
    // once a second, not every tick, and never falls asleep (a steady stream's bricks slept and woke every second, #660).
    bool steady = false;
    int winTicks = 0, winFlow = 0;  // this settle window: ticks published, ticks the GPU changed it
    std::vector<int32_t> winCol; int winColN = 0; // this settle window: the columns' currents summed (cm/s, per readback) and the readbacks (#1032)
    float checkVol = 0.0f;          // its water (m^3) at the window's start: a slow drain or fill changes it, jitter does not (#680)
    // The levelling pass's marks (LevelCollect, #3511), a bit a cell: the full cells its searches reached in pass `lvlPass`, and
    // the leaves of body `lvlBody`. A stale stamp means all clear.
    std::array<uint64_t, B3 / 64> lvlSeen{}, lvlLeaf{};
    std::array<uint64_t, B3 / 64> soil{}; // (#3681) bit per cell: soft soil ground below
    long long lvlPass = -1, lvlBody = -1;
    // The water surface's column records (#3450, RAYLIBGAME_WATER_HF; all unused with it off).
    std::vector<uint32_t> rec;      // per column (x + 16 y) FluidKernel::ColumnRecord over the CPU's cells, as of its last publish that changed them (empty: none yet)
    int recSimple = 0, recWet = 0;  // of `rec`: simple columns, columns with any water
    bool recDirty = false;          // this publish: its cells changed, so its records and those of the bricks over and under it are computed again
    int tile = -1;                  // its tile in the tile store (-1: none)
    bool tileNew = false;           // the tile was handed out since the last upload: its previous records are set with its current ones
    bool tileFeed = false;          // queued for an upload of `rec` to its tile (the CPU feeder)
    uint32_t hand[8] = {};          // (#3453) a bit a column: simple and the brick holds a tile (the height surface draws it); WaterField::Brick::hand
};
inline int Cap(const Brick* b, int i) { return 255 - b->shut[i]; }          // what the cell holds (#454)
inline int Height(const Brick* b, int i) { return b->shut[i] + b->fill[i]; } // where its water stands, in 255ths of the cell
// How far a brick's cells moved from its check copy, for settling (#366): the largest change, except that a few cells
// (kSettleOutliers, by at most 4 x kSettleDiff) may swing more and count as kSettleDiff (#855: where the lattice rounds a
// basin's floor and walls into partly solid cells, single cells trade a few cm with their neighbours for good, and one such
// cell kept its brick - and through the wake rules a ring of bricks around it - awake). Used by the settle window and by the
// checks that keep a settled brick asleep, so a brick that slept with its outliers is not woken by them.
int SettleDrift(const Brick& b) {
    int maxd = 0, over = 0;
    for (int i = 0; i < B3; ++i) {
        const int d = abs((int)b.fill[i] - (int)b.check[i]);
        maxd = std::max(maxd, d);
        over += d > kSettleDiff ? 1 : 0;
    }
    return maxd > kSettleDiff && over <= kSettleOutliers && maxd <= 4 * kSettleDiff ? kSettleDiff : maxd;
}

// Sleep by flatness (#2762, task 152): a column's surface is its top wet cell's row * 255 + ground share +
// fill, as a column record's surface (fluidkernel.h:125) - integers only, so CPU and GPU agree (#968).
bool FlatSleepDue(Brick& b, long long now) {
    int lo = 1 << 30, hi = -(1 << 30); bool any = false;
    for (int y = 0; y < B; ++y) for (int x = 0; x < B; ++x) {
        int top = -1;
        for (int z = B - 1; z >= 0; --z) { const int i = Idx(x, y, z); if (b.fill[i] && !(b.flags[i] & kSolid)) { top = z; break; } }
        if (top < 0) continue; // a dry column: no surface to compare
        const int i = Idx(x, y, top); const int s = top * 255 + (int)b.shut[i] + (int)b.fill[i];
        lo = std::min(lo, s); hi = std::max(hi, s); any = true;
    }
    if (!any || hi - lo > kFlatDiff) { if (b.flatSince != -1) b.hashDirty = true; b.flatSince = -1; return false; } // dry or not flat: the streak resets
    if (b.flatSince < 0) { b.hashDirty = true; b.flatSince = now; } // the streak's first flat publish
    if (now - b.flatSince < kFlatSleepSteps) return false;
    if (b.colFlow.empty()) return false; // no current published yet: cannot tell a pond from a trickle (#3437)
    double sx = 0.0, sy = 0.0; int nCol = 0;
    for (size_t k = 0; k + 1 < b.colFlow.size(); k += 2)
        if (b.colFlow[k] || b.colFlow[k + 1]) { sx += b.colFlow[k]; sy += b.colFlow[k + 1]; ++nCol; }
    if (nCol > 0 && sqrt(sx * sx + sy * sy) / nCol >= SteadyNet()) return false; // a stream keeps running (#3437)
    const float side = (float)B * WaterField::CellSize();
    if (fabsf(b.statVolume + b.statOther - b.checkVol) > 0.002f * side * side) return false; // a drain keeps running (#680)
    return true;
}


bool cpuNbrDirty = false;

struct Site {
    uint64_t body = 0;
    int index = 0;
    Vector3 origin{}, e{}, n{}, u{};
    std::unordered_map<int64_t, std::unique_ptr<Brick>> bricks;
    std::deque<Brick*> pending;     // waiting for classification
    struct Owed { int ci, cj, ck, units, kind; }; // displaced water (#3394) waiting for its bricks to be classified, by site cell
    std::vector<Owed> owed;
    // Sources with a rate and a head (springs, seeps): site cell, kind, fill units added per step (Q20 fixed-point),
    // and the level (site cells, fractional) the fluid surface over it is held to.
    struct Spring { int ci, cj, ck, kind; int32_t perStepQ; float head; int64_t acc = 0; int rel = -1; int32_t scaleQ = 1024; int period = 0, on = 0, phase = 0; // period > 0 (#164): runs while phase < on, phase in fluid ticks mod period
        bool running() const { return period <= 0 || phase < on; } }; // acc: fill*2^20 (Q20) owed (a slow source adds < 1 a step); rel: the released reach it feeds, scaleQ: Q10 river flow arriving there (#656, #4178)
    std::vector<Spring> springs;
    // Released river reaches (#361): ground added into a river (a dam) turns its static source cells within `r` cells
    // (horizontally) of the edit into ordinary water. The upstream edge is fed by springs at the reach's discharge
    // (in `springs`), the downstream edge is a sink held at the generated level; beyond `r` the river stays generated.
    struct Release { int ci, cj; float r; Vector3 centre, down; int64_t natQm = 0; int piece = -1; double sinkUnits = 0.0; int32_t shareQ = 1024; int upPiece = -1; int peakBlocked = 0; }; // natQm: milli m^3/s (#4178); piece: the river link below it; sinkUnits: taken in since the last measure; shareQ: Q10 outflow / natQ (#656, #4178)
    std::vector<Release> releases;

    Vector3 cellCentre(int ci, int cj, int ck) const { return cellPoint(ci + 0.5f, cj + 0.5f, ck + 0.5f); }
    // A point at site coordinates (cells, continuous), body-local (W4c #642: the axes are unit, cells CellSize() m).
    Vector3 cellPoint(float fi, float fj, float fk) const {
        const float cs = WaterField::CellSize();
        return Vector3Add(origin, Vector3Add(Vector3Add(Vector3Scale(e, fi * cs), Vector3Scale(n, fj * cs)), Vector3Scale(u, fk * cs)));
    }
    // A body-local point's height over the origin, in cells (continuous).
    float heightCells(Vector3 local) const { return Vector3DotProduct(Vector3Subtract(local, origin), u) / WaterField::CellSize(); }
    void cellOf(Vector3 local, int& ci, int& cj, int& ck) const {
        const Vector3 d = Vector3Scale(Vector3Subtract(local, origin), 1.0f / WaterField::CellSize());
        ci = (int)floorf(Vector3DotProduct(d, e)); cj = (int)floorf(Vector3DotProduct(d, n)); ck = (int)floorf(Vector3DotProduct(d, u));
    }
    // Comparisons only: the indices may be any int read from a save (#3552).
    bool inRange(int bi, int bj, int bk) const { const int r = SiteBricks(); return bi >= -r && bi <= r && bj >= -r && bj <= r && bk >= -r && bk <= r; }
    int cellLimit() const { return SiteBricks() * B; } // cells -limit .. limit + B - 1 lie in bricks that are inRange
    bool cellInRange(int ci, int cj, int ck) const { const int l = cellLimit(), h = l + B - 1; return ci >= -l && ci <= h && cj >= -l && cj <= h && ck >= -l && ck <= h; }
    Brick* find(int bi, int bj, int bk) const { auto it = bricks.find(Key(bi, bj, bk)); return it == bricks.end() ? nullptr : it->second.get(); }
    // Allocates (unclassified, queued) if missing and in range; nullptr if out of range or full.
    Brick* ensure(int bi, int bj, int bk) {
        if (Brick* b = find(bi, bj, bk)) return b;
        if (!inRange(bi, bj, bk) || (int)bricks.size() >= MaxBricks()) return nullptr;
        auto nb = std::make_unique<Brick>();
        nb->bi = bi; nb->bj = bj; nb->bk = bk;
        Brick* b = nb.get();
        bricks[Key(bi, bj, bk)] = std::move(nb);
        const int d[6][3] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };
        for (int f = 0; f < 6; ++f)
            if (Brick* o = find(bi + d[f][0], bj + d[f][1], bk + d[f][2])) { b->nbr[f] = o; o->nbr[f ^ 1] = b; }
        cpuNbrDirty = true;
        pending.push_back(b);
        return b;
    }
    // A cell by site coordinates: its brick (ready) and index; false if missing or unclassified.
    bool cell(int ci, int cj, int ck, Brick*& b, int& idx) const {
        b = find(FloorDiv(ci, B), FloorDiv(cj, B), FloorDiv(ck, B));
        if (!b || !b->ready) return false;
        idx = Idx(ci - b->bi * B, cj - b->bj * B, ck - b->bk * B);
        return true;
    }
};

// (#3564) A plot's solid cells per section (key = floor(c / kSectionCells), as plots.cpp SectionOf): each section's cells
// and the bbox of their centres are one immutable object shared by pointer between snapshots; an edit rebuilds only the
// sections the ring delivered. Count, empty, flat iteration and equality work over the whole plot as the old flat set did.
struct SectionSnap { std::shared_ptr<const std::unordered_set<Int3>> cells; Vector3 lo{}, hi{}; }; // lo/hi: bbox of cell centres (m, body-local)
struct SnapSolid {
    std::unordered_map<Int3, SectionSnap> secs; // a section without solid cells is not stored
    static Int3 SectionOf(Int3 c) { // floor division by kSectionCells, as plots.cpp SectionOf
        auto fd = [](int a) { return a >= 0 ? a / kSectionCells : -((-a + kSectionCells - 1) / kSectionCells); };
        return Int3{ fd(c.x), fd(c.y), fd(c.z) };
    }
    bool empty() const { return secs.empty(); }
    bool count(Int3 c) const { const auto it = secs.find(SectionOf(c)); return it != secs.end() && it->second.cells->count(c) > 0; }
    bool operator==(const SnapSolid& o) const {
        auto same = [](const Vector3& a, const Vector3& b) { return a.x == b.x && a.y == b.y && a.z == b.z; };
        if (secs.size() != o.secs.size()) return false;
        for (const auto& kv : secs) {
            const auto it = o.secs.find(kv.first);
            if (it == o.secs.end() || *it->second.cells != *kv.second.cells) return false;
            if (!same(it->second.lo, kv.second.lo) || !same(it->second.hi, kv.second.hi)) return false;
        }
        return true;
    }
    struct Iter { // flat iteration over all sections' cell sets; callers only collect or diff
        std::vector<std::pair<std::unordered_set<Int3>::const_iterator, std::unordered_set<Int3>::const_iterator>>* r = nullptr; // the ranges begin() built; end() shares the pointer
        size_t i = 0;
        const Int3& operator*() const { return *(*r)[i].first; }
        Iter& operator++() { ++(*r)[i].first; while (i < r->size() && (*r)[i].first == (*r)[i].second) ++i; return *this; } // skip sections already exhausted
        bool operator==(const Iter& o) const { return i == o.i; }
        bool operator!=(const Iter& o) const { return i != o.i; }
    };
    mutable std::vector<std::pair<std::unordered_set<Int3>::const_iterator, std::unordered_set<Int3>::const_iterator>> ranges; // built by begin(), advanced by the iteration, shared with end()
    Iter begin() const {
        ranges.clear();
        for (const auto& kv : secs) if (!kv.second.cells->empty()) ranges.push_back({ kv.second.cells->begin(), kv.second.cells->end() });
        Iter it; it.r = &ranges;
        while (it.i < ranges.size() && ranges[it.i].first == ranges[it.i].second) ++it.i; // skip sections already exhausted
        return it;
    }
    Iter end() const { Iter it; it.r = &ranges; it.i = ranges.size(); return it; }
    bool bounds(Vector3& lo, Vector3& hi) const { // union of the section bboxes; false when empty
        lo = Vector3{ 1e30f, 1e30f, 1e30f }; hi = Vector3{ -1e30f, -1e30f, -1e30f };
        for (const auto& kv : secs) { lo = Vector3Min(lo, kv.second.lo); hi = Vector3Max(hi, kv.second.hi); }
        return !secs.empty();
    }
};

// Build parts as solid for water (#391): an immutable copy of each plot's solid cells, made on the main thread when a
// plot's version changes and read by the classification jobs. A fluid cell is solid when any of seven points in it
// (its centre and +-0.35 m along the plot's axes) lies in a solid part cell: plot cells are 0.5 m and turned against
// the site's grid, so one block's wall at any angle still holds water.
struct PlotSnap {
    uint32_t id = 0, version = 0;
    Vector3 origin{}, east{}, up{}, north{}, centre{};
    float radius = 0.0f;                 // a sphere around its solid cells (body-local), for a quick reject
    std::shared_ptr<const SnapSolid> solid; // (#3564) the per-section sets are shared with the previous snapshot while the version is unchanged; an edit rebuilds only the delivered sections
    SectionCursor secCursor; // (#3652) the section-ring position this snapshot consumed; copied with it
    bool cellSolid(Vector3 q) const {
        const Vector3 d = Vector3Subtract(q, origin);
        const Int3 c{ (int)floorf(Vector3DotProduct(d, east) / kCellSize), (int)floorf(Vector3DotProduct(d, up) / kCellSize), (int)floorf(Vector3DotProduct(d, north) / kCellSize) };
        return solid->count(c);
    }
};
struct PartSolid {
    std::vector<PlotSnap> plots;
    bool solidAt(Vector3 c) const {
        for (const PlotSnap& p : plots) {
            if (p.solid->empty() || Vector3DistanceSqr(c, p.centre) > (p.radius + 1.0f) * (p.radius + 1.0f)) continue;
            if (p.cellSolid(c)) return true;
            // Probes inside the fluid cell, 0.35 of its edge from the centre along the plot's axes (#694: a fixed 0.35 m reached past
            // 0.25 m cells - water stood off every block face and a 1 m hole in a block dam passed ~9% of its flow).
            // Cells smaller than a plot cell (0.5 m): solid when a part covers the centre or most of the cell (4 of 6 probes) -
            // exact enough at that size, and a one-block hole opens. Larger cells: any probe, so a half-block panel or pane stays
            // watertight; the cost is that a one-block hole half a block off the fluid grid stays shut at 1 m cells.
            const float cs = WaterField::CellSize(), off = 0.35f * cs;
            const Vector3 ax[3] = { p.east, p.up, p.north };
            int hits = 0;
            for (const Vector3& a : ax)
                hits += (int)p.cellSolid(Vector3Add(c, Vector3Scale(a, off))) + (int)p.cellSolid(Vector3Subtract(c, Vector3Scale(a, off)));
            if (hits >= (cs < 0.5f ? 4 : 1)) return true;
        }
        return false;
    }
    // (#1772) A part near c (within `margin` m of a plot's solid cells), and whether a point lies in a solid part cell: the
    // ground share of an open fluid cell counts part tops too, or a film on a tile stood at the cell's floor, inside the tile.
    bool near(Vector3 c, float margin) const {
        for (const PlotSnap& p : plots)
            if (!p.solid->empty() && Vector3DistanceSqr(c, p.centre) <= (p.radius + margin) * (p.radius + margin)) return true;
        return false;
    }
    bool pointSolid(Vector3 q) const {
        for (const PlotSnap& p : plots)
            if (!p.solid->empty() && Vector3DistanceSqr(q, p.centre) <= (p.radius + 1.0f) * (p.radius + 1.0f) && p.cellSolid(q)) return true;
        return false;
    }
};

struct BodyRef {
    std::shared_ptr<const DensityField> field;
    std::shared_ptr<const TerrainDeltas> edits;
    const PlanetField* pf = nullptr;
    std::shared_ptr<const PartSolid> parts; // build parts (#391), or null
    float gScale = 1.0f; // the kernels' g over Terra's (#1942): FluidGravityScale
};
// Fluids flow by their body's gravity (#1942, user 2026-11-26): the kernels' g (9.81, tuned on Terra) times the body's
// surface gravity over the home planet's (the planet that orbits nothing; else the first planet). Exactly 1 on Terra and
// on a world with no planet (the sandbox), so their water is bit-identical to before. Main thread (Planetoid::All).
static float FluidGravityScale(const Planetoid& b) {
    // Tests: RAYLIBGAME_FLUID_GSCALE=<s> forces the scale on every body (a sandbox scenario at Luna's water: the GPU and the
    // CPU compared at k != 1 in lockstep, fluid/mass-ledger-luna).
    static const float forced = getenv("RAYLIBGAME_FLUID_GSCALE") ? (float)atof(getenv("RAYLIBGAME_FLUID_GSCALE")) : 0.0f;
    if (forced > 0.0f) return forced;
    const Planetoid* home = nullptr;
    for (const Planetoid* q : Planetoid::All()) {
        if (!q || q->kind != BodyKind::Planet || !q->field) continue;
        if (!q->orbitParent) { home = q; break; }
        if (!home) home = q;
    }
    if (!home || home == &b || home->surfaceGravity <= 0.0f || b.surfaceGravity == home->surfaceGravity) return 1.0f;
    return std::max(0.01f, b.surfaceGravity / home->surfaceGravity); // > 0: the GPU's inS reads 0 as "not processed"
}
std::unordered_map<uint64_t, std::shared_ptr<const PartSolid>> partSnaps; // per body (main thread): its plots' solid cells (#391)

struct Command { int kind; uint64_t body; Vector3 c; float r, m3; int fluid = 0; float head = 0.0f; uint64_t seq = 0; int period = 0, on = 0, offset = 0; std::function<int(Vector3)> column{}; uint64_t tag = 0, ticket = 0; long long units = 0, limit = 0; int packet = 0; }; // period/on/offset: a periodic source (#164); 0 edit, 1 take, 2 pour, 3 add a source (r = rate m^3/s), 4 hand water over to S0 (column, tag), 5 deliver (units, ticket); fluid = the kind; seq: a take's number
// Takes promised but not yet in the published snapshot (#1677): Take reads the snapshot, so two takes from one small pool
// before the next publish were both credited in full (water made from nothing). Each take reserves its amount here until
// the step that applied it has published (cmdMx).
std::vector<Command> pendingTakes;
uint64_t takeSeq = 0;
std::vector<uint64_t> takesApplied; // the takes this step applied (the step job's own; cleared from pendingTakes after its publish)

// Simulation state: owned by the step job while it runs (simMx).
std::mutex simMx;
std::vector<std::unique_ptr<Site>> sites;
// Bricks asked for by a tick's face requests, made in one fixed order (#982 / #968): the CPU path met the requests brick by
// brick in site order and the GPU path slot by slot, so the same brick was made by a different request, the pending queue
// took a different order, and with InitPerStep() bricks classified a step, different bricks were ready - CPU and GPU parted.
// Now both queue them here and make them by site, then brick coordinates.
struct EnsureReq { Site* s; int bi, bj, bk; };
std::vector<EnsureReq> ensureQueue;
void FlushEnsures() {
    if (ensureQueue.empty()) return;
    for (const auto& sp : sites) {
        std::vector<std::tuple<int, int, int>> keys;
        for (const EnsureReq& r : ensureQueue) if (r.s == sp.get()) keys.push_back({ r.bi, r.bj, r.bk });
        std::sort(keys.begin(), keys.end());
        keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
        for (const auto& [bi, bj, bk] : keys) sp->ensure(bi, bj, bk);
    }
    ensureQueue.clear();
}
std::unordered_map<uint64_t, BodyRef> refs;     // snapshot handed to the job
// The kernels' gravity factor for a site (#1942): k = sqrt(scale), from the snapshot (1 for a body it lacks). The kernels use
// G k k for the momentum and k for the levelling share (its rate goes as sqrt(g)); the host takes the root so the GPU and the
// CPU multiply the same floats (GLSL's sqrt need not round as std::sqrt does). sqrt(1) is 1: Terra unchanged.
static float SiteGRoot(const Site* s) {
    if (!s) return 1.0f;
    const auto it = refs.find(s->body);
    return it != refs.end() ? std::sqrt(it->second.gScale) : 1.0f;
}
long long stepCount = 0;
long long riverCadenceFires = 0; // #4177 tests: times UpdateRiverFlow's cadence gate passed
static bool riverAnchored = false; // #4177: cadence anchor state, file-scope so the test resets it
static long long riverLastStep = 0; // #4177: the stepCount last anchored to
Fluid::Stats stats;
long long settledTotal = 0;     // bricks put to sleep resting (#366), since the start
long long dbgDown = 0, dbgSide = 0, dbgSrc = 0, dbgLevel = 0; // tests: changes by kind (since the last publish)

// Main thread <-> job.
std::mutex cmdMx;
std::vector<Command> commands;
std::vector<Fluid::Handed> handedOver; // (#4176) under cmdMx
std::vector<Fluid::Delivery> delivered; // (#6047) under cmdMx
std::atomic<bool> running{ false };
std::atomic<int> speed{ 1 };
double accum = 0.0;

// Published results: the cells go out as WaterField snapshots (waterfield.h: the chunks draw them, queries read them).
std::mutex pubMx;
Fluid::Stats pubStats;

// ---------------------------------------------------------------------------------------------
// Classification
// ---------------------------------------------------------------------------------------------

// Cells of a brick (#360: the one water field): solid from the terrain density (edits included); open cells under
// generated water hold it. Infinite basins (the sea, rivers, large lakes) give sources held at their level, which feed
// only cells an edit opened; finite ones (ponds) give ordinary water, once: a brick classified again (an edit) or
// loaded keeps what it holds, so a drained pond stays drained. There is no take-over: the chunks draw the published
// cells and the generated water as one surface. `faces` (bits -x +x -y +y -z +z): faces holding finite generated
// water; RunJob pulls those neighbours in, so a pond joins the simulation whole and drains as one body.
// Runs in parallel over bricks (pool jobs): it writes only its own brick.
// (#3681) Soft soil below a fluid cell: placed material first, else field; never beside built parts.
static bool SoaksAt(const BodyRef& ref, const Vector3& c, bool nearPart) {
    if (nearPart) return false;
    const int m = ref.edits ? ref.edits->materialAt(c) : -1;
    const VoxelMaterial mat = m >= 0 ? (VoxelMaterial)m : ref.field->material(c, ref.field->baseDensity(c));
    return IsSoft(mat);
}
// (#3681) Whether a dry pass (every kFilmDryTicks = 80 ticks = 2 s of fluid time) thins this cell's water. f <= 2:
// resting specks, gone every pass (#454, unchanged). Above: films and shallow puddles thin on the thinning pass
// (every kFilmThinEvery = 10th pass, ~20 s, #1944) - and with RAYLIBGAME_SOAK on, films resting on soft soil thin
// every pass. GUESS #3681: soil soaks ~10x faster than rock film drying.
static bool DryStep(int f, bool filmThin, bool soilSoak) {
    if (f <= 2) return true;
    return filmThin || soilSoak;
}
// (#3895) which dry-pass gate (publishBrick's film-dry block, #454/#1944) holds a cell; order mirrors the pass.
static const char* DiagDryGate(int f, bool film, bool filmThin, bool soilCell, bool ground, bool waterOver) {
    const int shallowUnits = (int)(kPuddleDryDepth * 255.0f / WaterField::CellSize());
    if (!film && (!filmThin || f >= shallowUnits)) return "pool";
    if (!ground) return "noground";
    if (!DryStep(f, filmThin, soilCell)) return "drystep";
    if (!film && waterOver) return "waterover";
    if (f <= 2) return "speck";
    return "dries";
}
// (#3895) one line for cell (x,y,z) of b: fill, kind, shut, soil bit, film, gate, below/above, four neighbour fills.
static void FluidDiagCell(const Brick& b, int x, int y, int z, bool filmThin, std::string& out) {
    const int i = Idx(x, y, z);
    const int f = b.fill[i];
    const bool film = f < kindMinSpread[CellKind(b.flags[i])];
    const bool soilCell = ((b.soil[i >> 6] >> (i & 63)) & 1) != 0;
    const bool ground = b.shut[i] > 0 || (z > 0 ? (b.flags[Idx(x, y, z - 1)] & kSolid) != 0
                                                                : b.nbr[4] && (b.nbr[4]->flags[Idx(x, y, B - 1)] & kSolid) != 0);
    const bool waterOver = z + 1 < B ? b.fill[Idx(x, y, z + 1)] != 0 : b.nbr[5] && b.nbr[5]->fill[Idx(x, y, 0)] != 0;
    const int below = z > 0 ? (int)b.fill[Idx(x, y, z - 1)] : (b.nbr[4] ? (int)b.nbr[4]->fill[Idx(x, y, B - 1)] : -1);
    const int above = z + 1 < B ? (int)b.fill[Idx(x, y, z + 1)] : (b.nbr[5] ? (int)b.nbr[5]->fill[Idx(x, y, 0)] : -1);
    const int nx = b.nbr[0] ? (int)b.nbr[0]->fill[Idx(B - 1, y, z)] : -1;
    const int px = b.nbr[1] ? (int)b.nbr[1]->fill[Idx(0, y, z)] : -1;
    const int ny = b.nbr[2] ? (int)b.nbr[2]->fill[Idx(x, B - 1, z)] : -1;
    const int py = b.nbr[3] ? (int)b.nbr[3]->fill[Idx(x, 0, z)] : -1;
    char line[256];
    snprintf(line, sizeof(line), "[fluid-diag] cell (%d,%d,%d) fill=%d kind=%d shut=%d soil=%d film=%d gate=%s below=%d above=%d nbr=%d,%d,%d,%d\n",
             x, y, z, f, CellKind(b.flags[i]), (int)b.shut[i], (int)soilCell, (int)film,
             DiagDryGate(f, film, filmThin, soilCell, ground, waterOver), below, above, nx, px, ny, py);
    out += line;
}
// (#3895) the brick line, then one per wet cell (fill > 0, not kSolid or kSource, :1623); nothing if no water.
static void FluidDiagBrick(const Brick& b, bool filmThin, std::string& out) {
    int units = 0;
    for (int i = 0; i < B3; ++i)
        if (b.fill[i] && !(b.flags[i] & (kSolid | kSource))) units += b.fill[i];
    if (!units) return;
    char line[192];
    snprintf(line, sizeof(line), "[fluid-diag] brick (%d,%d,%d) units=%d active=%d settled=%d winTicks=%d winColN=%d\n",
             b.bi, b.bj, b.bk, units, (int)b.active, (int)b.settled, b.winTicks, b.winColN);
    out += line;
    for (int z = 0; z < B; ++z)
        for (int y = 0; y < B; ++y)
            for (int x = 0; x < B; ++x)
                if (b.fill[Idx(x, y, z)] && !(b.flags[Idx(x, y, z)] & (kSolid | kSource))) FluidDiagCell(b, x, y, z, filmThin, out);
}
void Classify(const Site& s, Brick& b, const BodyRef& ref, uint8_t& faces) {
    const PlanetField* pf = ref.pf;
    const float sea = pf ? pf->seaLevelRadius() : 0.0f;
    const bool soakOn = EnvFlag("RAYLIBGAME_SOAK"); // (#3681) off: no sampling
    b.hashDirty = true;
    b.basin = false; b.reach = false; b.sinkRelease = -1; b.blockRelease = -1; b.blocked = 0;
    b.lost.clear();
    b.soil.fill(0); // (#3681)
    const float cs = WaterField::CellSize(), hc = 0.5f * cs; // a cell, half a cell (m: W4c #642)
    std::vector<float> corner((B + 1) * (B + 1) * (B + 1), NAN); // the density at the cell corners, sampled when first needed
    for (int y = 0; y < B; ++y)
        for (int x = 0; x < B; ++x) {
            // The column's ground and generated water (from its middle: a column tilts < 0.3 deg in a site).
            const int ci = b.bi * B + x, cj = b.bj * B + y;
            const Vector3 mid = s.cellCentre(ci, cj, b.bk * B + B / 2);
            const float ml = Vector3Length(mid);
            if (ml < 1.0f) continue;
            const Vector3 dir = Vector3Scale(mid, 1.0f / ml);
            float bed = 0.0f, level = -1e9f;
            int kind = 0;                               // 1 river, 2 lake, 4 sea: infinite; 5 a pond: finite
            if (pf) {
                bed = pf->radius + pf->elevation(dir);
                if (bed < sea) { level = sea; kind = 4; } // the sea
                // Inside a released reach the natural river (#656): the reach is the simulated river there, and a cut
                // further up must not classify it dry (no sink: its outflow could never be measured again).
                bool inReach = false;
                for (const Site::Release& rel : s.releases)
                    if ((float)((ci - rel.ci) * (ci - rel.ci) + (cj - rel.cj) * (cj - rel.cj)) < rel.r * rel.r) { inReach = true; break; }
                std::optional<RiverNetwork::NaturalScope> natural;
                if (inReach) natural.emplace();
                const PlanetField::WaterSource ws = pf->waterSourceAt(dir);
                if (ws.kind == 3) {
                    if (bed < sea + ws.level && sea + ws.level > level) { level = sea + ws.level; kind = 5; } // a pond (never an infinite source, even its rim)
                } else if (kind != 4 && ws.kind && sea + ws.level > level) { // at sea the sea's level wins (#190: a river mouth's higher level fed the sea columns: overfilled channels that never slept)
                    level = sea + ws.level; kind = ws.kind; }
            }
            const float top = pf ? bed + 14.0f : 1e9f;  // tors, boulders and detail stay below this
            // A released river reach (#361): 1 inside (ordinary water), 2 its downstream edge (a sink at the level).
            int released = 0, relIdx = -1;
            if (kind == 1)
                for (size_t ri = 0; ri < s.releases.size(); ++ri) {
                    const Site::Release& rel = s.releases[ri];
                    const float d = sqrtf((float)((ci - rel.ci) * (ci - rel.ci) + (cj - rel.cj) * (cj - rel.cj)));
                    if (d >= rel.r) continue;
                    released = (d >= rel.r - 2.0f && Vector3DotProduct(Vector3Subtract(mid, rel.centre), rel.down) > 0.0f) ? 2 : 1;
                    if (released == 2) b.sinkRelease = (int)ri; // its outflow is measured here (river flow, #656)
                    relIdx = (int)ri;
                    b.reach = true;
                    break;
                }
            // The column's ground first: generated water reaches a cell only through open cells from the water's surface
            // down (#559: a cave dug under a river, roofed by rock, filled with the river's water when a torch placed in
            // it reclassified its brick). Dug through, the brick is reclassified and the river pours in.
            // (#3511) The unedited density of a cell is the base of the edited one (density() is base + the edit lattice): the
            // base is sampled once a cell and the three later uses (dug, was-water, the dam) read it. Cells at or above `top`
            // sample it only when asked (their edited density is taken as 0 here).
            float dcCol[B], baseCol[B];
            bool solidCol[B];
            for (int z = 0; z < B; ++z) {
                const Vector3 c = s.cellCentre(ci, cj, b.bk * B + z);
                const float r = Vector3Length(c);
                baseCol[z] = NAN;
                if (r < top) {
                    baseCol[z] = ref.field->baseDensity(c);
                    dcCol[z] = ref.edits ? baseCol[z] + ref.edits->sample(c) : baseCol[z];
                } else dcCol[z] = 0.0f;
                solidCol[z] = (r < top && dcCol[z] >= ISO_LEVEL) || (ref.parts && ref.parts->solidAt(c)); // build parts hold water too (#391)
            }
            int coveredTo = -1; // cells at or below this z have ground between them and the water's surface
            if (kind) {
                bool roof = false; // ground above the brick, under the level
                for (int k = B; !roof && k < 2 * B; ++k) {
                    const Vector3 q = s.cellCentre(ci, cj, b.bk * B + k);
                    const float rq = Vector3Length(q);
                    if (rq - hc >= level || rq >= top) break;
                    roof = ref.field->density(q, ref.edits.get()) >= ISO_LEVEL || (ref.parts && ref.parts->solidAt(q));
                }
                if (roof) coveredTo = B - 1;
                else
                    for (int z = B - 1; z >= 0; --z)
                        if (solidCol[z] && Vector3Length(s.cellCentre(ci, cj, b.bk * B + z)) - hc < level) { coveredTo = z - 1; break; }
            }
            auto baseAt = [&](int z, Vector3 c) { // the unedited density of this column's cell z
                if (std::isnan(baseCol[z])) baseCol[z] = ref.field->baseDensity(c);
                return baseCol[z];
            };
            for (int z = 0; z < B; ++z) {
                const int i = Idx(x, y, z);
                const Vector3 c = s.cellCentre(ci, cj, b.bk * B + z);
                const float r = Vector3Length(c);
                const float dc = dcCol[z];
                const bool solid = solidCol[z];
                uint8_t fl = solid ? kSolid : 0;
                // Ground added into the reach's river (#656 follow-up): a solid cell under the natural level that the
                // natural ground leaves open - the dam. None left: the river runs as generated again (UpdateRiverFlow).
                if (solid && relIdx >= 0 && r - hc < level && r > bed - hc && baseAt(z, c) < ISO_LEVEL) {
                    b.blockRelease = relIdx; ++b.blocked;
                }
                // How much of an open cell is ground (#454), in cells near the surface: 16 points (2 x 2 across, 4 heights)
                // interpolated from the density at the cell's 8 corners - as marching cubes draws the ground. The corners
                // are sampled once and shared with the neighbouring cells (16 field samples a cell cost ~40 ms of a step).
                // (#1772) Built parts count the same way: a fluid cell (0.25 m) straddling a tile's top stays open, and a film on
                // the tile stood at the cell's floor - up to a cell under the top, drawn inside it or in patches.
                int sh = 0;
                const bool nearGround = !solid && ShutOn() && r < top && dc > ISO_LEVEL - 0.75f * DENSITY_GRADIENT / kVoxelSize;
                const bool nearPart = !solid && ShutOn() && ref.parts && ref.parts->near(c, cs);
                if (nearGround || nearPart) {
                    float d8[8] = {};
                    for (int k = 0; k < 8 && nearGround; ++k) {
                        const int ax = x + (k & 1), ay = y + ((k >> 1) & 1), az = z + (k >> 2);
                        float& d = corner[(az * (B + 1) + ay) * (B + 1) + ax];
                        if (std::isnan(d)) {
                            const Vector3 q = s.cellPoint((float)(ci - x + ax), (float)(cj - y + ay), (float)(b.bk * B + az));
                            d = ref.field->density(q, ref.edits.get());
                        }
                        d8[k] = d;
                    }
                    int n = 0;
                    for (int a = 0; a < 2; ++a)
                        for (int bb = 0; bb < 2; ++bb)
                            for (int h = 0; h < 4; ++h) {
                                const float tx = a ? 0.75f : 0.25f, ty = bb ? 0.75f : 0.25f, tz = 0.125f + 0.25f * h;
                                bool g = false;
                                if (nearGround) {
                                    const float d00 = d8[0] + (d8[1] - d8[0]) * tx, d10 = d8[2] + (d8[3] - d8[2]) * tx;
                                    const float d01 = d8[4] + (d8[5] - d8[4]) * tx, d11 = d8[6] + (d8[7] - d8[6]) * tx;
                                    const float lo = d00 + (d10 - d00) * ty, hi = d01 + (d11 - d01) * ty;
                                    g = lo + (hi - lo) * tz >= ISO_LEVEL;
                                }
                                if (!g && nearPart) g = ref.parts->pointSolid(s.cellPoint((float)ci + tx, (float)cj + ty, (float)(b.bk * B + z) + tz));
                                n += g ? 1 : 0;
                            }
                    sh = std::min(kMaxShut, n * 255 / 16);
                }
                b.shut[i] = (uint8_t)sh;
                if (soakOn && !solid && !nearPart && (sh > 0 || (z > 0 && dcCol[z - 1] >= ISO_LEVEL))) // (#3681) ground: own share or below
                    if (SoaksAt(ref, sh > 0 ? c : s.cellCentre(ci, cj, b.bk * B + z - 1), false))
                        b.soil[i >> 6] |= (uint64_t)1 << (i & 63);
                // Dug: open only because of an edit. Infinite water feeds only these (the real ground has
                // crags the height map doesn't: natural dips by a river are not to be flooded).
                if (!solid && r < bed + 4.0f && r < top && baseAt(z, c) >= ISO_LEVEL) fl |= kDug;
                // An open cell in the water's band under a roof (#559) gets no generated water, but the water may reach it
                // from the side - a tunnel into a bank, a hollow in built rock: fed like a dug cell, and a sealed cave stays dry.
                if (!solid && kind && kind != 5 && z <= coveredTo && r - hc < level && r > bed - hc) fl |= kDug;
                uint8_t tg = 0;
                // (#1520) A cell an edit changed holds the generated water only if it held it before the edit: the level over
                // the ORIGINAL ground (the height map's bed) in this cell. A dig beside a river took the sand out of cells
                // straddling its level, and they turned into river sources up to the level - an infinite source in the hole,
                // under where the bank had stood over the water ("hidden water voxels in the sand": the hole flooded with no
                // path to the river). Such space is fed only by flow from the river's own cells; a cell that was river water
                // (a channel cut into the river's mouth) still fills to the level as its neighbours do, or the water never
                // sleeps (fluid/flow). Unedited cells are as before.
                static const bool genOnOriginal = !(getenv("RAYLIBGAME_GEN_ORIGINAL_GROUND") && getenv("RAYLIBGAME_GEN_ORIGINAL_GROUND")[0] == '0'); // A/B: =0 before #1520
                bool wasWater = true;
                if (genOnOriginal && kind && ref.edits && r - hc < level && r > bed - hc && fabsf(dc - baseAt(z, c)) > 1e-4f)
                    wasWater = level > std::max(r - hc, bed);
                if (!solid && kind && z > coveredTo && r - hc < level && r > bed - hc && wasWater) {
                    tg = (uint8_t)std::clamp((int)lroundf((level - (r - hc)) / cs * 255.0f), 0, 255);
                    if ((int)tg - sh > 0 && kind != 5) fl |= released == 1 ? kDug : released == 2 ? (kSource | kStatic | kSink) : (kSource | kStatic);
                    if (tg > 0 && kind == 5) {
                        b.basin = true;
                        faces |= (x == 0 ? 1 : 0) | (x == B - 1 ? 2 : 0) | (y == 0 ? 4 : 0) | (y == B - 1 ? 8 : 0) | (z == 0 ? 16 : 0) | (z == B - 1 && tg == 255 ? 32 : 0);
                    }
                }
                if (b.keepFill && !solid && !(fl & kSource) && b.fill[i] > 0) fl |= (b.flags[i] & kKindMask); // kept fluid stays its kind
                const uint8_t oldFl = b.flags[i]; const int oldFill = b.fill[i];
                b.flags[i] = fl;
                const int tf = std::max(0, (int)tg - sh); // the generated level is a height: the ground under it holds no water (#454)
                b.target[i] = (fl & kSource) ? (uint8_t)tf : 0;
                if (b.keepFill) { if (solid) b.fill[i] = 0; else if (fl & kSource) b.fill[i] = (uint8_t)tf; else b.fill[i] = (uint8_t)std::min((int)b.fill[i], 255 - sh); }
                else b.fill[i] = solid ? 0 : (uint8_t)tf;
                // (#3394) What the cell gave up is listed, to be pushed into the cells beside it; a source's water is not (the
                // source is infinite: it holds its level again).
                if (b.keepFill && b.displace && oldFill > b.fill[i] && !(oldFl & kSource)) b.lost.push_back({ (uint16_t)i, (uint8_t)(oldFill - b.fill[i]), (uint8_t)CellKind(oldFl) });
            }
        }
    // Kept (loaded or reclassified) bricks pull their pond neighbours in too (#382 review): ensure() is a no-op for those
    // that exist; one never classified (saved mid pull-in, an old save's claimed pond) comes in fresh with its generated
    // water, so a drained brick never borders the generated pond (a wall of water at the brick face).
    b.ready = true;
    b.upload = true; // GPU mode: the classified brick goes up whole
    b.faces.clear(); b.carry.clear(); // CPU mode: a (re)classified brick starts at rest (#654)
    b.press.clear(); // and without heads (#1168: both modes; the GPU upload then gives its slot none)
    b.keepFill = false; b.displace = false;
    b.active = true; b.idle = 0; b.changed = true;
}

// A pond's water at face f whose neighbour brick cannot join (outside the site, or the site is full, #384): the
// face's water cells hold the pond's generated level as sources, so the pond keeps that level like a lake and feeds
// a dug channel, instead of draining inside the site against the generated pond's wall at the brick face. Runs right
// after Classify, before the brick goes up to the GPU (b.upload), on its generated fill.
long long pinnedFaces = 0;
void PinPondFace(Brick& b, int f) {
    ++pinnedFaces;
    b.hashDirty = true;
    for (int u = 0; u < B; ++u)
        for (int v = 0; v < B; ++v) {
            const int m = (f & 1) ? B - 1 : 0;
            const int x = f < 2 ? m : u, y = f < 2 ? u : (f < 4 ? m : v), z = f < 4 ? v : m;
            const int i = Idx(x, y, z);
            if ((b.flags[i] & kSolid) || b.fill[i] == 0) continue;
            b.flags[i] |= kSource;
            b.target[i] = b.fill[i];
        }
}

// ---------------------------------------------------------------------------------------------
// Step
// ---------------------------------------------------------------------------------------------

long long wakeGpu = 0, wakeTouch = 0; // settled bricks woken (stats)
std::atomic<long long> pourDroppedUnits{ 0 }; // fill units pours found no room for, even widened (#766)
// The mass ledger (#1885): fill units the CPU side added or removed since the start, by cause (Fluid::GetLedger). The kernels'
// own changes (source cells held at their level, sinks, kernel evaporation) are not in it: a closed basin with
// RAYLIBGAME_FLUID_NOEVAP=1 must hold its volume to what the ledger says.
// displaced (#3394): ground added into wet cells pushed this water out; what found no room within reach is lost, counted here.
enum LedgerCause { kLedgerPoured, kLedgerTaken, kLedgerTakenFree, kLedgerSpring, kLedgerDried, kLedgerDisplaced, kLedgerCauses };
std::atomic<long long> ledgerUnits[kLedgerCauses] = {};
long long filmFlips = 0;              // bricks whose films switched shown/hidden (stats, #660)
std::atomic<long long> diagTicks{ 0 }, diagFlowReads{ 0 }; // (#1407) for Stats: sim ticks, flux reads
constexpr long long kSlotKeepTicks = 80; // 2 s of ticks: a brick away from awake water keeps its slot this long (#675)
void Touch(Brick* b) { b->hashDirty = true; if (b->settled) ++wakeTouch; b->active = true; b->idle = 0; b->changed = true; b->settled = false; b->steady = false; b->flatSince = -1; }
static int gPublishHeadless = -1; // tests (#4907): -1 the process's Headless(), else 0 / 1
void CpuTick(int n); // CPU mode: the GPU's step on the CPU (#654), below
static void CpuTickPersistent(int n); // persistent-slot CPU tick (#3651), below
// The pressure pass (#1168, CPU-only opt-in for now). Read on first use, not at static init: a scenario's s.env is set in main().
static bool PressureOn() { static const bool on = FluidKernel::Params{}.pressure; return on; }
bool CarryOn() { static const bool on = FluidKernel::Params{}.carry; return on; } // #2762: the same switch as FluidKernel::Params::carry (default on)
static bool FlatSleepOn() { static const bool on = EnvFlagOr("RAYLIBGAME_FLUID_FLATSLEEP", true); return on; } // #2762: sleep by flatness, on by default
// Whether a neighbour (on face fc of a brick whose water moved) needs waking and running (#669): not a brick of solid rock
// (water never enters it) nor a dry brick above (water rises into it only through sources, pours or levelling, which wake
// it). Under and over a big pool they were most of every dispatch.
inline bool RunsBeside(const Brick& o, int fc) { return !(o.statSet && (o.statSolid == B3 || (fc == 5 && o.statKinds == 0))); }

// Tests (#968/#982, RAYLIBGAME_FLUID_TRACE): a face request after a tick - the brick that asked, the face, and whether the
// neighbour exists (woken) or is made (new) - to diff the CPU and GPU paths.
inline void TraceRequest(const Brick* br, int face, bool exists) {
    static const bool t = EnvFlag("RAYLIBGAME_FLUID_TRACE");
    if (t) printf("fluid trace request %lld: %d,%d,%d face %d %s\n", stepCount, br->bi, br->bj, br->bk, face, exists ? "wake" : "new");
}

// Kinds don't mix: fluid moves only into an empty cell or one of its own kind; an empty cell
// takes the kind of what first flows in.
inline void TakeKind(Brick* to, int it, uint8_t kindBits) { if (to->fill[it] == 0) to->flags[it] = (uint8_t)((to->flags[it] & ~kKindMask) | kindBits); }

// A source with a rate and a head: it adds to the surface cell of its column while that surface is
// below the head. A basin over it fills to the head and the source rests; a lower rim lets the overflow
// run off (the step carries it away), so the source keeps adding and a stream forms.
// The pressurised outlet (W4c #642, user: a small source pushes out more than its own cell holds): the spring's
// accumulator is the pressure. It wells up its column (through up to ~3 m of ground over a buried source) to the first
// open cell; once that is full, the head pushes the rest on through the full cells of its fluid into the open cells beside
// and above them, out to SpringReach() cells sideways - 0 for 1 m cells (the column alone, as before), 1 for quarter-metre
// cells (a 3 x 3 outlet: one cell takes 1/64 m^3 a step, so a source of a few m^3/s could not get its water out).
// open(b, i, ck) takes from the walk an open (not full) cell under the head and returns true to stop; missing() is told of
// a brick still to come (and stops the walk).
inline int SpringReach() { return (int)(0.25f / WaterField::CellSize() + 1e-3f); }
template <class Open, class Missing>
void WalkOutlet(const Site& s, const Site::Spring& sp, Open&& open, Missing&& missing) {
    const int R = SpringReach();
    // The start: the column's first cell that is not ground (a buried source wells up), then up through its full cells.
    int k0 = -1;
    const int buried = std::max(3, (int)lroundf(3.0f / WaterField::CellSize())); // ~3 m of ground over a buried source
    for (int k = 0; k < buried && k0 < 0; ++k) {
        Brick* b; int i;
        if (!s.cell(sp.ci, sp.cj, sp.ck + k, b, i)) { missing(sp.ci, sp.cj, sp.ck + k); return; }
        if (!(b->flags[i] & kSolid)) k0 = sp.ck + k;
    }
    if (k0 < 0) return;
    struct C { int dx, dy, ck; };
    std::vector<C> q{ { 0, 0, k0 } };
    std::vector<int64_t> seen{ Key(0, 0, 0) }; // relative to the start (cell keys hold +-1024)
    for (size_t h = 0; h < q.size() && q.size() < 4096; ++h) {
        const C c = q[h];
        if ((float)c.ck >= sp.head || c.ck - k0 >= 64) continue;  // the surface is at the head
        Brick* b; int i;
        if (!s.cell(sp.ci + c.dx, sp.cj + c.dy, c.ck, b, i)) { missing(sp.ci + c.dx, sp.cj + c.dy, c.ck); return; }
        if (b->flags[i] & kSolid) continue;
        if (b->fill[i] > 0 && CellKind(b->flags[i]) != sp.kind) continue; // another fluid lies there
        if (b->fill[i] < Cap(b, i)) {
            if (open(b, i, c.ck)) return;
            if (R == 0 || b->fill[i] < Cap(b, i)) { if (R == 0) return; continue; } // still open: its surface holds the pressure
        }
        // Full: the pressure passes on - up, and sideways within the outlet.
        static const int d[5][3] = { { 0, 0, 1 }, { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 } };
        for (const auto& dd : d) {
            const C n{ c.dx + dd[0], c.dy + dd[1], c.ck + dd[2] };
            if (abs(n.dx) > R || abs(n.dy) > R) continue;
            const int64_t key = Key(n.dx, n.dy, n.ck - k0);
            if (std::find(seen.begin(), seen.end(), key) != seen.end()) continue;
            seen.push_back(key); q.push_back(n);
        }
    }
}

void StepSpring(Site& s, Site::Spring& sp) {
    if (!sp.running()) return;
    sp.acc = std::min<int64_t>(sp.acc + ((int64_t)sp.perStepQ * sp.scaleQ >> 10), std::max<int64_t>(16 << 20, (int64_t)sp.perStepQ * 30)); // owed at most ~half a second's worth; Q20 keeps the sub-fill carry (#4178)
    if (sp.acc < (8 << 20)) return; // in drops of 3 cm+: thinner specks would soak away (kEvaporate) before they spread
    WalkOutlet(s, sp,
        [&](Brick* b, int i, int ck) {
            const float surface = ck + Height(b, i) / 255.0f;
            const int add = std::min({ (int)(sp.acc >> 20), (int)((sp.head - surface) * 255.0f), Cap(b, i) - b->fill[i] });
            if (add <= 0) return SpringReach() == 0; // at the head here (another outlet cell may be lower)
            TakeKind(b, i, (uint8_t)(sp.kind << kKindShift));
            b->fill[i] = (uint8_t)(b->fill[i] + add);
            
            b->cpuDirty = true; b->hashDirty = true;
            ledgerUnits[kLedgerSpring] += add;
            sp.acc -= (int64_t)add << 20;
            Touch(b); ++dbgSrc;
            return sp.acc < (1 << 20);
        },
        [&](int ci, int cj, int ck) { s.ensure(FloorDiv(ci, B), FloorDiv(cj, B), FloorDiv(ck, B)); });
}

// Whether a spring would still add (an outlet cell's surface is under its head): read-only, the same walk as StepSpring.
// Fluid::Update steps while one does, though every brick sleeps (#645: a dammed river's inflow stopped once the pool
// behind the dam settled, so it never rose to the crest).
bool SpringWants(const Site& s, const Site::Spring& sp) {
    if (sp.scaleQ <= 0 || !sp.running()) return false; // its river is cut upstream (#656), or it rests (#164)
    bool wants = false;
    WalkOutlet(s, sp,
        [&](Brick* b, int i, int ck) { wants = sp.head - (ck + Height(b, i) / 255.0f) > 1.0f / 255.0f; return wants || SpringReach() == 0; },
        [&](int, int, int) { wants = true; }); // its brick is still to come
    return wants;
}

// (#164) Every fluid tick moves the periodic sources' clocks, whether or not a step job runs (all asleep while they rest).
// A resting source owes nothing: acc is cleared, so it starts each burst from zero.
void AdvanceSourceClocks(Site& s, int ticks) {
    for (Site::Spring& sp : s.springs) {
        if (sp.period <= 0) continue;
        sp.phase = (int)(((int64_t)sp.phase + ticks) % sp.period);
        if (!sp.running()) sp.acc = 0;
    }
}

// A source registered within 2 cells of an existing one replaces it (a reload). A periodic one with the same period keeps
// its place in the cycle (#164).
void PutSpring(Site& s, Site::Spring sp) {
    for (Site::Spring& o : s.springs)
        if (abs(o.ci - sp.ci) <= 2 && abs(o.cj - sp.cj) <= 2 && abs(o.ck - sp.ck) <= 2) {
            if (sp.period > 0 && o.period == sp.period) sp.phase = o.phase;
            o = sp;
            return;
        }
    s.springs.push_back(sp);
}

// Levelling: bodies of water joined through full cells communicate. Each body's open surfaces (the
// partial cells and the empty cells over full ones) ease toward one level: its sources' level if it
// has any, else the level its volume fills to.
// A body for the levelling pass: its full cells in search order, each followed by the leaves found beside it.
struct LevelCell { Brick* b; int i; int ck; bool leaf; };
struct LevelBody {
    std::vector<LevelCell> comp;
    bool hasSource = false;
    float srcLevel = -1e9f, srcSurface = 1e9f; // highest source top; lowest partial (surface) source
};
constexpr size_t kLevelMaxCells = 150000; // a search stops there, and what it found is not levelled
inline bool LevelSeen(const Brick* b, int i, long long pass) { return b->lvlPass == pass && ((b->lvlSeen[i >> 6] >> (i & 63)) & 1u); }
// The body of full cells around cell i0 of b0: a breadth-first search through full cells; partial and empty-above
// neighbours are leaves. Marks what it reaches in the bricks' bits and steps through the bricks' neighbour pointers
// (#3511: cell-key hash sets and a brick lookup per cell cost 237 ns a cell, 60-110 ms a pass over a channel cut into a
// lake and 315 ms at 1.3 million cells; 24 ns now).
void LevelCollect(Brick* b0, int i0, long long pass, long long body, LevelBody& out, size_t maxCells = kLevelMaxCells) {
    static std::vector<LevelCell> q; // the search queue (the job's thread only)
    q.clear();
    out.comp.clear(); out.hasSource = false; out.srcLevel = -1e9f; out.srcSurface = 1e9f;
    const uint8_t kind0 = b0->flags[i0] & kKindMask; // a body is all one kind
    auto markSeen = [pass](Brick* b, int i) { if (b->lvlPass != pass) { b->lvlSeen.fill(0); b->lvlPass = pass; } b->lvlSeen[i >> 6] |= 1ull << (i & 63); };
    auto source = [&out](const Brick* b, int i, int ck) {
        const int th = b->shut[i] + b->target[i];
        out.hasSource = true; out.srcLevel = std::max(out.srcLevel, ck + th / 255.0f);
        if (th < 255) out.srcSurface = std::min(out.srcSurface, ck + th / 255.0f);
    };
    q.push_back({ b0, i0, b0->bk * B + i0 / (B * B), false });
    markSeen(b0, i0);
    for (size_t head = 0; head < q.size() && out.comp.size() < maxCells; ++head) {
        const LevelCell c = q[head];
        out.comp.push_back(c);
        if (c.b->flags[c.i] & kSource) source(c.b, c.i, c.ck);
        const int x = c.i % B, y = (c.i / B) % B, z = c.i / (B * B);
        // +x -x +y -y +z -z; Brick::nbr is -x +x -y +y -z +z
        const int at[6] = { x, x, y, y, z, z }, stride[6] = { 1, 1, B, B, B * B, B * B };
        for (int k = 0; k < 6; ++k) {
            const bool up = (k & 1) == 0;
            Brick* nb = c.b; int ni;
            if (up ? at[k] < B - 1 : at[k] > 0) ni = c.i + (up ? stride[k] : -stride[k]);
            else { nb = c.b->nbr[k ^ 1]; ni = c.i + (up ? -1 : 1) * stride[k] * (B - 1); }
            if (!nb || !nb->ready || (nb->flags[ni] & kSolid)) continue;
            if (nb->fill[ni] > 0 && (nb->flags[ni] & kKindMask) != kind0) continue; // the other fluid
            const int nck = c.ck + (k == 4 ? 1 : k == 5 ? -1 : 0);
            if (nb->fill[ni] >= Cap(nb, ni)) {
                if (!LevelSeen(nb, ni, pass)) { markSeen(nb, ni); q.push_back({ nb, ni, nck, false }); }
            } else if (nb->fill[ni] > 0 || k == 4) {
                if (nb->lvlBody != body) { nb->lvlLeaf.fill(0); nb->lvlBody = body; }
                uint64_t& w = nb->lvlLeaf[ni >> 6];
                if (w & (1ull << (ni & 63))) continue;
                w |= 1ull << (ni & 63);
                out.comp.push_back({ nb, ni, nck, true });
                if (nb->flags[ni] & kSource) source(nb, ni, nck);
            }
        }
    }
}

void LevelSite(Site& s) {
    // In metres (W4c: in cells, a quarter-metre channel's sloping surface - more than 7.5 cm end to end - was levelled, moving its
    // water at once instead of the face flows carrying it: a flow meter read a third of the stream). Cells: / CellSize().
    const float kLevelSpread = 0.3f / WaterField::CellSize(), kLevelNear = 0.25f / WaterField::CellSize();
    static long long pass = 0, bodies = 0; // stamps for the bricks' marks (the job's thread only)
    ++pass;
    static LevelBody body;
    typedef LevelCell C;
    for (auto& kv : s.bricks) {
        Brick* b0 = kv.second.get();
        if (!b0->ready || !b0->active) continue;
        for (int i0 = 0; i0 < B3; ++i0) {
            if (b0->fill[i0] < Cap(b0, i0) || (b0->flags[i0] & kSolid)) continue; // full: at its capacity (#454)
            if (LevelSeen(b0, i0, pass)) continue;
            const uint8_t kind0 = b0->flags[i0] & kKindMask; // a body is all one kind
            LevelCollect(b0, i0, pass, ++bodies, body);
            const std::vector<C>& comp = body.comp;
            const bool hasSource = body.hasSource;
            const float srcLevel = body.srcLevel, srcSurface = body.srcSurface;
            if (comp.size() >= kLevelMaxCells) continue;
            // Only bodies whose open surfaces are apart - a U-bend's arms, a flooded chamber under its shaft - are levelled. One
            // surface joined side to side (a step up or down for a slope) is the face flows' to carry: levelling it moved a
            // channel's water at once (W4c: a quarter-metre trench's meter read a third of its stream, the rest teleported).
            {
                std::unordered_map<int64_t, int> leafAt;
                std::vector<int> parent;
                std::vector<std::array<int, 3>> leafPos;
                for (const C& c : comp)
                    if (c.leaf) {
                        const int li = c.i, lx = c.b->bi * B + li % B, ly = c.b->bj * B + (li / B) % B;
                        leafAt.emplace(CellKey(lx, ly, c.ck), (int)parent.size());
                        leafPos.push_back({ lx, ly, c.ck });
                        parent.push_back((int)parent.size());
                    }
                auto root = [&](int a) { while (parent[a] != a) a = parent[a] = parent[parent[a]]; return a; };
                int groups = (int)parent.size();
                for (size_t a = 0; a < leafPos.size(); ++a)
                    for (int dz = -1; dz <= 1; ++dz)
                        for (int dy = -1; dy <= 1; ++dy)
                            for (int dx = -1; dx <= 1; ++dx) {
                                if ((dx != 0) + (dy != 0) + (dz != 0) == 0 || (dx != 0 && dy != 0)) continue; // side, up/down, side +- a layer
                                auto it = leafAt.find(CellKey(leafPos[a][0] + dx, leafPos[a][1] + dy, leafPos[a][2] + dz));
                                if (it == leafAt.end()) continue;
                                const int ra = root((int)a), rb = root(it->second);
                                if (ra != rb) { parent[ra] = rb; --groups; }
                            }
                if (groups <= 1) continue;
                // A surface counts from 1 m^2 (one cell at 1 m, 16 at 0.25 m): a stray wet cell under a lip or a drip is not an
                // arm of a U-bend, and with it the whole trench was levelled.
                const int minLeaves = std::max(1, (int)lroundf(1.0f / (WaterField::CellSize() * WaterField::CellSize())));
                std::unordered_map<int, int> size;
                for (size_t a = 0; a < leafPos.size(); ++a) ++size[root((int)a)];
                int real = 0;
                for (const auto& kv2 : size) real += kv2.second >= minLeaves ? 1 : 0;
                if (real <= 1) continue;
            }
            float lo = 1e9f, hi = -1e9f, vol = 0.0f;
            int kmin = INT32_MAX, kmax = INT32_MIN;
            for (const C& c : comp) {
                vol += c.b->fill[c.i] / 255.0f;
                kmin = std::min(kmin, c.ck); kmax = std::max(kmax, c.ck);
                if (c.leaf) { const float h = c.ck + Height(c.b, c.i) / 255.0f; lo = std::min(lo, h); hi = std::max(hi, h); }
            }
            if (hi < lo) continue; // no open surface (a sealed cave full to the roof)
            float level;
            if (hasSource) {
                level = srcSurface < 1e8f ? srcSurface : srcLevel; // a sloping river: its lowest surface, never overfilling
                if (lo > level - kLevelNear && hi < level + kLevelNear) continue;
            } else {
                if (hi - lo < kLevelSpread) continue;
                float a = (float)kmin, z = (float)kmax + 1.0f;
                for (int it = 0; it < 24; ++it) {
                    const float m = 0.5f * (a + z);
                    float cap = 0.0f;
                    for (const C& c : comp) cap += std::clamp((m - c.ck) * 255.0f - c.b->shut[c.i], 0.0f, (float)Cap(c.b, c.i)) / 255.0f; // the water under level m
                    if (cap < vol) a = m; else z = m;
                }
                level = 0.5f * (a + z);
            }
            // Ease toward the level (30% a pass): a flooded cave rises, a U-bend's arms meet. A body within
            // a few 255ths everywhere is left alone (so it sleeps); otherwise the rounding is carried from
            // cell to cell so a finite body keeps its volume.
            float worst = 0.0f;
            for (const C& c : comp) {
                if (c.b->flags[c.i] & kSource) continue;
                const float want = std::clamp((level - c.ck) * 255.0f - c.b->shut[c.i], 0.0f, (float)Cap(c.b, c.i)), now = c.b->fill[c.i];
                if (hasSource && want <= now) continue; // fed by static water: only raise (a sloping river feeds at several levels)
                worst = std::max(worst, fabsf(want - now));
            }
            if (worst < 6.0f) continue;
            float carry = 0.0f;
            for (const C& c : comp) {
                if (c.b->flags[c.i] & kSource) continue;
                const float want = std::clamp((level - c.ck) * 255.0f - c.b->shut[c.i], 0.0f, (float)Cap(c.b, c.i)), now = c.b->fill[c.i];
                if (hasSource && want <= now) continue;
                const float d = (want - now) * 0.3f + (hasSource ? 0.0f : carry);
                const int di = (int)lroundf(d);
                const int nf = std::clamp((int)now + di, 0, Cap(c.b, c.i));
                carry = d - (float)(nf - (int)now);
                if (nf != c.b->fill[c.i]) { if (nf > 0) TakeKind(c.b, c.i, kind0); c.b->fill[c.i] = (uint8_t)nf; c.b->cpuDirty = true; c.b->hashDirty = true; if (c.b->settled && abs(nf - (int)c.b->check[c.i]) <= 2 * kSettleDiff) c.b->changed = true; else Touch(c.b); ++dbgLevel; } // a resting brick: small levelling nudges do not wake it (#366)
            }
        }
    }
}
// ---------------------------------------------------------------------------------------------
// The job
// ---------------------------------------------------------------------------------------------

Site* SiteFor(uint64_t body, Vector3 c, bool create) {
    Site* best = nullptr;
    float bd = kSiteJoin;
    for (auto& s : sites) {
        if (s->body != body) continue;
        const float d = Vector3Distance(s->origin, c);
        if (d < bd) { bd = d; best = s.get(); }
    }
    if (best || !create) return best;
    auto s = std::make_unique<Site>();
    s->body = body;
    s->index = (int)sites.size();
    const Vector3 up = Vector3Normalize(c);
    s->u = up;
    s->e = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    s->n = Vector3CrossProduct(up, s->e);
    s->origin = { floorf(c.x), floorf(c.y), floorf(c.z) };
    sites.push_back(std::move(s));
    return sites.back().get();
}

// Static water (any kind) within reach of a point: a site is worth starting.
bool StaticWaterNear(const BodyRef& ref, Vector3 c, float r) {
    if (!ref.pf) return false;
    const float sea = ref.pf->seaLevelRadius();
    const Vector3 up = Vector3Normalize(c);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(up, t1);
    const Vector3 offs[9] = { { 0, 0, 0 }, t1, Vector3Negate(t1), t2, Vector3Negate(t2),
                              Vector3Normalize(Vector3Add(t1, t2)), Vector3Normalize(Vector3Subtract(t1, t2)), Vector3Normalize(Vector3Add(Vector3Negate(t1), t2)), Vector3Normalize(Vector3Negate(Vector3Add(t1, t2))) };
    for (const Vector3& o : offs) {
        const Vector3 p = Vector3Add(c, Vector3Scale(o, r + 1.5f));
        const float pl = Vector3Length(p);
        const Vector3 dir = Vector3Scale(p, 1.0f / pl);
        float level = sea;
        const PlanetField::WaterSource ws = ref.pf->waterSourceAt(dir);
        if (ws.kind) level = std::max(level, sea + ws.level);
        if (pl - r - 1.0f < level && ref.pf->radius + ref.pf->elevation(dir) < level + 0.5f) return true;
    }
    return false;
}

bool SiteHasWaterNear(Site& s, Vector3 c, float r) {
    int ci, cj, ck;
    s.cellOf(c, ci, cj, ck);
    const int R = (int)ceilf(r / WaterField::CellSize()) + 2;
    for (int dk = -R; dk <= R; ++dk)
        for (int dj = -R; dj <= R; ++dj)
            for (int di = -R; di <= R; ++di) {
                Brick* b; int i;
                if (s.cell(ci + di, cj + dj, ck + dk, b, i) && b->fill[i] > 0) return true;
            }
    return false;
}

// The bricks around a point exist (new ones queued for classification). reclassify: the ones that exist are classified again,
// keeping their water (a terrain edit changed solidity there); false only makes the missing ones (#1414: a take ran this
// with reclassify on, so every brick in reach went not-ready and the take, which skips those, removed nothing).
void EnsureAround(Site& s, Vector3 c, float r, bool reclassify = true, bool displace = false) {
    int ci, cj, ck;
    s.cellOf(c, ci, cj, ck);
    const int R = (int)ceilf(r / WaterField::CellSize()) + 2;
    for (int bk = FloorDiv(ck - R, B); bk <= FloorDiv(ck + R, B); ++bk)
        for (int bj = FloorDiv(cj - R, B); bj <= FloorDiv(cj + R, B); ++bj)
            for (int bi = FloorDiv(ci - R, B); bi <= FloorDiv(ci + R, B); ++bi)
                if (Brick* b = s.ensure(bi, bj, bk)) {
                    if (reclassify && b->ready) { // reclassify (solidity changed); keep the water
                        b->ready = false; b->hashDirty = true; b->keepFill = true; b->displace = b->displace || displace;
                        if (std::find(s.pending.begin(), s.pending.end(), b) == s.pending.end()) s.pending.push_front(b);
                    }
                }
}

// Ground added into a river's water (a dam, #361): release the reach around it. Its bricks are (re)classified (the river
// cells inside become ordinary water, the downstream edge a sink), and the upstream edge gets springs that add the
// inflow the simulated channel can carry: ~0.25 m^3/s per metre of width (#432: the cellular step has no momentum, so a
// gentle surface barely flows; a river's real discharge, 17 m^3/s on a 10 m river, mounded up and flooded the banks), with a
// head 3 m over the level so a backed-up pool keeps rising until it spills over a low dam. Beyond the reach the river
// stays generated: a pool that rises past the upstream edge shows a step there.
constexpr float kReleaseMetres = 40.0f;
void MaybeRelease(Site& s, const BodyRef& ref, Vector3 c, float r) {
    const PlanetField* pf = ref.pf;
    if (!pf || !pf->rivers()) return;
    const float cl = Vector3Length(c);
    if (cl < 1.0f) return;
    const Vector3 dir = Vector3Scale(c, 1.0f / cl);
    const PlanetField::WaterSource ws = pf->waterSourceAt(dir);
    if (ws.kind != 1) return;                                   // rivers only (lakes and the sea stay as they are)
    const float sea = pf->seaLevelRadius(), level = sea + ws.level;
    if (cl - r > level) return;                                 // the edit is above the water
    int ci, cj, ck;
    s.cellOf(c, ci, cj, ck);
    for (const Site::Release& o : s.releases)
        if ((ci - o.ci) * (ci - o.ci) + (cj - o.cj) * (cj - o.cj) < (int)(o.r * o.r * 0.36f)) return; // already released
    const RiverNetwork::Hit h = pf->rivers()->nearest(dir, 1e4f);
    if (!h.found) return;
    Site::Release rel{ ci, cj, kReleaseMetres / WaterField::CellSize(), c, h.down }; // r in cells
    // The river link just below the reach (#656): its flow follows what the reach lets out.
    rel.piece = pf->rivers()->pieceBeyond(h.piece, c, kReleaseMetres + 5.0f);
    rel.upPiece = h.piece; // the link through the reach: the flow arriving from upstream (a cut further up feeds less, #656)
    s.releases.push_back(rel);
    // The reach's bricks: per brick column, the river's depth under its own level down, 8 m over it up (#645: a reach
    // that climbs upstream - 16 m over its 40 m on seed 42's test river - had no bricks at its upstream edge).
    auto levelZ = [&](Vector3 d, float lv) { return s.heightCells(Vector3Scale(d, sea + lv)); }; // site height (cells)
    const int R = (int)rel.r;
    for (int bj = FloorDiv(cj - R, B); bj <= FloorDiv(cj + R, B); ++bj)
        for (int bi = FloorDiv(ci - R, B); bi <= FloorDiv(ci + R, B); ++bi) {
            float lo = 1e30f, hi = -1e30f; // the river levels over the brick column's corners and middle (else the edit's)
            for (int k = 0; k < 5; ++k) {
                const int x = bi * B + (k == 4 ? B / 2 : (k & 1) * (B - 1)), y = bj * B + (k == 4 ? B / 2 : (k >> 1) * (B - 1));
                const Vector3 md = Vector3Normalize(s.cellCentre(x, y, 0));
                const PlanetField::WaterSource wq = pf->waterSourceAt(md);
                const float z = levelZ(md, wq.kind == 1 ? wq.level : ws.level);
                lo = std::min(lo, z); hi = std::max(hi, z);
            }
            for (int bk = FloorDiv((int)floorf(lo - (h.depth + 3.0f) / WaterField::CellSize()), B); bk <= FloorDiv((int)ceilf(hi + 8.0f / WaterField::CellSize()), B); ++bk)
                if (Brick* b = s.ensure(bi, bj, bk); b && b->ready) {
                    b->ready = false; b->hashDirty = true; b->keepFill = true; b->displace = true; // (MaybeRelease: ground was added)
                    if (std::find(s.pending.begin(), s.pending.end(), b) == s.pending.end()) s.pending.push_front(b);
                }
        }
    int lci, lcj, lck;
    s.cellOf(Vector3Scale(dir, level), lci, lcj, lck);
    // Upstream edge: one ring of river columns behind the edit along the flow, each with a head 3 m over its own level
    // (#645: the edit's level, 16 m under the upstream bed on a climbing reach, held every spring at its head from the start).
    struct Up { int ci, cj, ck; float head; };
    std::vector<Up> up;
    for (int dy = -R; dy <= R; ++dy)
        for (int dx = -R; dx <= R; ++dx) {
            const float d = sqrtf((float)(dx * dx + dy * dy));
            if (d < rel.r - 2.0f || d >= rel.r - 1.0f) continue;
            const Vector3 m = s.cellCentre(ci + dx, cj + dy, lck);
            if (Vector3DotProduct(Vector3Subtract(m, c), rel.down) >= 0.0f) continue;
            const Vector3 md = Vector3Normalize(m);
            const PlanetField::WaterSource wq = pf->waterSourceAt(md);
            if (wq.kind != 1) continue;
            int bci, bcj, bck;
            s.cellOf(Vector3Scale(md, pf->radius + pf->elevation(md)), bci, bcj, bck);
            up.push_back({ ci + dx, cj + dy, bck, levelZ(md, wq.level) + 3.0f / WaterField::CellSize() });
        }
    if (up.empty()) return;
    const float q = std::max(1.0f, std::min({ 0.25f * 2.0f * h.halfWidth, 40.0f, 2.0f * h.halfWidth * h.depth })); // m^3/s (#432)
    s.releases.back().natQm = (int64_t)std::llround((double)q * 1000.0); // milli m^3/s (#4178)
    for (const Up& u : up)
        { const int64_t ps = (int64_t)std::llround((double)(q / (float)up.size() * 255.0f / WaterField::CellVolume() / (20.0f * kSubsteps)) * 1048576.0); s.springs.push_back({ u.ci, u.cj, u.ck, 0, (int32_t)std::min<int64_t>(ps, INT32_MAX), u.head }); s.springs.back().rel = (int)s.releases.size() - 1; }
}

void Ack(uint64_t ticket, long long units) {
    std::lock_guard<std::mutex> lock(cmdMx);
    delivered.push_back({ ticket, units });
}

void ApplyCommand(const Command& c) {
    auto rit = refs.find(c.body);
    if (rit == refs.end()) { // a body gone: its sender hears that nothing moved
        if (c.kind == 5 || (c.kind == 4 && c.packet > 0)) Ack(c.ticket, 0);
        return;
    }
    const BodyRef& ref = rit->second;
    if (c.kind == 0) {
        // A terrain edit: refresh the bricks it reaches; start a site if it opens space by water.
        Site* s = SiteFor(c.body, c.c, false);
        const bool near = (s && SiteHasWaterNear(*s, c.c, c.r)) || StaticWaterNear(ref, c.c, c.r);
        if (!s && !near) return;
        if (!s) s = SiteFor(c.body, c.c, true);
        if (near) {
            EnsureAround(*s, c.c, c.r, true, c.m3 > 0.0f);
            if (c.m3 > 0.0f) MaybeRelease(*s, ref, c.c, c.r); // ground added into a river: release the reach (#361)
        } else {
            // Only bricks that exist: their solidity changed.
            int ci, cj, ck; s->cellOf(c.c, ci, cj, ck);
            const int R = (int)ceilf(c.r / WaterField::CellSize()) + 2;
            for (int bk = FloorDiv(ck - R, B); bk <= FloorDiv(ck + R, B); ++bk)
                for (int bj = FloorDiv(cj - R, B); bj <= FloorDiv(cj + R, B); ++bj)
                    for (int bi = FloorDiv(ci - R, B); bi <= FloorDiv(ci + R, B); ++bi)
                        if (Brick* b = s->find(bi, bj, bk); b && b->ready) { b->ready = false; b->hashDirty = true; b->keepFill = true; b->displace = b->displace || c.m3 > 0.0f; s->pending.push_front(b); }
        }
        return;
    }
    if (c.kind == 4) {
        // (#4176) Hand-over to S0: once every brick of the body is classified (as a pour waits).
        for (const auto& s : sites)
            if (s->body == c.body && !s->pending.empty()) { std::lock_guard<std::mutex> lock(cmdMx); commands.push_back(c); return; }
        std::map<int, Fluid::Handed> moved; // by column key, so the order is no hash map's
        // (#6047) whole packets per key: the first pass counts, so that each key gives a multiple of the packet
        std::map<int, long long> left;
        auto each = [&](auto&& fn) {
            for (const auto& s : sites) {
                if (s->body != c.body) continue;
                for (const auto& kv : s->bricks) {
                    Brick& b = *kv.second;
                    if (!b.ready) continue;
                    for (int i = 0; i < B3; ++i) {
                        if (b.fill[i] == 0 || (b.flags[i] & (kSolid | kSource | kSink)) || CellKind(b.flags[i]) != 0) continue;
                        const Vector3 at = s->cellCentre(b.bi * B + i % B, b.bj * B + i / B % B, b.bk * B + i / (B * B));
                        const int key = c.column(at);
                        if (key >= 0) fn(b, i, key, at);
                    }
                }
            }
        };
        if (c.packet > 0) {
            each([&](Brick& b, int i, int key, Vector3) { left[key] += b.fill[i]; });
            long long room = c.limit / c.packet * c.packet;
            for (auto& [key, units] : left) {
                units = std::min(units / c.packet * c.packet, room);
                room -= units;
            }
        }
        long long total = 0;
        each([&](Brick& b, int i, int key, Vector3 at) {
            long long t = b.fill[i];
            if (c.packet > 0) {
                t = std::min(t, left[key]);
                left[key] -= t;
            }
            if (t <= 0) return;
            Fluid::Handed& h = moved[key];
            h = { c.body, c.tag, key, at, h.units + t };
            total += t;
            ledgerUnits[kLedgerTaken] += t;
            b.fill[i] = (uint8_t)(b.fill[i] - t);
            b.cpuDirty = true;
            Touch(&b);
        });
        std::lock_guard<std::mutex> lock(cmdMx);
        for (const auto& kv : moved) handedOver.push_back(kv.second);
        if (c.packet > 0) delivered.push_back({ c.ticket, total });
        return;
    }
    if (c.kind == 5) {
        // (#6047) S0's water at its window's edge into the 1 x 1 m column on c.c (4 x 4 cells of 0.25 m).
        Site* s = SiteFor(c.body, c.c, true);
        int ci, cj, ck;
        s->cellOf(c.c, ci, cj, ck);
        Brick* b; int i;
        if (!s->cell(ci, cj, ck, b, i)) { EnsureAround(*s, c.c, 1.0f); std::lock_guard<std::mutex> lock(cmdMx); commands.push_back(c); return; } // after classification
        const int side = std::max(1, (int)lroundf(1.0f / WaterField::CellSize())), layers = (int)ceilf(6.0f / WaterField::CellSize());
        auto each = [&](auto&& fn) {
            for (int k = 0; k < layers; ++k)
                for (int dj = -side / 2; dj < side - side / 2; ++dj)
                    for (int di = -side / 2; di < side - side / 2; ++di) {
                        Brick* b; int i;
                        if (!s->cell(ci + di, cj + dj, ck + k, b, i) || (b->flags[i] & (kSolid | kSource | kSink))) continue;
                        if (b->fill[i] > 0 && CellKind(b->flags[i]) != 0) continue;
                        fn(b, i);
                    }
        };
        long long room = 0;
        each([&](Brick* b, int i) { room += std::max(0, Cap(b, i) - b->fill[i]); });
        const long long placed = std::min(c.units, room) / c.packet * c.packet;
        long long left = placed;
        each([&](Brick* b, int i) {
            const int add = (int)std::min<long long>(left, std::max(0, Cap(b, i) - b->fill[i]));
            if (add <= 0) return;
            TakeKind(b, i, 0);
            b->fill[i] = (uint8_t)(b->fill[i] + add);
            b->cpuDirty = true;
            left -= add;
            ledgerUnits[kLedgerPoured] += add;
            Touch(b);
        });
        Ack(c.ticket, placed);
        return;
    }
    if (c.kind == 3) {
        // A source (spring, seep): rate c.r m^3/s, head c.head m above the point. One per cell.
        Site* s = SiteFor(c.body, c.c, true);
        int ci, cj, ck;
        s->cellOf(c.c, ci, cj, ck);
        const float fz = s->heightCells(c.c);
        const int64_t ps = (int64_t)std::llround((double)(c.r * 255.0f / WaterField::CellVolume() / (20.0f * kSubsteps)) * 1048576.0);
        Site::Spring sp{ ci, cj, ck, std::clamp(c.fluid, 0, 7), (int32_t)std::min<int64_t>(ps, INT32_MAX), fz + c.head / WaterField::CellSize() };
        sp.period = c.period; sp.on = c.on; sp.phase = c.period > 0 ? c.offset % c.period : 0;
        PutSpring(*s, sp);
        EnsureAround(*s, c.c, 2.0f);
        return;
    }
    Site* s = SiteFor(c.body, c.c, true);
    int ci, cj, ck;
    s->cellOf(c.c, ci, cj, ck);
    if (c.kind == 2) {
        // Pour: into the open cells at or above the point, layer by layer up to 6 m, over a ~1 m footprint (W4c #642: one
        // column of quarter-metre cells held a tenth of a bucket).
        float left = c.m3 * 255.0f / WaterField::CellVolume();
        Brick* b; int i;
        if (!s->cell(ci, cj, ck, b, i)) { EnsureAround(*s, c.c, 1.0f); std::lock_guard<std::mutex> lock(cmdMx); commands.push_back(c); return; } // after classification
        // A full footprint widens (to 4x) before any water is given up (#766: the rest was dropped silently, and Pour had
        // already reported it poured); whatever still finds no room is counted (PourDropped).
        const int hw0 = (int)(0.5f / WaterField::CellSize()), layers = (int)ceilf(6.0f / WaterField::CellSize()); // half-width (cells), layers
        for (int hw = hw0, ring = 0; ring < 4 && left > 0.0f; ++ring, hw = std::max(hw + 1, hw * 2))
            for (int k = 0; k < layers && left > 0.0f; ++k)
                for (int dj = -hw; dj <= hw && left > 0.0f; ++dj)
                    for (int di = -hw; di <= hw && left > 0.0f; ++di) {
                        if (!s->cell(ci + di, cj + dj, ck + k, b, i)) continue;
                        if (b->flags[i] & kSolid) continue;
                        if (b->fill[i] > 0 && CellKind(b->flags[i]) != c.fluid) continue; // another fluid: spill past it
                        TakeKind(b, i, (uint8_t)(c.fluid << kKindShift));
                        const int add = (int)std::min(left, (float)std::max(0, Cap(b, i) - b->fill[i]));
                        if (add <= 0) continue;
                        b->fill[i] = (uint8_t)(b->fill[i] + add);
                        
                        b->cpuDirty = true;
                        left -= add;
                        ledgerUnits[kLedgerPoured] += add;
                        Touch(b);
                    }
        if (left > 0.0f) pourDroppedUnits += (long long)left;
        return;
    }
    // Take: from the wettest cells within the radius (sources are free: they refill).
    float want = c.m3 * 255.0f / WaterField::CellVolume();
    const int R = (int)ceilf(c.r / WaterField::CellSize());
    EnsureAround(*s, c.c, c.r, false); // (#1414) the bricks in reach as they are: a take changes no solidity
    // (#1677) Not classified yet: again after classification, as a pour does (it removed nothing while Take had already
    // reported the water taken: a free first scoop from an untouched pond).
    { Brick* b0; int i0; if (!s->cell(ci, cj, ck, b0, i0)) { std::lock_guard<std::mutex> lock(cmdMx); commands.push_back(c); return; } }
    if (c.seq) takesApplied.push_back(c.seq);
    for (int dk = R; dk >= -R && want > 0.0f; --dk)
        for (int dj = -R; dj <= R && want > 0.0f; ++dj)
            for (int di = -R; di <= R && want > 0.0f; ++di) {
                Brick* b; int i;
                if (!s->cell(ci + di, cj + dj, ck + dk, b, i) || b->fill[i] == 0) continue;
                if (CellKind(b->flags[i]) != c.fluid) continue; // only the asked-for fluid
                const int t = (int)std::min(want, (float)b->fill[i]);
                // Infinite water gives without running out (Plan 4: sea, rivers and large lakes are infinite): a source, or a
                // released river reach (#1414: with takes really removing water, a pump at a river's edge drained the reach's
                // cells there faster than the river refilled them and ran dry after 0.6 m^3; finite ponds drain as they should).
                // Only the river's own water is free in a released reach (#1678): its brick flag covered every cell and fluid in
                // it, so oil or a pit's water there never ran out.
                bool infinite = (b->flags[i] & kSource) != 0;
                if (!infinite && b->reach && c.fluid == 0)
                    for (const Site::Release& rel : s->releases) {
                        const float dx = (float)(ci + di - rel.ci), dy = (float)(cj + dj - rel.cj);
                        if (dx * dx + dy * dy < rel.r * rel.r) { infinite = true; break; }
                    }
                if (!infinite) { b->fill[i] = (uint8_t)(b->fill[i] - t); b->cpuDirty = true; b->hashDirty = true; }
                ledgerUnits[infinite ? kLedgerTakenFree : kLedgerTaken] += t;
                want -= t;
                Touch(b);
            }
}

// Water displaced by ground added into wet cells (#3394, user 2026-12-09: "Displaced into neighboring cells"). Classify lists
// what each cell gave up (Brick::lost); the step job moves it into open cells beside and above. Water that fits nowhere within
// reach is counted under the ledger's `displaced`, so volume = what was there - displaced, in whole fill units.
constexpr int kDisplaceUp = 64;     // cells scanned upward in a column (16 m of 0.25 m cells): a deep pool's surface is reached
constexpr int kDisplaceSide = 3;    // columns beside, by distance |dx| + |dy| <= this
void CollectLost(Site& s, Brick& b) {
    b.hashDirty = true;
    for (const Brick::Lost& l : b.lost)
        s.owed.push_back({ b.bi * B + l.cell % B, b.bj * B + l.cell / B % B, b.bk * B + l.cell / (B * B), l.units, l.kind });
    b.lost.clear();
}
// Places the owed water; returns the fill units that found no room (also added to the ledger). Order is fixed: columns by
// (cj, ci, kind), the own column first and then the ring of columns nearer to farther (dx, then dy), each upward from the
// lowest lost cell - never a hash order, so hosts and saves agree.
long long PlaceOwed(Site& s) {
    std::sort(s.owed.begin(), s.owed.end(), [](const Site::Owed& a, const Site::Owed& b) {
        return std::tie(a.cj, a.ci, a.kind, a.ck) < std::tie(b.cj, b.ci, b.kind, b.ck); });
    static std::vector<std::pair<int, int>> ring;
    if (ring.empty()) {
        for (int r = 0; r <= kDisplaceSide; ++r)
            for (int dx = -r; dx <= r; ++dx)
                for (int dy = -r; dy <= r; ++dy)
                    if (abs(dx) + abs(dy) == r) ring.push_back({ dx, dy });
    }
    long long unplaced = 0;
    for (size_t g = 0; g < s.owed.size();) {
        size_t e = g; long long left = 0;
        const Site::Owed first = s.owed[g];
        for (; e < s.owed.size() && s.owed[e].ci == first.ci && s.owed[e].cj == first.cj && s.owed[e].kind == first.kind; ++e) left += s.owed[e].units;
        for (size_t k = 0; k < ring.size() && left > 0; ++k)
            for (int dz = 0; dz < kDisplaceUp && left > 0; ++dz) {
                Brick* b; int i;
                if (!s.cell(first.ci + ring[k].first, first.cj + ring[k].second, first.ck + dz, b, i)) continue;
                if (b->flags[i] & (kSolid | kSource | kSink)) continue; // ground; held at their level / deleted by the kernel
                if (b->fill[i] > 0 && CellKind(b->flags[i]) != first.kind) continue; // kinds never mix
                const int add = (int)std::min<long long>(left, std::max(0, Cap(b, i) - b->fill[i]));
                if (add <= 0) continue;
                TakeKind(b, i, (uint8_t)(first.kind << kKindShift));
                b->fill[i] = (uint8_t)(b->fill[i] + add);
                
                b->cpuDirty = true; b->hashDirty = true;
                left -= add;
                Touch(b);
            }
        unplaced += left;
        g = e;
    }
    s.owed.clear();
    ledgerUnits[kLedgerDisplaced] += unplaced;
    return unplaced;
}

// The commands a tick's job applies, taken on the main thread as it launches the job (#814): the job took them itself
// when a worker started it, so a pour issued the same frame landed in this tick or the next by thread timing, and two
// identical runs drifted apart.
// ---------------------------------------------------------------------------------------------
// The water surface's tiles (#3450, phase 1 of #3449; RAYLIBGAME_WATER_HF=1, default off). Nothing is drawn from them yet.
//
// A tile holds one brick's 16 x 16 column records (FluidKernel::ColumnRecord: bed, surface, kind, class) with each column's
// current, for the last write and the one before it, so a later phase can blend between two ticks. A brick takes a tile when
// it first has a simple column and gives it back when it holds no water.
//
// One feeder: the publish computes the records from the CPU's cells for every brick whose cells (or those of the brick over or
// under it) changed, and queues an upload. (Until #4907 a GPU flow pack also wrote tiles; the GPU fluid step is deleted.)
// TilesSync (main thread, before the tick's step) uploads the queue.
//
// The buffer, kTileWords uint32 a tile: [0, 512) the previous write (per column: record, current as the flow pack packs
// it), [512, 1024) the current one, [1024] the tick that wrote it, [1025, 1031) the tiles of the six face neighbours
// (-x +x -y +y -z +z, kNoTile: none), [1031] unused.
// ---------------------------------------------------------------------------------------------
inline bool TilesOn() { static const bool on = EnvFlag("RAYLIBGAME_WATER_HF"); return on; }
using Fluid::kTileWords; using Fluid::kTileCur; using Fluid::kTileTick; using Fluid::kTileNbr; // fluid.h; water_surface.vs
constexpr int kTilesStart = 1024, kTilesMax = 4096; // GUESS (user, 2026-12-10): 1024 tiles = 16,000 m^2 of water surface, doubling to 4096
using Fluid::kNoTile;
struct TileStore {
    // The height surface's draw list (#3451, Fluid::GetSurfaceTiles): the tiles that hold a brick, rebuilt by TilesSync when
    // a tile was handed out or given back (drawDirty). Main thread only.
    std::vector<Fluid::SurfaceTile> draw;
    bool drawDirty = false;
    std::vector<Brick*> owner;        // tile -> its brick (nullptr: free); the size is the capacity
    std::vector<int> freeTiles;       // handed out from the back
    int used = 0;
    std::vector<Brick*> feed;         // bricks whose records wait for an upload (Brick::tileFeed)
    std::vector<int> headDirty;       // tiles whose neighbour words changed
    std::vector<uint8_t> headQueued;  // per tile: in headDirty
    int bufTiles = 0;                 // tiles the buffer (fluid_tilebuf.h) holds (0: not made)
    uint32_t tick = 0;                // stamped on the tiles written this tick
    double syncTime = 0.0;            // SimTime() of the last sync, and the seconds since the one before (phase 3's blend, Fluid::SurfaceBlend)
    double syncSeconds = 0.0;
    // Fluid::GetTileStats
    long long refused = 0, syncs = 0, upBytes = 0, upTiles = 0;
    long long checks = 0, checkedTiles = 0, checkedColumns = 0, checkedSimple = 0, checkedComplex = 0, mismatches = 0;
    long long handFlips = 0;          // (#3453) columns whose hand-over bit changed
} T;

inline void TileHeadDirty(int t) { if (!T.headQueued[t]) { T.headQueued[t] = 1; T.headDirty.push_back(t); } }
inline void TileNeighboursDirty(const Brick& b) { for (const Brick* o : b.nbr) if (o && o->tile >= 0) TileHeadDirty(o->tile); }

// A tile for a brick; false when the store is full (the brick stays on the marched mesh: nothing disappears).
bool TileAlloc(Brick& b) {
    if (T.freeTiles.empty()) {
        const int cap = (int)T.owner.size();
        if (cap >= kTilesMax) { ++T.refused; return false; }
        const int grown = cap ? cap * 2 : kTilesStart;
        T.owner.resize(grown, nullptr); T.headQueued.resize(grown, 0);
        for (int t = grown - 1; t >= cap; --t) T.freeTiles.push_back(t); // the lowest first
    }
    const int t = T.freeTiles.back(); T.freeTiles.pop_back();
    T.owner[t] = &b; b.tile = t; b.tileNew = true; ++T.used;
    TileHeadDirty(t); TileNeighboursDirty(b);
    T.drawDirty = true;
    return true;
}
void TileRelease(Brick& b) {
    T.owner[b.tile] = nullptr; T.freeTiles.push_back(b.tile); --T.used;
    b.tile = -1; b.tileNew = false;
    TileNeighboursDirty(b);
    T.drawDirty = true;
}

// The CPU feeder's records of one brick, from the CPU's cells and those of the ready bricks over and under it.
void BrickRecords(Brick& b) {
    const Brick* up = b.nbr[5] && b.nbr[5]->ready ? b.nbr[5] : nullptr;
    const Brick* down = b.nbr[4] && b.nbr[4]->ready ? b.nbr[4] : nullptr;
    const auto word = [](const Brick* o, int i) { return (uint32_t)o->fill[i] | ((uint32_t)o->flags[i] << 8) | ((uint32_t)o->shut[i] << 24); };
    const int filmMin = WaterField::FilmMinFill();
    b.rec.resize(256);
    b.recSimple = b.recWet = 0;
    for (int col = 0; col < 256; ++col) {
        uint32_t c[16];
        for (int z = 0; z < B; ++z) c[z] = word(&b, col + B * B * z);
        const uint32_t r = FluidKernel::ColumnRecord(c, up ? word(up, col) : FluidKernel::kNoCell, down ? word(down, col + B * B * (B - 1)) : FluidKernel::kNoCell, filmMin);
        b.rec[col] = r;
        b.recSimple += FluidKernel::ColClass(r) == FluidKernel::kColSimple ? 1 : 0;
        b.recWet += r != 0u ? 1 : 0;
    }
}

// After a publish computed a brick's records (the step job, in brick order): its tile is handed out or given back, and the
// records are queued for upload unless the GPU's own are at least as new.
void TileAfterRecords(Brick& b) {
    if (b.tile < 0 && b.recSimple > 0) TileAlloc(b);
    else if (b.tile >= 0 && b.recWet == 0) TileRelease(b);
    if (b.tile < 0) return;
    if (!b.tileFeed) { b.tileFeed = true; T.feed.push_back(&b); }
}

// Main thread, once a tick before the step (no job running): the tile buffer is made or grown, and the queued neighbour
// words and CPU records go up. Without compute (a headless server) there is no buffer: the records stay on the bricks.
void TilesSync() {
    T.tick = (uint32_t)diagTicks.load();
    const double now = SimTime();
    if (T.syncTime > 0.0) { // a running mean of the interval (frames land ticks 17 and 33 ms apart at 60 FPS); a pause or a hitch is not a long blend
        const double dt = std::clamp(now - T.syncTime, 0.5 * kTickSeconds, 0.25);
        T.syncSeconds = T.syncSeconds > 0.0 ? 0.75 * T.syncSeconds + 0.25 * dt : dt;
    }
    T.syncTime = now;
    if (T.owner.empty()) return;
    ++T.syncs;
    if (!FluidTileBuffer::Available()) {
        for (Brick* b : T.feed) b->tileFeed = false;
        T.feed.clear();
        for (int t : T.headDirty) T.headQueued[t] = 0;
        T.headDirty.clear();
        return;
    }
    const int cap = (int)T.owner.size();
    if (T.bufTiles < cap) { // made, or grown: the old tiles are copied, the new ones start empty with no neighbours
        const size_t tileBytes = (size_t)kTileWords * 4;
        std::vector<uint32_t> init((size_t)(cap - T.bufTiles) * kTileWords, 0u);
        for (int t = 0; t < cap - T.bufTiles; ++t) for (int f = 0; f < 6; ++f) init[(size_t)t * kTileWords + kTileNbr + f] = kNoTile;
        FluidTileBuffer::Grow((unsigned)(T.bufTiles * tileBytes), (unsigned)(cap * tileBytes), init.data());
        T.bufTiles = cap;
    }
    for (int t : T.headDirty) {
        T.headQueued[t] = 0;
        const Brick* b = T.owner[t];
        if (!b) continue;
        uint32_t nb[6];
        for (int f = 0; f < 6; ++f) nb[f] = b->nbr[f] && b->nbr[f]->tile >= 0 ? (uint32_t)b->nbr[f]->tile : kNoTile;
        FluidTileBuffer::Upload(nb, sizeof nb, (unsigned)((t * kTileWords + kTileNbr) * 4));
        T.upBytes += sizeof nb;
    }
    T.headDirty.clear();
    for (Brick* b : T.feed) {
        b->tileFeed = false;
        if (b->tile < 0 || b->rec.size() != 256) continue;
        static uint32_t words[kTileCur + 1]; // the records with their currents, then the tick: contiguous in the tile
        for (int c = 0; c < 256; ++c) {
            words[2 * c] = b->rec[c];
            words[2 * c + 1] = b->colFlow.size() == 512 ? ((uint32_t)(uint16_t)b->colFlow[2 * c] | ((uint32_t)(uint16_t)b->colFlow[2 * c + 1] << 16)) : 0u;
        }
        words[kTileCur] = T.tick;
        const unsigned at = (unsigned)(b->tile * kTileWords * 4), half = kTileCur * 4;
        if (b->tileNew) { FluidTileBuffer::Upload(words, half, at); T.upBytes += half; } // a fresh tile has no history: previous = current
        else { // the tile's last write becomes its previous one, on the GPU
            FluidTileBuffer::CopyWithin(at + half, at, half);
        }
        FluidTileBuffer::Upload(words, half + 4, at + half);
        T.upBytes += half + 4;
        ++T.upTiles;
        b->tileNew = false;
    }
    T.feed.clear();
    // The height surface's draw list (#3451): after the uploads above, so every listed tile holds its brick's records and
    // its neighbour words. A brick's low corner is worked out in doubles (the site's origin is whole metres, exact in float).
    if (T.drawDirty && Fluid::SurfaceDrawOn()) {
        T.drawDirty = false;
        T.draw.clear();
        const double side = (double)B * (double)WaterField::CellSize();
        for (const auto& s : sites)
            for (const auto& kv : s->bricks) {
                const Brick& b = *kv.second;
                if (b.tile < 0 || b.tile >= T.bufTiles) continue;
                Fluid::SurfaceTile d;
                d.tile = b.tile; d.body = s->body;
                d.e = s->e; d.n = s->n; d.u = s->u;
                d.origin = DVec3((double)s->origin.x + ((double)s->e.x * b.bi + (double)s->n.x * b.bj + (double)s->u.x * b.bk) * side,
                                 (double)s->origin.y + ((double)s->e.y * b.bi + (double)s->n.y * b.bj + (double)s->u.y * b.bk) * side,
                                 (double)s->origin.z + ((double)s->e.z * b.bi + (double)s->n.z * b.bj + (double)s->u.z * b.bk) * side);
                T.draw.push_back(d);
            }
    }
}

// Tests (RAYLIBGAME_WATER_HF_CHECK=1, in lockstep; scenario fluid/column-records): the rule "GPU and C++ column records are
// equal". Every tick, after the sync and before the step, the tile buffer is downloaded and each tile's current records are
// compared with the C++ records of its brick: in lockstep the CPU's cells are the GPU's, so the tiles the last dispatch's
// flow pack wrote must equal them word for word, and so must the uploaded ones (the upload path).
void TilesCheck() {
    if (T.bufTiles <= 0) return;
    static std::vector<uint32_t> all;
    all.resize((size_t)T.bufTiles * kTileWords);
    FluidTileBuffer::Download(all.data(), (unsigned)(all.size() * 4));
    ++T.checks;
    for (int t = 0; t < T.bufTiles; ++t) {
        const Brick* b = T.owner[t];
        if (!b || b->rec.size() != 256) continue;
        const uint32_t* tw = &all[(size_t)t * kTileWords];
        ++T.checkedTiles;
        for (int c = 0; c < 256; ++c) {
            const uint32_t gpu = tw[kTileCur + 2 * c], cpu = b->rec[c];
            ++T.checkedColumns;
            T.checkedSimple += FluidKernel::ColClass(cpu) == FluidKernel::kColSimple ? 1 : 0;
            T.checkedComplex += FluidKernel::ColClass(cpu) == FluidKernel::kColComplex ? 1 : 0;
            if (gpu == cpu) continue;
            if (++T.mismatches <= 16)
                printf("fluid tiles: MISMATCH tick %u brick %d,%d,%d column %d,%d: tile %08x (surface %d bed %d kind %d class %u), C++ %08x (surface %d bed %d kind %d class %u); stamp %u\n",
                       T.tick, b->bi, b->bj, b->bk, c % B, c / B, gpu, FluidKernel::ColSurface(gpu), FluidKernel::ColBed(gpu), FluidKernel::ColKind(gpu), FluidKernel::ColClass(gpu),
                       cpu, FluidKernel::ColSurface(cpu), FluidKernel::ColBed(cpu), FluidKernel::ColKind(cpu), FluidKernel::ColClass(cpu), tw[kTileTick]);
        }
    }
}

// A new world or a load: every tile and the buffer go (the bricks holding them go with their sites).
void TilesReset() {
    T.owner.clear(); T.freeTiles.clear(); T.headQueued.clear(); T.headDirty.clear(); T.feed.clear();
    T.draw.clear(); T.drawDirty = false;
    T.used = 0;
    FluidTileBuffer::Destroy();
    T.bufTiles = 0;
}

std::vector<Command> jobCommands;

int jobClassified = 0; double jobClassifyMs = 0.0; // (#3511) the last job's classification: bricks, wall ms (the stats)

// (#472) COW of a site's brick map: the first published brick copies prevMap (null: new site); later ones reuse owned.
std::shared_ptr<WaterField::SiteMap> PublishSiteMap(WaterField::Site& ps, const WaterField::SiteMap* prevMap,
                                                    std::shared_ptr<WaterField::SiteMap>& owned) {
    if (owned) return owned;
    owned = std::make_shared<WaterField::SiteMap>();
    if (prevMap && ps.bricks.get() == prevMap) *owned = *prevMap;
    ps.bricks = owned;
    return owned;
}

void RunJob() {
    const auto t0 = std::chrono::steady_clock::now();
    jobClassified = 0; jobClassifyMs = 0.0;
    std::lock_guard<std::mutex> lock(simMx);
    std::vector<Command> cmds;
    cmds.swap(jobCommands);
    for (const Command& c : cmds) ApplyCommand(c);
    // Classify queued bricks, in parallel on the worker pool (each costs ~4k density samples, a few ms):
    // this job waits for them, so nothing else touches the site meanwhile.
    struct Work { Site* s; Brick* b; const BodyRef* ref; uint8_t faces = 0; };
    std::vector<Work> work;
    int queued = 0;
    for (const auto& s : sites) queued += (int)s->pending.size();
    const int pace = InitPace(queued);
    for (auto& s : sites) {
        auto rit = refs.find(s->body);
        if (rit == refs.end()) continue;
        while (!s->pending.empty() && (int)work.size() < pace) {
            Brick* b = s->pending.front(); s->pending.pop_front();
            if (b->ready) continue;
            bool dup = false;
            for (const Work& w : work) dup = dup || w.b == b;
            if (!dup) work.push_back({ s.get(), b, &rit->second, 0 });
        }
    }
    if (!work.empty()) {
        const auto tc0 = std::chrono::steady_clock::now();
        ParallelParts(WorldJobs(), (int)work.size(), [&work](int k) { Work& w = work[k]; Classify(*w.s, *w.b, *w.ref, w.faces); },
                      -3.0f, JobTag::Fluid); // this thread takes its share; no hang with one worker (#1671)
        // (#3511) What this job spent classifying (wall time, for the stats: tests judge the step without it; no sim decision).
        jobClassified = (int)work.size();
        jobClassifyMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tc0).count();
        static const int d[6][3] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };
        for (Work& w : work) CollectLost(*w.s, *w.b);
        // Displaced water goes into neighbouring cells once the site's bricks are all classified (#3394).
        for (auto& s : sites) if (!s->owed.empty() && s->pending.empty()) PlaceOwed(*s);
        for (Work& w : work) {
            for (Brick* o : w.b->nbr) if (o) Touch(o); // neighbours wake: water may now flow in or out
            // A pond's water at a face: the brick next to it holds more of the pond (#360: it joins whole).
            for (int f = 0; f < 6; ++f)
                if ((w.faces & (1 << f)) && !w.s->ensure(w.b->bi + d[f][0], w.b->bj + d[f][1], w.b->bk + d[f][2])) PinPondFace(*w.b, f);
        }
    }
    // CPU steps: kSubsteps per 50 ms on average (spring rates assume it), whatever the tick (#366: ticks every 25 ms).
    static double stepAcc = 0.0;
    stepAcc += kSubsteps * (kTickSeconds / 0.05);
    int n = (int)stepAcc; stepAcc -= n;
    n *= std::max(1, speed.load()) * gTickMul;
    for (int k = 0; k < n; ++k) {
        ++stepCount;
        for (auto& s : sites) for (Site::Spring& sp : s->springs) StepSpring(*s, sp); // the cells: CpuTick below
        static const bool levelOff = getenv("RAYLIBGAME_FLUID_LEVEL") && atoi(getenv("RAYLIBGAME_FLUID_LEVEL")) == 0; // A/B: no levelling pass
        if (!levelOff && stepCount % LevelEvery() == 0) for (auto& s : sites) LevelSite(*s);
    }
    // The step, at 120 substeps a second.
    CpuTick((int)lround(2 * kSubsteps * (kTickSeconds / 0.05)) * std::max(1, speed.load()) * gTickMul);
    const auto t1 = std::chrono::steady_clock::now();
    // Publish: a new snapshot of the water field (waterfield.h) sharing every unchanged brick; the changed bricks'
    // bounds go out with it, so the chunks there redraw their water (the chunk mesher draws all fluid, #360).
    Fluid::Stats st;
    const WaterField::SnapshotPtr prev = WaterField::Current();
    std::shared_ptr<WaterField::Snapshot> snap;
    std::vector<WaterField::Dirty> dirty;
    // Per brick on the workers (#676: one thread took ~26 ms a tick over 3500 quarter-metre bricks): its counts, settling,
    // easing, film hold and - when it changed - its published copy and the cells to redraw. Each touches only its own brick;
    // the sums, the snapshot and the redraw boxes are merged in order below.
    struct PubOut {
        Site* s; int64_t key; Brick* b;
        std::shared_ptr<WaterField::Brick> pb;
        int box[8][7]; int boxes = 0; // per 8^3 octant: cell range (x0 y0 z0 x1 y1 z1, brick-local) and the largest change
        bool settledNow = false, flip = false;
        bool records = false; // its column records were computed this publish (#3450)
        bool handFlip = false; int flipBox[4] = {}; // (#3453) columns the height surface took or gave back this publish: their x0 y0 x1 y1 (the chunks there redraw their flags)
        std::string diag; // (#3895) RAYLIBGAME_FLUID_DIAG lines for this brick (empty when off)
        std::array<uint64_t, 4> wetAbove{}; // (#5528) thinning pass: columns with water in the brick above's bottom row
    };
    static std::vector<PubOut> outs;
    outs.clear();
    for (auto& s : sites) {
        ++st.sites;
        for (auto& kv : s->bricks) {
            ++st.bricks;
            if (kv.second->ready) outs.push_back({ s.get(), kv.first, kv.second.get() });
        }
    }
    const bool filmDry = gFilmDryDue.exchange(false); // (#454) this publish dries sleeping bricks' specks (Update sets it every 2 s)
    const bool filmThin = filmDry && ++gDryPasses % kFilmThinEvery == 0; // (#1944) gDryPasses: the job's; GPU and CPU count the same passes // and every 20 s thins their films a unit
    static const bool fluidDiag = EnvFlag("RAYLIBGAME_FLUID_DIAG"); // (#3895) what holds leftover water; off by default
    const bool headless = gPublishHeadless >= 0 ? gPublishHeadless != 0 : Headless(); // (#4907) tests force it; a server draws nothing
    auto publishBrick = [&](PubOut& out) {
            Brick& b = *out.b;
            // (#454) Films dry in sleeping bricks too: a film under the spread limit never moves, and the kernels' evaporation
            // only reaches awake bricks - one asleep after 2-3 s kept its films on a slope for good
            // ("water clings to slopes as a thin film after all water has flowed away"). Here: every 2 s resting specks of 2 or
            // less go, every 20 s films and shallow puddles on the ground lose a unit (#1944). Deeper pools stay.
            static const bool noEvap = EnvFlag("RAYLIBGAME_FLUID_NOEVAP"); // (tests: water accounting)
            static const bool soilSoak = EnvFlag("RAYLIBGAME_SOAK"); // (#3681) off: films dry as before
            if (fluidDiag) FluidDiagBrick(b, filmThin, out.diag); // (#3895) before the dry pass: the gates see the fill it sees
            if (!b.active && !noEvap && filmDry) {
                bool dried = false;
                const int shallowUnits = (int)(kPuddleDryDepth * 255.0f / WaterField::CellSize()); // (#1944)
                // (#4882) Exact skip: the loop below only acts on a wet, non-solid, non-source cell that is a film (fill under its kind's
                // minSpread) or, on a thinning pass, under shallowUnits. The last recount holds the least such fill per kind; with the
                // brick unchanged since (no changed, no host write pending) nothing can dry and the 4096-cell walk is skipped.
                bool mayDry = true;
                if (b.thinSet && b.statSet && !b.changed && !b.cpuDirty && !gFilmDryNoSkip) {
                    mayDry = false;
                    for (int k = 0; k < 8 && !mayDry; ++k)
                        mayDry = b.statMinFill[k] < kindMinSpread[k] || (filmThin && b.statMinFill[k] < shallowUnits);
                }
                if (mayDry) ++gFilmDryScanned; else ++gFilmDrySkipped;
                for (int z = 0; mayDry && z < B; ++z)
                    for (int y = 0; y < B; ++y)
                        for (int x = 0; x < B; ++x) {
                            const int i = Idx(x, y, z), f = b.fill[i];
                            if (f == 0 || (b.flags[i] & (kSolid | kSource))) continue;
                            const bool film = f < kindMinSpread[CellKind(b.flags[i])];
                            const bool soilCell = soilSoak && ((b.soil[i >> 6] >> (i & 63)) & 1) != 0; // (#3681) ground is soft soil
                            if (!film && (!filmThin || f >= shallowUnits)) continue; // a pool: stays
                            const bool ground = b.shut[i] > 0 || (z > 0 ? (b.flags[Idx(x, y, z - 1)] & kSolid) != 0
                                                                        : b.nbr[4] && (b.nbr[4]->flags[Idx(x, y, B - 1)] & kSolid) != 0);
                            if (!ground || !DryStep(f, filmThin, soilCell)) continue;
                            if (!film && (z + 1 < B ? b.fill[Idx(x, y, z + 1)] != 0 : ((out.wetAbove[y >> 2] >> ((y & 3) * B + x)) & 1u) != 0)) continue; // water over it: deeper than a puddle
                            b.fill[i] = (uint8_t)(f <= 2 ? 0 : f - 1);
                            ledgerUnits[kLedgerDried] += f <= 2 ? f : 1;
                            dried = true;
                        }
                if (dried) { b.changed = true; b.statSet = false; b.cpuDirty = true; b.hashDirty = true; }
            }
            if (TilesOn()) b.recDirty = b.changed || b.rec.empty(); // (#3450) its column records are computed again below
            if (b.changed || !b.statSet) { // kinds in the brick (bit k), wet cells, volumes: recounted when it changed
                uint8_t kindsHere = 0;
                int wet = 0, vol = 0, other = 0, solid = 0;
                uint16_t minFill[8] = { 256, 256, 256, 256, 256, 256, 256, 256 };
                for (int i = 0; i < B3; ++i)
                    if (b.fill[i] && !(b.flags[i] & kSolid)) {
                        const int k = CellKind(b.flags[i]);
                        kindsHere |= (uint8_t)(1 << k);
                        if (b.flags[i] & kSource) continue;
                        if (b.fill[i] < minFill[k]) minFill[k] = b.fill[i];
                        ++wet;
                        (k ? other : vol) += b.fill[i];
                    }
                for (int i = 0; i < B3; ++i) solid += (b.flags[i] & kSolid) ? 1 : 0;
                b.statSolid = solid; b.statKinds = kindsHere; b.statWet = (float)wet; b.statVolume = vol / 255.0f * WaterField::CellVolume(); b.statOther = other / 255.0f * WaterField::CellVolume(); b.statSet = true;
                std::copy(minFill, minFill + 8, b.statMinFill); b.thinSet = true;
            }
            const uint8_t present = b.statKinds;
            // Resting water sleeps (#366): an awake brick whose cells all stayed within kSettleDiff of where they were
            // kSettleSteps ago is put to sleep, though films still trickle back and forth in it (a drained pond kept
            // 30-50 bricks awake for minutes, and their changes kept the chunks redrawing, #381). Water moving into it
            // wakes it again (Touch); a real flow changes some cell by more than that within the window.
            if (b.active) {
                ++b.winTicks;
                // Sleep by flatness (#2762): before the settle window, a brick whose surface has been flat for
                // kFlatSleepSteps sim steps sleeps like resting water (#366); streams and drains keep running.
                if (FlatSleepOn() && FlatSleepDue(b, stepCount)) {
                    b.hashDirty = true; b.active = false; b.idle = kSleepSteps + 1; b.settled = true; b.steady = false; out.settledNow = true;
                    b.faces.clear(); b.carry.clear(); b.zeroFaces = true; // at rest: no momentum (#855), as the window's sleep
                    b.flatSince = -1; b.checkStep = -1; // the streak and the settle window restart fresh when it wakes
                    if (!b.colFlow.empty()) std::fill(b.colFlow.begin(), b.colFlow.end(), (int16_t)0); // no current drawn on a sleeping pool (#3417)
                }
                if (b.checkStep < 0) { b.hashDirty = true; b.check = b.fill; b.checkStep = stepCount; b.winTicks = b.winFlow = 0; b.winColN = 0; std::fill(b.winCol.begin(), b.winCol.end(), 0); b.checkVol = b.statVolume + b.statOther; }
                else if (stepCount - b.checkStep >= kSettleSteps) {
                    const int maxd = SettleDrift(b); // a few outlier cells allowed (#855); the volume check below still catches
                                                     // water that is really going somewhere
                    // Levels held: at rest it sleeps; with water still passing through (a net current) it is steady (#674: keeps
                    // running, sampled once a second). Levels moved: neither.
                    // Passing through means a net current (#680): at 0.25 m cells resting water jitters a fill unit nearly every tick.
                    // The net current (the mean of its columns' signed flows, #677's colFlow, cm/s) averages jitter out; a real stream
                    // moves its columns the same way. The net current alone decides, else a stream that rests in its levels was
                    // "not flowing" and had its drawn current zeroed on sleeping (#3437).
                    static const bool lockstep = EnvFlag("RAYLIBGAME_FLUID_LOCKSTEP");
                    bool flowing = b.winTicks > 0;
                    // The current is the window's mean (user, #1032): one readback's last substep caught a trickle that moved a unit
                    // now and then as a full unit's speed (28-68 cm/s over a shallow column), and a channel still topping up slowly
                    // stayed "steady" for minutes. RAYLIBGAME_STEADY_SNAPSHOT=1: the last readback alone (the old rule), for A/B.
                    static const bool snapshot = !LockstepOn() && EnvFlag("RAYLIBGAME_STEADY_SNAPSHOT"); // (#333) lockstep: the mean rule, not the last readback
                    if (flowing && SteadyNet() > 0.0f && !snapshot && b.winColN > 0 && b.winCol.size() == 512) {
                        double sx = 0.0, sy = 0.0; int nCol = 0;
                        for (size_t k = 0; k + 1 < b.winCol.size(); k += 2)
                            if (b.winCol[k] || b.winCol[k + 1]) { sx += b.winCol[k]; sy += b.winCol[k + 1]; ++nCol; }
                        flowing = nCol > 0 && sqrt(sx * sx + sy * sy) / ((double)nCol * b.winColN) >= SteadyNet();
                    } else if (flowing && SteadyNet() > 0.0f && !b.colFlow.empty()) {
                        double sx = 0.0, sy = 0.0; int nCol = 0;
                        for (size_t k = 0; k + 1 < b.colFlow.size(); k += 2)
                            if (b.colFlow[k] || b.colFlow[k + 1]) { sx += b.colFlow[k]; sy += b.colFlow[k + 1]; ++nCol; }
                        flowing = nCol > 0 && sqrt(sx * sx + sy * sy) / nCol >= SteadyNet();
                    }
                    // Its volume held too (#680): a big pool draining slowly through a hole (a few mm a second) moved every cell
                    // less than the tolerance and fell asleep over the water it still owed; jitter moves units, not volume.
                    // At most 2 mm over the brick's area.
                    const float side = (float)B * WaterField::CellSize();
                    const bool volumeHeld = fabsf(b.statVolume + b.statOther - b.checkVol) <= 0.002f * side * side;
                    // (Not in lockstep: a steady brick is read back one tick in several, so the mirror the next commands meet
                    // would lag the GPU, and CPU and GPU runs drifted apart at the first steady brick, #680.)
                    // #674: a CPU brick with a net current turns steady like a GPU one.
                    if (maxd <= 2 * kSettleDiff && flowing && volumeHeld && !lockstep) b.steady = true; // a moving surface wobbles more than a still one
                    // A brick whose columns carry a net current (flowing: above SteadyNet(), 5 cm/s, GUESS) does not settle even when
                    // its levels held (#3437): settling drops its momentum (zeroFaces) and a stream in its levels is not at rest.
                    else if (maxd <= kSettleDiff && volumeHeld && !flowing) {
                        b.hashDirty = true; b.active = false; b.idle = kSleepSteps + 1; b.settled = true; b.steady = false; out.settledNow = true;
                        b.faces.clear(); b.carry.clear(); b.zeroFaces = true; // at rest: no momentum (#855: as a GPU slot given back and taken again)
                        // and no current drawn on a sleeping pool (#3417); a stream that sleeps while it still flows (lockstep has no
                        // steady bricks, #680) keeps drawing its last one
                        if (!flowing && !b.colFlow.empty()) std::fill(b.colFlow.begin(), b.colFlow.end(), (int16_t)0);
                    }
                    else b.steady = false;
                    b.hashDirty = true; b.check = b.fill; b.checkStep = stepCount; b.winTicks = b.winFlow = 0; b.winColN = 0; std::fill(b.winCol.begin(), b.winCol.end(), 0); b.checkVol = b.statVolume + b.statOther;
                }
            } else { if (b.checkStep != -1 || b.flatSince != -1) b.hashDirty = true; b.checkStep = -1; b.steady = false; b.flatSince = -1; }
            // The drawn water eases toward the simulated: 40% of the way a tick (25 ms), so a cell the water reaches fills in
            // over ~0.15 s instead of appearing whole (#366: water read as packets jumping a metre at a time). Solid cells follow
            // at once. A brick keeps publishing while it eases. Only the mesher reads the eased copy (WaterField::Brick::drawn);
            // queries, buckets and pumps read the simulated fill, so the ease never creates or loses water.
            // (#4907) A headless server keeps the easing (it decides `moving` and when a brick publishes, so the published copies and
            // the hash match a drawing run's) but skips the drawn cells, the octant diff and the redraw boxes below.
            if (b.changed || b.easing) {
                bool still = false;
                if (!b.dispSet) { b.disp = b.fill; b.dispSet = true; }
                else
                    for (int i = 0; i < B3; ++i) {
                        const int f = b.fill[i], d = b.disp[i];
                        if (f == d) continue;
                        const int diff = f - d;
                        // Draining eases slower (1/8 a tick, a unit a tick at the end): a thin film's cell that empties
                        // for a tick or two as the water moves on in packets showed a hole (W4c: quarter-metre streams
                        // flickered near their spring); a film that really dries fades within ~0.25 s.
                        int step = diff > 0 ? diff * 2 / 5 : diff / 8;
                        if ((b.flags[i] & kSolid) || (diff > 0 && diff <= 3)) step = diff;
                        else if (step == 0) step = diff > 0 ? 1 : -1;
                        b.disp[i] = (uint8_t)(d + step);
                        still = still || b.disp[i] != f;
                    }
                if (b.easing || still) b.changed = true;
                b.easing = still;
            }
            // Its thin films are drawn while it moves and for kFilmHoldSteps after (#660: bricks in a steady stream fall asleep
            // and wake again every second or so, and their films blinked out and back each time).
            if (b.active || b.easing) b.movingStep = stepCount;
            const bool movingNow = stepCount - b.movingStep < FilmHoldSteps();
            const bool movedFlip = b.drawnSet && b.drawnMoving != movingNow; // its thin films show or hide (#649)
            out.flip = movedFlip;
            // The current changed (#677): a steady stream's levels hold, so it redraws on its flow - some column 20 cm/s off
            // what was drawn, at most every 2 s (80 ticks).
            bool flowRedraw = false;
            if (!b.colFlow.empty() && stepCount - b.flowStep >= 80) {
                if (b.drawnFlow.size() != b.colFlow.size()) flowRedraw = true;
                else for (size_t k = 0; k < b.colFlow.size() && !flowRedraw; ++k) flowRedraw = abs((int)b.colFlow[k] - (int)b.drawnFlow[k]) > 20;
            }
            if (!b.changed && !movedFlip && !flowRedraw) return;
            b.changed = false;
            if (flowRedraw) { b.drawnFlow = b.colFlow; b.flowStep = stepCount; }
            out.pb = std::make_shared<WaterField::Brick>();
            WaterField::Brick* pb = out.pb.get();
            pb->fill = b.fill; if (!headless) pb->drawn = b.disp; pb->flags = b.flags; pb->shut = b.shut; pb->kinds = present; pb->moving = movingNow; // queries read the simulated water, the mesher the eased
            // The drawn current (#677, #695): per column the solver's flow at its surface, cm/s along the site's east and
            // north - the top water cell's face flows over the column's wetted depth (a column's top cell carries the
            // column's flow). From the CPU kernel's column pairs (takeColFlow), else from its faces here.
            if (!b.colFlow.empty()) pb->flow = b.colFlow;
            else if (b.faces.size() == (size_t)B3 && !(getenv("RAYLIBGAME_FLUID_REALFLOW") && atoi(getenv("RAYLIBGAME_FLUID_REALFLOW")) == 0)) {
                pb->flow.assign(512, 0);
                const float cs = WaterField::CellSize();
                for (int y = 0; y < B; ++y)
                    for (int x = 0; x < B; ++x) {
                        float depth = 0.0f; // the water from the column's bottom up to this cell (m), within the brick
                        for (int z = 0; z < B; ++z) {
                            const int i = x + B * y + B * B * z;
                            if (!b.fill[i] || (b.flags[i] & kSolid)) { depth = 0.0f; continue; }
                            depth += b.fill[i] / 255.0f * cs;
                            const int above = z + 1 < B ? i + B * B : -1;
                            if (above >= 0 && b.fill[above] && !(b.flags[above] & kSolid)) continue; // not the surface
                            const float area = cs * std::max(0.02f, depth);
                            pb->flow[2 * (x + B * y)] = (int16_t)std::clamp(b.faces[i].x / area * 100.0f, -32000.0f, 32000.0f);
                            pb->flow[2 * (x + B * y) + 1] = (int16_t)std::clamp(b.faces[i].y / area * 100.0f, -32000.0f, 32000.0f);
                        }
                    }
            }
            // A cell's surface reaches its neighbours' samples (solid cells carry it, empty ones look below). Only a
            // visible change redraws the chunks, and only around the cells that changed: some cell 2.5 cm+ off what
            // they last drew, or its solidity or fluid kind (a body easing by a 255th at a time kept ~2000 chunk
            // redraws a second going, #360). Those cells are drawn anew; the rest keep what was drawn.
            // Per 8^3 octant of the brick (#381: one box over scattered changes marked a whole brick's chunks).
            int c0[8][3], c1[8][3], mag[8] = {}; // mag: the largest change in each (coarse chunks wait for a bigger one, world.cpp)
            for (int o = 0; o < 8; ++o) { c0[o][0] = c0[o][1] = c0[o][2] = B; c1[o][0] = c1[o][1] = c1[o][2] = -1; }
            const int filmMin = WaterField::FilmMinFill();
            for (int i = 0; i < B3 && !headless; ++i) {
                // A cell crossing the film rule (wet <-> dry, ~0.5 cm, #3420) redraws even when it moved under 6 units: a film cell
                // draining to 0 or gaining 1-5 units left a hole or a patch until a neighbour's change rebuilt the chunk.
                const bool v = !b.drawnSet || abs((int)b.disp[i] - (int)b.drawn[i]) >= 6 || ((b.disp[i] >= filmMin) != (b.drawn[i] >= filmMin)) || ((b.flags[i] ^ b.drawnFlags[i]) & kSolid) ||
                               (b.disp[i] && ((b.flags[i] ^ b.drawnFlags[i]) & kKindMask)) || (movedFlip && b.disp[i] > 0 && b.disp[i] < 64) ||
                               (flowRedraw && b.disp[i] > 0 && b.disp[i] < 255); // the surface cells, for their current
                if (!v) continue;
                const int x = i % B, y = (i / B) % B, z = i / (B * B);
                const int o = (x >> 3) | ((y >> 3) << 1) | ((z >> 3) << 2);
                mag[o] = std::max(mag[o], (!b.drawnSet || ((b.flags[i] ^ b.drawnFlags[i]) & (kSolid | kKindMask)) || flowRedraw) ? 255 : abs((int)b.disp[i] - (int)b.drawn[i]));
                c0[o][0] = std::min(c0[o][0], x); c0[o][1] = std::min(c0[o][1], y); c0[o][2] = std::min(c0[o][2], z);
                c1[o][0] = std::max(c1[o][0], x); c1[o][1] = std::max(c1[o][1], y); c1[o][2] = std::max(c1[o][2], z);
                b.drawn[i] = b.disp[i]; b.drawnFlags[i] = b.flags[i];
            }
            b.drawnSet = true;
            b.drawnMoving = movingNow;
            for (int o = 0; o < 8; ++o) {
                if (c1[o][0] < 0) continue;
                int* bx = out.box[out.boxes++];
                bx[0] = c0[o][0]; bx[1] = c0[o][1]; bx[2] = c0[o][2]; bx[3] = c1[o][0]; bx[4] = c1[o][1]; bx[5] = c1[o][2]; bx[6] = mag[o];
            }
    };
    // (#3453) A brick's hand-over mask: the columns the height surface draws (simple, and the brick holds a tile, so a full store
    // leaves them to the marched mesh). It rides in the published copy for the mesher's vertex flag. A published copy is made
    // when it changed and none was (its cells did not), and with the hand-over on the chunks over the changed columns redraw
    // at once: their flags are stale otherwise. (A stale flag is not a hole: the flagged triangles are drawn where nothing
    // else claims the pixel, scene.cpp.)
    auto handOverMask = [&](PubOut& out) {
        Brick& b = *out.b;
        uint32_t m[8] = {};
        if (b.tile >= 0 && b.rec.size() == 256)
            for (int col = 0; col < 256; ++col)
                if (FluidKernel::ColClass(b.rec[col]) == FluidKernel::kColSimple) m[col >> 5] |= 1u << (col & 31);
        bool flip = false;
        int x0 = B, y0 = B, x1 = -1, y1 = -1;
        for (int col = 0; col < 256; ++col)
            if (((m[col >> 5] ^ b.hand[col >> 5]) >> (col & 31)) & 1u) {
                flip = true; ++T.handFlips;
                x0 = std::min(x0, col & 15); x1 = std::max(x1, col & 15); y0 = std::min(y0, col >> 4); y1 = std::max(y1, col >> 4);
            }
        std::copy(m, m + 8, b.hand);
        if (!out.pb && flip && out.s->index < (int)prev->sites.size()) {
            const auto& old = *prev->sites[out.s->index].bricks;
            const auto it = old.find(out.key);
            if (it != old.end()) out.pb = std::make_shared<WaterField::Brick>(*it->second);
        }
        if (out.pb) std::copy(m, m + 8, out.pb->hand);
        if (flip && out.pb && Fluid::SurfaceHandOverOn()) { out.handFlip = true; out.flipBox[0] = x0; out.flipBox[1] = y0; out.flipBox[2] = x1; out.flipBox[3] = y1; }
    };
    {
        const int n = (int)outs.size();
        const int parts = std::max(1, std::min(n / 64, CpuThreads()));
        // (#5528) Read before any brick dries: the brick above may dry its bottom row in this same pass, and whether it
        // had by then depended on the order, so on the thread count. Only a thinning pass asks (puddles, not films).
        if (filmThin)
            for (PubOut& out : outs)
                if (const Brick* up = out.b->nbr[5]; up && !out.b->active)
                    for (int y = 0; y < B; ++y)
                        for (int x = 0; x < B; ++x)
                            if (up->fill[Idx(x, y, 0)]) out.wetAbove[y >> 2] |= 1ull << ((y & 3) * B + x);
        ParallelParts(WorldJobs(), parts, [&](int part) { for (int k = part; k < n; k += parts) publishBrick(outs[k]); }, -3.0f, JobTag::Fluid); // (#1671)
        // The water surface's column records (#3450): after the pass above, so the cells of the bricks over and under each
        // one are final (the film drying writes them); a brick's top and bottom rows read those bricks.
        if (TilesOn()) {
            ParallelParts(WorldJobs(), parts, [&](int part) {
                for (int k = part; k < n; k += parts) {
                    Brick& b = *outs[k].b;
                    outs[k].records = b.recDirty || (b.nbr[4] && b.nbr[4]->recDirty) || (b.nbr[5] && b.nbr[5]->recDirty);
                    if (outs[k].records) BrickRecords(b);
                }
            }, -3.0f, JobTag::Fluid);
            for (PubOut& out : outs) {
                out.b->recDirty = false;
                if (out.records) TileAfterRecords(*out.b);
                if (Fluid::SurfaceDrawOn()) handOverMask(out);
            }
        }
    }
    if (fluidDiag) { for (const PubOut& out : outs) fputs(out.diag.c_str(), stdout); fflush(stdout); } // (#3895) lines in brick order, after the parallel pass
    std::vector<std::shared_ptr<WaterField::SiteMap>> pubMaps(sites.size());
    for (PubOut& out : outs) {
        const Brick& b = *out.b;
        if (b.active) ++st.activeBricks;
        if (b.steady) ++st.steadyBricks;
        if (b.basin) ++st.basinBricks;
        st.wetCells += b.statWet; st.volume += b.statVolume; st.otherVolume += b.statOther;
        settledTotal += out.settledNow ? 1 : 0;
        filmFlips += out.flip ? 1 : 0;
        if (!out.pb) continue;
        if (!snap) {
            snap = std::make_shared<WaterField::Snapshot>();
            snap->seq = prev->seq + 1;
            snap->sites.resize(sites.size());
            for (size_t k = 0; k < sites.size() && k < prev->sites.size(); ++k) snap->sites[k] = prev->sites[k]; // shares each site's brick map by pointer (#472)
            for (auto& o : sites) {
                WaterField::Site& ps = snap->sites[o->index];
                ps.body = o->body; ps.origin = o->origin; ps.e = o->e; ps.n = o->n; ps.u = o->u;
            }
        }
        WaterField::Site& ps = snap->sites[out.s->index];
        const int si = out.s->index;
        std::shared_ptr<WaterField::SiteMap> pm = PublishSiteMap(ps, si < (int)prev->sites.size() ? prev->sites[si].bricks.get() : nullptr, pubMaps[si]);
        (*pm)[out.key] = std::move(out.pb);
        Vector3 lo, hi;
        ps.brickBounds(b.bi, b.bj, b.bk, lo, hi);
        ps.lo = Vector3Min(ps.lo, lo); ps.hi = Vector3Max(ps.hi, hi);
        for (int k = 0; k < out.boxes; ++k) {
            const int* bx = out.box[k];
            Vector3 dlo, dhi;
            ps.cellBounds(b.bi * B + bx[0] - 1, b.bj * B + bx[1] - 1, b.bk * B + bx[2] - 1, b.bi * B + bx[3] + 2, b.bj * B + bx[4] + 2, b.bk * B + bx[5] + 2, dlo, dhi);
            dirty.push_back({ out.s->body, dlo, dhi, bx[6] });
        }
        if (out.handFlip) { // (#3453) the whole brick height over the columns whose hand-over changed: the surface may sit anywhere in it
            Vector3 dlo, dhi;
            ps.cellBounds(b.bi * B + out.flipBox[0] - 1, b.bj * B + out.flipBox[1] - 1, b.bk * B - 1, b.bi * B + out.flipBox[2] + 2, b.bj * B + out.flipBox[3] + 2, b.bk * B + B + 1, dlo, dhi);
            dirty.push_back({ out.s->body, dlo, dhi, 255 });
        }
    }
    if (snap) WaterField::Publish(std::move(snap), std::move(dirty));
    if (!takesApplied.empty()) { // (#1677) the takes this step applied are in the snapshot now (or took free water): no longer reserved
        std::lock_guard<std::mutex> lock(cmdMx);
        pendingTakes.erase(std::remove_if(pendingTakes.begin(), pendingTakes.end(), [](const Command& p) {
            return std::find(takesApplied.begin(), takesApplied.end(), p.seq) != takesApplied.end(); }), pendingTakes.end());
        takesApplied.clear();
    }
    const auto t2 = std::chrono::steady_clock::now();
    {
        std::lock_guard<std::mutex> p(pubMx);
        const double stepMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
        st.stepMs = stepMs;
        st.maxStepMs = std::max(pubStats.maxStepMs, stepMs);
        st.meshMs = std::chrono::duration<double, std::milli>(t2 - t1).count();
        st.classified = jobClassified; st.classifyMs = jobClassifyMs;
        st.steps = stepCount;
        static long long tot[4] = {}; tot[0] += dbgDown; tot[1] += dbgSide; tot[2] += dbgSrc; tot[3] += dbgLevel;
        for (int k = 0; k < 4; ++k) st.dbgTotal[k] = tot[k];
        st.wakes[0] = wakeGpu; st.wakes[1] = wakeTouch;
        st.pinnedFaces = pinnedFaces;
        st.filmFlips = filmFlips;
        st.ticks = diagTicks.load(); st.flowReads = diagFlowReads.load();
        st.dbg[0] = dbgDown; st.dbg[1] = dbgSide; st.dbg[2] = dbgSrc; st.dbg[3] = dbgLevel; dbgDown = dbgSide = dbgSrc = dbgLevel = 0;
        st.settled = (int)settledTotal;
        pubStats = st;
        awakeBricksLast = st.activeBricks; // the levelling interval (LevelEvery)
    }
    // Trace (#968, tests; the GPU sim was removed in #4907, so there is no GPU run to diff against): RAYLIBGAME_FLUID_TRACE=1 in lockstep prints, after every tick, the total fill and a hash
    // of every brick's cells (in brick-key order), and the bricks of the first tick a hash differs from the last line's
    // brick list can be diffed between two CPU runs.
    static const bool trace = EnvFlag("RAYLIBGAME_FLUID_TRACE") && EnvFlag("RAYLIBGAME_FLUID_LOCKSTEP");
    if (trace) {
        std::vector<std::pair<std::tuple<int, int, int>, const Brick*>> all;
        for (auto& s : sites) for (auto& kv : s->bricks) all.push_back({ std::make_tuple(kv.second->bi, kv.second->bj, kv.second->bk), kv.second.get() });
        std::sort(all.begin(), all.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        uint64_t h = 1469598103934665603ull; long long total = 0;
        std::string per;
        for (const auto& [key, b] : all) {
            uint64_t hb = 1469598103934665603ull;
            for (int i = 0; i < B3; ++i) { hb = (hb ^ b->fill[i]) * 1099511628211ull; total += b->fill[i]; }
            h = (h ^ hb) * 1099511628211ull;
            per += TextFormat(" %d,%d,%d:%08x", std::get<0>(key), std::get<1>(key), std::get<2>(key), (unsigned)(hb & 0xFFFFFFFFu));
        }
        printf("fluid trace %lld: %zu bricks, %lld units, hash %016llx\n", stepCount, all.size(), total, (unsigned long long)h);
        // (#968; the --scenario-parity comparison against a GPU run was removed with the GPU sim, #4907): the lines to a file, and the run ends after so many traced ticks.
        static FILE* traceFile = [] { const char* e = getenv("RAYLIBGAME_FLUID_TRACE_FILE"); return e && e[0] ? fopen(e, "w") : nullptr; }();
        static const long long traceStop = [] { const char* e = getenv("RAYLIBGAME_FLUID_TRACE_STOP"); return e ? atoll(e) : 0ll; }();
        static long long traced = 0;
        if (traceFile) { fprintf(traceFile, "%lld %zu %lld %016llx\n", stepCount, all.size(), total, (unsigned long long)h); fflush(traceFile); }
        if (traceStop > 0 && ++traced >= traceStop) {
            if (traceFile) fclose(traceFile);
            printf("fluid trace: %lld ticks traced, ending the run (RAYLIBGAME_FLUID_TRACE_STOP)\n", traced);
            fflush(stdout);
            std::_Exit(0); // the parent compares the files; nothing else of this run is wanted
        }
        static const bool perBrick = EnvFlag("RAYLIBGAME_FLUID_TRACE_BRICKS");
        if (perBrick) printf("fluid trace bricks %lld:%s\n", stepCount, per.c_str());
        static int cbi = 0, cbj = 0, cbk = 0;
        static const bool cells = [] { const char* e = getenv("RAYLIBGAME_FLUID_TRACE_CELLS"); return e && sscanf(e, "%d,%d,%d", &cbi, &cbj, &cbk) == 3; }();
        if (cells)
            for (const auto& [key, b] : all) {
                if (key != std::make_tuple(cbi, cbj, cbk)) continue;
                std::string cs;
                for (int i = 0; i < B3; ++i) if (b->fill[i]) cs += TextFormat(" %d:%d/%d", i, b->fill[i], b->flags[i]);
                printf("fluid trace cells %lld %d,%d,%d:%s\n", stepCount, cbi, cbj, cbk, cs.c_str());
            }
    }
}

// The flow watches (#392): Fluid::FlowAt asks for the flow around a point; CpuFlowResolve resolves each to cells and CpuFlowRead
// reads their flux every tick and publishes a smoothed value. A watch nobody asked about for 3 s is dropped.
struct FlowWatchCell { int block, cell; Vector3 e, n, u; float wx, wy, wz; }; // w: 1 / the ball's cells on its line along each axis

struct FlowWatch { uint64_t body = 0; Vector3 local{}; float r = 1.0f; double lastAsk = 0.0; Vector3 value{}; };
std::vector<FlowWatch> flowWatches;
std::mutex flowMx;


// Host memory; the statics persist across ticks (#3650).
int cpuFluxBlocks = 0;
std::vector<std::vector<FlowWatchCell>> cpuFlowCells;

// Resolve: each live watch to the cells within its radius in bricks on the CPU; one flux block per watched brick.
void CpuFlowResolve(FluidKernel::Grid& g) {
    if (flowWatches.empty() && cpuFluxBlocks == 0) return; // g.watchOf is all -1: resize seeds it every tick
    std::fill(g.watchOf.begin(), g.watchOf.end(), -1);
    int blocks = 0;
    {
        std::lock_guard<std::mutex> lk(flowMx);
        const double now = GetTime();
        flowWatches.erase(std::remove_if(flowWatches.begin(), flowWatches.end(), [&](const FlowWatch& w) { return now - w.lastAsk > 3.0; }), flowWatches.end());
        cpuFlowCells.clear(); cpuFlowCells.resize(flowWatches.size());
        for (size_t w = 0; w < flowWatches.size(); ++w) {
            const FlowWatch& fw = flowWatches[w];
            Site* s = SiteFor(fw.body, fw.local, false);
            if (!s) continue;
            int ci, cj, ck;
            s->cellOf(fw.local, ci, cj, ck);
            const float rc = fw.r / WaterField::CellSize(); // the watch radius in cells
            const int R = (int)ceilf(rc);
            for (int dk = -R; dk <= R; ++dk)
                for (int dj = -R; dj <= R; ++dj)
                    for (int di = -R; di <= R; ++di) {
                        if (di * di + dj * dj + dk * dk > rc * rc) continue;
                        Brick* b; int i;
                        if (!s->cell(ci + di, cj + dj, ck + dk, b, i) || b->cpuSlot < 0) continue;
                        if (g.watchOf[b->cpuSlot] < 0) g.watchOf[b->cpuSlot] = blocks++;
                        auto line = [&](int a, int b2) { return 1.0f / (2.0f * floorf(sqrtf(std::max(0.0f, rc * rc - (float)(a * a + b2 * b2)))) + 1.0f); };
                        cpuFlowCells[w].push_back({ g.watchOf[b->cpuSlot], i, s->e, s->n, s->u, line(dj, dk), line(di, dk), line(di, dj) });
                    }
        }
    }
    const size_t need = (size_t)std::max(1, blocks) * 4096 * 4;
    if (g.flux.size() < need) g.flux.resize(need, 0);
    cpuFluxBlocks = blocks;
}

// Read the flux the last substeps added in the watched cells into each watch's smoothed value.
void CpuFlowRead(FluidKernel::Grid& g) {
    if (cpuFluxBlocks <= 0 || cpuFlowCells.empty()) return;
    ++diagFlowReads;
    const float perSecond = WaterField::CellVolume() / (255.0f * (float)kTickSeconds * (float)(std::max(1, speed.load()) * gTickMul)); // fill units a dispatch (a tick, or the ticks it caught up, #1425) -> m^3/s
    std::lock_guard<std::mutex> lk(flowMx);
    for (size_t w = 0; w < cpuFlowCells.size() && w < flowWatches.size(); ++w) {
        Vector3 sum{};
        for (const auto& c : cpuFlowCells[w]) {
            const int* f = &g.flux[((size_t)c.block * 4096 + c.cell) * 4];
            sum = Vector3Add(sum, Vector3Add(Vector3Add(Vector3Scale(c.e, (float)f[0] * c.wx), Vector3Scale(c.n, (float)f[1] * c.wy)), Vector3Scale(c.u, (float)f[2] * c.wz)));
        }
        const Vector3 q = Vector3Scale(sum, 0.5f * perSecond); // each line through the ball weighted 1 / its cells: the flux through its disc (W4c)
        flowWatches[w].value = Vector3Lerp(flowWatches[w].value, q, 0.1f);
    }
    std::fill(g.flux.begin(), g.flux.begin() + (size_t)cpuFluxBlocks * 4096 * 4, 0);
}

// Keeps a brick's drawn current from `fp` (256 columns, east in the low 16 bits and north in the high), and sums it into the
// settle window (#1032).
void takeColFlow(Brick* br, const uint32_t* fp) {
    br->colFlow.resize(512);
    for (int c = 0; c < 256; ++c) { const uint32_t v = fp[c]; br->colFlow[2 * c] = (int16_t)(v & 0xFFFFu); br->colFlow[2 * c + 1] = (int16_t)(v >> 16); }
    if (br->winCol.size() != 512) br->winCol.assign(512, 0); // the settle window's sum (#1032)
    for (int k = 0; k < 512; ++k) br->winCol[k] += br->colFlow[k];
    ++br->winColN;
}

// CPU mode (#654: no compute shaders - a headless server; the only kernel since the GPU sim was removed, #4907): the same step the GPU had (fluidkernel.h) on a grid
// packed each tick from the awake bricks, their neighbours (processed too, as on the GPU) and the ring past them (read only,
// for the columns and the cells beside), then unpacked with the GPU readback's rules for waking and sleeping.
FluidKernel::Grid cpuGrid;
bool gCpuSlots = EnvFlag("RAYLIBGAME_CPU_SLOTS"); // persistent CPU slots, #3651; off until the A/B
constexpr int kLodIdleMin = 40; // idle units before a brick may be skipped (#3650); kSleepSteps is 120
bool gCpuLod = EnvFlag("RAYLIBGAME_CPU_LOD"); // skip quiet bricks from the tick's list: off by default (#3650)
long long cpuLodSkipped = 0;    // bricks skipped since start (#3650): tests and a debug readout
// A brick nothing changed since the last publish and idle >= kLodIdleMin (#3650). Safe to skip: the kernel's column pair
// does not plan flow into an unprocessed neighbour and raises a wake flag on it instead (fluidkernel.cpp colPair, sleepNb).
bool LodQuiet(const Brick& b) {
    if (b.changed || b.idle < kLodIdleMin) return false;
    for (int fc = 0; fc < 6; ++fc) if (Brick* o = b.nbr[fc]; o && o->changed) return false;
    return true;
}
// (#333) Sorted by (body, x, y, z), ordered compares only: any input order picks the same set.
std::vector<Fluid::Focus> SortedFoci(std::vector<Fluid::Focus> foci) {
    std::sort(foci.begin(), foci.end(), [](const Fluid::Focus& a, const Fluid::Focus& b) {
        if (a.body != b.body) return a.body < b.body;
        if (a.local.x != b.local.x) return a.local.x < b.local.x;
        if (a.local.y != b.local.y) return a.local.y < b.local.y;
        return a.local.z < b.local.z;
    });
    return foci;
}
std::vector<Fluid::Focus> gCpuFoci;
std::function<std::vector<Fluid::Focus>()> gCpuFocusSource; // set once by the host, main thread only
bool gCpuFar = EnvFlag("RAYLIBGAME_CPU_FAR"); // far bricks step every 4th tick: off by default (#3757)
// (#333 step 2b, ruling D6): =0 restores the #4002 safe path (lockstep forces both skips off, water.gotcha-cpu-focus-lockstep).
bool gLockstepSharedSkips = EnvFlagOr("RAYLIBGAME_LOCKSTEP_SHARED_SKIPS", true);
void LockstepForceSkips(bool lockstep) { if (lockstep && !gLockstepSharedSkips) { gCpuLod = false; gCpuFar = false; } }
// (#333 step 2b) shared foci snap to this lattice: one 0.25 m fluid cell; floor(v/q+0.5)*q per component is the same double on every peer.
double kFocusQuantumMetres = 0.25;
std::vector<Fluid::Focus> QuantisedFoci(std::vector<Fluid::Focus> foci) {
    for (Fluid::Focus& f : foci) {
        const double q = kFocusQuantumMetres;
        f.local.x = std::floor(f.local.x / q + 0.5) * q;
        f.local.y = std::floor(f.local.y / q + 0.5) * q;
        f.local.z = std::floor(f.local.z / q + 0.5) * q;
    }
    return foci;
}
double kFarMetres = 96.0; // GUESS (#3757): metres from the focus beyond which a brick is far; not tuned, named for review
long long cpuFarSkipped = 0; // bricks far-skipped since start (#3757): tests and a debug readout
long long cpuRingPacked = 0;  // ring bricks packed since start (#747): tests and a debug readout
long long cpuRingTrimmed = 0; // ring bricks trimmed since start (#747): tests and a debug readout
long long cpuScanVisits = 0; // bricks the CPU tick's list scan visited since start (#747 lane 202): tests and a debug readout
long long cpuBrickWalks = 0; // brick-map entries the persistent CPU tick's scans touched (#4880): tests count the walk work
long long cpuScanSleep = 0;  // of those visits, bricks that were not ready or asleep (#747 lane 202)
// (#3757, #3924) Far when over kFarMetres from every focus on the brick's body. Guards as LodQuiet.
bool FarSkip(const Site& s, const Brick& b) {
    if (!gCpuFar) return false;
    bool onBody = false;
    for (const Fluid::Focus& f : gCpuFoci) {
        if (f.body != s.body) continue;
        onBody = true;
        const Vector3 c = s.cellPoint((float)(b.bi * B + B / 2), (float)(b.bj * B + B / 2), (float)(b.bk * B + B / 2));
        if ((DVec3((double)c.x, (double)c.y, (double)c.z) - f.local).length() <= kFarMetres) return false;
    }
    if (!onBody || b.changed || b.displace) return false;
    for (int fc = 0; fc < 6; ++fc) if (Brick* o = b.nbr[fc]; o && o->changed) return false;
    return true;
}
std::vector<Brick*> cpuOwners;      // slot index -> brick, null when free
std::vector<Site*> cpuOwnerSites;   // slot index -> its site, for gRoot
std::vector<int> cpuFree;           // released slot indices, reused first
long long cpuTickNo = 0;
int cpuHigh = 0;
unsigned cpuEvapTick = 0;
void CpuSlotTableClear() { for (Brick* b : cpuOwners) if (b) b->cpuSlot = -1; cpuOwners.clear(); cpuOwnerSites.clear(); cpuFree.clear(); cpuTickNo = 0; cpuHigh = 0; cpuNbrDirty = false; }
// Per-section tick timing (#747), set by RunCpuBench; covers the old CpuTick path.
enum { kSecList = 0, kSecPack, kSecBegin, kSecSubsteps, kSecUnpack, kSecPost, kSecFlush, kSecCount };
const char* const kSecNames[kSecCount] = { "list", "pack", "begin", "substeps", "unpack", "post", "flush" };
bool gTickTiming = false;
double gTickSecMs[kSecCount] = { 0.0 };
int gTickSec = 0;
std::chrono::steady_clock::time_point gTickMark;
void TickMarkBegin() { if (!gTickTiming) return; gTickSec = 0; gTickMark = std::chrono::steady_clock::now(); }
void TickMark() { // accumulate the time since the previous mark, then advance
    if (!gTickTiming) return;
    const auto now = std::chrono::steady_clock::now();
    gTickSecMs[gTickSec] += std::chrono::duration<double, std::milli>(now - gTickMark).count();
    ++gTickSec; gTickMark = now;
}

// #747 census: where the CPU tick's cost goes. Read-only counts; one EnvFlag read here.
bool gFluidCensus = EnvFlag("RAYLIBGAME_FLUID_CENSUS");
constexpr int kCensusRing = 100; // (#747) ticks of census counts kept in the ring
enum : int { kRoleBed = 0, kRoleInterior = 1, kRoleSurface = 2, kRoleFilling = 3, kRoleDraining = 4 }; // (#747) role of a changed cell
// (#747) The fill each brick had when the census last saw it, in a side table: a Brick member cost 4 KiB a brick with the
// census off. Allocated only while RAYLIBGAME_FLUID_CENSUS is on. The key is the brick's address, which a later brick can
// reuse, so an entry also holds its brick's coordinates (a mismatch counts as "no previous fill"), and CensusCollect prunes
// entries not refreshed for kCensusPrevKeep ticks (their brick is gone or long asleep).
struct CensusPrevEntry { int bi, bj, bk; long long stamp; std::array<uint8_t, B3> fill; };
std::unordered_map<const Brick*, CensusPrevEntry> gCensusPrev;
constexpr long long kCensusPrevKeep = 600; // ticks an entry may go unrefreshed before the prune drops it
struct FluidCensus {
    long long ticks, processed, ringOnly, lodSkipped, farSkipped;
    long long clsSolid, clsDry, clsNoFlow, clsSteady, clsSettled, clsDeepCalm, clsThin, clsOther;
    long long cellsSolid, cellsWet, cellsDry, cellsDryWetNb, cellsActive, cellsTotal;
    long long hist[5]; // active cells per brick: 0, 1-16, 17-256, 257-1024, 1025-4096
    long long wakeFlag, wakeChanged, wakeUpload, wakeIdle, wakeOther;
    long long stable1, stable10, stable40;             // (#747) wet bricks at streak >= 1, >= 10, >= 40 ticks
    long long stable1Flow, stable10Flow, stable40Flow; // of those, the ones with a nonzero flow vector
    long long stable1Film, stable10Film, stable40Film; // of those, the ones with any film cell (0 < fill < FilmMinFill)
    long long roleChanged[5]; // (#747) changed cells by role
    long long scanVisits, scanSleep;           // (#747 lane 202) bricks visited / passed over asleep by the tick's scans
    long long scanPrev = 0, scanSleepPrev = 0; // cumulative counters when the census last collected
    long long ringProc[kCensusRing], ringS1[kCensusRing], ringS10[kCensusRing], ringS40[kCensusRing]; // (#747) per-tick stable counts
    int ringPos = 0, ringN = 0; // (#747) ring write position and entries written so far
    void Reset() { *this = FluidCensus{}; gCensusPrev.clear(); scanPrev = cpuScanVisits; scanSleepPrev = cpuScanSleep; } // deltas start at the reset, not process start
};
FluidCensus gCensus{};

// Runs fn(i) for i in [0, count) across the job system's workers, this thread taking a share (#747: CPU mode packed and
// unpacked its slots on one thread, ~9 ms a tick on a 500-brick basin). fn must touch only slot i's data.
template <typename Fn> void ParallelSlots(int count, Fn&& fn) {
    if (count <= 0) return;
    const int parts = std::max(1, std::min(count, CpuThreads()));
    ParallelParts(WorldJobs(), parts, [&fn, count, parts](int part) { for (int i = part; i < count; i += parts) fn(i); }, -3.0f, JobTag::Fluid); // (#1671)
}

// Forward declarations for the census hook (#747): CensusCollect runs at the end of CpuTickPersistent, defined below
void CensusCollect(const std::vector<Brick*>& slots, const std::vector<int>& list, const std::vector<char>& skip, int ringStart, const uint32_t* flags);
void FluidCensusPrint(const char* label);
constexpr int kCensusPrintEvery = 100; // GUESS: ticks between periodic census prints

static void CpuTickPersistent(int n) {
    ++cpuTickNo;
    const bool awakeSkip = EnvFlagOr("RAYLIBGAME_FLUID_AWAKE_SKIP", false); // (#747) perf A/B, default off; merges pass 1 only while both skip switches are off, never toggled mid-run (#333).
    n *= SubstepScale();
    std::vector<int> list;
    std::vector<Brick*> skipped;
    auto add = [&](Brick* b, Site* s, bool processed) {
        if (!b || !b->ready || b->cpuSlotNeeded == cpuTickNo) return;
        if (b->hadSlot && b->cpuSlot >= 0 && b->cpuSlot < cpuHigh && cpuOwners[b->cpuSlot] == b) {
            b->cpuSlotNeeded = cpuTickNo;
            cpuOwnerSites[b->cpuSlot] = s;
            if (processed) list.push_back(b->cpuSlot);
            return;
        }
        int idx;
        if (!cpuFree.empty()) { idx = cpuFree.back(); cpuFree.pop_back(); }
        else idx = cpuHigh++;
        if (idx >= (int)cpuGrid.a.size() / B3) {
            cpuGrid.resize(std::max(idx + 1, std::max((int)cpuGrid.a.size() / B3 * 2, 64)));
            for (Brick* ob : cpuOwners) if (ob) ob->upload = true;
            cpuNbrDirty = true;
        }
        if ((int)cpuOwners.size() <= idx) {
            cpuOwners.resize(idx + 1, nullptr);
            cpuOwnerSites.resize(idx + 1, nullptr);
        }
        cpuOwners[idx] = b;
        cpuOwnerSites[idx] = s;
        b->cpuSlot = idx;
        b->hadSlot = true;
        b->upload = true;
        b->cpuDirty = true; b->hashDirty = true;
        b->cpuSlotNeeded = cpuTickNo;
        cpuNbrDirty = true;
        if (processed) list.push_back(idx);
    };
    // Pass 1: active bricks and their running neighbours. A quiet brick (#3650) keeps its slot but stays out of the list
    // - g.processed 0, so the kernel treats it as sleeping and raises wake flags instead of planning flow into it.
    if (awakeSkip && !gCpuLod && !gCpuFar) {
        // Bit-identical: switches off => skip flags false everywhere; add(b, s, true) is what the list loop did; ++cpuFarAge stays (StateHash reads it).
        for (auto& s : sites) for (auto& kv : s->bricks) if (Brick* b = kv.second.get()) {
            if (!b->ready || !b->active) { ++cpuScanSleep; continue; }
            ++cpuScanVisits; b->hashDirty = true; ++b->cpuFarAge; // (#3757)
            add(b, s.get(), true);
            for (int fc = 0; fc < 6; ++fc) if (Brick* o = b->nbr[fc]; o && (o->active || RunsBeside(*o, fc))) add(o, s.get(), true);
        }
    } else {
    // (#4880) One walk of the brick maps: the awake bricks go on a list in map order (what the second walk visited), and the
    // second pass reads that list. The flags set below never change `active`/`ready`, so the list is what the old second scan found.
    static std::vector<std::pair<Brick*, Site*>> awakeList; // reused: no per-tick allocation
    awakeList.clear();
    long long scanned = 0;
    for (auto& s : sites) for (auto& kv : s->bricks) if (Brick* b = kv.second.get()) {
        ++scanned;
        if (b->ready && b->active) { b->hashDirty = true; ++b->cpuFarAge; awakeList.push_back({ b, s.get() }); } // (#3757)
        const bool lod = gCpuLod && b->ready && b->active && LodQuiet(*b);
        b->cpuFarSkip = !lod && b->ready && b->active && b->cpuFarAge % 4 != 0 && FarSkip(*s, *b);
        b->cpuLodSkip = lod || b->cpuFarSkip;
    }
    cpuScanVisits += 2 * scanned; cpuScanSleep += scanned - (long long)awakeList.size(); // counted as the two full walks were
    cpuBrickWalks += scanned + (long long)awakeList.size();
    for (auto& [b, sp] : awakeList) {
        if (b->cpuLodSkip) { if (b->cpuFarSkip) ++cpuFarSkipped; else ++cpuLodSkipped; skipped.push_back(b); }
        add(b, sp, !b->cpuLodSkip);
        for (int fc = 0; fc < 6; ++fc) if (Brick* o = b->nbr[fc]; o && (o->active || RunsBeside(*o, fc))) add(o, sp, !o->cpuLodSkip);
    }
    }
    const int processedCount = (int)list.size();
    // Pass 2: read-only ring (neighbours of processed bricks)
    for (int li = 0; li < processedCount; ++li)
        for (Brick* o : cpuOwners[list[li]]->nbr) add(o, cpuOwnerSites[list[li]], false);

    if (list.empty()) {
        // Release walk
        for (int i = 0; i < cpuHigh; ++i) {
            Brick* b = cpuOwners[i];
            if (!b) continue;
            if (b->cpuSlotNeeded != cpuTickNo && !b->active && !b->upload && cpuTickNo - b->cpuSlotNeeded > kSlotKeepTicks) {
                b->hashDirty = true; if (PressureOn()) b->press.assign(&cpuGrid.pr[(size_t)i * B3], &cpuGrid.pr[(size_t)i * B3] + B3);
                b->cpuSlot = -1;
                b->hadSlot = false;
                cpuOwners[i] = nullptr;
                cpuFree.push_back(i);
                cpuNbrDirty = true;
            }
        }
        for (Brick* b : skipped) if (b->active && (b->idle += n) > kSleepSteps) { b->hashDirty = true; b->active = false; b->zeroFaces = true; }
        return;
    }
    // Release walk
    for (int i = 0; i < cpuHigh; ++i) {
        Brick* b = cpuOwners[i];
        if (!b) continue;
        if (b->cpuSlotNeeded != cpuTickNo && !b->active && !b->upload && cpuTickNo - b->cpuSlotNeeded > kSlotKeepTicks) {
            b->hashDirty = true; if (PressureOn()) b->press.assign(&cpuGrid.pr[(size_t)i * B3], &cpuGrid.pr[(size_t)i * B3] + B3);
            b->cpuSlot = -1;
            b->hadSlot = false;
            cpuOwners[i] = nullptr;
            cpuFree.push_back(i);
            cpuNbrDirty = true;
        }
    }
    // Neighbour rebuild
    if (cpuNbrDirty) {
        cpuGrid.nbr.resize((size_t)cpuHigh * 6);
        for (int i = 0; i < cpuHigh; ++i)
            for (int f = 0; f < 6; ++f) {
                Brick* o = cpuOwners[i] ? cpuOwners[i]->nbr[f] : nullptr;
                cpuGrid.nbr[(size_t)i * 6 + f] = o && o->cpuSlot >= 0 ? o->cpuSlot : -1;
            }
        cpuNbrDirty = false;
    }

    FluidKernel::Grid& g = cpuGrid;
    const int S = cpuHigh;
    // Pack / upload dirty slots
    ParallelSlots(S, [&](int i) {
        Brick* b = cpuOwners[i];
        if (!b) return;
        if (b->upload) {
            uint32_t* c = &g.a[(size_t)i * B3];
            for (int k = 0; k < B3; ++k) c[k] = b->fill[k] | ((uint32_t)b->flags[k] << 8) | ((uint32_t)b->target[k] << 16) | ((uint32_t)b->shut[k] << 24);
            std::copy(c, c + B3, &g.b[(size_t)i * B3]);
            if (b->faces.size() == (size_t)B3) std::copy(b->faces.begin(), b->faces.end(), &g.faceP[(size_t)i * B3]);
            else std::fill(&g.faceP[(size_t)i * B3], &g.faceP[(size_t)i * B3] + B3, FluidKernel::Vec4{});
            if (CarryOn()) {
                int16_t* dst = &g.carry[(size_t)i * B3 * 4];
                if (b->carry.size() == (size_t)B3 * 4) std::copy(b->carry.begin(), b->carry.end(), dst); else std::fill(dst, dst + (size_t)B3 * 4, (int16_t)0);
            }
            if (PressureOn()) {
                if (b->press.size() == (size_t)B3) std::copy(b->press.begin(), b->press.end(), &g.pr[(size_t)i * B3]);
                else std::fill(&g.pr[(size_t)i * B3], &g.pr[(size_t)i * B3] + B3, 0);
            }
            uint32_t* m = &g.gmask[(size_t)i * 6];
            m[0] = b->cpuMask[0]; m[1] = b->cpuMask[1]; m[2] = 0u; m[3] = 0u; m[4] = b->cpuMask[2]; m[5] = b->cpuMask[3];
            b->upload = false;
            b->cpuDirty = false;
        } else if (b->cpuDirty) {
            uint32_t* c = &g.a[(size_t)i * B3];
            for (int k = 0; k < B3; ++k) c[k] = b->fill[k] | ((uint32_t)b->flags[k] << 8) | ((uint32_t)b->target[k] << 16) | ((uint32_t)b->shut[k] << 24);
            std::copy(c, c + B3, &g.b[(size_t)i * B3]);
            b->cpuDirty = false;
        } else {
            std::copy(&g.a[(size_t)i * B3], &g.a[(size_t)i * B3] + B3, &g.b[(size_t)i * B3]);
        }
        g.processed[i] = b->cpuSlotNeeded == cpuTickNo && !b->cpuLodSkip ? 1 : 0;
        g.flags[i] = 0;
        g.sinkOut[i] = 0;
        g.gRoot[i] = SiteGRoot(cpuOwnerSites[i]);
        uint32_t* m = &g.gmask[(size_t)i * 6];
        m[0] = b->cpuMask[0]; m[1] = b->cpuMask[1]; m[2] = 0u; m[3] = 0u; m[4] = b->cpuMask[2]; m[5] = b->cpuMask[3];
    });
    FluidKernel::Params p;
    for (int k = 0; k < 8; ++k) { p.minSpread[k] = kindMinSpread[k]; p.visc[k] = kindVisc[k]; KindFriction(k, p.frictionLin[k], p.frictionQuad[k]); }
    p.dt = kSubstepSeconds / SubstepScale();
    p.setCell(WaterField::CellSize(), ColumnCells());
    static const bool noEvap = EnvFlag("RAYLIBGAME_FLUID_NOEVAP");
    static const bool filmEvapOn = EnvFlagOr("RAYLIBGAME_FILM_EVAP", true); // (#3681) films below 2 cm evaporate
    // The dry-cell skip (#747). FLUID_CPU_FULLFIRST=1: its first substep runs every cell (the old
    // way, A/B); else the kernel clears the slots' scratch and seeds the wet groups from the cells, and every substep skips.
    static const bool fullFirst = EnvFlag("FLUID_CPU_FULLFIRST");
    const bool oneFan = EnvFlag("RAYLIBGAME_FLUID_ONEFANOUT"); // (#747) default off
    if (oneFan) {
        FluidKernel::TickFused(g, list, cpuHigh, n, fullFirst, p, [&](int, FluidKernel::Params& q) {
            q.evaporate = !noEvap && ++cpuEvapTick % (kEvapEvery * (unsigned)SubstepScale()) == 0;
            q.filmEvap = q.evaporate && filmEvapOn;
        });
    } else {
        if (fullFirst) g.groupsFull = true;
        else FluidKernel::BeginTick(g, list, cpuHigh);
        for (int k = 0; k < n; ++k) {
            p.evaporate = !noEvap && ++cpuEvapTick % (kEvapEvery * (unsigned)SubstepScale()) == 0;
            p.filmEvap = p.evaporate && filmEvapOn; // (#3681) the same fire schedule
            FluidKernel::Substep(g, p, list);
        }
    }
    // Unpack, as the GPU readback (GpuTick 1.).
    static const int d[6][3] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };
    static std::vector<int> slotDrift;
    if ((int)slotDrift.size() < processedCount) slotDrift.resize(processedCount);
    ParallelSlots(processedCount, [&](int li) {
        int i = list[li];
        Brick* br = cpuOwners[i];
        Site* ss = cpuOwnerSites[i];
        br->hashDirty = true;
        if (!p.columns) br->faces.assign(&g.faceP[(size_t)i * B3], &g.faceP[(size_t)i * B3] + B3);
        if (p.columns) {
            br->colFlow.resize(512); FluidKernel::ColumnCurrent(g, p, i, br->colFlow.data());
            if (br->winCol.size() != 512) br->winCol.assign(512, 0);
            for (int k = 0; k < 512; ++k) br->winCol[k] += br->colFlow[k];
            ++br->winColN;
        }
        { // the skip's history for the next tick (#747): this tick's last two substeps' wet groups
            const uint32_t* m = &g.gmask[(size_t)i * 6];
            const int c0 = g.gcur, c1 = (g.gcur + 2) % 3;
            br->cpuMask[0] = m[c0 * 2]; br->cpuMask[1] = m[c0 * 2 + 1]; br->cpuMask[2] = m[c1 * 2]; br->cpuMask[3] = m[c1 * 2 + 1];
        }
        int drift = 0;
        if (g.flags[i] & 1u) {
            const uint32_t* c = &g.a[(size_t)i * B3];
            for (int k = 0; k < B3; ++k) {
                br->fill[k] = (uint8_t)(c[k] & 255u);
                br->flags[k] = (uint8_t)((br->flags[k] & ~kKindMask) | (((c[k] >> 8) & 255u) & kKindMask));
            }
            if (br->settled) drift = SettleDrift(*br);
        }
        slotDrift[li] = drift;
    });
    const bool flowSplit = EnvFlag("RAYLIBGAME_FLUID_FLOW_SPLIT"); // (#747) read once per tick, like the kernel's gFlowSplit
    for (int li = 0; li < processedCount; ++li) {
        int i = list[li];
        Brick* br = cpuOwners[i];
        Site* ss = cpuOwnerSites[i];
        const uint32_t fl = g.flags[i];
        if (g.sinkOut[i] && br->sinkRelease >= 0 && br->sinkRelease < (int)ss->releases.size()) ss->releases[br->sinkRelease].sinkUnits += (double)(int32_t)g.sinkOut[i];
        const bool nowFlow = flowSplit && (fl & (1u << 7)) != 0u;
        const bool flowEdge = nowFlow != br->flowing;
        br->flowing = nowFlow;
        if (fl & 1u) {
            const int drift = slotDrift[li];
            if (br->settled && drift <= kSettleDiff) br->changed = true;
            else {
                if (br->settled) { ++wakeGpu; br->settled = false; }
                Touch(br);
                for (int fc = 0; fc < 6; ++fc) if (Brick* o = br->nbr[fc]; o && RunsBeside(*o, fc)) { o->hashDirty = true; o->active = true; o->idle = 0; }
            }
        } else if (flowEdge) { // (#747) a flowing start or stop edge wakes the neighbours once; a flowing tick does not
            for (int fc = 0; fc < 6; ++fc) if (Brick* o = br->nbr[fc]; o && RunsBeside(*o, fc)) { o->active = true; o->idle = 0; }
        } else if (br->active && (br->idle += n) > kSleepSteps) {
            br->active = false;
            br->zeroFaces = true;
        }
        for (int face = 0; face < 6; ++face)
            if (fl & (2u << face)) {
                TraceRequest(br, face, br->nbr[face] != nullptr);
                if (Brick* o = br->nbr[face]) { o->hashDirty = true; o->active = true; o->idle = 0; }
                else ensureQueue.push_back({ ss, br->bi + d[face][0], br->bj + d[face][1], br->bk + d[face][2] });
            }
    }
    for (Brick* b : skipped) if (b->active && (b->idle += n) > kSleepSteps) { b->hashDirty = true; b->active = false; b->zeroFaces = true; }
    FlushEnsures();
    for (int li = 0; li < processedCount; ++li) if (!cpuOwners[list[li]]->active) { cpuOwners[list[li]]->faces.clear(); cpuOwners[list[li]]->carry.clear(); }
    // Zero faces for bricks that went to sleep
    for (int i = 0; i < cpuHigh; ++i) {
        Brick* b = cpuOwners[i];
        if (!b || !b->zeroFaces) continue;
        std::fill(&g.faceP[(size_t)i * B3], &g.faceP[(size_t)i * B3] + B3, FluidKernel::Vec4{});
        if (CarryOn()) std::fill(&g.carry[(size_t)i * B3 * 4], &g.carry[(size_t)i * B3 * 4] + (size_t)B3 * 4, (int16_t)0);
        b->zeroFaces = false;
    }
    if (gFluidCensus) { // (#747) the census on the persistent path too: same read-only pass, same env switch
        std::vector<char> skip(cpuHigh, 0);
        for (int i = 0; i < cpuHigh; ++i) skip[i] = cpuOwners[i] ? 1 : 0;
        for (int li = 0; li < processedCount; ++li) skip[list[li]] = 0;
        CensusCollect(cpuOwners, list, skip, cpuHigh, g.flags.data());
        if (gCensus.ticks % kCensusPrintEvery == 0 && !gTickTiming) FluidCensusPrint("tick"); // (!gTickTiming: the bench keeps its output to the one final block)
    }
}

// The census (#747): one read-only pass over the tick's slots, for the RAYLIBGAME_FLUID_CENSUS A/B. It reads the bricks and
// the grid's flags and writes counts only - no brick, no lock, no print - so the run is the run without it.
void CensusCollect(const std::vector<Brick*>& slots, const std::vector<int>& list, const std::vector<char>& skip, int ringStart, const uint32_t* flags) {
    if (!gFluidCensus) return;
    const int d[6][3] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } }; // nbr[0..5] = -x +x -y +y -z +z
    ++gCensus.ticks;
    gCensus.scanVisits += cpuScanVisits - gCensus.scanPrev; gCensus.scanPrev = cpuScanVisits;   // (#747 lane 202)
    gCensus.scanSleep += cpuScanSleep - gCensus.scanSleepPrev; gCensus.scanSleepPrev = cpuScanSleep;
    gCensus.processed += (long long)list.size();
    gCensus.ringOnly += (long long)slots.size() - ringStart;
    for (int i = 0; i < ringStart; ++i) if (skip[i]) slots[i]->cpuFarSkip ? ++gCensus.farSkipped : ++gCensus.lodSkipped;
    // Zeroes of a brick's flow vectors: the Vec4 faces, then the int16 currents (both are plain numbers here).
    const auto noFace = [](const std::vector<FluidKernel::Vec4>& v) {
        for (const FluidKernel::Vec4& e : v) if (e.x != 0.0f || e.y != 0.0f || e.z != 0.0f || e.w != 0.0f) return false;
        return true;
    };
    const auto noCurrent = [](const std::vector<int16_t>& v) {
        for (int16_t e : v) if (e != 0) return false;
        return true;
    };
    long long tS1 = 0, tS10 = 0, tS40 = 0; // (#747) this tick's stable-brick counts, for the ring
    for (int k : list) {
        Brick* b = slots[k];
        // Its cells: how many of the brick's 4096 are solid, wet, dry, and of the dry ones how many touch water.
        long long nSolid = 0, nWet = 0, nDry = 0, nDryWetNb = 0, nActive = 0;
        CensusPrevEntry* prevE = nullptr; // the fill the census saw last, if this very brick was seen
        { auto pit = gCensusPrev.find(b); if (pit != gCensusPrev.end() && pit->second.bi == b->bi && pit->second.bj == b->bj && pit->second.bk == b->bk) prevE = &pit->second; }
        for (int z = 0; z < B; ++z) for (int y = 0; y < B; ++y) for (int x = 0; x < B; ++x) {
            const int i = Idx(x, y, z);
            const bool solid = b->flags[i] & kSolid;
            const bool wet = !solid && b->fill[i] > 0;
            if (solid) ++nSolid; else if (wet) ++nWet; else ++nDry;
            // (#747) a non-solid cell whose fill changed since the census last saw it: which role the change plays.
            // Wet = non-solid and fill > 0; at z == B-1 there is no above, at z == 0 no below.
            if (!solid && prevE) {
                const uint8_t now = b->fill[i], prev = prevE->fill[i];
                if (now != prev) {
                    if (prev > 0 && now == 0) ++gCensus.roleChanged[kRoleDraining];
                    else if (prev == 0 && now > 0) ++gCensus.roleChanged[kRoleFilling];
                    else {
                        const bool lidded = z + 1 < B && (b->flags[i + B * B] & kSolid) != 0; // solid above: confined, however full
                        const bool wetAbove = z + 1 < B && (b->flags[i + B * B] & kSolid) == 0 && b->fill[i + B * B] > 0;
                        const bool wetBelow = z > 0 && (b->flags[i - B * B] & kSolid) == 0 && b->fill[i - B * B] > 0;
                        if (lidded) ++gCensus.roleChanged[kRoleInterior];
                        else if (z + 1 >= B || !wetAbove) ++gCensus.roleChanged[kRoleSurface];
                        else if (z == 0 || !wetBelow) ++gCensus.roleChanged[kRoleBed];
                        else ++gCensus.roleChanged[kRoleInterior];
                    }
                }
            }
            bool nbWet = false;
            for (int fc = 0; fc < 6 && !nbWet; ++fc) { // a face's neighbour cell: in this brick, or across the edge in the next one
                const int nx = x + d[fc][0], ny = y + d[fc][1], nz = z + d[fc][2];
                const bool inside = nx >= 0 && nx < B && ny >= 0 && ny < B && nz >= 0 && nz < B;
                const Brick* o = inside ? b : b->nbr[fc];
                if (!o || !o->ready) continue; // no brick, or one with no cells yet, is no water (the kernels treat it as a wall)
                const int ni = Idx((nx + B) % B, (ny + B) % B, (nz + B) % B);
                nbWet = (o->flags[ni] & kSolid) == 0 && o->fill[ni] > 0;
            }
            if (!wet && !solid && nbWet) ++nDryWetNb;
            if (wet || nbWet) ++nActive;
        }
        if (!prevE) prevE = &gCensusPrev[b]; // (#747) this tick's fill is the next tick's prev
        prevE->bi = b->bi; prevE->bj = b->bj; prevE->bk = b->bk; prevE->stamp = gCensus.ticks;
        std::copy(b->fill.begin(), b->fill.end(), prevE->fill.begin());
        gCensus.cellsSolid += nSolid; gCensus.cellsWet += nWet; gCensus.cellsDry += nDry;
        gCensus.cellsDryWetNb += nDryWetNb; gCensus.cellsActive += nActive; gCensus.cellsTotal += B3;
        // The active cells of a brick, as five buckets: nothing awake, a puddle, a pool, a channel, a basin's worth.
        if (nActive == 0) ++gCensus.hist[0];
        else if (nActive <= 16) ++gCensus.hist[1];
        else if (nActive <= 256) ++gCensus.hist[2];
        else if (nActive <= 1024) ++gCensus.hist[3];
        else ++gCensus.hist[4];
        // Why it ran (GUESS: this priority): the kernel's face request, its own change, the last upload, waking, or none.
        const uint32_t fl = flags ? flags[k] : 0u;
        if (fl & 0x7Eu) ++gCensus.wakeFlag;
        else if (fl & 1u) ++gCensus.wakeChanged;
        else if (b->upload) ++gCensus.wakeUpload;
        else if (b->idle < kSleepSteps) ++gCensus.wakeIdle;
        else ++gCensus.wakeOther;
        // (#747) stable fill: FNV-1a of fill, flags and shut (constants as at 5461-5468), and how many ticks it held.
        uint64_t h = 1469598103934665603ull;
        for (int i = 0; i < B3; ++i) {
            h = (h ^ b->fill[i]) * 1099511628211ull;
            h = (h ^ b->flags[i]) * 1099511628211ull;
            h = (h ^ b->shut[i]) * 1099511628211ull;
        }
        if (h == b->censusHash) b->censusStreak = (uint16_t)std::min((int)b->censusStreak + 1, 60000);
        else b->censusStreak = 0;
        b->censusHash = h;
        if (nWet > 0) { // a solid or dry brick is not stable water
            const bool hasFlow = !((b->faces.empty() || noFace(b->faces)) && (b->colFlow.empty() || noCurrent(b->colFlow)));
            const int filmUnits = WaterField::FilmMinFill(); // named filmUnits: filmMin is taken at 3180 in this scope
            bool hasFilm = false;
            for (int i = 0; i < B3 && !hasFilm; ++i) if (!(b->flags[i] & kSolid) && b->fill[i] > 0 && b->fill[i] < filmUnits) hasFilm = true;
            if (b->censusStreak >= 1) { ++gCensus.stable1; ++tS1; if (hasFlow) ++gCensus.stable1Flow; if (hasFilm) ++gCensus.stable1Film; }
            if (b->censusStreak >= 10) { ++gCensus.stable10; ++tS10; if (hasFlow) ++gCensus.stable10Flow; if (hasFilm) ++gCensus.stable10Film; }
            if (b->censusStreak >= 40) { ++gCensus.stable40; ++tS40; if (hasFlow) ++gCensus.stable40Flow; if (hasFilm) ++gCensus.stable40Film; }
        }
        // What kind of brick it is (GUESS: first match wins), the solid rock and the dry one before the flow ones.
        if (nSolid == B3) { ++gCensus.clsSolid; continue; }
        if (nWet == 0) { ++gCensus.clsDry; continue; }
        if ((b->faces.empty() || noFace(b->faces)) && (b->colFlow.empty() || noCurrent(b->colFlow))) { ++gCensus.clsNoFlow; continue; } // no momentum, no current: at rest
        if (b->steady) { ++gCensus.clsSteady; continue; }
        if (b->settled) { ++gCensus.clsSettled; continue; }
        // The column records as the CPU feeder builds them (BrickRecords, 1420): its own copy, since the census reads only.
        const Brick* up = b->nbr[5] && b->nbr[5]->ready ? b->nbr[5] : nullptr;
        const Brick* down = b->nbr[4] && b->nbr[4]->ready ? b->nbr[4] : nullptr;
        const auto word = [](const Brick* o, int i) { return (uint32_t)o->fill[i] | ((uint32_t)o->flags[i] << 8) | ((uint32_t)o->shut[i] << 24); };
        const int filmMin = WaterField::FilmMinFill();
        int nSimple = 0, nWetCol = 0;
        double maxDepth = 0.0; // m, the deepest water of the brick's columns (0 when none has any)
        int16_t maxFlow = 0;   // cm/s, the largest current of any column (0 when there is none)
        for (int col = 0; col < 256; ++col) {
            uint32_t c[16];
            for (int z = 0; z < B; ++z) c[z] = word(b, col + B * B * z);
            const uint32_t r = FluidKernel::ColumnRecord(c, up ? word(up, col) : FluidKernel::kNoCell, down ? word(down, col + B * B * (B - 1)) : FluidKernel::kNoCell, filmMin);
            if (FluidKernel::ColClass(r) == FluidKernel::kColSimple) ++nSimple;
            if (r != 0u) ++nWetCol;
            const double depth = (FluidKernel::ColSurface(r) - FluidKernel::ColBed(r)) / 255.0 * WaterField::CellSize();
            const double dm = FluidKernel::ColClass(r) == FluidKernel::kColNone ? 0.0 : depth; // a record with no water stands 0 deep
            if (dm > maxDepth) maxDepth = dm;
            for (int q = 0; q < 2; ++q) if (b->colFlow.size() == 512) maxFlow = std::max(maxFlow, (int16_t)std::abs((int)b->colFlow[2 * col + q]));
        }
        // Deep calm (GUESS: one simple column's worth of water, no other kind, over a metre, and no current of SteadyNet()
        // cm/s or more): a brick whose water stands still under its own weight.
        if (nSimple >= 1 && nWetCol == nSimple && maxDepth > 1.0 &&
            (b->colFlow.empty() || (double)std::abs((int)maxFlow) < (double)SteadyNet())) { ++gCensus.clsDeepCalm; continue; }
        // A film (GUESS: 5 cm): nothing of its water stands deeper than this.
        if (maxDepth < 0.05) { ++gCensus.clsThin; continue; }
        ++gCensus.clsOther;
    }
    // (#747) this tick's processed count and stable counts into the ring of the last kCensusRing ticks.
    gCensus.ringProc[gCensus.ringPos] = (long long)list.size();
    gCensus.ringS1[gCensus.ringPos] = tS1;
    gCensus.ringS10[gCensus.ringPos] = tS10;
    gCensus.ringS40[gCensus.ringPos] = tS40;
    gCensus.ringPos = (gCensus.ringPos + 1) % kCensusRing;
    if (gCensus.ringN < kCensusRing) ++gCensus.ringN;
    if (gCensus.ticks % kCensusPrevKeep == 0) // drop the entries of bricks not seen for a while (erased or long asleep)
        for (auto it = gCensusPrev.begin(); it != gCensusPrev.end();) it = it->second.stamp + kCensusPrevKeep <= gCensus.ticks ? gCensusPrev.erase(it) : std::next(it);
}

// One census block on stdout (#747): printf only, no locks, every share guarded against a zero divisor (ticks,
// processed, cellsTotal). A read of the counts CensusCollect writes.
void FluidCensusPrint(const char* label) {
    const auto pct = [](double v, double n) { return n > 0.0 ? 100.0 * v / n : 0.0; }; // %, guarded against a zero divisor
    printf("fluid census [%s]: %lld ticks, %.1f bricks processed/tick\n", label, gCensus.ticks, gCensus.ticks > 0 ? (double)gCensus.processed / (double)gCensus.ticks : 0.0);
    printf("  bricks: processed %lld  ring-only %lld  lod-skipped %lld  far-skipped %lld\n", gCensus.processed, gCensus.ringOnly, gCensus.lodSkipped, gCensus.farSkipped);
    printf("  scan: %.1f bricks visited/tick, %.1f passed over asleep (%lld visited, %lld asleep)\n", gCensus.ticks > 0 ? (double)gCensus.scanVisits / (double)gCensus.ticks : 0.0, gCensus.ticks > 0 ? (double)gCensus.scanSleep / (double)gCensus.ticks : 0.0, gCensus.scanVisits, gCensus.scanSleep);
    printf("  classes (%% of processed): solid %6.1f  dry %6.1f  no-flow %6.1f  steady %6.1f  settled %6.1f  deep-calm %6.1f  thin %6.1f  other %6.1f\n",
           pct((double)gCensus.clsSolid, (double)gCensus.processed), pct((double)gCensus.clsDry, (double)gCensus.processed),
           pct((double)gCensus.clsNoFlow, (double)gCensus.processed), pct((double)gCensus.clsSteady, (double)gCensus.processed),
           pct((double)gCensus.clsSettled, (double)gCensus.processed), pct((double)gCensus.clsDeepCalm, (double)gCensus.processed),
           pct((double)gCensus.clsThin, (double)gCensus.processed), pct((double)gCensus.clsOther, (double)gCensus.processed));
    printf("  cells (%% of cellsTotal): solid %6.1f  wet %6.1f  dry-empty %6.1f  dry-empty-wet-nb %6.1f  active %6.1f  total %lld\n",
           pct((double)gCensus.cellsSolid, (double)gCensus.cellsTotal), pct((double)gCensus.cellsWet, (double)gCensus.cellsTotal),
           pct((double)gCensus.cellsDry, (double)gCensus.cellsTotal), pct((double)gCensus.cellsDryWetNb, (double)gCensus.cellsTotal),
           pct((double)gCensus.cellsActive, (double)gCensus.cellsTotal), gCensus.cellsTotal);
    printf("  active cells/brick (%% of processed): 0 %6.1f  1-16 %6.1f  17-256 %6.1f  257-1024 %6.1f  1025-4096 %6.1f\n",
           pct((double)gCensus.hist[0], (double)gCensus.processed), pct((double)gCensus.hist[1], (double)gCensus.processed),
           pct((double)gCensus.hist[2], (double)gCensus.processed), pct((double)gCensus.hist[3], (double)gCensus.processed),
           pct((double)gCensus.hist[4], (double)gCensus.processed));
    printf("  awake (%% of processed): face-flag %6.1f  changed %6.1f  upload %6.1f  idle %6.1f  other %6.1f\n",
           pct((double)gCensus.wakeFlag, (double)gCensus.processed), pct((double)gCensus.wakeChanged, (double)gCensus.processed),
           pct((double)gCensus.wakeUpload, (double)gCensus.processed), pct((double)gCensus.wakeIdle, (double)gCensus.processed),
           pct((double)gCensus.wakeOther, (double)gCensus.processed));
    printf("  stable fill (%% of processed): >=1 %6.1f (flow %6.1f film %6.1f)  >=10 %6.1f (flow %6.1f film %6.1f)  >=40 %6.1f (flow %6.1f film %6.1f)\n",
           pct((double)gCensus.stable1, (double)gCensus.processed), pct((double)gCensus.stable1Flow, (double)gCensus.processed), pct((double)gCensus.stable1Film, (double)gCensus.processed),
           pct((double)gCensus.stable10, (double)gCensus.processed), pct((double)gCensus.stable10Flow, (double)gCensus.processed), pct((double)gCensus.stable10Film, (double)gCensus.processed),
           pct((double)gCensus.stable40, (double)gCensus.processed), pct((double)gCensus.stable40Flow, (double)gCensus.processed), pct((double)gCensus.stable40Film, (double)gCensus.processed));
    { // (#747) role shares over the changed cells; stable shares over the ring's ringN entries.
        const long long roleSum = gCensus.roleChanged[0] + gCensus.roleChanged[1] + gCensus.roleChanged[2] + gCensus.roleChanged[3] + gCensus.roleChanged[4];
        printf("  roles (%% of changed cells): bed %6.1f interior %6.1f surface %6.1f filling %6.1f draining %6.1f  changed %lld\n",
               pct((double)gCensus.roleChanged[kRoleBed], (double)roleSum), pct((double)gCensus.roleChanged[kRoleInterior], (double)roleSum),
               pct((double)gCensus.roleChanged[kRoleSurface], (double)roleSum), pct((double)gCensus.roleChanged[kRoleFilling], (double)roleSum),
               pct((double)gCensus.roleChanged[kRoleDraining], (double)roleSum), roleSum);
        long long sProc = 0, s1 = 0, s10 = 0, s40 = 0; // sums of the last ringN ticks
        for (int t = 0; t < gCensus.ringN; ++t) { sProc += gCensus.ringProc[t]; s1 += gCensus.ringS1[t]; s10 += gCensus.ringS10[t]; s40 += gCensus.ringS40[t]; }
        printf("  stable fill last %d ticks (%% of processed): >=1 %6.1f >=10 %6.1f >=40 %6.1f\n", gCensus.ringN,
               pct((double)s1, (double)sProc), pct((double)s10, (double)sProc), pct((double)s40, (double)sProc));
    }
}

// (#747) A ring brick the tick need not pack: fresh stats say no wet and no solid cell (any write since the
// recount sets changed), and no wet neighbour reads it - the brick below answers the same packed or absent;
// a wet lateral or above neighbour raises a wake flag the packed brick does not.
static bool RingTrimSkip(const Brick& o) {
    if (!o.statSet || o.statKinds != 0 || o.statSolid != 0 || o.changed) return false;
    for (int fc = 0; fc < 6; ++fc) {
        if (fc == 4) continue; // the brick below reads upward: equal for any state
        const Brick* d = o.nbr[fc];
        if (d && d->ready && !(d->statSet && d->statKinds == 0 && !d->changed)) return false;
    }
    return true;
}

void CpuTick(int n) {
    if (gCpuSlots) { CpuTickPersistent(n); return; }
    const bool ringTrim = EnvFlagOr("RAYLIBGAME_FLUID_RING_TRIM", true); // (#747) perf-path A/B, default on
    TickMarkBegin();
    n *= SubstepScale();
    std::vector<Brick*> slots;
    std::vector<Site*> slotSite;
    auto add = [&](Brick* b, Site* s) {
        if (!b || !b->ready || b->cpuSlot >= 0) return;
        b->cpuSlot = (int)slots.size();
        slots.push_back(b); slotSite.push_back(s);
    };
    std::vector<int> list;
    std::vector<char> skip; // RAYLIBGAME_CPU_LOD (#3650): slot is quiet, out of the list
    for (auto& s : sites)
        for (auto& kv : s->bricks) {
            Brick* b = kv.second.get();
            ++cpuScanVisits;
            if (!b->ready || !b->active) { ++cpuScanSleep; continue; }
            b->hashDirty = true; ++b->cpuFarAge; // (#3757)
            const bool quiet = gCpuLod && LodQuiet(*b); // #3650: keeps its slot, g.processed 0, out of the list
            b->cpuFarSkip = !quiet && b->cpuFarAge % 4 != 0 && FarSkip(*s, *b); // (#3757)
            add(b, s.get());
            if (quiet) { skip.resize(slots.size(), 0); skip[b->cpuSlot] = 1; ++cpuLodSkipped; }
            else if (b->cpuFarSkip) { skip.resize(slots.size(), 0); skip[b->cpuSlot] = 1; ++cpuFarSkipped; }
            // Its neighbours run too, as on the GPU (GpuTick 4.): not a brick of solid rock or a dry one above (#669) - those
            // are read-only ring here as there (#855: once bricks slept, running them here and not there parted CPU and GPU).
            for (int fc = 0; fc < 6; ++fc) if (Brick* o = b->nbr[fc]; o && (o->active || RunsBeside(*o, fc))) add(o, s.get());
        }
    const int ringStart = (int)slots.size();
    skip.resize(ringStart, 0);
    for (int i = 0; i < ringStart; ++i) if (!skip[i]) list.push_back(i);
    for (int i = 0; i < ringStart; ++i) for (Brick* o : slots[i]->nbr) { // read-only ring
        if (!o || !o->ready || o->cpuSlot >= 0) continue; // add() skips it anyway
        if (ringTrim && RingTrimSkip(*o)) { ++cpuRingTrimmed; continue; }
        ++cpuRingPacked;
        add(o, slotSite[i]);
    }
    TickMark();
    if (list.empty()) {
        for (int i = 0; i < ringStart; ++i) if (skip[i] && slots[i]->active && (slots[i]->idle += n) > kSleepSteps) { slots[i]->hashDirty = true; slots[i]->active = false; }
        for (Brick* b : slots) b->cpuSlot = -1;
        if (gFluidCensus) { // no grid yet: no flags
            CensusCollect(slots, list, skip, ringStart, nullptr);
            if (gCensus.ticks % kCensusPrintEvery == 0 && !gTickTiming) FluidCensusPrint("tick"); // (!gTickTiming: the bench keeps its output to the one final block)
        }
        return;
    }
    FluidKernel::Grid& g = cpuGrid;
    const int S = (int)slots.size();
    if ((int)g.processed.size() < S) g.resize(std::max(S, (int)g.processed.size() * 2));
    std::fill(g.flags.begin(), g.flags.begin() + S, 0u);
    std::fill(g.sinkOut.begin(), g.sinkOut.begin() + S, 0u);
    CpuFlowResolve(g);
    ParallelSlots(S, [&](int i) { // the slots' cells, faces, neighbours and skip history (each slot its own: in parallel, #747)
        Brick* b = slots[i];
        uint32_t* c = &g.a[(size_t)i * B3];
        for (int k = 0; k < B3; ++k) c[k] = b->fill[k] | ((uint32_t)b->flags[k] << 8) | ((uint32_t)b->target[k] << 16) | ((uint32_t)b->shut[k] << 24);
        std::copy(c, c + B3, &g.b[(size_t)i * B3]);
        if (b->faces.size() == (size_t)B3) std::copy(b->faces.begin(), b->faces.end(), &g.faceP[(size_t)i * B3]);
        else std::fill(&g.faceP[(size_t)i * B3], &g.faceP[(size_t)i * B3] + B3, FluidKernel::Vec4{});
        if (CarryOn()) { // #2762: the pairs' carries, as the faces
            int16_t* dst = &g.carry[(size_t)i * B3 * 4];
            if (b->carry.size() == (size_t)B3 * 4) std::copy(b->carry.begin(), b->carry.end(), dst); else std::fill(dst, dst + (size_t)B3 * 4, (int16_t)0);
        }
        if (PressureOn()) { // (#1168) the heads, as the faces; a brick new to the sim starts at none (the first substep fills them)
            if (b->press.size() == (size_t)B3) std::copy(b->press.begin(), b->press.end(), &g.pr[(size_t)i * B3]);
            else std::fill(&g.pr[(size_t)i * B3], &g.pr[(size_t)i * B3] + B3, 0);
        }
        for (int f = 0; f < 6; ++f) g.nbr[(size_t)i * 6 + f] = b->nbr[f] && b->nbr[f]->cpuSlot >= 0 ? b->nbr[f]->cpuSlot : -1;
        g.processed[i] = (i < ringStart && !skip[i]) ? 1 : 0;
        g.gRoot[i] = SiteGRoot(slotSite[i]); // (#1942)
        // The skip's history (#747), as the masks of substeps "0" (the last) and "2" (the one before): BeginTick adds the
        // groups wet now, the first substep (gcur 0 -> 1) reads 0 and 2.
        uint32_t* m = &g.gmask[(size_t)i * 6];
        m[0] = b->cpuMask[0]; m[1] = b->cpuMask[1]; m[2] = 0u; m[3] = 0u; m[4] = b->cpuMask[2]; m[5] = b->cpuMask[3];
    });
    TickMark();
    FluidKernel::Params p;
    for (int k = 0; k < 8; ++k) { p.minSpread[k] = kindMinSpread[k]; p.visc[k] = kindVisc[k]; KindFriction(k, p.frictionLin[k], p.frictionQuad[k]); }
    p.dt = kSubstepSeconds / SubstepScale();
    p.setCell(WaterField::CellSize(), ColumnCells());
    static const bool noEvap = EnvFlag("RAYLIBGAME_FLUID_NOEVAP");
    static const bool filmEvapOn = EnvFlagOr("RAYLIBGAME_FILM_EVAP", true); // (#3681) films below 2 cm evaporate
    // The dry-cell skip (#747): slots are new this tick. FLUID_CPU_FULLFIRST=1: its first substep runs every cell (the old
    // way, A/B); else the kernel clears the slots' scratch and seeds the wet groups from the cells, and every substep skips.
    static const bool fullFirst = EnvFlag("FLUID_CPU_FULLFIRST");
    const bool oneFan = EnvFlag("RAYLIBGAME_FLUID_ONEFANOUT"); // (#747) default off
    if (oneFan) {
        FluidKernel::TickFused(g, list, S, n, fullFirst, p, [&](int, FluidKernel::Params& q) {
            q.evaporate = !noEvap && ++cpuEvapTick % (kEvapEvery * (unsigned)SubstepScale()) == 0;
            q.filmEvap = q.evaporate && filmEvapOn;
        });
    } else {
        if (fullFirst) g.groupsFull = true;
        else FluidKernel::BeginTick(g, list, S);
        TickMark();
        for (int k = 0; k < n; ++k) {
            p.evaporate = !noEvap && ++cpuEvapTick % (kEvapEvery * (unsigned)SubstepScale()) == 0;
            p.filmEvap = p.evaporate && filmEvapOn; // (#3681) the same fire schedule
            FluidKernel::Substep(g, p, list);
        }
    }
    TickMark();
    CpuFlowRead(g);
    // Unpack, as the GPU readback (GpuTick 1.).
    static const int d[6][3] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };
    // Each slot's own brick back (cells, faces, the skip's history) and how far a settled one drifted, in parallel (#747);
    // then, in slot order as before, what that wakes or puts to sleep (it reaches other bricks).
    static std::vector<int> slotDrift;
    if ((int)slotDrift.size() < (int)list.size()) slotDrift.resize(list.size());
    ParallelSlots((int)list.size(), [&](int li) {
        const int i = list[li];
        Brick* br = slots[i];
        br->hashDirty = true;
        br->faces.assign(&g.faceP[(size_t)i * B3], &g.faceP[(size_t)i * B3] + B3);
        if (p.columns) {
            br->colFlow.resize(512); FluidKernel::ColumnCurrent(g, p, i, br->colFlow.data()); // the drawn current from the run bottoms (#3418)
            // The settle window's sum too, as takeColFlow does for the GPU readback: the settle rule below reads the window's mean
            // current, and from the last tick's alone the CPU and GPU runs settled a brick on different ticks (#3437: the parity
            // break of fluid/flow at traced tick 276, one unit moved in a brick the other had put to sleep).
            if (br->winCol.size() != 512) br->winCol.assign(512, 0);
            for (int k = 0; k < 512; ++k) br->winCol[k] += br->colFlow[k];
            ++br->winColN;
        }
        if (CarryOn()) br->carry.assign(&g.carry[(size_t)i * B3 * 4], &g.carry[(size_t)i * B3 * 4] + (size_t)B3 * 4);
        if (PressureOn()) br->press.assign(&g.pr[(size_t)i * B3], &g.pr[(size_t)i * B3] + B3); // (#1168)
        { // the skip's history for the next tick (#747): this tick's last two substeps' wet groups
            const uint32_t* m = &g.gmask[(size_t)i * 6];
            const int c0 = g.gcur, c1 = (g.gcur + 2) % 3;
            br->cpuMask[0] = m[c0 * 2]; br->cpuMask[1] = m[c0 * 2 + 1]; br->cpuMask[2] = m[c1 * 2]; br->cpuMask[3] = m[c1 * 2 + 1];
        }
        int drift = 0;
        if (g.flags[i] & 1u) {
            const uint32_t* c = &g.a[(size_t)i * B3];
            for (int k = 0; k < B3; ++k) {
                br->fill[k] = (uint8_t)(c[k] & 255u);
                br->flags[k] = (uint8_t)((br->flags[k] & ~kKindMask) | (((c[k] >> 8) & 255u) & kKindMask));
            }
            if (br->settled) drift = SettleDrift(*br);
        }
        slotDrift[li] = drift;
    });
    TickMark();
    const bool flowSplit = EnvFlag("RAYLIBGAME_FLUID_FLOW_SPLIT"); // (#747) read once per tick, like the kernel's gFlowSplit
    for (int li = 0; li < (int)list.size(); ++li) {
        const int i = list[li];
        Brick* br = slots[i];
        const uint32_t fl = g.flags[i];
        if (g.sinkOut[i] && br->sinkRelease >= 0 && br->sinkRelease < (int)slotSite[i]->releases.size()) slotSite[i]->releases[br->sinkRelease].sinkUnits += (double)(int32_t)g.sinkOut[i]; // net, signed (#875) // #656
        const bool nowFlow = flowSplit && (fl & (1u << 7)) != 0u;
        const bool flowEdge = nowFlow != br->flowing;
        br->flowing = nowFlow;
        if (fl & 1u) {
            const int drift = slotDrift[li];
            if (br->settled && drift <= kSettleDiff) br->changed = true; // a resting brick at the edge: stays asleep (#366)
            else {
                if (br->settled) { ++wakeGpu; br->settled = false; }
                Touch(br);
                for (int fc = 0; fc < 6; ++fc) if (Brick* o = br->nbr[fc]; o && RunsBeside(*o, fc)) { o->hashDirty = true; o->active = true; o->idle = 0; }
            }
        } else if (flowEdge) { // (#747) a flowing start or stop edge wakes the neighbours once; a flowing tick does not
            for (int fc = 0; fc < 6; ++fc) if (Brick* o = br->nbr[fc]; o && RunsBeside(*o, fc)) { o->active = true; o->idle = 0; }
        } else if (br->active && (br->idle += n) > kSleepSteps) {
            br->active = false;
        }
        // A face request: the neighbour brick is made if missing, woken if asleep (#680: the column pairs ask for sleeping ones).
        for (int face = 0; face < 6; ++face)
            if (fl & (2u << face)) {
                TraceRequest(br, face, br->nbr[face] != nullptr);
                if (Brick* o = br->nbr[face]) { o->hashDirty = true; o->active = true; o->idle = 0; }
                else ensureQueue.push_back({ slotSite[i], br->bi + d[face][0], br->bj + d[face][1], br->bk + d[face][2] });
            }
    }
    for (int i = 0; i < ringStart; ++i) if (skip[i] && slots[i]->active && (slots[i]->idle += n) > kSleepSteps) { slots[i]->hashDirty = true; slots[i]->active = false; }
    TickMark();
    FlushEnsures(); // the missing bricks asked for, in one fixed order (#982)
    for (int i = 0; i < ringStart; ++i) if (!slots[i]->active) { slots[i]->faces.clear(); slots[i]->carry.clear(); } // asleep: no momentum (#855, GpuTick)
    for (Brick* b : slots) b->cpuSlot = -1;
    TickMark();
    if (gFluidCensus) {
        CensusCollect(slots, list, skip, ringStart, g.flags.data());
        if (gCensus.ticks % kCensusPrintEvery == 0 && !gTickTiming) FluidCensusPrint("tick"); // (!gTickTiming: the bench keeps its output to the one final block)
    }
}

} // namespace

// The CPU fluid timing bench (#3650), built straight through the sim: no world, no window, no GPU.
namespace {
// The bench ground: solid below height `top` cells of the site's y axis, the terrain's density gradient over it. The
// test-only ReclassField (4398) is not usable here (a normal build has no tests), so the bench keeps its own.
class BenchGround : public DensityField {
public:
    explicit BenchGround(float top_) : top(top_) {}
    float baseDensity(Vector3 p) const override { return ISO_LEVEL - (p.y - top * WaterField::CellSize()) * DENSITY_GRADIENT / kVoxelSize; }
    VoxelMaterial material(Vector3, float) const override { return VoxelMaterial::Rock; }
    Vector3 fallbackUp(Vector3) const override { return { 0, 1, 0 }; }
    float maxRadius() const override { return 1e6f; }
private:
    float top; // m: the ground's top over the site's origin
};
constexpr int kbenchN = 6, kbenchWaterTop = 12; // 6 x 6 bricks of 4 m = 24 x 24 m; water rows 1-12 = 3 m (#3650)
// The bench site: n x n (default 6) bricks on BenchGround, the wet ones (lake: all; dam break: the west n / 2
// columns) filled to 255 over their open cells from row 1 up, wired over the grid. The site joins the sim's list, so
// CpuTick runs it as any site's bricks.
std::unique_ptr<Site> BenchScene(bool lake, int bricks = kbenchN * kbenchN) {
    const int n = std::max(2, (int)std::ceil(std::sqrt((double)std::max(bricks, 1))));
    auto site = std::make_unique<Site>();
    site->origin = { 0, 0, 0 }; site->e = { 1, 0, 0 }; site->n = { 0, 0, 1 }; site->u = { 0, 1, 0 };
    Site& s = *site;
    std::vector<std::vector<Brick*>> bs(n, std::vector<Brick*>(n)); // [bi][bj], west to east, south to north
    BodyRef ref; ref.field = std::make_shared<BenchGround>(1.0f);
    for (int bj = 0; bj < n; ++bj)
        for (int bi = 0; bi < n; ++bi) {
            auto up = std::make_unique<Brick>();
            up->bi = bi; up->bj = bj;
            uint8_t faces = 0;
            up->keepFill = false; up->displace = false;
            ::Classify(s, *up, ref, faces);
            if (lake || bi < n / 2)
                for (int z = 1; z <= kbenchWaterTop; ++z)
                    for (int y = 0; y < B; ++y)
                        for (int x = 0; x < B; ++x) { int i = Idx(x, y, z); if (!(up->flags[i] & kSolid)) up->fill[i] = 255; }
            bs[bi][bj] = up.get();
            s.bricks[Key(bi, bj, 0)] = std::move(up);
        }
    for (int bj = 0; bj < n; ++bj)
        for (int bi = 0; bi < n; ++bi) {
            if (bi + 1 < n) { bs[bi][bj]->nbr[1] = bs[bi + 1][bj]; bs[bi + 1][bj]->nbr[0] = bs[bi][bj]; } // east and back
            if (bj + 1 < n) { bs[bi][bj]->nbr[3] = bs[bi][bj + 1]; bs[bi][bj + 1]->nbr[2] = bs[bi][bj]; } // north and back
            bs[bi][bj]->ready = true; bs[bi][bj]->active = true;
        }
    return site;
}
constexpr int kCanalLen = 6, kCanalWide = 2; // 6 x 2 bricks of 4 m = 24 x 8 m (#747)
constexpr int kSteadySettle = 100; // (#747) ticks the steady scene runs before the census counts and the bench times
// (#747) The sink deletes only while its fill is above this, and the source forces its column to 255 every substep. A sink target
// far below the channel's fill (64) drained 3.4% of the water in the settle and 10.1% in the next 300 ticks; 253 (just under the
// full cells upstream) holds it to 0.03% and 0.08% (headless -O1, measured over targets 64, 200, 235, 245, 250, 253).
constexpr uint8_t kSteadySinkTarget = 253;
// (#747) Steady-flow bench scene, built like BenchScene: no world, no window, no GPU. Canal (river = false):
// the west 2 columns (bi < 2) wet rows 1..12 at fill 255, the rest dry - the head drives an eastward flow.
// River (river = true): each column's channel brick (bj == bi % 2) wet rows 1..8 at 255, the rest dry.
// structures: one structure brick per row at bi == 3 - cells z 0..7 forced solid (fill 0), open cells
// z 8..15 wet at 255. The fill loop runs z 0..B-1, so the open cells z 8..15 do end up wet.
std::unique_ptr<Site> BenchCanalScene(bool river, bool structures, bool steady = false) {
    auto site = std::make_unique<Site>();
    site->origin = { 0, 0, 0 }; site->e = { 1, 0, 0 }; site->n = { 0, 0, 1 }; site->u = { 0, 1, 0 };
    Site& s = *site;
    std::vector<std::vector<Brick*>> bs(kCanalLen, std::vector<Brick*>(kCanalWide));
    BodyRef ref; ref.field = std::make_shared<BenchGround>(1.0f);
    for (int bj = 0; bj < kCanalWide; ++bj)
        for (int bi = 0; bi < kCanalLen; ++bi) {
            auto up = std::make_unique<Brick>();
            up->bi = bi; up->bj = bj;
            uint8_t faces = 0;
            up->keepFill = false; up->displace = false;
            ::Classify(s, *up, ref, faces);
            const int top = river ? 8 : 12;
            const bool wet = river ? (bj == bi % 2) : (bi < 2);
            if (wet)
                for (int z = 1; z <= top; ++z)
                    for (int y = 0; y < B; ++y)
                        for (int x = 0; x < B; ++x) { int i = Idx(x, y, z); if (!(up->flags[i] & kSolid)) up->fill[i] = 255; }
            if (structures && bi == 3)
                for (int z = 0; z < B; ++z)
                    for (int y = 0; y < B; ++y)
                        for (int x = 0; x < B; ++x) {
                            int i = Idx(x, y, z);
                            if (z < 8) { up->flags[i] |= kSolid; up->fill[i] = 0; }
                            else if (!(up->flags[i] & kSolid)) up->fill[i] = 255;
                        }
            if (steady) {
                // Wall the channel: outer cells solid, interior open and full
                for (int z = 0; z < B; ++z)
                    for (int y = 0; y < B; ++y)
                        for (int x = 0; x < B; ++x) {
                            int i = Idx(x, y, z);
                            if (z == 0 || z >= 11 || y == 0 || y == 15 || (x == 0 && bi == 0) || (x == 15 && bi == 5)) {
                                up->flags[i] |= kSolid; up->fill[i] = 0; up->target[i] = 0;
                            } else {
                                up->flags[i] = kDug; up->fill[i] = 255; up->target[i] = 0;
                            }
                        }
                // Source at the west end
                if (bi == 0)
                    for (int z = 1; z <= 10; ++z) {
                        int i = Idx(1, 8, z);
                        up->flags[i] = kSource | kStatic; up->target[i] = up->fill[i] = 255;
                    }
                // Sink at the east end
                if (bi == 5)
                    for (int z = 1; z <= 10; ++z) {
                        int i = Idx(14, 8, z);
                        up->flags[i] = kSource | kStatic | kSink; up->target[i] = kSteadySinkTarget; up->fill[i] = 255;
                    }
            }
            bs[bi][bj] = up.get();
            s.bricks[Key(bi, bj, 0)] = std::move(up);
        }
    for (int bj = 0; bj < kCanalWide; ++bj)
        for (int bi = 0; bi < kCanalLen; ++bi) {
            if (bi + 1 < kCanalLen) { bs[bi][bj]->nbr[1] = bs[bi + 1][bj]; bs[bi + 1][bj]->nbr[0] = bs[bi][bj]; } // east and back
            if (bj + 1 < kCanalWide) { bs[bi][bj]->nbr[3] = bs[bi][bj + 1]; bs[bi][bj + 1]->nbr[2] = bs[bi][bj]; } // north and back
            bs[bi][bj]->ready = true; bs[bi][bj]->active = true;
        }
    return site;
}
// Dam-break scene: 14 x 5 x 9 bricks of 4 m; reservoir (bi 0..5), wall (bi == 6) with `outlets` 2 m holes, clamped 1..6.
std::unique_ptr<Site> BenchSceneDam(int outlets) {
    const int o = std::clamp(outlets, 1, 6);
    auto site = std::make_unique<Site>();
    site->index = (int)sites.size();
    site->origin = { 0, 0, 0 }; site->e = { 1, 0, 0 }; site->n = { 0, 0, 1 }; site->u = { 0, 1, 0 };
    Site& s = *site;
    std::vector<std::vector<std::vector<Brick*>>> bs(14, std::vector<std::vector<Brick*>>(5, std::vector<Brick*>(9)));
    for (int bk = 0; bk < 9; ++bk)
        for (int bj = 0; bj < 5; ++bj)
            for (int bi = 0; bi < 14; ++bi) {
                auto up = std::make_unique<Brick>();
                up->bi = bi; up->bj = bj; up->bk = bk;
                up->keepFill = false; up->displace = false;
                const bool wall = (bi == 6 && bk >= 1 && bk <= 8);
                if (bk == 0 || wall) // the floor, or the wall
                    for (int z = 0; z < B; ++z)
                        for (int y = 0; y < B; ++y)
                            for (int x = 0; x < B; ++x) up->flags[Idx(x, y, z)] = kSolid;
                if (wall)
                    for (int i = 0; i < o; ++i)
                        if (bk == 2 + i) // a hole: one 2 m band, cells z 4..11, every x and y
                            for (int z = 4; z <= 11; ++z)
                                for (int y = 0; y < B; ++y)
                                    for (int x = 0; x < B; ++x) {
                                        int c = Idx(x, y, z);
                                        up->flags[c] = kDug;
                                        up->fill[c] = 0;
                                    }
                if (bi >= 0 && bi <= 5 && bk >= 1 && bk <= 7) // the reservoir's water: whole bricks
                    for (int z = 0; z < B; ++z)
                        for (int y = 0; y < B; ++y)
                            for (int x = 0; x < B; ++x) {
                                int c = Idx(x, y, z);
                                up->flags[c] = kDug;
                                up->fill[c] = 255;
                            }
                bs[bi][bj][bk] = up.get();
                s.bricks[Key(bi, bj, bk)] = std::move(up);
            }
    const int d[6][3] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };
    for (int bk = 0; bk < 9; ++bk)
        for (int bj = 0; bj < 5; ++bj)
            for (int bi = 0; bi < 14; ++bi) {
                Brick* b = bs[bi][bj][bk];
                b->ready = true;
                b->active = true;
                for (int f = 0; f < 6; ++f) {
                    const int ni = bi + d[f][0], nj = bj + d[f][1], nk = bk + d[f][2];
                    if (ni < 0 || ni >= 14 || nj < 0 || nj >= 5 || nk < 0 || nk >= 9) continue;
                    Brick* nb = bs[ni][nj][nk];
                    b->nbr[f] = nb;
                    nb->nbr[f ^ 1] = b; // both ways, as Site::ensure does
                }
            }
    return site;
}
long long BenchVolume(const Site& s) { // every brick's fill units summed (LodRig::Total, 4592)
    long long t = 0;
    for (const auto& kv : s.bricks) for (uint8_t f : kv.second->fill) t += f;
    return t;
}
// (#747) Asleep bench scene, built like BenchScene: a 324-brick lake born asleep; !still pours one ripple at one
// edge, still leaves every brick asleep so a tick measures the scan alone.
std::unique_ptr<Site> AsleepBenchScene(bool still) {
    constexpr int n = 18; // 18 x 18 = 324 bricks
    auto site = std::make_unique<Site>();
    site->origin = { 0, 0, 0 }; site->e = { 1, 0, 0 }; site->n = { 0, 0, 1 }; site->u = { 0, 1, 0 };
    Site& s = *site;
    std::vector<std::vector<Brick*>> bs(n, std::vector<Brick*>(n)); // [bi][bj], west to east, south to north
    BodyRef ref; ref.field = std::make_shared<BenchGround>(1.0f);
    for (int bj = 0; bj < n; ++bj)
        for (int bi = 0; bi < n; ++bi) {
            auto up = std::make_unique<Brick>();
            up->bi = bi; up->bj = bj;
            uint8_t faces = 0;
            up->keepFill = false; up->displace = false;
            ::Classify(s, *up, ref, faces);
            for (int z = 1; z <= kbenchWaterTop; ++z)
                for (int y = 0; y < B; ++y)
                    for (int x = 0; x < B; ++x) { int i = Idx(x, y, z); if (!(up->flags[i] & kSolid)) up->fill[i] = 255; }
            if (!still && bi == 9 && bj == 17) // the one ripple, poured at one edge
                for (int z = kbenchWaterTop + 1; z <= kbenchWaterTop + 2; ++z)
                    for (int y = 7; y <= 9; ++y)
                        for (int x = 7; x <= 9; ++x) { int i = Idx(x, y, z); if (!(up->flags[i] & kSolid)) up->fill[i] = 255; }
            bs[bi][bj] = up.get();
            s.bricks[Key(bi, bj, 0)] = std::move(up);
        }
    for (int bj = 0; bj < n; ++bj)
        for (int bi = 0; bi < n; ++bi) {
            if (bi + 1 < n) { bs[bi][bj]->nbr[1] = bs[bi + 1][bj]; bs[bi + 1][bj]->nbr[0] = bs[bi][bj]; } // east and back
            if (bj + 1 < n) { bs[bi][bj]->nbr[3] = bs[bi][bj + 1]; bs[bi][bj + 1]->nbr[2] = bs[bi][bj]; } // north and back
            bs[bi][bj]->ready = true;
            bs[bi][bj]->active = !still && bi == 9 && bj == 17; // only the pour brick is awake, the rest are born asleep
            bs[bi][bj]->idle = kSleepSteps + 1;
        }
    return site;
}
// Publish bench scene (#472, #3650): builds siteCount sites of n x n bricks on BenchGround, returns every brick in build order.
std::vector<Brick*> PublishBenchScene(int siteCount, int n) {
    WaterField::Clear(); CpuSlotTableClear();
    std::vector<Brick*> all;
    for (int si = 0; si < siteCount; ++si) {
        auto site = std::make_unique<Site>();
        site->index = (int)sites.size();
        site->origin = { 0, 0, 0 }; site->e = { 1, 0, 0 }; site->n = { 0, 0, 1 }; site->u = { 0, 1, 0 };
        Site& s = *site;
        std::vector<std::vector<Brick*>> bs(n, std::vector<Brick*>(n));
        BodyRef ref; ref.field = std::make_shared<BenchGround>(1.0f);
        for (int bj = 0; bj < n; ++bj)
            for (int bi = 0; bi < n; ++bi) {
                auto up = std::make_unique<Brick>();
                up->bi = bi; up->bj = bj;
                uint8_t faces = 0;
                up->keepFill = false; up->displace = false;
                ::Classify(s, *up, ref, faces);
                for (int z = 1; z <= kbenchWaterTop; ++z)
                    for (int y = 0; y < B; ++y)
                        for (int x = 0; x < B; ++x) { int i = Idx(x, y, z); if (!(up->flags[i] & kSolid)) up->fill[i] = 255; }
                bs[bi][bj] = up.get();
                all.push_back(up.get());
                s.bricks[Key(bi, bj, 0)] = std::move(up);
            }
        for (int bj = 0; bj < n; ++bj)
            for (int bi = 0; bi < n; ++bi) {
                if (bi + 1 < n) { bs[bi][bj]->nbr[1] = bs[bi + 1][bj]; bs[bi + 1][bj]->nbr[0] = bs[bi][bj]; }
                if (bj + 1 < n) { bs[bi][bj]->nbr[3] = bs[bi][bj + 1]; bs[bi][bj + 1]->nbr[2] = bs[bi][bj]; } // north and back
                bs[bi][bj]->ready = true; bs[bi][bj]->active = false; bs[bi][bj]->idle = kSleepSteps + 1;
            }
        sites.push_back(std::move(site));
    }
    return all;
}
void SteadySamplePrint(const Site& s, int tick) {
    int wet = 0, dry = 0;
    long long units = 0;
    for (const auto& kv : s.bricks) {
        const Brick& b = *kv.second;
        bool brickWet = false;
        for (int i = 0; i < B3; ++i) {
            if (b.flags[i] & kSolid) continue;
            if (b.fill[i] > 0) { brickWet = true; break; }
        }
        if (brickWet) ++wet; else ++dry;
        for (uint8_t f : b.fill) units += f;
    }
    printf("  steady sample tick %d: %d wet / %d dry bricks, %.3f m^3\n", tick, wet, dry,
           (double)units * WaterField::CellVolume() / 255.0);
}
} // namespace

// (#747) The last RunCpuBench run's brick census: means per tick over every tick of every repeat; the three means
// sum to every brick of the scene. tail* = means over the run's last 100 ticks, finalAwake = awake count after
// the last repeat's last tick.
struct CpuBenchCensus {
    double awakeMean = 0.0, steadyMean = 0.0, asleepMean = 0.0;
    double tailAwakeMean = 0.0, tailSteadyMean = 0.0, tailAsleepMean = 0.0;
    int tailTicks = 0, finalAwake = 0;
};
CpuBenchCensus gCpuBenchCensus;

// ---------------------------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------------------------

// (#747) The dam bench flag's parse; see fluid.h. Pure: the env it fills is read by RunCpuBench.
Fluid::DamBenchArgs Fluid::ParseDamBenchArgs(const char* ticksS, const char* repeatsS, const char* outletsS) {
    Fluid::DamBenchArgs a;
    auto num = [](const char* s, int def) { return s && s[0] >= '0' && s[0] <= '9' ? atoi(s) : def; };
    a.ticks = num(ticksS, 1200);
    a.repeats = num(repeatsS, 3);
    a.sceneEnv = "dam";
    a.outletsEnv = std::to_string(std::clamp(num(outletsS, 6), 1, 6));
    return a;
}

Fluid::CpuBenchResult Fluid::RunCpuBench(bool lake, int ticks, int repeats, int bricks) {
    Fluid::CpuBenchResult res;
    res.slots = gCpuSlots; res.lod = gCpuLod; // the switches as the run saw them (the bench honours them, #3650)
    // (#3757) Bench focus: RAYLIBGAME_BENCH_FOCUS_OFFSET (metres, 0 = no focus) sits this far +x from the basin centre.
    const char* foEnv = getenv("RAYLIBGAME_BENCH_FOCUS_OFFSET");
    const double focusOff = foEnv ? atof(foEnv) : 0.0;
    if (focusOff > 0.0) { gCpuFoci = { { 0, DVec3(12.0 + focusOff, 0.0, 0.0) } }; }
    else gCpuFoci.clear(); // unset or <= 0: no focus, the run is unchanged
    // (#747) RAYLIBGAME_BENCH_SCENE picks the bench scene: "dam" (outlets from RAYLIBGAME_BENCH_DAM_OUTLETS, default 6,
    // clamped 1..6), "asleep" or "asleep-still"; unset or any other value: BenchScene, the run is unchanged.
    const char* sceneEnv = getenv("RAYLIBGAME_BENCH_SCENE"); // one read for all three scenes
    const std::string sceneName = sceneEnv ? sceneEnv : "";
    const bool asleepScene = sceneName == "asleep" || sceneName == "asleep-still";
    if (ticks < 1) ticks = 1;
    if (repeats < 1) repeats = 1;
    if (bricks < 4) bricks = 4;
    bool massOk = true;
    FluidKernel::SetPassTiming(true); gTickTiming = true;
    for (int k = 0; k < kSecCount; ++k) gTickSecMs[k] = 0.0;
    long long awakeSum = 0, skippedSum = 0, farSum = 0, censusAwakeSum = 0, censusSteadySum = 0, censusAsleepSum = 0;
    int ticksRun = 0;
    // (#747) ring of the last 100 ticks' census counts
    int ringAwake[100] = { 0 }, ringSteady[100] = { 0 }, ringAsleep[100] = { 0 };
    int ringNext = 0, ringCount = 0, finalAwake = 0;
    gCensus.Reset();
    for (int r = 0; r < repeats; ++r) {
        CpuSlotTableClear(); cpuLodSkipped = 0; cpuFarSkipped = 0; // a fresh slot table and counter per repeat
        std::unique_ptr<Site> scene;
        if (sceneName == "dam") {
            const char* outEnv = getenv("RAYLIBGAME_BENCH_DAM_OUTLETS");
            const int outlets = outEnv ? std::clamp(atoi(outEnv), 1, 6) : 6;
            scene = BenchSceneDam(outlets);
        } else if (asleepScene) {
            scene = AsleepBenchScene(sceneName == "asleep-still");
        } else {
            scene = BenchScene(lake, bricks);
        }
        Site* sp = scene.get();
        sites.push_back(std::move(scene));
        const long long start = BenchVolume(*sp);
        if (r == 0) res.volumeStart = (double)start * WaterField::CellVolume() / 255.0; // m^3: a fill unit is CellVolume / 255
        int awake = 0, censusAwake = 0, censusSteady = 0, censusAsleep = 0;
        for (int t = 0; t < ticks; ++t) {
            for (auto& kv : sp->bricks) { kv.second->changed = false; if (kv.second->ready && kv.second->active) { ++awake; if (kv.second->steady) ++censusSteady; else ++censusAwake; } else if (kv.second->ready) ++censusAsleep; }
            cpuEvapTick = 0; // evaporation fires every kEvapEvery = 2400 substeps (2788): the reset keeps repeats identical, mass exact
            const long long skipped0 = cpuLodSkipped;
            const long long far0 = cpuFarSkipped;
            const auto t0 = std::chrono::steady_clock::now();
            CpuTick(3); // the tick a step job runs (RunJob, 1548)
            const auto t1 = std::chrono::steady_clock::now();
            res.ms.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());
            ringAwake[ringNext] = censusAwake; ringSteady[ringNext] = censusSteady; ringAsleep[ringNext] = censusAsleep;
            ringNext = (ringNext + 1) % 100; if (ringCount < 100) ++ringCount;
            awakeSum += awake; awake = 0; censusAwakeSum += censusAwake; censusSteadySum += censusSteady; censusAsleepSum += censusAsleep; censusAwake = censusSteady = censusAsleep = 0; skippedSum += cpuLodSkipped - skipped0; farSum += cpuFarSkipped - far0; ++ticksRun;
        }
        const long long end = BenchVolume(*sp);
        if (end != start) massOk = false;
        if (r + 1 == repeats) res.volumeEnd = (double)end * WaterField::CellVolume() / 255.0; // m^3, as volumeStart
        int awakeNow = 0;
        for (const auto& kv : sp->bricks) if (kv.second->ready && kv.second->active) ++awakeNow;
        finalAwake = awakeNow; // the last repeat's count is the end state
        CpuSlotTableClear(); // before the site goes: the table's Brick* would dangle (the next clear writes through them)
        sites.pop_back();
    }
    gCpuBenchCensus = { (double)censusAwakeSum / ticksRun, (double)censusSteadySum / ticksRun, (double)censusAsleepSum / ticksRun };
    double tailAwake = 0.0, tailSteady = 0.0, tailAsleep = 0.0;
    for (int i = 0; i < ringCount; ++i) { tailAwake += ringAwake[i]; tailSteady += ringSteady[i]; tailAsleep += ringAsleep[i]; }
    gCpuBenchCensus.tailAwakeMean = tailAwake / ringCount; // ringCount >= 1: ticks >= 1
    gCpuBenchCensus.tailSteadyMean = tailSteady / ringCount;
    gCpuBenchCensus.tailAsleepMean = tailAsleep / ringCount;
    gCpuBenchCensus.tailTicks = ringCount;
    gCpuBenchCensus.finalAwake = finalAwake;
    gTickTiming = false; FluidKernel::SetPassTiming(false);
    // (#747) ms per tick per host section and kernel pass, averaged over every tick.
    static const char* const kPassNames[4] = { "pass0-fall", "pass1-plan", "pass2-apply", "pass3-move" };
    double pt[4] = { 0.0, 0.0, 0.0, 0.0 };
    FluidKernel::PassTimingMs(pt);
    if (gCpuSlots) printf("  cpu-fluid host sections: not measured on the persistent-slot path\n");
    for (int k = 0; k < kSecCount; ++k) printf("  cpu-fluid %-11s %8.4f ms/tick\n", kSecNames[k], gTickSecMs[k] / ticksRun);
    for (int k = 0; k < 4; ++k) printf("  cpu-fluid %-11s %8.4f ms/tick\n", kPassNames[k], pt[k] / ticksRun);
    FluidCensusPrint("bench");
    double pb[4] = { 0.0, 0.0, 0.0, 0.0 };
    FluidKernel::PassBusyMs(pb);
    for (int k = 0; k < 4; ++k) printf("  cpu-fluid %-11s %8.4f ms/tick busy, %5.2fx of wall\n", kPassNames[k], pb[k] / ticksRun, pt[k] > 0.0 ? pb[k] / pt[k] : 0.0);
    if (asleepScene || sceneName == "dam") printf("  cpu-fluid census: awake %.1f / steady %.1f / asleep %.1f bricks per tick (awake excludes steady; the three sum to the scene's bricks)\n", gCpuBenchCensus.awakeMean, gCpuBenchCensus.steadyMean, gCpuBenchCensus.asleepMean);
    if (asleepScene || sceneName == "dam") printf("  cpu-fluid census tail (%d ticks): awake %.1f / steady %.1f / asleep %.1f bricks per tick, final awake %d bricks\n", gCpuBenchCensus.tailTicks, gCpuBenchCensus.tailAwakeMean, gCpuBenchCensus.tailSteadyMean, gCpuBenchCensus.tailAsleepMean, gCpuBenchCensus.finalAwake);
    gCpuFoci.clear();
    res.awakeMean = (double)awakeSum / ticksRun;
    res.lodSkippedMean = (double)skippedSum / ticksRun;
    res.farSkippedMean = (double)farSum / ticksRun;
    res.massOk = massOk;
    return res;
}

Fluid::SteadyBenchResult Fluid::RunSteadyBench(bool river, int ticks, int repeats, int structures, bool steady) {
    Fluid::SteadyBenchResult res;
    if (ticks < 1) ticks = 1;
    if (repeats < 1) repeats = 1;
    bool massOk = true;
    long long awakeSum = 0;
    int ticksRun = 0;
    for (int r = 0; r < repeats; ++r) {
        CpuSlotTableClear();
        std::unique_ptr<Site> scene = BenchCanalScene(river, structures != 0, steady);
        Site* sp = scene.get();
        sites.push_back(std::move(scene));
        if (steady) { // (#747) settle: the prefilled scene finds its equilibrium before anything is counted or timed
            const long long v0 = BenchVolume(*sp);
            for (int t = 0; t < kSteadySettle; ++t) { // no CpuSlotTableClear() inside a tick loop (#747)
                for (auto& kv : sp->bricks) kv.second->changed = false;
                cpuEvapTick = 0;
                CpuTick(3);
            }
            gCensus.Reset(); // counters, ring and prev table; the streaks live on the bricks
            for (auto& kv : sp->bricks) { kv.second->censusHash = 0; kv.second->censusStreak = 0; }
            printf("bench: cpu-fluid steady: settle %d ticks, water %.3f -> %.3f m^3\n", kSteadySettle,
                   (double)v0 * WaterField::CellVolume() / 255.0, (double)BenchVolume(*sp) * WaterField::CellVolume() / 255.0);
        }
        const long long start = BenchVolume(*sp);
        if (r == 0) res.volumeStart = (double)start * WaterField::CellVolume() / 255.0;
        int awake = 0;
        for (int t = 0; t < ticks; ++t) {
            for (auto& kv : sp->bricks) { kv.second->changed = false; if (kv.second->ready && kv.second->active) ++awake; }
            cpuEvapTick = 0;
            if (t % 10 == 0) SteadySamplePrint(*sp, t);
            const auto t0 = std::chrono::steady_clock::now();
            CpuTick(3);
            const auto t1 = std::chrono::steady_clock::now();
            res.ms.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());
            awakeSum += awake; awake = 0; ++ticksRun;
            if (!steady && res.firstChangedTick < 0 && BenchVolume(*sp) != start) res.firstChangedTick = ticksRun - 1; // (#4166) 0-based tick
        }
        const long long end = BenchVolume(*sp);
        if (r == 0) res.unitsStart = start;
        if (r + 1 == repeats) res.unitsEnd = end;
        if (steady && gFluidCensus) FluidCensusPrint("steady"); // the window after the settle only (the census was reset at its start)
        if (steady) { if (std::abs(end - start) * 20 > start) massOk = false; }
        else { if (end != start) massOk = false; }
        if (r + 1 == repeats) res.volumeEnd = (double)end * WaterField::CellVolume() / 255.0;
        CpuSlotTableClear();
        sites.pop_back();
    }
    res.awakeMean = (double)awakeSum / ticksRun;
    res.massOk = massOk;
    return res;
}

Fluid::PublishBenchResult Fluid::RunPublishBench(int bricksPerSide, int ticks) {
    if (bricksPerSide < 1) bricksPerSide = 1;
    if (ticks < 1) ticks = 1;
    Fluid::PublishBenchResult res;
    const size_t base = sites.size(); // the bench's sites go back out; anything already in the list stays
    auto run = [base, ticks](int siteCount, int n, Fluid::PublishBenchScene& out) {
        std::vector<Brick*> all = ::PublishBenchScene(siteCount, n);
        out.bricks = (int)all.size();
        for (Brick* b : all) b->changed = true;
        RunJob(); // warmup: every brick publishes once, the site maps fill (untimed)
        for (int t = 0; t < ticks; ++t) {
            Brick* b = all[(size_t)t % all.size()];
            int i = 0;
            while (i < B3 && (b->fill[i] == 0 || (b->flags[i] & kSolid))) ++i; // a wet, open cell to flip
            if (i >= B3) i = 0;
            b->hashDirty = true; b->fill[i] = (uint8_t)(b->fill[i] == 255 ? 0 : 255);
            b->changed = true;
            RunJob();
            out.ms.push_back(GetStats().meshMs); // the publish section's wall ms (RunJob 1873-1879)
        }
        CpuSlotTableClear(); // before the sites go: the table's Brick* would dangle (as RunCpuBench, 3099)
        while (sites.size() > base) sites.pop_back();
    };
    run(1, bricksPerSide, res.big);
    run(64, 4, res.many);
    return res;
}

void Fluid::Reset() {
    WaitIdle();
    std::lock_guard<std::mutex> lock(simMx);
    TilesReset(); // and the water surface's tiles (#3450)
    CpuSlotTableClear(); // the slot table's Brick* die with the sites
    partSnaps.clear(); // build parts are read again from the new world (#391)
    sites.clear();
    refs.clear();
    stepCount = 0;
    // The evaporation clocks too: a new world dries at the same ticks as the one before it (#5964)
    cpuEvapTick = 0; gFilmDryTicks = 0; gDryPasses = 0; gFilmDryDue = false;
    { std::lock_guard<std::mutex> c(cmdMx); commands.clear(); pendingTakes.clear(); handedOver.clear(); delivered.clear(); } // (#1677) no reservations into a new world
    takesApplied.clear();
    {
        std::lock_guard<std::mutex> p(pubMx);
        pubStats = Stats{};
    }
    WaterField::Clear(); // only generated water until the simulation publishes again
    WaterSurface::Clear(); // the old world's water surface map (#639): a new field may reuse its address
    accum = 0.0;
}

Fluid::TileStats Fluid::GetTileStats() {
    std::lock_guard<std::mutex> lock(simMx);
    TileStats s;
    s.tiles = T.used; s.capacity = (int)T.owner.size(); s.onGpu = T.bufTiles > 0;
    s.refused = T.refused; s.syncs = T.syncs; s.uploadBytes = T.upBytes; s.uploadedTiles = T.upTiles;
    s.checks = T.checks; s.checkedTiles = T.checkedTiles;
    s.checkedColumns = T.checkedColumns; s.checkedSimple = T.checkedSimple; s.checkedComplex = T.checkedComplex; s.mismatches = T.mismatches;
    s.handFlips = T.handFlips;
    return s;
}

bool Fluid::SurfaceDrawOn() { static const bool on = TilesOn() && EnvFlag("RAYLIBGAME_WATER_HF_DRAW"); return on; }

bool Fluid::SurfaceBlendOn() { static const bool on = SurfaceDrawOn() && EnvFlag("RAYLIBGAME_WATER_HF_BLEND"); return on; }

static std::atomic<int> gHandOverSet{ -1 }; // tests: -1 the environment's, else 0 / 1
bool Fluid::SurfaceHandOverOn() {
    static const bool env = EnvFlag("RAYLIBGAME_WATER_HF_HANDOVER");
    const int set = gHandOverSet.load(std::memory_order_relaxed);
    return SurfaceDrawOn() && (set < 0 ? env : set != 0);
}
void Fluid::SetSurfaceHandOver(int on) { gHandOverSet.store(on, std::memory_order_relaxed); }

// The simulation clock against the last two syncs: the data a sync made current is drawn from the previous records at its
// own time and reaches the current ones when the next sync is due (the interval between the last two stands for it).
Fluid::SurfaceBlendState Fluid::SurfaceBlend() {
    SurfaceBlendState s;
    s.tick = T.tick;
    if (SurfaceBlendOn() && T.syncSeconds > 0.0) s.alpha = (float)std::clamp((SimTime() - T.syncTime) / T.syncSeconds, 0.0, 1.0);
    return s;
}

// No lock: the buffer and the draw list change only in TilesSync and TilesReset, on the main thread like the caller.
Fluid::SurfaceTiles Fluid::GetSurfaceTiles() {
    SurfaceTiles s;
    if (!SurfaceDrawOn()) return s;
    s.buffer = T.bufTiles > 0 ? FluidTileBuffer::Id() : 0u; s.capacity = T.bufTiles; s.tiles = &T.draw;
    return s;
}

void Fluid::OnTerrainEdit(Planetoid& body, Vector3 localCentre, float radius, bool adds) {
    if (!dynamic_cast<const PlanetField*>(body.field.get())) return;
    std::lock_guard<std::mutex> c(cmdMx);
    commands.push_back({ 0, body.id, localCentre, radius, adds ? 1.0f : 0.0f }); // m3 > 0: the edit adds ground
}

Vector3 Fluid::FlowAt(const Planetoid& body, Vector3 local, float radius) {
    std::lock_guard<std::mutex> lk(flowMx);
    const double now = GetTime();
    radius = std::max(0.5f, radius); // as stored: a smaller radius matched no watch and added one every call (#392 review)
    // The CPU path resolves watches in CpuFlowResolve, which expires them every tick: same 3 s rule here as a backstop for
    // the ticks a tick has no watch work.
    flowWatches.erase(std::remove_if(flowWatches.begin(), flowWatches.end(), [&](const FlowWatch& w) { return now - w.lastAsk > 3.0; }), flowWatches.end());
    // CPU mode reads its flux back through CpuFlowRead on the plain CPU tick; the persistent-slot path keeps no readout.
    for (FlowWatch& w : flowWatches)
        if (w.body == body.id && fabsf(w.r - radius) < 0.01f && Vector3DistanceSqr(w.local, local) < 0.25f) { w.lastAsk = now; return w.value; }
    FlowWatch w; w.body = body.id; w.local = local; w.r = radius; w.lastAsk = now;
    flowWatches.push_back(w);
    return { 0, 0, 0 };
}

int Fluid::ReleasedReaches() {
    std::lock_guard<std::mutex> lock(simMx);
    int n = 0;
    for (auto& s : sites) n += (int)s->releases.size();
    return n;
}

float Fluid::ReleaseInflowScale() {
    std::lock_guard<std::mutex> lock(simMx);
    float lo = -1.0f;
    for (auto& s : sites)
        for (const Site::Spring& sp : s->springs)
            if (sp.rel >= 0) lo = lo < 0.0f ? sp.scaleQ / 1024.0f : std::min(lo, sp.scaleQ / 1024.0f);
    return lo;
}

float Fluid::ReleasedNaturalFlow() {
    std::lock_guard<std::mutex> lock(simMx);
    float q = 0.0f;
    for (auto& s : sites) for (const Site::Release& r : s->releases) q += r.natQm / 1000.0f;
    return q;
}

float Fluid::Take(Planetoid& body, Vector3 local, float m3, float radius, int kind) {
    float have = kind ? FluidAt(body, local, radius, kind) : WaterAt(body, local, radius);
    std::lock_guard<std::mutex> c(cmdMx);
    const double unit = (double)WaterField::CellVolume() / 255.0; // m^3 a fill unit
    // What earlier takes here have already promised and the snapshot doesn't show yet (#1677).
    for (const Command& p : pendingTakes)
        if (p.body == body.id && p.fluid == kind && Vector3Distance(p.c, local) < p.r + radius) have -= (float)(floor(p.m3 / unit) * unit);
    // (#3682) Whole fill units: the kernel truncates m^3 to units, so queue half a unit over the n it is to remove and return
    // exactly n. The 0.1 absorbs the float sum's error.
    const double n = floor(std::min(m3, have) / unit + 0.1);
    if (n < 1.0) return 0.0f;
    Command cmd{ 1, body.id, local, radius, (float)((n + 0.5) * unit), kind };
    cmd.seq = ++takeSeq;
    commands.push_back(cmd);
    pendingTakes.push_back(cmd);
    return (float)(n * unit);
}

float Fluid::Pour(Planetoid& body, Vector3 local, float m3, int kind) {
    if (!dynamic_cast<const PlanetField*>(body.field.get())) return 0.0f;
    std::lock_guard<std::mutex> c(cmdMx);
    commands.push_back({ 2, body.id, local, 1.0f, m3, kind });
    return m3;
}

void Fluid::HandOver(uint64_t body, uint64_t tag, std::function<int(Vector3)> column, int packet, long long limit, uint64_t ticket) {
    std::lock_guard<std::mutex> c(cmdMx);
    Command cmd{ 4, body, {}, 0.0f, 0.0f };
    cmd.column = std::move(column);
    cmd.tag = tag;
    cmd.packet = packet;
    cmd.limit = limit;
    cmd.ticket = ticket;
    commands.push_back(std::move(cmd));
}

void Fluid::Deliver(uint64_t body, uint64_t ticket, Vector3 at, long long units, int packet) {
    std::lock_guard<std::mutex> c(cmdMx);
    Command cmd{ 5, body, at, 0.0f, 0.0f };
    cmd.ticket = ticket;
    cmd.units = units;
    cmd.packet = std::max(1, packet);
    commands.push_back(std::move(cmd));
}

std::vector<Fluid::Delivery> Fluid::TakeDelivered() {
    std::lock_guard<std::mutex> c(cmdMx);
    return std::exchange(delivered, {});
}

std::vector<Fluid::Delivery> Fluid::CancelDeliveries() {
    std::vector<Delivery> out;
    std::lock_guard<std::mutex> c(cmdMx);
    commands.erase(std::remove_if(commands.begin(), commands.end(), [&](const Command& cmd) {
        const bool ours = cmd.kind == 5 || (cmd.kind == 4 && cmd.packet > 0);
        if (ours) out.push_back({ cmd.ticket, 0 });
        return ours;
    }), commands.end());
    return out;
}

std::vector<Fluid::Handed> Fluid::TakeHandedOver() {
    std::lock_guard<std::mutex> c(cmdMx);
    return std::exchange(handedOver, {});
}

float Fluid::PourDropped() { return (float)(pourDroppedUnits.load() * (double)WaterField::CellVolume() / 255.0); }
Fluid::Ledger Fluid::GetLedger() {
    const double u = (double)WaterField::CellVolume() / 255.0; // m^3 a fill unit
    Ledger l;
    l.poured = ledgerUnits[kLedgerPoured].load() * u; l.taken = ledgerUnits[kLedgerTaken].load() * u;
    l.takenFree = ledgerUnits[kLedgerTakenFree].load() * u; l.spring = ledgerUnits[kLedgerSpring].load() * u;
    l.dried = ledgerUnits[kLedgerDried].load() * u; l.displaced = ledgerUnits[kLedgerDisplaced].load() * u;
    if (PlantedFault("fluid-ledger-doubles-taken")) l.taken *= 2.0; // (#3715) planted fault: the ledger counts what was taken twice
    return l;
}

void Fluid::AddSource(Planetoid& body, Vector3 local, int kind, float rate, float head) {
    if (!dynamic_cast<const PlanetField*>(body.field.get()) || rate <= 0.0f) return;
    std::lock_guard<std::mutex> c(cmdMx);
    Command cm{ 3, body.id, local, rate, 0.0f, kind };
    cm.head = head;
    commands.push_back(cm);
}

void Fluid::AddPeriodicSource(Planetoid& body, Vector3 local, int kind, float rate, float head, int periodTicks, int onTicks, int offsetTicks) {
    if (!dynamic_cast<const PlanetField*>(body.field.get()) || rate <= 0.0f) return;
    if (periodTicks < 1 || onTicks < 0 || onTicks > periodTicks || offsetTicks < 0) return;
    std::lock_guard<std::mutex> c(cmdMx);
    Command cm{ 3, body.id, local, rate, 0.0f, kind };
    cm.head = head;
    cm.period = periodTicks; cm.on = onTicks; cm.offset = offsetTicks;
    commands.push_back(cm);
}

int Fluid::SourceCount() {
    WaitIdle();
    std::lock_guard<std::mutex> lock(simMx);
    int n = 0;
    for (auto& s : sites) n += (int)s->springs.size();
    return n;
}

// fluids.txt: id | name | colour r,g,b | opacity | glow | viscosity | min spread | bucket item count
void Fluid::LoadKinds(const char* path) {
    kinds.assign(1, Kind{});
    FILE* f = fopen(path, "r");
    if (f) {
        char line[512];
        while (fgets(line, sizeof(line), f)) {
            if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
            char id[64] = {}, name[64] = {}, item[64] = {};
            int r = 0, g = 0, b = 0, visc = 5, minSpread = 10, count = 0;
            float opacity = 0.9f, glow = 0.0f;
            if (sscanf(line, " %63[^| ] | %63[^|] | %d , %d , %d | %f | %f | %d | %d | %63s %d", id, name, &r, &g, &b, &opacity, &glow, &visc, &minSpread, item, &count) < 9) continue;
            Kind k;
            k.id = id; k.name = name;
            while (!k.name.empty() && k.name.back() == ' ') k.name.pop_back();
            k.color = { (unsigned char)r, (unsigned char)g, (unsigned char)b, 255 };
            k.opacity = opacity; k.glow = glow; k.viscosity = std::max(1, visc); k.minSpread = std::max(1, minSpread);
            k.bucketItem = strcmp(item, "-") == 0 ? "" : item; k.bucketCount = count;
            if (k.id == "water") kinds[0] = k;
            else if (kinds.size() < 8) kinds.push_back(k);
        }
        fclose(f);
    }
    for (int i = 0; i < 8; ++i) {
        const Kind& k = kinds[std::min(i, (int)kinds.size() - 1)];
        // The GPU step conserves water only with viscosity >= 4 (four neighbours may each take diff / visc).
        if (k.viscosity < 4 && i < (int)kinds.size()) LOG_WARN("Fluid", "%s: viscosity %d below 4, using 4\n", k.id.c_str(), k.viscosity);
        kindVisc[i] = std::max(k.viscosity, 4); kindMinSpread[i] = k.minSpread;
    }
}
int Fluid::KindCount() { return (int)kinds.size(); }
const Fluid::Kind& Fluid::KindInfo(int kind) { return kinds[std::clamp(kind, 0, (int)kinds.size() - 1)]; }
int Fluid::BucketKind(const std::string& item) {
    if (item == "water_bucket") return 0;
    if (item.size() < 8 || item.compare(item.size() - 7, 7, "_bucket") != 0) return -1;
    for (size_t i = 1; i < kinds.size(); ++i) if (kinds[i].bucketItem == item) return (int)i;
    return -1;
}
int Fluid::KindByName(const std::string& id) {
    for (size_t i = 0; i < kinds.size(); ++i) if (kinds[i].id == id) return (int)i;
    return -1;
}

// Build parts (#391), main thread: each body's plots are copied into an immutable PartSolid when a plot's version
// changes; the cells that became solid or open are sent as terrain-edit commands (2 m buckets), so the bricks there
// are reclassified, a site starts where parts go into water, and solid added into a river releases the reach (#361).
static PlotSnap BuildPlotSnap(const Plot& pl) {
    PlotSnap ps;
    ps.id = pl.id; ps.version = pl.version;
    ps.origin = pl.origin.toFloat(); ps.east = pl.east; ps.up = pl.up; ps.north = pl.north;
    std::unordered_map<Int3, std::unordered_set<Int3>> bySec; // (#3564) section key -> solid cells
    for (const auto& [cell, ref] : pl.cells) {
        bool in = ref.shape.full; // the same solid test as before: a shape holds the cell's centre
        if (!in) { in = true; for (int k = 0; k < ref.shape.planes; ++k) in = in && Vector3DotProduct(ref.shape.n[k], { 0.5f, 0.5f, 0.5f }) <= ref.shape.d[k]; }
        if (!in) continue;
        bySec[SnapSolid::SectionOf(cell)].insert(cell);
    }
    auto solid = std::make_shared<SnapSolid>();
    for (auto& kv : bySec) {
        Vector3 lo{ 1e30f, 1e30f, 1e30f }, hi{ -1e30f, -1e30f, -1e30f };
        for (Int3 c : kv.second) { const Vector3 b = pl.toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize }); lo = Vector3Min(lo, b); hi = Vector3Max(hi, b); }
        solid->secs[kv.first] = SectionSnap{ std::make_shared<const std::unordered_set<Int3>>(std::move(kv.second)), lo, hi };
    }
    ps.solid = solid;
    ps.secCursor.seen = pl.version; // (#3652) a full build consumed every ring entry up to the version
    // Every plot keeps an entry, an empty one too: the version check above compares them one to one (an
    // emptied plot left out made the counts differ for good, and the whole snapshot was rebuilt every tick).
    Vector3 lo, hi;
    if (!solid->bounds(lo, hi)) { ps.centre = ps.origin; ps.radius = 0.0f; } // solidAt skips it
    else { ps.centre = Vector3Scale(Vector3Add(lo, hi), 0.5f); ps.radius = Vector3Distance(lo, hi) * 0.5f + kCellSize; }
    return ps;
}
static void NoteBucket(std::unordered_map<int64_t, std::pair<Vector3, bool>>& buckets, const PlotSnap& ps, const Int3& cell, bool added) {
    const Vector3 c = Vector3Add(ps.origin, Vector3Add(Vector3Add(Vector3Scale(ps.east, (cell.x + 0.5f) * kCellSize), Vector3Scale(ps.up, (cell.y + 0.5f) * kCellSize)), Vector3Scale(ps.north, (cell.z + 0.5f) * kCellSize)));
    const int64_t k = Key((int)floorf(c.x / 2.0f), (int)floorf(c.y / 2.0f), (int)floorf(c.z / 2.0f));
    auto it = buckets.find(k);
    if (it == buckets.end()) buckets[k] = { c, added }; else it->second.second = it->second.second || added;
}
FluidSnapStats& Fluid_SnapStats() { static FluidSnapStats s; return s; } // (#3564)
static void UpdatePartSnaps(Scene& world) {
    for (auto& o : world.objects) {
        Planetoid* p = dynamic_cast<Planetoid*>(o.get());
        if (!p || !p->plots || !dynamic_cast<const PlanetField*>(p->field.get())) continue;
        const auto old = partSnaps.find(p->id);
        bool same = old != partSnaps.end() && old->second->plots.size() == p->plots->plots.size();
        if (same)
            for (size_t i = 0; i < p->plots->plots.size() && same; ++i)
                same = old->second->plots[i].id == p->plots->plots[i]->id && old->second->plots[i].version == p->plots->plots[i]->version;
        if (same) continue;
        auto snap = std::make_shared<PartSolid>();
        const PartSolid* prev = old != partSnaps.end() ? old->second.get() : nullptr;
        std::unordered_map<uint32_t, size_t> indexOf; // (#3652) plot id -> index in the previous snapshot: no linear match
        if (prev) for (size_t i = 0; i < prev->plots.size(); ++i) indexOf[prev->plots[i].id] = i;
        std::unordered_map<int64_t, std::pair<Vector3, bool>> buckets; // moved above the loop
        for (const auto& pl : p->plots->plots) {
            PROFILE_SCOPE("fluid part snaps"); // (#3564) the per-plot rebuild block
            auto it = indexOf.find(pl->id);
            const PlotSnap* was = (prev && it != indexOf.end()) ? &prev->plots[it->second] : nullptr;
            if (was && was->version == pl->version) snap->plots.push_back(*was); // (#3652) unchanged: the copy shares the solid set, no rebuild, no diff
            else if (!was) { // a new plot: full build, every cell noted added
                PlotSnap ps = BuildPlotSnap(*pl);
                for (const Int3& c : *ps.solid) NoteBucket(buckets, ps, c, true);
                snap->plots.push_back(std::move(ps));
            } else { // (#3652) a changed plot: the sections the ring delivered, not the whole plot
                PlotSnap ps = *was; // axes, cursor and the shared solid ptr copied
                ps.version = pl->version;
                std::unordered_set<Int3> delivered;
                const SectionRead rd = pl->readSections(ps.secCursor, [&](Int3 key) { delivered.insert(key); });
                if (rd.lost || delivered.empty()) { // ring gap, or a belt / adopt bump: everything changed once
                    ps = BuildPlotSnap(*pl);
                    ++Fluid_SnapStats().snapFullRebuilds;
                    for (const Int3& c : *ps.solid) if (!was->solid->count(c)) NoteBucket(buckets, ps, c, true);
                    for (const Int3& c : *was->solid) if (!ps.solid->count(c)) NoteBucket(buckets, ps, c, false);
                } else {
                    auto next = std::make_shared<SnapSolid>(*was->solid); // (#3564) section-map copy: pointer bumps, no cell copies
                    ++Fluid_SnapStats().snapCopies;
                    for (Int3 key : delivered) {
                        const std::vector<Int3>* sec = pl->sectionCells(key);
                        const auto sit = next->secs.find(key);
                        const std::unordered_set<Int3>* oldCells = sit != next->secs.end() ? sit->second.cells.get() : nullptr;
                        std::unordered_set<Int3> cells;
                        Vector3 lo{ 1e30f, 1e30f, 1e30f }, hi{ -1e30f, -1e30f, -1e30f };
                        if (sec) for (Int3 c : *sec) {
                            auto ref = pl->cells.find(c);
                            if (ref == pl->cells.end()) continue;
                            bool in = ref->second.shape.full; // the solid test BuildPlotSnap uses
                            if (!in) { in = true; for (int k = 0; k < ref->second.shape.planes; ++k) in = in && Vector3DotProduct(ref->second.shape.n[k], { 0.5f, 0.5f, 0.5f }) <= ref->second.shape.d[k]; }
                            if (!in) continue;
                            cells.insert(c);
                            const Vector3 b = pl->toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize });
                            lo = Vector3Min(lo, b); hi = Vector3Max(hi, b);
                        }
                        Fluid_SnapStats().snapCopiedCells += (long)(oldCells ? (long)oldCells->size() : 0) + (long)cells.size(); // (#3564) the cells the edit touched, not the plot
                        if (oldCells) for (const Int3& c : *oldCells) if (!cells.count(c)) NoteBucket(buckets, ps, c, false);
                        for (const Int3& c : cells) if (!oldCells || !oldCells->count(c)) NoteBucket(buckets, ps, c, true);
                        if (cells.empty()) next->secs.erase(key);
                        else next->secs[key] = SectionSnap{ std::make_shared<const std::unordered_set<Int3>>(std::move(cells)), lo, hi };
                    }
                    ps.solid = next;
                    Vector3 lo, hi;
                    if (!next->bounds(lo, hi)) { ps.centre = ps.origin; ps.radius = 0.0f; }
                    else { ps.centre = Vector3Scale(Vector3Add(lo, hi), 0.5f); ps.radius = Vector3Distance(lo, hi) * 0.5f + kCellSize; }
                }
                snap->plots.push_back(std::move(ps));
            }
        }
        std::unordered_set<uint32_t> nowIds;
        for (const PlotSnap& ps : snap->plots) nowIds.insert(ps.id);
        if (prev) for (const PlotSnap& q : prev->plots)
            if (!nowIds.count(q.id)) for (const Int3& c : *q.solid) NoteBucket(buckets, q, c, false); // a whole plot gone
        partSnaps[p->id] = snap;
        if (old == partSnaps.end() && buckets.size() > 4096) continue; // a load: nothing moved yet, sites classify with it
        std::lock_guard<std::mutex> c(cmdMx);
        for (const auto& [k, v] : buckets) commands.push_back({ 0, p->id, v.first, 1.6f, v.second ? 1.0f : 0.0f });
    }
}

// River flow (#656): once a second, each released reach's outflow (what its downstream sink took in) against the inflow its
// springs give, as a share of the river's flow below it; then the network carries the changes down and the water along the
// links whose flow changed is rebuilt (surface map tiles and chunk meshes). Under simMx with no job running.
const RiverNetwork* RiversOf(uint64_t bodyId) {
    Planetoid* body = Planetoid::find(bodyId);
    const PlanetField* pf = body ? dynamic_cast<const PlanetField*>(body->field.get()) : nullptr;
    const RiverNetwork* net = pf ? pf->rivers() : nullptr;
    return net && net->bakeNative() ? net : nullptr;
}

void UpdateRiverFlow() {
    // The links whose water changed, refreshed one a tick (40 a second): a change running down a river remeshed every link
    // it reached in the same frame, a 30-40 ms hitch once a second while it ran.
    static std::deque<std::pair<uint64_t, int>> refreshQueue;
    static std::set<std::pair<uint64_t, int>> refreshQueued;
    if (!refreshQueue.empty()) {
        const auto [bodyId, piece] = refreshQueue.front();
        refreshQueue.pop_front(); refreshQueued.erase({ bodyId, piece });
        Planetoid* body = Planetoid::find(bodyId);
        const PlanetField* pf = body ? dynamic_cast<const PlanetField*>(body->field.get()) : nullptr;
        if (const RiverNetwork* net = pf ? pf->rivers() : nullptr; net && net->pieceBounds(piece).radius > 0.0f) {
            const RiverNetwork::PieceBounds b = net->pieceBounds(piece);
            WaterSurface::Invalidate(*pf, Vector3Normalize(b.mid), b.radius);
            RequestRemesh(*body, b.mid, b.radius);
            // The site bricks already classified on that link took its old flow as their source level: classify them again
            // (keeping their water) so they follow the new one (#1675). A brick reaches the bounds up to its half diagonal.
            const float reach = b.radius + 0.5f * 1.7321f * (float)B * WaterField::CellSize();
            for (auto& s : sites) {
                if (s->body != bodyId) continue;
                for (auto& kv : s->bricks) {
                    Brick* br = kv.second.get();
                    if (!br->ready) continue;
                    if (Vector3Distance(s->cellCentre(br->bi * B + B / 2, br->bj * B + B / 2, br->bk * B + B / 2), b.mid) > reach) continue;
                    br->ready = false; br->hashDirty = true; br->keepFill = true;
                    if (std::find(s->pending.begin(), s->pending.end(), br) == s->pending.end()) s->pending.push_front(br);
                }
            }
        }
    }
    // Cadence from sim steps, not the wall clock (#4177): once per 20*kSubsteps sim steps = 1 s of
    // sim (kSubsteps steps per 50 ms, :79): lockstep peers that stepped the same count fire alike.
    static double last = -1.0;
    const long long steps = stepCount - riverLastStep;
    if (!riverAnchored || steps < 0) { riverAnchored = true; riverLastStep = stepCount; last = GetTime(); return; } // first call; or a load reset stepCount (:4045)
    if (steps < 20 * kSubsteps) return; // not yet due
    const double now = GetTime(); // wall time from here: diagnostics only (flowLog, the A/B denominator)
    const float dt = (float)(now - last);
    last = now;
    riverLastStep = stepCount; // re-anchor, not += N: a long gap must not queue a burst of refreshes
    ++riverCadenceFires;
    static const bool wallTime = EnvFlag("RAYLIBGAME_RIVERFLOW_WALL"); // A/B: the old per-wall-second measure
    // The outflow per second of SIMULATED time (#656 follow-up): the springs give natQ per simulated second (kSubsteps steps a
    // 50 ms), but a busy sim drops ticks (a refilling river kept ~1800 bricks awake), so per wall second the same flow read low.
    const float simDt = wallTime ? dt : (float)steps * 0.05f / (float)kSubsteps;
    static const bool flowLog = EnvFlag("RAYLIBGAME_RIVERFLOW_LOG"); // diagnostics: each reach's measure once a second
    static std::vector<int> changed;
    std::vector<std::pair<uint64_t, const RiverNetwork*>> nets; // the distinct networks of the sites
    for (auto& s : sites) {
        Planetoid* body = Planetoid::find(s->body);
        const PlanetField* pf = body ? dynamic_cast<const PlanetField*>(body->field.get()) : nullptr;
        const RiverNetwork* net = pf ? pf->rivers() : nullptr;
        if (!net || !net->bakeNative()) continue;
        bool anyPending = !s->pending.empty();
        for (auto& kv : s->bricks) anyPending = anyPending || !kv.second->ready;
        for (size_t ri = 0; ri < s->releases.size(); ++ri) {
            Site::Release& r = s->releases[ri];
            if (r.piece < 0 || r.natQm <= 0) continue;
            const float q = simDt > 0.05f ? (float)(r.sinkUnits * WaterField::CellVolume() / 255.0 / simDt) : 0.0f; // m^3/s (no steps: nothing moved)
            const double units = r.sinkUnits;
            r.sinkUnits = 0.0;
            // Bricks waiting for (re)classification (a load, a dig) hold no ground counts and their sinks measure nothing yet:
            // keep the last state until the site is classified (a load then read every reach open for a second). The same
            // after a load reset the step count (no simulated time to measure against).
            if (anyPending || steps < 0) continue;
            // The dam gone (#656 follow-up): (almost) no ground added into the reach's river any more - the river runs as
            // generated again at once. The measured outflow lags the opening by minutes: the pool must refill the reach's
            // drained channel first, and the cellular step carries little on a gentle slope (#680), so the river below stayed
            // low long after both dams were dug out. Open: at most 15% of the most ground the dam put in the river (seed 42's
            // dug-out dam left 3 of 31 cells) or a couple of cells; a partial dig-out leaves more: measured, as before.
            int blocked = 0;
            for (auto& kv : s->bricks) if (kv.second->blockRelease == (int)ri) blocked += kv.second->blocked;
            r.peakBlocked = std::max(r.peakBlocked, blocked);
            const bool open = (float)blocked * WaterField::CellVolume() <= std::max(2.0f * WaterField::CellVolume(), 0.5f) || blocked <= r.peakBlocked * 15 / 100;
            if (open) r.shareQ = 1024;
            else { const int64_t tq = std::clamp<int64_t>((int64_t)((double)q * 1024000.0 / (double)r.natQm), 0, 1536); const int64_t gap = tq - r.shareQ; int32_t inc = (int32_t)(gap * 3 / 10); if (gap != 0 && inc == 0) inc = gap > 0 ? 1 : -1; r.shareQ += inc; } // smoothed: a few seconds of trend; the last step rounds away from zero so a gap below 4 does not freeze short of the target (#4178)
            // Most of the inflow leaving: the river as generated (the springs' spread and the reach's side edges lose some).
            if (r.shareQ > 614) net->clearReachFlow(r.piece);
            else net->setReachFlow(r.piece, (r.shareQ / 1024.0f) / 0.6f);
            if (flowLog) {
                int nb = 0, act = 0, std_ = 0, slept = 0, siteAct = 0, siteSlot = 0, notReady = 0;
                float vol = 0.0f;
                for (auto& kv : s->bricks) {
                    const Brick& b = *kv.second;
                    siteAct += b.active ? 1 : 0; siteSlot += b.slot >= 0 ? 1 : 0; notReady += b.ready ? 0 : 1; vol += b.statVolume;
                    if (b.sinkRelease != (int)ri) continue;
                    ++nb; act += b.active ? 1 : 0; std_ += b.steady ? 1 : 0; slept += b.settled ? 1 : 0;
                }
                int sp = 0, want = 0; float sc = 1.0f;
                for (const Site::Spring& g : s->springs)
                    if (g.rel == (int)ri) { ++sp; want += SpringWants(*s, g) ? 1 : 0; sc = g.scaleQ / 1024.0f; }
                printf("riverflow: t=%.0f rel %zu: q %.2f (wall %.2f, sim/wall %.2f) natQ %.2f share %.2f blocked %d flow(piece %d) %.2f flow(up %d) %.2f; sink bricks %d (active %d steady %d asleep %d); springs %d want %d scale %.2f; site %d: bricks %zu active %d slots %d unready %d water %.0f m3\n",
                       now, ri, q, (float)(units * WaterField::CellVolume() / 255.0 / dt), simDt / dt, r.natQm / 1000.0f, r.shareQ / 1024.0f, blocked, r.piece, net->flowOf(r.piece), r.upPiece, net->flowOf(r.upPiece), nb, act, std_, slept, sp, want, sc, s->index, s->bricks.size(), siteAct, siteSlot, notReady, vol);
            }
        }
        // A reach's springs bring what arrives from upstream: a cut further up the river feeds it less (#656).
        for (Site::Spring& sp : s->springs)
            if (sp.rel >= 0 && sp.rel < (int)s->releases.size()) {
                const int up = s->releases[sp.rel].upPiece;
                sp.scaleQ = up >= 0 ? std::clamp((int32_t)std::lroundf(net->flowOf(up) * 1024.0f), 0, 1536) : 1024;
            }
        if (std::find(nets.begin(), nets.end(), std::make_pair(s->body, net)) == nets.end()) nets.push_back({ s->body, net });
    }
    // Each network eases once a tick, however many sites sit on its body (#1676).
    for (const auto& [bodyId, net] : nets) {
        changed.clear();
        if (!net->stepFlow(std::min(simDt, 2.0f), changed)) continue; // a long gap (a load, a stall) must not jump the river: it eases at its speed
        for (int piece : changed)
            if (refreshQueued.insert({ bodyId, piece }).second) refreshQueue.push_back({ bodyId, piece });
    }
}

// (#1469) Lava that touches water cools to rock: twice a second the published bricks are scanned for lava cells with water
// in a face neighbour; each becomes ground (a basalt fill sphere), so the crust grows as lava keeps flowing against water
// and the water's own cells stay untouched. Host-side, from the published snapshot: the CPU and GPU kernels don't know it
// (no parity surface). At most kCrustPerPass cells a pass keeps the chunk rebuilds flat.
// Scheduled by fluid ticks, not the wall clock (#3625): a fast or slow run, CI and lockstep then crust the same number of
// times per simulated second (every kCrustEveryTicks = 20 ticks = 0.5 s at the nominal 40 Hz).
static long long gCrustTicks = 0; // fluid ticks run so far (advanced in Update by the ticks each step covers)
// (#4176) Water S0 holds in the cell at `at`, at least as deep there as the film the old sim counts. false wherever S0 does
// not answer (switch off, no window, outside it).
static bool S0Wets(const Planetoid& body, Vector3 at, float cell) {
    s0spot::Sample s;
    if (!s0world::Query(body, at, s)) return false;
    const float depth = std::min(s.surfM, s.heightM + 0.5f * cell) - std::max(s.bedM, s.heightM - 0.5f * cell);
    return depth >= cell * (float)kindMinSpread[0] / 255.0f; // false for a dry column (surfM is NaN and stays first)
}
static void CrustLava(bool lockstep) {
    constexpr long long kCrustEveryTicks = 20;
    static long long nextScan = 0;
    if (gCrustTicks < nextScan) return;
    nextScan = gCrustTicks + kCrustEveryTicks;
    if (PlantedFault("fluid-lava-no-crust")) return; // (#3715) planted fault: lava touching water never crusts
    int lava = -1;
    for (int k = 0; k < (int)kinds.size(); ++k) if (kinds[k].id == "lava") lava = k;
    if (lava < 0) return;
    constexpr size_t kCrustPerPass = 24;
    const WaterField::SnapshotPtr snap = WaterField::Current();
    std::vector<std::pair<uint64_t, Vector3>> hits;
    const float cell = WaterField::CellSize();
    bool waited = false;
    for (const WaterField::Site& s : snap->sites) {
        const Planetoid* body = Planetoid::find(s.body);
        for (const auto& [key, bp] : *s.bricks) {
            const WaterField::Brick* b = bp.get();
            if (!((b->kinds >> lava) & 1) || hits.size() >= kCrustPerPass) continue;
            // (#4176) lockstep: S0's answer is then its submitted ticks, not what the workers have finished
            if (lockstep && !waited) { s0world::Wait(); waited = true; }
            const int bi = (int)(key >> 22) - 1024, bj = (int)((key >> 11) & 2047) - 1024, bk = (int)(key & 2047) - 1024;
            for (int z = 0; z < WaterField::kBrick; ++z)
                for (int y = 0; y < WaterField::kBrick; ++y)
                    for (int x = 0; x < WaterField::kBrick; ++x) {
                        const int i = WaterField::CellIdx(x, y, z);
                        if (b->fill[i] == 0 || (b->flags[i] & WaterField::kSolid) || WaterField::CellKind(b->flags[i]) != lava) continue;
                        const int ci = bi * WaterField::kBrick + x, cj = bj * WaterField::kBrick + y, ck = bk * WaterField::kBrick + z;
                        static const int kN[6][3] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
                        const auto centre = [&](int x2, int y2, int z2) {
                            return Vector3Add(s.origin, Vector3Add(Vector3Scale(s.e, (x2 + 0.5f) * cell),
                                   Vector3Add(Vector3Scale(s.n, (y2 + 0.5f) * cell), Vector3Scale(s.u, (z2 + 0.5f) * cell))));
                        };
                        bool touchesWater = false;
                        for (const auto& d : kN) {
                            uint8_t f = 0, fl = 0;
                            const bool have = s.cell(ci + d[0], cj + d[1], ck + d[2], f, fl);
                            if (have && (fl & WaterField::kSolid)) continue;
                            if (have && f >= kindMinSpread[0] && WaterField::CellKind(fl) == 0) touchesWater = true; // a film or speck is no water to cool it
                            // (#4176) S0's water has no cells here: asked about the neighbours that hold no other fluid
                            // (S0 does not know the lava, so its water stands in lava cells too)
                            else if (!touchesWater && body && !(have && f > 0 && WaterField::CellKind(fl) != 0))
                                touchesWater = S0Wets(*body, centre(ci + d[0], cj + d[1], ck + d[2]), cell);
                        }
                        if (!touchesWater || hits.size() >= kCrustPerPass) continue;
                        hits.push_back({ s.body, centre(ci, cj, ck) });
                    }
        }
    }
    for (const auto& [id, at] : hits) {
        Planetoid* p = Planetoid::find(id);
        if (!p) continue;
        TerrainEdit e;
        e.center = at; e.radius = 0.55f * cell; e.strength = 0.0f;
        e.fill = true; e.paint = (int)VoxelMaterial::Basalt;
        ApplyTerrainEdits(*p, &e, 1, EditCause::Fluid);
    }
}

static double gLockstepOrigin = 0.0;   // sim time of tick 0 of the lockstep grid (#3427)
static long long gLockstepLast = -1;   // the last lockstep tick run
void Fluid::LockstepAnchor() { gLockstepOrigin = SimTime(); gLockstepLast = -1; }

// (#333 step 2) Stamp ring: the client's hashes at ticks divisible by 40 (~1/s), last K=8, oldest first.
constexpr int kStampRingK = 8;
constexpr long long kStampTickEvery = 40;
constexpr long long kStampMaxCatchUp = 200; // StepToTick's per-call cap
struct StampEntry { long long tick = -1; uint64_t hash = 0; };
std::array<StampEntry, kStampRingK> gStampRing;
int gStampRingFill = 0;     // valid entries gStampRing[0..gStampRingFill-1], oldest first
bool gStampLagging = false; // StepToTick hit its cap before reaching the target
int gStampMismatch = 0;     // Mismatch results so far
static void StampRecordTick(long long tick) { // once tick `tick` has fully run; StateHash does its own WaitIdle+simMx
    if (tick % kStampTickEvery != 0) return;
    const uint64_t h = Fluid::StateHash();
    if (gStampRingFill < kStampRingK) gStampRing[gStampRingFill++] = { tick, h };
    else { for (int i = 1; i < kStampRingK; ++i) gStampRing[i - 1] = gStampRing[i]; gStampRing[kStampRingK - 1] = { tick, h }; }
}
long long Fluid::LockstepTick() { return gLockstepLast; }
void Fluid::StepToTick(long long target) {
    gStampLagging = false;
    long long done = 0;
    while (gLockstepLast < target) {
        if (done >= kStampMaxCatchUp) { gStampLagging = true; return; }
        for (auto& s : sites) for (auto& kv : s->bricks) kv.second->changed = false;
        for (auto& s : sites) AdvanceSourceClocks(*s, 1); // (#164) as Update
        CpuTick(1); // CpuTick multiplies n by SubstepScale(): exactly SubstepScale() substeps this tick
        ++gLockstepLast;
        StampRecordTick(gLockstepLast);
        ++done;
    }
}
Fluid::StampResult Fluid::NoteStamp(long long tick, uint64_t hostHash) {
    for (int i = 0; i < gStampRingFill; ++i) if (gStampRing[i].tick == tick) { // client is ahead
        if (gStampRing[i].hash == hostHash) return Fluid::StampResult::Equal;
        ++gStampMismatch; return Fluid::StampResult::Mismatch;
    }
    if (tick > gLockstepLast) { // client is behind: catch up to `tick`, hash there
        StepToTick(tick);
        if (gStampLagging) return Fluid::StampResult::ResyncWant;
        if (StateHash() == hostHash) return Fluid::StampResult::Equal;
        ++gStampMismatch; return Fluid::StampResult::Mismatch;
    }
    return Fluid::StampResult::ResyncWant; // older than the ring
}
int Fluid::MismatchCount() { return gStampMismatch; }

// (#747) the one line naming the fluid path, printed once at the first tick's decision: the bench report could not
// prove which path a run took (always the CPU kernel since the GPU step was deleted, #4907).
static bool gFluidPathPrinted = false;
static void LogFluidPath(FILE* out = stdout) { // (the test passes a temp file: stdout is a macro on MinGW)
    if (gFluidPathPrinted) return;
    gFluidPathPrinted = true;
    fprintf(out, "[fluid] path=%s\n", "cpu");
    fflush(out);
}

void Fluid::Update(Scene& world, float dt, const Focus* localFocus) {
    // A step every 50 ms when the last one has finished (the job owns the state while it runs).
    accum += dt;
    // RAYLIBGAME_FLUID_LOCKSTEP=1 (tests): wait for a running step instead of skipping the tick, so the water keeps the game's
    // clock however slow the step is (#747: the CPU kernel at 0.25 m ran at ~25% of real time and fronts looked stalled).
    static const bool lockstep = EnvFlag("RAYLIBGAME_FLUID_LOCKSTEP");
    CrustLava(lockstep);
    LockstepForceSkips(lockstep);
    if (lockstep) {
        // Ticks on the simulation's clock (#814): accumulating frame times put them at a phase the frames before play (the
        // loading screen) decided, so two identical runs poured into different ticks.
        const long long tick = (long long)std::floor((SimTime() - gLockstepOrigin) / kTickSeconds + 1e-9);
        if (tick == gLockstepLast) return;
        gLockstepLast = tick;
        accum = kTickSeconds;
    }
    if (accum < kTickSeconds) return;
    if (running.load()) {
        if (!lockstep) return;
        const double w0 = GetTime();
        WaitIdle();
        // A progress line every 40 waits (~1 s of water at the CPU's pace): how much of the run went to waiting for it.
        static double waited = 0.0; static long long lsTicks = 0;
        waited += GetTime() - w0;
        if (++lsTicks % 40 == 0) { printf("fluid lockstep: %lld waits, %.1f s waited in all\n", lsTicks, waited); fflush(stdout); }
    }
    gTickMul = std::max(1, TicksDue(accum)); // (#1425) lockstep sets accum to one tick: 1
    diagTicks += gTickMul; // (#5513) the sim ticks this job runs, not one a call
    gCrustTicks += gTickMul;
    UpdatePartSnaps(world); // build parts placed or removed: refresh the water there (#391)
    bool work;
    { std::lock_guard<std::mutex> c(cmdMx); work = !commands.empty(); }
    {
        std::lock_guard<std::mutex> lock(simMx); // free: no job is running
        static bool decided = false;
        if (!decided) { decided = true; LogFluidPath(); }
        if (TilesOn()) { // (#3450) the water surface's tiles: the last publish's uploads, before this tick's dispatch
            TilesSync();
            static const bool check = EnvFlag("RAYLIBGAME_WATER_HF_CHECK") && lockstep;
            if (check) TilesCheck();
        }
        for (auto& s : sites) AdvanceSourceClocks(*s, gTickMul * std::max(1, speed.load())); // (#164) before any early return
        for (auto& s : sites) {
            if (!s->pending.empty()) work = true;
            for (auto& kv : s->bricks) if (kv.second->active || kv.second->changed) { work = true; break; }
            for (const Site::Spring& sp : s->springs) if (!work && SpringWants(*s, sp)) work = true; // #645: inflow continues while everything sleeps
            if (work) break;
        }
        // (#454) Every 2 s a pass dries the films in sleeping bricks (publishBrick): the job runs for it though all sleep.
        static const bool noEvap = EnvFlag("RAYLIBGAME_FLUID_NOEVAP");
        if (!noEvap && ++gFilmDryTicks >= kFilmDryTicks) { gFilmDryTicks = 0; gFilmDryDue = true; if (!sites.empty()) work = true; }
        UpdateRiverFlow(); // #656
        if (!work) return;
        // Snapshot the bodies the job may touch (fields are immutable; edits are copy-on-write).
        std::unordered_set<uint64_t> ids;
        for (auto& s : sites) ids.insert(s->body);
        { std::lock_guard<std::mutex> c(cmdMx); for (auto& cm : commands) ids.insert(cm.body); }
        refs.clear();
        for (uint64_t id : ids)
            if (Planetoid* p = Planetoid::find(id)) {
                auto ps = partSnaps.find(id);
                refs[id] = { p->field, p->edits, dynamic_cast<const PlanetField*>(p->field.get()), ps != partSnaps.end() ? ps->second : nullptr, FluidGravityScale(*p) };
            }
    }
    // (#3757) Focus: main thread, before the job. (#333) Lockstep reads the focus source only
    // (localFocus is this machine's player); SortedFoci makes the set order-free.
    gCpuFoci.clear();
    if (lockstep) {
        if (gCpuFocusSource) for (const Fluid::Focus& f : gCpuFocusSource()) gCpuFoci.push_back(f);
    } else {
        if (localFocus) gCpuFoci.push_back(*localFocus);
        if (gCpuFocusSource) for (const Fluid::Focus& f : gCpuFocusSource()) gCpuFoci.push_back(f);
    }
    if (lockstep && gLockstepSharedSkips) gCpuFoci = QuantisedFoci(std::move(gCpuFoci));
    gCpuFoci = SortedFoci(std::move(gCpuFoci));
    (void)world;
    { std::lock_guard<std::mutex> c(cmdMx); jobCommands.swap(commands); } // this tick's commands: those issued before it (#814)
    running = true;
    // (#1672) A step dropped before it starts (unloadWorld's clearQueued) still clears `running`: the guard goes with the
    // dropped job, or WaitIdle (Reset, Save) spun forever and quit-to-menu or load froze.
    struct StepGuard { bool ran = false; ~StepGuard() { if (!ran) running = false; } };
    auto guard = std::make_shared<StepGuard>();
    JobSystem::tagNext(JobTag::Fluid); WorldJobs().submit(-0.5f, [guard] { RunJob(); guard->ran = true; running = false; });
    // Lockstep (tests): the tick finishes before the frame goes on, so what the frame reads (the published water, Asleep)
    // is a given tick's, not whichever the job reached by then (#814: identical simulations, different measurements).
    // (#333 step 2) the completed tick goes on the stamp ring every 40th, as StepToTick's catch-up does.
    if (lockstep) { WaitIdle(); if (gLockstepLast % kStampTickEvery == 0) StampRecordTick(gLockstepLast); }
}

void Fluid::SetFocusSource(std::function<std::vector<Focus>()> source) { gCpuFocusSource = std::move(source); }

static bool debugView = getenv("RAYLIBGAME_FLUID_DEBUG") && atoi(getenv("RAYLIBGAME_FLUID_DEBUG")) != 0;
bool Fluid::DebugView() { return debugView; }
void Fluid::SetDebugView(bool on) { debugView = on; }

namespace {
    // A published cell at a body-local point: its fill (0-255) and flags (and its ground share, #454); false if none.
    bool PubCell(const WaterField::Site& s, Vector3 local, int dk, uint8_t& fill, uint8_t& flags, float* frac = nullptr, uint8_t* shut = nullptr) {
        float fx, fy, fz;
        s.frame(local, fx, fy, fz);
        uint8_t sh = 0;
        if (!s.cell((int)floorf(fx), (int)floorf(fy), (int)floorf(fz) + dk, fill, flags, sh)) return false;
        if (frac) *frac = fz - floorf(fz);
        if (shut) *shut = sh;
        return true;
    }
}

float Fluid::GravityScale(const Planetoid& body) { return FluidGravityScale(body); }

float Fluid::PressureAt(const Planetoid& body, Vector3 local) {
    const float kRhoG = 1000.0f * 9.81f * FluidGravityScale(body); // Pa per metre of water (the body's g, #1942)
    const WaterField::SnapshotPtr snapNow = WaterField::Current();
    for (const WaterField::Site& s : snapNow->sites) {
        if (s.body != body.id) continue;
        float fx, fy, fz;
        s.frame(local, fx, fy, fz);
        const int ci = (int)floorf(fx), cj = (int)floorf(fy), ck = (int)floorf(fz);
        uint8_t f, fl, sh;
        if (!s.cell(ci, cj, ck, f, fl, sh)) continue;      // another site, or the generated water decides (below)
        if ((fl & kSolid) || f == 0) return 0.0f;
        if (f + sh < 255) return std::max(0.0f, ck + (sh + f) / 255.0f - fz) * WaterField::CellSize() * kRhoG; // the surface is in this cell (over its ground, #454)
        // A full cell: the body's free surface, through connected full cells of this kind (as the levelling pass joins
        // them): the highest partial cell or empty cell resting on a full one; a sealed body: its top.
        const uint8_t kind = fl & kKindMask;
        std::unordered_set<int64_t> seen;
        std::deque<std::array<int, 3>> q;
        q.push_back({ ci, cj, ck }); seen.insert(CellKey(ci, cj, ck));
        float level = -1e9f, top = (float)ck + 1.0f;
        static const int d[6][3] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
        while (!q.empty() && seen.size() < 20000) {
            const auto c = q.front(); q.pop_front();
            top = std::max(top, (float)c[2] + 1.0f);
            for (const auto& dd : d) {
                const int nx = c[0] + dd[0], ny = c[1] + dd[1], nz = c[2] + dd[2];
                uint8_t nf, nfl, nsh;
                if (!s.cell(nx, ny, nz, nf, nfl, nsh) || (nfl & kSolid)) continue;
                if (nf > 0 && (nfl & kKindMask) != kind) continue;
                if (nf + nsh >= 255) { if (seen.insert(CellKey(nx, ny, nz)).second) q.push_back({ nx, ny, nz }); }
                else if (nf > 0) level = std::max(level, nz + (nsh + nf) / 255.0f); // a partial cell: the surface
                else if (dd[2] == 1) level = std::max(level, (float)nz);      // open air right over a full cell
            }
        }
        if (level < -1e8f) level = top; // sealed (or past the search): its top
        return std::max(0.0f, level - fz) * WaterField::CellSize() * kRhoG;
    }
    // Generated water: the sea, or a river, lake or pond over it (as IsUnderwater).
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    const float dl = Vector3Length(local);
    if (!pf || dl < 1.0f || pf->seaLevelRadius() <= 0.0f) return 0.0f;
    const Vector3 dir = Vector3Scale(local, 1.0f / dl);
    const float sea = pf->seaLevelRadius();
    float surface = sea;
    if (dl >= sea - 50.0f && pf->inlandWaterNear(dir, 0.0f)) {
        const float w = pf->waterElevation(dir);
        if (w != PlanetField::kNoWater) surface = std::max(surface, sea + w);
    }
    if (dl >= surface || dl < pf->radius + pf->elevation(dir)) return 0.0f; // over the water, or in the bed
    return (surface - dl) * kRhoG;
}

bool Fluid::Wet(const Planetoid& body, Vector3 local) {
    const WaterField::SnapshotPtr snapNow = WaterField::Current();
    for (const WaterField::Site& s : snapNow->sites) {
        if (s.body != body.id) continue;
        uint8_t f, fl, sh; float frac;
        if (!PubCell(s, local, 0, f, fl, &frac, &sh) || (fl & kSolid)) continue;
        if (f > 0 && (sh + f) / 255.0f > frac) return true; // the water stands over the cell's ground (#454)
        // A full cell above counts too (we are in the gap at a surface's edge).
    }
    return false;
}

float Fluid::SurfaceAbove(const Planetoid& body, Vector3 local, float reach) {
    const WaterField::SnapshotPtr snapNow = WaterField::Current();
    for (const WaterField::Site& s : snapNow->sites) {
        if (s.body != body.id) continue;
        uint8_t f, fl, sh; float frac;
        if (!PubCell(s, local, 0, f, fl, &frac, &sh) || f == 0) continue;
        // Up the column while the cell above holds water: a part-full cell under water is not the surface (#1168: a column
        // the pressure pass is lifting has cells a little short of full, and moving water has them too); it counts as full.
        float part = (sh + f) / 255.0f, h = part - frac;
        for (int k = 1; k <= (int)(reach / WaterField::CellSize()); ++k) {
            uint8_t f2, fl2, sh2;
            if (!PubCell(s, local, k, f2, fl2, nullptr, &sh2) || (fl2 & kSolid) || f2 == 0) break;
            h += 1.0f - part;           // the cell below is under water: full
            part = (sh2 + f2) / 255.0f;
            h += part;
        }
        return h * WaterField::CellSize(); // m
    }
    return -1.0f;
}

float Fluid::VolumeAbove(const Planetoid& body, Vector3 local, float radius, float above) {
    const WaterField::SnapshotPtr snapNow = WaterField::Current();
    double vol = 0.0;
    for (const WaterField::Site& s : snapNow->sites) {
        if (s.body != body.id) continue;
        float fx, fy, fz;
        s.frame(local, fx, fy, fz);
        const int R = (int)ceilf(radius / WaterField::CellSize());
        const float aboveC = above / WaterField::CellSize(), rC = radius / WaterField::CellSize(); // cells
        for (int dk = (int)floorf(aboveC); dk <= R; ++dk)
            for (int dj = -R; dj <= R; ++dj)
                for (int di = -R; di <= R; ++di) {
                    const int ci = (int)floorf(fx) + di, cj = (int)floorf(fy) + dj, ck = (int)floorf(fz) + dk;
                    if ((float)ck < fz + aboveC) continue;                                    // the cell's bottom under the line
                    const float ex = ci + 0.5f - fx, ey = cj + 0.5f - fy, ez = ck + 0.5f - fz;
                    if (ex * ex + ey * ey + ez * ez > rC * rC) continue;
                    uint8_t f, fl;
                    uint8_t sh = 0;
                    if (s.cell(ci, cj, ck, f, fl, sh) && !(fl & (kSolid | kSource)) && CellKind(fl) == 0) { vol += f / 255.0 * WaterField::CellVolume(); if (f && EnvFlag("VOLDBG")) { uint8_t fb = 0, flb = 0, shb = 0; const bool hb = s.cell(ci, cj, ck - 1, fb, flb, shb); printf("voldbg: cell %d %d %d (+%.1f over) fill %d shut %d; below %s fill %d shut %d\n", di, dj, dk, ck - fz, f, sh, !hb ? "none" : (flb & kSolid) ? "SOLID" : "open", fb, shb); } }
                }
    }
    return (float)vol;
}

namespace {
    // Generated water where no simulated cell decides (#360: a drained pond's cells are simulated and dry): 0, 10 (a spring) or 100.
    float GeneratedWaterAt(const Planetoid& body, Vector3 local, float radius) {
        if (WaterField::CellFill(*WaterField::Current(), body.id, local, 0) >= 0) return 0.0f;
        const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
        if (!pf) return 0.0f;
        const float d = Vector3Length(local);
        const Vector3 dir = Vector3Scale(local, 1.0f / std::max(d, 1.0f));
        float level = pf->seaLevelRadius();
        const PlanetField::WaterSource ws = pf->waterSourceAt(dir);
        if (ws.kind) level = std::max(level, pf->seaLevelRadius() + ws.level);
        if (d - radius < level && pf->radius + pf->elevation(dir) < level) return ws.kind == 3 ? 10.0f : 100.0f;
        return 0.0f;
    }

    // Every published cell of a site within `radius` (a cube of cells) of a body-local point: fn(fill, flags). Walks the
    // site's bricks, not its cells (#1736: a 16 m query looped a 129^3 cube of quarter-metre cells, ~2.1 M lookups a site,
    // 118 ms every half second from the cave audio): a site whose bricks don't reach the cube, and every missing brick in
    // it, cost nothing. The same cells as the cell-by-cell walk.
    template <typename Fn> void ForCellsNear(const WaterField::Site& s, Vector3 local, float radius, Fn&& fn) {
        if (local.x + radius < s.lo.x || local.x - radius > s.hi.x || local.y + radius < s.lo.y || local.y - radius > s.hi.y ||
            local.z + radius < s.lo.z || local.z - radius > s.hi.z) return; // (the cube's corners stay within radius * sqrt 3 of the point)
        float fx, fy, fz;
        s.frame(local, fx, fy, fz);
        const int ci = (int)floorf(fx), cj = (int)floorf(fy), ck = (int)floorf(fz);
        const int R = (int)ceilf(radius / WaterField::CellSize());
        for (int bk = FloorDiv(ck - R, B); bk <= FloorDiv(ck + R, B); ++bk)
            for (int bj = FloorDiv(cj - R, B); bj <= FloorDiv(cj + R, B); ++bj)
                for (int bi = FloorDiv(ci - R, B); bi <= FloorDiv(ci + R, B); ++bi) {
                    const WaterField::Brick* b = s.brick(bi, bj, bk);
                    if (!b) continue;
                    for (int k = std::max(ck - R, bk * B); k <= std::min(ck + R, bk * B + B - 1); ++k)
                        for (int j = std::max(cj - R, bj * B); j <= std::min(cj + R, bj * B + B - 1); ++j)
                            for (int i = std::max(ci - R, bi * B); i <= std::min(ci + R, bi * B + B - 1); ++i) {
                                const int idx = ((k - bk * B) * B + (j - bj * B)) * B + (i - bi * B);
                                fn(b->fill[idx], b->flags[idx]);
                            }
                }
    }
}

bool Fluid::AnyWaterNear(const Planetoid& body, Vector3 local, float radius, float minVolume) {
    // (#1736) WaterAt's cube is (2 * radius / 0.25 m)^3 cells per site (2 M at 16 m): too slow for a yes/no every 0.5 s.
    // Here: only the bricks the cube touches (a handful of hash lookups), only those the solver says hold water (kinds
    // bit 0), and at most kCellBudget cell reads in all. A budget that runs out with a wet brick in reach answers yes
    // (this is a "look first" test; a false yes only costs the caller its precise follow-up).
    constexpr int kCellBudget = 20000;
    const WaterField::SnapshotPtr snapNow = WaterField::Current();
    int budget = kCellBudget;
    float total = 0.0f;
    const float cellVol = WaterField::CellVolume();
    for (const WaterField::Site& s : snapNow->sites) {
        if (s.body != body.id) continue;
        // Site bounds (body-local, axis-aligned) against the query box.
        if (local.x + radius < s.lo.x || local.x - radius > s.hi.x || local.y + radius < s.lo.y || local.y - radius > s.hi.y ||
            local.z + radius < s.lo.z || local.z - radius > s.hi.z) continue;
        float fx, fy, fz;
        s.frame(local, fx, fy, fz);
        const int R = (int)ceilf(radius / WaterField::CellSize());
        const int ci0 = (int)floorf(fx) - R, cj0 = (int)floorf(fy) - R, ck0 = (int)floorf(fz) - R;
        const int ci1 = (int)floorf(fx) + R, cj1 = (int)floorf(fy) + R, ck1 = (int)floorf(fz) + R;
        for (int bk = FloorDiv(ck0, B); bk <= FloorDiv(ck1, B); ++bk)
            for (int bj = FloorDiv(cj0, B); bj <= FloorDiv(cj1, B); ++bj)
                for (int bi = FloorDiv(ci0, B); bi <= FloorDiv(ci1, B); ++bi) {
                    const WaterField::Brick* b = s.brick(bi, bj, bk);
                    if (!b || !(b->kinds & 1)) continue; // no water (kind 0) in the brick
                    const int i0 = std::max(ci0, bi * B), i1 = std::min(ci1, bi * B + B - 1);
                    const int j0 = std::max(cj0, bj * B), j1 = std::min(cj1, bj * B + B - 1);
                    const int k0 = std::max(ck0, bk * B), k1 = std::min(ck1, bk * B + B - 1);
                    for (int k = k0; k <= k1; ++k)
                        for (int j = j0; j <= j1; ++j)
                            for (int i = i0; i <= i1; ++i) {
                                const int ix = ((k - bk * B) * B + (j - bj * B)) * B + (i - bi * B);
                                const uint8_t fl = b->flags[ix];
                                if (CellKind(fl) != 0) continue;
                                total += (fl & kSource) ? 100.0f : b->fill[ix] / 255.0f * cellVol;
                                if (total > minVolume) return true;
                            }
                    budget -= (i1 - i0 + 1) * (j1 - j0 + 1) * (k1 - k0 + 1);
                    if (budget <= 0) return true;
                }
    }
    // Generated water, as WaterAt's fallback (cheap: one elevation sample).
    return total <= 0.0f && GeneratedWaterAt(body, local, radius) > minVolume;
}

float Fluid::WaterAt(const Planetoid& body, Vector3 local, float radius) {
    float total = 0.0f;
    {
        const WaterField::SnapshotPtr snapNow = WaterField::Current();
        for (const WaterField::Site& s : snapNow->sites) {
            if (s.body != body.id) continue;
            ForCellsNear(s, local, radius, [&](uint8_t f, uint8_t fl) {
                if (CellKind(fl) == 0) total += (fl & kSource) ? 100.0f : f / 255.0f * WaterField::CellVolume();
            });
        }
    }
    // Generated water where no simulated cell decides (#360: a drained pond's cells are simulated and dry).
    if (total <= 0.0f) total = GeneratedWaterAt(body, local, radius);
    return total;
}

namespace {
    // Moving fluid within radius, m^3 per kind.
    void FluidVolumes(const Planetoid& body, Vector3 local, float radius, float out[8]) {
        for (int k = 0; k < 8; ++k) out[k] = 0.0f;
        const WaterField::SnapshotPtr snapNow = WaterField::Current();
        for (const WaterField::Site& s : snapNow->sites) {
            if (s.body != body.id) continue;
            ForCellsNear(s, local, radius, [&](uint8_t f, uint8_t fl) { // (#1736) brick by brick
                if (!(fl & (kSolid | kSource))) out[CellKind(fl)] += f / 255.0f * WaterField::CellVolume();
            });
        }
    }
}

float Fluid::FluidAt(const Planetoid& body, Vector3 local, float radius, int kind) {
    float v[8];
    FluidVolumes(body, local, radius, v);
    return v[std::clamp(kind, 0, 7)];
}

int Fluid::KindAt(const Planetoid& body, Vector3 local, float radius) {
    float v[8];
    FluidVolumes(body, local, radius, v);
    int best = -1;
    for (int k = 1; k < 8; ++k) if (v[k] > 0.05f && (best < 0 || v[k] > v[best])) best = k;
    return best;
}


// (#5990) Where S0 answers it owns the water: its columns decide there, and the old cells over them do not count.
bool Fluid::StandingWaterNear(const Planetoid& body, Vector3 local, float range) {
    constexpr float kBelow = 3.0f, kAbove = 1.0f, kWet = 0.0625f; // m; kWet: the old sim's f >= 64 of a 0.25 m cell
    constexpr float kStep = 0.5f; // under S0's 1 m columns, so a turned grid misses none
    const Vector3 up = Vector3Normalize(local);
    const Vector3 east = Vector3Normalize(Vector3CrossProduct(fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }, up));
    const Vector3 north = Vector3CrossProduct(up, east);
    const int n = (int)ceilf(range / kStep);
    for (int j = -n; j <= n; ++j)
        for (int i = -n; i <= n; ++i) {
            s0spot::Sample s;
            const Vector3 q = Vector3Add(local, Vector3Add(Vector3Scale(east, i * kStep), Vector3Scale(north, j * kStep)));
            // (a dry column's surfM is NaN: the first test is false)
            if (s0world::Query(body, q, s) && s.surfM - s.bedM >= kWet && s.surfM >= s.heightM - kBelow && s.bedM <= s.heightM + kAbove) return true;
        }
    const float radius = Vector3Length(local);
    const WaterField::SnapshotPtr snapNow = WaterField::Current();
    for (const WaterField::Site& s : snapNow->sites) {
        if (s.body != body.id) continue;
        const int R = (int)ceilf(range / WaterField::CellSize());
        // From 3 m under the point to 1 m over it, in metres (#730: it was 3 cells down and 1 up - at the 0.25 m default
        // (#714) a field more than 0.75 m over its water no longer counted as watered).
        const int down = (int)ceilf(3.0f / WaterField::CellSize()), upC = (int)ceilf(1.0f / WaterField::CellSize());
        for (int dk = -down; dk <= upC; ++dk)
            for (int dj = -R; dj <= R; dj += 1)
                for (int di = -R; di <= R; di += 1) {
                    const Vector3 q = Vector3Add(local, Vector3Add(Vector3Add(Vector3Scale(s.e, di * WaterField::CellSize()), Vector3Scale(s.n, dj * WaterField::CellSize())), Vector3Scale(s.u, dk * WaterField::CellSize())));
                    uint8_t f, fl;
                    s0spot::Sample smp; // asked at the point's own height: S0's floor may lie over the cell
                    if (PubCell(s, q, 0, f, fl) && f >= 64 && !(fl & kSolid) && !s0world::Query(body, Vector3Scale(Vector3Normalize(q), radius), smp)) return true;
                }
    }
    return false;
}

void Fluid::Save(FILE* f, uint64_t bodyId) {
    WaitIdle();
    std::lock_guard<std::mutex> lock(simMx);
    std::vector<Site*> mine;
    for (auto& s : sites) if (s->body == bodyId) mine.push_back(s.get());
    fprintf(f, "water %zu cell %.4f\n", mine.size(), WaterField::CellSize()); // cell edge (m): a site saved at another size is dropped on load (W4c)
    for (Site* s : mine) {
        std::vector<Brick*> wet;
        for (auto& kv : s->bricks) {
            Brick& b = *kv.second;
            bool any = false;
            for (int i = 0; i < B3 && !any; ++i) any = b.fill[i] && !(b.flags[i] & kSource);
            if (any || b.basin || b.reach) wet.push_back(&b); // a drained pond's bricks too: loaded fresh they would hold its water again (#360)
        }
        fprintf(f, "site %.4f %.4f %.4f %.6f %.6f %.6f %.6f %.6f %.6f %zu %zu", s->origin.x, s->origin.y, s->origin.z, s->e.x, s->e.y, s->e.z, s->u.x, s->u.y, s->u.z, (size_t)0, wet.size()); // 0: claimed ponds are gone (#360)
        fprintf(f, "\n");
        fprintf(f, "springs %zu\n", s->springs.size());
        for (const Site::Spring& sp : s->springs) {
            fprintf(f, "%d %d %d %d %.4f %.3f r %d", sp.ci, sp.cj, sp.ck, sp.kind, sp.perStepQ / 1048576.0f, sp.head, sp.rel);
            if (sp.period > 0) fprintf(f, " p %d %d %d", sp.period, sp.on, sp.phase); // (#164) a periodic source's schedule
            fprintf(f, "\n");
        }
        fprintf(f, "releases %zu\n", s->releases.size()); // released river reaches (#361)
        for (const Site::Release& r : s->releases)
            fprintf(f, "%d %d %.2f %.4f %.4f %.4f %.6f %.6f %.6f q %.3f %d %.4f u %d b %d\n", r.ci, r.cj, r.r, r.centre.x, r.centre.y, r.centre.z, r.down.x, r.down.y, r.down.z, r.natQm / 1000.0f, r.piece, r.shareQ / 1024.0f, r.upPiece, r.peakBlocked);
        for (Brick* b : wet) {
            // Run-length fill (sources and solid cells as 0: they are re-derived on load).
            fprintf(f, "%d %d %d", b->bi, b->bj, b->bk);
            int i = 0;
            while (i < B3) {
                // A cell's fill (0-255) + 256 x its fluid kind.
            auto code = [&](int c) { return (b->flags[c] & (kSource | kSolid)) ? 0 : b->fill[c] + (b->fill[c] ? 256 * CellKind(b->flags[c]) : 0); };
            const int v = code(i);
                int run = 1;
                while (i + run < B3 && code(i + run) == v) ++run;
                fprintf(f, " %d*%d", v, run);
                i += run;
            }
            fprintf(f, "\n");
        }
    }
    // River flow (#656): the links off their natural flow and the reaches setting one.
    std::vector<std::pair<int, float>> cur, set;
    if (const RiverNetwork* net = RiversOf(bodyId)) net->flowState(cur, set);
    fprintf(f, "riverflow %zu %zu\n", cur.size(), set.size());
    for (const auto& [i, v] : cur) fprintf(f, "%d %.4f\n", i, v);
    for (const auto& [i, v] : set) fprintf(f, "%d %.4f\n", i, v);
}

// (#333, lockstep step 1): deterministic hash of the CPU sim's water state, as Factory::StateHash (factory.cpp:3706):
// sites sorted by (body, index), each site's bricks sorted by key (the brick map iterates in hash order), FNV-1a 64.
// Independent of iteration order and worker count. Not hashed: GPU pool slots (slot, slotNeeded, hadSlot, zeroFaces,
// upload), draw/publish state (changed, drawn*, disp*, colFlow, drawnFlow, flowStep, movingStep, steady, win*,
// checkVol), stats (stat*), levelling marks (lvlSeen, lvlLeaf, lvlPass, lvlBody), soil, column records (rec*, tile*,
// hand); springs/releases are out of step 1's scope. Hash only: no behaviour change.
// (#4883) Each brick hashes on its own (FNV-1a over the fields below, from the basis) and the site folds
// (key, brick hash) in key order, so the value does not depend on how many workers hashed the dirty bricks. A brick's hash is
// cached until something writes a hashed field (Brick::hashDirty): a sleeping brick costs one fold step, not 20k multiplies.
// RAYLIBGAME_FLUID_HASHCHECK (always on in unit-test builds) re-walks the clean bricks too and counts a cache that disagrees.
namespace {
inline uint64_t HashStep(uint64_t h, uint64_t v) { return (h ^ v) * 1099511628211ull; }
uint64_t BrickHash(const Brick& b) {
    const auto F = HashStep;
    uint64_t h = 1469598103934665603ull;
    for (int i = 0; i < B3; ++i)
        for (uint64_t v : { (uint64_t)b.fill[i], (uint64_t)b.flags[i], (uint64_t)b.target[i], (uint64_t)b.shut[i] }) h = F(h, v);
    for (uint64_t v : { (uint64_t)b.ready, (uint64_t)b.keepFill, (uint64_t)b.displace, (uint64_t)b.basin, (uint64_t)b.reach, (uint64_t)b.active, (uint64_t)b.settled, (uint64_t)b.idle, (uint64_t)b.cpuFarAge, (uint64_t)b.checkStep, (uint64_t)b.flatSince, (uint64_t)b.sinkRelease, (uint64_t)b.blockRelease, (uint64_t)b.blocked }) h = F(h, v);
    for (int i = 0; i < 4; ++i) h = F(h, b.cpuMask[i]);
    for (int i = 0; i < B3; ++i) h = F(h, b.check[i]);
    h = F(h, b.lost.size());
    for (const Brick::Lost& o : b.lost) for (uint64_t v : { (uint64_t)o.cell, (uint64_t)o.units, (uint64_t)o.kind }) h = F(h, v);
    h = F(h, b.carry.size()); for (int16_t v : b.carry) h = F(h, v);
    h = F(h, b.press.size()); for (int32_t v : b.press) h = F(h, v);
    h = F(h, b.faces.size());
    for (const FluidKernel::Vec4& f : b.faces) { unsigned w[4]; memcpy(w, &f, sizeof w); for (unsigned x : w) h = F(h, x); }
    return h;
}
// -1: not read yet (the flag is read on the first StateHash call: a scenario sets its environment in main(), after static init).
int gHashVerify = -1;
bool HashVerifyOn() {
    if (gHashVerify < 0) {
#ifdef RAYLIBGAME_UNIT_TESTS
        gHashVerify = 1;
#else
        gHashVerify = EnvFlag("RAYLIBGAME_FLUID_HASHCHECK") ? 1 : 0;
#endif
    }
    return gHashVerify != 0;
}
long long gHashLastBricks = 0, gHashTotalBricks = 0, gHashMismatches = 0;
}

static uint64_t StateHashImpl(bool cached) {
    Fluid::WaitIdle();
    std::lock_guard<std::mutex> lock(simMx); // between ticks, as Save
    struct SiteKeys { Site* sp; std::vector<int64_t> keys; };
    std::vector<SiteKeys> all;
    const bool verify = HashVerifyOn();
    std::vector<Brick*> todo, check; // bricks to hash now; clean bricks to re-walk for the check
    for (const auto& sp : sites) {
        all.push_back({ sp.get(), {} });
        std::vector<int64_t>& keys = all.back().keys;
        for (const auto& kv : sp->bricks) {
            keys.push_back(kv.first);
            Brick* b = kv.second.get();
            if (!cached || b->hashDirty) todo.push_back(b);
            else if (verify) check.push_back(b);
        }
        std::sort(keys.begin(), keys.end());
    }
    ParallelSlots((int)todo.size(), [&](int i) { todo[i]->hashCache = BrickHash(*todo[i]); });
    if (cached) for (Brick* b : todo) b->hashDirty = false;
    if (!check.empty()) {
        std::vector<char> bad(check.size(), 0);
        ParallelSlots((int)check.size(), [&](int i) { bad[i] = BrickHash(*check[i]) != check[i]->hashCache; });
        for (size_t i = 0; i < check.size(); ++i) if (bad[i]) {
            ++gHashMismatches;
            fprintf(stderr, "Fluid::StateHash: stale cached hash for brick (%d,%d,%d): a write to a hashed field did not set hashDirty\n", check[i]->bi, check[i]->bj, check[i]->bk);
#ifdef RAYLIBGAME_UNIT_TESTS
            fflush(stderr); abort(); // a stale cache must fail any test that meets it, not just bump a counter
#endif
            check[i]->hashCache = BrickHash(*check[i]);
        }
    }
    if (cached) { gHashLastBricks = (long long)todo.size(); gHashTotalBricks += gHashLastBricks; }
    std::vector<std::pair<std::pair<uint64_t, int>, uint64_t>> bySite;
    for (const SiteKeys& sk : all) {
        uint64_t h = 1469598103934665603ull;
        for (int64_t k : sk.keys) {
            h = HashStep(h, (uint64_t)k);
            h = HashStep(h, sk.sp->bricks.at(k)->hashCache);
        }
        bySite.push_back({ { sk.sp->body, sk.sp->index }, h });
    }
    std::sort(bySite.begin(), bySite.end()); // the site list's order depends on when each site was first seen
    uint64_t h = 1469598103934665603ull;
    for (const auto& [key, sh] : bySite) for (uint64_t v : { key.first, (uint64_t)key.second, sh }) h = HashStep(h, v);
    return h;
}
uint64_t Fluid::StateHash() { return StateHashImpl(true); }
uint64_t Fluid::StateHashFull() { return StateHashImpl(false); }
Fluid::HashStats Fluid::GetHashStats() { return { gHashLastBricks, gHashTotalBricks, gHashMismatches }; }
void Fluid::SetHashVerify(bool on) { gHashVerify = on ? 1 : 0; }

// (#333, lockstep step 2): the CPU water state of one body as an immutable copy the caller holds, under simMx between
// ticks (as Save): every field the step reads back, so Restore can put the sim into this state. No save-format change.
std::shared_ptr<const Fluid::FluidSnapshot> Fluid::Capture(uint64_t bodyId) {
    WaitIdle();
    std::lock_guard<std::mutex> lock(simMx);
    auto snap = std::make_shared<Fluid::FluidSnapshot>(); snap->body = bodyId; snap->stepCount = stepCount;
    for (const auto& sp : sites) {
        if (sp->body != bodyId) continue;
        assert(sp->pending.empty() && sp->owed.empty());
        Fluid::FluidSnapshot::Site ss;
        ss.body = sp->body; ss.index = sp->index; ss.origin = sp->origin; ss.e = sp->e; ss.n = sp->n; ss.u = sp->u;
        for (const auto& kv : sp->bricks) {
            const Brick& b = *kv.second; Fluid::FluidSnapshot::Brick sb;
            sb.bi = b.bi; sb.bj = b.bj; sb.bk = b.bk; sb.fill = b.fill; sb.flags = b.flags; sb.target = b.target;
            sb.shut = b.shut; sb.check = b.check;
            sb.ready = b.ready; sb.keepFill = b.keepFill; sb.displace = b.displace; sb.basin = b.basin; sb.reach = b.reach;
            sb.active = b.active; sb.settled = b.settled; sb.idle = b.idle; sb.cpuFarAge = b.cpuFarAge; sb.checkStep = b.checkStep;
            sb.flatSince = b.flatSince; sb.sinkRelease = b.sinkRelease; sb.blockRelease = b.blockRelease; sb.blocked = b.blocked;
            for (int i = 0; i < 4; ++i) sb.cpuMask[i] = b.cpuMask[i];
            for (const Brick::Lost& o : b.lost) sb.lost.push_back({ o.cell, o.units, o.kind });
            sb.carry = b.carry; sb.press = b.press; sb.soil = b.soil;
            for (const FluidKernel::Vec4& f : b.faces) sb.faces.push_back({ f.x, f.y, f.z, f.w });
            ss.bricks.push_back(std::move(sb));
        }
        for (const Site::Spring& p : sp->springs) { Fluid::FluidSnapshot::Spring q; // by name; Site::Spring order differs
            q.ci = p.ci; q.cj = p.cj; q.ck = p.ck; q.kind = p.kind; q.perStep = p.perStepQ / 1048576.0f; q.head = p.head; q.acc = (float)((double)p.acc / 1048576.0);
            q.rel = p.rel; q.scale = p.scaleQ / 1024.0f; q.period = p.period; q.on = p.on; q.phase = p.phase;
            ss.springs.push_back(q);
        }
        for (const Site::Release& r : sp->releases) { Fluid::FluidSnapshot::Release q;
            q.ci = r.ci; q.cj = r.cj; q.r = r.r; q.centre = r.centre; q.down = r.down; q.natQ = r.natQm / 1000.0f;
            q.piece = r.piece; q.sinkUnits = r.sinkUnits; q.share = r.shareQ / 1024.0f; q.upPiece = r.upPiece; q.peakBlocked = r.peakBlocked;
            ss.releases.push_back(q);
        }
        snap->sites.push_back(std::move(ss));
    }
    if (const RiverNetwork* net = RiversOf(bodyId)) net->flowState(snap->riverCur, snap->riverSet);
    return snap;
}

void Fluid::Restore(std::shared_ptr<const Fluid::FluidSnapshot> snap) {
    WaitIdle();
    std::lock_guard<std::mutex> lock(simMx);
    // Drop the body's sites. The CPU slot table holds raw Brick* that die with them (#3769), so clear it too.
    for (auto it = sites.begin(); it != sites.end();) {
        if ((*it)->body == snap->body) it = sites.erase(it); else ++it;
    }
    CpuSlotTableClear();
    stepCount = snap->stepCount; // flatSince/checkStep are absolute values compared against it
    for (const auto& ss : snap->sites) {
        auto s = std::make_unique<Site>();
        s->body = ss.body; s->index = ss.index;
        s->origin = ss.origin; s->e = ss.e; s->n = ss.n; s->u = ss.u;
        for (const auto& p : ss.springs) { // assign by name: Site::Spring order is ci,cj,ck,kind,perStep,head,acc,rel,scale,period,on,phase
            Site::Spring q;
            q.ci = p.ci; q.cj = p.cj; q.ck = p.ck; q.kind = p.kind;
            q.perStepQ = (int32_t)std::min<int64_t>((int64_t)std::llround((double)p.perStep * 1048576.0), INT32_MAX); q.head = p.head; q.acc = (int64_t)std::llround((double)p.acc * 1048576.0); q.rel = p.rel; q.scaleQ = std::clamp((int32_t)std::lroundf(p.scale * 1024.0f), 0, 1536);
            q.period = p.period; q.on = p.on; q.phase = p.phase;
            s->springs.push_back(q);
        }
        for (const auto& r : ss.releases) { // assign by name: Site::Release order is ci,cj,r,centre,down,natQ,piece,sinkUnits,share,upPiece,peakBlocked
            Site::Release q;
            q.ci = r.ci; q.cj = r.cj; q.r = r.r; q.centre = r.centre; q.down = r.down;
            q.natQm = (int64_t)std::llround((double)r.natQ * 1000.0); q.piece = r.piece; q.sinkUnits = r.sinkUnits; q.shareQ = std::clamp((int32_t)std::lroundf(r.share * 1024.0f), 0, 1536);
            q.upPiece = r.upPiece; q.peakBlocked = r.peakBlocked;
            s->releases.push_back(q);
        }
        for (const auto& sb : ss.bricks) { // bricks arrive with their final flags: no Classify, no keepFill reclassification (not Load's)
            auto up = std::make_unique<Brick>();
            Brick& b = *up;
            b.bi = sb.bi; b.bj = sb.bj; b.bk = sb.bk;
            b.hashDirty = true;
            b.fill = sb.fill; b.flags = sb.flags; b.target = sb.target; b.shut = sb.shut; b.check = sb.check;
            b.ready = sb.ready; b.keepFill = sb.keepFill; b.displace = sb.displace; b.basin = sb.basin; b.reach = sb.reach;
            b.active = sb.active; b.settled = sb.settled; b.idle = sb.idle; b.cpuFarAge = sb.cpuFarAge;
            b.checkStep = sb.checkStep; b.flatSince = sb.flatSince;
            b.sinkRelease = sb.sinkRelease; b.blockRelease = sb.blockRelease; b.blocked = sb.blocked;
            for (int i = 0; i < 4; ++i) b.cpuMask[i] = sb.cpuMask[i];
            for (const auto& o : sb.lost) b.lost.push_back({ o.cell, o.units, o.kind }); // vector order, as captured
            b.carry = sb.carry; b.press = sb.press; b.soil = sb.soil;
            for (const auto& f : sb.faces) b.faces.push_back({ f.x, f.y, f.z, f.w });
            b.upload = true; // the next CPU tick packs cells, faces, carry, press and cpuMask from the brick (:3066)
            s->bricks[Key(b.bi, b.bj, b.bk)] = std::move(up);
        }
        // Rebuild the nbr wiring as Site::ensure does (:328-330): offsets -x +x -y +y -z +z, both directions.
        const int d[6][3] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };
        for (auto& kv : s->bricks) {
            Brick& b = *kv.second;
            for (int f = 0; f < 6; ++f)
                if (Brick* o = s->find(b.bi + d[f][0], b.bj + d[f][1], b.bk + d[f][2])) { b.nbr[f] = o; o->nbr[f ^ 1] = &b; }
        }
        cpuNbrDirty = true; // as Site::ensure (:331)
        sites.push_back(std::move(s));
    }
    // River flow (#656): empty vectors must not build the network (#737), as Load (:5090).
    if (!snap->riverCur.empty() || !snap->riverSet.empty())
        if (const RiverNetwork* net = RiversOf(snap->body)) net->setFlowState(snap->riverCur, snap->riverSet);
}

void Fluid::Load(FILE* f, uint64_t bodyId) {
    int n = 0;
    if (fscanf(f, " water %d", &n) != 1) return;
    float cell = 1.0f; // saves before W4c: 1 m cells
    if (fscanf(f, " cell %f", &cell) != 1) cell = 1.0f;
    const bool keep = fabsf(cell - WaterField::CellSize()) < 1e-3f; // else read and dropped: the sites start over from the world
    const auto waitT0 = std::chrono::steady_clock::now();
    WaitIdle();
    if (getenv("RAYLIBGAME_LOAD_PROFILE") && getenv("RAYLIBGAME_LOAD_PROFILE")[0] == '1')
        printf("load: fluid waited %.0f ms for the running step (%d sites in the save)\n", std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - waitT0).count(), n);
    std::lock_guard<std::mutex> lock(simMx);
    for (int k = 0; k < n; ++k) {
        auto s = std::make_unique<Site>();
        size_t np = 0, nb = 0;
        if (fscanf(f, " site %f %f %f %f %f %f %f %f %f %zu %zu", &s->origin.x, &s->origin.y, &s->origin.z, &s->e.x, &s->e.y, &s->e.z, &s->u.x, &s->u.y, &s->u.z, &np, &nb) != 11) return;
        s->n = Vector3CrossProduct(s->u, s->e);
        s->body = bodyId;
        s->index = (int)sites.size();
        for (size_t i = 0; i < np; ++i) {
            unsigned long long id = 0;
            if (fscanf(f, " %llu", &id) != 1) break; // old saves: ponds taken over (#360: no more claims; their drained bricks were not stored: the pond refills, pulled in whole)
        }
        int ns = 0; // sources (springs, seeps): "springs N" then one per line
        if (fscanf(f, " springs %d", &ns) == 1)
            for (int j = 0; j < ns; ++j) {
                Site::Spring sp{};
                { float tmp;
                if (fscanf(f, " %d %d %d %d %f %f", &sp.ci, &sp.cj, &sp.ck, &sp.kind, &tmp, &sp.head) == 6) {
                    sp.perStepQ = (int32_t)std::min<int64_t>((int64_t)std::llround((double)tmp * 1048576.0), INT32_MAX);
                    // Its released reach " r <rel>" (#656; older saves: none) and a periodic source's " p <period> <on> <phase>" (#164):
                    // read as this line only, so a damaged field cannot shift what follows. A damaged schedule reads as a continuous source.
                    char rest[128] = "";
                    if (fgets(rest, sizeof rest, f) && !strchr(rest, '\n')) { int c; while ((c = fgetc(f)) != EOF && c != '\n') {} }
                    const int got = sscanf(rest, " r %d p %d %d %d", &sp.rel, &sp.period, &sp.on, &sp.phase);
                    if (got != 4 || sp.period < 1 || sp.on < 0 || sp.on > sp.period || sp.phase < 0 || sp.phase >= sp.period) sp.period = sp.on = sp.phase = 0;
                    s->springs.push_back(sp);
                } else break; // a damaged count must not spin to 2^31 failing reads (#3549)
                }
            }
        int nr = 0; // released river reaches (#361; older saves have none)
        if (fscanf(f, " releases %d", &nr) == 1)
            for (int j = 0; j < nr; ++j) {
                Site::Release r{};
                if (fscanf(f, " %d %d %f %f %f %f %f %f %f", &r.ci, &r.cj, &r.r, &r.centre.x, &r.centre.y, &r.centre.z, &r.down.x, &r.down.y, &r.down.z) == 9) {
                    float tmpQ, tmpShare;
                    if (fscanf(f, " q %f %d %f", &tmpQ, &r.piece, &tmpShare) != 3) { r.natQm = 0; r.piece = -1; r.shareQ = 1024; } // #656 (older saves: none)
                    else { r.natQm = (int64_t)std::llround((double)tmpQ * 1000.0); r.shareQ = (int32_t)std::lroundf(tmpShare * 1024.0f);
                    const long at = ftell(f); if (fscanf(f, " u %d", &r.upPiece) != 1) { r.upPiece = -1; fseek(f, at, SEEK_SET); } else { const long at2 = ftell(f); if (fscanf(f, " b %d", &r.peakBlocked) != 1) { r.peakBlocked = 0; fseek(f, at2, SEEK_SET); } } } // b: the most ground the dam put in the river (#656 follow-up)
                    s->releases.push_back(r);
                } else break; // #3549: same as the springs loop
            }
        // Cell coordinates from the file (#3552): a spring outside the site can never run; a release keeps its index (springs
        // refer to it), so its centre is pulled into cellInRange's bounds (-l .. l + B - 1).
        s->springs.erase(std::remove_if(s->springs.begin(), s->springs.end(), [&](const Site::Spring& sp) { return !s->cellInRange(sp.ci, sp.cj, sp.ck); }), s->springs.end());
        for (Site::Release& r : s->releases) { const int l = s->cellLimit(), h = l + B - 1; r.ci = std::clamp(r.ci, -l, h); r.cj = std::clamp(r.cj, -l, h); }
        for (size_t j = 0; j < nb; ++j) {
            int bi, bj, bk;
            if (fscanf(f, " %d %d %d", &bi, &bj, &bk) != 3) return;
            Brick* b = s->inRange(bi, bj, bk) ? s->ensure(bi, bj, bk) : nullptr; // out of range: its cells are read and dropped (#3552)
            int i = 0;
            while (i < B3) {
                int v, run;
                if (fscanf(f, " %d*%d", &v, &run) != 2) return;
                for (int r = 0; r < run && i < B3; ++r) {
                    if (b) { b->fill[i] = (uint8_t)(v & 255); b->flags[i] = (uint8_t)((b->flags[i] & ~kKindMask) | ((v >> 8) << kKindShift)); }
                    ++i;
                }
            }
            if (b) { b->keepFill = true; b->cpuDirty = true; b->hashDirty = true; }
        }
        if (keep) sites.push_back(std::move(s));
    }
    // River flow (#656; older saves: none - back to where the line would start).
    const long at = ftell(f);
    int nc = 0, ns = 0;
    if (fscanf(f, " riverflow %d %d", &nc, &ns) != 2) { fseek(f, at, SEEK_SET); return; }
    std::vector<std::pair<int, float>> cur, set;
    for (int i = 0; i < nc + ns; ++i) {
        int k = 0; float v = 0.0f;
        if (fscanf(f, " %d %f", &k, &v) != 2) break;
        (i < nc ? cur : set).push_back({ k, v });
    }
    // Only with flow state to restore: RiversOf builds the whole river network on first use (~470 ms), which an empty
    // "riverflow 0 0" line made every load pay up front (#737; it is built later anyway, when water first needs it).
    // A save at another cell size drops its sites, and the flow state goes with them: the reaches that set it start over (#1674).
    if (keep && (!cur.empty() || !set.empty()))
        if (const RiverNetwork* net = RiversOf(bodyId)) net->setFlowState(cur, set);
}

Fluid::Stats Fluid::GetStats() { std::lock_guard<std::mutex> p(pubMx); return pubStats; }

void Fluid::WaitIdle() {
    SpinWaitBackoff([] { return !running.load(); }); // running is file-static, so no capture is needed
}

void Fluid::SetSpeed(int steps) { speed = std::max(1, steps); }

int Fluid::HeadAt(const Planetoid& body, Vector3 local) {
    if (running.load()) WaitIdle();
    std::lock_guard<std::mutex> lock(simMx);
    for (auto& s : sites) {
        if (s->body != body.id) continue;
        int ci, cj, ck; s->cellOf(local, ci, cj, ck);
        Brick* b; int i;
        if (s->cell(ci, cj, ck, b, i)) { if (gCpuSlots && b->cpuSlot >= 0 && PressureOn()) return cpuGrid.pr[(size_t)b->cpuSlot * B3 + i]; return b->press.size() == (size_t)B3 ? b->press[i] : -1; }
    }
    return -1;
}

// Tests (#1168): the simulation's cells whose centres lie in a box, summed - their water, or the water they can hold.
static double SumCellsIn(const Planetoid& body, Vector3 centre, Vector3 ax, Vector3 ay, Vector3 az, Vector3 half, bool capacity) {
    if (running.load()) Fluid::WaitIdle();
    std::lock_guard<std::mutex> lock(simMx);
    double v = 0.0;
    for (auto& s : sites) {
        if (s->body != body.id) continue;
        for (auto& kv : s->bricks) {
            const Brick& b = *kv.second;
            if (!b.ready) continue;
            for (int i = 0; i < B3; ++i) {
                const int units = capacity ? ((b.flags[i] & kSolid) ? 0 : 255 - b.shut[i]) : b.fill[i];
                if (units == 0) continue;
                const int x = i % B, y = (i / B) % B, z = i / (B * B);
                const Vector3 d = Vector3Subtract(s->cellPoint(b.bi * B + x + 0.5f, b.bj * B + y + 0.5f, b.bk * B + z + 0.5f), centre);
                if (fabsf(Vector3DotProduct(d, ax)) <= half.x && fabsf(Vector3DotProduct(d, ay)) <= half.y && fabsf(Vector3DotProduct(d, az)) <= half.z)
                    v += units / 255.0 * WaterField::CellVolume();
            }
        }
    }
    return v;
}
double Fluid::VolumeIn(const Planetoid& body, Vector3 centre, Vector3 ax, Vector3 ay, Vector3 az, Vector3 half) {
    return SumCellsIn(body, centre, ax, ay, az, half, false);
}
double Fluid::CapacityIn(const Planetoid& body, Vector3 centre, Vector3 ax, Vector3 ay, Vector3 az, Vector3 half) {
    return SumCellsIn(body, centre, ax, ay, az, half, true);
}

bool Fluid::Asleep() {
    // Lockstep (tests): the answer must not depend on whether this frame's job has finished yet (#814: a dam-break's wall
    // went at tick 4038 in one run and 4040 in an identical one), so wait for it, as Update does each tick.
    static const bool lockstep = EnvFlag("RAYLIBGAME_FLUID_LOCKSTEP");
    if (lockstep && running.load()) WaitIdle();
    if (running.load()) return false;
    { std::lock_guard<std::mutex> c(cmdMx); if (!commands.empty()) return false; }
    std::lock_guard<std::mutex> lock(simMx);
    for (auto& s : sites) {
        if (!s->pending.empty()) return false;
        for (auto& kv : s->bricks) if (kv.second->active) return false;
    }
    return true;
}

// Tests (#1131): whether the brick holding a body-local point is in steady flow (#674), so a check can wake that brick
// with a pour and see it, instead of comparing global counts (whichever bricks happened to be steady).
bool Fluid::SteadyAt(const Planetoid& body, Vector3 local) {
    std::lock_guard<std::mutex> lock(simMx);
    for (auto& s : sites) {
        if (s->body != body.id) continue;
        int ci, cj, ck;
        s->cellOf(local, ci, cj, ck);
        Brick* b; int i;
        if (s->cell(ci, cj, ck, b, i)) return b->steady;
    }
    return false;
}

// Tests (#3417, #3418): the solver's current the mesher draws over the column holding a body-local point, m/s; -1 when the
// brick has published none (the mesher then falls back to a slope estimate).
float Fluid::DrawnCurrentAt(const Planetoid& body, Vector3 local) {
    std::lock_guard<std::mutex> lock(simMx);
    for (auto& s : sites) {
        if (s->body != body.id) continue;
        int ci, cj, ck;
        s->cellOf(local, ci, cj, ck);
        Brick* b; int i;
        if (!s->cell(ci, cj, ck, b, i) || b->colFlow.size() != 512) continue;
        const int col = i % 256; // x + 16 y
        return 0.01f * hypotf((float)b->colFlow[2 * col], (float)b->colFlow[2 * col + 1]);
    }
    return -1.0f;
}

std::string Fluid::DebugAwake() {
    // Tests (#935): why Asleep() stays false - pending bricks, and the awake ones by state (the first few in full).
    std::lock_guard<std::mutex> lock(simMx);
    int pending = 0, awake = 0, unready = 0, noSlot = 0, settled = 0, steady = 0, upload = 0;
    std::string first;
    for (auto& s : sites) {
        pending += (int)s->pending.size();
        for (auto& kv : s->bricks) {
            const Brick& b = *kv.second;
            if (!b.active) continue;
            ++awake; unready += !b.ready; noSlot += b.slot < 0; settled += b.settled; steady += b.steady; upload += b.upload;
            double sx = 0.0, sy = 0.0; int nCol = 0; // its net current (cm/s, the steady rule's measure)
            for (size_t k = 0; k + 1 < b.colFlow.size(); k += 2) if (b.colFlow[k] || b.colFlow[k + 1]) { sx += b.colFlow[k]; sy += b.colFlow[k + 1]; ++nCol; }
            if (awake <= 4) first += TextFormat(" [%d %d %d: ready %d slot %d idle %d settled %d steady %d changed %d; net current %+.1f %+.1f cm/s over %d columns, win %d/%d]",
                                                b.bi, b.bj, b.bk, (int)b.ready, b.slot, b.idle, (int)b.settled, (int)b.steady, (int)b.changed,
                                                nCol ? sx / nCol : 0.0, nCol ? sy / nCol : 0.0, nCol, b.winFlow, b.winTicks);
            if (awake <= 4) { // its neighbours: missing (-), or ready/active/settled/slot
                first += " nbrs";
                for (int fc = 0; fc < 6; ++fc) {
                    const Brick* o = b.nbr[fc];
                    first += o ? TextFormat(" %d:r%da%ds%d@%d", fc, (int)o->ready, (int)o->active, (int)o->settled, o->slot) : TextFormat(" %d:-", fc);
                }
            }
            if (awake <= 2 && !b.colFlow.empty()) { // its strongest columns: where, how much water, and what is beside them
                std::vector<std::pair<int, int>> cols;
                for (int c = 0; c < 256; ++c) { const int m = abs(b.colFlow[2 * c]) + abs(b.colFlow[2 * c + 1]); if (m) cols.push_back({ -m, c }); }
                std::sort(cols.begin(), cols.end());
                for (size_t q = 0; q < cols.size() && q < 5; ++q) {
                    const int c = cols[q].second, x = c % B, y = c / B;
                    std::string zs; // the column's wet cells: z fill flags, and the -y neighbour's flags at the same z
                    for (int z = 0; z < B; ++z) {
                        const int i = Idx(x, y, z);
                        if (!b.fill[i] && !(b.flags[i] & (kSource | kSink))) continue;
                        const Brick* on = y > 0 ? &b : b.nbr[2]; // across -y: this brick, or the neighbour's y = B-1 row
                        const int iy = y > 0 ? Idx(x, y - 1, z) : Idx(x, B - 1, z);
                        const int ny = on ? on->flags[iy] : -1, nf = on ? on->fill[iy] : -1;
                        zs += TextFormat(" z%d:%d/f%d(-y f%d fill %d)", z, b.fill[i], b.flags[i], ny, nf);
                    }
                    first += TextFormat("\n    col %d,%d flow %+d %+d cm/s:%s", x, y, b.colFlow[2 * c], b.colFlow[2 * c + 1], zs.c_str());
                }
            }
        }
    }
    return TextFormat("pending %d, awake %d (unready %d, no slot %d, settled %d, steady %d, upload %d)%s", pending, awake, unready,
                      noSlot, settled, steady, upload, first.c_str());
}

std::string Fluid::DebugCell(const Planetoid& body, Vector3 local) {
    const WaterField::SnapshotPtr snapNow = WaterField::Current();
    for (const WaterField::Site& s : snapNow->sites) {
        if (s.body != body.id) continue;
        uint8_t f, fl, sh = 0;
        if (!PubCell(s, local, 0, f, fl, nullptr, &sh)) continue;
        // shut: the cell's ground share (#454), last so the older "fill N flags X" prefix still parses (#1520)
        return TextFormat("fill %d flags %s%s%s%s%s shut %d", f, (fl & kSolid) ? "S" : "", (fl & kSource) ? "R" : "", (fl & kStatic) ? "T" : "", (fl & kDug) ? "D" : "", (fl & WaterField::kSink) ? "K" : "", sh);
    }
    return "no site";
}

bool Fluid::Simulated(const Planetoid& body, Vector3 local) {
    return WaterField::CellFill(*WaterField::Current(), body.id, local, 0) >= 0;
}

bool Fluid::GeneratedWaterValid(uint64_t body, Vector3 local) {
    const int f = WaterField::CellFill(*WaterField::Current(), body, local, 0);
    return f < 0 || f > 0;
}

std::vector<FluidSimSwitch> Fluid_SimSwitches() {
    // (#333) The env switches read in src/engine/fluid.cpp, src/engine/fluidkernel.cpp and
    // src/engine/fluidkernel.h that change fluid sim results: a client whose env differs from the host's on any of
    // these desyncs silently. The FluidSimSwitchAudit companion test fails on a new unlisted read in any of the three.
    static const char* kSimSwitches[] = {
        "FLUID_ADVECT_Q", "FLUID_CARRY", "FLUID_COLUMNS", "FLUID_COL_QUARTER", "FLUID_DAMP", "FLUID_NOADVECT",
        "RAYLIBGAME_CPU_FAR", "RAYLIBGAME_CPU_LOD", "RAYLIBGAME_FILM_EVAP", "RAYLIBGAME_FLUID_FLATSLEEP", "RAYLIBGAME_FLUID_FLOW_SPLIT", "RAYLIBGAME_FLUID_GSCALE",
        "RAYLIBGAME_FLUID_INIT", "RAYLIBGAME_FLUID_LEVEL", "RAYLIBGAME_FLUID_LOCKSTEP",
        "RAYLIBGAME_FLUID_NOEVAP", "RAYLIBGAME_FLUID_PRESSURE", "RAYLIBGAME_FLUID_SHARE_INT", "RAYLIBGAME_FLUID_SITE_BRICKS",
        "RAYLIBGAME_FLUID_SUBSTEP_SCALE", "RAYLIBGAME_GEN_ORIGINAL_GROUND",
        "RAYLIBGAME_LOCKSTEP_SHARED_SKIPS",
        "RAYLIBGAME_SOAK", "RAYLIBGAME_STEADY_NET", "RAYLIBGAME_STEADY_SNAPSHOT",
        "RAYLIBGAME_WATER_SHUT",
    };
    std::vector<FluidSimSwitch> out;
    for (const char* n : kSimSwitches) {
        const char* e = getenv(n);
        out.push_back({ n, e ? e : "" });
    }
    return out;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <fstream>
#include <functional>
#include <cstring>
#include <iterator>
#include "unit_helpers.h"
namespace {
struct SnapRig { // (#3652) a field-only scene: one body with n plots, ids 1..n, anchors 10 m apart along +x, no parts
    Planetoid* body; Scene& world;
    SnapRig(int n) : world(UnitTest::FieldOnlyScene()) {
        world.objects.clear();
        auto* b = new Planetoid("snap", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 100.0f);
        b->field = std::make_shared<PlanetField>(7u, 100.0f, false);
        b->plots = std::make_unique<PlotSet>();
        for (int i = 0; i < n; ++i) b->plots->createAt((uint32_t)i + 1, { 10.0f * (i + 1), 0.0f, 0.0f });
        world.objects.push_back(std::unique_ptr<Object>(b)); body = b;
    }
};
}
TEST(SnapSolid, CountsIteratesAndComparesWholePlot) {
    SnapSolid s; // (#3564) two sections: {0,0,0} holds two cells, {1,0,0} one
    s.secs[{ 0, 0, 0 }] = SectionSnap{ std::make_shared<const std::unordered_set<Int3>>(std::unordered_set<Int3>{ Int3{ 0, 0, 0 }, Int3{ 5, 0, 0 } }), Vector3{ 0.0f, 0.0f, 0.0f }, Vector3{ 2.5f, 0.5f, 0.5f } };
    s.secs[{ 1, 0, 0 }] = SectionSnap{ std::make_shared<const std::unordered_set<Int3>>(std::unordered_set<Int3>{ Int3{ 16, 0, 0 } }), Vector3{ 8.0f, 0.0f, 0.0f }, Vector3{ 8.5f, 0.5f, 0.5f } };
    EXPECT_FALSE(s.empty());
    EXPECT_TRUE(s.count(Int3{ 0, 0, 0 }));
    EXPECT_TRUE(s.count(Int3{ 5, 0, 0 }));
    EXPECT_TRUE(s.count(Int3{ 16, 0, 0 }));
    EXPECT_FALSE(s.count(Int3{ 1, 0, 0 }));
    EXPECT_FALSE(s.count(Int3{ 15, 0, 0 }));
    EXPECT_FALSE(s.count(Int3{ 16, 1, 0 }));
    std::vector<Int3> want{ Int3{ 0, 0, 0 }, Int3{ 5, 0, 0 }, Int3{ 16, 0, 0 } };
    std::sort(want.begin(), want.end(), [](const Int3& a, const Int3& b) { return std::tie(a.x, a.y, a.z) < std::tie(b.x, b.y, b.z); });
    std::vector<Int3> got;
    for (const Int3& c : s) got.push_back(c);
    std::sort(got.begin(), got.end(), [](const Int3& a, const Int3& b) { return std::tie(a.x, a.y, a.z) < std::tie(b.x, b.y, b.z); });
    EXPECT_EQ(got.size(), want.size());
    for (size_t i = 0; i < want.size(); ++i) EXPECT_TRUE(want[i] == got[i]);
    SnapSolid copy(s); // a copy of the whole plot compares equal
    EXPECT_TRUE(copy == s);
    copy.secs.erase({ 1, 0, 0 });
    EXPECT_FALSE(copy == s);
    Vector3 lo{}, hi{};
    ASSERT_TRUE(s.bounds(lo, hi));
    EXPECT_FLOAT_EQ(lo.x, 0.0f); EXPECT_FLOAT_EQ(lo.y, 0.0f); EXPECT_FLOAT_EQ(lo.z, 0.0f);
    EXPECT_FLOAT_EQ(hi.x, 8.5f); EXPECT_FLOAT_EQ(hi.y, 0.5f); EXPECT_FLOAT_EQ(hi.z, 0.5f);
    SnapSolid def;
    EXPECT_TRUE(def.empty());
    Vector3 blo{}, bhi{};
    EXPECT_FALSE(def.bounds(blo, bhi));
}
TEST(PartSnaps, OnePlotEditKeepsTheOtherSnapshotsAndCommands) {
    SnapRig rig(50);
    for (auto& pl : rig.body->plots->plots) ASSERT_GE(pl->place(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    UpdatePartSnaps(rig.world);
    auto before = partSnaps[rig.body->id];
    ASSERT_NE(before, nullptr);
    { std::lock_guard<std::mutex> c(cmdMx); commands.clear(); }
    Plot* edited = rig.body->plots->byId(7);
    ASSERT_GE(edited->place(Part{ PartType::Cube, { 2, 0, 0 }, 0, 0 }), 0); // a Cube is one cell: no collision
    UpdatePartSnaps(rig.world);
    auto after = partSnaps[rig.body->id];
    ASSERT_NE(after, nullptr);
    PlotSnap ref = BuildPlotSnap(*edited); // the full-rebuild reference for the edited plot
    for (size_t i = 0; i < before->plots.size(); ++i) {
        if (edited->id == before->plots[i].id) EXPECT_EQ(*after->plots[i].solid, *ref.solid);
        else EXPECT_EQ(after->plots[i].solid.get(), before->plots[i].solid.get()); // (#3652) the same set object
    }
    // the emitted commands equal the full-rebuild reference: bucket diff of the edited plot's old and new sets
    size_t wi = 0; while (before->plots[wi].id != edited->id) ++wi;
    std::unordered_map<int64_t, std::pair<Vector3, bool>> buckets;
    for (const Int3& c : *ref.solid) if (!before->plots[wi].solid->count(c)) NoteBucket(buckets, ref, c, true);
    for (const Int3& c : *before->plots[wi].solid) if (!ref.solid->count(c)) NoteBucket(buckets, ref, c, false);
    std::vector<int64_t> wantK; std::vector<float> wantM;
    for (const auto& kv : buckets) { wantK.push_back(kv.first); wantM.push_back(kv.second.second ? 1.0f : 0.0f); }
    std::sort(wantK.begin(), wantK.end()); std::sort(wantM.begin(), wantM.end());
    std::vector<int64_t> gotK; std::vector<float> gotM;
    { std::lock_guard<std::mutex> c(cmdMx);
      for (const Command& cm : commands) { ASSERT_EQ(cm.kind, 0); ASSERT_EQ(cm.body, rig.body->id);
          gotK.push_back(Key((int)floorf(cm.c.x / 2.0f), (int)floorf(cm.c.y / 2.0f), (int)floorf(cm.c.z / 2.0f))); gotM.push_back(cm.m3); } }
    std::sort(gotK.begin(), gotK.end()); std::sort(gotM.begin(), gotM.end());
    EXPECT_EQ(gotK, wantK); EXPECT_EQ(gotM, wantM);
}
// (#3652) A plot edited by place, remove and retype between two UpdatePartSnaps calls: the incremental
// snapshot's solid set equals BuildPlotSnap's, the untouched plots keep their shared set object, and the
// emitted commands equal the reference bucket diff of the edited plot's old and new sets.
TEST(PartSnaps, IncrementalSnapshotEqualsFullRebuild) {
    SnapRig rig(3);
    Plot* edited = rig.body->plots->byId(2);
    ASSERT_GE(edited->place(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    ASSERT_GE(edited->place(Part{ PartType::Cube, { 20, 0, 0 }, 0, 0 }), 0); // section (1,0,0)
    ASSERT_GE(rig.body->plots->plots[0]->place(Part{ PartType::Cube, { 5, 5, 5 }, 0, 0 }), 0);
    UpdatePartSnaps(rig.world);
    auto before = partSnaps[rig.body->id];
    ASSERT_NE(before, nullptr);
    ASSERT_GE(edited->place(Part{ PartType::Cube, { 1, 0, 0 }, 0, 0 }), 0); // next to the first cell
    ASSERT_TRUE(edited->remove(0));       // part 0 is the cube at (0,0,0)
    ASSERT_TRUE(edited->retype(1, PartType::Slope)); // the cube at (20,0,0): same one-cell footprint
    { std::lock_guard<std::mutex> c(cmdMx); commands.clear(); }
    UpdatePartSnaps(rig.world);
    auto after = partSnaps[rig.body->id];
    ASSERT_NE(after, nullptr);
    PlotSnap ref = BuildPlotSnap(*edited); // the full-rebuild reference for the edited plot
    size_t wi = 0; while (before->plots[wi].id != edited->id) ++wi;
    EXPECT_EQ(*after->plots[wi].solid, *ref.solid);
    for (size_t i = 0; i < before->plots.size(); ++i)
        if (edited->id != before->plots[i].id) EXPECT_EQ(after->plots[i].solid.get(), before->plots[i].solid.get());
    std::unordered_map<int64_t, std::pair<Vector3, bool>> buckets;
    for (const Int3& c : *ref.solid) if (!before->plots[wi].solid->count(c)) NoteBucket(buckets, ref, c, true);
    for (const Int3& c : *before->plots[wi].solid) if (!ref.solid->count(c)) NoteBucket(buckets, ref, c, false);
    std::vector<int64_t> wantK; std::vector<float> wantM;
    for (const auto& kv : buckets) { wantK.push_back(kv.first); wantM.push_back(kv.second.second ? 1.0f : 0.0f); }
    std::sort(wantK.begin(), wantK.end()); std::sort(wantM.begin(), wantM.end());
    std::vector<int64_t> gotK; std::vector<float> gotM;
    { std::lock_guard<std::mutex> c(cmdMx);
      for (const Command& cm : commands) { ASSERT_EQ(cm.kind, 0); ASSERT_EQ(cm.body, rig.body->id);
          gotK.push_back(Key((int)floorf(cm.c.x / 2.0f), (int)floorf(cm.c.y / 2.0f), (int)floorf(cm.c.z / 2.0f))); gotM.push_back(cm.m3); } }
    std::sort(gotK.begin(), gotK.end()); std::sort(gotM.begin(), gotM.end());
    EXPECT_EQ(gotK, wantK); EXPECT_EQ(gotM, wantM);
}
TEST(PartSnaps, OneEditCopiesFarFewerCellsThanThePlot) {
    SnapRig rig(1);
    Plot* pl = rig.body->plots->byId(1);
    const int n = 100;
    for (int i = 0; i < n; ++i) ASSERT_GE(pl->place(Part{ PartType::Cube, { 16 * i, 0, 0 }, 0, 0 }), 0); // one cube per section edge
    UpdatePartSnaps(rig.world); // first build: full snapshots, no incremental copies
    const long base = Fluid_SnapStats().snapCopiedCells;
    ASSERT_GE(pl->place(Part{ PartType::Cube, { 815, 0, 0 }, 0, 0 }), 0); // section-corner cell (local 15,0,0): 4 section keys delivered: (50,0,0), (51,0,0), (50,-1,0), (50,0,-1)
    UpdatePartSnaps(rig.world);
    const long delta = Fluid_SnapStats().snapCopiedCells - base;
    EXPECT_GT(delta, 0);
    EXPECT_LT(delta, n / 10); // (#3564) the edit copies its delivered sections' cells (5), not the plot's 100
    PlotSnap ref = BuildPlotSnap(*pl);
    auto after = partSnaps[rig.body->id];
    ASSERT_NE(after, nullptr);
    EXPECT_EQ(*after->plots[0].solid, *ref.solid); // the incremental result equals the full rebuild
}
// #1425: at 30 FPS two 60 Hz sim steps pass between jobs, so 33 ms is due at each start: the job must run the 1 tick plus the
// remainder it carries, and over a second the ticks run must match real time (40), where one tick a start gave 30.
TEST(Fluid, TicksDueKeepsRealTimeWhenFramesAreLongerThanATick) {
    for (const double frame : { 1.0 / 60, 1.0 / 30, 1.0 / 20, 1.0 / 10 }) {
        double accum = 0.0; long long ticks = 0;
        const int frames = (int)std::lround(1.0 / frame);
        for (int f = 0; f < frames; ++f) { accum += frame; ticks += TicksDue(accum); }
        EXPECT_NEAR((double)ticks, 40.0, 1.5) << "frame " << frame << " s";
    }
    double hitch = 5.0; // a 5 s stall: replay at most kMaxCatchUp ticks, and keep at most 0.1 s
    EXPECT_EQ(TicksDue(hitch), kMaxCatchUp);
    EXPECT_LE(hitch, 0.1 + 1e-9);
    double little = 0.01;
    EXPECT_EQ(TicksDue(little), 0);
}
// #5513: Stats::ticks is what scenarios turn into fluid seconds, so a job that runs several ticks counts them all.
TEST(Fluid, TicksCountSimTicksUnderCatchUp) {
    Scene& world = UnitTest::FieldOnlyScene();
    world.objects.clear();
    accum = 0.0;
    const long long before = diagTicks.load();
    Fluid::Update(world, 0.1f, nullptr); // one call, 4 ticks of water due
    EXPECT_EQ(diagTicks.load() - before, 4);
    accum = 0.0;
}
// #1855 M9: cells past +-1024 (a 256 m site of 0.25 m cells reaches them) kept apart by their keys; brick keys merged them.
TEST(Fluid, CellKeysStayApartPastTheBrickKeysRange) {
    EXPECT_EQ(Key(0, 0, 1030), Key(0, 1, -1018)) << "the old collision (the reason for CellKey)";
    EXPECT_NE(CellKey(0, 0, 1030), CellKey(0, 1, -1018));
    EXPECT_NE(CellKey(-1100, 1100, 0), CellKey(-1100, 1099, 0));
    EXPECT_NE(CellKey(5000, -5000, 2000), CellKey(5000, -5000, -2000));
}
TEST(Fluid, TheInitPaceDefaultIsFourBricksAStep) {
    EXPECT_EQ(kInitPerStepDefault, 4) << "#3618: classifying 24 bricks at once stalled the step ~70 ms; the pace is 4 a step";
}
TEST(Fluid, TheInitPaceDrainsSmallQueuesAtTwentyFourAndBigQueuesAtFour) {
    EXPECT_EQ(InitPace(0), 24);
    EXPECT_EQ(InitPace(kInitSmallQueue), 24) << "a pour's queue drains at the old pace (#3635)";
    EXPECT_EQ(InitPace(kInitSmallQueue + 1), 4) << "a big dig's queue stays at 4 a step (#3618)";
    EXPECT_EQ(InitPace(1350), 4);
}

// #3511: the levelling pass's search by brick marks finds each body as the search by cell keys it replaced did: the same
// cells in the same order (the pass carries its rounding from cell to cell in that order), the same leaves and source levels.
namespace {
// The search before #3511: cells by key in hash sets, a brick lookup per cell.
void LevelCollectByKeys(const Site& s, Brick* b0, int i0, std::unordered_set<int64_t>& seen, size_t maxCells, LevelBody& out) {
    out = LevelBody();
    const int x0 = i0 % B, y0 = (i0 / B) % B, z0 = i0 / (B * B);
    const uint8_t kind0 = b0->flags[i0] & kKindMask;
    std::deque<std::array<int, 3>> q;
    q.push_back({ b0->bi * B + x0, b0->bj * B + y0, b0->bk * B + z0 });
    seen.insert(CellKey(b0->bi * B + x0, b0->bj * B + y0, b0->bk * B + z0));
    std::unordered_set<int64_t> leafSeen;
    auto source = [&out](const Brick* b, int i, int ck) {
        const int th = b->shut[i] + b->target[i];
        out.hasSource = true; out.srcLevel = std::max(out.srcLevel, ck + th / 255.0f);
        if (th < 255) out.srcSurface = std::min(out.srcSurface, ck + th / 255.0f);
    };
    while (!q.empty() && out.comp.size() < maxCells) {
        const auto c = q.front(); q.pop_front();
        Brick* b; int i;
        if (!s.cell(c[0], c[1], c[2], b, i)) continue;
        out.comp.push_back({ b, i, c[2], false });
        if (b->flags[i] & kSource) source(b, i, c[2]);
        const int d[6][3] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
        for (int k = 0; k < 6; ++k) {
            const int nc[3] = { c[0] + d[k][0], c[1] + d[k][1], c[2] + d[k][2] };
            Brick* nb; int ni;
            if (!s.cell(nc[0], nc[1], nc[2], nb, ni) || (nb->flags[ni] & kSolid)) continue;
            if (nb->fill[ni] > 0 && (nb->flags[ni] & kKindMask) != kind0) continue;
            const int64_t nk = CellKey(nc[0], nc[1], nc[2]);
            if (nb->fill[ni] >= Cap(nb, ni)) {
                if (!seen.count(nk)) { seen.insert(nk); q.push_back({ nc[0], nc[1], nc[2] }); }
            } else if ((nb->fill[ni] > 0 || k == 4) && !leafSeen.count(nk)) {
                leafSeen.insert(nk);
                out.comp.push_back({ nb, ni, nc[2], true });
                if (nb->flags[ni] & kSource) source(nb, ni, nc[2]);
            }
        }
    }
}
}
TEST(FluidLevel, TheSearchByBrickMarksFindsTheBodiesTheSearchByKeysFound) {
    for (const size_t maxCells : { kLevelMaxCells, (size_t)700 }) { // 700: bodies cut off at the limit, their rest found by later searches
        // 3 x 3 x 3 bricks around the site's origin (negative coordinates too), one missing and one not classified; stepped
        // water surfaces, some ground, partly solid cells, sources, stray drops and a second fluid on one side.
        Site s;
        unsigned state = 3511u;
        auto rnd = [&state] { state = state * 1664525u + 1013904223u; return state >> 8; };
        for (int bk = -1; bk <= 1; ++bk)
            for (int bj = -1; bj <= 1; ++bj)
                for (int bi = -1; bi <= 1; ++bi) {
                    if (bi == 1 && bj == 1 && bk == 1) continue;
                    Brick* b = s.ensure(bi, bj, bk);
                    ASSERT_NE(b, nullptr);
                    b->ready = !(bi == 0 && bj == -1 && bk == 0);
                    for (int i = 0; i < B3; ++i) {
                        const int gx = bi * B + i % B, gy = bj * B + (i / B) % B, gz = bk * B + i / (B * B);
                        const int level = ((gx + 16) / 6 + (gy + 16) / 5) % 3 * 9 - 6;
                        const unsigned r = rnd() % 100;
                        if (r < 12) { b->flags[i] = kSolid; continue; }
                        if (r < 30) b->shut[i] = (uint8_t)(rnd() % 200);
                        const int cap = Cap(b, i);
                        b->fill[i] = (uint8_t)(gz < level ? cap : gz == level ? (int)(rnd() % cap) : r > 97 ? 1 + (int)(rnd() % 50) : 0);
                        if (b->fill[i] > 0 && gx >= 8) b->flags[i] |= (uint8_t)(1u << kKindShift);
                        if (r >= 30 && r < 32 && b->fill[i] > 0) { b->flags[i] |= kSource; b->target[i] = (uint8_t)(rnd() % (cap + 1)); }
                    }
                }
        s.pending.clear();
        static long long pass = 1000000, bodyId = 1000000; // apart from LevelSite's own stamps
        ++pass;
        std::unordered_set<int64_t> seen;
        LevelBody byKeys, byMarks;
        int bodies = 0, cut = 0; size_t largest = 0;
        for (auto& kv : s.bricks) {
            Brick* b0 = kv.second.get();
            if (!b0->ready) continue;
            for (int i0 = 0; i0 < B3; ++i0) {
                if (b0->fill[i0] < Cap(b0, i0) || (b0->flags[i0] & kSolid)) continue;
                const bool was = seen.count(CellKey(b0->bi * B + i0 % B, b0->bj * B + (i0 / B) % B, b0->bk * B + i0 / (B * B))) != 0;
                ASSERT_EQ(LevelSeen(b0, i0, pass), was) << "brick " << b0->bi << "," << b0->bj << "," << b0->bk << " cell " << i0;
                if (was) continue;
                LevelCollectByKeys(s, b0, i0, seen, maxCells, byKeys);
                LevelCollect(b0, i0, pass, ++bodyId, byMarks, maxCells);
                ASSERT_EQ(byMarks.comp.size(), byKeys.comp.size());
                for (size_t c = 0; c < byKeys.comp.size(); ++c) {
                    const LevelCell& a = byKeys.comp[c]; const LevelCell& m = byMarks.comp[c];
                    ASSERT_TRUE(a.b == m.b && a.i == m.i && a.ck == m.ck && a.leaf == m.leaf) << "body " << bodies << ", cell " << c;
                }
                EXPECT_EQ(byMarks.hasSource, byKeys.hasSource);
                EXPECT_EQ(byMarks.srcLevel, byKeys.srcLevel);
                EXPECT_EQ(byMarks.srcSurface, byKeys.srcSurface);
                ++bodies; cut += byKeys.comp.size() >= maxCells ? 1 : 0; largest = std::max(largest, byKeys.comp.size());
            }
        }
        EXPECT_GE(bodies, 3) << "the scene holds several bodies";
        if (maxCells < kLevelMaxCells) { EXPECT_GT(cut, 0) << "a search stopped at the limit"; }
        else { EXPECT_GT(largest, (size_t)2000) << "a body across bricks"; }
    }
}

// Reclassifying a wet brick whose ground changed (keepFill: ground added by a terrain edit or a part, #2526 step 5). The water
// the new ground displaces is pushed into the open cells beside and above (#3394, user 2026-12-09: "Displaced into neighboring
// cells"); what fits nowhere within reach is counted as the ledger's `displaced`. The total in integer fill units is exact:
// before = after + displaced, nothing appears, and cells the ground did not touch keep their water. Site axes: e = +x, n = +z,
// up = +y, so the body-local y of a cell is its height (the cell's `z` index below); ground is a signed-height field `sd`
// (open > 0), density as the terrain's: ISO_LEVEL - sd * gradient per voxel.
namespace {
class ReclassField : public DensityField {
public:
    explicit ReclassField(std::function<float(Vector3)> f) : sd(std::move(f)) {}
    float baseDensity(Vector3 p) const override { return ISO_LEVEL - sd(p) * DENSITY_GRADIENT / kVoxelSize; }
    VoxelMaterial material(Vector3, float) const override { return VoxelMaterial::Rock; }
    Vector3 fallbackUp(Vector3) const override { return { 0, 1, 0 }; }
    float maxRadius() const override { return 1e6f; }
private:
    std::function<float(Vector3)> sd;
};
using FieldPtr = std::shared_ptr<const DensityField>;
// Ground below height `top` cells (the site's y axis), none when top <= 0. Cell edges sit on whole cells (0.25 m by default).
FieldPtr PlaneGround(float top) { const float cs = WaterField::CellSize(); return std::make_shared<ReclassField>([=](Vector3 p) { return p.y - top * cs; }); }
FieldPtr SlabGround(float lo, float hi) { const float cs = WaterField::CellSize(); return std::make_shared<ReclassField>([=](Vector3 p) { return std::max(lo * cs - p.y, p.y - hi * cs); }); }
FieldPtr WallGround(float lo, float hi) { const float cs = WaterField::CellSize(); return std::make_shared<ReclassField>([=](Vector3 p) { return std::max(lo * cs - p.x, p.x - hi * cs); }); }
FieldPtr NoGround() { return std::make_shared<ReclassField>([](Vector3) { return 1.0f; }); }
// A flat gap: floor under cell `lo`, roof from cell `hi` up, and (when `block`) a 2 x 2 column block over cells x, z 8 and 9 that
// closes the gap there.
FieldPtr GapGround(float lo, float hi, bool block) {
    const float cs = WaterField::CellSize();
    return std::make_shared<ReclassField>([=](Vector3 p) {
        float sd = std::min(p.y - lo * cs, hi * cs - p.y);
        if (block) sd = std::min(sd, std::max({ fabsf(p.x - 9.0f * cs) - cs, fabsf(p.z - 9.0f * cs) - cs, fabsf(p.y - 0.5f * (lo + hi) * cs) - 0.5f * (hi - lo) * cs }));
        return sd;
    });
}

struct ReclassRig {
    Site site;
    long long ledger0 = 0; // the displaced counter when the rig was made
    ReclassRig() { site.origin = { 0, 0, 0 }; site.e = { 1, 0, 0 }; site.n = { 0, 0, 1 }; site.u = { 0, 1, 0 }; ledger0 = ledgerUnits[kLedgerDisplaced].load(); }
    static void Classify(const Site& s, Brick& b, FieldPtr f, bool keep, bool displace = true) {
        BodyRef ref; ref.field = std::move(f);
        uint8_t faces = 0;
        b.keepFill = keep; b.displace = keep && displace;
        ::Classify(s, b, ref, faces);
    }
    // A brick classified on `ground`, then filled: each open cell takes fillOf(x, y, z), at most what it holds.
    std::unique_ptr<Brick> Wet(int bi, int bj, int bk, FieldPtr ground, const std::function<int(int, int, int)>& fillOf) {
        auto b = std::make_unique<Brick>();
        b->bi = bi; b->bj = bj; b->bk = bk;
        Classify(site, *b, ground, false);
        for (int z = 0; z < B; ++z)
            for (int y = 0; y < B; ++y)
                for (int x = 0; x < B; ++x) {
                    const int i = Idx(x, y, z);
                    b->fill[i] = (b->flags[i] & kSolid) ? 0 : (uint8_t)std::min(fillOf(x, y, z), 255 - (int)b->shut[i]);
                }
        return b;
    }
    Brick* Put(std::unique_ptr<Brick> b) { Brick* p = b.get(); site.bricks[Key(p->bi, p->bj, p->bk)] = std::move(b); return p; }
    long long Water() const { long long t = 0; for (const auto& kv : site.bricks) for (uint8_t f : kv.second->fill) t += f; return t; }
    long long displacedLedger() const { return ledgerUnits[kLedgerDisplaced].load() - ledger0; }
    // The step job's part: classify the bricks again on the new ground, collect what they gave up; place it unless `hold`.
    bool displace = true; // false: an edit that adds no ground (a lava crust, a dig)
    long long Reclassify(FieldPtr ground, bool place = true) {
        for (auto& kv : site.bricks) Classify(site, *kv.second, ground, true, displace);
        for (auto& kv : site.bricks) CollectLost(site, *kv.second);
        return place ? PlaceOwed(site) : 0;
    }
    long long Owed() const { long long t = 0; for (const auto& o : site.owed) t += o.units; return t; }
};
// The identity every case must satisfy: whatever was there is still there or counted as displaced, and no cell holds more
// than it can.
void ExpectBalanced(const ReclassRig& rig, long long before, long long unplaced) {
    EXPECT_EQ(before, rig.Water() + unplaced) << "water created or lost without account";
    EXPECT_EQ(rig.displacedLedger(), unplaced) << "the ledger's displaced is what found no room";
    for (const auto& kv : rig.site.bricks)
        for (int i = 0; i < B3; ++i) EXPECT_LE((int)kv.second->fill[i], 255 - (int)kv.second->shut[i]) << "cell " << i << " over its room";
}
} // namespace

// Ground added into a pond: the water it displaces rises over it, filling the free cells of its own column from the pond's
// surface up, each to 255. Every other cell is as it was.
TEST(FluidReclassify, WaterRisesOverGroundAddedFromBelow) {
    ReclassRig rig;
    Brick* b = rig.Put(rig.Wet(0, 0, 0, PlaneGround(2.0f), [](int, int, int z) { return z < 10 ? 255 : 0; }));
    EXPECT_EQ(rig.Water(), 8LL * 256 * 255) << "the pond: cells 2..9";
    const long long before = rig.Water();
    rig.Reclassify(PlaneGround(8.0f), false);
    EXPECT_EQ(rig.Owed(), 6LL * 256 * 255) << "positive control: the ground rose over 6 water cells, 391,680 units";
    EXPECT_EQ(rig.Water(), 2LL * 256 * 255) << "they left their cells (the ground's own)";
    const long long unplaced = PlaceOwed(rig.site);
    EXPECT_EQ(unplaced, 0) << "all of it found room";
    ExpectBalanced(rig, before, unplaced);
    EXPECT_EQ(rig.Water(), 8LL * 256 * 255) << "none lost";
    for (int z = 0; z < B; ++z) EXPECT_EQ((int)b->fill[Idx(3, 4, z)], z >= 8 ? 255 : 0) << "the column: ground to 8, water 8..15 (the pond rose 6 cells), z " << z;
}

TEST(FluidCpuSlots, HostWritersMarkTheBrickDirty) {
    EXPECT_FALSE(gCpuSlots); // the env switch defaults off
    ReclassRig rig;
    Brick* b = rig.Put(rig.Wet(0, 0, 0, PlaneGround(2.0f), [](int, int, int z) { return z < 10 ? 255 : 0; }));
    EXPECT_FALSE(b->cpuDirty);
    rig.Reclassify(PlaneGround(8.0f), false); // Classify rewrites the cells and marks a whole re-pack (611)
    EXPECT_TRUE(b->upload);
    b->upload = false;
    EXPECT_EQ(PlaceOwed(rig.site), 0); // PlaceOwed writes the same brick's cells (1215)
    EXPECT_TRUE(b->cpuDirty);
    CpuSlotTableClear();
}

TEST(FluidCpuSlots, PersistentSlotsRunADamBreak) {
    ReclassRig rig;
    auto site = std::make_unique<Site>();
    site->origin = {0,0,0}; site->e = {1,0,0}; site->n = {0,0,1}; site->u = {0,1,0};
    Site& s = *site;
    Brick* bs[3];
    for (int bi = 0; bi < 3; ++bi) {
        auto up = std::make_unique<Brick>();
        up->bi = bi;
        ReclassRig::Classify(s, *up, PlaneGround(2.0f), false);
        if (bi == 0) for (int i = 0; i < B3; ++i) if (!(up->flags[i] & kSolid)) up->fill[i] = 255;
        bs[bi] = up.get();
        s.bricks[Key(bi, 0, 0)] = std::move(up);
    }
    bs[0]->nbr[1] = bs[1]; bs[1]->nbr[0] = bs[0];
    bs[1]->nbr[1] = bs[2]; bs[2]->nbr[0] = bs[1];
    for (int bi = 0; bi < 3; ++bi) { bs[bi]->ready = true; bs[bi]->active = true; }
    long long total0 = 0;
    for (const auto& kv : s.bricks) for (uint8_t f : kv.second->fill) total0 += f;
    sites.push_back(std::move(site));
    gCpuSlots = true;
    for (int t = 0; t < 300; ++t) CpuTick(3);
    long long total1 = 0;
    for (const auto& kv : s.bricks) for (uint8_t f : kv.second->fill) total1 += f;
    EXPECT_EQ(total1, total0) << "conservation";
    long long midSum = 0;
    for (uint8_t f : bs[1]->fill) midSum += f;
    EXPECT_GT(midSum, 0) << "the water crossed to the middle brick";
    for (int bi = 0; bi < 3; ++bi) EXPECT_GE(bs[bi]->cpuSlot, 0) << "slots persist across ticks";
    gCpuSlots = false;
    CpuSlotTableClear();
    sites.pop_back();
}

TEST(FluidCpuSlots, CpuTickIsBitIdenticalWithAndWithoutPersistentSlots) {
    auto hashRun = [](bool persistent) {
        std::vector<long long> hashes; // one per brick per tick, bricks in bi order
        ReclassRig rig;
        auto site = std::make_unique<Site>();
        site->origin = {0,0,0}; site->e = {1,0,0}; site->n = {0,0,1}; site->u = {0,1,0};
        Site& s = *site;
        Brick* bs[3];
        for (int bi = 0; bi < 3; ++bi) {
            auto up = std::make_unique<Brick>(); up->bi = bi;
            ReclassRig::Classify(s, *up, PlaneGround(2.0f), false);
            if (bi == 0) for (int i = 0; i < B3; ++i) if (!(up->flags[i] & kSolid)) up->fill[i] = 255;
            bs[bi] = up.get(); s.bricks[Key(bi, 0, 0)] = std::move(up);
        }
        bs[0]->nbr[1] = bs[1]; bs[1]->nbr[0] = bs[0]; bs[1]->nbr[1] = bs[2]; bs[2]->nbr[0] = bs[1];
        for (int bi = 0; bi < 3; ++bi) { bs[bi]->ready = true; bs[bi]->active = true; }
        sites.push_back(std::move(site));
        gCpuSlots = persistent;
        for (int t = 0; t < 120; ++t) {
            CpuTick(3);
            for (int bi = 0; bi < 3; ++bi) { // FNV-1a over fill, flags, target, shut, as the trace at 1877-1882
                uint64_t hb = 1469598103934665603ull;
                for (int i = 0; i < B3; ++i) {
                    hb = (hb ^ bs[bi]->fill[i]) * 1099511628211ull;
                    hb = (hb ^ bs[bi]->flags[i]) * 1099511628211ull;
                    hb = (hb ^ bs[bi]->target[i]) * 1099511628211ull;
                    hb = (hb ^ bs[bi]->shut[i]) * 1099511628211ull;
                }
                hashes.push_back((long long)hb);
            }
        }
        const bool held = bs[0]->cpuSlot >= 0;
        gCpuSlots = false; CpuSlotTableClear(); sites.pop_back();
        return std::make_pair(hashes, held);
    };
    const std::pair<std::vector<long long>, bool> a = hashRun(false);
    const std::pair<std::vector<long long>, bool> b = hashRun(true);
    EXPECT_EQ(a.first, b.first) << "120 ticks of every brick's cell state, tick by tick, both paths";
    EXPECT_FALSE(a.second) << "the old path resets cpuSlot at 2730";
    EXPECT_TRUE(b.second) << "the persistent path holds its slots across ticks";
}

TEST(FluidFallVec, LakeWithPourHashesTheSameOffAndOn) {
    auto run = [](bool vec, bool persistent) -> std::pair<uint64_t, uint64_t> {
        ReclassRig rig; // as the persistent-slots tests above: the rig is alive while the slot table is cleared
        gCpuSlots = false; gCpuLod = false; cpuEvapTick = 0;
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_FLUID_FALL_VEC", vec ? "1" : "0");
#else
        setenv("RAYLIBGAME_FLUID_FALL_VEC", vec ? "1" : "0", 1);
#endif
        auto site = std::make_unique<Site>();
        Site& s = *site;
        s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
        s.index = (int)sites.size();
        Brick* bs[3];
        for (int bi = 0; bi < 3; ++bi) {
            auto up = std::make_unique<Brick>(); up->bi = bi;
            ReclassRig::Classify(s, *up, PlaneGround(2.0f), false);
            if (bi == 0) for (int i = 0; i < B3; ++i) if (!(up->flags[i] & kSolid)) up->fill[i] = 255;
            bs[bi] = up.get(); s.bricks[Key(bi, 0, 0)] = std::move(up);
        }
        bs[0]->nbr[1] = bs[1]; bs[1]->nbr[0] = bs[0]; bs[1]->nbr[1] = bs[2]; bs[2]->nbr[0] = bs[1];
        for (int bi = 0; bi < 3; ++bi) { bs[bi]->ready = true; bs[bi]->active = true; }
        sites.push_back(std::move(site));
        const uint64_t h0 = Fluid::StateHash();
        gCpuSlots = persistent;
        for (int t = 0; t < 30; ++t) { for (int bi = 0; bi < 3; ++bi) bs[bi]->changed = false; CpuTick(3); }
        const uint64_t h = Fluid::StateHash();
        gCpuSlots = false; CpuSlotTableClear(); sites.pop_back();
        return { h0, h };
    };
    const std::pair<uint64_t, uint64_t> oldOff = run(false, false);
    const std::pair<uint64_t, uint64_t> oldOn = run(true, false);
    const std::pair<uint64_t, uint64_t> perOff = run(false, true);
    const std::pair<uint64_t, uint64_t> perOn = run(true, true);
#ifdef _WIN32
    _putenv("RAYLIBGAME_FLUID_FALL_VEC=");
#else
    unsetenv("RAYLIBGAME_FLUID_FALL_VEC");
#endif
    EXPECT_NE(oldOff.first, oldOff.second) << "not vacuous";
    EXPECT_NE(perOff.first, perOff.second) << "not vacuous (persistent path)";
    // The claim is vec off == vec on within each path. The two paths are NOT compared with each other here: on this 30-tick
    // rig the persistent path hashes differently from the old path (a possible separate issue; the 120-tick test above passes).
    EXPECT_EQ(oldOn.second, oldOff.second) << "vec flag does not change the hash (old path)";
    EXPECT_EQ(perOn.second, perOff.second) << "vec flag does not change the hash (persistent path)";
}

// (#4882) The film-dry pass skips a sleeping brick whose last recount found no cell that can dry: same hashes and the same dried
// cells as the full walk, with fewer bricks walked cell by cell. Edits at passes 3, 12 and 22 (a speck, a film, a shallow puddle on
// the floor of a lake brick) must still be found: the edit marks the brick changed, so it is walked again.
TEST(FluidFilmDry, SleepingBricksWithNothingToDrySkipTheCellWalkWithIdenticalResults) {
    struct Out { std::vector<uint64_t> hashes; long long scanned = 0, skipped = 0; std::vector<int> fills; };
    auto run = [](bool noSkip) {
        Out o;
        gFilmDryNoSkip = noSkip; gDryPasses = 0;
        gCpuSlots = false; gCpuLod = false; cpuEvapTick = 0;
        std::vector<Brick*> all = ::PublishBenchScene(1, 3);
        for (Brick* b : all) b->changed = true;
        RunJob(); // every brick publishes and recounts once
        gFilmDryScanned = gFilmDrySkipped = 0;
        const std::pair<int, int> edits[3] = { { 3, 2 }, { 12, 5 }, { 22, 12 } };
        std::vector<int> cells;
        for (int pass = 0; pass < 25; ++pass) {
            for (int e = 0; e < 3; ++e)
                if (edits[e].first == pass) {
                    Brick* b = all[(size_t)(e * 3 + 1) % all.size()];
                    int i = -1;
                    for (int c = B * B; c < B3 && i < 0; ++c) // a wet cell with ground (solid) right under it
                        if (b->fill[c] > 0 && !(b->flags[c] & kSolid) && (b->flags[c - B * B] & kSolid)) i = c;
                    EXPECT_GE(i, 0);
                    if (i < 0) continue;
                    b->fill[i] = (uint8_t)edits[e].second; b->changed = true; b->hashDirty = true;
                    cells.push_back(i);
                }
            gFilmDryDue = true;
            RunJob();
            o.hashes.push_back(Fluid::StateHash());
        }
        for (Brick* b : all) o.fills.insert(o.fills.end(), b->fill.begin(), b->fill.end());
        o.scanned = gFilmDryScanned; o.skipped = gFilmDrySkipped;
        CpuSlotTableClear();
        while (!sites.empty()) sites.pop_back();
        WaterField::Clear();
        gFilmDryNoSkip = false;
        return o;
    };
    const Out full = run(true);
    const Out skip = run(false);
    EXPECT_EQ(full.hashes, skip.hashes) << "the lockstep hash after every pass";
    EXPECT_EQ(full.fills, skip.fills);
    EXPECT_NE(full.hashes.front(), full.hashes.back()) << "not vacuous: an edited film dried";
    EXPECT_EQ(full.skipped, 0) << "the full walk visits every sleeping brick every pass";
    EXPECT_EQ(full.scanned, 25 * 9);
    EXPECT_EQ(skip.scanned + skip.skipped, full.scanned) << "every sleeping brick is either walked or skipped";
    EXPECT_LT(skip.scanned, full.scanned / 4) << "the walk shrinks to the edited bricks and the bricks that dried something";
    EXPECT_GT(skip.skipped, 0);
}

// (#5528) The thinning pass asks whether water lies over a puddle's top cell. A speck in the brick above dries in the same
// pass: the answer is the fill from before the pass, not whichever brick happened to be walked first.
TEST(FluidFilmDry, WaterOverAPuddleIsReadBeforeTheBrickAboveDries) {
    constexpr int kPairs = 16; // enough stacks that the bricks' walk order puts some upper brick before its lower one
    gCpuSlots = false; gCpuLod = false; gDryPasses = kFilmThinEvery - 1; // the next dry pass thins
    const int puddle = kindMinSpread[0]; // not a film
    ASSERT_LT(puddle, (int)(kPuddleDryDepth * 255.0f / WaterField::CellSize())) << "a shallow puddle";
    auto site = std::make_unique<Site>();
    Site& s = *site;
    s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
    s.index = (int)sites.size();
    Brick* low[kPairs]; Brick* high[kPairs];
    const int top = Idx(5, 9, B - 1), bottom = Idx(5, 9, 0);
    const int open = Idx(6, 9, B - 1); // the control: the next column, nothing over it
    for (int p = 0; p < kPairs; ++p) {
        auto lo = std::make_unique<Brick>(), hi = std::make_unique<Brick>();
        lo->bi = hi->bi = 2 * p; hi->bk = 1;
        low[p] = lo.get(); high[p] = hi.get();
        lo->nbr[5] = hi.get(); hi->nbr[4] = lo.get();
        lo->ready = hi->ready = true; lo->active = hi->active = false;
        lo->shut[top] = 1; lo->fill[top] = (uint8_t)puddle;
        lo->shut[open] = 1; lo->fill[open] = (uint8_t)puddle;
        hi->shut[bottom] = 1; hi->fill[bottom] = 2; // a speck: dries in this pass
        s.bricks[Key(2 * p, 0, 0)] = std::move(lo);
        s.bricks[Key(2 * p, 0, 1)] = std::move(hi);
    }
    sites.push_back(std::move(site));
    gFilmDryDue = true;
    RunJob();
    for (int p = 0; p < kPairs; ++p) {
        EXPECT_EQ((int)high[p]->fill[bottom], 0) << "pair " << p;
        EXPECT_EQ((int)low[p]->fill[top], puddle) << "pair " << p << ": water lay over it when the pass began";
        EXPECT_EQ((int)low[p]->fill[open], puddle - 1) << "pair " << p << ": an uncovered puddle thins";
    }
    CpuSlotTableClear();
    sites.pop_back();
    WaterField::Clear();
}

namespace {
struct LodRig { // #3650: three bricks in a row west to east on PlaneGround(2.0f), wired as at 4486-4488
    std::unique_ptr<Site> site; Site* sp = nullptr; Brick* bs[3]; // sp: `site` is moved into the global list below
    LodRig() {
        site = std::make_unique<Site>(); sp = site.get(); Site& s = *site;
        s.origin = {0,0,0}; s.e = {1,0,0}; s.n = {0,0,1}; s.u = {0,1,0};
        for (int bi = 0; bi < 3; ++bi) {
            auto up = std::make_unique<Brick>(); up->bi = bi; ReclassRig::Classify(s, *up, PlaneGround(2.0f), false);
            bs[bi] = up.get(); s.bricks[Key(bi, 0, 0)] = std::move(up);
        }
        bs[0]->nbr[1] = bs[1]; bs[1]->nbr[0] = bs[0]; bs[1]->nbr[1] = bs[2]; bs[2]->nbr[0] = bs[1];
        for (int bi = 0; bi < 3; ++bi) { bs[bi]->ready = true; bs[bi]->active = true; }
        sites.push_back(std::move(site));
    }
    ~LodRig() { sites.pop_back(); }
    void Wet(int bi) { for (int i = 0; i < B3; ++i) if (!(bs[bi]->flags[i] & kSolid)) bs[bi]->fill[i] = 255; }
    long long Total() const { long long t = 0; for (const auto& kv : sp->bricks) for (uint8_t f : kv.second->fill) t += f; return t; }
    // The draw clears changed every frame (1720): every brick of the site, the ones the tick asked for beside the rig too.
    void Run(int t) { while (t--) { for (auto& kv : sp->bricks) kv.second->changed = false; CpuTick(3); } }
};
} // namespace

TEST(FluidCpuLod, SettledLakeSkipsQuietBricksAndConservesMass) {
    gCpuSlots = true; gCpuLod = true; cpuLodSkipped = 0;
    LodRig rig;
    for (int bi = 0; bi < 3; ++bi) rig.Wet(bi); // equal surfaces: nothing to move; quiet by idle from tick 15
    const long long total0 = rig.Total();
    rig.Run(200);
    EXPECT_EQ(rig.Total(), total0) << "conservation, quiet bricks skipped";
    EXPECT_GT(cpuLodSkipped, 0) << "the quiet lake's bricks were skipped";
    for (int bi = 0; bi < 3; ++bi) EXPECT_FALSE(rig.bs[bi]->active) << "skipped bricks slept: their idle kept counting";
    gCpuLod = false; gCpuSlots = false; CpuSlotTableClear();
}

TEST(FluidCpuLod, QuietBrickIsSkippedYetWokenByWaterPressingOnIt) {
    for (bool p : { false, true }) {
        gCpuSlots = p; gCpuLod = true; cpuLodSkipped = 0;
        LodRig rig;
        rig.Wet(0); // dam break: the west brick full, the others dry
        rig.bs[1]->idle = 50; // quiet from tick 1 (>= kLodIdleMin), below kSleepSteps
        const long long total0 = rig.Total();
        rig.Run(200);
        EXPECT_EQ(rig.Total(), total0) << "conservation, skipped brick in the dam break, persistent=" << p;
        EXPECT_GT(cpuLodSkipped, 0) << "the quiet middle brick was skipped";
        long long mid = 0;
        for (uint8_t f : rig.bs[1]->fill) mid += f;
        EXPECT_GT(mid, 0) << "the wake flag brought it back, water crossed, persistent=" << p;
        gCpuLod = false; gCpuSlots = false; CpuSlotTableClear();
    }
}

// (#747 lane 202): the scan counters count every brick visited and every one passed over as asleep.
TEST(FluidCpuAwakeSkip, ScanCountersTrackVisitedAndAsleepBricks) {
    for (bool p : { false, true }) {
        gCpuSlots = p; gCpuLod = false; gCpuFar = false; cpuEvapTick = 0; CpuSlotTableClear();
        cpuScanVisits = 0; cpuScanSleep = 0;
        LodRig rig;
        rig.bs[2]->active = false; // dry and asleep: the scan passes over it, nothing wakes it
        rig.Run(20);
        EXPECT_EQ(cpuScanVisits, p ? 120 : 60) << "3 bricks a tick: 2 scans persistent, 1 old, persistent=" << p;
        EXPECT_EQ(cpuScanSleep, 20) << "the sleeper passed over every tick, persistent=" << p;
        gCpuLod = false; gCpuFar = false; gCpuSlots = false; CpuSlotTableClear();
    }
}

TEST(FluidCpuFar, FarDamBreakConservesMass) {
    gCpuSlots = true; gCpuFar = true; cpuFarSkipped = 0;
    gCpuFoci = { { 0, DVec3(200, 0, 0) } }; // metres, body-local: 200 m east of the rig
    LodRig rig;
    rig.Wet(0); // dam break: the west brick full, the others dry; every brick is far, stepped every 4th tick
    const long long total0 = rig.Total();
    rig.Run(200);
    EXPECT_EQ(rig.Total(), total0) << "conservation: a far-skipped brick is not stepped, never dropped";
    EXPECT_GT(cpuFarSkipped, 0) << "the far bricks were skipped";
    gCpuFar = false; gCpuSlots = false; gCpuFoci.clear(); CpuSlotTableClear();
}

TEST(FluidCpuFar, FarSkippedBrickFillsWhenWaterPressesOnIt) {
    for (bool p : { false, true }) {
        gCpuSlots = p; gCpuFar = true; cpuFarSkipped = 0;
        gCpuFoci = { { 0, DVec3(200, 0, 0) } };
        LodRig rig;
        rig.Wet(0); // dam break; the middle brick is far and skipped on 3 ticks of 4
        const long long total0 = rig.Total();
        rig.Run(400); // a far brick steps every 4th tick: the dam break runs at a quarter rate, so run it longer
        EXPECT_EQ(rig.Total(), total0) << "conservation, far dam break, persistent=" << p;
        EXPECT_GT(cpuFarSkipped, 0) << "the far bricks were skipped, persistent=" << p;
        long long mid = 0;
        for (uint8_t f : rig.bs[1]->fill) mid += f;
        EXPECT_GT(mid, 0) << "water pressed on the skipped brick and it filled, persistent=" << p;
        gCpuFar = false; gCpuSlots = false; gCpuFoci.clear(); CpuSlotTableClear();
    }
}

TEST(FluidCpuFar, FocusBesideTheBricksSkipsNothing) {
    gCpuSlots = true; gCpuFar = true; cpuFarSkipped = 0;
    gCpuFoci = { { 0, DVec3(6, 2, 2) } }; // the middle brick's centre: every brick within kFarMetres
    LodRig rig;
    rig.Wet(0);
    rig.Run(50);
    EXPECT_EQ(cpuFarSkipped, 0) << "focus within 96 m of every brick: nothing far-skipped";
    gCpuFar = false; gCpuSlots = false; gCpuFoci.clear(); CpuSlotTableClear();
}

TEST(FluidCpuFar, ABrickNearOneOfTwoFociIsStepped) {
    gCpuFar = true; gCpuFoci = { { 0, DVec3(200, 0, 0) }, { 0, DVec3(100, 2, 2) } };
    LodRig rig;
    for (int bi = 0; bi < 3; ++bi) {
        rig.bs[bi]->changed = false; rig.bs[bi]->displace = false;
        for (int fc = 0; fc < 6; ++fc) if (Brick* o = rig.bs[bi]->nbr[fc]) o->changed = false;
    }
    EXPECT_FALSE(FarSkip(*rig.sp, *rig.bs[2]));
    EXPECT_FALSE(FarSkip(*rig.sp, *rig.bs[1]));
    EXPECT_TRUE(FarSkip(*rig.sp, *rig.bs[0]));
    gCpuFoci = { { 0, DVec3(200, 0, 0) } };
    EXPECT_TRUE(FarSkip(*rig.sp, *rig.bs[2]));
    gCpuFar = false; gCpuFoci.clear();
}

TEST(FluidCpuFlow, DamBreakReadsFlowDownstreamAndStillWater) {
    gCpuSlots = false; gCpuLod = false; gCpuFar = false;
    Planetoid body("flow-readout", DVec3(0, 0, 0), std::make_shared<EmptyField>(1.0f), 1.0f);
    LodRig rig;
    rig.sp->body = body.id; // SiteFor matches the site by body id
    rig.Wet(0); // dam break: west brick full, others dry
    Fluid::FlowAt(body, { 2.0f, 1.0f, 0.5f }, 1.5f); // register the watch
    rig.Run(60); // the break runs east through the watch's cells
    const Vector3 flowing = Fluid::FlowAt(body, { 2.0f, 1.0f, 0.5f }, 1.5f);
    EXPECT_GT(flowing.x, 0.0f) << "east (+x, the site frame's e) is downstream of the west dam";
    rig.Run(500); // the lake settles
    const Vector3 still = Fluid::FlowAt(body, { 2.0f, 1.0f, 0.5f }, 1.5f);
    EXPECT_LT(Vector3Length(still), 0.01f) << "settled water moves no net flux";
    gCpuSlots = false; gCpuLod = false; gCpuFar = false; CpuSlotTableClear();
}

// (#3650) The bench scene conserves its water over 50 ticks on every path the bench A/Bs: default, slots, slots +
// LOD, dam break and lake. The mass the bench times must not move.
TEST(FluidCpuBench, SceneVolumeConservedOver50Ticks) {
    for (int mode : { 0, 1, 2 }) { // 0: default, 1: RAYLIBGAME_CPU_SLOTS, 2: + RAYLIBGAME_CPU_LOD
        gCpuSlots = mode >= 1; gCpuLod = mode == 2;
        for (int lake : { 0, 1 }) {
            const Fluid::CpuBenchResult r = Fluid::RunCpuBench(lake != 0, 50, 1);
            EXPECT_TRUE(r.massOk);
            EXPECT_DOUBLE_EQ(r.volumeEnd, r.volumeStart);
            EXPECT_GT(r.volumeStart, 0.0);
            EXPECT_EQ(r.ms.size(), (size_t)50);
        }
    }
    gCpuSlots = false; gCpuLod = false; CpuSlotTableClear(); // as the FluidCpuLod tests clean up (4607)
}

// (#4166) The river + structures rig conserves every fill unit over 600 ticks, with and without structures.
TEST(FluidCpuBench, RiverStructuresRigConservesUnitsExactly) {
    gCpuSlots = false; gCpuLod = false; gCpuFar = false;
    for (int structures : { 0, 1 }) {
        CpuSlotTableClear();
        std::unique_ptr<Site> scene = BenchCanalScene(true, structures != 0, false);
        Site* sp = scene.get();
        sites.push_back(std::move(scene));
        const long long start = BenchVolume(*sp);
        ASSERT_GT(start, 0);
        for (int t = 0; t < 600; ++t) {
            for (auto& kv : sp->bricks) kv.second->changed = false;
            cpuEvapTick = 0;
            CpuTick(3);
        }
        const long long end = BenchVolume(*sp);
        EXPECT_EQ(end, start) << "conserves every fill unit (structures=" << structures << ")";
        sites.pop_back();
        CpuSlotTableClear();
    }
    gCpuSlots = false; gCpuLod = false; CpuSlotTableClear();
}

// (#472, #3650) The publish bench runs and reports a scene, and the CPU bench's volumes are cubic metres: the lake
// scene's summed fill units over CellVolume() m^3, the same conversion PourDropped (3299) uses - not 255x that.
TEST(FluidCpuBench, PublishSceneRunsAndVolumeIsCubicMetres) {
    const Fluid::PublishBenchResult r = Fluid::RunPublishBench(4, 20);
    EXPECT_GT(r.big.bricks, 0);
    EXPECT_GT(r.many.bricks, 0);
    EXPECT_EQ(r.big.ms.size(), (size_t)20);
    EXPECT_EQ(r.many.ms.size(), (size_t)20);
    long long units = 0; // the bench's lake scene, hand-summed here: every brick's fill bytes
    {
        std::unique_ptr<Site> scene = BenchScene(true);
        for (const auto& kv : scene->bricks) for (uint8_t f : kv.second->fill) units += f;
    }
    const Fluid::CpuBenchResult v = Fluid::RunCpuBench(true, 1, 1);
    EXPECT_DOUBLE_EQ(v.volumeStart, (double)units * WaterField::CellVolume() / 255.0); // m^3, not 255x
    gCpuSlots = false; gCpuLod = false; CpuSlotTableClear(); // as the bench tests above clean up
}

// (#4907) A headless server's publish skips the render-only work (easing, drawn cells, redraw boxes) and nothing else: the
// sim state, the lockstep hash and the published fill/flags/shut/flow come out identical to a drawing run's.
TEST(FluidHeadless, PublishGivesTheSameSimStateAndHashAsADrawingRun) {
    struct Out { std::vector<uint64_t> hashes; std::vector<uint8_t> pubFill, pubFlags, pubShut; std::vector<int16_t> pubFlow; std::vector<uint8_t> pubMoving; std::vector<int> pubCount; long long drawnSum = 0; };
    auto run = [](bool headless) {
        Out o;
        gPublishHeadless = headless ? 1 : 0;
        gCpuSlots = false; gCpuLod = false; cpuEvapTick = 0;
        std::vector<Brick*> all = ::PublishBenchScene(1, 3);
        for (Brick* b : all) b->changed = true;
        std::vector<std::shared_ptr<const WaterField::Brick>> keep; std::set<const WaterField::Brick*> seen; // published copies already counted
        const int pubs = 40; // even: the step accumulator (1.5 a job) is back where it started
        for (int t = 0; t < pubs; ++t) {
            Brick* b = all[(size_t)t % all.size()];
            int i = 0;
            while (i < B3 && (b->fill[i] == 0 || (b->flags[i] & kSolid))) ++i;
            if (i >= B3) i = 0;
            b->hashDirty = true; b->fill[i] = (uint8_t)(b->fill[i] == 255 ? 0 : 255); // identical edits in both runs keep the water moving
            b->changed = true;
            RunJob();
            o.hashes.push_back(Fluid::StateHash());
            // per publish: which bricks got a new published copy, and each one's `moving` (the cadence a drawing run has)
            int fresh = 0;
            for (const WaterField::Site& ps : WaterField::Current()->sites) {
                if (!ps.bricks) continue;
                std::vector<int64_t> keys;
                for (const auto& kv : *ps.bricks) keys.push_back(kv.first);
                std::sort(keys.begin(), keys.end());
                for (int64_t k : keys) {
                    const WaterField::Brick* pbp = ps.bricks->at(k).get();
                    const auto it = seen.find(pbp);
                    if (it == seen.end()) { ++fresh; seen.insert(pbp); keep.push_back(ps.bricks->at(k)); } // kept alive: no address is reused
                    o.pubMoving.push_back(pbp->moving ? 1 : 0);
                }
            }
            o.pubCount.push_back(fresh);
        }
        const WaterField::SnapshotPtr snap = WaterField::Current();
        for (const WaterField::Site& ps : snap->sites) {
            if (!ps.bricks) continue;
            std::vector<int64_t> keys;
            for (const auto& kv : *ps.bricks) keys.push_back(kv.first);
            std::sort(keys.begin(), keys.end());
            for (int64_t k : keys) {
                const WaterField::Brick& pb = *ps.bricks->at(k);
                o.pubFill.insert(o.pubFill.end(), pb.fill.begin(), pb.fill.end());
                o.pubFlags.insert(o.pubFlags.end(), pb.flags.begin(), pb.flags.end());
                o.pubShut.insert(o.pubShut.end(), pb.shut.begin(), pb.shut.end());
                o.pubFlow.insert(o.pubFlow.end(), pb.flow.begin(), pb.flow.end());
                for (uint8_t d : pb.drawn) o.drawnSum += d;
            }
        }
        CpuSlotTableClear();
        while (!sites.empty()) sites.pop_back();
        WaterField::Clear();
        gPublishHeadless = -1;
        return o;
    };
    const Out normal = run(false);
    const Out headless = run(true);
    ASSERT_EQ(normal.hashes.size(), headless.hashes.size());
    EXPECT_NE(normal.hashes.front(), normal.hashes.back()) << "not vacuous: the water moved";
    EXPECT_EQ(normal.hashes, headless.hashes) << "the lockstep hash after every publish";
    EXPECT_FALSE(normal.pubFill.empty());
    EXPECT_EQ(normal.pubFill, headless.pubFill);
    EXPECT_EQ(normal.pubFlags, headless.pubFlags);
    EXPECT_EQ(normal.pubShut, headless.pubShut);
    EXPECT_EQ(normal.pubFlow, headless.pubFlow);
    EXPECT_EQ(normal.pubMoving, headless.pubMoving) << "`moving` of every brick after every publish";
    EXPECT_EQ(normal.pubCount, headless.pubCount) << "bricks published per publish";
    EXPECT_GT(normal.drawnSum, 0) << "the drawing run eases a drawn copy";
    EXPECT_EQ(headless.drawnSum, 0) << "the headless run publishes none";
}

// (#3757) A focus 200 m out far-skips every brick of the bench scene; the water is conserved.
TEST(FluidCpuBench, FocusOffsetFarSkipsEveryBrickAndConservesMass) {
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_BENCH_FOCUS_OFFSET", "200"); // dam break, every brick 190+ m from the focus
#else
    setenv("RAYLIBGAME_BENCH_FOCUS_OFFSET", "200", 1);
#endif
    gCpuFar = true;
    const Fluid::CpuBenchResult r = Fluid::RunCpuBench(false, 50, 1);
    EXPECT_GT(r.farSkippedMean, 0.0) << "focus 200 m out far-skipped the bricks";
    EXPECT_TRUE(r.massOk) << "far skipping conserved the water";
    gCpuFar = false;
#ifdef _WIN32
    _putenv("RAYLIBGAME_BENCH_FOCUS_OFFSET=");
#else
    unsetenv("RAYLIBGAME_BENCH_FOCUS_OFFSET");
#endif
}

// (#747) The optional BRICKS argument scales the scene: 100 bricks leave at least 90 awake, the 6 x 6 default stays
// in 30..40, and the water is still conserved.
TEST(FluidCpuBench, BrickCountKnobScalesAwakeBricks) {
    const Fluid::CpuBenchResult big = Fluid::RunCpuBench(false, 2, 1, 100);
    EXPECT_GE(big.awakeMean, 90.0);
    EXPECT_TRUE(big.massOk);
    EXPECT_EQ(big.ms.size(), (size_t)2);
    const Fluid::CpuBenchResult def = Fluid::RunCpuBench(false, 2, 1);
    EXPECT_GE(def.awakeMean, 30.0);
    EXPECT_LE(def.awakeMean, 40.0);
    gCpuSlots = false; gCpuLod = false; CpuSlotTableClear();
}

TEST(FluidCpuBench, TickTimingSectionsRecorded) {
    for (int k = 0; k < kSecCount; ++k) gTickSecMs[k] = -1.0;
    const Fluid::CpuBenchResult r = Fluid::RunCpuBench(false, 3, 1);
    EXPECT_TRUE(r.massOk);
    double sum = 0.0;
    for (int k = 0; k < kSecCount; ++k) { EXPECT_GE(gTickSecMs[k], 0.0) << kSecNames[k]; sum += gTickSecMs[k]; }
    EXPECT_GT(sum, 0.0) << "host sections recorded";
    double pt[4] = { 0.0, 0.0, 0.0, 0.0 };
    FluidKernel::PassTimingMs(pt); // timing is off again: the accumulators keep this run's values
    EXPECT_GT(pt[0], 0.0); EXPECT_GT(pt[1], 0.0); EXPECT_GT(pt[2], 0.0);
    gCpuSlots = false; gCpuLod = false; CpuSlotTableClear();
}

// (#747) RAYLIBGAME_BENCH_SCENE=dam runs the dam-break scene: the bench's water is the reservoir (not BenchScene's
// basin), and its mass holds over the 40 ticks.
TEST(FluidCpuBench, DamSceneConservesMassAndCensus) {
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_BENCH_SCENE", "dam");
#else
    setenv("RAYLIBGAME_BENCH_SCENE", "dam", 1);
#endif
    gCpuSlots = false; gCpuLod = false;
    const Fluid::CpuBenchResult r = Fluid::RunCpuBench(false, 40, 1);
    {
        std::unique_ptr<Site> d = BenchSceneDam(6);
        EXPECT_DOUBLE_EQ(r.volumeStart, (double)BenchVolume(*d) * WaterField::CellVolume() / 255.0);
    }
    EXPECT_TRUE(r.massOk);
    EXPECT_DOUBLE_EQ(r.volumeEnd, r.volumeStart); // exact, as SceneVolumeConservedOver50Ticks
    EXPECT_GT(r.awakeMean, 0.0);
    EXPECT_EQ(r.ms.size(), (size_t)40);
#ifdef _WIN32
    _putenv("RAYLIBGAME_BENCH_SCENE=");
#else
    unsetenv("RAYLIBGAME_BENCH_SCENE");
#endif
    gCpuSlots = false; gCpuLod = false; CpuSlotTableClear();
}

// (#747) The ripple wakes most of the lake, so the census must see both awake and asleep bricks and the three means
// sum to the scene's 324. The run is 120 ticks, so the tail census (last 100) is asserted too.
TEST(FluidCpuBench, AsleepSceneConservesWaterAndCensusSeesAwakeAndAsleep) {
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_BENCH_SCENE", "asleep");
#else
    setenv("RAYLIBGAME_BENCH_SCENE", "asleep", 1);
#endif
    gCpuSlots = false; gCpuLod = false;
    const Fluid::CpuBenchResult r = Fluid::RunCpuBench(true, 120, 1, 324);
    EXPECT_TRUE(r.massOk);
    EXPECT_DOUBLE_EQ(r.volumeEnd, r.volumeStart);
    EXPECT_EQ(r.ms.size(), (size_t)120);
    EXPECT_GT(gCpuBenchCensus.awakeMean, 0.0);
    EXPECT_GT(gCpuBenchCensus.asleepMean, 0.0);
    EXPECT_NEAR(gCpuBenchCensus.awakeMean + gCpuBenchCensus.steadyMean + gCpuBenchCensus.asleepMean, 324.0, 1.0);
    EXPECT_EQ(gCpuBenchCensus.tailTicks, 100); // the ring holds the last 100 of the 120 ticks
    EXPECT_GE(gCpuBenchCensus.finalAwake, 0);
    EXPECT_LE(gCpuBenchCensus.finalAwake, 324); // within the scene's brick count
#ifdef _WIN32
    _putenv("RAYLIBGAME_BENCH_SCENE=");
#else
    unsetenv("RAYLIBGAME_BENCH_SCENE");
#endif
    gCpuSlots = false; gCpuLod = false; CpuSlotTableClear();
}

// (#747) The dam bench flag's parse maps to the env values RunCpuBench reads.
TEST(FluidCpuBench, DamFlagArgsMapToEnvValues) {
    {
        const Fluid::DamBenchArgs a = Fluid::ParseDamBenchArgs(nullptr, nullptr, nullptr);
        EXPECT_EQ(a.ticks, 1200);
        EXPECT_EQ(a.repeats, 3);
        EXPECT_EQ(a.sceneEnv, "dam");
        EXPECT_EQ(a.outletsEnv, "6");
    }
    {
        const Fluid::DamBenchArgs a = Fluid::ParseDamBenchArgs("200", "2", "4");
        EXPECT_EQ(a.ticks, 200);
        EXPECT_EQ(a.repeats, 2);
        EXPECT_EQ(a.sceneEnv, "dam");
        EXPECT_EQ(a.outletsEnv, "4");
    }
    {
        const Fluid::DamBenchArgs a = Fluid::ParseDamBenchArgs("x", "", "9");
        EXPECT_EQ(a.ticks, 1200);
        EXPECT_EQ(a.repeats, 3);
        EXPECT_EQ(a.sceneEnv, "dam");
        EXPECT_EQ(a.outletsEnv, "6");
    }
    {
        const Fluid::DamBenchArgs a = Fluid::ParseDamBenchArgs(nullptr, nullptr, "0");
        EXPECT_EQ(a.ticks, 1200);
        EXPECT_EQ(a.repeats, 3);
        EXPECT_EQ(a.sceneEnv, "dam");
        EXPECT_EQ(a.outletsEnv, "1");
    }
}

// (#747) No ripple: every brick stays asleep, so the asleep mean is exactly 324 and nothing wakes; the tail asserts
// (60 ticks, all asleep) hold too.
TEST(FluidCpuBench, AsleepStillSceneStaysAsleepAndConserves) {
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_BENCH_SCENE", "asleep-still");
#else
    setenv("RAYLIBGAME_BENCH_SCENE", "asleep-still", 1);
#endif
    gCpuSlots = false; gCpuLod = false;
    const Fluid::CpuBenchResult r = Fluid::RunCpuBench(true, 60, 1, 324);
    EXPECT_TRUE(r.massOk);
    EXPECT_DOUBLE_EQ(r.volumeEnd, r.volumeStart);
    EXPECT_EQ(r.ms.size(), (size_t)60);
    EXPECT_DOUBLE_EQ(gCpuBenchCensus.asleepMean, 324.0);
    EXPECT_DOUBLE_EQ(gCpuBenchCensus.awakeMean + gCpuBenchCensus.steadyMean, 0.0);
    EXPECT_EQ(gCpuBenchCensus.tailTicks, 60); // fewer ticks than the ring: it holds every tick of the run
    EXPECT_EQ(gCpuBenchCensus.finalAwake, 0); // still pond: nothing wakes
    EXPECT_DOUBLE_EQ(gCpuBenchCensus.tailAsleepMean, 324.0);
#ifdef _WIN32
    _putenv("RAYLIBGAME_BENCH_SCENE=");
#else
    unsetenv("RAYLIBGAME_BENCH_SCENE");
#endif
    gCpuSlots = false; gCpuLod = false; CpuSlotTableClear();
}

// (#747) The steady bench's census is read-only and the bench conserves its water.
TEST(FluidSteadyBench, SamplingLeavesStateHashUnchanged) {
    CpuSlotTableClear();
    std::unique_ptr<Site> scene = BenchCanalScene(false, 1);
    Site* sp = scene.get();
    sites.push_back(std::move(scene));
    cpuEvapTick = 0;
    CpuTick(3);
    const uint64_t h0 = Fluid::StateHash();
    SteadySamplePrint(*sp, 1);
    SteadySamplePrint(*sp, 2);
    EXPECT_EQ(Fluid::StateHash(), h0) << "the census must not touch the sim state";
    sites.pop_back();
    CpuSlotTableClear();
    gCpuSlots = false; gCpuLod = false;
    const Fluid::SteadyBenchResult r = Fluid::RunSteadyBench(false, 5, 1, 1);
    EXPECT_TRUE(r.massOk) << "the steady bench conserved its water";
    EXPECT_EQ(r.ms.size(), (size_t)5);
    gCpuSlots = false; gCpuLod = false; CpuSlotTableClear();
}

TEST(FluidSteadyBench, SteadySceneWallsItsChannelAndPlacesSourceAndSink) {
    // (#747) steady scene: walls, source, sink
    {
        std::unique_ptr<Site> scene = BenchCanalScene(false, false, true);
        Site& s = *scene;
        // Source brick: Key(0,0,0)
        auto it0 = s.bricks.find(Key(0, 0, 0));
        ASSERT_NE(it0, s.bricks.end());
        Brick* b0 = it0->second.get();
        int srcCount = 0;
        for (int z = 1; z <= 10; ++z) {
            int i = Idx(1, 8, z);
            EXPECT_TRUE(b0->flags[i] & kSource) << "source cell z=" << z;
            EXPECT_EQ(b0->target[i], 255);
            EXPECT_EQ(b0->fill[i], 255);
            if (b0->flags[i] & kSource) ++srcCount;
            EXPECT_FALSE(b0->flags[i] & kSink);
        }
        // Count total kSource cells in the brick
        int totalSrc = 0;
        for (int i = 0; i < B3; ++i) if (b0->flags[i] & kSource) ++totalSrc;
        EXPECT_EQ(totalSrc, 10);
        // Sink brick: Key(5,0,0)
        auto it5 = s.bricks.find(Key(5, 0, 0));
        ASSERT_NE(it5, s.bricks.end());
        Brick* b5 = it5->second.get();
        int totalSink = 0;
        for (int i = 0; i < B3; ++i) if (b5->flags[i] & kSink) ++totalSink;
        EXPECT_EQ(totalSink, 10);
        for (int z = 1; z <= 10; ++z) {
            int i = Idx(14, 8, z);
            EXPECT_TRUE(b5->flags[i] & kSink) << "sink cell z=" << z;
            EXPECT_EQ(b5->target[i], kSteadySinkTarget);
            EXPECT_EQ(b5->fill[i], 255);
        }
        // Interior brick: Key(1,0,0)
        auto it1 = s.bricks.find(Key(1, 0, 0));
        ASSERT_NE(it1, s.bricks.end());
        Brick* b1 = it1->second.get();
        { int i = Idx(8, 8, 5); EXPECT_TRUE(b1->flags[i] & kDug); EXPECT_EQ(b1->fill[i], 255); }
        { int i = Idx(8, 0, 5); EXPECT_TRUE(b1->flags[i] & kSolid); }
        { int i = Idx(8, 8, 11); EXPECT_TRUE(b1->flags[i] & kSolid); }
        { int i = Idx(8, 8, 0); EXPECT_TRUE(b1->flags[i] & kSolid); }
    }
    // Non-steady: zero kSource and kSink cells
    {
        std::unique_ptr<Site> scene = BenchCanalScene(false, false);
        for (auto& kv : scene->bricks) {
            for (int i = 0; i < B3; ++i) {
                EXPECT_FALSE(kv.second->flags[i] & kSource);
                EXPECT_FALSE(kv.second->flags[i] & kSink);
            }
        }
    }
    // RunSteadyBench with steady=true passes massOk
    {
        CpuSlotTableClear();
        gCpuSlots = false; gCpuLod = false;
        EXPECT_TRUE(Fluid::RunSteadyBench(false, 20, 1, 0, true).massOk);
        gCpuSlots = false; gCpuLod = false; CpuSlotTableClear();
    }
}

// (#747) The steady scene's source creates and its sink deletes in balance; the census counts the changed cells per role
// over the last 100 ticks, after the settle (printed per tick: a measurement first, an assertion only where the numbers hold).
TEST(FluidSteadyBench, SteadyFlowHoldsItsVolumeAndChangesOnlyInsideTheFullChannel) {
    gCpuSlots = true; gCpuLod = false; gCpuFar = false; cpuEvapTick = 0;
    gFluidCensus = true; gCensus.Reset();
    CpuSlotTableClear();
    std::unique_ptr<Site> scene = BenchCanalScene(false, false, true); // 12 bricks, nbr wired, ready and active
    Site* sp = scene.get(); // the unique_ptr is moved into sites below: keep the raw pointer
    sp->index = (int)sites.size();
    sites.push_back(std::move(scene));
    long long v200 = 0, tail[5] = { 0, 0, 0, 0, 0 }, prev[5] = { 0, 0, 0, 0, 0 };
    for (int t = 0; t < kSteadySettle + 300; ++t) {
        for (auto& kv : sp->bricks) { kv.second->changed = false; kv.second->active = true; kv.second->idle = 0; }
        CpuTick(3);
        // No CpuSlotTableClear() here: it zeroes cpuTickNo but not the bricks' cpuSlotNeeded, so from the second tick on
        // every brick reads as "already added this tick" and the list stays empty (a frozen, uncounted scene).
        if (t == kSteadySettle - 1) { // the settle ends: counters, ring and streaks start afresh, as the bench does
            gCensus.Reset();
            for (auto& kv : sp->bricks) { kv.second->censusHash = 0; kv.second->censusStreak = 0; }
        }
        if (t < kSteadySettle) continue;
        if (t == kSteadySettle + 199) v200 = BenchVolume(*sp);
        if (t >= kSteadySettle + 200) {
            long long d[5];
            for (int k = 0; k < 5; ++k) { d[k] = gCensus.roleChanged[k] - prev[k]; tail[k] += d[k]; }
            printf("steady-tail t=%d changed/role: bed %lld interior %lld surface %lld filling %lld draining %lld\n", t, d[0], d[1], d[2], d[3], d[4]);
        }
        for (int k = 0; k < 5; ++k) prev[k] = gCensus.roleChanged[k];
    }
    const long long v300 = BenchVolume(*sp);
    printf("steady-tail total (ticks 200-299): bed %lld interior %lld surface %lld filling %lld draining %lld; volume %lld -> %lld (255 per full cell)\n",
           tail[0], tail[1], tail[2], tail[3], tail[4], v200, v300);
    EXPECT_GT(v200, 0) << "the channel is wet at tick 200";
    EXPECT_GT(v300, 0) << "the channel is wet at tick 300";
    EXPECT_LE(std::llabs(v300 - v200) * 20, v200) << "the source creates and the sink deletes in balance over the last 100 ticks";
    // Measured (headless -O1, 100 settle + 300 ticks, sink target 253): the channel is walled, lidded and full, so it has no free
    // surface: every change is interior (~1020 cells/tick, a flicker inside the flowing full channel), volume -0.03% over the
    // last 100 ticks. (With the sink at 64 the lid row counted as "surface" and the volume fell 10%.)
    EXPECT_GT(tail[kRoleInterior], 0) << "the flowing full channel keeps changing cell fills in the tail";
    EXPECT_EQ(tail[kRoleSurface], 0) << "a lidded, full channel has no free surface";
    EXPECT_EQ(tail[kRoleFilling] + tail[kRoleDraining], 0) << "no cell fills from or drains to zero";
    EXPECT_EQ(gCensus.ringN, kCensusRing);
    EXPECT_EQ(gCensus.ticks, 300) << "every tick after the settle ran the census (a dead tick loop would show here)";
    gFluidCensus = false; gCensus.Reset(); gCpuSlots = false; CpuSlotTableClear(); sites.pop_back();
}

TEST(FluidPathLog, PrintsTheChosenPathExactlyOnce) {
    // (#747) the path line: "[fluid] path=cpu" for the CPU kernel, printed once however often it is asked.
    FILE* tmp = std::tmpfile();
    ASSERT_NE(tmp, nullptr);
    gFluidPathPrinted = false;
    LogFluidPath(tmp);
    LogFluidPath(tmp); // the second call must not print again
    fflush(tmp);
    rewind(tmp);
    char buf[128] = { 0 };
    const size_t got = fread(buf, 1, sizeof(buf) - 1, tmp);
    fclose(tmp);
    EXPECT_EQ(std::string(buf, got), std::string("[fluid] path=cpu\n"));
}

// Ground added into a brick with no room anywhere (every cell full, no neighbour brick): all the displaced water is counted
// in `displaced`, none is created, the rest is untouched.
TEST(FluidReclassify, AFullBrickWithNoRoomCountsEverythingDisplaced) {
    ReclassRig rig;
    rig.Put(rig.Wet(0, 0, 0, NoGround(), [](int, int, int) { return 255; }));
    const long long before = rig.Water();
    EXPECT_EQ(before, 4096LL * 255);
    const long long unplaced = rig.Reclassify(SlabGround(6.0f, 8.0f));
    EXPECT_EQ(unplaced, 2LL * 256 * 255) << "positive control: the slab's 130,560 units went nowhere";
    EXPECT_EQ(rig.displacedLedger(), 130560);
    ExpectBalanced(rig, before, unplaced);
    EXPECT_EQ(rig.Water(), 14LL * 256 * 255);
    EXPECT_EQ(rig.site.bricks.size(), 1u) << "no brick was made to hold it";
}

// A cell the ground only partly fills (shut 63 of 255) holds 192: the 63 over goes up with the water of the cells under it.
TEST(FluidReclassify, OverflowOfAPartlyShutCellGoesUp) {
    ReclassRig rig;
    Brick* b = rig.Put(rig.Wet(0, 0, 0, PlaneGround(2.0f), [](int, int, int z) { return z >= 2 && z <= 8 ? 255 : 0; }));
    const long long before = rig.Water();
    rig.Reclassify(PlaneGround(8.25f), false);
    EXPECT_EQ((int)b->shut[Idx(2, 2, 8)], 63) << "positive control: the straddled cell holds 192";
    EXPECT_EQ((int)b->fill[Idx(2, 2, 8)], 192);
    EXPECT_EQ(rig.Owed(), 256LL * (6 * 255 + 63)) << "six cells of the ground and the 63 over the straddled cell";
    const long long unplaced = PlaceOwed(rig.site);
    ExpectBalanced(rig, before, unplaced);
    EXPECT_EQ((int)b->fill[Idx(2, 2, 8)], 192) << "still full";
    for (int z = 9; z <= 14; ++z) EXPECT_EQ((int)b->fill[Idx(2, 2, z)], 255) << "above the pond's old surface, z " << z;
    EXPECT_EQ((int)b->fill[Idx(2, 2, 15)], 63) << "the 63 over";
    EXPECT_EQ(rig.Water(), before) << "nothing lost";
}

// The column above is ground: the water goes into the columns beside, nearest first. A flat gap (cells 2-3, roof from 4) holding
// 100 of 255 a cell; a block closes it at cells 8-9 x 8-9, its 800 units move to the open cells next to it.
TEST(FluidReclassify, SidewaysWhenTheColumnAboveIsSolid) {
    ReclassRig rig;
    Brick* b = rig.Put(rig.Wet(0, 0, 0, GapGround(2.0f, 4.0f, false), [](int, int, int z) { return z == 2 || z == 3 ? 100 : 0; }));
    const long long before = rig.Water();
    EXPECT_EQ(before, 2LL * 256 * 100);
    rig.Reclassify(GapGround(2.0f, 4.0f, true), false);
    EXPECT_EQ(rig.Owed(), 4LL * 2 * 100) << "positive control: four columns lost two cells of 100";
    for (int z = 2; z < 4; ++z) EXPECT_EQ((int)(b->flags[Idx(8, 8, z)] & kSolid), (int)kSolid) << "the block, z " << z;
    const long long unplaced = PlaceOwed(rig.site);
    ExpectBalanced(rig, before, unplaced);
    EXPECT_EQ(rig.Water(), before) << "none lost";
    EXPECT_EQ((int)b->fill[Idx(8, 8, 2)], 0) << "the block holds none";
    EXPECT_EQ((int)b->fill[Idx(7, 8, 2)], 255) << "the cell beside takes its room first: 100 + 155";
    EXPECT_EQ((int)b->fill[Idx(7, 8, 3)], 145) << "then the cell above it: 100 + 45";
    EXPECT_EQ((int)b->fill[Idx(0, 0, 2)], 100) << "far away: untouched";
}

// Across a brick border: the pond's surface is in the brick above, which exists and is classified: the displaced water goes there.
// Without that brick it is counted displaced and none is made.
TEST(FluidReclassify, AcrossABrickBorderIntoAnExistingNeighbourOrCountedDisplaced) {
    const auto pond = [](int, int, int z) { return z >= 2 ? 255 : 0; };   // the lower brick: cells 2..15
    const auto top = [](int, int, int z) { return z < 4 ? 255 : 0; };     // the upper brick: cells 16..19
    {
        ReclassRig rig;
        Brick* lo = rig.Put(rig.Wet(0, 0, 0, PlaneGround(2.0f), pond));
        Brick* hi = rig.Put(rig.Wet(0, 0, 1, NoGround(), top));
        const long long before = rig.Water();
        EXPECT_EQ(before, (14LL * 256 + 4 * 256) * 255);
        rig.Reclassify(PlaneGround(10.0f), false);
        hi->settled = true; hi->active = false; hi->changed = false; // asleep, as after a long rest
        const long long unplaced = PlaceOwed(rig.site);
        EXPECT_EQ(unplaced, 0);
        ExpectBalanced(rig, before, unplaced);
        EXPECT_EQ((int)(lo->flags[Idx(5, 5, 9)] & kSolid), (int)kSolid) << "positive control: the ground rose to 10";
        for (int z = 0; z < 12; ++z) EXPECT_EQ((int)hi->fill[Idx(5, 5, z)], z < 12 ? 255 : 0) << "the water of 8 cells rose through the border, z " << z;
        EXPECT_EQ((int)hi->fill[Idx(5, 5, 12)], 0);
        EXPECT_TRUE(hi->active && hi->changed && !hi->settled) << "the receiving brick was woken and marked";
    }
    {
        ReclassRig rig;
        rig.Put(rig.Wet(0, 0, 0, PlaneGround(2.0f), pond));
        const long long before = rig.Water();
        const long long unplaced = rig.Reclassify(PlaneGround(10.0f));
        EXPECT_EQ(unplaced, 8LL * 256 * 255) << "positive control: no room in the brick, the brick above is missing";
        ExpectBalanced(rig, before, unplaced);
        EXPECT_EQ(rig.site.bricks.size(), 1u) << "no brick was made";
    }
}

// Receivers: sources and sinks (held at their level or emptied by the kernel) and cells of another fluid take none; the water
// goes on past them. The column's cell 6 is made a sink, cell 7 holds 50 of another fluid.
TEST(FluidReclassify, SourcesSinksAndOtherFluidsTakeNoDisplacedWater) {
    ReclassRig rig;
    Brick* b = rig.Put(rig.Wet(0, 0, 0, PlaneGround(2.0f), [](int, int, int z) { return z < 6 ? 255 : 0; }));
    const long long before = rig.Water();
    rig.Reclassify(PlaneGround(4.0f), false);
    const int sink = Idx(3, 4, 6), other = Idx(3, 4, 7);
    b->flags[sink] |= kSink;
    b->flags[other] = (uint8_t)((b->flags[other] & ~kKindMask) | (1 << kKindShift)); b->fill[other] = 50;
    const long long unplaced = PlaceOwed(rig.site);
    EXPECT_EQ(unplaced, 0) << "it went to the columns beside";
    EXPECT_EQ((int)b->fill[sink], 0) << "a sink takes none";
    EXPECT_EQ((int)b->fill[other], 50) << "another fluid keeps its cell";
    EXPECT_EQ((int)CellKind(b->flags[other]), 1);
    EXPECT_EQ(rig.Water(), before + 50) << "all else placed";
    EXPECT_EQ((int)b->fill[Idx(3, 4, 8)], 255) << "past them, the same column goes on";
    EXPECT_EQ((int)b->fill[Idx(3, 4, 9)], 255);
}

// All fluids displace (user 2026-12-09 18:45: "All fluids displace"): a pond of kind 1 (lava) is pushed up like water, the
// receiving cells take its kind, and a cell holding water (kind 0) is not mixed into: the lava goes past it.
TEST(FluidReclassify, ALavaPondIsDisplacedLikeWaterAndNeverMixesWithWater) {
    ReclassRig rig;
    Brick* b = rig.Put(rig.Wet(0, 0, 0, PlaneGround(2.0f), [](int, int, int z) { return z < 6 ? 255 : 0; }));
    for (int i = 0; i < B3; ++i) if (b->fill[i] > 0) b->flags[i] = (uint8_t)((b->flags[i] & ~kKindMask) | (1 << kKindShift));
    const int wet = Idx(3, 4, 6);
    b->fill[wet] = 50; // water in the lava's way (kind 0)
    const long long before = rig.Water();
    EXPECT_EQ(before, 4LL * 256 * 255 + 50);
    rig.Reclassify(PlaneGround(4.0f), false);
    EXPECT_EQ(rig.Owed(), 2LL * 256 * 255) << "positive control: 130,560 units of lava lost their cells";
    const long long unplaced = PlaceOwed(rig.site);
    EXPECT_EQ(unplaced, 0);
    ExpectBalanced(rig, before, unplaced);
    EXPECT_EQ((int)b->fill[wet], 50) << "the water cell is untouched";
    EXPECT_EQ((int)CellKind(b->flags[wet]), 0) << "and stays water";
    for (int z = 7; z <= 8; ++z) {
        EXPECT_EQ((int)b->fill[Idx(3, 4, z)], 255) << "the lava went past it, z " << z;
        EXPECT_EQ((int)CellKind(b->flags[Idx(3, 4, z)]), 1) << "kept its kind, z " << z;
    }
    EXPECT_EQ((int)b->fill[Idx(3, 4, 9)], 0);
    EXPECT_EQ((int)CellKind(b->flags[Idx(3, 4, 4)]), 1) << "the lava that stayed is lava";
}

// An edit that adds no ground (a lava crust: the rock is the lava; strength 0 fills) keeps the old behaviour: the cell's fluid
// is consumed, nothing is pushed into the neighbours and the ledger counts nothing.
TEST(FluidReclassify, AnEditThatAddsNoGroundDisplacesNothing) {
    ReclassRig rig;
    rig.displace = false;
    rig.Put(rig.Wet(0, 0, 0, PlaneGround(2.0f), [](int, int, int z) { return z < 10 ? 255 : 0; }));
    rig.Reclassify(PlaneGround(8.0f), false);
    EXPECT_EQ(rig.Owed(), 0);
    EXPECT_EQ(rig.Water(), 2LL * 256 * 255) << "the water over the new ground's cells is gone, as before #3394";
    EXPECT_EQ(PlaceOwed(rig.site), 0);
    EXPECT_EQ(rig.displacedLedger(), 0);
    rig.displace = true;
    rig.Put(rig.Wet(0, 1, 0, PlaneGround(2.0f), [](int, int, int z) { return z < 10 ? 255 : 0; }));
    rig.Reclassify(PlaneGround(8.0f), false);
    EXPECT_GT(rig.Owed(), 0) << "positive control: an edit that adds ground displaces";
}

// Nothing changed: the reclassified brick is bit-identical (fill, flags, shut, target), and again on a second pass; nothing is
// displaced. Control: raising the ground then changes it.
TEST(FluidReclassify, ReclassifyWithNoChangeKeepsEveryCellBitIdentical) {
    ReclassRig rig;
    uint32_t seed = 12345;
    Brick* b = rig.Put(rig.Wet(0, 0, 0, PlaneGround(5.25f), [&](int, int, int) { seed = seed * 1664525u + 1013904223u; return (int)(seed >> 24); }));
    const auto fill = b->fill, flags = b->flags, shut = b->shut, target = b->target;
    long long total = 0; for (uint8_t f : fill) total += f;
    EXPECT_GT(total, 0) << "the fixture holds water";
    for (int pass = 0; pass < 2; ++pass) {
        EXPECT_EQ(rig.Reclassify(PlaneGround(5.25f), false), 0);
        EXPECT_EQ(rig.Owed(), 0) << "pass " << pass;
        EXPECT_EQ(rig.Water(), total) << "pass " << pass;
        EXPECT_TRUE(b->fill == fill) << "pass " << pass;
        EXPECT_TRUE(b->flags == flags) << "pass " << pass;
        EXPECT_TRUE(b->shut == shut) << "pass " << pass;
        EXPECT_TRUE(b->target == target) << "pass " << pass;
    }
    rig.Reclassify(PlaneGround(9.0f), false);
    EXPECT_FALSE(b->fill == fill) << "positive control: ground added changes the fills";
    EXPECT_FALSE(b->flags == flags) << "positive control: and the solid mask";
    EXPECT_GT(rig.Owed(), 0);
    const long long unplaced = PlaceOwed(rig.site);
    ExpectBalanced(rig, total, unplaced);
}

// ---- The water surface's tiles (#3450): the store's table and the CPU feeder's records (no GL) ----
namespace {
// A ready brick with rows 0..floor-1 solid and `depth` fill units of water standing on them in every column.
std::unique_ptr<Brick> PoolBrick(int floorRows, int depth) {
    auto b = std::make_unique<Brick>();
    b->ready = true;
    for (int z = 0; z < floorRows; ++z) for (int i = 0; i < B * B; ++i) b->flags[i + B * B * z] = kSolid;
    for (int z = floorRows; z < B && depth > 0; ++z, depth -= 255) for (int i = 0; i < B * B; ++i) b->fill[i + B * B * z] = (uint8_t)std::min(255, depth);
    return b;
}
}

TEST(FluidTiles, ABricksRecordsReadTheBricksOverAndUnderIt) {
    auto low = PoolBrick(4, 12 * 255), high = PoolBrick(0, 300); // a pool filling `low` to its top and 300 units into `high`
    low->nbr[5] = high.get(); high->nbr[4] = low.get();
    BrickRecords(*low); BrickRecords(*high);
    EXPECT_EQ(low->recSimple, 0) << "the surface is in the brick above";
    EXPECT_EQ(low->recWet, 256);
    EXPECT_TRUE(FluidKernel::ColJoinsAbove(low->rec[37]));
    EXPECT_EQ(high->recSimple, 256);
    EXPECT_TRUE(FluidKernel::ColJoinsBelow(high->rec[37]));
    EXPECT_EQ(FluidKernel::ColSurface(high->rec[37]), 300);
    // A brick still being classified is no neighbour, as on the GPU (no slot): the lower pool's top is then open.
    high->ready = false;
    BrickRecords(*low);
    EXPECT_EQ(low->recSimple, 256);
}

TEST(FluidTiles, TheStoreGrowsFrom1024To4096ThenRefusesAndReusesReleasedTiles) {
    TilesReset();
    // Three bricks watched; one stand-in takes every other tile (the table only keeps the pointer).
    auto first = std::make_unique<Brick>(), seventh = std::make_unique<Brick>(), late = std::make_unique<Brick>(), filler = std::make_unique<Brick>();
    EXPECT_TRUE(TileAlloc(*first));
    EXPECT_EQ(first->tile, 0);
    EXPECT_TRUE(first->tileNew);
    EXPECT_EQ((int)T.owner.size(), kTilesStart);
    for (int k = 1; k < kTilesMax; ++k) {
        ASSERT_TRUE(TileAlloc(k == 7 ? *seventh : *filler)) << k;
        ASSERT_EQ((k == 7 ? *seventh : *filler).tile, k) << "tiles are handed out in order and keep their numbers when the store grows";
    }
    EXPECT_EQ((int)T.owner.size(), kTilesMax);
    EXPECT_EQ(T.used, kTilesMax);
    const long long refused = T.refused;
    EXPECT_FALSE(TileAlloc(*late));
    EXPECT_EQ(late->tile, -1);
    EXPECT_EQ(T.refused, refused + 1);
    TileRelease(*seventh);
    EXPECT_EQ(seventh->tile, -1);
    EXPECT_TRUE(TileAlloc(*late));
    EXPECT_EQ(late->tile, 7);
    TilesReset();
    EXPECT_EQ(T.used, 0);
    EXPECT_TRUE(T.owner.empty());
}

TEST(FluidTiles, ABrickTakesATileWithItsFirstSimpleColumnAndGivesItBackDry) {
    TilesReset();
    auto b = PoolBrick(4, 100), side = PoolBrick(4, 100);
    b->nbr[1] = side.get(); side->nbr[0] = b.get();
    BrickRecords(*b); TileAfterRecords(*b);
    BrickRecords(*side); TileAfterRecords(*side);
    ASSERT_GE(b->tile, 0);
    ASSERT_GE(side->tile, 0);
    EXPECT_TRUE(b->tileFeed) << "a fresh tile is seeded from the C++ records";
    EXPECT_EQ(T.feed.size(), 2u);
    EXPECT_NE(std::find(T.headDirty.begin(), T.headDirty.end(), b->tile), T.headDirty.end()) << "its neighbour words go up: the brick beside it took a tile";
    // A film under the drawing limit holds no simple column but is still water: the tile stays. Dry: it goes.
    b->fill.fill(0);
    for (int i = 0; i < B * B; ++i) b->fill[i + B * B * 4] = 2;
    BrickRecords(*b); TileAfterRecords(*b);
    EXPECT_EQ(b->recSimple, 0);
    EXPECT_GE(b->tile, 0);
    b->fill.fill(0);
    BrickRecords(*b); TileAfterRecords(*b);
    EXPECT_EQ(b->tile, -1);
    TilesReset();
}

// ---- Fuzz (#3526): a damaged water block is read as far as it parses; the read never crashes or asks for 64 MB at once ----
// The sites use a cell size that is not the game's, so they are read and dropped: no fluid state is left behind.
// Known: with RAYLIBGAME_FUZZ_ITERS=20000 this seed reaches `springs 2147483647`, which stalls the read (#3549).
#include "unit_helpers.h"
#include "fuzz_util.h"
TEST(FuzzSaves, FluidLoad) {
    const std::string seedText =
        "water 2 cell 0.5000\nsite 1 2 3 1 0 0 0 1 0 2 1\n11 12\nsprings 1\n1 2 3 0 0.5 1.0 r 2\nreleases 1\n1 2 3.0 1 2 3 0 -1 0 q 1.5 2 0.5 u 1 b 0\n0 0 0\n5*100 261*200 0*32768\n"
        "site 10 20 30 1 0 0 0 1 0 0 1\nsprings 0\nreleases 0\n1 -1 2\n255*40000\nriverflow 1 1\n3 0.5\n4 0.25\n";
    const std::string dir = UnitTest::ScratchDir();
    Fuzz::RunFile("Fluid::Load", dir, 2000, 35266, (size_t)64 << 20,
        [&](std::mt19937& rng) { return Fuzz::MutateText(seedText, rng); },
        [&](const std::string& path) {
            FILE* f = fopen(path.c_str(), "r");
            if (!f) return;
            struct Close { FILE* f; ~Close() { fclose(f); } } closer{ f };
            Fluid::Load(f, 999);
        });
}

// #3552: integer-limit coordinates in a save are dropped before any arithmetic on them (the sanitizer build sees overflow).
TEST(FluidSave, OutOfRangeCoordinatesAreSkippedOnLoad) {
    const int edge = SiteBricks() * B + B - 1;
    FILE* f = std::tmpfile();
    ASSERT_NE(f, nullptr);
    fprintf(f, "water 1 cell %.4f\nsite 1 2 3 1 0 0 0 1 0 0 3\n"
               "springs 3\n2147483647 0 0 0 0.5 1.0 r -1\n0 -2147483648 0 0 0.5 1.0 r -1\n1 2 3 0 0.5 1.0 r 0\n"
               "releases 2\n2147483647 -2147483648 3.0 1 2 3 0 -1 0 q 1.5 2 0.5 u 1 b 0\n"
               "%d %d 3.0 1 2 3 0 -1 0 q 1.5 2 0.5 u 1 b 0\n" // the last in-range brick's cells past cellLimit() stay put
               "2147483647 0 0\n5*4096\n-2147483648 -2147483648 -2147483648\n5*4096\n0 0 0\n7*4096\n", WaterField::CellSize(), edge, edge - 1);
    rewind(f);
    const size_t before = sites.size();
    Fluid::Load(f, 999);
    fclose(f);
    ASSERT_EQ(sites.size(), before + 1);
    const Site& s = *sites.back();
    EXPECT_EQ(s.bricks.size(), 1u);
    const Brick* b = s.find(0, 0, 0);
    EXPECT_TRUE(b && b->fill[0] == 7) << "the good brick after the skipped ones still reads";
    EXPECT_EQ(s.springs.size(), 1u);
    ASSERT_EQ(s.releases.size(), 2u);
    EXPECT_EQ(s.releases[0].ci, edge);
    EXPECT_EQ(s.releases[0].cj, -s.cellLimit());
    EXPECT_EQ(s.releases[1].ci, edge);
    EXPECT_EQ(s.releases[1].cj, edge - 1);
    sites.pop_back();
}

TEST(FluidPublish, UntouchedSiteSharesItsBrickMapWithThePreviousSnapshot) {
    auto mk = [](uint8_t v) { auto b = std::make_shared<WaterField::Brick>(); b->fill[0] = v; return b; };
    auto prev = std::make_shared<WaterField::Snapshot>();
    prev->sites.resize(2);
    for (int k = 0; k < 2; ++k) {
        auto m = std::make_shared<WaterField::SiteMap>();
        (*m)[WaterField::BrickKey(0, 0, 0)] = mk(10);
        prev->sites[k].bricks = m;
    }
    auto snap = std::make_shared<WaterField::Snapshot>(); // publish 1
    snap->sites = prev->sites; // share by pointer (#472)
    std::vector<std::shared_ptr<WaterField::SiteMap>> pubMaps(2);
    auto m1 = PublishSiteMap(snap->sites[1], prev->sites[1].bricks.get(), pubMaps[1]);
    (*m1)[WaterField::BrickKey(0, 0, 0)] = mk(20);
    auto m1b = PublishSiteMap(snap->sites[1], prev->sites[1].bricks.get(), pubMaps[1]);
    (*m1b)[WaterField::BrickKey(1, 0, 0)] = mk(30);
    EXPECT_EQ(snap->sites[0].bricks.get(), prev->sites[0].bricks.get()); // untouched: shares
    EXPECT_NE(snap->sites[1].bricks.get(), prev->sites[1].bricks.get()); // touched: copied
    auto snap2 = std::make_shared<WaterField::Snapshot>(); // publish 2
    snap2->sites = snap->sites;
    EXPECT_EQ(snap2->sites[0].bricks.get(), prev->sites[0].bricks.get());
    EXPECT_EQ(snap2->sites[1].bricks.get(), snap->sites[1].bricks.get());
    for (const WaterField::Snapshot* sn : { prev.get(), snap.get(), snap2.get() })
        EXPECT_EQ(sn->sites[0].bricks->at(WaterField::BrickKey(0, 0, 0))->fill[0], 10);
    EXPECT_EQ(snap->sites[1].bricks->at(WaterField::BrickKey(0, 0, 0))->fill[0], 20);
    EXPECT_EQ(snap->sites[1].bricks->at(WaterField::BrickKey(1, 0, 0))->fill[0], 30);
}

TEST(Fluid, SoakGroundIsSoftMaterialOnly) {
    auto field = std::make_shared<PlanetField>(7u, 100.0f, false);
    TerrainDeltas base;
    TerrainDeltasBuilder bld(base);
    // A fill keeps the material of ground that was already solid, so fill balls in the air a metre over the real surface
    // (found by marching down each axis from 300 m).
    auto airOver = [&](Vector3 dir) {
        float t = 300.0f;
        while (t > 0.0f && field->baseDensity({ dir.x * t, dir.y * t, dir.z * t }) < ISO_LEVEL) t -= 0.25f;
        t += 3.0f;
        return Vector3{ dir.x * t, dir.y * t, dir.z * t };
    };
    const Vector3 pg = airOver({ 0.0f, 1.0f, 0.0f }), pr = airOver({ 0.0f, 0.0f, 1.0f });
    bld.apply(TerrainEdit{ pg, 2.0f, 1.0f, false, false, true, (int)VoxelMaterial::Gravel }, *field);
    bld.apply(TerrainEdit{ pr, 2.0f, 1.0f, false, false, true, (int)VoxelMaterial::Rock }, *field);
    auto edits = bld.finish();
    BodyRef ref{ field, edits, nullptr, nullptr, 1.0f };
    EXPECT_TRUE(SoaksAt(ref, pg, false));  // gravel: soft
    EXPECT_FALSE(SoaksAt(ref, pr, false)); // rock: hard
    EXPECT_FALSE(SoaksAt(ref, pg, true));  // built part: never
}

TEST(Fluid, SoakDryStepSoilsFilmsThinEveryPass) {
    EXPECT_TRUE(DryStep(1, false, false));  // resting specks: every pass (#454)
    EXPECT_TRUE(DryStep(2, false, false));
    EXPECT_FALSE(DryStep(3, false, false)); // film on rock: only the thinning pass (#1944)
    EXPECT_TRUE(DryStep(3, true, false));
    EXPECT_TRUE(DryStep(3, false, true));   // (#3681) on soil with RAYLIBGAME_SOAK: every pass
    EXPECT_TRUE(DryStep(9, false, true));
}

TEST(FluidLeftoverDiag, SettledDeepColumnReportsBothGates) {
    Brick b; // (#3895) settled brick, 2 cells deep: deep cell waterover, film above noground
    b.active = false; b.settled = true;
    b.fill[Idx(2, 3, 4)] = 30;      // deep cell: not a film (30 >= kindMinSpread 10), water over it
    b.fill[Idx(2, 3, 5)] = 5;       // film cell above: 5 < 10
    b.flags[Idx(2, 3, 3)] = kSolid; // the ground below the column
    std::string out;
    FluidDiagBrick(b, true, out);   // filmThin = true
    EXPECT_NE(out.find("[fluid-diag] brick (0,0,0) units=35 active=0 settled=1 winTicks=0 winColN=0\n"), std::string::npos);
    EXPECT_NE(out.find("cell (2,3,4) fill=30"), std::string::npos);
    EXPECT_NE(out.find("gate=waterover"), std::string::npos);
    EXPECT_NE(out.find("cell (2,3,5) fill=5"), std::string::npos);
    EXPECT_NE(out.find("gate=noground"), std::string::npos);
}

TEST(FluidLeftoverDiag, WaterOnShutBedHasNoGround) {
    Brick b; // (#3895) film cell on a ground-share bed (shut > 0, not kSolid): ground gate sees no ground
    b.fill[Idx(1, 1, 2)] = 5;
    b.shut[Idx(1, 1, 1)] = 120; // the bed: partly ground, flags 0 (not kSolid)
    std::string out;
    FluidDiagBrick(b, false, out);
    EXPECT_NE(out.find("[fluid-diag] brick (0,0,0) units=5 active=1 settled=0 winTicks=0 winColN=0\n"), std::string::npos);
    EXPECT_NE(out.find("cell (1,1,2) fill=5 kind=0 shut=0 soil=0 film=1 gate=noground below=0 above=0"), std::string::npos);
}

// (#333): two identically built rigs hash equal before and after 30 CPU ticks, a second call is stable, and one
// changed cell changes the hash. Rig pattern as FluidCpuSlots / LodRig.
TEST(FluidStateHash, TwoIdenticalRigsHashEqualAChangedCellDiffersAndASecondCallIsStable) {
    auto run = [](bool tweak) {
        gCpuSlots = false; gCpuLod = false; cpuEvapTick = 0;
        auto site = std::make_unique<Site>();
        Site& s = *site;
        s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
        s.index = (int)sites.size();
        Brick* bs[3];
        for (int bi = 0; bi < 3; ++bi) {
            auto up = std::make_unique<Brick>(); up->bi = bi;
            ReclassRig::Classify(s, *up, PlaneGround(2.0f), false);
            if (bi == 0) for (int i = 0; i < B3; ++i) if (!(up->flags[i] & kSolid)) up->fill[i] = 255;
            bs[bi] = up.get(); s.bricks[Key(bi, 0, 0)] = std::move(up);
        }
        bs[0]->nbr[1] = bs[1]; bs[1]->nbr[0] = bs[0]; bs[1]->nbr[1] = bs[2]; bs[2]->nbr[0] = bs[1];
        for (int bi = 0; bi < 3; ++bi) { bs[bi]->ready = true; bs[bi]->active = true; }
        if (tweak) bs[1]->fill[Idx(3, 4, 8)] = 128;
        sites.push_back(std::move(site));
        const uint64_t h0 = Fluid::StateHash();
        for (int t = 0; t < 30; ++t) { for (int bi = 0; bi < 3; ++bi) bs[bi]->changed = false; CpuTick(3); }
        const uint64_t h1 = Fluid::StateHash();
        const uint64_t h2 = Fluid::StateHash();
        gCpuSlots = false; CpuSlotTableClear(); sites.pop_back();
        return std::array<uint64_t, 3>{ h0, h1, h2 };
    };
    const std::array<uint64_t, 3> a = run(false), b = run(false), c = run(true);
    EXPECT_EQ(a[0], b[0]) << "identical worlds hash equal";
    EXPECT_EQ(a[1], b[1]) << "and after 30 CPU ticks";
    EXPECT_NE(a[0], c[0]) << "one changed cell differs";
    EXPECT_EQ(a[1], a[2]) << "a second call is stable";
}

// (#4883): the cached StateHash equals a full walk over a dam run, the stale-cache check sees no clean brick whose cache
// disagrees, and a call after a quiet stretch hashes only the bricks something touched (a count, not a timing).
TEST(FluidStateHash, CachedEqualsFullWalkOverADamRunAndSleepingBricksAreNotRehashed) {
    gCpuSlots = false; gCpuLod = false; cpuEvapTick = 0; CpuSlotTableClear();
    Fluid::SetHashVerify(true);
    std::unique_ptr<Site> scene = BenchSceneDam(6);
    Site* sp = scene.get();
    sites.push_back(std::move(scene));
    const long long mismatch0 = Fluid::GetHashStats().mismatches;
    bool sawPartial = false;
    for (int t = 0; t < 80; ++t) {
        for (auto& kv : sp->bricks) kv.second->changed = false;
        cpuEvapTick = 0;
        CpuTick(3);
        if (t % 8 == 0) {
            const size_t total = sp->bricks.size();
            const uint64_t cached = Fluid::StateHash();
            const long long hashed = Fluid::GetHashStats().lastBricks;
            EXPECT_LE(hashed, (long long)total);
            if (hashed < (long long)total) sawPartial = true;
            EXPECT_EQ(cached, Fluid::StateHashFull()) << "tick " << t;
        }
    }
    const uint64_t h = Fluid::StateHash();
    EXPECT_EQ(Fluid::StateHash(), h); // nothing ran since the last call: no brick is dirty
    EXPECT_EQ(Fluid::GetHashStats().lastBricks, 0) << "a second call with no step in between hashes no brick";
    EXPECT_TRUE(sawPartial) << "some call found a brick it did not need to hash again (sleeping or unreached)";
    EXPECT_EQ(Fluid::GetHashStats().mismatches, mismatch0) << "no clean brick's cache disagreed with a re-walk";
    // A direct edit marks its brick: Pour-style writes set hashDirty, and the cache follows.
    Brick* any = sp->bricks.begin()->second.get();
    any->fill[5] = (uint8_t)(any->fill[5] ^ 1); any->hashDirty = true;
    EXPECT_NE(Fluid::StateHash(), h);
    EXPECT_EQ(Fluid::GetHashStats().lastBricks, 1);
    EXPECT_EQ(Fluid::GetHashStats().mismatches, mismatch0);
    CpuSlotTableClear(); sites.pop_back();
}

// (#4883): the cached value equals the full walk across the requested worker settings (RAYLIBGAME_CPU_THREADS 1, 4, 8). The
// worker count is capped at hardware_concurrency(), so a small machine runs fewer than 8 real threads; this proves the fold is
// sequential in key order and independent of the part count, not that 8 threads ran.
TEST(FluidStateHash, TheCachedValueEqualsTheFullWalkAcrossRequestedWorkerSettings) {
    gCpuSlots = false; gCpuLod = false; cpuEvapTick = 0; CpuSlotTableClear();
    std::unique_ptr<Site> scene = BenchSceneDam(6);
    Site* sp = scene.get();
    sites.push_back(std::move(scene));
    for (int t = 0; t < 40; ++t) { for (auto& kv : sp->bricks) kv.second->changed = false; cpuEvapTick = 0; CpuTick(3); }
    const char* savedEnv = getenv("RAYLIBGAME_CPU_THREADS"); const std::string saved = savedEnv ? savedEnv : "";
    uint64_t v[3];
    const int counts[3] = { 1, 4, 8 };
    for (int k = 0; k < 3; ++k) {
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_CPU_THREADS", std::to_string(counts[k]).c_str());
#else
        setenv("RAYLIBGAME_CPU_THREADS", std::to_string(counts[k]).c_str(), 1);
#endif
        for (auto& kv : sp->bricks) kv.second->hashDirty = true;
        v[k] = Fluid::StateHash();
    }
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_CPU_THREADS", saved.c_str()); // an empty value removes it
#else
    if (savedEnv) setenv("RAYLIBGAME_CPU_THREADS", saved.c_str(), 1); else unsetenv("RAYLIBGAME_CPU_THREADS");
#endif
    EXPECT_EQ(v[0], v[1]); EXPECT_EQ(v[0], v[2]);
    EXPECT_EQ(v[0], Fluid::StateHashFull());
    CpuSlotTableClear(); sites.pop_back();
}

// (#333): Capture -> 30 ticks -> Restore into an identically rebuilt rig -> 30 ticks reproduces the hash.
TEST(FluidSnapshot, RoundTripRestoresStateHash) {
    auto rig = [](Brick* out[3]) { // rig pattern as FluidStateHash
        gCpuSlots = false; gCpuLod = false; cpuEvapTick = 0;
        auto site = std::make_unique<Site>();
        Site& s = *site;
        s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
        s.index = (int)sites.size();
        for (int bi = 0; bi < 3; ++bi) {
            auto up = std::make_unique<Brick>(); up->bi = bi;
            ReclassRig::Classify(s, *up, PlaneGround(2.0f), false);
            if (bi == 0) for (int i = 0; i < B3; ++i) if (!(up->flags[i] & kSolid)) up->fill[i] = 255;
            out[bi] = up.get(); s.bricks[Key(bi, 0, 0)] = std::move(up);
        }
        Brick* bs[3] = { out[0], out[1], out[2] };
        bs[0]->nbr[1] = bs[1]; bs[1]->nbr[0] = bs[0]; bs[1]->nbr[1] = bs[2]; bs[2]->nbr[0] = bs[1];
        for (int bi = 0; bi < 3; ++bi) { bs[bi]->ready = true; bs[bi]->active = true; }
        sites.push_back(std::move(site));
    };
    auto tick30 = [](Brick* bs[3]) { // the rig clears changed on every brick before each tick
        for (int t = 0; t < 30; ++t) { for (int bi = 0; bi < 3; ++bi) bs[bi]->changed = false; CpuTick(3); }
    };
    Brick* a[3];
    rig(a);
    tick30(a);
    auto snap = Fluid::Capture(0); // the rig's Site body is 0
    tick30(a);
    const uint64_t hA = Fluid::StateHash();
    gCpuSlots = false; CpuSlotTableClear(); sites.pop_back();
    Brick* b[3];
    rig(b);
    tick30(b);
    Fluid::Restore(snap); // clears the slot table itself; b[] and the old site are gone with it
    Site& s = *sites.back(); // the restored site: the only one left
    for (int t = 0; t < 30; ++t) {
        for (auto& kv : s.bricks) kv.second->changed = false; // the restored bricks arrive changed = true (the default)
        CpuTick(3);
    }
    const uint64_t hB = Fluid::StateHash();
    gCpuSlots = false; CpuSlotTableClear(); sites.pop_back();
    EXPECT_EQ(hB, hA) << "Capture/Restore round trip reproduces the state hash";
}

// (#333 step 2) tests; rig as FluidSnapshot.
namespace {
struct StampRig {
    std::unique_ptr<Site> site; Brick* bs[3];
    StampRig() {
        gCpuSlots = false; gCpuLod = false; cpuEvapTick = 0;
        site = std::make_unique<Site>(); Site& s = *site;
        s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
        s.index = (int)sites.size();
        for (int bi = 0; bi < 3; ++bi) {
            auto up = std::make_unique<Brick>(); up->bi = bi;
            ReclassRig::Classify(s, *up, PlaneGround(2.0f), false);
            if (bi == 0) for (int i = 0; i < B3; ++i) if (!(up->flags[i] & kSolid)) up->fill[i] = 255;
            bs[bi] = up.get(); s.bricks[Key(bi, 0, 0)] = std::move(up);
        }
        bs[0]->nbr[1] = bs[1]; bs[1]->nbr[0] = bs[0]; bs[1]->nbr[1] = bs[2]; bs[2]->nbr[0] = bs[1];
        for (int bi = 0; bi < 3; ++bi) { bs[bi]->ready = true; bs[bi]->active = true; }
        sites.push_back(std::move(site));
    }
    ~StampRig() { gCpuSlots = false; CpuSlotTableClear(); sites.pop_back(); }
    void StepTick() { for (int bi = 0; bi < 3; ++bi) bs[bi]->changed = false; CpuTick(1); }
};
void StampReset() { gStampRingFill = 0; gStampLagging = false; gStampMismatch = 0; for (auto& e : gStampRing) e = { -1, 0 }; }
uint64_t HostHashAt40() { // host world after 40 ticks
    StampRig rig; gLockstepLast = 0;
    for (long long t = 1; t <= 40; ++t) { rig.StepTick(); gLockstepLast = t; }
    return Fluid::StateHash();
}
}

TEST(FluidStampClock, BehindClientStepToTickMatchesAnUninterruptedRun) {
    StampReset();
    const long long T = 80;
    uint64_t hStart = 0, hRun = 0;
    { StampRig rig; gLockstepLast = 0; hStart = Fluid::StateHash();
      for (long long t = 1; t <= T; ++t) { rig.StepTick(); gLockstepLast = t; }
      hRun = Fluid::StateHash(); }
    EXPECT_NE(hRun, hStart) << "the rig must move: not vacuous";
    StampReset();
    { StampRig rig; gLockstepLast = 0;
      Fluid::StepToTick(T); // within the 200 cap
      EXPECT_EQ(Fluid::LockstepTick(), T); EXPECT_FALSE(gStampLagging);
      EXPECT_EQ(Fluid::StateHash(), hRun); }
}

TEST(FluidStampClock, AheadClientComparesFromTheRingAndStaysEqual) {
    StampReset();
    const uint64_t hHost40 = HostHashAt40();
    { StampRig rig; gLockstepLast = 0; // client ahead: ring holds 40, 80
      Fluid::StepToTick(80);
      EXPECT_EQ(gStampRingFill, 2);
      EXPECT_EQ(Fluid::NoteStamp(40, hHost40), Fluid::StampResult::Equal);
      EXPECT_EQ(Fluid::MismatchCount(), 0);
      EXPECT_EQ(Fluid::LockstepTick(), 80); // a ring hit must not step
    }
}

TEST(FluidStampClock, OneCorruptCellGivesMismatchAndCountsOnce) {
    StampReset();
    const uint64_t hHost40 = HostHashAt40();
    { StampRig rig; gLockstepLast = 0;
      rig.bs[1]->flags[Idx(0, 0, 0)] |= kSolid; rig.bs[1]->fill[Idx(0, 0, 0)] = 200; // one cell desynced (solid, hashed)
      EXPECT_EQ(Fluid::NoteStamp(40, hHost40), Fluid::StampResult::Mismatch); // behind: step to 40 and compare
      EXPECT_EQ(Fluid::MismatchCount(), 1);
      EXPECT_EQ(Fluid::LockstepTick(), 40);
      EXPECT_NE(gStampRing[0].hash, hHost40); // must change the hash
    }
}

TEST(FluidStampClock, TickOlderThanTheRingWantsResync) {
    StampReset();
    { StampRig rig; gLockstepLast = 0;
      Fluid::StepToTick(200); // records 40..200
      Fluid::StepToTick(360); // ring keeps the last 8 of nine
      EXPECT_EQ(gStampRingFill, 8);
      EXPECT_EQ(gStampRing[0].tick, 80); // tick 40 pushed out
      EXPECT_FALSE(gStampLagging);
      EXPECT_EQ(Fluid::NoteStamp(40, 1), Fluid::StampResult::ResyncWant);
      EXPECT_EQ(Fluid::MismatchCount(), 0); // not a mismatch
    }
}

// (#747): the trim must leave the state hash equal.
TEST(FluidRingTrim, DryBrickAboveIsTrimmedAndTheStateHashIsUnchanged) {
    auto run = [](bool trim, std::array<uint64_t, 2>& hh, long long& p, long long& t) {
        gCpuSlots = false; gCpuLod = false; cpuEvapTick = 0;
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_FLUID_RING_TRIM", trim ? "1" : "0");
#else
        setenv("RAYLIBGAME_FLUID_RING_TRIM", trim ? "1" : "0", 1);
#endif
        auto site = std::make_unique<Site>();
        Site& s = *site;
        s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
        s.index = (int)sites.size();
        Brick* bs[2];
        for (int bi = 0; bi < 2; ++bi) { // stacked: bs[1] above bs[0]
            auto up = std::make_unique<Brick>(); up->bk = bi;
            bs[bi] = up.get(); s.bricks[Key(0, 0, bi)] = std::move(up);
        }
        for (int i = 0; i < B3; ++i) { bs[0]->fill[i] = 255; bs[0]->flags[i] = 0; }
        bs[1]->statSet = true; bs[1]->statKinds = 0; bs[1]->statSolid = 0; bs[1]->changed = false;
        bs[1]->active = false; // the ring candidate: pass 1 skips it, RunsBeside(*bs[1], 5) is false
        bs[0]->nbr[5] = bs[1]; bs[1]->nbr[4] = bs[0]; // 5 up, 4 down
        bs[0]->ready = true; bs[0]->active = true; bs[1]->ready = true;
        sites.push_back(std::move(site));
        const long long p0 = cpuRingPacked, t0 = cpuRingTrimmed;
        const uint64_t h0 = Fluid::StateHash();
        for (int t = 0; t < 30; ++t) { for (int bi = 0; bi < 2; ++bi) bs[bi]->changed = false; CpuTick(3); }
        const uint64_t h1 = Fluid::StateHash();
        hh = { h0, h1 }; p = cpuRingPacked - p0; t = cpuRingTrimmed - t0;
        gCpuSlots = false; CpuSlotTableClear(); sites.pop_back();
    };
    std::array<uint64_t, 2> off{}, on{};
    long long pOff = 0, tOff = 0, pOn = 0, tOn = 0;
    run(false, off, pOff, tOff);
    run(true, on, pOn, tOn);
#ifdef _WIN32
    _putenv("RAYLIBGAME_FLUID_RING_TRIM=");
#else
    unsetenv("RAYLIBGAME_FLUID_RING_TRIM");
#endif
    EXPECT_EQ(off[0], on[0]) << "hash equal with the trim on";
    EXPECT_EQ(off[1], on[1]) << "after 30 ticks";
    EXPECT_LE(pOn, pOff) << "ring packed on <= off";
    EXPECT_GT(tOn, 0) << "the dry brick above was trimmed";
}

TEST(FluidCpuAwakeSkip, MergedPass1HashesTheSameAndVisitsFewer) {
    uint64_t hash[2] = {}; long long v[2] = {}, s[2] = {}, t[2] = {}; // [0] off, [1] on
    for (int i = 0; i < 2; ++i) {
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_FLUID_AWAKE_SKIP", i ? "1" : "0");
#else
        setenv("RAYLIBGAME_FLUID_AWAKE_SKIP", i ? "1" : "0", 1);
#endif
        gCpuSlots = true; gCpuLod = false; gCpuFar = false; cpuEvapTick = 0; CpuSlotTableClear();
        LodRig rig; rig.Wet(0); rig.bs[1]->active = false; rig.bs[2]->active = false; // dam break, two sleepers
        cpuScanVisits = 0; cpuScanSleep = 0;
        rig.Run(20);
        hash[i] = Fluid::StateHash(); v[i] = cpuScanVisits; s[i] = cpuScanSleep; t[i] = rig.Total();
        gCpuSlots = false; CpuSlotTableClear(); // before the rig dtor pops sites
    }
#ifdef _WIN32
    _putenv("RAYLIBGAME_FLUID_AWAKE_SKIP=");
#else
    unsetenv("RAYLIBGAME_FLUID_AWAKE_SKIP");
#endif
    EXPECT_EQ(hash[0], hash[1]) << "state hash equal after 20 ticks";
    EXPECT_EQ(t[0], t[1]) << "the water is equal";
    EXPECT_GT(v[1], 0); EXPECT_LT(v[1], v[0]) << "one scan visits fewer than two";
    EXPECT_GT(s[0], 0); EXPECT_GT(s[1], 0) << "the sleepers are counted in both paths";
}

// (#747) census is read-only: the same 30-tick rig run with RAYLIBGAME_FLUID_CENSUS off and on hashes the same.
// 30 ticks stay under kCensusPrintEvery, so no census print fires.
TEST(FluidCensus, CensusLeavesStateHashUnchangedOnAShortRun) {
    auto run = [](bool census) -> uint64_t {
        gCpuSlots = false; gCpuLod = false; cpuEvapTick = 0;
        auto site = std::make_unique<Site>();
        Site& s = *site;
        s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
        s.index = (int)sites.size();
        Brick* bs[3];
        for (int bi = 0; bi < 3; ++bi) {
            auto up = std::make_unique<Brick>(); up->bi = bi;
            ReclassRig::Classify(s, *up, PlaneGround(2.0f), false);
            if (bi == 0) for (int i = 0; i < B3; ++i) if (!(up->flags[i] & kSolid)) up->fill[i] = 255;
            bs[bi] = up.get(); s.bricks[Key(bi, 0, 0)] = std::move(up);
        }
        bs[0]->nbr[1] = bs[1]; bs[1]->nbr[0] = bs[0]; bs[1]->nbr[1] = bs[2]; bs[2]->nbr[0] = bs[1];
        for (int bi = 0; bi < 3; ++bi) { bs[bi]->ready = true; bs[bi]->active = true; }
        gFluidCensus = census; gCensus.Reset();
        sites.push_back(std::move(site));
        for (int t = 0; t < 30; ++t) { for (int bi = 0; bi < 3; ++bi) bs[bi]->changed = false; CpuTick(3); }
        gFluidCensus = false;
        gCpuSlots = false; CpuSlotTableClear(); sites.pop_back();
        const uint64_t h = Fluid::StateHash();
        return h;
    };
    EXPECT_EQ(run(false), run(true)) << "the census leaves the StateHash unchanged";
}

// (#747 lane 202) the census adds the tick's scan counters: every brick the scan visits, every one passed over as asleep.
TEST(FluidCensus, ScanVisitsCountEveryBrickTheTickScans) {
    gCpuSlots = false; gCpuLod = false; gCpuFar = false; cpuEvapTick = 0;
    cpuScanVisits = 0; cpuScanSleep = 0;
    LodRig rig;
    for (int bi = 0; bi < 3; ++bi) rig.bs[bi]->active = false; // all asleep: the scan passes over every brick
    gFluidCensus = true; gCensus.Reset();
    rig.Run(10);
    EXPECT_EQ(gCensus.scanVisits, 30) << "three bricks scanned a tick, ten ticks";
    EXPECT_EQ(gCensus.scanSleep, 30) << "every one passed over as asleep";
    gFluidCensus = false; gCensus.Reset();
}

// (#4880) The persistent CPU tick walks the brick maps once and visits only the awake bricks in its second pass: with all
// asleep that is one touch per brick a tick (it was two); with one awake it is one per brick plus one. The scan counters keep
// counting as the two full walks did.
TEST(FluidCensus, PersistentTickWalksTheBrickMapOnce) {
    gCpuSlots = true; gCpuLod = false; gCpuFar = false; cpuEvapTick = 0; CpuSlotTableClear();
    LodRig rig;
    for (int bi = 0; bi < 3; ++bi) rig.bs[bi]->active = false;
    cpuScanVisits = 0; cpuScanSleep = 0; cpuBrickWalks = 0;
    rig.Run(10);
    EXPECT_EQ(cpuBrickWalks, 30) << "three asleep bricks, ten ticks: one touch each a tick";
    EXPECT_EQ(cpuScanVisits, 60) << "the visit counter still counts two walks";
    EXPECT_EQ(cpuScanSleep, 30);
    rig.bs[0]->active = true; rig.bs[0]->idle = 0;
    cpuBrickWalks = 0;
    rig.Run(1);
    EXPECT_EQ(cpuBrickWalks, 3 + 1) << "one awake brick: the map walk plus that brick";
    gCpuSlots = false; CpuSlotTableClear();
}

// (#747) stable-fill measure: a pool at rest records its hash every tick, so its streak counts up to the tick count.
TEST(FluidCensus, StableFillStreakCountsAPoolAtRest) {
    auto site = std::make_unique<Site>();
    Site& s = *site;
    s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
    s.index = (int)sites.size();
    Brick* bs[3];
    for (int bi = 0; bi < 3; ++bi) {
        auto up = std::make_unique<Brick>(); up->bi = bi;
        ReclassRig::Classify(s, *up, PlaneGround(2.0f), false);
        for (int i = 0; i < B3; ++i) if (!(up->flags[i] & kSolid)) up->fill[i] = 255; // wet: no dry cells to move
        bs[bi] = up.get(); s.bricks[Key(bi, 0, 0)] = std::move(up);
    }
    bs[0]->nbr[1] = bs[1]; bs[1]->nbr[0] = bs[0]; bs[1]->nbr[1] = bs[2]; bs[2]->nbr[0] = bs[1];
    for (int bi = 0; bi < 3; ++bi) { bs[bi]->ready = true; bs[bi]->active = true; }
    gCpuSlots = true; gCpuLod = false; gCpuFar = false; cpuEvapTick = 0;
    gFluidCensus = true; gCensus.Reset();
    sites.push_back(std::move(site));
    for (int t = 0; t < 45; ++t) {
        for (int bi = 0; bi < 3; ++bi) { bs[bi]->changed = false; bs[bi]->active = true; bs[bi]->idle = 0; }
        CpuTick(3);
    }
    EXPECT_EQ(gCensus.ticks, 45);
    for (int bi = 0; bi < 3; ++bi) EXPECT_EQ(bs[bi]->censusStreak, 44); // streak at t is t-1
    EXPECT_EQ(gCensus.stable40, 15); // ticks 41-45, 3 bricks
    EXPECT_EQ(gCensus.stable10, 105); // ticks 11-45
    EXPECT_EQ(gCensus.stable1, 132); // ticks 2-45
    EXPECT_EQ(gCensus.stable1Film, 0); // every wet cell is full, no film
    gFluidCensus = false;
    gCensus.Reset();
    gCpuSlots = false; CpuSlotTableClear(); sites.pop_back();
}

// (#747) role buckets: the rig of the streak test with only the west brick wet (a dam break), so cells do change fill.
TEST(FluidCensus, RoleBucketsCountCellsThatChangeFill) {
    auto site = std::make_unique<Site>();
    Site& s = *site;
    s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
    s.index = (int)sites.size();
    Brick* bs[3];
    for (int bi = 0; bi < 3; ++bi) {
        auto up = std::make_unique<Brick>(); up->bi = bi;
        ReclassRig::Classify(s, *up, PlaneGround(2.0f), false);
        for (int i = 0; i < B3; ++i) if (!(up->flags[i] & kSolid)) up->fill[i] = (bi == 0 ? 255 : 0); // dam break: only the west brick holds water, so its cells change
        bs[bi] = up.get(); s.bricks[Key(bi, 0, 0)] = std::move(up);
    }
    bs[0]->nbr[1] = bs[1]; bs[1]->nbr[0] = bs[0]; bs[1]->nbr[1] = bs[2]; bs[2]->nbr[0] = bs[1];
    for (int bi = 0; bi < 3; ++bi) { bs[bi]->ready = true; bs[bi]->active = true; }
    gCpuSlots = true; gCpuLod = false; gCpuFar = false; cpuEvapTick = 0;
    gFluidCensus = true; gCensus.Reset();
    sites.push_back(std::move(site));
    for (int t = 0; t < 45; ++t) {
        for (int bi = 0; bi < 3; ++bi) { bs[bi]->changed = false; bs[bi]->active = true; bs[bi]->idle = 0; }
        CpuTick(3);
    }
    EXPECT_EQ(gCensus.ticks, 45);
    EXPECT_GT(gCensus.roleChanged[kRoleFilling], 0);
    EXPECT_EQ(gCensus.ringN, 45);
    long long s1 = 0, s40 = 0; // the ring's sums over its 45 entries (45 < kCensusRing)
    for (int t = 0; t < 45; ++t) { s1 += gCensus.ringS1[t]; s40 += gCensus.ringS40[t]; }
    EXPECT_EQ(s1, gCensus.stable1);
    EXPECT_EQ(s40, gCensus.stable40);
    gFluidCensus = false;
    gCensus.Reset();
    gCpuSlots = false; CpuSlotTableClear(); sites.pop_back();
}

// (#747) A column under a lid is confined: a change at its top cell (nothing wet above it, but solid) is interior, not surface.
// One brick, every open cell from z = 10 up made solid (the lid) and the rest full; one cell under the lid is emptied by hand, so
// the water around it has to refill it. Without the lidded case that top cell counted as "surface".
TEST(FluidCensus, LiddedColumnChangesCountAsInteriorNotSurface) {
    auto site = std::make_unique<Site>();
    Site& s = *site;
    s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
    s.index = (int)sites.size();
    auto up = std::make_unique<Brick>(); up->bi = 0;
    ReclassRig::Classify(s, *up, PlaneGround(2.0f), false);
    for (int z = 0; z < B; ++z) for (int y = 0; y < B; ++y) for (int x = 0; x < B; ++x) {
        const int i = Idx(x, y, z);
        if (z >= 10) { up->flags[i] |= kSolid; up->fill[i] = 0; }
        else if (!(up->flags[i] & kSolid)) up->fill[i] = 255;
    }
    Brick* b = up.get(); s.bricks[Key(0, 0, 0)] = std::move(up);
    b->ready = true; b->active = true;
    const int hole = Idx(8, 8, 9);
    ASSERT_FALSE(b->flags[hole] & kSolid) << "the cell under the lid is open";
    gCpuSlots = true; gCpuLod = false; gCpuFar = false; cpuEvapTick = 0;
    gFluidCensus = true; gCensus.Reset();
    sites.push_back(std::move(site));
    auto tick = [&] { b->changed = false; b->active = true; b->idle = 0; CpuTick(3); };
    tick(); tick(); // the first tick has no previous fill to compare with
    b->fill[hole] = 100; b->cpuDirty = true; // a hand edit: the census sees it as a change on the next tick too
    for (int t = 0; t < 10; ++t) tick();
    const long long changed = gCensus.roleChanged[kRoleBed] + gCensus.roleChanged[kRoleInterior] + gCensus.roleChanged[kRoleSurface]
                            + gCensus.roleChanged[kRoleFilling] + gCensus.roleChanged[kRoleDraining];
    EXPECT_GT(changed, 0);
    EXPECT_GT(gCensus.roleChanged[kRoleInterior], 0);
    EXPECT_EQ(gCensus.roleChanged[kRoleSurface], 0) << "every wet cell here has a lid or water above it";
    gFluidCensus = false;
    gCensus.Reset();
    gCpuSlots = false; CpuSlotTableClear(); sites.pop_back();
}

// (#747) The census's previous fill lives in a side table, not in the Brick: 4 KiB a brick with the census off (the first cut
// kept it as a member). sizeof(Brick) on the 64-bit builds is its pre-#4165 size.
constexpr size_t kBrickBytesBeforeCensusPrev = 34832; // bytes: the Brick without the census member (64-bit); 34816 until #4907 dropped two GPU-only 8-byte fields, +24 for the film-dry summary (#4882) plus hashDirty and hashCache (#4883: 8 after padding)
TEST(FluidCensus, BrickCarriesNoCensusPrevFill) {
    if (sizeof(void*) != 8) GTEST_SKIP() << "the size is the 64-bit layout's";
    EXPECT_EQ(sizeof(Brick), (size_t)kBrickBytesBeforeCensusPrev);
}

// (#747) A change to a settled pool: the pool at rest reaches a streak of 10, one changed cell (upload) moves water and breaks it.
TEST(FluidCensus, PourOnAPoolBreaksItsStableStreak) {
    auto site = std::make_unique<Site>();
    Site& s = *site;
    s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
    s.index = (int)sites.size();
    Brick* bs[3];
    for (int bi = 0; bi < 3; ++bi) {
        auto up = std::make_unique<Brick>(); up->bi = bi;
        ReclassRig::Classify(s, *up, PlaneGround(2.0f), false);
        // Wet to the top, as the chunk-2 test: a pool with headroom keeps sloshing cell to cell for 80+ ticks on this rig
        // (volume held, fill changing every tick), so it never builds a streak; a brim-full one is at rest.
        for (int i = 0; i < B3; ++i) if (!(up->flags[i] & kSolid)) up->fill[i] = 255;
        bs[bi] = up.get(); s.bricks[Key(bi, 0, 0)] = std::move(up);
    }
    bs[0]->nbr[1] = bs[1]; bs[1]->nbr[0] = bs[0]; bs[1]->nbr[1] = bs[2]; bs[2]->nbr[0] = bs[1];
    for (int bi = 0; bi < 3; ++bi) { bs[bi]->ready = true; bs[bi]->active = true; }
    gCpuSlots = true; gCpuLod = false; gCpuFar = false; cpuEvapTick = 0;
    gFluidCensus = true; gCensus.Reset();
    sites.push_back(std::move(site));
    const auto tick = [&]() {
        for (int bi = 0; bi < 3; ++bi) { bs[bi]->changed = false; bs[bi]->active = true; bs[bi]->idle = 0; }
        CpuTick(3);
    };
    for (int t = 0; t < 12; ++t) tick();
    EXPECT_GE(bs[1]->censusStreak, 10) << "the pool at rest is stable";
    bs[1]->fill[Idx(8, 10, 8)] = 0; // one cell drawn off in the middle of the pool: the water around it has to move in
    bs[1]->upload = true;
    for (int t = 0; t < 3; ++t) tick();
    EXPECT_LT(bs[1]->censusStreak, 10) << "the pour moved the water: brick 1's streak broke";
    gFluidCensus = false;
    gCensus.Reset();
    gCpuSlots = false; CpuSlotTableClear(); sites.pop_back();
}

// (#3681) The film-evap switch drives only the fire substeps of the evap schedule, so two identical rigs still hash equal:
// the switch adds no clock, no per-cell timer and no order of its own.
TEST(FluidStateHash, FilmEvapTwoIdenticalRigsHashEqual) {
    auto run = []() {
        gCpuSlots = false; gCpuLod = false; cpuEvapTick = kEvapEvery - 1; // the fire substep lands within the first few CpuTick calls
        auto site = std::make_unique<Site>();
        Site& s = *site;
        s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
        s.index = (int)sites.size();
        Brick* bs[3];
        for (int bi = 0; bi < 3; ++bi) {
            auto up = std::make_unique<Brick>(); up->bi = bi;
            ReclassRig::Classify(s, *up, PlaneGround(2.0f), false);
            if (bi == 0) for (int i = 0; i < B3; ++i) if (!(up->flags[i] & kSolid)) up->fill[i] = 255;
            bs[bi] = up.get(); s.bricks[Key(bi, 0, 0)] = std::move(up);
        }
        // A few films below the evap depth (0 02f: filmEvapUnits 20 units at 0.25 m cells): the candidates the fire
        // substeps evaporate (#3681).
        for (int x = 0; x < 4; ++x) bs[2]->fill[Idx(x, 4, 3)] = 10;
        bs[0]->nbr[1] = bs[1]; bs[1]->nbr[0] = bs[0]; bs[1]->nbr[1] = bs[2]; bs[2]->nbr[0] = bs[1];
        for (int bi = 0; bi < 3; ++bi) { bs[bi]->ready = true; bs[bi]->active = true; }
        sites.push_back(std::move(site));
        const uint64_t h0 = Fluid::StateHash();
        for (int t = 0; t < 30; ++t) { for (int bi = 0; bi < 3; ++bi) bs[bi]->changed = false; CpuTick(3); }
        const uint64_t h1 = Fluid::StateHash();
        gCpuSlots = false; CpuSlotTableClear(); sites.pop_back();
        return std::array<uint64_t, 2>{ h0, h1 };
    };
    const std::array<uint64_t, 2> a = run(), b = run();
    EXPECT_EQ(a[0], b[0]) << "film evap keeps lockstep deterministic";
    EXPECT_EQ(a[1], b[1]) << "film evap keeps lockstep deterministic";
}

// (#747 cheap win 3) RAYLIBGAME_FLUID_FLAG_FIXUP defers the apply pass's flag and wet-mask writes to a per-slot flush.
// Within EACH tick path (the old per-tick one and the persistent slot table) the state hash after 30 ticks must not
// depend on the switch; the two paths are never compared to each other (they differ by design).
TEST(FluidStateHash, FlagFixupLeavesTheStateHashUnchangedOnBothPaths) {
    auto setSwitch = [](const char* v) {
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_FLUID_FLAG_FIXUP", v);
#else
        setenv("RAYLIBGAME_FLUID_FLAG_FIXUP", v, 1);
#endif
    };
    const char* prev = getenv("RAYLIBGAME_FLUID_FLAG_FIXUP");
    const std::string saved = prev ? prev : "0"; // the default is off
    auto run = [&](bool persistent, const char* sw) {
        setSwitch(sw);
        gCpuSlots = persistent; gCpuLod = false; cpuEvapTick = 0;
        auto site = std::make_unique<Site>();
        Site& s = *site;
        s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
        s.index = (int)sites.size();
        Brick* bs[3];
        for (int bi = 0; bi < 3; ++bi) {
            auto up = std::make_unique<Brick>(); up->bi = bi;
            ReclassRig::Classify(s, *up, PlaneGround(2.0f), false);
            if (bi == 0) for (int i = 0; i < B3; ++i) if (!(up->flags[i] & kSolid)) up->fill[i] = 255; // the lake
            bs[bi] = up.get(); s.bricks[Key(bi, 0, 0)] = std::move(up);
        }
        // The pour: a block of water above the floor of brick 1, so it falls and spreads into the neighbours.
        for (int z = 8; z < 12; ++z) for (int y = 8; y < 12; ++y) for (int x = 4; x < 8; ++x)
            if (!(bs[1]->flags[Idx(x, y, z)] & kSolid)) bs[1]->fill[Idx(x, y, z)] = 255;
        bs[0]->nbr[1] = bs[1]; bs[1]->nbr[0] = bs[0]; bs[1]->nbr[1] = bs[2]; bs[2]->nbr[0] = bs[1];
        for (int bi = 0; bi < 3; ++bi) { bs[bi]->ready = true; bs[bi]->active = true; }
        sites.push_back(std::move(site));
        for (int t = 0; t < 30; ++t) { for (int bi = 0; bi < 3; ++bi) bs[bi]->changed = false; CpuTick(3); }
        const uint64_t h = Fluid::StateHash();
        gCpuSlots = false; CpuSlotTableClear(); sites.pop_back();
        return h;
    };
    const uint64_t h0 = run(false, "0"), h0Start = run(false, "0");
    EXPECT_EQ(h0, h0Start) << "the rig is deterministic (else the off/on comparison means nothing)";
    EXPECT_EQ(run(false, "1"), h0) << "old tick path: the switch changed the state";
    const uint64_t p0 = run(true, "0");
    EXPECT_EQ(run(true, "1"), p0) << "persistent tick path: the switch changed the state";
    setSwitch(saved.c_str());
}

TEST(FluidLockstepFoci, SamePlayersInDifferentOrderPickTheSameFociAndHashEqual) {
    const std::vector<Fluid::Focus> pa = { { 7, DVec3(200.0, 0.0, 0.0) }, { 7, DVec3(150.0, 0.0, 0.0) } };
    const std::vector<Fluid::Focus> pb = { { 7, DVec3(150.0, 0.0, 0.0) }, { 7, DVec3(200.0, 0.0, 0.0) } };
    const std::vector<Fluid::Focus> sa = SortedFoci(QuantisedFoci(pa));
    const std::vector<Fluid::Focus> sb = SortedFoci(QuantisedFoci(pb));
    ASSERT_EQ(sa.size(), 2u);
    EXPECT_EQ(sb.size(), 2u);
    for (int i = 0; i < 2; ++i) {
        EXPECT_EQ(sa[i].body, sb[i].body);
        EXPECT_DOUBLE_EQ(sa[i].local.x, sb[i].local.x);
        EXPECT_DOUBLE_EQ(sa[i].local.y, sb[i].local.y);
        EXPECT_DOUBLE_EQ(sa[i].local.z, sb[i].local.z);
    }
    auto run = [&sa]() {
        std::array<uint64_t, 2> out;
        gCpuSlots = false; gCpuLod = false; gCpuFar = true; cpuEvapTick = 0;
        auto site = std::make_unique<Site>();
        Site& s = *site;
        s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
        s.index = (int)sites.size();
        s.body = 7;
        Brick* bs[3];
        for (int bi = 0; bi < 3; ++bi) {
            auto up = std::make_unique<Brick>(); up->bi = bi;
            ReclassRig::Classify(s, *up, PlaneGround(2.0f), false);
            if (bi == 0) for (int i = 0; i < B3; ++i) if (!(up->flags[i] & kSolid)) up->fill[i] = 255;
            bs[bi] = up.get(); s.bricks[Key(bi, 0, 0)] = std::move(up);
        }
        bs[0]->nbr[1] = bs[1]; bs[1]->nbr[0] = bs[0]; bs[1]->nbr[1] = bs[2]; bs[2]->nbr[0] = bs[1];
        for (int bi = 0; bi < 3; ++bi) { bs[bi]->ready = true; bs[bi]->active = true; }
        sites.push_back(std::move(site));
        gCpuFoci = sa;
        const uint64_t h0 = Fluid::StateHash();
        for (int t = 0; t < 30; ++t) { for (int bi = 0; bi < 3; ++bi) bs[bi]->changed = false; CpuTick(3); }
        const uint64_t h1 = Fluid::StateHash();
        gCpuFar = false; gCpuFoci.clear(); CpuSlotTableClear(); sites.pop_back();
        out[0] = h0; out[1] = h1;
        return out;
    };
    const std::array<uint64_t, 2> a = run(), b = run();
    EXPECT_EQ(a[0], b[0]);
    EXPECT_EQ(a[1], b[1]) << "far skip on: the focus order changed nothing";
}

// (#333 step 2b) Same two foci, opposite player order, far-skip on under lockstep: the far test reads the focus
// lattice, so the quantised + sorted set must hand every peer the same skip mask and the same state every tick.
TEST(FluidLockstepSharedSkips, TwoFociOrdersGiveTheSameSkipSetAndStateHashWithFarSkipOn) {
    const std::vector<Fluid::Focus> pa = { { 7, DVec3(200.0, 0.0, 0.0) }, { 7, DVec3(150.0, 0.0, 0.0) } };
    const std::vector<Fluid::Focus> pb = { { 7, DVec3(150.0, 0.0, 0.0) }, { 7, DVec3(200.0, 0.0, 0.0) } };
    struct Out { std::vector<uint64_t> hashes; std::vector<uint8_t> skips; long long far = 0, lod = 0; };
    auto run = [&](const std::vector<Fluid::Focus>& in) {
        Out out; const bool was = gLockstepSharedSkips;
        gLockstepSharedSkips = true; gCpuSlots = false; gCpuLod = false; gCpuFar = true;
        cpuEvapTick = 0; cpuFarSkipped = 0; cpuLodSkipped = 0;
        // RIG: the FluidLockstepFoci rig, both foci on body 7, the west brick full (a dam break).
        auto site = std::make_unique<Site>();
        Site& s = *site;
        s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
        s.index = (int)sites.size();
        s.body = 7;
        Brick* bs[3];
        for (int bi = 0; bi < 3; ++bi) {
            auto up = std::make_unique<Brick>(); up->bi = bi;
            ReclassRig::Classify(s, *up, PlaneGround(2.0f), false);
            if (bi == 0) for (int i = 0; i < B3; ++i) if (!(up->flags[i] & kSolid)) up->fill[i] = 255;
            bs[bi] = up.get(); s.bricks[Key(bi, 0, 0)] = std::move(up);
        }
        bs[0]->nbr[1] = bs[1]; bs[1]->nbr[0] = bs[0]; bs[1]->nbr[1] = bs[2]; bs[2]->nbr[0] = bs[1];
        for (int bi = 0; bi < 3; ++bi) { bs[bi]->ready = true; bs[bi]->active = true; }
        sites.push_back(std::move(site));
        gCpuFoci = SortedFoci(QuantisedFoci(in)); // Fluid::Update's lockstep pipeline
        out.hashes.push_back(Fluid::StateHash());
        for (int t = 0; t < 30; ++t) {
            for (int bi = 0; bi < 3; ++bi) bs[bi]->changed = false;
            CpuTick(3);
            uint8_t m = 0;
            for (int bi = 0; bi < 3; ++bi) if (bs[bi]->cpuFarSkip) m |= (uint8_t)(1u << bi);
            out.skips.push_back(m);
            out.hashes.push_back(Fluid::StateHash());
        }
        out.far = cpuFarSkipped; out.lod = cpuLodSkipped;
        gCpuFar = false; gCpuFoci.clear(); CpuSlotTableClear(); sites.pop_back();
        gLockstepSharedSkips = was;
        return out;
    };
    const Out a = run(pa), b = run(pb);
    EXPECT_EQ(a.skips, b.skips) << "identical skip set every tick";
    EXPECT_GT(a.far, 0) << "the far bricks were actually skipped";
    EXPECT_EQ(a.far, b.far); EXPECT_EQ(a.lod, b.lod);
    EXPECT_EQ(a.hashes, b.hashes) << "identical StateHash after 30 ticks, far-skip on";
}

TEST(FluidLockstepForces, LockstepPinsTheSteadyGateAndTheSafePathForcesTheSkipsOff) {
    EXPECT_FLOAT_EQ(SteadyNetFrom("0", true), 5.0f);  // lockstep: the env cannot change the gate
    EXPECT_FLOAT_EQ(SteadyNetFrom("0", false), 0.0f); // play: the env's value
    EXPECT_FLOAT_EQ(SteadyNetFrom(nullptr, false), 5.0f);
    EXPECT_FLOAT_EQ(SteadyNetFrom(nullptr, true), 5.0f);
    const bool was = gLockstepSharedSkips;
    gLockstepSharedSkips = false; gCpuLod = gCpuFar = true; LockstepForceSkips(true); // safe path: both off
    EXPECT_FALSE(gCpuLod); EXPECT_FALSE(gCpuFar);
    gLockstepSharedSkips = true; gCpuLod = gCpuFar = true; LockstepForceSkips(true); // shared path: env values stay
    EXPECT_TRUE(gCpuLod); EXPECT_TRUE(gCpuFar);
    gCpuLod = gCpuFar = true; LockstepForceSkips(false); // play keeps the env's values
    EXPECT_TRUE(gCpuLod); EXPECT_TRUE(gCpuFar);
    gCpuLod = gCpuFar = false; gLockstepSharedSkips = was;
}

// #5525: a scenario sets RAYLIBGAME_FLUID_LOCKSTEP after static initialisation, so nothing may read it before that. The death
// test's "threadsafe" style runs the statement in a fresh process, whatever earlier tests have cached.
TEST(FluidLockstepForcesDeathTest, LockstepSetAfterStartIsSeen) {
    ::testing::GTEST_FLAG(death_test_style) = "threadsafe";
    EXPECT_EXIT({
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_FLUID_LOCKSTEP", "1");
        _putenv_s("RAYLIBGAME_STEADY_NET", "0"); // lockstep must override it
#else
        setenv("RAYLIBGAME_FLUID_LOCKSTEP", "1", 1);
        setenv("RAYLIBGAME_STEADY_NET", "0", 1); // lockstep must override it
#endif
        std::_Exit(LockstepOn() && SteadyNet() == 5.0f ? 0 : 1);
    }, ::testing::ExitedWithCode(0), "");
}

TEST(FluidLockstepSharedSkips, QuantisedFociSnapsSubQuantumDriftToOneLatticePoint) {
    const auto a = QuantisedFoci({ { 7, DVec3(199.9, 0.0, -0.1) } });
    ASSERT_EQ(a.size(), 1u);
    EXPECT_DOUBLE_EQ(a[0].local.x, 200.0);
    EXPECT_DOUBLE_EQ(a[0].local.y, 0.0);
    EXPECT_DOUBLE_EQ(a[0].local.z, 0.0);
    const auto b = QuantisedFoci({ { 7, DVec3(200.1, 0.0, 0.1) } });
    ASSERT_EQ(b.size(), 1u);
    EXPECT_DOUBLE_EQ(b[0].local.x, 200.0);
    EXPECT_DOUBLE_EQ(b[0].local.y, 0.0);
    EXPECT_DOUBLE_EQ(b[0].local.z, 0.0);
}

TEST(FluidSimSwitchAudit, EveryEnvReadInBothFluidSimFilesIsInAList) {
    // (#333) Every env switch read in the three fluid sim files - src/engine/fluid.cpp,
    // src/engine/fluidkernel.cpp and src/engine/fluidkernel.h - must be in
    // Fluid_SimSwitches() (the allowlist of switches that change sim results, what the future
    // handshake will send) or in kNonSim below (draw-only, logging, diagnostics, or a perf-path
    // A/B whose identity is claimed in a comment or covered by a test). A new read fails here
    // until it is classified here and in docs/notes/fluid-sim-switches.md.
    static const char* kNonSim[] = {
        "FLUID_CPU_FULLFIRST", "RAYLIBGAME_BENCH_DAM_OUTLETS", "RAYLIBGAME_BENCH_FOCUS_OFFSET",
        "RAYLIBGAME_BENCH_SCENE", "RAYLIBGAME_CPU_SLOTS", "RAYLIBGAME_CPU_THREADS",
        "RAYLIBGAME_FILM_HOLD", "RAYLIBGAME_FLUID_APPLY_FAST", "RAYLIBGAME_FLUID_AWAKE_SKIP", "RAYLIBGAME_FLUID_CENSUS", "RAYLIBGAME_FLUID_DEBUG", "RAYLIBGAME_FLUID_DIAG",
        "RAYLIBGAME_FLUID_FALL_VEC", "RAYLIBGAME_FLUID_FLAG_FIXUP",
        "RAYLIBGAME_FLUID_GROUPS", "RAYLIBGAME_FLUID_HASHCHECK", "RAYLIBGAME_FLUID_ONEFANOUT", "RAYLIBGAME_FLUID_REALFLOW",
        "RAYLIBGAME_FLUID_RING_TRIM",
        "RAYLIBGAME_FLUID_TRACE", "RAYLIBGAME_FLUID_TRACE_BRICKS",
        "RAYLIBGAME_FLUID_TRACE_CELLS", "RAYLIBGAME_FLUID_TRACE_FILE", "RAYLIBGAME_FLUID_TRACE_STOP",
        "RAYLIBGAME_LOAD_PROFILE", "RAYLIBGAME_RIVERFLOW_LOG", "RAYLIBGAME_RIVERFLOW_WALL",
        "RAYLIBGAME_WATER_HF", "RAYLIBGAME_WATER_HF_BLEND", "RAYLIBGAME_WATER_HF_CHECK",
        "RAYLIBGAME_WATER_HF_DRAW", "RAYLIBGAME_WATER_HF_HANDOVER", "VOLDBG",
    };
    std::set<std::string> read, listed, allow;
    for (const char* path : { "src/engine/fluid.cpp", "src/engine/fluidkernel.cpp", "src/engine/fluidkernel.h" }) {
        std::ifstream in(path);
        ASSERT_TRUE(in) << "cannot open " << path << " (the tests run from the repo root)";
        const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        for (const char* pat : { "EnvFlag(\"", "EnvFlagOr(\"", "getenv(\"" }) {
            const size_t plen = strlen(pat);
            size_t at = 0;
            while ((at = text.find(pat, at)) != std::string::npos) {
                at += plen;
                const size_t end = text.find('"', at);
                if (end == std::string::npos) break;
                read.insert(text.substr(at, end - at));
                at = end + 1;
            }
        }
    }
    for (const FluidSimSwitch& sw : Fluid_SimSwitches()) { listed.insert(sw.name); allow.insert(sw.name); }
    for (const char* n : kNonSim) listed.insert(n);
    for (const std::string& n : read)
        EXPECT_TRUE(listed.count(n)) << n << " is read in the fluid sim files and is in no list (#333): classify it in kNonSim or Fluid_SimSwitches(), and add a docs row";
    for (const std::string& n : allow)
        EXPECT_TRUE(read.count(n)) << n << " is in Fluid_SimSwitches() but read nowhere in the three fluid sim files: stale entry";
}

TEST(FluidCpuSteady, ChannelFlowTurnsSteadyAndClears) {
    gCpuSlots = false; gCpuLod = false; cpuEvapTick = 0;
    auto site = std::make_unique<Site>();
    Site& s = *site;
    s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
    s.index = (int)sites.size();
    auto up = std::make_unique<Brick>(); up->bi = 0;
    Brick& b = *up;
    for (int i = 0; i < 256; ++i) b.flags[i] = kSolid; // z=0 floor
    for (int k = 1; k < B; ++k) for (int j = 0; j < B; ++j) {
        b.flags[Idx(0, j, k)] = kSolid; b.flags[Idx(B - 1, j, k)] = kSolid;
        b.flags[Idx(j, 0, k)] = kSolid; b.flags[Idx(j, B - 1, k)] = kSolid;
    }
    for (int z = 1; z <= 10; ++z) { int i = Idx(1, 8, z); b.flags[i] = kSource | kStatic; b.target[i] = b.fill[i] = 255; }
    for (int x = 2; x <= 13; ++x) {
        b.flags[Idx(x, 8, 1)] = kDug;
        b.flags[Idx(x, 7, 1)] = kSolid; b.flags[Idx(x, 7, 2)] = kSolid;
        b.flags[Idx(x, 9, 1)] = kSolid; b.flags[Idx(x, 9, 2)] = kSolid;
        b.flags[Idx(x, 8, 2)] = kSolid;
    }
    int si = Idx(14, 8, 1);
    b.flags[si] = kSource | kStatic | kSink; b.target[si] = b.fill[si] = 64;
    b.ready = true; b.active = true;
    Brick* bs = up.get();
    s.bricks[Key(0, 0, 0)] = std::move(up);
    sites.push_back(std::move(site));
    bool sawSteady = false;
    for (int t = 0; t < 800 && !sawSteady; ++t) { RunJob(); sawSteady = bs->steady; }
    EXPECT_TRUE(sawSteady) << "#674: never steady";
    for (int z = 1; z <= 10; ++z) { int i = Idx(1, 8, z); b.flags[i] = 0; b.fill[i] = b.target[i] = 0; }
    b.flags[si] = 0; b.fill[si] = b.target[si] = 0;
    bool steadyAgain = false;
    for (int t = 0; t < 800; ++t) { RunJob(); steadyAgain = steadyAgain || bs->steady; }
    EXPECT_FALSE(steadyAgain) << "steady after the pour stopped";
    gCpuSlots = false; CpuSlotTableClear(); sites.pop_back();
}

TEST(FluidCpuDam, SceneBuilds) {
    { // six outlets
        std::unique_ptr<Site> site = BenchSceneDam(6);
        Site& s = *site;
        EXPECT_EQ(s.bricks.size(), (size_t)630) << "14 x 5 x 9 bricks";
        EXPECT_EQ(BenchVolume(s), 210LL * 4096 * 255) << "reservoir fill units";
        EXPECT_TRUE(s.find(0, 0, 0)->flags[Idx(0, 0, 0)] & kSolid); // the floor
        EXPECT_TRUE(s.find(6, 0, 1)->flags[Idx(0, 0, 0)] & kSolid);
        EXPECT_TRUE(s.find(6, 0, 8)->flags[Idx(0, 0, 0)] & kSolid);
        Brick* hole = s.find(6, 2, 2);
        ASSERT_TRUE(hole);
        for (int z = 4; z <= 11; ++z)
            for (int x = 0; x < B; ++x)
                for (int y = 0; y < B; ++y) EXPECT_FALSE(hole->flags[Idx(x, y, z)] & kSolid) << "cell z " << z;
        EXPECT_EQ(hole->fill[Idx(0, 0, 4)], 0) << "the hole holds no water";
        EXPECT_TRUE(hole->flags[Idx(0, 0, 3)] & kSolid);
        EXPECT_TRUE(hole->flags[Idx(0, 0, 12)] & kSolid);
        Brick* wet = s.find(3, 2, 4);
        ASSERT_TRUE(wet);
        EXPECT_FALSE(wet->flags[Idx(7, 8, 0)] & kSolid); // reservoir water
        EXPECT_EQ(wet->fill[Idx(7, 8, 0)], 255);
        Brick* low = s.find(0, 0, 1);
        ASSERT_TRUE(low);
        EXPECT_EQ(low->nbr[5], s.find(0, 0, 2));
        EXPECT_EQ(low->nbr[1], s.find(1, 0, 1));
        EXPECT_EQ(s.find(6, 0, 3)->nbr[4], s.find(6, 0, 2));
    }
    { // two outlets
        std::unique_ptr<Site> site = BenchSceneDam(2);
        Site& s = *site;
        Brick* open = s.find(6, 4, 2); // outlet 0
        ASSERT_TRUE(open);
        for (int z = 4; z <= 11; ++z)
            for (int x = 0; x < B; ++x)
                for (int y = 0; y < B; ++y) EXPECT_FALSE(open->flags[Idx(x, y, z)] & kSolid) << "cell z " << z;
        Brick* open1 = s.find(6, 4, 3); // outlet 1, one row up
        ASSERT_TRUE(open1);
        for (int z = 4; z <= 11; ++z)
            EXPECT_FALSE(open1->flags[Idx(0, 0, z)] & kSolid) << "cell z " << z;
        Brick* next = s.find(6, 4, 4); // outlet 2, absent: solid in full
        ASSERT_TRUE(next);
        for (int z = 0; z < B; ++z)
            EXPECT_TRUE(next->flags[Idx(0, 0, z)] & kSolid) << "cell z " << z;
    }
}

// The kernel's accumulation is pinned by FluidKernel.CarryKeepsEveryUnit
// and FluidKernel.IsDeterministicWithCarry (both set Params::carry explicitly);
// this test pins the default-on ruling and the CPU host path copying each brick's
// carry between ticks.
TEST(FluidCarryCpu, DefaultOnAndCarryRoundTrippedPerBrick) {
    EXPECT_TRUE(FluidKernel::Params{}.carry) << "user ruling 2026-12-10 (#2762): FLUID_CARRY defaults on";
    EXPECT_TRUE(CarryOn()) << "the host's cached copy of the same switch (fluid.cpp:738)";
    gCpuSlots = false; gCpuLod = false; cpuEvapTick = 0;
    LodRig rig;
    for (int bi = 0; bi < 3; ++bi) rig.Wet(bi);
    rig.Run(10);
    for (int bi = 0; bi < 3; ++bi) {
        ASSERT_EQ(rig.bs[bi]->carry.size(), (size_t)B3 * 4) << "the old CpuTick path unpacks every ticked brick's carries (fluid.cpp:3118), 4 int16 a cell: B3 * 4 = 16384";
        for (int16_t v : rig.bs[bi]->carry) EXPECT_LT(std::abs((int)v), 16384) << "|carry| < 16384, as Grid::carry (fluidkernel.h:84-87)";
    }
    gCpuSlots = false; gCpuLod = false; CpuSlotTableClear();
}

namespace {
Brick FlatPond() { // 256 columns 6 cells deep (z = 0..5 fill 255): every surface at 5 * 255 + 255
    Brick b;
    for (int y = 0; y < B; ++y) for (int x = 0; x < B; ++x)
        for (int z = 0; z < 6; ++z) b.fill[Idx(x, y, z)] = 255;
    b.active = true; b.changed = true;
    b.statSet = true; b.statWet = 256 * 6; b.statVolume = 1.0f; b.statOther = 0.0f; b.checkVol = 1.0f;
    b.colFlow.assign(512, 0);
    return b;
}
} // namespace
TEST(FluidFlatSleep, FlatPondSleepsAfterTheStreak) {
    Brick b = FlatPond();
    EXPECT_FALSE(FlatSleepDue(b, 100)); EXPECT_EQ(b.flatSince, 100); // the streak starts at its first flat publish
    EXPECT_FALSE(FlatSleepDue(b, 100 + kFlatSleepSteps - 1)); // one step short
    EXPECT_TRUE(FlatSleepDue(b, 100 + kFlatSleepSteps)); // 120 sim steps flat: due
}
TEST(FluidFlatSleep, TiltOverTheToleranceBreaksFlatnessAndRestartsTheStreak) {
    Brick b = FlatPond();
    EXPECT_FALSE(FlatSleepDue(b, 100)); // streak running, flatSince = 100
    b.fill[Idx(0, 0, 6)] = 200; // that column's surface 200 units over the rest, over kFlatDiff (51 at 0.25 m)
    EXPECT_FALSE(FlatSleepDue(b, 100 + kFlatSleepSteps + 5)); // the streak was long enough, but the surface is not flat
    EXPECT_EQ(b.flatSince, -1); // and it reset
    b.fill[Idx(0, 0, 6)] = 0;
    EXPECT_FALSE(FlatSleepDue(b, 300)); EXPECT_EQ(b.flatSince, 300); // flat again: a fresh streak
}
TEST(FluidFlatSleep, StreamAndDrainKeepRunning) {
    Brick b = FlatPond(); b.flatSince = 0; // a streak long enough
    b.colFlow[2 * (3 + 16 * 4)] = 600; // 6 m/s east in column 3 + 16 * 4: 120x the SteadyNet() default of 5.0 cm/s (SteadyNetFrom)
    EXPECT_FALSE(FlatSleepDue(b, kFlatSleepSteps + 50)); // a stream keeps running (#3437)
    b.colFlow[2 * (3 + 16 * 4)] = 0;
    b.checkVol = 0.0f; // statVolume 1.0 m^3 against checkVol 0: a drain, over the 0.002 * side^2 tolerance (0.032 m^3 at 4 m)
    EXPECT_FALSE(FlatSleepDue(b, kFlatSleepSteps + 50)); // a drain keeps running (#680)
    Brick dry; // no wet cell: no surface
    EXPECT_FALSE(FlatSleepDue(dry, 10)); EXPECT_EQ(dry.flatSince, -1);
}
TEST(FluidFlatSleep, TouchRestartsTheStreak) {
    Brick b = FlatPond(); b.flatSince = 500; b.active = false; b.settled = true;
    Touch(&b); // an edit wakes it and restarts the streak
    EXPECT_TRUE(b.active); EXPECT_FALSE(b.settled); EXPECT_EQ(b.flatSince, -1); // woken, streak reset
    EXPECT_FALSE(FlatSleepDue(b, 501)); EXPECT_EQ(b.flatSince, 501); // a fresh streak starts at 501
}
TEST(FluidLockstepRiverCadence, CadenceCountsSimStepsNotWallSeconds) {
    // #4177: the cadence fires once per 20*kSubsteps sim steps, one jump or singles alike.
    const long long fires0 = riverCadenceFires;
    const long long steps0 = stepCount;
    const bool anchored0 = riverAnchored; const long long lastStep0 = riverLastStep;
    riverAnchored = false; riverLastStep = 0; // anchor state fresh, as at process start
    UpdateRiverFlow(); // first call: anchors, fires nothing
    ASSERT_EQ(riverCadenceFires, fires0);
    for (int i = 0; i < 20 * kSubsteps - 1; ++i) { ++stepCount; UpdateRiverFlow(); } // 59 steps: not yet due
    EXPECT_EQ(riverCadenceFires, fires0);
    ++stepCount; UpdateRiverFlow(); // the 60th step: due
    ASSERT_EQ(riverCadenceFires, fires0 + 1);
    stepCount += 250; UpdateRiverFlow(); // long gap: fires once, re-anchors, no burst
    EXPECT_EQ(riverCadenceFires, fires0 + 2);
    UpdateRiverFlow(); // 0 steps since the re-anchor: nothing
    EXPECT_EQ(riverCadenceFires, fires0 + 2);
    stepCount = steps0 - 5; UpdateRiverFlow(); // a load reset stepCount backwards: nothing, re-anchor
    EXPECT_EQ(riverCadenceFires, fires0 + 2);
    stepCount += 60; UpdateRiverFlow(); // the one-jump 60: fires once
    EXPECT_EQ(riverCadenceFires, fires0 + 3);
    stepCount = steps0; UpdateRiverFlow(); // backwards: re-anchor, no fire
    for (int i = 0; i < 60; ++i) { ++stepCount; UpdateRiverFlow(); } // the 60 singles: fire once
    EXPECT_EQ(riverCadenceFires, fires0 + 4);
    stepCount = steps0; riverCadenceFires = fires0; // restore the counters
    riverAnchored = anchored0; riverLastStep = lastStep0; // restore the anchor state
}

TEST(FluidReleaseFixedPoint, ReleaseAndSpringFieldsQuantiseAtTheBoundaries) {
    gCpuSlots = false; gCpuLod = false; cpuEvapTick = 0;
    auto site = std::make_unique<Site>();
    Site& s = *site;
    s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
    s.index = (int)sites.size();
    s.releases.push_back(Site::Release{});
    s.releases.back().natQm = 12345; s.releases.back().shareQ = 1280;
    s.springs.push_back(Site::Spring{});
    s.springs.back().scaleQ = 1280; s.springs.back().rel = 0;
    sites.push_back(std::move(site));
    EXPECT_NEAR(Fluid::ReleasedNaturalFlow(), 12.345f, 1e-3f);
    EXPECT_NEAR(Fluid::ReleaseInflowScale(), 1.25f, 1e-3f);
    Site& s2 = *sites.back();
    s2.springs.back().scaleQ = 0;
    EXPECT_FALSE(SpringWants(s2, s2.springs.back()));
    gCpuSlots = false; CpuSlotTableClear(); sites.pop_back();
}

TEST(FluidSpringPrecision, Q20SpringEmitsAsTheFloatPathDoes) {
    // #4178: the Q20 spring must emit the same fill as the float path, within 1 fill over 1000 steps.
    const float perStep = 0.1f * 255.0f / WaterField::CellVolume() / (20.0f * kSubsteps);
    const int32_t perStepQ = (int32_t)std::llround((double)perStep * 1048576.0);
    const float head = 0.6f / WaterField::CellSize();
    auto emitted = [&](int32_t scaleQ, float scale, bool fixedPath) {
        Site s;
        s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
        Brick* b = s.ensure(0, 0, 0); // cannot fail: in range, SiteBricks() 64
        b->ready = true; // all cells open (flags 0, shut 0): Cap 255
        Site::Spring sp{ 0, 0, 0, 0, perStepQ, head };
        sp.scaleQ = scaleQ; sp.rel = scaleQ == 1024 ? -1 : 0;
        float acc = 0.0f; // the float reference's state
        for (int step = 0; step < 1000; ++step) {
            if (fixedPath) { StepSpring(s, sp); continue; }
            acc = std::min(acc + perStep * scale, std::max(16.0f, perStep * 30.0f));
            if (acc < 8.0f) continue;
            WalkOutlet(s, sp,
                [&](Brick* bb, int i, int ck) {
                    const float surface = ck + Height(bb, i) / 255.0f;
                    int add = (int)std::min({ acc, (sp.head - surface) * 255.0f, (float)(Cap(bb, i) - bb->fill[i]) });
                    if (add <= 0) return SpringReach() == 0;
                    TakeKind(bb, i, (uint8_t)(sp.kind << kKindShift));
                    bb->fill[i] = (uint8_t)(bb->fill[i] + add);
                    acc -= (float)add;
                    Touch(bb);
                    return acc < 1.0f;
                },
                [&](int ci, int cj, int ck) { s.ensure(FloorDiv(ci, B), FloorDiv(cj, B), FloorDiv(ck, B)); });
        }
        long long sum = 0;
        for (int i = 0; i < B3; ++i) sum += b->fill[i];
        return sum;
    };
    long long unscaled = emitted(1024, 1.0f, true) - emitted(1024, 1.0f, false);
    EXPECT_TRUE(unscaled >= -1 && unscaled <= 1) << "unscaled spring, 1000 steps";
    long long scaled = emitted(1280, 1.25f, true) - emitted(1280, 1.25f, false);
    EXPECT_TRUE(scaled >= -1 && scaled <= 1) << "scaled spring, 1000 steps";
}

TEST(PlantedFault, FluidLedgerDoublesTakenUnderPlant) {
    const long long save = ledgerUnits[kLedgerTaken].load();
    ledgerUnits[kLedgerTaken].store(save + 100);
    const double u = (double)WaterField::CellVolume() / 255.0;
    EXPECT_DOUBLE_EQ(Fluid::GetLedger().taken, (double)(save + 100) * u);
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_PLANT", "fluid-ledger-doubles-taken");
#else
    ASSERT_EQ(setenv("RAYLIBGAME_PLANT", "fluid-ledger-doubles-taken", 1), 0);
#endif
    EXPECT_DOUBLE_EQ(Fluid::GetLedger().taken, 2.0 * (double)(save + 100) * u);
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_PLANT", "");
#else
    unsetenv("RAYLIBGAME_PLANT");
#endif
    EXPECT_DOUBLE_EQ(Fluid::GetLedger().taken, (double)(save + 100) * u);
    ledgerUnits[kLedgerTaken].store(save);
}

namespace {
double LoadMs(const char* text) { // #3549: wall-clock ms Fluid::Load takes on this input
    FILE* f = std::tmpfile();
    if (!f) return 1e9;
    fwrite(text, 1, strlen(text), f);
    rewind(f);
    const auto t0 = std::chrono::steady_clock::now();
    Fluid::Load(f, 0);
    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    fclose(f);
    return ms;
}
}
TEST(FluidSave, ADamagedSpringCountDoesNotStallTheLoad) { // #3549: count 1e8, no spring lines
    EXPECT_LT(LoadMs("water 1 cell 1.0\nsite 1 2 3 1 0 0 0 1 0 0 0\nsprings 100000000\n"), 2000.0)
        << "springs loop spun past the damaged count";
}
TEST(FluidSave, ADamagedReleaseCountDoesNotStallTheLoad) { // #3549: count 1e8, no release lines
    EXPECT_LT(LoadMs("water 1 cell 1.0\nsite 1 2 3 1 0 0 0 1 0 0 0\nsprings 0\nreleases 100000000\n"), 2000.0)
        << "releases loop spun past the damaged count";
}
// (#164) Periodic sources. One brick of open cells; returns the fill emitted so far after each tick (StepSpring as the job
// runs it, then the clock as Update advances it).
namespace {
struct PeriodicRig {
    PeriodicRig(int period, int on, int phase) {
        auto site = std::make_unique<Site>(); Site& s = *site;
        s.body = 999; s.origin = { 0, 0, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
        s.index = (int)sites.size();
        s.ensure(0, 0, 0)->ready = true;
        Site::Spring sp{ 8, 8, 0, 0, 40 << 20, 8.0f }; // 40 fill a step: under one cell a burst of these tests
        sp.period = period; sp.on = on; sp.phase = phase;
        PutSpring(s, sp);
        sites.push_back(std::move(site));
    }
    ~PeriodicRig() { gCpuSlots = false; CpuSlotTableClear(); sites.pop_back(); }
    static long long Total() {
        long long sum = 0;
        for (auto& kv : sites.back()->bricks) for (int i = 0; i < B3; ++i) sum += kv.second->fill[i];
        return sum;
    }
    static std::vector<long long> Run(int ticks) {
        std::vector<long long> out;
        for (int t = 0; t < ticks; ++t) {
            Site& s = *sites.back();
            for (Site::Spring& sp : s.springs) StepSpring(s, sp);
            AdvanceSourceClocks(s, 1);
            out.push_back(Total());
        }
        return out;
    }
};
}

TEST(FluidPeriodicSource, RunsOnlyInItsWindowAndRepeatsExactly) {
    std::vector<long long> a, b;
    { PeriodicRig rig(10, 3, 0); a = PeriodicRig::Run(30); }
    { PeriodicRig rig(10, 3, 0); b = PeriodicRig::Run(30); }
    EXPECT_EQ(a, b);
    long long prev = 0;
    for (int t = 0; t < 30; ++t) { EXPECT_EQ(a[t] > prev, t % 10 < 3) << "tick " << t; prev = a[t]; }
}

TEST(FluidPeriodicSource, ManyTicksAtOnceReachTheSamePhaseAsOneByOne) {
    PeriodicRig rig(10, 3, 7);
    Site& s = *sites.back();
    AdvanceSourceClocks(s, 25);
    EXPECT_EQ(s.springs[0].phase, 2);
    EXPECT_TRUE(SpringWants(s, s.springs[0]));
    AdvanceSourceClocks(s, 1);
    EXPECT_FALSE(SpringWants(s, s.springs[0])) << "a resting source must not keep the job running";
}

TEST(FluidPeriodicSource, RegisteringAgainKeepsThePlaceInTheCycle) {
    PeriodicRig rig(10, 3, 0);
    Site& s = *sites.back();
    AdvanceSourceClocks(s, 6);
    Site::Spring again = s.springs[0]; again.phase = 0;
    PutSpring(s, again);
    ASSERT_EQ(s.springs.size(), 1u);
    EXPECT_EQ(s.springs[0].phase, 6);
    again.period = 20; // a new schedule starts from its own offset
    PutSpring(s, again);
    EXPECT_EQ(s.springs[0].phase, 0);
}

TEST(FluidPeriodicSource, SaveAndLoadKeepTheSchedule) {
    FILE* f = std::tmpfile();
    ASSERT_NE(f, nullptr);
    std::vector<long long> straight;
    {
        PeriodicRig rig(10, 3, 0);
        PeriodicRig::Run(5);
        Site& s = *sites.back();
        s.springs.push_back(Site::Spring{ 0, 0, 0, 0, 1 << 20, 4.0f }); // a continuous one beside it: written as before
        Fluid::Save(f, 999);
        straight = { s.springs[0].phase };
    }
    rewind(f);
    const size_t before = sites.size();
    Fluid::Load(f, 999);
    fclose(f);
    ASSERT_EQ(sites.size(), before + 1);
    const std::vector<Site::Spring>& sp = sites.back()->springs;
    EXPECT_EQ(sp.size(), 2u);
    if (sp.size() == 2u) {
        EXPECT_EQ(sp[0].period, 10); EXPECT_EQ(sp[0].on, 3); EXPECT_EQ(sp[0].phase, (int)straight[0]);
        EXPECT_EQ(sp[1].period, 0);
    }
    gCpuSlots = false; CpuSlotTableClear(); sites.pop_back();
}

TEST(FluidPeriodicSource, ADamagedScheduleLoadsAsAContinuousSource) {
    FILE* f = std::tmpfile();
    ASSERT_NE(f, nullptr);
    char head[64];
    snprintf(head, sizeof head, "water 1 cell %.4f\n", WaterField::CellSize());
    const std::string text = std::string(head) + "site 1 2 3 1 0 0 0 1 0 0 0\nsprings 4\n"
        "1 2 3 0 0.5 1.0 r -1 p 0 5 9\n"   // out of range
        "4 4 4 0 0.5 1.0 r -1 p x 5 2\n"   // non-numeric
        "7 7 7 0 0.5 1.0 r -1 p 10 3\n"    // truncated
        "9 9 9 0 0.5 1.0 r -1 p 10 3 2\n" // the good one after them still reads
        "releases 1\n1 1 2.0 0 0 0 1 0 0\n";
    fwrite(text.data(), 1, text.size(), f);
    rewind(f);
    const size_t before = sites.size();
    Fluid::Load(f, 999);
    fclose(f);
    ASSERT_EQ(sites.size(), before + 1);
    const std::vector<Site::Spring>& sp = sites.back()->springs;
    EXPECT_EQ(sp.size(), 4u);
    if (sp.size() == 4u) {
        for (int i = 0; i < 3; ++i) EXPECT_EQ(sp[i].period, 0) << "spring " << i;
        EXPECT_EQ(sp[3].ci, 9); EXPECT_EQ(sp[3].period, 10); EXPECT_EQ(sp[3].phase, 2);
    }
    EXPECT_EQ(sites.back()->releases.size(), 1u) << "a damaged field must not desync the loader";
    sites.pop_back();
}

// (#3682) A take that the water in reach limits, or that asks for a part of a unit, returns what the kernel then removes.
TEST(Fluid, APartialTakeReturnsWhatTheKernelRemoves) {
    Planetoid body("take", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    const Vector3 origin{ 0, 20, 0 }, at{ 0.1f, 20.1f, 0.1f }; // inside cell (0, 0, 0)
    auto owned = std::make_unique<Site>();
    Site& s = *owned;
    s.body = body.id; s.origin = origin; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
    Brick* b = s.ensure(0, 0, 0);
    ASSERT_NE(b, nullptr);
    b->ready = true;
    sites.push_back(std::move(owned));
    refs[body.id] = BodyRef{};
    const long long ledgerSave = ledgerUnits[kLedgerTaken].load();
    const double unit = (double)WaterField::CellVolume() / 255.0;
    const auto check = [&](int fill, double askUnits, int want) {
        b->fill[0] = (uint8_t)fill;
        auto pub = std::make_shared<WaterField::Brick>();
        pub->fill[0] = (uint8_t)fill;
        auto map = std::make_shared<WaterField::SiteMap>();
        (*map)[WaterField::BrickKey(0, 0, 0)] = pub;
        WaterField::Site ws;
        ws.body = body.id; ws.origin = origin; ws.e = s.e; ws.n = s.n; ws.u = s.u;
        ws.lo = { -10, 10, -10 }; ws.hi = { 10, 30, 10 }; ws.bricks = map;
        auto snap = std::make_shared<WaterField::Snapshot>();
        snap->sites.push_back(ws);
        WaterField::Publish(std::move(snap), {});
        commands.clear(); pendingTakes.clear();
        const float got = Fluid::Take(body, at, (float)(askUnits * unit), 1.5f);
        ASSERT_EQ(commands.size(), 1u);
        const Command cmd = commands.back();
        commands.clear();
        ApplyCommand(cmd);
        EXPECT_EQ(fill - (int)b->fill[0], want) << "fill " << fill << ", asked " << askUnits;
        EXPECT_EQ((int)llround(got / unit), want) << "fill " << fill << ", asked " << askUnits;
    };
    for (int fill = 1; fill <= 255; ++fill) check(fill, 1000.0, fill); // the water in reach limits it
    check(255, 100.7, 100);
    commands.clear(); pendingTakes.clear(); takesApplied.clear();
    ledgerUnits[kLedgerTaken].store(ledgerSave);
    refs.erase(body.id);
    sites.pop_back();
    WaterField::Clear();
}

// (#6047) S0's water at its window's edge: whole packets go into the 1 x 1 m column, what finds no room is not placed, and
// back the old water goes in whole packets per column, at most the limit.
TEST(Fluid, ADeliveryPlacesAndReturnsWholePackets) {
    Planetoid body("deliver", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f);
    auto owned = std::make_unique<Site>();
    Site& s = *owned;
    s.body = body.id; s.origin = { 0, 20, 0 }; s.e = { 1, 0, 0 }; s.n = { 0, 0, 1 }; s.u = { 0, 1, 0 };
    Brick* b = s.ensure(0, 0, 0);
    ASSERT_NE(b, nullptr);
    b->ready = true;
    s.pending.clear(); // classified: a hand-over waits for that
    sites.push_back(std::move(owned));
    refs[body.id] = BodyRef{};
    const long long poured = ledgerUnits[kLedgerPoured].load(), taken = ledgerUnits[kLedgerTaken].load();
    commands.clear(); delivered.clear(); handedOver.clear();
    const Vector3 at{ 2.1f, 20.1f, 2.1f }; // inside cell (8, 0, 8)
    const auto run = [&] {
        ASSERT_EQ(commands.size(), 1u);
        const Command cmd = commands.back();
        commands.clear();
        ApplyCommand(cmd);
    };
    const auto held = [&] {
        long long n = 0;
        for (int i = 0; i < B3; ++i) n += b->fill[i];
        return n;
    };
    const auto ack = [&](uint64_t ticket) {
        const std::vector<Fluid::Delivery> d = Fluid::TakeDelivered();
        EXPECT_EQ(d.size(), 1u);
        if (d.size() != 1) return -1ll;
        EXPECT_EQ(d[0].ticket, ticket);
        return d[0].units;
    };
    Fluid::Deliver(body.id, 7, at, 1000 * 51, 51);
    run();
    EXPECT_EQ(ack(7), 1000 * 51);
    EXPECT_EQ(held(), 1000 * 51);
    // the column's 16 x 16 cells of this brick hold 65280 units
    Fluid::Deliver(body.id, 8, at, 2000 * 51, 51);
    run();
    EXPECT_EQ(ack(8), 280 * 51);
    EXPECT_EQ(held(), 65280);
    Fluid::HandOver(body.id, 1, [](Vector3) { return 3; }, 51, 100 * 51 + 7, 9);
    run();
    EXPECT_EQ(ack(9), 100 * 51);
    const std::vector<Fluid::Handed> back = Fluid::TakeHandedOver();
    ASSERT_EQ(back.size(), 1u);
    EXPECT_EQ(back[0].units, 100 * 51);
    EXPECT_EQ(held(), 65280 - 100 * 51);
    Fluid::Deliver(body.id, 10, at, 51, 51);
    Fluid::HandOver(body.id, 1, [](Vector3) { return 3; }, 51, 51, 11);
    const std::vector<Fluid::Delivery> off = Fluid::CancelDeliveries();
    ASSERT_EQ(off.size(), 2u);
    EXPECT_EQ(off[0].ticket, 10u);
    EXPECT_EQ(off[1].units, 0);
    EXPECT_TRUE(commands.empty());
    ledgerUnits[kLedgerPoured].store(poured);
    ledgerUnits[kLedgerTaken].store(taken);
    refs.erase(body.id);
    sites.pop_back();
}

// (#6079) Is S0 water doubled when a world is loaded again? A generated lake (2 columns, 2 m deep) with a
// dug channel (2 generated-dry columns) beside it, on the same ground in both sims. The old sim's kernel and S0 both run;
// the hand-over is s0world.cpp's HandOver, step for step. Truth: S0's water is the lake's 4 m^3 plus what was poured.
namespace {
struct HandoverSource : s0sites::ColumnSource {
    static bool Lake(int i, int j) { return i == 257 && (j == 257 || j == 258); }
    static bool Channel(int i, int j) { return i == 258 && (j == 257 || j == 258); }
    static bool Pit(int i, int j) { return i == 261 && (j == 257 || j == 258); } // dry ground the lake cannot reach
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const int x = cx * s0sites::kChunk + i, y = cy * s0sites::kChunk + j;
                s0sites::Column c;
                c.bedUm = Lake(x, y) || Channel(x, y) || Pit(x, y) ? 1000000 : 3500000;
                c.depthUm = Lake(x, y) ? 2000000 : 0;
                out[j * s0sites::kChunk + i] = c;
            }
    }
};
s0world::Maker HandoverMaker() {
    return [](const Planetoid&, const s0world::Anchor&) -> s0world::Job {
        return [](s0world::Region& r, std::string&) {
            r.source = std::make_shared<HandoverSource>();
            r.cfg.regionNx = r.cfg.regionNy = 512;
            r.cfg.layers = 16;
            r.cfg.window = 64;
            r.cfg.moveAt = 16;
            r.cfg.swapTicks = 0;
            r.floorRadius = 60000.0f;
            return true;
        };
    };
}
struct HandoverRig {
    static constexpr float kR = 60000.0f;
    Planetoid body{ "s0ho", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, kR };
    const Vector3 player{ 0, kR + 6.0f, 0 };
    Site* sp = nullptr;
    std::unique_ptr<s0world::World> w;
    HandoverRig() {
        Fluid::Reset();
        body.field = std::make_shared<PlanetField>(42u, kR, false);
        const s0world::Anchor a = s0world::AnchorAt({ 0, 1, 0 }, kR);
        auto site = std::make_unique<Site>();
        sp = site.get();
        sp->body = body.id; sp->origin = { 0, kR, 0 }; sp->e = a.east; sp->n = a.north; sp->u = a.up;
        const Vector3 e = a.east, n = a.north;
        FieldPtr ground = std::make_shared<ReclassField>([e, n](Vector3 p) {
            const float x = Vector3DotProduct(p, e), y = Vector3DotProduct(p, n);
            const bool inside = ((x > 1.0f && x < 3.0f) || (x > 5.0f && x < 6.0f)) && y > 1.0f && y < 3.0f;
            return (p.y - 60000.0f) - (inside ? 1.0f : 3.5f);
        });
        auto b = std::make_unique<Brick>();
        ReclassRig::Classify(*sp, *b, ground, false);
        for (int z = 4; z < 12; ++z) // the lake, 1 m to 3 m: x cells 4..7 (region column 257)
            for (int y = 4; y < 12; ++y)
                for (int x = 4; x < 8; ++x)
                    if (!(b->flags[Idx(x, y, z)] & kSolid)) b->fill[Idx(x, y, z)] = 255;
        b->ready = true; b->active = true;
        sp->bricks[Key(0, 0, 0)] = std::move(b);
        auto dry = std::make_unique<Brick>(); // the pit's, x 4 m to 8 m
        dry->bi = 1;
        ReclassRig::Classify(*sp, *dry, ground, false);
        dry->ready = true; dry->active = true;
        sp->bricks[Key(1, 0, 0)] = std::move(dry);
        sites.push_back(std::move(site));
        refs[body.id] = BodyRef{};
        refs[body.id].field = ground;
        w = std::make_unique<s0world::World>(HandoverMaker());
        w->Step(body, player, 0.0);
    }
    ~HandoverRig() { w.reset(); Fluid::Reset(); }
    static double M3(long long units) { return (double)units * WaterField::CellVolume() / 255.0; }
    long long S0Um() const { return w->site()->totalUm(); }
    double S0() const { return (double)S0Um() / (double)s0spot::kUmPerM3; }
    double S0Channel() const { return (double)(w->site()->waterUm(258, 257) + w->site()->waterUm(258, 258)) / (double)s0spot::kUmPerM3; }
    double Old(int x0, int x1) const { // the old sim's water in x cells [x0, x1), m^3
        long long t = 0;
        for (const auto& kv : sp->bricks)
            for (int i = 0; i < B3; ++i) {
                const int x = kv.second->bi * B + i % B;
                if (x >= x0 && x < x1) t += kv.second->fill[i];
            }
        return M3(t);
    }
    void Drain() { // the queued commands, as the next job applies them
        std::vector<Command> cmds;
        { std::lock_guard<std::mutex> c(cmdMx); cmds.swap(commands); }
        for (const Command& c : cmds) ApplyCommand(c);
    }
    void Pour(float east, float m3) { // into the old sim only
        ASSERT_GT(Fluid::Pour(body, Vector3Add({ 0, kR + 1.1f, 0 }, Vector3Add(Vector3Scale(sp->e, east), Vector3Scale(sp->n, 2.0f))), m3), 0.0f);
        Drain();
    }
    void HandOverNow() { // s0world.cpp HandOver
        const double unitM3 = (double)WaterField::CellVolume() / 255.0;
        uint64_t tag = 0;
        if (auto column = w->NewColumns(body, tag)) Fluid::HandOver(body.id, tag, std::move(column));
        Drain();
        for (const Fluid::Handed& h : Fluid::TakeHandedOver()) {
            const double um = h.units * unitM3 * (double)s0spot::kUmPerM3;
            const int64_t got = w->Receive(h.tag, h.column, um, h.body, h.at);
            EXPECT_NEAR((double)got, um, 2.0) << "all of it taken on";
        }
        w->Step(body, player, 0.025);
        w->Wait();
        EXPECT_TRUE(w->TakeRefused().empty());
    }
    void Play(int ticks) { // both sims, solo
        for (int t = 0; t < ticks; ++t) {
            RunJob();
            w->Step(body, player, 0.025);
            w->Wait();
        }
    }
    void SaveLoadSolo(const char* name) { // the .s0 file there and back into a new World; the old sim's state stays
        const std::string path = (std::filesystem::temp_directory_path() / name).string();
        s0world::Saved out, in;
        w->Save(out);
        ASSERT_TRUE(s0save::Save(path, out));
        ASSERT_EQ(s0save::Load(path, in), s0save::Result::Ok);
        std::filesystem::remove(path);
        w = std::make_unique<s0world::World>(HandoverMaker());
        w->Restore(std::move(in));
        w->Step(body, player, 0.0);
    }
    void Print(const char* at) const {
        std::printf("s0handover %-28s S0 %.3f m3 (channel %.3f) | old hidden: lake cells %.3f, channel cells %.3f\n", at, S0(), S0Channel(), Old(4, 8), Old(8, 12));
    }
};
} // namespace

// The other side of the rule (#6079): a column in the save is S0's, dry or not, so a hosted pour into it (the pit) is dropped.
TEST(S0Handover, AHostedPourIntoASavedDryColumnIsDropped) {
    HandoverRig r;
    r.HandOverNow();
    r.Print("start");
    EXPECT_NEAR(r.S0(), 4.0, 0.001);
    r.SaveLoadSolo("s0ho-a.s0");
    r.HandOverNow();
    EXPECT_NEAR(r.S0(), 4.0, 0.001) << "a load with nothing new in the old sim";
    const double before = r.Old(0, 32);
    r.Pour(5.5f, 1.0f); // the hosted session: only the old sim has it
    const double poured = r.Old(0, 32) - before;
    ASSERT_GT(poured, 0.5);
    r.SaveLoadSolo("s0ho-a.s0");
    r.HandOverNow();
    r.Print("hosted pour, solo again");
    EXPECT_NEAR(r.S0(), 4.0, 0.001);
    EXPECT_EQ(r.Old(0, 32), before) << "removed from the old sim too";
}

// New old water over a column S0 holds water in is dropped too (the channel has S0's water from its first tick).
TEST(S0Handover, OldWaterOverAColumnS0HoldsIsDropped) {
    HandoverRig r;
    r.HandOverNow();
    const long long truth = r.S0Um();
    ASSERT_GT(r.S0Channel(), 0.0);
    r.Pour(2.5f, 1.0f);
    ASSERT_GT(r.Old(8, 12), 0.5);
    r.SaveLoadSolo("s0ho-d.s0");
    r.HandOverNow();
    EXPECT_EQ(r.S0Um(), truth);
    EXPECT_EQ(r.Old(8, 12), 0.0);
}

// The old sim's hidden copy of the lake runs into the channel as S0's does; loads (and a window dropped and taken
// again) must not move the old one in on top.
TEST(S0Handover, ALoadDoesNotAddTheHiddenCopyAgain) {
    HandoverRig r;
    r.HandOverNow(); // the first cover, before the old water has run into the channel
    const long long truth = r.S0Um();
    EXPECT_NEAR(r.S0(), 4.0, 0.001);
    for (int n = 1; n <= 5; ++n) {
        r.Play(800);
        EXPECT_GT(r.Old(8, 12), 0.0) << "the old sim has its own copy in the channel, load " << n;
        r.SaveLoadSolo("s0ho-b.s0");
        r.HandOverNow();
        r.Print("after a load");
        EXPECT_EQ(r.S0Um(), truth) << "load " << n;
        EXPECT_EQ(r.Old(8, 12), 0.0) << "the copy is removed, load " << n;
        EXPECT_EQ(r.w->site()->massErrorUm(), 0);
    }
    r.Play(800);
    EXPECT_GT(r.Old(8, 12), 0.0);
    r.w->Step(r.body, { 20000.0f, HandoverRig::kR + 6.0f, 0 }, 0.0); // the window is dropped
    uint64_t tag = 0;
    EXPECT_FALSE(r.w->NewColumns(r.body, tag));
    r.w->Step(r.body, r.player, 0.0);
    r.HandOverNow();
    EXPECT_EQ(r.S0Um(), truth) << "covered again";
}

// (#6079) Lake and channel pumped dry in S0: the old sim's copy must not come back, by a re-cover or by a load.
TEST(S0Handover, APumpedDryChannelStaysDry) {
    HandoverRig r;
    r.HandOverNow();
    r.Play(800);
    const double copy = r.Old(8, 12);
    ASSERT_GT(copy, 0.0);
    r.w->ForSave([](uint64_t, s0sites::Site& s) {
        for (int j = 225; j < 288; ++j)
            for (int i = 225; i < 288; ++i)
                if (const int64_t um = s.waterUm(i, j); um > 0) s.takeUm(i, j, um);
    });
    r.w->Step(r.body, r.player, 0.0);
    ASSERT_EQ(r.S0Um(), 0);

    r.w->Step(r.body, { 20000.0f, HandoverRig::kR + 6.0f, 0 }, 0.0); // the window is dropped
    uint64_t tag = 0;
    EXPECT_FALSE(r.w->NewColumns(r.body, tag));
    r.w->Step(r.body, r.player, 0.0);
    r.HandOverNow();
    r.Print("pumped dry, covered again");
    EXPECT_EQ(r.S0Um(), 0) << "covered again";
    EXPECT_EQ(r.Old(8, 12), 0.0);

    r.Pour(2.5f, 1.0f); // back in the old sim only, then a load
    ASSERT_GT(r.Old(8, 12), 0.5);
    r.SaveLoadSolo("s0ho-e.s0");
    r.HandOverNow();
    r.Print("pumped dry, loaded");
    EXPECT_EQ(r.S0Um(), 0) << "loaded";
    EXPECT_EQ(r.Old(8, 12), 0.0);
}

// An S0 world's first start from old water, with water standing in the dug channel: it moves in once, loads add nothing.
TEST(S0Handover, TheFirstStartMovesOldWaterInOnce) {
    HandoverRig r;
    const double before = r.Old(0, 16);
    r.Pour(2.5f, 1.0f);
    const double poured = r.Old(0, 16) - before;
    ASSERT_GT(poured, 0.5);
    r.HandOverNow();
    r.Print("first start");
    EXPECT_NEAR(r.S0(), 4.0 + poured, 0.001);
    const long long truth = r.S0Um();
    for (int n = 1; n <= 5; ++n) {
        r.SaveLoadSolo("s0ho-c.s0");
        r.HandOverNow();
        EXPECT_EQ(r.S0Um(), truth) << "load " << n;
    }
}
#endif
