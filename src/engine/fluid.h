#ifndef FLUID_H
#define FLUID_H

// Flowing water (Plan 4): a sparse 3D cellular simulation, Terraria-style, with 0.25 m cells (WaterField::CellSize(); 1 m is the
// RAYLIBGAME_FLUID_CELL=1 opt-in) - the changing part of the one voxel water field (#360, waterfield.h).
// Water is CPU only, lockstep in multiplayer (decisions.md, 12-12); the GPU fluid sim is removed (#4907): there is no
// GPU twin to keep in step.
//
// Generated water (the sea, rivers, lakes, ponds: PlanetField::waterSourceAt) is computed on demand and never stored.
// The simulation starts where a terrain edit (or a bucket, a pump, a spring) opens space next to water, and keeps every
// cell it has touched afterwards: its bricks are the field's stored changes, the truth for their cells.
//
// Sites: each disturbed area gets a site, a grid in a tangent frame (east, north, up) anchored at the
// first disturbance; over a site's 512 m the planet curves by ~0.5 m, so "down" is the frame's -up.
// A site holds bricks of 16^3 cells allocated where water goes. A cell is solid (terrain density at
// its centre, edits included) or open, and open cells hold a fill of 0-255 (255 = a whole cell: WaterField::CellVolume() m^3).
//
// Generated water in a brick: the sea, rivers and large lakes are infinite - their open cells are sources topped up to
// their level every step, feeding only cells an edit opened. Ponds are finite: a brick takes a pond's water as ordinary
// cells when it is first classified, and pulls in the neighbours that hold more of it, so the pond joins whole and can
// drain away. There is no take-over: nothing generated is hidden, the chunks draw both as one surface.
//
// Step (3 substeps a tick, a tick every kTickSeconds = 25 ms (40 Hz) = 120 substeps a second, on a worker): bottom to top, water falls into the cell below, then what is left evens
// out with the four side neighbours (a fifth of the difference each; films under ~3 cm stay put). Twice
// a second a levelling pass makes each connected body of water communicate (U-bends, a flooded cave
// rising to its source's level), easing toward the level a little at a time. Bricks with no change
// for kSleepSteps substeps (120, ~1 s) sleep; edits, buckets and moving neighbours wake them.
//
// Drawing: each tick that changed cells publishes a WaterField snapshot; the chunk mesher draws every fluid surface
// from it and the generated water at every level of detail, and the chunks the changes touch redraw their water.

#include <raylib.h>
#include "dvec3.h"
#include <array>
#include <cstdint>
#include <functional>
#include <cstdio>
#include <memory>
#include <string>
#include <utility>
#include <vector>

class Scene;
class Planetoid;
class ChunkBatch;
struct RenderContext;

namespace Fluid {
    // A new world or a load: forget everything (waits for a running step).
    void Reset();
    // Main thread, once a frame: hands queued commands to the next step, starts a step job when one is
    // due and the last has finished, publishes the cells (waterfield.h: the chunks redraw their water).
    // localFocus: this machine's own player, as a far-skip focus (null: none, e.g. no body near); the sim holds no
    // player of its own (#4907). Lockstep ignores it: peers would differ.
    struct Focus { uint64_t body = 0; DVec3 local{}; }; // body: Planetoid::id (Site::body); local: body-local metres
    void Update(Scene& world, float dt, const Focus* localFocus);
    void SetFocusSource(std::function<std::vector<Focus>()> source);
    // Lockstep (RAYLIBGAME_FLUID_LOCKSTEP, scenarios) only: restart the tick grid at the current sim time, so ticks fall at fixed
    // offsets from this moment (#3427). The scenario harness calls it where a step starts: which frame that is depends on
    // wall-clock world work, and against the absolute grid a pour at the same step time landed on a different tick each run.
    void LockstepAnchor();
    // A terrain edit on a body (body-local centre, radius): wakes water there, refreshes solidity, and
    // starts a site if the edit opens space next to water. `adds`: the edit adds ground; into a river's water it
    // releases that reach (#361): the river there is simulated, fed upstream at its discharge and drained downstream,
    // so a dam backs the water up and it spills over.
    void OnTerrainEdit(Planetoid& body, Vector3 localCentre, float radius, bool adds = false);
    int ReleasedReaches(); // tests: river reaches released (#361)
    float ReleaseInflowScale(); // tests: the lowest flow share feeding a released reach's springs (1 natural, #656); -1: none
    float ReleasedNaturalFlow(); // tests: the released reaches' natural inflow (their springs' m^3/s summed, #1039: a weir's head)
    // (BindKindUniforms, the shader side of the kinds: fluid_render.h)
    bool DebugView();                 // #695: water coloured by speed, stripes along the current (RAYLIBGAME_FLUID_DEBUG=1)
    void SetDebugView(bool on);

    // Queries (main thread, from the last published step).
    bool Wet(const Planetoid& body, Vector3 local);                       // under moving water
    bool Simulated(const Planetoid& body, Vector3 local);                 // a simulated cell decides here (else the generated water)
    // Whether generated water claimed at this body-local point (just under its surface) is still there: no simulated
    // cell decides here, or one does and holds water (a drained pond is dry). Thread-safe (snapshot).
    bool GeneratedWaterValid(uint64_t body, Vector3 local);
    float SurfaceAbove(const Planetoid& body, Vector3 local, float reach); // height of the water surface over this point (m, < 0: none within reach)
    // Tests (#454): m^3 of water in published cells within `radius` of `local` whose bottom stands `above` m or more over it.
    float VolumeAbove(const Planetoid& body, Vector3 local, float radius, float above);
    bool StandingWaterNear(const Planetoid& body, Vector3 local, float range); // irrigation
    float WaterAt(const Planetoid& body, Vector3 local, float radius);    // m^3 of water (moving or static) within radius (cost ~ (radius / CellSize)^3: keep it small)
    // More than minVolume m^3 of water within radius (WaterAt's cube), answered by brick: for large-radius yes/no looks (#1736).
    bool AnyWaterNear(const Planetoid& body, Vector3 local, float radius, float minVolume = 0.0f);
    // Flow through the simulated water around a point (#392): body-local, its length in m^3/s - the volume crossing the
    // cells within `radius` per second divided by the sphere's diameter, so a sphere spanning a channel reads its
    // discharge. Smoothed over ~0.5 s. The first call starts watching the spot (zero until then); keep asking (a watch
    // nobody asks about for 3 s is dropped). Generated (unsimulated) river water: see RiverCurrent (world.h).
    Vector3 FlowAt(const Planetoid& body, Vector3 local, float radius);
    // Hydrostatic pressure in the water at a point (#393): Pa over the air's (rho g h, h = the head: the free surface of
    // the body of water the point is in, minus the point's height; a sealed body: its top). 0 out of water. Simulated
    // water from the published cells (through connected full cells to the surface: U-bends and flooded caves read their
    // feed level); generated water (sea, rivers, lakes, ponds) from its level.
    float PressureAt(const Planetoid& body, Vector3 local);
    // The factor on fluid gravity (9.81 m/s^2, tuned on Terra) for water on this body (#1942): its surface gravity over the
    // home planet's; exactly 1 on the home planet and in the sandbox. Main thread.
    float GravityScale(const Planetoid& body);

    // Fluid kinds (resources/data/fluids.txt; Plan 5): kind 0 is water, the rest by the table (crude oil,
    // later lava...). Every cell holds one kind; kinds don't mix (a fluid flows only into empty cells or
    // its own kind, so oil rests on water). Up to 8 kinds. Per kind: how readily it spreads sideways
    // (viscosity), the thinnest film that still spreads, its colour, opacity and glow, and what a bucket
    // scooping it yields.
    struct Rgba { unsigned char r = 0, g = 0, b = 0, a = 255; }; // a plain colour: the sim API carries no raylib Color (#4907)
    struct Kind {
        std::string id = "water", name = "Water";
        Rgba color = { 40, 90, 160, 255 };
        float opacity = 0.6f, glow = 0.0f;   // glow: emissive strength (lava)
        int viscosity = 5;                   // sideways flow per step = difference / viscosity (water 5)
        int minSpread = 10;                  // films thinner than this (/255 m) stay put
        std::string bucketItem;              // what a bucket scooping 1 m^3 yields ("" = the water bucket)
        int bucketCount = 0;
    };
    void LoadKinds(const char* path);       // at startup; water alone if missing
    int KindCount();
    const Kind& KindInfo(int kind);
    int KindByName(const std::string& id);   // -1 if unknown
    // A filled bucket item (#1469, user 2026-11-30: fluids are only held in a bucket, which has a state tied to its contents):
    // the kind it holds ("water_bucket" -> 0, a kind whose fluids.txt bucket item ends in "_bucket" -> that kind), -1 for any
    // other item. One bucket = 1 m^3.
    int BucketKind(const std::string& item);

    // Moving fluid by hand or machine (applied at the next step). Generated water counts too: taking from
    // the sea or a river is free (they are infinite); taking from a pond brings it into the simulation (finite).
    float Take(Planetoid& body, Vector3 local, float m3, float radius = 1.5f, int kind = 0); // returns what will be taken
    float Pour(Planetoid& body, Vector3 local, float m3, int kind = 0);                     // returns the m^3 queued (placed on the next step)
    float PourDropped();                                                                       // m^3 pours found no room for, in all (#766)
    // (#4176) S0 takes water over (s0world): at the next step, the plain water (kind 0) in cells that are no source or sink
    // and whose centre `column` gives a key >= 0 is removed, and handed back per key in TakeHandedOver (main thread). The
    // ledger counts it as taken. `column` runs on the step job: it owns all it reads.
    // (#6047) With `packet` > 0 each key gives whole packets of fill units only, at most `limit` units in all, and the
    // units removed are acked under `ticket` (TakeDelivered), 0 too.
    struct Handed { uint64_t body = 0, tag = 0; int column = 0; Vector3 at{}; long long units = 0; }; // at: one of the cells
    void HandOver(uint64_t body, uint64_t tag, std::function<int(Vector3 local)> column, int packet = 0, long long limit = 0,
                  uint64_t ticket = 0);
    std::vector<Handed> TakeHandedOver();
    // (#6047) Water S0 hands to the old sim at its window's edge: at the next step, `units` fill units go into the 1 x 1 m
    // column standing on `at` (body-local, on the ground), lowest open cells first, up to 6 m, never into a source or sink.
    // Whole packets only: what finds no room is not placed. TakeDelivered acks the units placed, under `ticket`. The ledger
    // counts them as poured.
    struct Delivery { uint64_t ticket = 0; long long units = 0; };
    void Deliver(uint64_t body, uint64_t ticket, Vector3 at, long long units, int packet);
    std::vector<Delivery> TakeDelivered();
    // For a save, after Save (which waits for the step): drops every Deliver and ticketed HandOver not applied yet and
    // returns their tickets with 0 units.
    std::vector<Delivery> CancelDeliveries();
    // The mass ledger (#1885): m^3 the CPU side added or removed since the start, by cause. Not in it: the kernels' own
    // changes (source cells held at their level, sinks, kernel evaporation; RAYLIBGAME_FLUID_NOEVAP=1 turns evaporation off).
    // displaced (#3394): ground added into wet cells pushed water into the cells beside and above; this is what found no room
    // within reach and was lost. Volume now = poured - taken - dried - displaced (+ sources and sinks).
    struct Ledger { double poured = 0.0, taken = 0.0, takenFree = 0.0, spring = 0.0, dried = 0.0, displaced = 0.0; };
    Ledger GetLedger();
    float FluidAt(const Planetoid& body, Vector3 local, float radius, int kind);          // m^3 of moving fluid of a kind within radius
    int KindAt(const Planetoid& body, Vector3 local, float radius);                      // the most plentiful non-water kind there, or -1

    // Sources (springs, seeps): add fluid at up to `rate` m^3/s while the fluid surface over the source
    // is below its head (`head` m above the source point). A basin fills to the head and the source
    // rests (equilibrium); where the rim is lower than the head the overflow runs off as a stream.
    // Saved with the site. A source within 2 cells of an existing one replaces it.
    void AddSource(Planetoid& body, Vector3 local, int kind, float rate, float head);
    // A periodic source (#164, geysers): a source that runs for the first onTicks of every periodTicks fluid ticks (one
    // tick = 25 ms of simulation, 40 = 1 s) and rests for the others; offsetTicks is where in the cycle it starts. The
    // schedule is a tick count kept in the source and saved with the site (no wall clock), so lockstep peers that register
    // it on the same tick agree. Registering it again within 2 cells with the same periodTicks keeps its place in the
    // cycle (safe to call every session); onTicks 0 switches it off. Ignored if periodTicks < 1, onTicks is outside
    // [0, periodTicks] or offsetTicks < 0.
    void AddPeriodicSource(Planetoid& body, Vector3 local, int kind, float rate, float head, int periodTicks, int onTicks, int offsetTicks = 0);
    int SourceCount();

    // Saves: per body, after the factory block.
    void Save(FILE* f, uint64_t bodyId);
    void Load(FILE* f, uint64_t bodyId);

    // (#333, lockstep step 1): deterministic hash of the CPU sim's water state, as Factory::StateHash: sites sorted by
    // (body, index), bricks sorted by key, FNV-1a 64 over cells and the per-brick state the CPU step reads. Hash only.
    uint64_t StateHash();
    // (#4883) StateHash caches each brick's hash until a write to a hashed field marks it dirty. StateHashFull walks every brick
    // (no cache; refreshes the stored per-brick values); HashStats: bricks hashed by the last cached call, in total, and clean bricks
    // whose cache disagreed with a re-walk (checked when SetHashVerify is on: unit tests, RAYLIBGAME_FLUID_HASHCHECK).
    uint64_t StateHashFull();
    struct HashStats { long long lastBricks, totalBricks, mismatches; };
    HashStats GetHashStats();
    void SetHashVerify(bool on);

    struct FluidSnapshot {
        struct FaceFlow { float x, y, z, w; }; struct LostCell { uint16_t cell; uint8_t units, kind; };
        struct Brick {
            int bi, bj, bk;
            std::array<uint8_t, 4096> fill, flags, target, shut, check;
            bool ready, keepFill, displace, basin, reach, active, settled;
            int idle, cpuFarAge; long long checkStep, flatSince; int sinkRelease, blockRelease, blocked;
            uint32_t cpuMask[4]; std::array<uint64_t, 64> soil;
            std::vector<LostCell> lost; std::vector<int16_t> carry; std::vector<int32_t> press; std::vector<FaceFlow> faces;
        };
        struct Spring { int ci, cj, ck, kind, rel; float perStep, head, acc, scale; int period, on, phase; };
        struct Release { int ci, cj, piece, upPiece, peakBlocked; float r, natQ, share; Vector3 centre, down; double sinkUnits; };
        struct Site { uint64_t body; int index; Vector3 origin, e, n, u; std::vector<Brick> bricks; std::vector<Spring> springs; std::vector<Release> releases; };
        uint64_t body; long long stepCount; std::vector<Site> sites; std::vector<std::pair<int, float>> riverCur, riverSet;
    };
    std::shared_ptr<const FluidSnapshot> Capture(uint64_t bodyId);
    void Restore(std::shared_ptr<const FluidSnapshot> snap);

    // (#333 lockstep step 2) The client-side stamp clock.
    enum class StampResult { Equal, Mismatch, ResyncWant };
    long long LockstepTick();            // the last lockstep tick the client simulated (-1 before the first)
    void StepToTick(long long target);   // back-to-back catch-up: one CpuTick(1) per tick, no dropped ticks;
                                         // at most 200 ticks per call; sets a lagging flag when not reached
    StampResult NoteStamp(long long tick, uint64_t hostHash); // exactly ONE comparison at exactly `tick`
    int MismatchCount();                 // NoteStamp calls that returned Mismatch so far

    struct Stats {
        int sites = 0, bricks = 0, activeBricks = 0, basinBricks = 0, settled = 0; // basinBricks: holding a pond's (finite) water
        double wetCells = 0.0, volume = 0.0;  // cells with water, m^3 (non-source)
        double otherVolume = 0.0;             // m^3 of other fluids (oil, ...)
        double stepMs = 0.0, maxStepMs = 0.0, meshMs = 0.0;
        int classified = 0; double classifyMs = 0.0; // (#3511) the last step job: bricks it classified, and the wall ms that took (inside stepMs)
        long long steps = 0;
        long long dbg[4] = {};     // tests: cell changes in the last tick by kind (down, side, source refill, levelling)
        long long dbgTotal[4] = {}; // the same since the start
        long long wakes[2] = {};    // settled bricks woken: by the GPU step (drift), by a CPU change (Touch: levelling, commands)
        long long pinnedFaces = 0;  // pond faces held as sources: their neighbour brick could not join the site (#384)
        long long filmFlips = 0;    // bricks whose thin films switched shown/hidden since the start (#660: a blink each)
        int steadyBricks = 0;             // awake in steady flow (#674: running, read back once a second)
        long long ticks = 0, flowReads = 0; // (#1407 diagnostics) 25 ms sim ticks run (a catch-up job counts each), flux readbacks for watches
    };
    Stats GetStats();
    void WaitIdle();            // tests: until no step job is running
    void SetSpeed(int steps);   // tests: steps per tick (1 = real time: a tick every 25 ms, 40 Hz)
    bool Asleep();              // every brick asleep and nothing queued
    int HeadAt(const Planetoid& body, Vector3 local); // tests (#1168, CPU mode): the stored pressure head of the cell there (-1: none)
    // Tests (#1168): m^3 of water in the simulation's own bricks (not the drawn snapshot) whose cell centres lie in a box:
    // centre, unit axes, half extents (m), body-local.
    double VolumeIn(const Planetoid& body, Vector3 centre, Vector3 ax, Vector3 ay, Vector3 az, Vector3 half);
    // Tests (#1168): m^3 the simulation's cells in the same kind of box can hold (open cells, less their ground share).
    double CapacityIn(const Planetoid& body, Vector3 centre, Vector3 ax, Vector3 ay, Vector3 az, Vector3 half);
    std::string DebugCell(const Planetoid& body, Vector3 local); // tests: "fill N flags SRTD"
    std::string DebugAwake();   // tests (#935): pending and awake bricks by state
    bool SteadyAt(const Planetoid& body, Vector3 local); // tests (#1131): the brick holding that point is in steady flow (#674)
    float DrawnCurrentAt(const Planetoid& body, Vector3 local); // tests (#3417): the solver's current drawn there, m/s; -1: none published
    // The water surface's tiles (#3450, RAYLIBGAME_WATER_HF=1; all 0 with it off): per-brick column records a later phase
    // draws from. The check* counts are filled only with RAYLIBGAME_WATER_HF_CHECK=1 in lockstep: every tick the tile buffer is
    // downloaded and compared with the C++ records ("GPU and C++ column records are equal").
    struct TileStats {
        int tiles = 0, capacity = 0;      // tiles held by bricks / the store's size (1024 growing to 4096)
        bool onGpu = false;               // the tile buffer exists (it needs compute)
        long long refused = 0;            // tile requests refused at 4096
        long long syncs = 0;              // ticks the store was synced
        long long uploadBytes = 0;        // bytes the CPU uploaded for it since the start (records, neighbour words, the flow pack's tile list)
        long long uploadedTiles = 0;      // tiles written by the CPU feeder (uploads)
        long long gpuTiles = 0;           // tiles written by the GPU's flow pack
        long long checks = 0;             // ticks compared
        long long checkedTiles = 0; // tiles compared
        long long checkedColumns = 0, checkedSimple = 0, checkedComplex = 0; // columns compared, by the C++ record's class
        long long mismatches = 0;         // columns whose tile record differs from the C++ record
        long long handFlips = 0;          // (#3453) columns whose hand-over bit changed (the height surface took or gave one back) since the start
    };
    TileStats GetTileStats();
    // The height surface drawn from the tiles (#3451, phase 2 of #3449; waterhf.cpp): on with RAYLIBGAME_WATER_HF=1 and
    // RAYLIBGAME_WATER_HF_DRAW=1 (both off by default).
    bool SurfaceDrawOn();
    // One tile to draw: its place in the tile buffer and its brick. The brick's +x, +y, +z are its site's east, north and
    // up: "up" is the direction from the body's centre at the SITE's origin, not at the brick (a site reaches 256 m).
    struct SurfaceTile {
        int tile = 0;
        uint64_t body = 0;
        DVec3 origin{};          // the brick's low corner, body-local (doubles: tens of km from the body's centre)
        Vector3 e{}, n{}, u{};   // the site's unit axes, body-local
    };
    // Main thread, for the draw: the tile buffer (a GL buffer of uint32, kTileWords a tile; 0: none) and the tiles that
    // hold a brick, as of the last tick's sync. `tiles` stays valid until the next Update or Reset; null with the switch off.
    struct SurfaceTiles { unsigned buffer = 0; int capacity = 0; const std::vector<SurfaceTile>* tiles = nullptr; };
    SurfaceTiles GetSurfaceTiles();
    // Phase 3 of #3449 (#3452; RAYLIBGAME_WATER_HF_BLEND=1 with the two switches above, default off): the height surface is
    // drawn blended from each tile's previous records to its current ones, over the time between two ticks (one tick, 25 ms,
    // behind the simulation). A tile written in tick `tick` blends by `alpha` (0: its previous records, 1: its current
    // ones); a tile not written in that tick draws its current ones. Without the switch alpha is 1 for every tile.
    bool SurfaceBlendOn();
    struct SurfaceBlendState { uint32_t tick = 0; float alpha = 1.0f; };
    SurfaceBlendState SurfaceBlend(); // main thread: the last synced tick and how far the clock is into the interval to the next
    // Phase 4 of #3449 (#3453; RAYLIBGAME_WATER_HF_HANDOVER=1 with the switches above, default off): the marched mesh's top surface over
    // the columns the height surface draws is not drawn first any more (a vertex flag, WaterField::Brick::hand), so the grid
    // and the nearer marched water (falls, complex columns) claim their pixels in order; the flagged triangles are drawn last,
    // only where nothing claimed the pixel (a column that stopped being simple, a tile out of range or capacity). Live: the
    // flags are in the meshes whenever the draw switches are on, so this needs no remesh. SetSurfaceHandOver is for tests
    // (-1: back to the environment's).
    bool SurfaceHandOverOn();
    void SetSurfaceHandOver(int on);
    constexpr int kTileWords = 1032, kTileCur = 512, kTileTick = 1024, kTileNbr = 1025; // the tile's layout (fluid.cpp, "The buffer")
    constexpr uint32_t kNoTile = 0xFFFFFFFFu;
    // CPU fluid timing bench (#3650; game.exe --bench-fluid-cpu [TICKS] [REPEATS] [BRICKS=36] / --bench-fluid-cpu-lake): a
    // deterministic 24 x 24 m basin (6 x 6 bricks of 4 m at 0.25 m cells), ground under row 0, water rows 1-12 (3 m)
    // at fill 255, built straight through the sim - no world, no window, no GPU. Dam break (lake = false): west 3
    // columns wet, east 3 dry; lake: every brick wet, undisturbed. CpuTick(3) timed with a steady clock around the
    // call, honouring RAYLIBGAME_CPU_SLOTS / RAYLIBGAME_CPU_LOD (reported back); mass exact per repeat.
    struct CpuBenchResult {
        std::vector<double> ms;                       // ms per tick, repeats concatenated in order
        double awakeMean = 0.0, lodSkippedMean = 0.0, farSkippedMean = 0.0; // awake / LOD- and far-skipped bricks per tick, mean (#3757)
        double volumeStart = 0.0, volumeEnd = 0.0;    // m^3: first repeat's start, last repeat's end
        bool massOk = false;                          // every repeat ended with its own start's water
        bool slots = false, lod = false;              // the two switches as the run saw them
    };
    CpuBenchResult RunCpuBench(bool lake, int ticks, int repeats, int bricks = 36);

    // (#747) The dam bench flag's arguments as the env values --bench-fluid-cpu-dam sets and RunCpuBench
    // reads. Pure, tested in fluid.cpp: each argument an argv string or nullptr; a non-digit string
    // falls back to the default; outletsEnv is the outlet count clamped to 1..6 as a string.
    struct DamBenchArgs {
        int ticks = 1200;
        int repeats = 3;
        std::string sceneEnv;
        std::string outletsEnv;
    };
    DamBenchArgs ParseDamBenchArgs(const char* ticksS, const char* repeatsS, const char* outletsS);

    // Steady-flow CPU bench (#747; game.exe --bench-fluid-cpu-canal / --bench-fluid-cpu-river [TICKS] [REPEATS] [STRUCTURES]).
    // steady = true: source/sink scene allows up to 5% mass drift (massOk).
    struct SteadyBenchResult {
        std::vector<double> ms;                    // ms per tick, repeats concatenated
        double awakeMean = 0.0;                    // awake bricks per tick, mean
        double volumeStart = 0.0, volumeEnd = 0.0; // m^3: first repeat's start, last repeat's end
        bool massOk = false;                       // every repeat ended with its own start's water
        long long unitsStart = 0, unitsEnd = 0;    // exact fill units: first repeat's start, last repeat's end (#4166)
        long long firstChangedTick = -1;           // 0-based tick where the total first moved (!steady only); -1 = never (#4166)
    };
    SteadyBenchResult RunSteadyBench(bool river, int ticks, int repeats, int structures = 0, bool steady = false);

    // Publish bench (#472, #3650; game.exe --bench-fluid-publish [BRICKS_PER_SIDE=24] [TICKS=300]): the step
    // job's publish section (RunJob's t1..t2 wall ms, Fluid::GetStats().meshMs) per timed tick, one changed
    // brick per tick. `big` is one site of bricksPerSide x bricksPerSide; `many` is 64 sites of 4 x 4.
    struct PublishBenchScene {
        std::vector<double> ms; // the publish section's wall ms, one per timed tick
        int bricks = 0;         // bricks in the scene
    };
    struct PublishBenchResult {
        PublishBenchScene big;  // one site of bricksPerSide x bricksPerSide
        PublishBenchScene many; // 64 sites of 4 x 4
    };
    PublishBenchResult RunPublishBench(int bricksPerSide, int ticks);
}

// The env switches that change fluid sim results (#333): the allowlist a future
// host/client handshake will send. Audit: docs/notes/fluid-sim-switches.md.
// value: the raw getenv text, or "" when unset (the read site's default applies).
struct FluidSimSwitch { std::string name; std::string value; };
std::vector<FluidSimSwitch> Fluid_SimSwitches();

// (#3564) Counters for the 1M-part edit-frame part-snap suspects: they only grow; the reader zeroes
// them (main thread).
struct FluidSnapStats { long snapCopies = 0, snapCopiedCells = 0, snapFullRebuilds = 0; };
FluidSnapStats& Fluid_SnapStats();

#endif
