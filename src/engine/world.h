#ifndef world_h
#define world_h

#include "scene.h"
#include "voxel.h"
#include "worldtypes.h"
#include "cubemarch.h"
#include "utils/logger.h"
#include "profiler.h"

#include <string>
#include <iostream>
#include <fstream>
#include <sstream>
#include <unordered_set>
#include <atomic>
#include <memory>
#include <cstdio>
#include <functional>
#include <vector>
#include <algorithm>

// What generateWorld() builds: the star system from bodiesPath (see bodies.h), plus a seed.
// seed == 0 means "pick a random seed"; lastSeed records what was actually used so an
// interesting world can be reproduced. Tweakable from the debug UI.
struct WorldGenSettings {
    unsigned int seed = 0;
    unsigned int lastSeed = 0;
    std::string bodiesPath = "resources/data/bodies.txt";
    SystemDef system;          // loaded from bodiesPath on first use (or from a save)
    bool systemLoaded = false;
    // Command-line overrides of the classic start-body-plus-ring layout, applied whenever
    // bodiesPath is (re)loaded. Negative / false = keep the file's value.
    int count = -1;            // total bodies: the first ring gets count minus the single bodies
    int size = -1;             // radius of the start body and the first ring's base size
    float systemRadius = -1.0f;// first ring's extent
    bool hasFirst = false;     // start body position
    Vector3 first = { 0, 0, 0 };
};
extern WorldGenSettings worldGen;
bool ReloadSystemDef();        // worldGen.bodiesPath -> worldGen.system (+ overrides); false on errors

struct LodSettings {
    float lodFactor = 2.5f; // split a node while the camera is closer than lodFactor * node size (in effect now)
    // Terrain detail (#297): detailFactor is the player's setting (menus: Low 2 / Medium 2.5 / High 3 / Ultra 4).
    // Moving faster than fastSpeed against the nearest body (flying) uses at most fastFactor until back under
    // slowSpeed: the finer selection cost ~4.5 ms of GPU streaming a frame at 60 m/s and is not seen at speed.
    float detailFactor = 2.5f;
    float fastFactor = 2.0f;
    float fastSpeed = 15.0f, slowSpeed = 10.0f; // m/s
    bool fast = false;      // using fastFactor now
    // Zoomed view (telescope): nodes inside the view cone refine as if zoom times closer. Set with
    // SetLodZoom, which re-selects LOD when the zoom or the aim changes.
    float zoom = 1.0f;
    Vector3 zoomDir = { 0, 0, 1 };  // render-space view direction
    float zoomHalfAngle = 0.0f;     // rad, to the screen corners
    // Preload ring (#294/#296): every node the LOD would pick from any camera point within preloadRadius (m) of the
    // player is built in spare streaming time and kept resident (not drawn); it re-centres as the player moves. 0: off.
    float preloadRadius = 300.0f;
    // Chunk cache (#295): built nodes nobody wants (not in view, not in the preload ring) stay until they hold more than cacheVertices
    // (per body) or more than cacheNodes nodes; then the least recently wanted go first.
    int cacheVertices = 8 << 20;   // ~580 MB of GPU memory (72 bytes a vertex with its indices)
    int cacheNodes = 40000;
    // (#1924) The cheap far-terrain shading (#1610 item 4: one texture fetch per material, no blend noise) from this
    // distance (m); 0: off. Set by the terrain detail preset; RAYLIBGAME_FAR_CHEAP overrides it (benches: default off).
    float farCheapFrom = 0.0f;
};
extern LodSettings lodSettings;
// #134 experiment: chunks the main pass leaves out (RAYLIBGAME_OCC_SKIP in benches; empty otherwise).
extern std::unordered_set<const Chunk*> gOcclusionSkip;
extern std::unordered_set<uint32_t> gOcclusionSkipPlots;
void SetLodZoom(Scene& world, float zoom, Vector3 dir, float halfAngle); // zoom 1: off

struct WorldStats {
    int queuedJobs = 0, runningJobs = 0, pendingUploads = 0, uploadsLastFrame = 0, workerThreads = 0;
    int chunks = 0;  // meshes drawn this frame
    int nodes = 0;   // LOD nodes alive (built, building or retained)
    int edits = 0;
    float avgBuildMs = 0.0f;            // worker time per chunk (sampling + meshing + normals)
    float avgSampleMs = 0.0f;           // of which sampling the density field
    float lastGenerationSeconds = 0.0f; // from generateWorld() until every chunk was uploaded
    // Streaming counters since start (#258): builds asked for, finished, skipped as stale before or during the
    // build, and results dropped on arrival (the node was freed or rebuilt meanwhile).
    long long requests = 0, built = 0, skippedStale = 0, droppedResults = 0;
    int preloadNodes = 0, preloadReady = 0; // the preload ring(s) around the camera (#294)
    int cachedNodes = 0;                    // built nodes kept only by the cache (#295)
    long long evicted = 0;                  // cache evictions since start
    long long lodFades = 0;                 // nodes cross-faded into their replacements since start (#243)
    int lodUncovered = 0;                   // (#1418) desired LOD nodes neither ready nor covered by a kept node: gaps on screen
    uint64_t statsSeq = 0;                  // (#5668) incremented once per worldUpdate stats pass, so a stale lodUncovered can be told from a post-(re)load one
    long lodSplitPhases = 0;                // (#5302) split-selection phase dispatches (0 with the switch off)
    int lodSweepPasses = 0;                 // (#5302) complete sliced free-sweep passes (walk + frees)
    long long waterBuilds = 0; double waterMs = 0.0; // water-only chunk redraws (#360) since start, their worker time
    long long waterFullBuilds = 0; long long waterCacheBytes = 0; // full builds asked for by water; chunk water caches now
};

struct TerrainHit {
    Planetoid* planetoid = nullptr;
    Vector3 point{};      // world space
    Vector3 local{};      // planetoid-local voxel space
    Vector3 normal{};     // world space
    float distance = 0.0f;
    VoxelMaterial material = VoxelMaterial::Rock;
};

void worldHandler(Scene& world);
// Interest centres (#318): body-local points, besides the camera and the local player, around which world services keep
// running - tree tiles (trunk collision, plant picking) and animals (spawning and simulation). A server sets one per
// connected player; tests set them by hand. body = Planetoid::id. who: the player's session (0: none, a test's centre),
// the key of their meteor-shower timer (#2716).
struct InterestCentre { uint64_t body = 0; Vector3 local{}; uint32_t who = 0; };
inline std::vector<InterestCentre> gInterestCentres;
// The simulation's frame time: GetFrameTime(), or a fixed step while recording (#375: --fixed-dt, implied by --record)
// so captures are reproducible. Gameplay code reads this; UI timing keeps the real clock.
inline float gFixedFrameTime = 0.0f;
inline float GameFrameTime() { return gFixedFrameTime > 0.0f ? gFixedFrameTime : GetFrameTime(); }
// The clock visual animation reads (wind, sway, flicker, weather flashes, water flow, clouds): the sum of the frame times
// (fixed steps while recording, #375, so two captures of the same scene match frame for frame). main.cpp advances it, and
// stops it while the single-player pause menu is open (#511: grass kept swaying behind the menu).
inline double gGameClock = 0.0;
inline double GameClock() { return gGameClock; }
// The simulation clock (#315): SimTime() / SimDt() / SimAlpha(), see simclock.h.
#include "simclock.h"
// Time of day (#275): the debug UI's time-scale multiplier (bodies spin and orbit this much faster) and a pending jump
// in seconds of world time, applied by the next advanceBodies (main.cpp), which carries riders along.
inline float gDebugTimeScale = 1.0f;
inline double gTimeSkipSeconds = 0.0;
// World seconds until the sun (scene.sunDirection) stands at elevDeg over a body-local point's horizon, rising (true) or
// setting, from the body's spin alone (within one rotation; -1 when the body doesn't spin or the sun never gets there).
// The sign of the spin and BodyRotationD's conventions are handled numerically: sampled over a day, then bisected.
bool SurfaceVelocity_SelfTest(); // (#872) omega x r against a surface point's motion, any orientation and spin: --test-surface-velocity
double SecondsToSunElevation(const Planetoid& body, Vector3 localPoint, Vector3 sunDir, float elevDeg, bool rising);
// The same for the camera's spot on the body it is nearest (debug UI: dawn / noon / dusk); -1 when there is none.
double SecondsToSunElevationAtCamera(const Scene& world, float elevDeg, bool rising);
// One hour of the nearest body's day (its rotation period / 24), in world seconds; 0 when it doesn't spin.
double BodyHourSeconds(const Scene& world);
double BodyDaySeconds(const Scene& world);                 // the nearest body's rotation period (0: no spin)
float SunElevationAtCamera(const Scene& world);            // degrees over the horizon at the camera's spot on that body
void generateWorld(Scene& world);      // creates planetoids; chunks stream in via worldUpdate()
// Long steps of world generation (the erosion bake, #362) run on a thread; meanwhile this is called on the main thread
// (~60 times a second) with the progress 0..1 and what is happening, so the game can draw a loading screen and keep
// the window responsive. Unset (tests): generation just waits.
extern std::function<void(float progress, const char* what)> gWorldGenWait;
void regenerateWorld(Scene& world);
// A hash of what every machine regenerates from the seed (#316): the seed, each generated body's id, kind and size, and its
// CPU density field sampled at fixed points (no edits). Client and server compare it at join to catch mismatched builds.
uint64_t WorldFingerprint(const Scene& world);
// Takes the fingerprint's density samples on a worker and keeps them per field, so a join's WorldFingerprint is a hash of
// kept numbers (#2735: the planet's 294 samples took 28-46 s on a server and held the main thread through the join).
void WorldFingerprint_Warm(const Scene& world);
// (#2824) A server that will warm up says so before it listens; until those samples are in, a join is told to retry
// (WorldFingerprint would hold the main thread for them).
void WorldFingerprint_ExpectWarm();
bool WorldFingerprint_Ready();
void WorldFingerprint_FinishWarm(); // waits for the warm-up worker; main calls it before exit() runs the statics' destructors
// Drops the whole world (jobs, machines, water, rings, bodies and their GPU meshes): quitting to the main menu (#270).
void unloadWorld(Scene& world);
void BeginWorldStreaming();            // for games that add bodies themselves: WorldIdle() waits for them
void loadWorld(Scene& world);          // extra objects from assets/scenes/world

// Per frame: requests chunks for new planetoids and uploads finished meshes (time-boxed).
// advanceTime = false while paused: streaming/uploads continue but bodies stop spinning.
void advanceBodies(Scene& world, float dt);  // spin and orbit bodies; call BEFORE updating anything that rides them
double WorldTime();                          // seconds of simulated time (advances only while playing; saved)
void PlaceBodyOnOrbit(Planetoid& p);             // position (and velocity) on its analytic orbit now
bool CaptureAnchor(Planetoid& p);                // (#1279) a captured rock onto a circular orbit about its parent; false if it cannot
// Region files of a body's deltas (id = body index, or a ring rock's id): save the changed regions, load all.
int SaveRegionsFor(const TerrainDeltas& edits, std::unordered_set<TerrainDeltas::Key>& dirty, bool& allDirty, std::string& savedTo, int body, const std::string& dir);
std::shared_ptr<const TerrainDeltas> LoadRegionsFor(int body, const std::string& dir, size_t strokes);
class RingSystem;
std::vector<std::unique_ptr<RingSystem>>& Rings();
void SetWorldTime(double t);
// #339: a client follows the server's world clock (spin, orbits, the sun and weather all derive from it): give it the
// server's world time now (the time it sent plus half the round trip). Under 2 s off it is slewed in at 10% of the frame
// time; more is taken at once. Lag = the last estimate of server minus ours; Pending = what is still to slew.
void WorldTime_Follow(double serverNow);
double WorldTime_Lag();
double WorldTime_Pending();
void worldUpdate(Scene& world, float uploadBudgetMs = 3.0f); // LOD, streaming, uploads
// (#545) The last frame's busy time (ms): from the frame's start to just before EndDrawing, without the frame-rate cap's or vsync's
// wait; the main loop sets it (0: not measured, GetFrameTime is used). The streaming budget reads it.
inline float gFrameBusyMs = 0.0f;
// (#545) The frame time the frame-rate cap or vsync holds frames to (ms; 0: uncapped). Set beside SetTargetFPS.
inline float gTargetFrameMs = 0.0f;
inline void SetFrameTarget(int fps, int vsyncHz = 0) { const int hz = fps > 0 ? fps : vsyncHz; gTargetFrameMs = hz > 0 ? 1000.0f / (float)hz : 0.0f; }
bool WorldIdle();                      // no queued/running jobs and nothing left to upload
struct WorldIdleWait { int generationActive = 0; int foregroundBuilds = 0; bool foregroundJobsBusy = false; int foregroundResults = 0; int foregroundPendingUploads = 0; };
WorldIdleWait WorldIdleWaitInfo();     // read-only snapshot of what WorldIdle() waits on
int WorldLodPending(Scene& world);     // read-only: foreground (non-background) nodes not ready yet
std::string WorldIdlePendingText(const WorldIdleWait& w, int lodPending); // comma-joined pending terms, "" when nothing is pending
void World_ClearStreamingQueues();     // #387: drop queued GPU blocks, results and pending uploads (unloadWorld calls it)
inline bool gJobLog = false;           // --perf-log: the job queue and mix every second (#387)
// Spawn preload (#294): from now until the ring around the camera is built, ring builds run at full rate (no
// spare-time gate). SpawnPreloadPending is true until then; progress 0..1.
void BeginSpawnPreload();
bool SpawnPreloadPending(float* progress = nullptr);
const WorldStats& GetWorldStats();
bool World_NearReadyWithin(const Planetoid& p, Vector3 camLocal, float radius, int& ready, int& total);
inline bool LoadNearReady(int nearReady, int nearTotal, int lodUncovered, bool lodFresh) { return lodFresh && nearTotal > 0 && nearReady == nearTotal && lodUncovered == 0; }
inline constexpr float kLoadNearTreeRange = 300.0f;
inline bool LoadNearComplete(int nearReady, int nearTotal, int lodUncovered, bool lodFresh, bool waterIdle, bool buildingsIdle, bool treesReady) { return LoadNearReady(nearReady, nearTotal, lodUncovered, lodFresh) && waterIdle && buildingsIdle && treesReady; }
// (#2723) One node's trip through the build pipeline, for streaming-latency tests. World_TraceNode starts a trace (times
// in s since that call; -1: not reached yet). holdFrames: frames the upload back-pressure held new GPU batches meanwhile.
struct NodeTrace {
    double request = -1.0, prep = -1.0, gpuQueued = -1.0, gpuDone = -1.0, meshed = -1.0, uploaded = -1.0;
    float priority = 0.0f;
    int requests = 0, holdFrames = 0, gpuQueuePeak = 0, uploadBacklogPeak = 0;
    bool cpuPath = false;
};
void World_TraceNode(uint64_t body, const NodeKey& key);
NodeTrace World_NodeTrace();

bool RaycastTerrain(Scene& world, Ray ray, float maxDistance, TerrainHit& hit);
// The cause is only recorded in the body's edit log (#3343, terrainjournal.h); it changes nothing else.
void ApplyTerrainEdit(Planetoid& planetoid, const TerrainEdit& edit, EditCause cause = EditCause::Unknown); // local-space brush
void ApplyTerrainEdits(Planetoid& planetoid, const TerrainEdit* edits, size_t count, EditCause cause = EditCause::Unknown); // many strokes, one snapshot
// Last revision in a body's edit log (0: none yet).
uint64_t World_EditRevision(const Planetoid& planetoid);
// (#6170) Existing nodes the most recent AfterTerrainEdits call requested a rebuild of (0 before any edit). Measurement only.
size_t World_LastEditTouchedNodes();
// (#6170 step 0) Arrival watch on the most recent edit's requested nodes; arrival = drained result of version >= requested, or freed. Stats: steady_clock ms, worldUpdate frames.
struct EditArrivalStats { double firstMs = -1.0, lastMs = -1.0; long firstFrame = -1, lastFrame = -1; size_t arrived = 0, members = 0; bool complete = false; };
void World_WatchLastEdit();
EditArrivalStats World_EditArrivalStats();
// (#6170) Pure reducer over frame samples taken on scenario steps: counts frames in a window
// and how many ran over 33 ms, so a probe can compare the edit's arrival window with the
// equal-length window just before it. steady_clock ms; frameMs is since the previous sample.
struct EditFrameSample { double atMs; double frameMs; };
struct EditFrameWindow { size_t frames = 0, over33 = 0; double worstMs = 0.0, wallS = 0.0; };
inline EditFrameWindow EditFramesWindow(const std::vector<EditFrameSample>& samples, double fromMs, double toMs) {
    EditFrameWindow w;
    w.wallS = (toMs - fromMs) / 1000.0; // wall seconds of the window itself, even when empty
    for (const EditFrameSample& s : samples) {
        if (s.atMs < fromMs || s.atMs >= toMs) continue; // [fromMs, toMs)
        ++w.frames;
        if (s.frameMs > 33.0) ++w.over33; // strictly over 33 ms; exactly 33 does not count
        w.worstMs = std::max(w.worstMs, s.frameMs);
    }
    return w;
}
// (#6170 step 1) Edit batches: record-only bookkeeping of which nodes a rebuild request belongs to.
struct EditBatchInfo { uint64_t id = 0; long frame = 0; std::vector<NodeKey> members; };
void World_AdvanceEditFrame();
std::vector<EditBatchInfo> World_EditBatches(uint64_t body);
size_t World_HeldBatchCount(uint64_t body); // (#6170 step 2) batches of the body with >=2 members
size_t World_StagedNodeCount(uint64_t body); // (#6170 step 2) members currently staged (held, not yet swapped)
std::vector<std::pair<uint64_t, NodeKey>> World_DrainedBatchArrivals(); // (batch id, node) of drained batched results
double World_ArrivalNowMs();
long World_ArrivalFrame();
// Elapsed ms between two World_ArrivalNowMs() readings; -1.0 when either is unset (< 0).
inline double EditArrivalElapsedMs(double lastMs, double startMs) { return lastMs < 0.0 || startMs < 0.0 ? -1.0 : lastMs - startMs; }
// (#3679) Test helper: draw-list nodes over one body-local point.
struct DrawnOver { int nodes = 0, stale = 0, notReady = 0; int finestLevel = 99; };
DrawnOver World_DrawnOver(const Planetoid& planetoid, Vector3 local, uint64_t minRev);
// nodes: drawn chunks whose box (key.origin()..+key.size()) contains local; stale: ready with
// builtEditRev < minRev; notReady: !ready; finestLevel: smallest key.level (99: none).
// (#1791) A big batch folded off the main thread (a structure site's cuts took 150-420 ms): FoldTerrainEditsAsync folds
// the strokes from the body's current snapshot on a worker; once `done`, PublishTerrainFold (main thread) swaps the
// result in and rebuilds what it reaches, exactly as ApplyTerrainEdits would. It returns false, changing nothing, when
// another edit landed since the fold began (the result would drop it): fold again from the new snapshot.
struct TerrainFold {
    std::vector<TerrainEdit> edits;
    std::shared_ptr<const TerrainDeltas> base, result;
    std::unordered_set<TerrainDeltas::Key> touched;
    EditCause cause = EditCause::Unknown; // for the edit log (#3343)
    std::atomic<bool> done{ false };
};
std::shared_ptr<TerrainFold> FoldTerrainEditsAsync(Planetoid& planetoid, std::vector<TerrainEdit> edits, EditCause cause = EditCause::Unknown);
bool PublishTerrainFold(Planetoid& planetoid, TerrainFold& fold);
// Rebuild the chunks (every level) around a body-local point: water claimed by the simulation (fluid.h).
// strideReach: extra reach in strides of each level's nodes (their own features reach that far, e.g. static water: #251).
void RequestRemesh(Planetoid& planetoid, Vector3 localCentre, float radius, float strideReach = 1.0f);
// Late-join sync (#776): a body's edited regions (128 m cubes of delta chunks, sorted), one region as the save's RGN5 bytes
// (chunks in key order: equal content, equal bytes), their hash, and installing such bytes on a body (empty: clear the
// region), rebuilding what shows it. False: the bytes are malformed (nothing changed).
std::vector<TerrainDeltas::Key> Regions_List(const TerrainDeltas& deltas);
std::vector<uint8_t> Region_Encode(const TerrainDeltas& deltas, TerrainDeltas::Key region);
uint64_t Region_Hash(const std::vector<uint8_t>& bytes);
// (#3699) One hash per edited region (Region_Hash of its RGN5 bytes), sorted by region key.
std::vector<std::pair<TerrainDeltas::Key, uint64_t>> TerrainRegionHashes(const TerrainDeltas& deltas);
bool Region_Install(Planetoid& planetoid, TerrainDeltas::Key region, const uint8_t* data, size_t size);

// Physics helpers (render-space points). Distance is approximate: (ISO - density) / |gradient|.
bool TerrainSurfaceDistance(Planetoid& p, Vector3 renderPoint, float& dist, Vector3& outwardNormal);
Planetoid* NearestPlanetoid(Scene& world, Vector3 renderPoint); // by distance to the surface radius
// In the sea: below sea level over open ocean and above its floor (a dry cave below sea level is not).
bool IsUnderwater(Scene& world, Vector3 renderPoint);
bool IsUnderwaterAt(const Planetoid& body, Vector3 local); // the same of one body, body-local
// A river's current at a point (world-space velocity, m/s; zero outside generated river water, #361): ~1 m/s
// downstream mid-channel, slower to the banks; a simulated (released, dammed) reach has none here.
Vector3 RiverCurrent(Planetoid* body, Vector3 renderPoint);
// (#6647) RiverCurrent for a swimmer or wader: over a 3D box the band feet..feet+heightM, not the column mean.
// RiverCurrent (the column mean, or the generated river) where S0 has no band to read.
Vector3 RiverCurrentBody(Planetoid* body, Vector3 renderFeet, Vector3 up, float heightM);
void SetWorldSavePath(const char* path); // bench runs save to their own file, never the player's (also clears the override below)
const char* WorldSavePath();
// The erosion bake's cache file: <save>.erosion, unless set here (#2261: a joined game keys it by the server's world, so
// any player name on this PC reuses one bake). SetWorldSavePath clears it.
void SetErosionCachePath(const char* path);
std::string ErosionCachePath();
// (#2261) A joined client's bake cache: <dir>/world_<seed>_<hash of the Welcome's world-gen text and bodies>.erosion. When
// it doesn't exist but `legacy` (the per-name client_<name>.sav.erosion from before) does, that file is copied in first.
std::string JoinedErosionCachePath(const std::string& dir, unsigned seed, const std::string& worldgen, const std::vector<std::string>& bodies, const std::string& legacy);
// (#2371) A single-player save's bake and the shared copy of its world's (saves/bakes, keyed like the joined one): before
// the bake, a save with no cache gets the shared copy (true: copied in); after it, a run that baked, or a missing shared
// copy, puts the save's cache there. shared "" = off (MP and scenarios set their own cache path).
bool SharedBake_Before(const std::string& cache, const std::string& shared);
void SharedBake_After(const std::string& cache, const std::string& shared, bool baked);
// (#346) after each save, the world file and player records are copied to <save>.backups/<date-time>/; the newest
// BackupsKept() stay (RAYLIBGAME_BACKUPS=N, default 5, 0 none).
void BackupSave(const char* prefix = ""); // prefix "pre-v<N>-": the backup taken before an upgrade, never pruned (#1693)
int BackupsKept();
// (#6067) Copies `save` with its player records and S0 water (and, asked for, its regions) into <save>.backups/<prefix><time>/.
// The folder, or "" if any part could not be copied (with regions, the partial folder is then removed). `saveCopied`: the
// world file itself got there. Prunes nothing; a "pre-" folder is never pruned.
std::string BackupSaveAt(const std::string& save, const std::string& prefix, bool withRegions, bool* saveCopied = nullptr);
std::string BackupDir();
extern bool gSandboxWorld; // --sandbox (#662): the start planet is a flat test plane (set before world generation)
class JobSystem;
// A WorldJobs() job at this priority or above is background: WorldIdle() does not wait for it, and it starts after every
// view build. Preload-ring builds (#296) queue at this plus their distance rank.
constexpr float kBackgroundPriority = 1e7f;

JobSystem& WorldJobs(); // the shared worker pool (chunk builds, foliage tiles)
bool WorldJobs_Closed();   // the pool was shut down and is gone (#4978)
void WorldJobs_ReopenForTests(); // unit tests only: lets WorldJobs() build a pool again after a shutdown
// Contract (#4978): WorldJobs_Shutdown() first marks the pool closing, then joins the workers. A job running during the join may
// still call WorldJobs() and gets the pool being destroyed (its submits are dropped, ParallelParts runs every part on the caller);
// no new pool is ever created once shutdown has begun. After it returns WorldJobs() aborts (a call then is a bug) until a test reopens.
void WorldJobs_Shutdown(); // (#4978) drop the queued jobs and join the workers; main calls it before exit() runs the statics' destructors
// Gravity (m/s^2, render space) summed over every body, and one body's share of it: inverse-square
// outside a body, linear to zero at its centre inside, surfaceGravity at its radius.
Vector3 GravityAt(Scene& world, Vector3 renderPoint);
Vector3 BodyGravityAt(const Planetoid& body, Vector3 renderPoint);
// Plan 11 (frames.h, #667): a body's orientation (rows of R: body-local -> world) and angular velocity (world, rad/s), in
// double from its double spin angle.
void BodyRotationAndSpin(const Planetoid& body, double r[3][3], DVec3& omega);
// (Plan 11 F6, #1698) The same for a body that isn't loaded: the double rotation of Euler angles (degrees; rows map body-local
// into world) and the angular velocity (world, rad/s) of a body turning at `spin` deg/s.
void BodyRotationFromAngles(double rx, double ry, double rz, double r[3][3]);
DVec3 BodyAngularVelocity(Vector3 rotationDeg, Vector3 spinDegPerS);

// (#1183) the game's work to finish before a save (queued blueprint foundations); nullptr: none
inline void (*gBeforeSaveWorld)() = nullptr;
bool SaveWorld(Scene& world);          // saves/world.sav
// (#6244) The F5 save and the autosave, which nothing needs on disk at return: saved at once, unless an S0 step is in
// flight; then on the first frame it has landed, after kSaveWaitFrames at the latest. Any other SaveWorld, a load, an unload
// or another save path does it at once. `done` gets the result; requests made while one is pending share its save.
void RequestSaveWorld(Scene& world, void (*done)(bool ok));
void RequestedSave_Frame(); // once a frame, before s0world::Frame
void FlushRequestedSave();  // saves now if one is still asked for
// Game-specific save data. The load hook must read everything up to and including "end_extras".
extern std::function<void(FILE*)> saveExtrasHook;
extern std::function<void(FILE*)> loadExtrasHook;
extern std::function<void()> loadDoneHook; // the end of a load, every body back in its saved state (#901: player records go to world space then)
// Run by unloadWorld before the old world's bodies are freed (#902): modules that keep a body, plot or hit pointer between
// frames drop it there - drawing goes on while the next world loads, and a pointer into the freed world crashed a reload.
void World_AddUnloadHook(std::function<void()> hook);
// (#1693) Loads the save through the migration chain (savemigrate.h). A save from a newer build, or from before kOldestSaveVersion,
// is refused with nothing touched: false, and LastLoadError() says why (for the load screen). An older save (13 on) gets the
// backup first and is upgraded in memory; gSaveNoticeHook then gets "Save upgraded from version N; dropped: ..." (the game toasts it).
bool LoadWorldSave(Scene& world);
// (#5668) Set by an in-game load (F9, the debug menu's Load button) instead of calling LoadWorldSave directly:
// main.cpp's menu block consumes it as a LoadGame action, so the load goes through enterGame's loading screen.
inline bool gInGameLoadRequested = false;
const std::string& LastLoadError(); // why the last LoadWorldSave failed ("" when it did not, or failed for no stated reason)
inline std::function<void(const std::string&)> gSaveNoticeHook;
// (#943) The last LoadWorldSave's phases (ms): the world regenerated from the seed, and the saved edits (region deltas).
struct LoadPhases { double regenMs = 0.0, regionsMs = 0.0, plotsMs = 0.0, fluidMs = 0.0; };
const LoadPhases& LastLoadPhases();

// (#3564) Counters for the grass-blocker snapshot rebuild in SyncGrassBlockers (world.cpp): they only grow; the
// reader zeroes them (main thread), like FluidSnapStats (fluid.h).
struct GrassBlockerStats { long grassBlockerRebuilds = 0, grassBlockerCells = 0, grassBlockerRemeshes = 0; };
GrassBlockerStats& GrassBlocker_Stats();

#endif
