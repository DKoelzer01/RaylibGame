#ifndef worldtypes_h
#define worldtypes_h

#include <cstdint>
#include <atomic>
#include <memory>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <raylib.h>

#include "object.h"
#include "voxel.h"
#include "bodies.h"
#include "worldprofile.h"
#include "foliage.h"
#include "trees.h"
#include "farsphere.h"
#include "plots.h"
#include "terrainarena.h"
#include "terrainjournal.h"

// (#4869) What the per-frame passes over Planetoid::drawList read of a chunk, in one flat array parallel to it: the chunks
// themselves are scattered on the heap, and walking them once per shadow cascade and again for the main pass was mostly
// cache misses. Rebuilt by syncDrawRecs after the list or its fade / clip state changes (the LOD pass, the fade erase);
// Chunk::setMesh updates its own record (the arena slot changes there).
struct DrawRec {
    Vector3 mid{};        // body-local centre of the node
    float half = 0.0f;    // half its size
    Vector3 clip{};       // Chunk::clipLocal
    int slot = -1;        // arena table slot (-1: nothing in the arena)
    double fadeT0 = -1.0; // Chunk::fadeT0 / fadeOut
    bool fadeOut = false, active = true;
    bool ownMesh = false; // a per-chunk raylib mesh (arena off)
};

// One octree LOD node of a planetoid's surface. Its mesh is built from the planetoid's density
// field on a worker thread and only uploaded here.
class Chunk : public Object {
public:
    Mesh mesh{};          // GPU mesh (empty if the node contains no surface; unused with the terrain arena)
    ArenaAlloc arena{};   // terrain arena ranges (terrainarena.h), when the arena is available
    Mesh waterMesh{};     // sea surface in this node (empty if none)
    Mesh transMesh{};     // (#2581) translucent ground's shell (a mana field; ChunkMeshData::trans*), drawn by the translucent queue
    // (#2775) The shell a rebuild took away (the field expired): it dissolves over kFieldFadeSeconds of game time (SimTime,
    // #2840) from transFadeT0, then is freed (world.cpp SubmitTranslucentGround).
    Mesh transFading{};
    double transFadeT0 = -1.0;
    static constexpr double kFieldFadeSeconds = 0.5;
    FoliageGpu grass{};   // grass tufts (finest level only)
    // The build version this node still wants (0 once freed). Queued jobs check it and skip work
    // nobody wants any more (flying fast used to fill the workers with builds for nodes long passed).
    std::shared_ptr<std::atomic<uint32_t>> wanted = std::make_shared<std::atomic<uint32_t>>(0);
    NodeKey key{};
    bool ready = false;   // a build result has arrived at least once
    bool background = false; // its latest build was requested by the preload ring (#296): the view re-requests it at its own priority
    bool inRing = false;     // part of the body's current preload ring: kept resident (#294)
    double lastWanted = 0.0; // when the LOD last selected (or kept) it: undesired nodes stay a few s for reuse (#258)
    // Body-local upper bound for fragments. Nodes overlap their +x/+y/+z neighbours by one cell to
    // hide cracks between LOD levels; where the neighbour on an axis is drawn at the same level the
    // overlap would just duplicate (and z-fight with) its surface, so it is clipped on that axis.
    Vector3 clipMax = { 1e30f, 1e30f, 1e30f };
    static constexpr double kLodFadeSeconds = 0.35;
    // LOD cross-fade (#243): when nodes replace others in the draw list, both are drawn for kLodFadeSeconds and dissolve
    // into each other (lighting.fs). fadeT0 < 0: not fading; fadeOut: this is the one going away.
    double fadeT0 = -1.0;
    bool fadeOut = false;
    float lodFade(double now) const { return LodFade(fadeT0, fadeOut, now); } // the arena record's clip.w (0 when not fading)
    static float LodFade(double fadeT0, bool fadeOut, double now);
    int drawIndex = -1; // its place in the body's drawList / drawRecs as of the last syncDrawRecs (may be stale: checked)
    DrawRec drawRec() const;

    Chunk() : Object("chunk", "chunk", {0, 0, 0}, {0, 0, 0}, WHITE, 1.0f) {}
    virtual ~Chunk();

    // Replace the mesh with freshly built data (main thread: uploads to the GPU).
    void setMesh(const ChunkMeshData& data);
    // Staged upload (#6170): build into staged GPU slots, commit later. setMesh is stage+commit.
    ArenaAlloc stagedArena{};
    Mesh stagedMesh{}, stagedWater{}, stagedTrans{};
    FoliageGpu stagedGrass{};
    bool hasStaged = false, stagedHasTrans = false, stagedHasSurface = false;
    uint64_t stagedWaterSeq = 0, stagedEditRev = 0;
    uint32_t stagedVersion = 0, drawnVersion = 0;
    std::shared_ptr<const ChunkWaterCache> stagedWaterCache;
    int stagedWaterHandVerts = 0;
    bool stageMesh(const ChunkMeshData& data);
    void commitStaged();
    void dropStaged();
    // Water (#360): the snapshot its water mesh was meshed from, what a water-only rebuild needs (chunks next to
    // simulated water only), and the redraw state (world.cpp: dirty from published changes, rebuilt while drawn).
    uint64_t waterSeq = 0;
    uint64_t builtEditRev = 0; // (#3679) edit-log revision the drawn ground was built from (0: never)
    int waterHandVerts = 0; // (#3453) vertices of the water mesh flagged as a top surface the height surface draws (a second draw pass when > 0)
    bool waterDirty = false, waterBusy = false;
    double waterBuiltAt = -1e9;
    double waterDrawnAt = 0.0; // last frame it was in the draw list: undrawn nodes drop their water cache (memory)
    int waterMag = 0;          // the largest fill change marked since its last redraw (coarse levels wait for a bigger one)
    double waterDirtySince = 0.0;
    void uploadWater(const ChunkMeshData& data);
    void uploadWaterInto(Mesh& target, const ChunkMeshData& data, int& handVerts);
    // The terrain sample cache a water-only rebuild reads (null: none). Set only through setWaterCache: it keeps the list
    // of chunks holding one, which the eviction sweep walks (#4867). Main thread only, like the chunks themselves.
    const std::shared_ptr<const ChunkWaterCache>& waterCache() const { return waterCache_; }
    void setWaterCache(std::shared_ptr<const ChunkWaterCache> cache);
    static size_t waterCachedCount() { return waterCached().size(); }
    // Visits `count` listed chunks below `cursor`, downwards, and drops the cache of each one not drawn for 5 s and with no
    // water job in flight. Returns the next cursor (0: pass done). A pass starts at waterCachedCount().
    static size_t sweepWaterCaches(double now, size_t cursor, size_t count);
    bool hasMesh() const { return mesh.vaoId > 0 || arena.valid(); }
    Vector3 clipLocal() const { const Vector3 o = key.origin(); return { clipMax.x - o.x, clipMax.y - o.y, clipMax.z - o.z }; } // 1e30 stays "no clip"

    // `model` = the chunk's full model matrix (Planetoid::chunkModel: translation in double).
    void drawChunk(const RenderContext& ctx, const Matrix& model);
    void drawChunkDepth(const RenderContext& ctx, const Matrix& model);
    // With ctx.batch bound to the water material. pass 0: the water, holding back the flagged top surface (hfMode 1) when
    // ctx.waterHandOver and the chunk lies within the height surface's range (then true: pass 1 draws what is left of it);
    // pass 1: only that flagged surface, for the pixels nothing else claimed (#3453).
    bool drawWater(const RenderContext& ctx, const Matrix& model, int pass = 0);
    void drawGrass(const RenderContext& ctx, const Matrix& model);  // grass shader bound (Planetoid::drawFoliage)
    void uploadTranslucent(const ChunkMeshData& data); // (#2581)
    void uploadTranslucentInto(Mesh& target, const ChunkMeshData& data);

private:
    void releaseMesh(bool keepWater = false);
    static std::vector<Chunk*>& waterCached();
    std::shared_ptr<const ChunkWaterCache> waterCache_;
    size_t waterCachedAt = 0; // index in waterCached() while waterCache_ is set
    bool visible(const RenderContext& ctx, const Matrix& model) const;
};

// (#3564) The persistent per-plot grass-blocker state (main thread only), keyed by plot id in Planetoid::grassStates.
struct GrassPlotState {
    GrassCellSet cells, solid, full;
    float radius = 0.0f; // grow-only bound over the plot's cells, metres; readers gate reach on it
};

// A set of node keys for the LOD selection: open addressing, buffers kept between calls (#258/#204: the selection
// rebuilt six std::unordered_sets of thousands of keys every time the camera moved, a heap allocation per insert;
// it was ~2 ms a frame flying). A body owns its published selection's sets, so Phase 2 can move them in.
struct FlatKeySet {
    std::vector<NodeKey> keys;
    std::vector<uint8_t> used;
    size_t mask = 0, n = 0;
    static size_t Hash(const NodeKey& k) {
        uint64_t h = (uint64_t)(uint32_t)k.x * 0x9E3779B97F4A7C15ull ^ (uint64_t)(uint32_t)k.y * 0xC2B2AE3D27D4EB4Full ^
                     (uint64_t)(uint32_t)k.z * 0x165667B19E3779F9ull ^ (uint64_t)(uint32_t)k.level * 0x27D4EB2F165667C5ull;
        h ^= h >> 31; h *= 0xBF58476D1CE4E5B9ull; h ^= h >> 29;
        return (size_t)h;
    }
    void reset(size_t expected) {
        size_t cap = 16;
        while (cap < expected * 2 + 16) cap <<= 1;
        if (keys.size() != cap) { keys.resize(cap); used.assign(cap, 0); }
        else std::fill(used.begin(), used.end(), 0);
        mask = cap - 1; n = 0;
    }
    bool insert(const NodeKey& k) { // true if it was not in yet
        if ((n + 1) * 2 > keys.size()) grow();
        for (size_t i = Hash(k) & mask;; i = (i + 1) & mask) {
            if (!used[i]) { used[i] = 1; keys[i] = k; ++n; return true; }
            if (keys[i] == k) return false;
        }
    }
    size_t count(const NodeKey& k) const {
        if (keys.empty()) return 0;
        for (size_t i = Hash(k) & mask;; i = (i + 1) & mask) {
            if (!used[i]) return 0;
            if (keys[i] == k) return 1;
        }
    }
    bool empty() const { return n == 0; }
private:
    void grow() {
        std::vector<NodeKey> old;
        std::vector<uint8_t> oldUsed;
        old.swap(keys); oldUsed.swap(used);
        keys.resize(old.size() * 2); used.assign(keys.size(), 0);
        mask = keys.size() - 1; n = 0;
        for (size_t i = 0; i < old.size(); ++i) if (oldUsed[i]) insert(old[i]);
    }
};

class Planetoid : public Object {
public:
    const uint64_t id;                                   // stable handle for async results
    uint64_t netId = 0;                                  // stable across runs and machines (netid.h, #317); 0 until assigned
    unsigned int seed;
    BodyKind kind = BodyKind::Asteroid;
    std::shared_ptr<const WorldProfile> profile;         // planets and moons: what the world is like (worldprofile.h, #1274); null otherwise
    float surfaceGravity = 9.81f;                        // m/s^2 at gravityRadius
    float gravityRadius = 0.0f;                          // mean surface: inverse-square outside, linear inside
    float radius;
    Vector3 spin = { 0, 0, 0 };                          // degrees per second about X/Y/Z
    double spinAngle[3] = { 0, 0, 0 };                   // rotation kept in double and wrapped to [0, 360): float Euler angles grown by spin*dt lose precision over a long session
    bool spinAngleSet = false;
    // Spin from the clock (#315): angle = spinPhase + spin * WorldTime(), so any machine with the synced world time (and the
    // phase: 0 for generated bodies) gets the same angle; re-derived when something else sets the angle or the spin changes.
    double spinPhase[3] = { 0, 0, 0 };
    Vector3 spinPhaseFor = { 0, 0, 0 };                  // the spin the phase was taken for
    // Circular orbit around another body (bodies.txt orbit=): advanced analytically from the world
    // clock in advanceBodies(), in the parent's equatorial (XZ) plane. orbitParent is validated by id.
    Planetoid* orbitParent = nullptr;
    uint64_t orbitParentId = 0;
    double orbitRadius = 0.0;   // from the parent's centre (m)
    double orbitRate = 0.0;     // rad/s, from the parent's gravity: sqrt(GM / r^3)
    double orbitPhase = 0.0;    // rad at world time 0
    double orbitHeight = 0.0;   // offset along the parent's axis (ring members spread above/below the equator)
    int ringNo = -1, ringRock = -1;   // a promoted ring rock (ring.h): saved with its ring, not as a body
    Vector3 linearVelocity = { 0, 0, 0 }; // m/s of the body itself (orbit), part of its surface velocity
    // (#1279 part 3) A captured Belt rock: leaves the analytic orbit path, moves ballistically
    // (CaptureStep, world.cpp). Not saved: a reload returns it to its analytic orbit.
    bool captured = false;
    double capturedAccum = 0.0;  // (captured) seconds not yet integrated, kept under one kCaptureStep
    double tetheredAt = -1.0;    // (#1279 part 4) world time a rock tug tethered it; -1: not tethered (free, or anchored)
    std::shared_ptr<const DensityField> field;           // immutable, shared with workers
    // Flat (open-world) bodies: +Y up, constant gravity, LOD tiled around the camera within the
    // height band [minHeight, maxHeight] instead of a sphere of `radius`.
    bool flat = false;
    float minHeight = 0.0f, maxHeight = 0.0f;
    std::shared_ptr<const TerrainDeltas> edits;          // player edits as density deltas; immutable snapshot, shared with workers
    std::unordered_set<TerrainDeltas::Key> dirtyRegions; // regions changed since the last save (incremental saves)
    TerrainEditLog editLog;                              // (#3343) numbered records of resolved edits (main thread only); nothing reads it yet
    bool allRegionsDirty = true;                       // a fresh body: the first save writes every region
    std::string regionsSavedTo;                          // the region directory it was last saved to / loaded from

    // LOD state (main thread only).
    std::unordered_map<NodeKey, std::unique_ptr<Chunk>> nodes;   // built or being built
    std::unordered_map<NodeKey, uint32_t> requestedVersion;      // latest request per node
    std::vector<Chunk*> drawList;                                // what is rendered this frame
    std::vector<DrawRec> drawRecs;                               // (#4869) drawList's hot fields, same order
    void syncDrawRecs();
    std::vector<Chunk*> prevDrawList; // #4834: the outgoing drawList, previous LOD selection (LOD pop meter)
    ArenaBody hizBody{};       // #134: the chunk placement the main pass drew with, and in which scene-target frame
    long long hizBodyFrame = -1;
    Vector3 hizCamLocal{};     // #4842: the body-local eye of that same frame (the Hi-Z guard grows with the step from it)
    int rootLevel = 0;                                           // level whose 2x2x2 nodes cover the body
    // UpdateLod skips work while nothing changed: the camera (in body space) stayed within 1 m of
    // where the node selection was last made and no chunk results or edits arrived.
    bool lodDirty = true;
    double lastFreeSweep = -1e9; // GetTime() of the last pass over every node for frees and cache evictions (#295)
    Vector3 lodCamLocal = { 1e30f, 1e30f, 1e30f };
    double lodSelectedAt = -1e9;     // (#1579) when the LOD was last selected (zoomed re-selections are rate-limited)
    // (#5302) Split selection, behind RAYLIBGAME_LOD_SPLIT: lodPhase 0 idle, 1 frame 1 done (collect and
    // request), 2 frame 2 done (keep and draw published). The pending selection lives here, per body.
    int lodPhase = 0;
    int lodSplitPhases = 0;          // phase dispatches, for tests
    std::vector<NodeKey> lodPendDesired;
    std::vector<NodeKey> lodPendKeep;
    std::vector<NodeKey> lodPendDrawn;
    Vector3 lodPendCam = { 1e30f, 1e30f, 1e30f };
    double lodPendNow = -1e9;
    const DensityField* lodPendField = nullptr; // body field at frame 1; changed = rebuilt, drop the selection
    // (#5302) Sets of the last published selection, built once in LodPhase2 (bridges included in
    // lodKeepSet). Both free sweeps read these instead of rebuilding them every frame.
    FlatKeySet lodDesiredSet, lodDrawnSet, lodKeepSet;
    // (#5302) Sliced free sweep: one eighth of the node buckets a frame (lodSweepBucket 0..7),
    // then frees from the sorted candidate list (lodSweepPos is the read position). A walk
    // restarts only when the bucket count changes; more than 3 restarts in a row finishes the
    // walk in one frame.
    bool lodSweepActive = false;
    int lodSweepBucket = 0;
    int lodSweepRestarts = 0;
    size_t lodSweepBucketCount = 0;
    std::vector<NodeKey> lodSweepPending; // keys of a bucket slice not yet processed (cap hit)
    size_t lodSweepPendingPos = 0;        // read position in lodSweepPending
    struct LodSweepCand { double lastWanted; NodeKey key; long long verts; };
    std::vector<LodSweepCand> lodSweepCached;
    size_t lodSweepPos = 0;
    long long lodSweepVerts = 0;
    int lodSweepPasses = 0; // complete sliced walks finished (walk + frees)
    // (#5302) Worst time of each UpdateLod part in ms, since the last reset (a scenario resets
    // them at flight start to get flight-only worsts; the profile prints only the w-lod whole).
    double lodMaxPhase1Ms = 0.0, lodMaxKeepDrawMs = 0.0, lodMaxSweepWalkMs = 0.0, lodMaxSweepFreesMs = 0.0;

    Planetoid(std::string name, DVec3 worldPos, Vector3 rotation, float scale, unsigned int seed, float radius);
    // Open-world terrain body.
    Planetoid(std::string name, DVec3 worldPos, std::shared_ptr<const TerrainField> terrain);
    // A body with no terrain that carries a build plot (rocket.h): no gravity, never meshed.
    Planetoid(std::string name, DVec3 worldPos, std::shared_ptr<const EmptyField> empty, float radius);
    bool vehicle = false;                                // a flying rocket: saved by the rocket code, not as a body
    bool contraption = false;                            // (#3839) a vehicle carrying a lifted contraption: the player collides with it
    bool freeFall = false;                               // moved by other code on a free orbit (stations): its frame falls with gravity (Plan 11 F5)
    DVec3 freeFallAcc{};                                 // (freeFall) its acceleration, set by the code that moves it (stations: their Kepler orbit)
    virtual ~Planetoid();

    void draw(const RenderContext& ctx) override;
    void drawDepthOnly(const RenderContext& ctx) override;
    void drawTransparent(const RenderContext& ctx) override; // sea surface
    void drawFoliage(const RenderContext& ctx);             // grass (ctx.grassShader bound)

    // World (render-relative) <-> planetoid-local (voxel) space.
    Vector3 toLocal(Vector3 world) const;
    Vector3 toWorld(Vector3 local) const;
    // Double-precision versions in absolute world space (not render space): exact far from the
    // body centre, for anchors and chunk placement on large bodies (floats step ~4-8 mm at 60 km).
    DVec3 toWorldD(const DVec3& local) const;
    DVec3 toLocalD(const DVec3& worldAbs) const;
    // Plan 11 F3 (#1277): gameplay readers and aim rays. With RAYLIBGAME_FRAMES=1 these go through toLocalD (exact, rounded
    // once), so a point that is still on the turning body stays still; off, they are today's float path through render
    // space (toLocal), bit for bit. toLocalOf: an absolute world point (player.position); toLocalRenderD: a render-space
    // point (the camera) kept in double for aim rays into plots (Plot::raycast(DVec3)).
    Vector3 toLocalOf(const DVec3& worldAbs, const DVec3& renderOrigin) const;
    DVec3 toLocalRenderD(Vector3 renderPos, const DVec3& renderOrigin) const;
    // Model matrix of one of this body's chunks in render space, its translation computed in double.
    Matrix chunkModel(const Chunk& chunk, const DVec3& renderOrigin) const;
    // Model matrix for geometry positioned relative to a body-local anchor (foliage batches).
    Matrix localModel(const DVec3& anchorLocal, const DVec3& renderOrigin) const;
    std::unique_ptr<TreeSystem> trees;                   // planets with life: trees and bushes
    std::unique_ptr<FarSphere> farSphere;                // planets and moons: drawn as a sphere from far away
    std::unique_ptr<PlotSet> plots;                      // build plots (created on the first placed part)
    std::unordered_map<uint32_t, GrassPlotState> grassStates;     // (#3564) the persistent per-plot grass blocker state, by plot id (main thread only)
    bool useFarSphere(const RenderContext& ctx) const;  // far enough (zoom included) and baked

    float densityAt(Vector3 local) const; // includes edits; main-thread helper (raycasts)
    static inline std::atomic<long long> densityCalls{ 0 }; // (#768) densityAt calls since the start: the player-cost bench reads it; (#1650) atomic: creature probes run on workers too
    VoxelMaterial materialAt(Vector3 local) const; // the material there: placed ground's own, else the field's
    // #636: with the visible surface's normal (body-local), as the meshes pick it: steep faces show rock, not turf or gravel
    VoxelMaterial materialAt(Vector3 local, Vector3 normal) const;
    // Velocity (world units/s) of the body-fixed point currently at renderPoint, from the spin.
    Vector3 surfaceVelocity(Vector3 renderPoint) const;
    // Body-local direction <-> world direction (rotation only).
    Vector3 dirToLocal(Vector3 worldDir) const;
    Vector3 dirToWorld(Vector3 localDir) const;
    Quaternion rotationQuat() const; // body orientation (local -> world), for riding along with spin

    static Planetoid* find(uint64_t id); // nullptr once destroyed
    static Planetoid* findNet(uint64_t netId); // by NetId (#317); nullptr if no such body is loaded
    static std::vector<Planetoid*> All();      // every body loaded (#776: the join sync walks them)
};

// #4834 (LOD pop meter): scenario-settable. Planetoid::draw calls it with the previous selection's
// list (prevDrawList) and this frame's RenderContext; the list it returns is drawn instead of
// drawList (nullptr: drawList as usual). Default nullptr: off, drawing unchanged.
inline const std::vector<Chunk*>* (*gScenarioDrawTerrain)(const std::vector<Chunk*>& prevList, const RenderContext& ctx) = nullptr;

#endif
