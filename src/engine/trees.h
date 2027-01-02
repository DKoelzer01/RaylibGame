#ifndef TREES_H
#define TREES_H

// Trees and bushes (design doc section 11, foliage step 2).
//
// Shapes: a handful of variants built procedurally once from connected rectangular prisms (a
// trunk of stacked tapering segments, branches, boxy leaf blocks; conifers as stacked leaf slabs;
// bushes as clusters of leaf blocks), drawn instanced with a per-instance scale, turn and up.
//
// Placement: independent of the terrain mesh (trees must show far beyond the finest chunks), on a
// cube-sphere grid of 64 m tiles. A tile is built on a worker from the seed alone: 4 m cells, a
// low-frequency forest field decides trees and bushes, and a candidate survives on grass or dirt,
// above the beach and below the tree line, on gentle slopes, with solid ground underfoot and open
// air above. Existence is the generated world's; terrain edits hide or re-seat a plant, never
// create one (#3256). Same seed, same forests; nothing is stored.
//
// Drawing: per body, one instance buffer per variant over all loaded tiles, rebuilt (a few times a
// second at most) when tiles arrive or leave, positioned relative to an anchor near the camera.
// Trees draw to kTreeDrawDistance (2 km), bushes to ~300 m, both with a dithered fade; past the trees
// the terrain shader paints their canopy in (lighting.fs, treeDistance).
//
// Collision: each tree trunk is a vertical capsule for the player and the ship (bushes are soft).
//
// Interaction (step 3): every plant has a stable id (its tile and cell). Chopping or harvesting
// records the id with the world time; it vanishes at once, its tile rebuilds without it, and after
// kRegrowDelay it comes back as a sapling that reaches full size kRegrowTime later. Removals are
// saved with the world.

#include <raylib.h>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <vector>
#include "dvec3.h"
#include "voxel.h"
#include "woodspecies.h"
#include "treeplants.h"

class PlanetField;
class Planetoid;
struct RenderContext;

// Tree variants are species x 4 size classes (#274: small, medium, large, extra large, each built by its own rules), in
// WoodSpecies order (woodspecies.h: oak 0-3, birch 4-7, ... willow 52-55); then the small flora (#1995 phase 3): 3 bush
// kinds x 4 size classes, then the loose stones x 4 size classes (pebbles, stones, a rock, a boulder).
constexpr int kTreeClasses = 4;              // small, medium, large, extra large (old-growth giants)
constexpr int kFirstBush = kWoodSpecies * kTreeClasses;
constexpr int kBushKinds = 3;                // a round shrub, a low spreading mat, an upright clump
constexpr int kSmallFloraClasses = 4;        // small, medium, large, extra large (a thicket; a boulder)
constexpr int kFirstStone = kFirstBush + kBushKinds * kSmallFloraClasses; // loose stones: picked up for stone (the first stone tools)
constexpr int kTreeVariants = kFirstStone + kSmallFloraClasses;
inline bool IsStoneVariant(int v) { return v >= kFirstStone && v < kTreeVariants; }
inline int BushVariant(int kind, int cls) { return kFirstBush + kind * kSmallFloraClasses + cls; }
inline int BushKindOfVariant(int v) { return (v - kFirstBush) / kSmallFloraClasses; }   // bushes only
inline int SmallFloraClassOfVariant(int v) { return (v - kFirstBush) % kSmallFloraClasses; } // bushes and stones: 0 small .. 3 extra large
// (#164) Giant trees: a planted record's variant only (PlantedTree::variant), never a mesh or a Plant::variant. Drawn as the
// species' extra large mesh scaled by trees.txt `giant`, full grown at once. The base is far above kTreeVariants so that
// appending a species or a bush kind never renumbers a saved giant.
constexpr int kGiantVariantBase = 1000;
inline bool IsGiantVariant(int v) { return v >= kGiantVariantBase && v < kGiantVariantBase + kWoodSpecies; }
constexpr int kBoulderClass = 3;             // a stone of this class blocks the way (a trunk to collide with) and takes hits to break
// (#1995) Each variant comes as kTreeForms seeded meshes (its own branching), so a stand of one species and size is not
// made of clones. Tiles and draws key on the mesh (TreeMeshOf); plants, logs and picking keep the variant.
// RAYLIBGAME_TREE_FORMS=0: form 0 only, with the shapes as before #1995 (A/B).
constexpr int kTreeForms = 3;
constexpr int kTreeMeshes = kTreeVariants * kTreeForms;
inline int TreeMeshOf(int variant, int form) { return variant * kTreeForms + form; }
inline int VariantOfTreeMesh(int mesh) { return mesh / kTreeForms; }
bool TreeFormsOn();
bool TreeProtoOn(); // (#4838) RAYLIBGAME_TREE_PROTO=1
// Wood species (woodspecies.h): what a tree drops when felled (its log) and how it is drawn (bark and leaf tints over the
// shader's climate colours, a bark texture, a size multiplier), from resources/data/trees.txt; the structure is code.
// Without a variant's own mix an area has a dominant species (60%) and two others (20% each).
enum class BarkTexture : uint8_t { Furrows, Birch, Plates, Rings, Smooth, Count }; // trees.fs foliageKind 0-4
struct WoodSpeciesDef {
    std::string log, name;
    bool conifer = false;            // the far mesh's shape and the cold/high fallback (code: the form is a cone)
    Vector3 bark{ 1, 1, 1 }, leaf{ 1, 1, 1 };
    BarkTexture texture = BarkTexture::Furrows;
    float size = 1.0f;               // scale multiplier over the biome's (birch slender 0.85, kapok emergent)
    float giant = 2.0f;              // (#164) a giant's scale over the extra large tree (GUESS)
};
const WoodSpeciesDef& WoodSpeciesInfo(WoodSpecies s);
// trees.txt's text over the defaults (`out` holds them on entry); false with a message naming the line on an error.
bool WoodSpecies_Parse(const std::string& text, WoodSpeciesDef out[kWoodSpecies], std::string* err);
inline WoodSpecies SpeciesOfVariant(int v) { return (WoodSpecies)(v / kTreeClasses); }  // trees only (v < kFirstBush)
inline int SizeClassOfVariant(int v) { return v % kTreeClasses; }                          // 0 small .. 3 extra large

constexpr float kTreeTileSize = 64.0f;      // m
constexpr float kTreeInterestRange = 192.0f; // m: tiles kept around other interest centres (other players, #318)
inline float kTreeDrawDistance = 2000.0f;    // trees (simple meshes past kTreeNearDistance); --tree-dist
constexpr float kBushDrawDistance = 300.0f;
// Full meshes inside this, simple ones beyond. #1995 phase 4: 400 m (was 200): the swap to the few-prism far mesh shows
// less out there, for +0.01-0.07 ms a frame at -O3 (perf/forest-view, perf/planet-view; bushes now stay full to 300 m).
constexpr float kTreeNearDistance = 400.0f;
constexpr int kTreeLods = 3; // 0 near, 1 middle, 2 far
constexpr float kTreeProtoNearDistance = 150.0f;
inline bool TreeProtoVariant(int v) { return v == 2 || v == 14; } // Oak class 2 (0*4+2), Pine class 2 (3*4+2)
// The detail level for an instance at squared distance d2. Only a prototype variant with the switch on (`proto`) uses the
// middle level; every other tree is full inside nearD and far beyond, as before.
inline int TreeLodForDistance(float d2, float nearD, bool proto) {
    if (d2 >= nearD * nearD) return 2;
    return proto && d2 >= kTreeProtoNearDistance * kTreeProtoNearDistance ? 1 : 0;
}
inline float gTreeNearDistance = kTreeNearDistance; // (#5604) the setting (main thread)
float Trees_NearDistance();                         // what the batches use: RAYLIBGAME_TREE_NEAR over the setting
// Shadow casters (#204 perf): trees within these of the camera go into the far / near cascade passes (boxes +-200 m and
// +-32 m, plus long low-sun shadows and the 40 m the camera may move between batch rebuilds).
constexpr float kTreeShadowFarReach = 355.0f, kTreeShadowNearReach = 115.0f; // from the sun axis through the camera: box half-diagonal + 40 m drift + 30 m tree
constexpr int kTreeSets = 3; // draw set 0: all; 1: far-cascade casters; 2: near-cascade casters

struct TreeTileKey {
    int face, i, j;
    bool operator==(const TreeTileKey& o) const { return face == o.face && i == o.i && j == o.j; }
};
struct TreeTileKeyHash {
    size_t operator()(const TreeTileKey& k) const { return ((size_t)k.face * 73856093u) ^ ((size_t)k.i * 19349663u) ^ ((size_t)k.j * 83492791u); }
};

constexpr double kRegrowDelay = 600.0;      // s of world time before a sapling appears
constexpr double kRegrowTime = 1200.0;      // s from sapling to full size

// A plant for picking (chop / harvest), in body-local space.
struct Plant {
    uint64_t id;
    Vector3 base, up;
    float height, radius;  // trees: the trunk; bushes: the whole bush
    float scale;
    int variant;
    bool young = false;    // (#6060) a sapling or a regrowing tree, not yet full size: a saw head leaves it
    bool tree() const { return variant < kFirstBush; }
    bool stone() const { return IsStoneVariant(variant); }
    int smallClass() const { return tree() ? -1 : SmallFloraClassOfVariant(variant); } // bushes and stones (#1995): 0..3
    // A tree trunk's volume relative to a medium broadleaf at scale 1 (0.3 m radius, ~5.2 m): chop hits and logs (#274).
    float trunkVolume() const { return tree() ? radius * radius * height / (0.09f * 5.2f) : 0.0f; }
    // Chop work and yield grow a little slower than the volume (volume^0.7): a medium oak ~14 hits / 5 logs, a giant ~55 / 26.
    float chopSize() const { return std::pow(trunkVolume(), 0.7f); }
};
struct PlantHit {
    Plant plant;
    float distance;        // along the ray
};
using PlantRemovals = std::unordered_map<uint64_t, double>; // id -> world time it was removed

// (#4325 S2) A planted tree's id: bit 63 set, then the tile (face, i, j) and a 1 m cell of it (64 x 64 steps of the tile's angle
// span), so one tree per cell; a wild plant's id (tile + 4 m cell, bit 63 clear) never equals one. Its record (variant, planted
// at) is in gTreePlants; the tile rebuild merges it, growth = (world time - plantedAt) / kRegrowTime.
inline bool IsPlantedId(uint64_t id) { return (id >> 63) != 0; }
// The planting spot for a body-local point: the planted id of its cell and the ground there (edited world, a walk down from 3 m
// above the generated surface). False when there is no ground within reach (air, a hill built above the generated surface).
class PlanetField;
bool PlantedLocate(const PlanetField& f, const TerrainDeltas& edits, Vector3 local, uint64_t& id, Vector3& ground);
// (#4325) True when a stored planted record of body bodyId is within minDist of `ground` (records not yet in a built tile).
bool PlantedNearStored(uint64_t bodyId, Vector3 ground, float radius, float minDist);

// (#164) Plants a giant tree at a body-local point of body bodyId (a site's natural wonder): a gTreePlants record, so it is
// saved and synced like a sapling. Clearings (addClearing) never remove planted records, so a site may call this before or
// after its clearing; felling it, or digging out its root (TreeUndermined), removes it for good. The spot snaps to a ~1 m
// cell. False when there is no ground there or another planted tree holds the cell; true again for the same giant.
// Call on the host / in single player only: joined clients get the record from the server.
bool Trees_PlantGiant(uint64_t bodyId, const PlanetField& f, const TerrainDeltas& edits, Vector3 local, WoodSpecies species);

// (#3256) An edit that removes the ground under a plant's root makes it fall. True when the generated
// density (nullptr deltas) is solid 1 m and 4 m below the root (p.base - p.up*d, d = 1 m / 4 m) but the
// edited world (&edits) is not at one of them: the plant has lost its footing and must not float.
bool TreeUndermined(const PlanetField& f, const TerrainDeltas& edits, const Plant& p);
// (#3256) The game (src/space) sets this to drop what a felled plant drops (1 log of its species for a
// tree); unset, a plant is only removed. Never set for bushes or stones (they drop nothing).
inline std::function<void(const Planetoid& body, uint64_t plantId, const Vector3& root, const std::string& logItem)> gTreeFelled;

// A trunk for collision, in body-local space (metres).
struct Trunk {
    Vector3 base;
    Vector3 up;
    float height, radius;
};

// A tile's instances by mesh. Immutable once built and shared (#2133): the batch sort reads it on a job while the main
// thread goes on; a change (a plant removed) makes a new copy.
struct TreeTileInstances {
    std::vector<float> inst[kTreeMeshes];      // per mesh (TreeMeshOf): 8 floats each: body-local position, scale, up, hash
    std::vector<uint64_t> ids[kTreeMeshes];    // per instance, parallel to inst
    std::vector<uint16_t> meshes;              // the meshes with any instances (the sort skips the empty ~200 of 216)
};
struct TreeTile {
    bool ready = false;
    uint32_t version = 0;
    Vector3 centre{};                          // body-local, on the surface
    std::shared_ptr<const TreeTileInstances> draw = std::make_shared<TreeTileInstances>();
    std::vector<Trunk> trunks;
    std::vector<Plant> plants;                 // every tree and bush (picking)
    bool regrowing = false;                    // has saplings: rebuild now and then as they grow
    double builtAt = 0.0;                      // world time the build used
    bool pending = false;                      // a rebuild is queued
};

// (#893 tests) the scatter around dir as generated (no edits or removals), counted within range m: trees, bushes, loose stones.
class PlanetField;
// stats (#1995 tests): why the candidates around it were dropped, over its 3x3 tiles (not limited to range). seed: the
// field's foliageSeed for the planet's own trees.
struct TreeScatterStats { int candidates = 0, odds = 0, elevation = 0, noGround = 0, slope = 0, buried = 0, water = 0, material = 0, underfoot = 0, cramped = 0, variant = -1; float pTree = 0, pBush = 0, pStone = 0; }; // p*: summed odds; variant: the last read
void Trees_CountScatter(const PlanetField& f, uint32_t seed, Vector3 dir, float range, int& trees, int& bushes, int& stones, TreeScatterStats* stats = nullptr);
class TreeSystem {
public:
    TreeSystem(std::shared_ptr<const PlanetField> field, unsigned int seed);
    ~TreeSystem();

    // Main thread, once a frame: request tiles near the camera (body-local), drop far ones, take
    // finished tiles, rebuild the draw batches when needed.
    void update(Planetoid& body, Vector3 camLocal);
    // Other interest centres on this body (body-local; #318: other players on a server): their nearby tiles stay loaded.
    void setInterest(std::vector<Vector3> centresLocal) { interest = std::move(centresLocal); }
    int readyTilesNear(Vector3 local, float range) const; // built tiles whose centre is within range (arc, m)
    bool tilesNearReady(Vector3 local, float range, int& total, int& ready) const; // tiles in `tiles` whose centre arc < range; ready counts those with ready==true; returns total>0 && ready==total
    // Instanced draw (tree shader bound by the scene; its view-projection set).
    void draw(const Planetoid& body, const RenderContext& ctx, int onlyLod = -1, int set = 0); // onlyLod 2: simple far meshes only (the mid pass); set: 0 all, 1/2 the far/near shadow casters
    // The shadow cascades' axis (body-local direction toward the sun): the caster sets are trees near it. Rebuilds the
    // sets when it turns more than ~1 degree.
    void setShadowSun(Vector3 dirLocal) { if (dirLocal.x * shadowSunLocal.x + dirLocal.y * shadowSunLocal.y + dirLocal.z * shadowSunLocal.z < 0.99985f) { shadowSunLocal = dirLocal; batchDirty = true; } }
    // A terrain edit: rebuild tiles it reaches (trees lose their ground, new ground may grow some).
    void onEdit(Vector3 localCentre, float radius, std::shared_ptr<const TerrainDeltas> edits);
    // (#1791) Many at once (spheres: centre xyz, radius w): one pass over the tiles, each rebuilt once.
    void onEdits(const std::vector<Vector4>& spheres, std::shared_ptr<const TerrainDeltas> edits);
    // Trunks within `range` of a body-local point.
    void trunksNear(Vector3 local, float range, std::vector<Trunk>& out) const;
    void plantsNear(Vector3 local, float range, std::vector<Plant>& out) const; // trees, bushes and stones (tests)
    // The nearest loaded plant (tree or bush) to a body-local point.
    bool nearestPlant(Vector3 local, float range, bool tree, Plant& out, bool stone = false, int sizeClass = -1) const; // stone: loose stones (else bushes when !tree); sizeClass: trees of that class only (#274)
    // The nearest plant a body-local ray hits within maxDistance.
    bool raycast(Vector3 localOrigin, Vector3 localDir, float maxDistance, PlantHit& hit) const;
    // Chop / harvest: gone now, regrows later.
    void remove(uint64_t id, double when = -1.0); // when: the world time it was removed (< 0: now; a joined client: the server's, #335)
    bool findPlant(uint64_t id, Plant& out) const; // a plant standing in a loaded tile (#335: the server checks a chop)
    const PlantRemovals& removals() const { return *removed; }
    std::shared_ptr<const PlantRemovals> removalsShared() const { return removed; } // (#335: the server diffs it; copy-on-write)
    void mergeRemovals(const std::vector<std::pair<uint64_t, double>>& list); // (#335) a joined client: the server's, many at once
    void setRemovals(const PlantRemovals& r);  // from a save: rebuilds every tile
    // Keep an area free of plants (the start: where the player stands and the ship parks).
    void addClearing(Vector3 localCentre, float radius);
    void removeClearing(Vector3 localCentre, float radius); // (#5697) exactly one added before; else nothing
    const std::vector<Vector4>& clearingList() const { return *clearings; } // tests

    int loadedTiles() const { return (int)tiles.size(); }
    int instanceCount() const { return drawnInstances; }
    // Instances the main view's GPU cull kept in the last frame (frustum + Hi-Z, #2141): reads the indirect commands
    // back, a stall; tests only. -1 without the GPU cull.
    int visibleInstances() const;
    // Tests: trees per species in loaded tiles within `range` of a body-local point.
    void speciesCounts(Vector3 local, float range, int out[(int)WoodSpecies::Count], int* classes = nullptr) const; // classes: kTreeClasses counts (#274)

    struct BatchWork;                          // (#2133) a batch sort in flight on a job (trees.cpp)

private:
    struct Shared;                             // results queue shared with worker jobs
    std::shared_ptr<Shared> shared;
    std::shared_ptr<const PlanetField> field;
    unsigned int seed;
    float radius;
    std::unordered_map<TreeTileKey, TreeTile, TreeTileKeyHash> tiles;
    std::shared_ptr<const TerrainDeltas> edits; // the body's edits as last seen (tiles built with them)
    Planetoid* fellBody = nullptr;              // (#3256) last update's body: the felled drop targets it
    std::shared_ptr<const PlantRemovals> removed; // copy-on-write, shared with tile builds
    std::shared_ptr<const std::vector<PlantedTree>> planted; // (#4325) gTreePlants' records of this body, copy-on-write like `removed`
    uint64_t plantedRev = ~0ull;                // gTreePlants.Revision() the snapshot was taken at
    uint64_t bodyNetId = 0;                     // the body this system draws (set by update)
    void syncPlanted();                         // re-read the store when it changed, rebuild the tiles whose records differ
    std::shared_ptr<const std::vector<Vector4>> clearings; // xyz centre, w radius (body-local)

    // Draw batches.
    DVec3 anchor{};                            // body-local origin of the batch positions
    bool batchDirty = true;
    double lastBatch = -1.0;
    float batchNear = -1.0f;                   // (#5604) the near distance the batches were sorted with
    // kTreeLods detail levels of kTreeMeshes slots each: full meshes near the camera, the middle ones (#4838 prototype
    // variants only), then simple far meshes.
    unsigned int vao[kTreeSets][kTreeLods * kTreeMeshes] = {}, vbo[kTreeSets][kTreeLods * kTreeMeshes] = {};
    int count[kTreeSets][kTreeLods * kTreeMeshes] = {};
    int capacity[kTreeSets][kTreeLods * kTreeMeshes] = {}; // (#2133) instances each vbo has room for (kept between rebuilds)
    Vector3 shadowSunLocal = { 0, 0, 0 };     // (0: unknown, the caster sets use distance from the camera)
    // GPU culling (#292): per set and slot, the visible instances (compacted) and its VAO. Set 0 culls against the view
    // (and Hi-Z), sets 1-2 against their shadow cascade's light frustum (#5144).
    unsigned int culledVao[kTreeSets][kTreeLods * kTreeMeshes] = {}, culledVbo[kTreeSets][kTreeLods * kTreeMeshes] = {};
    unsigned int cmdBuf[kTreeSets][2] = {}; int cmdCur[kTreeSets] = {}; // indirect commands, per set one buffer per cull (alternating); cmdCur = the last written
    int culledCapacity[kTreeSets][kTreeLods * kTreeMeshes] = {};
    // (#2141) The main view's placement in the frame it was drawn (the Hi-Z pyramid's frame, next frame): model and anchor.
    Matrix hizModel{};
    DVec3 hizAnchor{};
    Vector3 hizCam{};     // #4842: the eye of that frame, in the same space as ctx.cameraPos
    long long hizFrame = -1;
    Vector3 lastWantCam = { 1e30f, 0, 0 };    // tile set recomputed after the camera moves 16 m
    double lastGrowScan = -1e30;               // world time of the last walk for tiles with saplings to rebuild
    std::vector<Vector3> interest, lastInterest; // other interest centres (#318) and where they were at the last recompute
    int drawnInstances = 0;

    // (#2133) The batch rebuild: startBatch snapshots the tiles and sorts them on a job; finishBatch uploads the result.
    std::shared_ptr<BatchWork> batchWork;
    bool batchInFlight = false;

    void request(const TreeTileKey& key, TreeTile& tile, float priority);
    void startBatch(Vector3 camLocal);
    void finishBatch();
};

// Tile helpers (exposed for tests).
TreeTileKey TreeTileOf(Vector3 dir, float radius);
Vector3 TreeTileCentreDir(const TreeTileKey& key, float radius);
bool TreeClearingReaches(const TreeTileKey& key, const TreeTile& tile, float planetRadius, Vector3 c, float r); // (#1856 M20) built or still building
// Fraction of the ground under tree crowns around a body-local direction (the same forest field
// and odds as the placement), for painting distant forests into the terrain.
class PlanetField;
float TreeCanopy(Vector3 dir, float radius, float elevation, unsigned int seed, const PlanetField* field = nullptr); // field: by its biomes (Plan 5 B)
// ...with the field's climateAt(dir, elevation) (temp, moist) and biomeJitterAt(dir) already in hand (the mesher, #4897):
// the same answer, without reading those noises a second time. field must not be null.
float TreeCanopy(Vector3 dir, float radius, float elevation, unsigned int seed, const PlanetField* field, float temp, float moist, float jitter);

#endif
