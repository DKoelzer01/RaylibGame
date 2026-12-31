#ifndef PLOTFAR_H
#define PLOTFAR_H

// (#3564 step B) Far LOD of plots: occupied cells merged into solid-colour quads per far tile.
// Pure data and math (deterministic, no GL), mirroring MicroSection_Mesh (micromesh.h).

#include <raylib.h>
#include <vector>
#include <utility>
#include <unordered_map>
#include <unordered_set>
#include <mutex>
#include <atomic>
#include <memory>
#include "dvec3.h"
#include "voxel.h" // Int3, its operator== and std::hash<Int3> (as plots.h:27 does)

constexpr float kFarCellM = 0.5f;   // m, the cell edge: the same value as kCellSize (plots.h:38); plots.h is not included here
constexpr float kFarTileM = 128.0f; // m, one far tile per axis: a body-local point's tile is floor(p / kFarTileM) per axis

inline bool operator==(const DVec3& a, const DVec3& b) { return a.x == b.x && a.y == b.y && a.z == b.z; }

// The plot's frame, mirroring Plot's fields (plots.h:186-187).
struct FarFrame { Vector3 origin; Vector3 east, up, north; DVec3 originD; }; // origin: body-local corner of cell (0,0,0) in floats (render space, relative to world.renderOrigin); originD the same corner in body-local doubles (Planetoid positions stay DVec3); axes: body-local unit vectors, plot x = east, y = up, z = north

// One occupied cell and its solid colour. color.a is the pattern id and passes through unchanged.
// hidden: bit f = face f is covered by a far cell outside this list (the next section's); FarMergeCells emits none there.
struct FarCell { Int3 key; Color color; uint8_t hidden = 0; };

// One merged quad. Contract (C2's FarBakeTile bakes from these):
//   origin: the quad's corner ON the face plane, in PLOT METRES (not frame-transformed).
//     For a + face (kFaceN index 1, 3, 5) the corner on the face axis is the cell coordinate + 1
//     (the far side of the cell); for a - face (0, 2, 4) it is the cell coordinate (micromesh.h:10).
//   du, dv: the quad's two edge vectors in BODY-LOCAL metres (frame-transformed): the axis vector
//     (east/up/north) times the extent in metres along it.
//   normal: the face's unit direction in PLOT space (kFaceN order: 0 -x, 1 +x, 2 -y, 3 +y, 4 -z, 5 +z).
//   The quad's body-local corner = frame.origin + origin.x*east + origin.y*up + origin.z*north;
//   its body-local centre adds du/2 + dv/2; tile = FarTileOfD of that centre.
struct FarQuad { Vector3 origin, du, dv, normal; Color color; Int3 tile; };

Int3 FarTileOfD(const DVec3& bodyLocal); // the tile key of a body-local point: floor per axis over kFarTileM, in double
void FarMergeCells(const std::vector<FarCell>& cells, const FarFrame& frame, std::vector<FarQuad>& out); // chunk c1b-far-merge implements it

constexpr float kFarTileOnM  = 310.0f; // m, hysteresis: tile activates when centre distance > this
constexpr float kFarTileOffM = 250.0f; // m, hysteresis: tile deactivates when centre distance < this

// Bake output (pure data, no GL). Main thread converts to GPU buffers.
struct FarMeshData {
    std::vector<float> pos;          // 3 floats per vertex (body-local minus tile anchor)
    std::vector<float> nrm;          // 3 floats per vertex (face normal)
    std::vector<float> sky;          // 2 floats per vertex (unused: 0,0)
    std::vector<unsigned char> col;  // 4 bytes per vertex (rgba)
};

struct FarTile { Int3 key{0,0,0}; bool farActive = false; bool ready = false; Mesh mesh{}; FarMeshData data; }; // mesh and data: main thread only

// (#5492) One section's cells and, once a bake job asked, their merged quads. Never changed after it is published: an edit
// replaces the touched sections' objects, so a job merges and bakes without the cache's lock.
struct FarSection { std::vector<FarCell> cells; std::once_flag once; std::vector<FarQuad> quads; };
using FarSectionCells = std::vector<std::pair<Int3, std::vector<FarCell>>>; // section key -> its cells (empty: drop it)

struct FarPlotState { uint64_t version = 0; std::unordered_set<Int3> tiles; FarFrame frame{}; uint64_t serial = 0; std::unordered_map<Int3, std::shared_ptr<FarSection>> sections; };

class FarTileCache {
public:
    std::unordered_map<Int3, FarTile> tiles; // main thread only
    const FarPlotState* plotState(uint32_t plotId) const; // main thread; nullptr when unknown
    void updateFrame(const Vector3& eyeRender, const std::vector<std::pair<Int3, Vector3>>& centresRender); // main thread: per-tile hysteresis
    Int3 tileOf(const DVec3& bodyLocal) const; // == FarTileOfD
    DVec3 tileAnchor(Int3 tile) const; // DVec3(tile.x * kFarTileM, tile.y * kFarTileM, tile.z * kFarTileM)
    void invalidatePlot(uint32_t plotId, uint64_t version, const FarFrame& frame, const std::vector<FarCell>& cells, const std::unordered_set<Int3>& tiles, std::unordered_set<Int3>& dirtyOut); // main thread: the whole plot as one section
    // (#5492) Main thread. full: `changed` is every section of the plot and replaces what was held (old and new `tiles` are
    // dirtied); else only those sections are replaced and only `changedTiles` (the tiles they reach) are dirtied.
    void updateSections(uint32_t plotId, uint64_t version, uint64_t serial, const FarFrame& frame, const std::unordered_set<Int3>& tiles, bool full,
                        FarSectionCells&& changed, const std::unordered_set<Int3>& changedTiles, std::unordered_set<Int3>& dirtyOut);
    void dropPlot(uint32_t plotId); // main thread: forget the plot's state and merge result
    void retireIfUnused(Int3 tile, const std::unordered_set<Int3>& usedTiles); // (#5601) main thread: erase a tile no remaining plot uses, so farUpdate stops re-baking it
    void bakeTile(Int3 tile, FarMeshData& out); // job thread: append every plot's quads that fall in `tile`
    std::atomic<long> cellsMerged{ 0 }; // (#5492) cells greedy-merged so far: tests read it
private:
    mutable std::mutex m;
    std::unordered_map<uint32_t, FarPlotState> plots;
};

void FarBakeTile(const std::vector<FarQuad>& quads, const FarFrame& frame, Int3 tile, FarMeshData& out); // pure, appends

// (#3564 B) The far tile's cull sphere: half the diagonal of a kFarTileM cube, the far-tile counterpart of
// kPlotSectionRadiusM (plots.h:362). The draw side (plots.cpp) culls a tile with it.
constexpr float kFarTileHalfDiagM = kFarTileM * 0.8660254f; // m

// (#3564 B) PlotSet's far passes. The spec puts them beside PlotSet::farUpdate in plots.h; plots.h is not one of this
// step's editable files, so they are free functions over the set, declared here and defined in plots.cpp. They are friends
// of PlotSet and read the private cache farUpdate keeps.
class PlotSet;
class Planetoid;
struct RenderContext;
void PlotSetFarDraw(const PlotSet& set, const Planetoid& body, const RenderContext& ctx);
void PlotSetFarDepth(const PlotSet& set, const Planetoid& body, const RenderContext& ctx);

#endif
