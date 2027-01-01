#ifndef S0SURFACE_H
#define S0SURFACE_H

// (#5756) The S0 spot's water surface, from its snapshot (through a Source, below): one quad per wet 1 m column (plus the dry bank columns beside
// them, whose ground hides it; at the edge on open ground the sheet goes on down under the ground, which cuts it) and a wall at each fall or rock step between two, drawn with the old water's program (water.vs, water.fs),
// which also leaves the old water out over the whole box. Drawn under S0 (s0world::DrawOn,
// #6014); the spot also with RAYLIBGAME_FALLS_DRAW=1 and S0 off. The geometry is CPU only and pure: the same snapshot gives the same vertices. The top supported water of a
// column, and (#6427) a cellar's water under its roof (s0snap::CellarColumn), drawn as a second layer that the depth test
// hides under the rock; no other layer under an overhang; falling water only as far as it starts a fall's sheet (Build's sheets).
// (#6025) The drawn surface is not the solved one near a front: it is smoothed over columns on level ground, so a step H there
// is drawn as a slope, up to 5/16 H off at a column's middle. A front's edge is drawn inside its column, as far in as the
// column's depth is of the depth behind it (full from kFrontFullM), so it moves with the depth and not a column at a time. Running water (kFrontStillMps) is drawn kFrontLeadM further on, on open ground: up to half a column past the solver's wet columns (per snapshot: nothing is
// blended between two). Queries, floating, the camera's under-water test and mass are the solver's: a boat in a front sits
// where the solved surface is, not the drawn one.

#include "dvec3.h"
#include "envflag.h"
#include "fallstrands.h"
#include "s0snapshot.h"

#include <raylib.h>
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

class PlanetField;
class TerrainDeltas;
class ChunkBatch;
class Planetoid;
struct RenderContext;
namespace s0world { struct View; }

namespace s0surface {

constexpr float kMinDepthM = 0.005f; // shallower water is not drawn (user, #3446: a film is drawn from about 0.5 cm)
constexpr float kShownFullM = 0.01f; // (#6340) from here up the water is drawn in full (water.fs fades it in under this)
constexpr float kJoinM = 0.5f;      // waters this near in height are one (a bank's level, a bend, a step's two waters)
// (#6025) Drawing only, all GUESS. Columns round a corner are one water across ground this level (s0surface.cpp joined).
constexpr float kGroundJoinM = 0.5f;
// How far under the drawn ground the sheet ends at the water's edge on open ground.
constexpr float kSinkM = 0.15f;
constexpr float kFrontThinM = 0.05f; // a front column this thin is as full as its depth over the depth behind it
constexpr float kFrontFullM = 0.25f; // one this deep is drawn to its far side, however deep the water behind
constexpr float kFrontLeadM = 0.5f;  // a running front is drawn this much further on
constexpr float kFloatM = 0.02f;     // a led point on a slope is at most this far over the ground
constexpr float kFrontStillMps = 0.05f, kFrontMovingMps = 0.3f; // no lead up to the first speed, all of it from the second
constexpr int kMaxColumns = 256;    // per side: the texture Floor fills (#5985: the walking window)
constexpr int kTile = 8;            // columns per side of a tile, drawn nearest first

// Box frame, metres. depth, velX, velY: the water round the corner.
struct Vertex {
    float x = 0, y = 0, z = 0;
    float nx = 0, ny = 0, nz = 1;
    float depth = 0, velX = 0, velY = 0;
    float velZ = 0; // only on the water hanging from a lip
    float under = 0; // (#6427) 1: a cellar's water: water.fs gives it no sky or sun light
};

// (#5985) What the surface pass and the falls (space/waterfalls.cpp) draw from: one published snapshot (bed, depth,
// velocity, drops, size) and where its box lies. It points into its filler's data: take it anew each frame.
struct Source {
    const s0snap::Snapshot* snap = nullptr;           // null: nothing to draw
    const std::vector<int64_t>* groundUm = nullptr;   // the drawn ground, as Build's; null: the snapshot's beds
    float radius = 0;                                 // the planet's: metres east and north are radius * (offset / along up)
    float floorRadius = 0;                            // the box floor's distance from the body's centre
    Vector3 east{}, north{}, up{};                    // body-local axes of the frame
    double originX = 0, originY = 0;                  // the box's column (0, 0) corner, m east and north of up's direction
    int64_t tick = 0;                                 // the snapshot's
    uint64_t generation = 0;                          // changes when the filler's data is another one's (ticks then restart)
    const std::vector<uint8_t>* loaded = nullptr;     // nx * ny, 0: not the filler's column, no surface, the old water stays; null: all are
};

// (#6014) The drawn ground in the frame's box, from the planet's density and these edits (may be null): for
// fallstrands::Build. Only reads both, so it runs on the window's job.
fallstrands::GroundAt DrawnGround(const Source& frame, std::shared_ptr<const PlanetField> field,
                                  std::shared_ptr<const TerrainDeltas> edits);

// (#6427) Each cellar column's roofM: the drawn ground's top over it. The solver's bed there is the roof rounded to whole
// layers, up to 1 m off what is drawn. Left NaN where none is found within a metre and a half of the bed.
void RoofTops(s0snap::Snapshot& s, const fallstrands::GroundAt& ground);

// The test spot's (s0spot::Active), its box centred on up; snap null without one. Main thread.
Source SpotSource();

// (#5985) The walking window's published snapshot (s0world::View) as the pass draws it, into `out`: a column the window does
// not simulate is dry on its ground, and the water counted under the window's floor is part of its column's depth.
void FillWindow(const s0world::View& v, s0snap::Snapshot& out);
// The columns of an nx x ny window the pass stands in for (Source::loaded): s0world::Cover's, the window less its outer
// ring, and of those the loaded ones (null: all).
std::vector<uint8_t> Covered(const std::vector<uint8_t>* loaded, int nx, int ny);
// (#5985) The window's mesh is built and packed on a worker job from a copy of the published snapshot, and uploaded by
// region tile (kTile x kTile region columns, so a window move keeps the tiles it still has): only the tiles that changed,
// at most kUploadBytes and about kUploadMs a frame. The mesh on screen stays until every tile of the next one is uploaded.
constexpr size_t kUploadBytes = 2u << 20; // GUESS
constexpr double kUploadMs = 1.5;         // GUESS: the pass stops uploading for the frame after this
constexpr float kFlatDepthM = 0.05f, kStillMps = 0.05f; // a tile this even and still is one quad (MergeFlat)

// (#5854) A window that comes on screen with none before it (a new world, a teleport) is drawn at the generated water's level
// and goes to S0's over kEaseS of sim time: the two differ by up to 0.45 m. Drawing only: queries, mass and saves are S0's.
// Not where the water has a real change (s0world::View::edited); one made during the ease ends it.
constexpr float kEaseS = 2.5f;
// `s` (FillWindow's) t of the way from the generated water to S0's: gen is the generated surface over the floor per column,
// NaN where there is none. Water the generated world has not got grows from its bed, water only it has sinks into it.
void Ease(s0snap::Snapshot& s, const std::vector<float>& gen, float t);

// (#5985) What the pass did with the window, for scenarios.
struct WindowStats {
    long frames = 0;                  // frames that drew it (EndFrame)
    long missed = 0;                  // passes where S0 answered for the body and the window could not be drawn
    long tiles = 0;                   // tiles of it that Pass::draw issued
    long uploads = 0;                 // rebuilds of its mesh that went on screen
    long workFrames = 0;              // frames in which the main thread copied a snapshot or uploaded
    double lastMs = 0, totalMs = 0, maxMs = 0; // main thread, of one such frame
    long submits = 0;                 // snapshots copied and given to the worker
    double submitMs = 0, totalSubmitMs = 0, maxSubmitMs = 0; // main thread, the copy and submit alone (in the above too)
    double buildMs = 0, maxBuildMs = 0;        // the worker's build and pack: the last, the worst
    double lastMB = 0, totalMB = 0;   // sent to the GPU for one rebuild: changed tiles and the floor texture
    double maxFrameMB = 0;            // the most in one frame
    size_t vertices = 0;              // of the mesh on screen
    size_t columns = 0;               // its columns with water drawn
    long changed = 0, kept = 0, merged = 0; // of its tiles: uploaded anew, as they were, one quad
    uint64_t generation = 0;          // of its source
    float ease = 1.0f;                // (#5854) of the mesh on screen: 0 the generated water's level, 1 S0's
};
const WindowStats& Window();
// (#5985) The falls of the window's mesh on screen, for space/waterfalls.cpp: the sheets that mesh was built with, over
// covered columns only, and its frame (src.snap: the size alone). sheets null: no window mesh.
struct Falls {
    Source src;
    const std::vector<fallstrands::Sheet>* sheets = nullptr;
    uint64_t serial = 0, body = 0; // another serial: another mesh; the Planetoid::id it is of
};
Falls WindowFalls();
// Once a frame, after the water passes: under s0world::DrawOn tells s0world (SetShown) whether the window was drawn.
void EndFrame();
inline bool gNoWindowTilesForTest = false; // a scenario's: the window's leave-out without its surface
inline bool gDumpShaftValues = EnvFlag("RAYLIBGAME_SHAFT_VALUES"); // print-only diagnostic; Build prints while it is set, nothing else changes.
inline bool gDumpShaftGrab = false; // one-shot: the next Build whose snapshot contains gDumpShaftI/gDumpShaftJ prints that footprint and clears it
inline int gDumpShaftI = -1, gDumpShaftJ = -1; // local column of the shaft's centre in the snapshot, -1: none

// Box metres to body-local (s0spot::Spot::At's inverse for the spot's).
DVec3 Local(const Source& src, float bx, float by, float bz);

struct Mesh { // not raylib's
    // nx * ny: bit 1 where a quad is drawn; not for water on a cliff's face (a fall's sheet draws it). (#6427) bit 2
    // where a cellar column's water is drawn
    std::vector<uint8_t> drawn;
    std::vector<float> ground;  // nx * ny: the drawn ground, m above the floor of the box
    // Triangles by tile (of kTile x kTile columns, by row): the tops, by column (j, then i), six vertices for a whole square,
    // 24 (eight round its middle) for a column at the water's edge on open ground, then six per wall.
    // Walls close each step between two neighbours' edges down to the lower one. Where a drop falls they end at the lip's
    // bed: the front of the lip's water, over which its sheet (fallstrands.h) hangs once it has landed.
    std::vector<Vertex> verts;
    int walls = 0;
    struct Tile {
        int first = 0, top = 0, walls = 0;    // verts[first ..]: top vertices, then walls * 6
        float x = 0, y = 0, z = 0;           // the middle of the columns with a top
        bool clipped = false;                // a top cut down to a cut column's water: not one quad (MergeFlat)
        int tx = 0, ty = 0;                  // region tile: its columns are [tx, tx + 1) * kTile of the region's, likewise ty
    };
    std::vector<Tile> tiles; // with something in them
};

// groundUm as fallstrands::Build's: water is drawn on the drawn ground, so the surface meets a fall's sheet at its lip.
// only: as Source::loaded, the columns that get geometry.
// (#6014) The surface bends down to each lip (fallstrands::LipBend). sheets (fallstrands::Build's of s), if given: the
// water goes on down each of them, so water.fs draws the fall's start as the river's, and their lips get no front wall.
// originX, originY: the region column of the box's column (0, 0), where the tiles' grid lies (#5985).
Mesh Build(const s0snap::Snapshot& s, const std::vector<int64_t>& groundUm, const std::vector<uint8_t>* only = nullptr,
           const std::vector<fallstrands::Sheet>* sheets = nullptr, int originX = 0, int originY = 0);
Mesh Build(const Source& src, const std::vector<fallstrands::Sheet>* sheets = nullptr); // src.snap not null

// (#5985) A tile that is flat, still and without walls or cut edges becomes one quad; beside a tile that is not, that side
// keeps its column corners (a fan round the middle), so there is no crack. Returns how many were merged.
int MergeFlat(Mesh& m, const s0snap::Snapshot& s);

// water.fs's s0Floor, kMaxColumns x kMaxColumns: the drawn ground less 0.5 m under each of the box's columns, wet or dry (S0
// decides where water is there), 1e9 past them. Old water over it is left out; water under it (a cave below the river) stays.
std::vector<float> Floor(const s0snap::Snapshot& s, const Mesh& m, const std::vector<uint8_t>* loaded = nullptr); // as Source's

// (#6196) water.fs's s0Edge, kMaxColumns x 8, a texel per column along each side of the box (west, east, south, north).
// Rows 0..3: the mean current speed (m/s) of the wet columns a little in from the edge, filled across the columns that have
// none. Rows 4..7: its weight, 1 where there are such columns, feathering to 0 away from them (0 on a dry side).
std::vector<float> EdgeSpeeds(const s0snap::Snapshot& s, const std::vector<uint8_t>* loaded = nullptr);

// The part of one water pass of one body that is S0's: the test spot's box, else (#5985) the walking window's. While it lives the water programs leave the old water out over the
// whole box; nothing is touched when there is nothing to draw (switch off, no spot or window, another body, a dry box).
class Pass {
public:
    Pass(const Planetoid& body, const RenderContext& ctx);
    ~Pass();
    Pass(const Pass&) = delete;
    Pass& operator=(const Pass&) = delete;
    // With the water material's program bound by batch: the tiles not drawn yet whose middle is within sqrt(d2) of the camera
    // (render space), nearest first. The stencil gives a pixel to the first water drawn there.
    void draw(const RenderContext& ctx, ChunkBatch& batch, float d2);
    bool window() const { return active && isWindow; } // it draws the walking window, and does its leave-out
    float nextDist2() const { return next < order.size() ? order[next].first : 3e38f; } // of the next tile; 3e38: none left

private:
    void hide(const RenderContext& ctx, int on) const;
    const Planetoid& body;
    const RenderContext& ctx;
    Source src; // of this pass
    bool active = false;
    bool isWindow = false;
    std::vector<std::pair<float, int>> order; // distance^2, tile; from next on not drawn yet
    size_t next = 0;
    Matrix model{};
};

} // namespace s0surface

#endif
