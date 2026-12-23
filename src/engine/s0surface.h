#ifndef S0SURFACE_H
#define S0SURFACE_H

// (#5756) The S0 spot's water surface, from its snapshot: one quad per wet 1 m column (plus the dry bank columns beside
// them, whose ground hides it) and a wall at each step between two, drawn with the old water's program (water.vs, water.fs), which also leaves the old water
// out over those columns. With RAYLIBGAME_WATER_S0=1 (no spot without it) and RAYLIBGAME_FALLS_DRAW=1, both off by
// default. The geometry is CPU only and pure: the same snapshot gives the same vertices. The top supported water of a
// column only: no second layer under an overhang, no falling water (fallstrands.h).

#include "s0snapshot.h"

#include <array>
#include <cstdint>
#include <vector>

class ChunkBatch;
class Planetoid;
struct RenderContext;

namespace s0surface {

constexpr float kMinDepthM = 0.02f; // shallower water is not drawn (as the old water's kSkin)
constexpr float kJoinM = 0.5f;      // columns round a corner share its height if their surfaces are this near
constexpr int kMaxColumns = 128;    // per side: what water.fs's mask holds
constexpr int kTile = 8;            // columns per side of a tile of Low: water.fs's s0Low holds 16 x 16 of them
constexpr int kTiles = kMaxColumns / kTile;
constexpr float kThinM = 0.25f, kDeepM = 1.0f; // the drawn ground's offset from the solver's bed carries the surface up to
                                               // kThinM of water and fades out to kDeepM, so that a still lake is flat

// Box frame, metres. depth, velX, velY: the water round the corner.
struct Vertex {
    float x = 0, y = 0, z = 0;
    float nx = 0, ny = 0, nz = 1;
    float depth = 0, velX = 0, velY = 0;
};

struct Mesh {
    std::vector<uint8_t> drawn; // nx * ny: 1 where a quad is drawn
    std::vector<float> ground;  // nx * ny: the drawn ground, m above the floor of the box
    // Triangles: six per drawn column, by j, then i; then six per wall, which closes the step between two neighbours'
    // edges down to the lower one. A step that a drop falls over has none: its sheet (fallstrands.h) is drawn there.
    std::vector<Vertex> verts;
    int walls = 0;
};

// groundUm as fallstrands::Build's: water is drawn on the drawn ground, so the surface meets a fall's sheet at its lip.
Mesh Build(const s0snap::Snapshot& s, const std::vector<int64_t>& groundUm);

// water.fs's s0Wet: a row of the box is four ints, bit x & 31 of int x >> 5.
std::vector<int> Mask(const s0snap::Snapshot& s, const Mesh& m);

// water.fs's s0Low: per tile of kTile x kTile columns (row * kTiles + column) the lowest drawn ground under its drawn
// columns, less 0.5 m. Old water lower than that (a cave under the river) stays. 1e9 where nothing is drawn.
std::array<float, kTiles * kTiles> Low(const s0snap::Snapshot& s, const Mesh& m);

// The part of one water pass of one body that is S0's. While it lives the water programs leave the old water out over the
// drawn columns; nothing is touched when there is nothing to draw (switch off, no spot, another body, a dry box).
class Pass {
public:
    Pass(const Planetoid& body, const RenderContext& ctx);
    ~Pass();
    Pass(const Pass&) = delete;
    Pass& operator=(const Pass&) = delete;
    bool pending() const { return todo; }
    float dist2() const { return d2; } // from the camera to the surface's bounds, render space
    // With the water material's program bound by batch. Draws once.
    void draw(const RenderContext& ctx, ChunkBatch& batch);

private:
    void hide(const RenderContext& ctx, int on) const;
    const Planetoid& body;
    const RenderContext& ctx;
    bool todo = false, active = false;
    float d2 = 0;
};

} // namespace s0surface

#endif
