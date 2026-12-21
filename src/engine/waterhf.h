#ifndef WATERHF_H
#define WATERHF_H

// The height surface of near simulated water (#3451, phase 2 of #3449; design
// Z:\claude-media\notes\water\2026-12-10-gpu-water-surface-design-3449.md). With RAYLIBGAME_WATER_HF=1 and
// RAYLIBGAME_WATER_HF_DRAW=1 (both off by default; Fluid::SurfaceDrawOn) every tile of the fluid's tile store (fluid.cpp:
// one per brick with a simple column) is drawn as a 16 x 16 grid of quads, one per column of class simple, whose corner
// heights come from the four columns round each corner (resources/water_surface.vs, read from the tile buffer through
// a buffer texture), shaded by water.fs in the water pass. Columns of any other class, far water and generated water stay on
// the marched mesh, which in this phase still draws under the grid as well (the hand-over is phase 4).
//
// "Up" for a tile is its fluid site's up (the direction from the body's centre at the site's origin), which is the frame
// the solver levels water in. A site reaches 256 m, so at its edge that is 256 m / the body's radius off the local radial
// direction (0.24 degrees on a 60 km planet): the grid is as level as the simulation, not as the planet.

#include <raylib.h>
#include <cstdint>
#include <vector>

class Planetoid;
struct RenderContext;

namespace WaterHF {
    // Which corner rule draws (#3531). Default: the sheet rule (water_surface.vs sheetCorner): a corner is one height for
    // every column round it: the mean of the simple surfaces there (on a slope the sheet follows its bed, a pool is level),
    // the lip at a real drop (the lower column's quad closes it), run down onto a film or, where shallow, onto the ground
    // at a dry column. RAYLIBGAME_WATER_HF_JOIN=1: phase 2's rule (aroundCorner, the miplands join rule: two columns share a
    // corner only when the lower surface reaches the higher bed), kept for the A/B.
    bool JoinRuleOn();
    // The corner rule's C++ twin: the corner (kx, ky: 0 or 1 along the brick's +x, +y) of column `col` (x + 16 y) of tile
    // `tile`, read from `tiles` (the tile buffer's words, `capacity` tiles of Fluid::kTileWords). drawn: the column is of
    // class simple (else nothing is drawn for it). Heights in metres above the tile's brick floor; slope: rise per cell
    // along +x, +y; deep: mean depth; flow: mean current (m/s).
    struct Corner { bool drawn = false; float top = 0.0f, deep = 0.0f; Vector2 slope{}, flow{}; };
    // Phase 3 (#3452): with alpha < 1 the corner is the mix, by alpha, of the corner in the snapshot of a tick before (the
    // previous words of the tiles written in `tickNow`, the current ones of the others) and the current one.
    Corner CornerAt(const uint32_t* tiles, int capacity, int tile, int col, int kx, int ky, float cellSize, bool joinRule = false, uint32_t tickNow = 0, float alpha = 1.0f);

    // The water pass, before the body's chunk water (under the pass's stencil the first water fragment claims a pixel, so
    // the grid shows where both draw): the body's tiles within range, nearest first. Needs ctx.waterSurfaceShader.
    void Draw(const Planetoid& body, const RenderContext& ctx, const float sunOccluder[4]);
    // Phase 4 (#3453): the same draw in pieces, so the tiles and the chunks' water claim pixels in one nearest-first order
    // (world.cpp drawTransparent). Prepare works the body's tiles in range and view out, nearest first, and returns their count
    // (0: nothing to draw, the buffer cannot be a texture, or no shader); TileDist2 is tile i's squared distance (render space) to
    // the camera; DrawTiles draws tiles [first, last) with the shader and buffer set up each call (it leaves no shader enabled).
    // HandOverRange: the distance (m) within which a tile is drawn.
    int Prepare(const Planetoid& body, const RenderContext& ctx);
    float TileDist2(int i);
    void DrawTiles(const Planetoid& body, const RenderContext& ctx, const float sunOccluder[4], int first, int last);
    float HandOverRange();
    // Tests (#3453): draw only the nearest `n` tiles (a store that ran out of tiles, in effect; -1: all), and what the hand-over
    // did: frames it ran, chunk water draws that held their flagged surface back (each drawn again in the second pass) and
    // tiles drawn among the chunks.
    void SetTileLimit(int n);
    struct HandOverCounts { long long frames = 0, held = 0, tiles = 0; };
    HandOverCounts GetHandOverCounts();
    void NoteHandOver(int held, int tiles); // world.cpp, once a frame the hand-over ran
    struct Totals { long long frames = 0, tiles = 0, vertices = 0; int rangeMetres = 0; }; // Draw calls that drew, tiles and vertices submitted since the start
    Totals GetTotals();

    // Tests (scenario water/height-surface): every tile of `body` is drawn once into a transform feedback buffer with the
    // real vertex shader, read back, and compared with CornerAt over the downloaded tile buffer. Main thread, GL.
    struct Probe {
        bool ran = false;                  // the tiles were drawn and read back
        int tiles = 0, columns = 0, vertices = 0; // tiles read, their simple columns, the vertices compared
        int drawnDiffers = 0;              // columns the shader drew and the twin did not, or the reverse
        float maxTwinDiff = 0.0f;          // m: the largest difference between a drawn corner height and the twin's
        float maxTwinSlopeDiff = 0.0f;     // the same for the normal (the largest component difference of the unit normals)
        int outOfRange = 0;                // drawn corners over 1 mm outside [lowest, highest] simple surface round the corner
        // Adjacent simple columns of one kind (+x and +y neighbours; the neighbour may be in the tile beside, over or under):
        int joinedPairs = 0, joinedBorderPairs = 0; // fully joined (the lower surface reaches the higher bed) / of those, across a brick border
        float maxJoinedStep = 0.0f;        // m: the largest height step at a corner two joined columns share
        int openPairs = 0, openBorderPairs = 0; // not fully joined by that test (a slope, a shore, a pour, a drop) / across a brick border
        float maxOpenStep = 0.0f;          // m: the largest step at their shared corners (nothing under the sheet rule; the join rule's terraces)
        int dropPairs = 0;                 // of the open pairs, real drops: the lower surface over a cell under the higher bed
        float maxDropStep = 0.0f;          // m: the largest step at a corner the two sides of a drop share (closed: nothing)
        float maxDrop = 0.0f;              // m: the highest such drop (surface to surface)
        // Drawn corners of a thin sheet on a slope (body-local): all four columns round the corner simple or a film, at
        // least two simple and none deeper than 8 cm, their surfaces at least 2 cm apart, no real drop between two of
        // them. For the caller to hold against the terrain under them.
        std::vector<Vector3> sheetCorners;
        // The columns whose centre lies within `radius` of `centre` (body-local): their corners' heights along the site's up
        // over `centre` (m), and the largest tilt of a corner normal from the site's up (degrees).
        int regionColumns = 0;
        float regionMin = 0.0f, regionMax = 0.0f, regionMean = 0.0f, regionMaxTilt = 0.0f;
        // Phase 3 (#3452): with keepTops, every drawn corner's height by tile * 1024 + column * 4 + ky * 2 + kx (NaN: not
        // drawn); `tick` is the tick the tiles were read in (Fluid::SurfaceBlend). At a blend alpha under 1 only the twin
        // comparison (maxTwinDiff, maxTwinSlopeDiff, drawnDiffers) and the tops are filled: the shape checks are of the
        // current snapshot.
        std::vector<float> tops;
        uint32_t tick = 0;
    };
    // alpha: the blend the corners are drawn at (1: the current snapshot, whatever the switch says; the drawing's own alpha is
    // Fluid::SurfaceBlend's); keepTops: fill Probe::tops.
    Probe RunProbe(const Planetoid& body, Vector3 centre, float radius, float alpha = 1.0f, bool keepTops = false);
}

#endif
