#ifndef BAKEDPREVIEW_FORMAT_H
#define BAKEDPREVIEW_FORMAT_H

// (#2516) The file between the offline terrain stack (stacksim --export writes it) and the preview world
// (--baked-preview reads it). Plain records, little endian; nothing here knows a layer, a game type or raylib.
// Places are stack metres (x east, y north), heights mm over sea level.
//
//   Header
//   seqSteps x seqTall bytes          the bed table: rock of a layered column, by sequence and metre of height over its bed
//   grids x { Grid, then w*h int32 height, w*h int32 water level (kNoLevel), w*h int32 bed, w*h uint8 seq, w*h int8 massive }
//   gaps x Gap                        a cavity [lo, hi) in one column of the last (finest) grid
//   segments x Segment                the passage's route (axis on its floor), for walking and probing
//   points x Point                    named places of the walk
//   bricks x Brick                    0.5 m samples of the passage's air and of loose rock (the mouth's fallen blocks)

#include <cstdint>

namespace bakedfile {

constexpr uint32_t kMagic = 0x50424752u; // "RGBP"
constexpr uint32_t kVersion = 2;
constexpr int32_t kNoLevel = INT32_MIN;

struct Header {
    uint32_t magic = kMagic, version = kVersion;
    uint64_t seed = 0;
    int32_t originX = 0, originY = 0; // the stack place laid on the preview's spawn direction, m
    int32_t seqSteps = 0, seqTall = 0;
    int32_t grids = 0, gaps = 0, segments = 0, points = 0, bricks = 0;
};
struct Grid { int32_t x0, y0, cell, w, h; };         // coarsest first; node (i, j) at (x0 + i cell, y0 + j cell)
struct Gap { int32_t i, j, lo, hi; };                // node of the last grid; mm
struct Segment { float ax, ay, az, bx, by, bz, r; }; // m; z: the floor
struct Point { char name[16]; float x, y, z, lx, ly, lz; }; // a place to stand (z: floor) and what to look at

// 8 x 8 x 8 samples; node (i, j, k) at ((8 x + i), (8 y + j), (8 z + k)) * kBrickStep m, index (k*8 + j)*8 + i. Values in
// 1/16 m, > 0 inside: `air` is cut out of the ground, `solid` is rock added to it. A node without a brick is outside both.
constexpr double kBrickStep = 0.5;
struct Brick { int32_t x, y, z; int8_t air[512], solid[512]; };

// Rock numbers in the bed table and `massive` (-1: layered): the game's RockType.
enum : int8_t { kLayered = -1 };

} // namespace bakedfile

#endif // BAKEDPREVIEW_FORMAT_H
