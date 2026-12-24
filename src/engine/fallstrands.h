#ifndef FALLSTRANDS_H
#define FALLSTRANDS_H

// (#5756) Geometry of S0's falls from its snapshot, for the old waterfall sheet's material: CPU only, no GL. Drawing only
// shows the simulated water: a face with full flow is as wide as the face and joins its full neighbours in one sheet, a
// face with less (#6033) is a strip of its own, as wide as Share of its flow. Each follows its face's water down every
// step under it, and only once it has reached the bottom. Vertices are in the snapshot's box frame, metres.

#include "s0snapshot.h"

#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <utility>
#include <vector>

namespace fallstrands {

constexpr int kRows = 24;              // sheet segments from lip to foot
constexpr float kOverlapM = 0.4f;      // the sheet starts this far behind the lip, over its water
constexpr float kMaxLeanM = 0.5f;      // drawn lean away from a lip face: the foot stays in S0's landing column
constexpr int kStepColumns = 4;        // a lower step's lip is looked for this far downstream of a landing
constexpr float kStepTolM = 0.75f;     // and its water may stand this far over the water landing on it
constexpr float kRunM = 1.0f;          // neighbouring lips at heights this near are one run
constexpr int64_t kHoldTicks = 40;     // a fall that has landed stays drawn over a shorter gap in the water below it
constexpr float kDropStepM = 1.0f;     // ground this far under a landing is another step (s0spot's drop threshold)

struct Vertex {
    float x = 0, y = 0, z = 0;
};

// (#6033) How much of a full sheet a face with flow q (m^2/s) draws, 0..1: its share of the face's width, and what
// waterfall.fs takes its opacity and whiteness from.
constexpr float kFullQ = 0.2f;    // GUESS: from here the whole face
constexpr float kShareExp = 0.6f; // GUESS
constexpr float kSmoothS = 0.3f;  // q is smoothed over about this long
inline float Share(float q) { return q >= kFullQ ? 1.0f : q > 0 ? std::pow(q / kFullQ, kShareExp) : 0.0f; }

// (#6014) The drawn bend of a river down to a lip, the same for the surface (s0surface.h) and the sheets: metres the water
// is drawn below its level, behindM before the lip face. Drawing only. Linear between columns, as the surface's quads are.
constexpr float kBendM = 2.0f;      // GUESS: the bend starts this far before the lip
constexpr float kBendMaxM = 0.25f;  // GUESS: most it drops, at the lip
constexpr float kBendShare = 0.5f;  // GUESS: and at most this share of the lip's depth: never into the bed
inline float LipBend(float behindM, float lipDepthM, float cellM) {
    const float most = kBendShare * lipDepthM < kBendMaxM ? kBendShare * lipDepthM : kBendMaxM;
    const auto at = [&](int n) { const float left = 1.0f - n * cellM / kBendM; return left > 0 ? most * left * left : 0.0f; };
    const float x = behindM > 0 ? behindM / cellM : 0.0f;
    const int n = (int)x;
    return at(n) + (x - n) * (at(n + 1) - at(n));
}

// A lip face: column (i, j) and s0snap's face.
inline uint32_t LipKey(int i, int j, int face) { return (uint32_t)face << 28 | (uint32_t)j << 14 | (uint32_t)i; }

// What drawing adds to a water height over the solver's bed bedM: water lies on the drawn ground, up to cell / 8 off that
// bed (swe::SnapBedUm). In full up to 0.25 m of water, nothing from 1 m on, so that a still lake is flat. The sheets here
// and the surface (s0surface.h) both use it, so they meet.
inline float DrawnLift(float groundM, float bedM, float depthM) {
    const float thin = (1.0f - depthM) / 0.75f;
    return (thin < 0 ? 0 : thin > 1 ? 1 : thin) * (groundM - bedM);
}

struct Sheet {
    uint8_t face = s0snap::kWest; // the lip faces' direction
    int faces = 0;                // wet lip faces side by side
    float share = 1;              // Share of the flow; under 1 only for a sheet of one face
    // (kRows + 1) rows, faces + 1 vertices each, lower x or y first: v[r * (faces + 1) + k]. Row 0 lies kOverlapM behind
    // the lip, row 1 on the lip, the last on the foot.
    std::vector<Vertex> v;
    std::vector<Vertex> n;        // as v: unit normals, up on the river and downstream on the hanging part
    std::vector<float> fallen;    // as v: metres fallen so far
    std::vector<float> depth, velX, velY; // faces + 1: the lip columns' water
    std::vector<std::pair<int, int>> lipColumn; // faces: (i, j) of the top lip
    std::vector<uint32_t> lips;   // LipKey of every face the sheet hangs from, lower steps too
    float widthM = 0, dropM = 0;  // faces * cellM * share; mean fall from lip to foot
    Vertex foot;                  // the middle of the foot row
};

// A point of one column's path: flow = metres along the face's axis (x for west and east faces), z up.
struct Point {
    float flow = 0, z = 0, fallen = 0;
};
using Path = std::array<Point, kRows + 1>;

// The lip faces that have landed: (face, column) -> the last tick the water under it reached the bottom, and the path it
// took then, which is drawn while it is held. One per spot.
struct Fall {
    int64_t tick = 0;
    Path path{};
    std::vector<uint32_t> lips{};
    float q = 0;       // the top lip's flow, smoothed
    int64_t qTick = 0; // when
};
using Landed = std::map<uint32_t, Fall>;

// groundUm (nx * ny, um above the box floor) is the drawn ground, for DrawnLift. Empty: the
// snapshot's beds are the drawn ground. landed is updated; a face that has gone dry is forgotten at once.
std::vector<Sheet> Build(const s0snap::Snapshot& s, const std::vector<int64_t>& groundUm, Landed& landed);

// Whether the sheets show the river record's fall with its lip at box (x, y), so its old sheet is not drawn too: the lip
// is over the box, and a sheet starts within reach m of it and ends below midZ, the fall's mid height.
bool ShowsFall(const s0snap::Snapshot& s, const std::vector<Sheet>& sheets, float x, float y, float reach, float midZ);

} // namespace fallstrands

#endif
