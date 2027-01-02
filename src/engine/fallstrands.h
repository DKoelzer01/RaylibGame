#ifndef FALLSTRANDS_H
#define FALLSTRANDS_H

// (#5756) Geometry of S0's falls from its snapshot, for the old waterfall sheet's material: CPU only, no GL. Drawing only
// shows the simulated water: one sheet per contiguous run of wet lip faces, as wide as those faces, following each face's
// water down every step under it, and only once it has reached the bottom. Vertices are in the snapshot's box frame,
// metres. No smoothing of q over time.

#include "s0snapshot.h"

#include <array>
#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <map>
#include <set>
#include <utility>
#include <vector>

namespace fallstrands {

constexpr int kRows = 24;              // sheet segments from lip to foot
constexpr float kOverlapM = 0.4f;      // the sheet starts this far behind the lip, over its water
constexpr float kMaxLeanM = 0.5f;      // the most the lip's speed throws the upper sheet away from its face
// (#5985) The drawn ground under a lip is no vertical face: it slopes out from the face over about a column (measured on
// a 6.9 m fall: 0 m out at the lip, 0.9 m at the foot). The sheet stands at least this many columns out at each step's
// foot, in proportion on the way down, so that the ground does not cover its lower part. No more than 1: the foot stays
// by the landing column, whose water it ends on (the pool may be lower a column further on).
constexpr float kWallRun = 1.0f;
constexpr int kStepColumns = 4;        // a lower step's lip is looked for this far downstream of a landing
constexpr float kStepTolM = 0.75f;     // and its water may stand this far over the water landing on it
constexpr float kRunM = 1.0f;          // neighbouring lips at heights this near are one run
constexpr int64_t kHoldTicks = 40;     // a fall that has landed stays drawn over a shorter gap in the water below it
constexpr float kDropStepM = 1.0f;     // ground this far under a landing is another step (s0spot's drop threshold)

constexpr float kTrickleLimitQ = 0.05f; // (#6782) m^2/s: at and above this a lip is a drop (s0spot::kDropQ); below it a trickle
constexpr float kStreakMinShare = 0.15f; // (#6782) a trickle's streak is at least this share of a face's width, at q -> 0
// (#6782) A trickle's streak width for flow q (m^2/s) on a face of cellM metres: grows with q, and at
// kTrickleLimitQ equals cellM, the width Build gives one wet face, so a flow crossing the limit has no jump.
inline float StreakWidthM(float q, float cellM) {
    const float t = std::clamp(q / kTrickleLimitQ, 0.0f, 1.0f);
    return cellM * (kStreakMinShare + (1.0f - kStreakMinShare) * std::sqrt(t));
}
// (#6033) Trial, off unless RAYLIBGAME_FALL_TRIAL=1: the sheet as white streams with gaps (waterfall.fs). The river's own
// water (s0surface) runs on under it only to kTrialApronM fallen past the lip; below that the gaps show what is behind.
inline std::atomic<int> gTrialForce{ -1 }; // -1: the switch; 0, 1: a scenario's off and on in one run
inline bool TrialOn() {
    static const bool on = getenv("RAYLIBGAME_FALL_TRIAL") && getenv("RAYLIBGAME_FALL_TRIAL")[0] == '1';
    const int force = gTrialForce.load();
    return force >= 0 ? force != 0 : on;
}
constexpr float kTrialApronM = 0.25f; // GUESS: metres fallen the river runs on under the sheet, in the trial; longer, its end showed as a line
constexpr float kTrialLipMps = 2.2f; // GUESS: and the trial's lip is rounded as water leaving at this speed (kLipMps)
constexpr float kTrialMinQ = 0.2f;      // GUESS: m^2/s; a thinner flow has no strands yet and keeps the old look
constexpr float kTrialMinWidthM = 1.5f; // GUESS: and so does a sheet one column wide
// GUESS: columns from a trial sheet's side over which the river's run past the lip (s0surface.h) comes up from nothing
constexpr float kTrialApronEndColumns = 2.0f;

struct Vertex {
    float x = 0, y = 0, z = 0;
};

// (#6014) The drawn ground at box (x, y): its height between zLo and zHi, m above the box floor (zLo: air all the way, zHi:
// solid at the top). Build asks it along every lip face, so that a sheet follows the real wall: finer than a column, and
// so that the sheet stands past kWallRun where the wall slopes or bulges further out (never closer than kWallRun's line).
// The wall ends where the ground first drops under the water, at most kProfileM out; a lower step's lip still bounds it.
using GroundAt = std::function<float(float x, float y, float zLo, float zHi)>;
constexpr float kProfileStepM = 0.25f; // the drawn ground's finest cell (voxel.h)
constexpr float kProfileM = 3.0f;      // GUESS: the furthest a wall is followed out
constexpr float kClearM = 0.1f;        // the sheet stands this far out from where the ground ends
constexpr float kLipMps = 1.5f;        // GUESS: the lip is rounded at least as water leaving at this speed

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

// (#6014) The outer part of a sheet's width, m from each side, that waterfall.fs cuts ragged (the same numbers as its
// `zone`). The water drawn under the sheet (s0surface.h) stands that far in, so that the cut shows what is behind.
inline float SideCutM(float widthM) {
    const float m = 0.09f * widthM;
    return m < 0.3f ? 0.3f : m > 1.5f ? 1.5f : m;
}
constexpr float kSideCutFromM = 1.5f; // GUESS: metres fallen until the water under has stood all the way in

// (#6014) The foam band at the foot: its rows, metres out from the foot line. A row's height is the higher of the foot and
// the water drawn there (the pool may stand over the column the fall lands in, and hides what lies under it), up to
// kBandRiseM over the foot: the lip's water above a low step is not the pool.
constexpr std::array<float, 4> kBandAtM = { -0.35f, 0.7f, 1.7f, 2.8f }; // as waterfall.fs: 0.35 behind the foot line
constexpr float kBandRiseM = 0.8f; // GUESS

struct Sheet {
    uint8_t face = s0snap::kWest; // the lip faces' direction
    int faces = 0;                // wet lip faces side by side: the sheet is that many columns wide
    // (kRows + 1) rows, faces + 1 vertices each, lower x or y first: v[r * (faces + 1) + k]. Row 0 lies kOverlapM behind
    // the lip, row 1 on the lip, the last on the foot.
    std::vector<Vertex> v;
    std::vector<Vertex> n;        // as v: unit normals, up on the river and downstream on the hanging part
    std::vector<float> fallen;    // as v: metres fallen so far
    std::vector<float> depth, velX, velY; // faces + 1: the lip columns' water
    std::vector<std::pair<int, int>> lipColumn; // faces: (i, j) of the top lip
    std::vector<uint32_t> lips;   // LipKey of every face the sheet hangs from, lower steps too
    float widthM = 0, dropM = 0;  // faces * cellM; mean fall from lip to foot
    std::vector<float> band;      // (faces + 1) * kBandAtM.size(), by distance out then edge: the foam band's heights
    Vertex foot;                  // the middle of the foot row
    // (#6033) Trial: a side face (at right angles) of a lip that a trial sheet already hangs from. Neither it nor the water under it is drawn.
    bool covered = false;
};

// (#6033) Whether this sheet is drawn the trial's way: the switch, and a flow strong and wide enough for strands.
inline bool TrialSheet(const Sheet& sh) {
    if (!TrialOn() || sh.widthM < kTrialMinWidthM || sh.depth.empty()) return false;
    const std::vector<float>& v = sh.face == s0snap::kWest || sh.face == s0snap::kEast ? sh.velX : sh.velY;
    float q = 0;
    for (size_t k = 0; k < sh.depth.size(); ++k) q += sh.depth[k] * (v[k] < 0 ? -v[k] : v[k]);
    return q >= kTrialMinQ * (float)sh.depth.size();
}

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
};
using Landed = std::map<uint32_t, Fall>;

// (#6074) The side of a trench cut into a pond's bank: a short step down into standing water with water standing over
// that water again across it. The surface draws it as a slope (s0surface.h), with no sheet and no wall. A fall with
// nothing across its pool (a weir, a dam's overflow) keeps both. Drawing only.
constexpr float kPoolM = 0.5f;      // GUESS: water this deep is standing water to fall into
constexpr float kShortFallM = 2.8f; // GUESS: most the upper water stands over it
constexpr int kSlotColumns = 6;     // GUESS: the far bank is looked for this far past the column below the step
constexpr float kBankM = 0.5f;      // GUESS: and its water stands more than this over the pool
// From the water of column (i, j) down into that of its west, east, south or north neighbour (li, lj).
bool SlopeStep(const s0snap::Snapshot& s, int i, int j, int li, int lj);
// The LipKeys of the drops that are such a step and no part of a path of several steps: the one list for sheets and surface.
std::set<uint32_t> Slopes(const s0snap::Snapshot& s);

// (#5985) The box is now di columns east and dj north of where it was (same floor), nx x ny of cellM: the falls kept in
// `landed` move with it. Dropped: those with a lip that left the box, and those from after `tick` (another count's).
void Move(Landed& landed, int di, int dj, float cellM, int nx, int ny, int64_t tick);

// groundUm (nx * ny, um above the box floor) is the drawn ground, for DrawnLift. Empty: the
// snapshot's beds are the drawn ground. landed is updated; a face that has gone dry is forgotten at once.
// ground, if given: a wall further out than kWallRun is followed by it (GroundAt).
// only (nx * ny), if given: a face whose top lip column is 0 there gets no sheet; the others of its fall keep theirs.
std::vector<Sheet> Build(const s0snap::Snapshot& s, const std::vector<int64_t>& groundUm, Landed& landed,
                         const std::vector<uint8_t>* only = nullptr, const GroundAt* ground = nullptr);

// (#6782) One narrow streak Sheet (faces == 1, widthM = StreakWidthM) per wet trickle that has landed, trial only:
// empty when TrialOn() is false. Single step only, no multi-step chain, no landed hold. groundUm as Build's.
// ground, if given, is ignored (the streak follows the kWallRun line, as without a ground callback).
std::vector<Sheet> TrickleSheets(const s0snap::Snapshot& s, const std::vector<int64_t>& groundUm,
                                 const GroundAt* ground = nullptr, const std::vector<uint8_t>* only = nullptr,
                                 int originX = 0, int originY = 0);

} // namespace fallstrands

#endif
