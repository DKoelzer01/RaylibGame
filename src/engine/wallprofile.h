#ifndef WALLPROFILE_H
#define WALLPROFILE_H

// (#2527, #2516 step 3) One valley wall profile by rock, built outward from the valley floor edge through the beds at each
// height. PlanetField::elevation() cuts with it under RAYLIBGAME_VALLEY_ROCK=1 (off by default). Design:
// claude-media/notes/terrain/2026-12-22-step3-design.md. Every angle and size is a GUESS.
// The profile reads a list of beds only, never a rock column: Wall_Beds is the one function that makes the list, so rock
// sequences (rockseq.h) can replace it without touching the profile. det:: maths only: the CPU's node heights are the GPU's.
#include "strata.h"

struct WallBed {
    RockType rock;  // what stands where the bed is resistant
    float top;      // m: the bed's top, the ground's height datum (a bed starts at the one below's top)
    float hardness; // 0..1 (Strata_Hardness)
    float soft = 0.0f;   // 0..1: how far the face and ledge are blended to plain soft rock's (a bed near its hard/soft edge)
    bool joined = false; // the next entry is the same bed (a marble foot): no ledge between them
};

// The beds of column c from floorY up to the first top at or above topY (m), lowest first. hScale: metres per strata
// height unit (PlanetField::strataHeightScale). Returns how many (<= cap; a full list's last bed is stretched to topY).
// topY MUST be at or above every uncut ground height the profile will cut: up to the list's top the cut does not depend
// on where the list ends. Without rock sequences, tops, faces and ledges are averaged over hardShare +- 12 of 255, so a
// bed turning resistant between neighbouring columns moves the wall a little at a time. A province border still steps.
int Wall_Beds(const RockColumn& c, float floorY, float topY, float hScale, unsigned int seed, WallBed* out, int cap);

// Degrees from horizontal of a bed's face: cemented hard rock 80-87 (weakened 55-80), siltstone and plain soft rock 50-60,
// shale 35.
float Wall_FaceAngle(RockType rock, float hardness);

constexpr float kWallTalusDeg = 35.0f;

// The wall as a polyline: x out from the floor edge, y above the floor, both never decreasing. Flat steps are ledges.
struct WallProfile {
    static constexpr int kMax = 128;
    int n = 0;
    float x[kMax] = {}, y[kMax] = {};
    float topSlope = 0.0f; // rise per metre beyond the last point (the top bed's face goes on)
    float top = 0.0f;      // m above the floor: the beds' top, the highest ground Wall_Cut may be asked to cut
};

// height: the wall's full height (m), which sizes the talus apron only. talus: 0 none (the river runs against the wall)
// .. 1 a full apron. Continuous in floorY, height, talus and the beds' tops.
WallProfile Wall_Build(const WallBed* beds, int count, float floorY, float height, float talus);
// m above the floor at x m out from the floor edge (0 on the floor).
float Wall_HeightAt(const WallProfile& p, float x);
// How far the wall cuts ground at h (m): never below the floor and never raising it, so never above the uncut ground.
// h must be at most floorY + p.top (asserted): build the beds with topY at or above the ground.
float Wall_Cut(const WallProfile& p, float h, float floorY, float x);

// The joint planes' notches and buttresses: m the floor edge stands further out at surface point s (m), 0 up to 3-8 m by
// the wall's height (0 under 4 m). Subtract from the distance past the floor edge: x = dist - floorEdge - offset. Only
// outward, so the floor and the water on it never narrow.
float Wall_JointOffset(Vector3 s, float height, unsigned int seed);
// Its two factors, so that a ground sample works out the planes once for every river piece near: amplitude x block (0..1).
float Wall_JointAmp(float height);
float Wall_JointBlock(Vector3 s, unsigned int seed);

// One river piece's valley with rock walls: a flat floor out to floorEdge at floorY, the profile beyond it, and a cap on
// what may be cut, so that the profile ends without a step. The cap is the depth today's valley may cut, fading to
// nothing at `reach`, which lies 2 caps or more past the floor edge: the fade adds 0.75 m per m at most.
struct WallValley { float floorY, floorEdge, reach, depth, talus; }; // m, but talus 0..1
// What a bed's face needs that does not depend on the floor, worked out once when the bed list is made (det::Tanf per
// bed and river piece was most of the cost): its rise per m, and 0..1 how much of a ledge is on it.
struct WallFace { float slope = 0.0f, ledge = 0.0f; };
void Wall_Faces(const WallBed* beds, int count, WallFace* out);
// Wall_HeightAt(Wall_Build(...), x), or `over` where that is over or higher: the beds are walked only as far as x and
// `over` need, and no polyline is made.
float Wall_RiseAt(const WallBed* beds, const WallFace* faces, int count, float floorY, float height, float talus, float x, float over);
constexpr float kWallReach = 170.0f; // m from the centre line, inside forEachPieceNear's 175
// rim, depth, floorShare: the valley's shape (PlanetErosion::ValleyShape); half: the river's half width. The floor runs at
// least bankReach past the channel (RiverNetwork::kBankReach): the channel's carve ends there, and a wall standing
// nearer was cut off straight down at the carve's edge.
WallValley Wall_Valley(float floorY, float rim, float depth, float floorShare, float half, float bankReach);
// A plunge pool's round floor, dist measured from the pool's centre: flat out to where its carve ends, walls beyond.
WallValley Wall_Pool(float floorY, float poolR, float depth, float bankReach);
float Wall_CapAt(const WallValley& v, float dist); // m the valley may cut at dist m from the centre line
// How far the wall cuts ground at h, dist m from the centre line. joint: Wall_JointBlock at the point. Never below the
// floor, never raising, never over Wall_CapAt. beds: from v.floorY or lower, up.
float Wall_ValleyCut(const WallValley& v, const WallBed* beds, const WallFace* faces, int count, float h, float dist, float joint);

// The 16 m column cells whose bed lists a sample at surface point s blends, and their weights (sum 1): its own cell alone,
// but within kWallBlend m of a cell face also the neighbour across it, half and half on the face itself. Without it the
// walls stepped wherever the next cell's beds stood higher. Returns how many (1..8).
constexpr float kWallCell = 16.0f, kWallBlend = 4.0f;
struct WallTap { int x, y, z; float w; };
int Wall_Taps(Vector3 s, WallTap (&out)[8]);

#endif
