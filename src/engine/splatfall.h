#ifndef SPLATFALL_H
#define SPLATFALL_H

// (#6033) S0's falls as Gaussian splats, prototype. One motion rule for every flow: a point is a parcel of water with the
// lip's speed and film thickness, pulled by gravity, held to the drawn rock by an acceleration ~ 1 / thickness. No modes.
// This header's Step is the rule; resources/compute/splatfall.comp mirrors it (keep the two alike). Points carry no mass
// and are never read back into S0. Off unless RAYLIBGAME_FALL_SPLATS=low|high (or 1|2); needs RAYLIBGAME_FALLS_DRAW=1.
// Coordinates are the S0 snapshot's box frame: x east, y north, z up, metres.

#include <cstdint>
#include <functional>
#include <vector>

class Scene;

namespace splatfall {

constexpr float kGravity = 9.81f;
constexpr float kSkinM = 0.03f;    // a point is kept this far off the rock
constexpr float kWetM = 0.15f;     // GUESS: adhesion and friction fade out to nothing this far from the rock
constexpr float kAdhere = 0.2f;    // GUESS K, m^2/s^2: adhesion = K / film thickness
constexpr float kFriction = 0.08f; // GUESS, m/s: drag rate = this / film thickness
constexpr float kMinFilmM = 0.005f, kMaxFrictionRate = 12.0f;
constexpr float kBreak = 0.12f;    // GUESS: sideways noise, per metre fallen and m/s
constexpr float kReachM = 1.5f;    // the first limit on how far out of the lip face a point flies (user ruling)
constexpr float kBehindM = 0.3f;   // points start this far behind the lip face, on the river
constexpr float kMaxAgeS = 12.0f;
constexpr float kStepS = 1.0f / 120.0f;
constexpr float kFarM = 0.5f;      // the rock field is clamped to this distance
constexpr float kSprayShare = 0.35f, kSprayFromMs = 3.0f; // GUESS: the points that fly up where they land that fast

struct Point { // std430, 64 bytes
    float px = 0, py = 0, pz = 0, age = -1;          // age < 0: dead
    float vx = 0, vy = 0, vz = 0, filmM = 0;
    float outX = 0, outY = 0, lipAlong = 0, landZ = 0; // the face's outward direction and where it is along it
    float lipSpeed = 0, seed = 0, radius = 0, lipZ = 0;
};

// Signed distance to the drawn rock (negative inside), x fastest, sample (0,0,0) at (x0, y0, z0).
struct Field {
    int nx = 0, ny = 0, nz = 0;
    float x0 = 0, y0 = 0, z0 = 0, cellM = 0.25f;
    std::vector<float> sd;
    // Trilinear; outside the grid: kFarM and a zero normal. nrm = the unit gradient (out of the rock).
    float Sample(float x, float y, float z, float nrm[3]) const;
};
// excess(x, y, z): the terrain's density minus its iso level (positive inside rock). The distance is -excess / |gradient|.
Field BuildField(float x0, float y0, float z0, int nx, int ny, int nz, float cellM,
                 const std::function<float(float, float, float)>& excess);

void Step(Point& p, const Field& f, float dt);

float LipSpeed(float q);                              // critical flow: cbrt(g q), m/s; q in m^2/s
float FilmM(float q);                                 // q / LipSpeed
float PointVolume(float totalM3s, int cap, float minM3); // water per point: more flow gives bigger points, smoothly
float PointRadius(float volumeM3);                    // drawn radius
// Where along a face water leaves: the weir law max(0, level - lip)^1.5 over n heights of the drawn lip, the level
// filmM over its lowest. Writes the cumulative shares (last = 1) to cum.
void LipShares(const float* lipHeight, int n, float filmM, float* cum);
// The share's position 0..1 along the face for a uniform u in 0..1.
float AlongFace(const float* cum, int n, float u);

} // namespace splatfall

int Splatfall_Level();           // 0 off, 1 low, 2 high
void Splatfall_SetQ(float q);    // test: every face's flow, m^2/s; < 0: S0's own
void Splatfall_Draw(Scene& world); // GL thread, inside BeginMode3D after the water: emits, moves and draws
void Splatfall_Unload();

struct SplatfallStats { int faces, emitted, fieldSamples; float q; };
SplatfallStats Splatfall_Stats();

#endif
