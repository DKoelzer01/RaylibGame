#ifndef ROTATIONSOURCES_H
#define ROTATIONSOURCES_H

// Water wheels and windmills (#159, #1270; the Factory and Progression doc, sections 5.1 and 2.9): the main thread samples
// each one's river or wind twice a second and hands the factory its speed (Factory::SetSourceRpm); the factory's rotation
// step turns it into speed and stress capacity like any source.
//
// - Water wheel (1.5 m across): the water's speed across its rim at the bottom. Generated rivers: RiverCurrent (from the
//   bake, valid anywhere). Simulated water (a dug channel, a dammed or diverted river, a pond's outflow): Fluid::FlowAt,
//   which wins wherever a simulated cell decides (so a dammed river's wheel slows). Still water: nothing.
//   Where S0 water answers (s0world::Query, #5989) it wins over both, and a wheel whose bottom is out of it stands. There
//   the speed comes from flow and drop (#6008, wheelreach.h): the head of the surface's fall across the wheel is added to the
//   water's speed, and no more than the river's discharge gives through the wheel's dipped area. There the wheel's stress
//   capacity also follows the water's power, flow x head (WheelPowerSu), never under its RPM-based capacity.
// - Windmill: the wind's speed at its hub (Wind_At: the mean wind x the daily cycle x the terrain's exposure x height;
//   gusts only near the player), from the cut-in speed up to full speed at kWindFullMps. Calm: it stops.
// - Far plots (decided, 2.9): the sampled speed is what the full simulation would see at most: a wheel on simulated water
//   uses the lowest speed seen over the last minute (the fluid sim does not run there; the lowest sample keeps the factory
//   at or under the full run); windmills far from the player have no gusts anyway.
// - (#6429) S0 only, a wheel on a dug channel: when its water leaves S0's window, the lowest of the last minute in it is HELD
//   and served while far, if a walk over wet columns then reaches a generated river, lake or the sea. Dropped by a terrain
//   or water edit on or beside the walked columns, a change of the wheel's plot, or the wheel's or source's column running dry.
//   Saved with the factory; on return the speed eases to the live value. Only samples with the player within kHoldNearM
//   count, and the held value stays until a full new minute of them (steady, or still). After an edit nothing is held until
//   a full new minute of them. Gaps: a feed past kFeedWalkM or
//   kFeedCells holds nothing.

#include <raylib.h>
#include <cstdint>
#include <deque>
#include <functional>
#include <string>
#include <vector>

class Scene;
class Planetoid;
struct Plot;
namespace WheelReach { struct Section; }

namespace RotationSources {
// Tuning (the doc's guesses, as named constants).
constexpr float kWheelRadius = 0.75f;   // m: 3 cells across
constexpr float kWheelSlip = 0.8f;      // the rim turns at 80% of the water's speed
constexpr float kWheelDipArea = 0.75f;  // m^2 dipped (1.5 m wide x 0.5 m deep): simulated flow (m^3/s) to speed (m/s)
constexpr float kStillMps = 0.5f * 2.0f * 3.14159265f / 60.0f * kWheelRadius / kWheelSlip; // water under this (0.049 m/s) rounds to 0 RPM
constexpr float kWheelSuPerM4s = 450.0f; // (#6008) capacity from water power: SU per m^3/s of flow per m of head
constexpr float kWheelMaxHeadM = 2.0f * kWheelRadius; // no more head than the wheel is high
constexpr float kWindCutInMps = 1.5f;   // under this a windmill stands
constexpr float kWindFullMps = 8.0f;    // at and over this it turns at full speed
constexpr double kSampleSeconds = 0.5;
constexpr int kFarWindow = 120;         // samples (60 s) whose lowest a far wheel on simulated water uses
constexpr float kNearMetres = 1000.0f;  // as the factory's "near"
constexpr float kHoldNearM = 32.0f;     // (#6429) S0's window keeps a wheel this close at least 32 m inside its edge (256, moveAt 64)
constexpr int kFeedWalkM = 127;         // (#6429) how far from the wheel the walk for a source goes, each way
constexpr int kFeedCells = 1500;        // and the most wet columns it walks
constexpr float kFeedDepthM = 0.15f;    // a column shallower than this is not wet (films on the ground read up to 0.1 m)
constexpr int kWalkTries = 20;          // samples (10 s) the walk is tried again: just past the window, not all its columns are stored yet
constexpr int kEaseSamples = 4;         // 2 s from the held speed to the live one

enum class Wet { Yes, Dry, Unknown };
struct Column { Wet wet = Wet::Unknown; float surfR = 0; }; // surfR: m from the body's centre, when wet
struct Held {
    int rpm = 0, su = 0;
    Vector3 source{};            // body-local: where the walk found the generated water
    std::vector<uint16_t> cells; // the walked columns, round the wheel
};
struct Feed { // what the walk and the hold read
    std::function<Column(Vector3 at)> column;  // body-local
    std::function<bool(Vector3 at)> generated; // a generated river, lake or sea there
};
// The wet columns from the wheel's dip point `at` to the first generated water, into `out`; false: none within the bounds, or
// `at` is itself generated water (the generated river's own far rule stands).
bool WalkFeed(Vector3 at, const Feed& feed, Held& out);

// A water wheel's speed (signed RPM about +axis) from the water's velocity at the bottom of its rim; all vectors in one frame.
int WaterWheelRpm(Vector3 waterVelocity, Vector3 axis, Vector3 up);
// (#6008) The capacity a wheel's section of river gives by its power, SU; alongMps as for WheelReach::Speed. The wheel's
// capacity is this or its RPM-based capacity (kWaterWheel.suPerRpm x RPM), whichever is more.
int WheelPowerSu(const WheelReach::Section& s, float alongMps);
// A windmill's speed (RPM, >= 0) in a wind of this speed (m/s).
int WindmillRpm(float windSpeed);
// The lowest-magnitude speed in the window (0 if they turn both ways): what a far wheel on simulated water gets.
int LowestRpm(const std::deque<int>& window);
}

// What a water wheel's aim panel says when its water gives it nothing (#6008): "Not in the water" or "No current"; null when
// water moves at its dip point. Read from the local water, so a joined player's panel has it too.
const char* RotationSources_WheelHint(Planetoid& body, const Plot& plot, int part);
void RotationSources_Update(Scene& world);   // main thread, every frame (samples every kSampleSeconds of sim time)
void RotationSources_Reset();                // a new world / a load
// (#6429) A terrain or water edit at `local`: held readings whose walked columns are within radius of it (or beside) go, and
// their wheels sample a full new minute before holding again. ground: the terrain changed, so a wheel within the walk's
// bounds that holds nothing starts its minute again too.
void RotationSources_Edited(uint64_t body, Vector3 local, float radius, bool ground = false);
// (#6429) The held readings of a body as factory save lines ("w <plot> <part> ..."), and one read back (the words after <part>).
std::vector<std::string> RotationSources_SaveLines(uint64_t body);
void RotationSources_LoadLine(uint64_t body, uint32_t plot, int part, const std::vector<std::string>& words);
void RotationSources_LoadNearLine(uint64_t body, uint32_t plot, int part, const std::vector<std::string>& words);
// Tests: every windmill sees this wind speed (m/s) instead of Wind_At (on = false: back to the real wind).
void RotationSources_SetWindOverride(bool on, float speed = 0.0f);

#endif
