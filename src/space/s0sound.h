#ifndef S0SOUND_H
#define S0SOUND_H

// (#6031) The sound of S0's falls: bed_waterfall at the foot of the nearest kRoars falls of S0's drop list (the test spot's
// box with RAYLIBGAME_FALLS_DRAW=1, else the walking window while it stands in for the old water), as loud as S0's flow
// and drop make it, silent when dry. Also where S0 holds the water, for the sounds that follow the old water.

#include "s0snapshot.h"
#include "s0world.h"

#include <raylib.h>
#include <cstdint>
#include <vector>

class PlanetField;
class Planetoid;
class Scene;

namespace s0sound {

constexpr int kRoars = 3;
constexpr float kFullPower = 30.0f; // flow x drop (m^4/s) of the loudest roar
constexpr float kFadeS = 0.4f;      // the volume's time constant
constexpr float kSilent = 0.01f;    // under this an emitter is stopped

// Pure (tested). 0..1 from the fall's flow (m^3/s) and drop (m); 0 without either.
float Loudness(float flowM3s, float dropM);
// One frame of the volume's way to `target`: no jumps, and 0 once it is under kSilent with a target of 0.
float Smooth(float now, float target, float dt);
// One fall: the drops of neighbouring kCellM squares together. x, y, z: the flow-weighted foot, box metres. drop: highest
// lip over lowest landing. flow: such that flow x drop is the sum over the drops, so a cascade's water counts once a step.
struct Fall { float x, y, z, flow, drop; };
constexpr float kCellM = 4.0f;
// loaded: as s0surface::Source's (null: all columns).
std::vector<Fall> Group(const s0snap::Snapshot& s, const std::vector<uint8_t>* loaded = nullptr);

// S0 holds the water at this body-local point: in the spot's box (RAYLIBGAME_FALLS_DRAW=1) or in the window's cover
// (s0world::CoverNow; not in a column it has not loaded), over its floor and under its top. overBed: also not lower than
// the column's true bed by more than s0world::kBedSlackM (the old sim's cave water, which is still simulated and drawn).
bool Holds(const Planetoid& body, const PlanetField& pf, Vector3 local, bool overBed = false);
// S0's water within radiusM of a point S0 Holds: the spot's box if the point is over it, else the window's.
s0world::Water Around(const Planetoid& body, const PlanetField& pf, Vector3 local, float radiusM);
// Pure (tested). z, bedM: m over the box floor; countedM: the column's water counted under bedM (the true bed is that lower).
bool BelowBed(float z, float bedM, float countedM);

void Update(Scene& world, float dt); // once a frame
void Reset();
int Roaring();                       // tests: the roars playing (or that would, without audio v2)

} // namespace s0sound

#endif
