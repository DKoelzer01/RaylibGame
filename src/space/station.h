#ifndef STATION_H
#define STATION_H

// Space stations (plan 3, milestone 20): bodies that carry build plots on a fixed orbit. A station
// is founded when a rocket in orbit deploys its station core (rocket.cpp); from then on its body moves
// on an exact two-body (Kepler) orbit around the planet it was founded over, from the state it had
// then. Rockets dock to it (their plot joins the station's body) and undock (they launch from it).
// Stations are saved with the world.

#include <cstdint>
#include <cstdio>
#include <vector>
#include <raylib.h>
#include "dvec3.h"

class Scene;
class Planetoid;

// A new station body at world position `pos`, moving at `vel` (world), orbiting `parent`. Returns
// the body (owned by the scene); it carries no plots yet.
Planetoid* Station_Create(Scene& world, Planetoid& parent, DVec3 pos, Vector3 vel, Quaternion rot, float extent);
void Station_Init(Scene* world);                // once at start (loads need the scene)
void Station_Update(Scene& world);             // before the player and the rocket each frame
bool Station_Is(const Planetoid& body);

struct KeplerOrbit { double mu = 1.0, a = 1.0, e = 0.0, n = 0.0, M0 = 0.0, t0 = 0.0; DVec3 P, Q; };
// Bound-orbit elements from parent-relative state (r, v) at time now; false when unbound or degenerate (energy >= 0, |r| < 1, |h| < 1e-9). e is clamped to at most 1 - 1e-9; the station wrapper clamps it to 0.99.
bool Kepler_Elements(double mu, const DVec3& r, const DVec3& v, double now, KeplerOrbit& out);
// Parent-relative state at absolute time t, by Kepler's equation: mean anomaly wrapped to [-pi, pi], Newton start signed pi for e > 0.8, up to 50 iterations.
void Kepler_State(const KeplerOrbit& o, double t, DVec3& r, DVec3& v);
int Station_Count();
// (#1275) True when a world position is inside a sealed room of the station `body` with air to breathe (>= 0.5 atm). A room
// opened to space (a missing or destroyed wall) is not a room, so it has none.
bool Station_Pressurised(Planetoid& body, DVec3 worldPos);
// (#5568) The same for whichever station `worldPos` is in. Ask this for a player: player.nearest is never a station
// (NearestPlanetoid skips vehicle bodies).
bool Station_BreathableAt(DVec3 worldPos);
Planetoid* Station_Nearest(Scene& world, DVec3 pos, float range); // a station body within range
// (#1275) Docking against the station's ports (PartType::DockingPort on a plot with a StationCore; a docked rocket's own ports do
// not count). NoPorts: the station has none, and the plain distance and speed rules apply. Open: the ship at world position
// `ship` is within `range` m of an open port (material bit 0) and in front of its face (the port's local +z). Refused: the
// station has ports and none of them takes the ship (sealed cap, destroyed, too far or behind).
enum class DockPortCheck { NoPorts, Open, Refused };
DockPortCheck Station_DockPort(Planetoid& body, DVec3 ship, double range);
// (#1275) A station module: one sealed room (hatches and airlocks separate rooms) bordered by at least one working
// StationHabitat, StationStorage or StationPower part. Counts are parts, not cells.
struct StationModule { int habitats = 0, storages = 0, powers = 0; float volume = 0.0f; };
std::vector<StationModule> Station_Modules(Planetoid& body);
void Station_Reset();                          // a new world / a load: remove every station
void Station_Save(FILE* f);
bool Station_LoadLine(const char* tok, FILE* f);
// Tests: the orbit's apoapsis/periapsis altitudes now (m above the parent's radius).
bool Station_Orbit(int index, double& apoapsis, double& periapsis);

#endif
