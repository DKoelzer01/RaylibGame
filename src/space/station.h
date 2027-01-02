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
int Station_Count();
// (#1275) True when a world position is inside a sealed room of the station `body` with air to breathe (>= 0.5 atm). A room
// opened to space (a missing or destroyed wall) is not a room, so it has none.
bool Station_Pressurised(Planetoid& body, DVec3 worldPos);
// (#1275) The station's air reserve, m^3 of air at 1 atm: rooms of a plot with a working StationCore refill from it. It is
// saved; a new station starts empty, one from an older save loads full. AddAir is the neutral input (canisters today, other
// sources later): it returns what fitted under Rocket_StationAirCapacity().
float Station_AirReserve(const Planetoid& body);
// (#1275) True when `body` is a station whose air reserve is empty (<= 0 m^3) and no sealed room is pressurised
// (>= 0.5 atm): the hatch and panel warnings ask this.
bool Station_NoAir(const Planetoid& body);
float Station_AddAir(Planetoid& body, float m3);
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
