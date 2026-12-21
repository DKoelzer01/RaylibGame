#ifndef FLARES_H
#define FLARES_H

// (#2062, underground plan #1465) Thrown flares: a cheap item the player throws (RMB with one in hand) that falls on a
// ballistic arc, comes to rest on the ground and burns for a minute. While it burns at rest it is a source in the light
// grid (lightlevel.h), not a point light: it costs no point-light slot (#1739/#1576) and the creatures' and caves' light
// reads see it with no code of their own. Its reach fades to nothing over its last seconds, then it is gone.
// Flares are not saved. A client's throw asks the host (a MsgFire with item "flare"); the host adjudicates and
// broadcasts MsgFlareThrow to clients on that body, which spawn a replica here (#2079).

#include "dvec3.h"
#include <raylib.h>
#include <cstdint>
#include <vector>

class Scene;
class Planetoid;

constexpr float kFlareBurnSeconds = 60.0f; // (user, 2026-11-27)
constexpr float kFlareFadeSeconds = 10.0f; // the last seconds the reach shrinks to 0 (GUESS)
constexpr float kFlareReach = 16.0f;       // m of light-grid reach at full burn, between a torch's 12 and a lamp's 20 (user, 2026-11-27)
constexpr float kFlareThrowSpeed = 12.0f; // m/s off the hand (GUESS: a few metres' lob, ~15 m on the flat)

// A flare thrown from `from` (body-local) with `velocity` (body-local m/s); burnSeconds < 0: kFlareBurnSeconds.
void Flares_Throw(Planetoid& body, const DVec3& from, Vector3 velocity, float burnSeconds = -1.0f);
// The local player's throw from the eye along the view (RMB with a flare in hand): takes one from the inventory.
bool Flares_ThrowFromPlayer(Scene& world, float burnSeconds = -1.0f); // burnSeconds: as Flares_Throw (tests shorten it)
void Flares_Update(Scene& world, float dt);
void Flares_Draw3D(Scene& world);
void Flares_Clear(); // every flare gone (world unload, new world, save load: flares are not saved)

// A flare's light for the grid: its 1 m cell (body-local) and its reach now (m; 0 = dark).
struct FlareLight { int x, y, z; float reach; };
void Flares_Lights(const Planetoid& body, std::vector<FlareLight>& out);

// Tests: the flares in the world (any body), and where the first one is.
int Flares_Count();
bool Flares_First(DVec3& local, bool& resting, float& reach);

#endif
