#ifndef SETTLERBODY_H
#define SETTLERBODY_H

// Placeholder humanoid settlers (#3776 slice 2 part 1): the bodies that stand in for the colonists until the schedule
// walks them (part 2, settlersched.h) and replication carries them to clients (part 3). Drawn through the avatar rig
// like humanoid creatures (HumanoidOf, src/space/animals.cpp:3347). #3167 later replaces the body with a real model.
#include "settlers.h"   // (#3776 slice 1) SettlerGoals: where the beds, tables and workstations are
#include "avatar.h"     // (#328) AvatarState: the rig the settler is drawn through
#include "netid.h"      // (#317) NetKind::Settler
#include "netproto.h"   // (#5576) MsgSettlerState
#include <cstdio>
#include <string>
#include <vector>
class Scene;

constexpr int kSettlerCap = 12;             // most settlers at once (#3776 S2 ruling: 10-12 bodies)
constexpr float kSettlerWalkSpeed = 1.5f;   // m/s: the avatar rig blends its walk clip at this speed
constexpr float kSettlerSpawnSpread = 1.5f; // m: each settler lands within this of its goal point
struct Settler {
    uint64_t netId = 0;     // stable, NetId_Allocate(NetKind::Settler); saved with the world (#5270)
    std::string body;       // the body's name (the Animal::body pattern, src/space/animals.cpp:179)
    DVec3 pos{};            // body-local metres, doubles: a float steps ~4 mm 60 km out (#1698)
    float heading = 0.0f;   // radians from east toward north, body-local tangent frame
    float gait = 0.0f;      // leg cycle phase (radians); part 2 advances it
    float moveSpeed = 0.0f; // m/s, the last step's speed: drives the avatar's velocity
    bool waiting = false;   // (#5270) a found survivor, not yet recruited: stands still, runs no schedule
    Vector3 netPos{}; float netHeading = 0.0f; double netSeen = -1.0; // (#5576) a joined client's replica: the latest state heard, and when
};
std::vector<Settler>& Settlers();  // the host-run list; a joined client's copy of those near it (#5576)
// (#5576) A joined client's side. ApplyMirror: the host's list replaces ours (false for a late, older one). Step: eases
// each toward its latest state and drops those not heard of for kSettlerNetTimeout. Reset: a new connection or its end.
constexpr double kSettlerNetTimeout = 6.0; // s (the host repeats a list every 2 s)
bool Settlers_ApplyMirror(const MsgSettlerState& m, double now);
void Settlers_ClientStep(float dt, double now);
void Settlers_ResetMirror();
int Settler_Spawn(const std::string& bodyName, const SettlerGoals& goals); // near the goals, up to kSettlerCap total; host/offline only
// (#5270) One settler at a body-local point. Returns its netId; 0 on a client or at kSettlerCap.
uint64_t Settler_SpawnAt(const std::string& bodyName, DVec3 pos, bool waiting);
bool Settler_Remove(uint64_t netId); // (#5270) releases the path planner first; false for an unknown id

// (#5270) The arrival rules' saved state (#3778 part 2 drives it); SettlerSched_Reset clears it.
struct SettlerArrival {
    double nextTime = -1.0;      // world time of the next storyteller arrival; below 0: not set
    bool survivorPlaced = false; // the world's one found survivor has been placed
};
SettlerArrival& Settlers_Arrival();

void Settlers_Save(FILE* f); // (#5270) "settler" and "settler_arrival" lines
bool Settlers_LoadLine(FILE* f, const char* tok);

AvatarState Settler_AvatarOf(const Settler& s, DVec3 worldPos, Vector3 up, Vector3 facing); // one settler as an avatar state; worldPos absolute, up/facing world unit vectors
void Settler_SubmitArt(Scene& world, std::vector<AvatarState>& out); // append one state per settler whose body is in world

#endif // SETTLERBODY_H
