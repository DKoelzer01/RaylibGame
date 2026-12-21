#ifndef SETTLERBODY_H
#define SETTLERBODY_H

// Placeholder humanoid settlers (#3776 slice 2 part 1): the bodies that stand in for the colonists until the schedule
// walks them (part 2, settlersched.h) and replication carries them to clients (part 3). Drawn through the avatar rig
// like humanoid creatures (HumanoidOf, src/space/animals.cpp:3347). #3167 later replaces the body with a real model.
#include "settlers.h"   // (#3776 slice 1) SettlerGoals: where the beds, tables and workstations are
#include "avatar.h"     // (#328) AvatarState: the rig the settler is drawn through
#include "netid.h"      // (#317) NetKind::Settler
#include <string>
#include <vector>
class Scene;

constexpr int kSettlerCap = 12;             // most settlers at once (#3776 S2 ruling: 10-12 bodies)
constexpr float kSettlerWalkSpeed = 1.5f;   // m/s: the avatar rig blends its walk clip at this speed
constexpr float kSettlerSpawnSpread = 1.5f; // m: each settler lands within this of its goal point
struct Settler {
    uint64_t netId = 0;     // stable, NetId_Allocate(NetKind::Settler); saved from part 2 on
    std::string body;       // the body's name (the Animal::body pattern, src/space/animals.cpp:179)
    DVec3 pos{};            // body-local metres, doubles: a float steps ~4 mm 60 km out (#1698)
    float heading = 0.0f;   // radians from east toward north, body-local tangent frame
    float gait = 0.0f;      // leg cycle phase (radians); part 2 advances it
    float moveSpeed = 0.0f; // m/s, the last step's speed: drives the avatar's velocity
    Vector3 netPos{}; float netHeading = 0.0f; double netSeen = -1.0; // part 3's client-replica fields (animals.cpp:244-245), unused until then
};
std::vector<Settler>& Settlers();  // the host-run list; a client's copy arrives by replication (part 3)
int Settler_Spawn(const std::string& bodyName, const SettlerGoals& goals); // near the goals, up to kSettlerCap total; host/offline only
AvatarState Settler_AvatarOf(const Settler& s, DVec3 worldPos, Vector3 up, Vector3 facing); // one settler as an avatar state; worldPos absolute, up/facing world unit vectors
void Settler_SubmitArt(Scene& world, std::vector<AvatarState>& out); // append one state per settler whose body is in world

#endif // SETTLERBODY_H
