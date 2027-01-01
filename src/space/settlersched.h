#ifndef SETTLERSCHED_H
#define SETTLERSCHED_H
// Settler-lite schedule (#3776 slice 2 part 2): time-of-day duties and walking for the placeholder settlers
// (Settler, src/space/settlerbody.h:17). Host-run rules only; the schedule state is not saved.
#include "settlers.h"
#include "dvec3.h"
#include <cstdint>
#include <vector>
class Planetoid;
class Scene;
enum class Duty { Idle, Sleep, Eat, Work };
struct SettlerSched {
    uint64_t netId = 0;     // the settler this entry belongs to
    Duty duty = Duty::Idle;
    bool walking = false;   // true while following a route to the duty's goal
    float hunger = 0.3f;    // 0..1; start values match Animal (src/space/animals.cpp:233)
    float fatigue = 0.2f;
    std::vector<Vector3> path;  // remaining route points, body-local metres
    Vector3 pathGoal{};         // point the route was planned to
    float pathAge = 0.0f;       // seconds since planned
    float planWait = 0.0f;      // seconds until the next plan may start
    bool planning = false;      // owns the in-flight global A* search
    DVec3 wanderTarget{};       // idle wander point, body-local metres
    float wanderWait = 0.0f;    // seconds until the next wander pick
    float walkRadius = 0.0f;    // surface radius; pos re-projected onto it
};
std::vector<SettlerSched>& SettlerSched_All();    // host-run side table, one entry per netId
SettlerSched& SettlerSched_For(uint64_t netId);   // the entry, created on demand
void SettlerSched_Reset();                        // another world: drops Settlers(), the side table, the planner slot and the goal cache
void SettlerSched_Forget(uint64_t netId);         // (#5270) frees the planner slot and drops the entry, before a settler is erased
double Schedule_Hour(double simTime, float spinDegPerSec);  // local solar hour 0..24
Duty Schedule_Duty(double hour, float hunger, float fatigue);  // pure: day pattern + need overrides
Vector3 Schedule_Goal(Duty duty, const SettlerGoals& goals, const Vector3& from, int bedSlot = -1);  // nearest point, `from` if none; Sleep with bedSlot >= 0 takes beds[bedSlot % beds.size()] instead of the nearest
void SettlerSched_StepNeeds(SettlerSched& s, double hour, double dt);  // need drift + duty refresh
// advance every settler on `body` - Settlers() with .body == body.name: drift, duty refresh, throttled A* walking to the duty's goal, idle wandering. Host-run only
void SettlerSched_Update(Planetoid& body, const SettlerGoals& goals, double simTime, double dt, long long frameNo);
// The game's per-frame call: SettlerSched_Update for every body in `world` that has settlers, goals from its plot
// (Settler_GoalsFor, settlers.h), hours from WorldTime(). Does nothing on a joined client.
void Settlers_HostTick(Scene& world, float dt);
#endif // SETTLERSCHED_H
