#ifndef SETTLERSCHED_H
#define SETTLERSCHED_H
// Settler-lite schedule (#3776 slice 2 part 2): time-of-day duties and walking for the placeholder settlers
// (Settler, src/space/settlerbody.h:17). Host-run rules only; save and replication are part 3.
#include "settlers.h"
#include <cstdint>
#include <vector>
enum class Duty { Idle, Sleep, Eat, Work };
struct SettlerSched {
    uint64_t netId = 0;     // the settler this entry belongs to
    Duty duty = Duty::Idle;
    bool walking = false;   // true while following a route to the duty's goal
    float hunger = 0.3f;    // 0..1; start values match Animal (src/space/animals.cpp:233)
    float fatigue = 0.2f;
};
std::vector<SettlerSched>& SettlerSched_All();    // host-run side table, one entry per netId
SettlerSched& SettlerSched_For(uint64_t netId);   // the entry, created on demand
double Schedule_Hour(double simTime, float spinDegPerSec);  // local solar hour 0..24
Duty Schedule_Duty(double hour, float hunger, float fatigue);  // pure: day pattern + need overrides
Vector3 Schedule_Goal(Duty duty, const SettlerGoals& goals, const Vector3& from);  // nearest point, `from` if none
void SettlerSched_StepNeeds(SettlerSched& s, double hour, double dt);  // need drift + duty refresh
#endif // SETTLERSCHED_H
