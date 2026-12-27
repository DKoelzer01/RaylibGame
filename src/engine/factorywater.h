#ifndef FACTORYWATER_H
#define FACTORYWATER_H

// (#5768) The factory's side of S0 water: the waterworks intake, the outlets and the water bucket take and pour through
// here, in integer column micrometres (1 um on a 1 m column = 1 ml). kNotS0: the old water decides this point, and the
// caller calls Fluid:: as before. The S0 side is s0world::Take / Pour / Scoop / Tip (s0world.h). Water only (kind 0). Main thread.

#include <raylib.h>
#include <cstdint>

class Planetoid;

namespace factorywater {

constexpr int64_t kUmPerM3 = 1'000'000;
constexpr int64_t kNotS0 = -1;
constexpr int64_t kPending = -2; // Scoop and Tip in the S0 window (s0world.h): not decided yet, ask again
constexpr float kBucketReachM = 1.5f;

struct S0Side {
    int64_t (*take)(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm, uint64_t who); // kNotS0, or 0..wantUm
    int64_t (*pour)(const Planetoid& body, Vector3 local, int64_t um, uint64_t who);                   // kNotS0, or 0..um
    // kNotS0, or the um a take at reachM could remove now. Only Scoop asks
    int64_t (*takeable)(const Planetoid& body, Vector3 local, float reachM) = nullptr;
    // The bucket in one call (kNotS0, kPending, 0 or 1 m^3); null: made of the three above
    int64_t (*scoop)(const Planetoid& body, Vector3 local) = nullptr;
    int64_t (*tip)(const Planetoid& body, Vector3 local) = nullptr;
    int64_t (*dropTopUp)() = nullptr; // null: nothing was made up
};
void SetS0Side(const S0Side* side); // null: s0world's (the default). Tests put fakes here

// `who` names the pump or outlet across calls. In the S0 window a take gives what was removed for `who` since its last
// call (one step late), and a pour accepts at once and hands back at the next call what did not fit (s0world.h).
// kNotS0, or what was removed (0: dry). Any other negative answer counts as 0, never as the old water's turn.
int64_t Take(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm, uint64_t who);
// kNotS0, or what was added (0: no room).
int64_t Pour(const Planetoid& body, Vector3 local, int64_t um, uint64_t who);
// The bucket holds 1 m^3 or nothing (no part fill to keep a short amount in):
// A bucketful: kNotS0, kPending, or 1 m^3 taken. With less than half of that in reach nothing moves and it returns 0;
// from half on the rest is made up and tallied (s0world::World::toppedUpUm, #6427).
int64_t Scoop(const Planetoid& body, Vector3 local);
// The bucketful Scoop just gave has no bucket to go in: what of it was made up, um, off the tally again (#6427)
int64_t DropTopUp();
// Pouring a bucketful: kNotS0, kPending, or 1 m^3 poured. Less than that is taken back and returns 0.
int64_t Tip(const Planetoid& body, Vector3 local);

// The pipes count in world fill units (15625/255 ml, pipetanknet.h). The um of `units`, rounded down; `carry` (1/255 ml)
// keeps the rest for the next call, so the sum over calls is exact.
int64_t UmFromUnits(int64_t units, int64_t& carry);

} // namespace factorywater

#endif
