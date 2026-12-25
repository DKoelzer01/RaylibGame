#ifndef WHEELREACH_H
#define WHEELREACH_H

// (#6008) What S0 says about the river round a water wheel, and the speed the wheel takes from it: flow and drop, not the
// surface speed alone. Ask() is the whole of the question to the water: a simple version on the existing S0 point reads,
// to be replaced by a per-section query of S0's when there is one.

#include "s0spot.h"

#include <raylib.h>
#include <functional>

namespace WheelReach {

// A point read of S0 water at a body-local point (s0world::Query for one body): false where S0 does not answer.
using Read = std::function<bool(Vector3 local, s0spot::Sample& out)>;

struct Section {
    bool s0 = false;          // S0 answers at the wheel
    float dischargeM3s = 0;   // through the wheel's section of the river, positive along axis x up
    float upSurfM = 0;        // the water's surface just upstream and downstream, m on S0's height scale;
    float downSurfM = 0;      // both 0 where one of the two is dry or unanswered
    float dropM() const { return upSurfM > downSurfM ? upSurfM - downSurfM : 0.0f; }
};

constexpr int kMaxHalfM = 40; // the section is walked at most this far to each side, 1 m a step

// at: the wheel's dip point; axis: the wheel's axle and up (unit, perpendicular), so its plane is up and axis x up.
Section Ask(const Read& read, Vector3 at, Vector3 axis, Vector3 up, float radius);

// The speed of the water at the wheel's bottom, m/s, positive along axis x up: alongMps (the water's speed there) plus the
// head of the drop, sqrt(v^2 + 2 g drop), in the direction of the discharge; no more than the discharge gives through the
// wheel's dipped area (|Q| / areaM2). No discharge: 0. Water under stillMps at the wheel is still: 0, whatever its
// surface does (a ripple of 1 mm would else count as a head of 0.14 m/s).
float Speed(const Section& s, float alongMps, float areaM2, float stillMps);

// The water power through the wheel, m^4/s (flow x head): head H = drop + v^2 / 2g, at most maxHeadM; flow Qw = the river's
// discharge, at most areaM2 x sqrt(2 g H). 0 where Speed is 0 for want of discharge or of moving water.
float PowerM4s(const Section& s, float alongMps, float areaM2, float stillMps, float maxHeadM);

} // namespace WheelReach

#endif
