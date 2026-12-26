// (#5854) Waiting for S0's water to stand still, counted in WATER ticks: under load they lag sim time, so a fixed sim wait
// reads water that is still moving. The measure is the mean surface at one point over a window of 30 s of water; it is still
// when two windows in a row differ by under 1 mm (single reads jitter by +-6 to 18 mm, the means don't).
#pragma once
#include "scenario.h"
#include "s0spot.h"
#include "s0world.h"
#include "worldtypes.h"
#include <raylib.h>
#include <cmath>
#include <cstdint>

namespace s0settle {

constexpr int64_t kWindowTicks = 1200; // 30 s of water: a tick is 25 ms
constexpr double kStillM = 0.001;
constexpr int kCapWindows = 8; // then the wait ends with its "settled" check failed; the caller's checks still run

struct Still {
    // Call every frame of the waiting step; true once still, or at the cap. The point reading dry, under minDepthM or
    // unanswered starts the windows over (the cap still counts). Starts over by itself in another step or run.
    bool operator()(ScenarioCtx& c, const Planetoid& body, Vector3 local, float minDepthM = 0.0f) {
        if (c.stepIndex != step || c.t < seenT) { *this = Still{}; step = c.stepIndex; }
        seenT = c.t;
        c.waitingForWall("S0's water standing still (water ticks)");
        if (done) return true;
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now) return false;
        const int64_t tick = (int64_t)w->view().now->tick;
        if (tick == last) return false;
        if (first < 0 || tick < last) first = tick;
        last = tick;
        s0spot::Sample s;
        if (!s0world::Query(body, local, s) || std::isnan(s.surfM) || s.surfM - s.bedM < minDepthM) {
            from = -1;
            mean = NAN;
        } else {
            if (from < 0) { from = tick; sum = 0.0; n = 0; }
            sum += (double)(s.surfM - s.heightM); // the surface over the point
            ++n;
            if (tick - from >= kWindowTicks) {
                const double now = sum / n, change = now - mean;
                c.note(TextFormat("settle: %lld water ticks, mean surface %+.4f m over the point, change %+.2f mm",
                                  (long long)(tick - first), now, change * 1000.0));
                done = std::fabs(change) < kStillM; // false for the first window: mean is NaN
                mean = now;
                from = -1;
            }
        }
        const bool capped = !done && tick - first >= kCapWindows * kWindowTicks;
        if (done || capped) {
            c.check("S0's water settled (under 1 mm per 30 s of water)", done,
                    TextFormat("%lld water ticks%s", (long long)(tick - first), done ? "" : ", NOT still at the cap"));
            done = true; // at the cap too: the caller's other checks still run
        }
        return done;
    }

    int step = -1;
    bool done = false;
    double seenT = 0.0, sum = 0.0, mean = NAN;
    int64_t first = -1, last = -1, from = -1;
    int n = 0;
};

} // namespace s0settle
