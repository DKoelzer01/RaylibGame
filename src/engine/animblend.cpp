// Animation blending (#3276). See animblend.h.
#include "animblend.h"

#include <algorithm>
#include <cmath>

namespace animblend {

namespace {
constexpr float kMinBlend = 0.005f;  // shortest settle time (s) allowed: a 0 s cross-fade would ask for an infinite rate
constexpr float kOmegaK = 5.83f;     // frequency x settle time: what makes the settle time mean the same at any w
} // namespace

float OmegaFor(float blend) {
    return kOmegaK / std::max(blend, kMinBlend);
}

void DecayStep(float& x, float& v, float w, float dt) {
    if (dt <= 0.0f) return; // a paused frame moves nothing
    const float j = v + w * x;                     // speed the offset needs to keep: its own plus the pull back to 0
    const float e = expf(-w * dt);                 // the frame's share of the decay
    x = (x + j * dt) * e;                          // move first, then decay: exact for any step size
    v = (v - j * w * dt) * e;
}

void Update(Inertializer& s, const float target[kChannels], float dt, const Transition* events, int nEvents,
            float out[kChannels]) {
    if (!s.primed) { // the first frame: already at the target, with no measured speed to carry into the next one
        for (int i = 0; i < kChannels; ++i) {
            out[i] = s.prev[i] = target[i];
            s.prevVel[i] = 0.0f;
            s.x[i] = 0.0f;
            s.v[i] = 0.0f;
        }
        s.primed = true;
        return;
    }

    // The offsets die away on the running blend's rate; age is what a later, non-interrupting event reads.
    const float frameDt = std::max(dt, 0.0f);
    const float w = OmegaFor(s.blend);
    for (int i = 0; i < kChannels; ++i) DecayStep(s.x[i], s.v[i], w, dt);
    s.age += frameDt; // time since the last event (s)

    if (nEvents > 0) { // an event restarts the cross-fade: the offsets are rebuilt from the target, not just decayed
        for (int e = 0; e < nEvents; ++e) {
            if (events[e].interrupt || s.age >= s.blend) s.blend = events[e].blend; // fresh cross-fade wins outright
            else s.blend = std::max(events[e].blend, s.blend - s.age);              // ease off the one in progress
            s.age = 0.0f;                                                           // the new cross-fade starts now
        }
        const float we = OmegaFor(s.blend);
        for (int i = 0; i < kChannels; ++i) {
            const float x = s.prev[i] - target[i]; // the jump this frame has to cover
            float v = s.prevVel[i];                // and the speed it already had
            if (x * v > 0.0f) v = 0.0f;            // already running towards the target: do not speed it up again
            const float cap = we * fabsf(x);       // the fastest the new settle time can still cover that jump
            s.x[i] = x;
            s.v[i] = std::clamp(v, -cap, cap);
        }
    }

    for (int i = 0; i < kChannels; ++i) {
        out[i] = target[i] + s.x[i];
        if (dt > 0.0f) { // the measured speed is what the next event restarts from
            s.prevVel[i] = (out[i] - s.prev[i]) / dt;
            s.prev[i] = out[i];
        }
    }
}

} // namespace animblend

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3276): the settle time really means a settle time, and a jump never snaps or stalls ----
#include <gtest/gtest.h>

using namespace animblend;

namespace {
constexpr float kDt = 1.0f / 60.0f; // one frame (s)
} // namespace

TEST(AnimBlend, OmegaForLeavesTwoPercent) {
    const float w = OmegaFor(0.1f);
    // One blend of travel at the rate the settle time asks for: 2% left is what "settled" means here.
    const float left = (1.0f + w * 0.1f) * expf(-w * 0.1f);
    EXPECT_NEAR(left, 0.02f, 0.0025f);
}

TEST(AnimBlend, DecayIsExactForAnyStep) {
    const float w = OmegaFor(0.1f);

    float xa = 1.0f, va = 0.0f; // one coarse step
    DecayStep(xa, va, w, 0.06f);

    float xb = 1.0f, vb = 0.0f; // the same span in 60 small steps
    for (int i = 0; i < 60; ++i) DecayStep(xb, vb, w, 0.001f);

    EXPECT_NEAR(xa, xb, 1e-4f); // the closed form holds at any step size

    float xc = 1.0f, vc = 0.0f; // and it never overshoots back across 0
    for (int i = 0; i < 6; ++i) {
        DecayStep(xc, vc, w, kDt);
        EXPECT_GE(xc, 0.0f) << "frame " << i << " went past the target";
    }
    EXPECT_LT(fabsf(xc), 0.03f) << "0.1 s on, the offset is all but gone";
}

TEST(AnimBlend, NoEventFollowsTarget) {
    Inertializer s;
    float target[kChannels] = {};
    float out[kChannels] = {};

    Update(s, target, kDt, nullptr, 0, out); // primes

    for (int frame = 1; frame <= 30; ++frame) {
        for (int i = 0; i < kChannels; ++i) target[i] = sinf(frame * 0.1f) + i;
        Update(s, target, kDt, nullptr, 0, out);
        for (int i = 0; i < kChannels; ++i) {
            ASSERT_NEAR(out[i], target[i], 1e-5f) << "frame " << frame << " channel " << i;
        }
    }
}

TEST(AnimBlend, JumpIsContinuous) {
    Inertializer s;
    float target[kChannels] = {};
    float out[kChannels] = {};

    Update(s, target, kDt, nullptr, 0, out); // primes at 0
    for (int i = 0; i < 10; ++i) Update(s, target, kDt, nullptr, 0, out);
    const float before = out[0];

    target[0] = 100.0f; // a jump of 100 units in one frame
    const Transition event{0.08f, true};
    Update(s, target, kDt, &event, 1, out);
    EXPECT_NEAR(out[0], before, 1e-4f) << "the first frame of a jump is still where it was";

    float prev = out[0];
    for (int i = 0; i < 30; ++i) {
        Update(s, target, kDt, nullptr, 0, out);
        EXPECT_LT(fabsf(out[0] - prev), 40.0f) << "frame " << i << " moved too fast"; // no snap, no stall
        prev = out[0];
    }
    EXPECT_LT(fabsf(out[0] - 100.0f), 2.0f) << "0.5 s on, it has reached the target";
}

TEST(AnimBlend, NonInterruptKeepsLongerBlend) {
    Inertializer s;
    float target[kChannels] = {};
    float out[kChannels] = {};

    Update(s, target, kDt, nullptr, 0, out); // primes

    const Transition slow{0.3f, false};
    Update(s, target, kDt, &slow, 1, out); // age is 1e9f here, so the slow blend takes over outright
    for (int i = 0; i < 3; ++i) Update(s, target, kDt, nullptr, 0, out);

    const Transition quick{0.08f, false};
    Update(s, target, kDt, &quick, 1, out); // the long blend is still running, so it is eased off, not replaced
    EXPECT_NEAR(s.blend, 0.3f - 4.0f * kDt, 1e-3f) << "age counts the frame the event lands on";

    const Transition cut{0.08f, true};
    Update(s, target, kDt, &cut, 1, out);
    EXPECT_EQ(s.blend, 0.08f) << "an interrupt takes its own blend outright";
}
#endif
