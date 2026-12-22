#include "audiosynth_space.h"

#include <algorithm>
#include <cmath>
#include <random>

namespace {
    constexpr int kRate = 44100;
    constexpr float kTau = 6.2831853f;

    // `seconds` of f(t), faded over the last 20 ms (no click at the end), peak 0.7.
    template <typename F>
    void Shot(std::vector<float>& out, float seconds, F f) {
        const int len = (int)(seconds * kRate), fade = kRate / 50;
        out.resize(len);
        float peak = 0.0f;
        for (int i = 0; i < len; ++i) {
            out[i] = f((float)i / kRate) * std::min(1.0f, (float)(len - 1 - i) / fade);
            peak = std::max(peak, fabsf(out[i]));
        }
        if (peak > 1e-6f) for (float& v : out) v *= 0.7f / peak;
    }
    // `seconds` of f(t) that loops without a seam: the run-on past the end is crossfaded into the head (equal power: it is
    // noise), peak 0.7.
    template <typename F>
    void Loop(std::vector<float>& out, float seconds, float xfade, F f) {
        const int len = (int)(seconds * kRate), x = (int)(xfade * kRate);
        out.resize(len + x);
        for (int i = 0; i < len + x; ++i) out[i] = f((float)i / kRate);
        for (int i = 0; i < x; ++i) { const float w = (float)i / x; out[i] = out[i] * sqrtf(w) + out[len + i] * sqrtf(1.0f - w); }
        out.resize(len);
        float peak = 0.0f;
        for (float v : out) peak = std::max(peak, fabsf(v));
        if (peak > 1e-6f) for (float& v : out) v *= 0.7f / peak;
    }
    // A sine struck at t = 0, dying at `decay` per second; silent before.
    float Ping(float t, float f, float decay) {
        return t < 0.0f ? 0.0f : sinf(kTau * f * t) * expf(-t * decay) * std::min(1.0f, t * 400.0f);
    }
    // A beep from 0 to `dur` with 5 ms edges.
    float Beep(float t, float f, float dur) {
        if (t < 0.0f || t >= dur) return 0.0f;
        return sinf(kTau * f * t) * std::min({ 1.0f, t * 200.0f, (dur - t) * 200.0f });
    }
    // A rise and fall over `dur`.
    float Swell(float t, float dur) { return t < dur ? sinf(0.5f * kTau * t / dur) : 0.0f; }
}

bool AudioSynth_Space(const std::string& name, unsigned seed, std::vector<float>& out) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<float> n(-1.0f, 1.0f);
    float lp = 0.0f, lp2 = 0.0f;
    const auto low = [&](float k) { lp += (n(rng) - lp) * k; return lp; };   // low-passed noise (rumble)
    const auto high = [&](float k) { const float x = n(rng); lp2 += (x - lp2) * k; return x - lp2; }; // high-passed (hiss)
    if (name == "space_engine") {         // a burning engine: a deep, uneven rumble under a hiss (all noise, so pitch can move)
        float deep = 0.0f;
        Loop(out, 4.0f, 0.5f, [&](float t) {
            deep += (low(0.02f) - deep) * 0.05f;
            return deep * 9.0f * (0.85f + 0.15f * sinf(kTau * 7.0f * t)) + high(0.3f) * 0.15f;
        });
    } else if (name == "space_board") {          // a hatch thuds shut, then the latch
        Shot(out, 0.55f, [&](float t) { return Ping(t, 90.0f, 14.0f) + low(0.2f) * expf(-t * 25.0f) + 0.4f * Ping(t - 0.22f, 620.0f, 30.0f); });
    } else if (name == "space_exit") {    // the latch, then the hatch swings
        Shot(out, 0.55f, [&](float t) { return 0.4f * Ping(t, 620.0f, 30.0f) + Ping(t - 0.18f, 110.0f, 12.0f) + high(0.3f) * 0.15f * Swell(t, 0.5f); });
    } else if (name == "space_fuel") {    // a pump: gurgling flow that stops with a valve's click
        Shot(out, 0.9f, [&](float t) { return (t < 0.75f ? low(0.12f) * 2.5f * (0.6f + 0.4f * sinf(kTau * 11.0f * t)) * std::min(1.0f, t * 12.0f) : 0.0f) + 0.5f * Ping(t - 0.78f, 900.0f, 45.0f); });
    } else if (name == "space_warp") {    // a short rising sweep
        Shot(out, 0.3f, [&](float t) { return sinf(kTau * (300.0f + 900.0f * t) * t) * Swell(t, 0.3f); });
    } else if (name == "space_autopilot") { // two rising notes
        Shot(out, 0.3f, [&](float t) { return Beep(t, 660.0f, 0.1f) + Beep(t - 0.14f, 990.0f, 0.14f); });
    } else if (name == "space_air_low") { // two warning beeps
        Shot(out, 0.55f, [&](float t) { return Beep(t, 880.0f, 0.18f) + Beep(t - 0.3f, 880.0f, 0.18f); });
    } else if (name == "space_air_out") { // a harsh two-tone alarm
        Shot(out, 1.2f, [&](float t) { const float f = fmodf(t, 0.4f) < 0.2f ? 950.0f : 640.0f; const float u = fmodf(t, 0.2f); return Beep(u, f, 0.19f) + 0.3f * Beep(u, 3.0f * f, 0.19f); });
    } else if (name == "space_launch") {  // ignition: a bang, then a swelling roar with hiss
        Shot(out, 2.2f, [&](float t) { const float env = std::min(1.0f, t * 3.0f) * expf(-t * 0.9f);
            return low(0.05f) * 6.0f * env + high(0.2f) * 0.25f * env + Ping(t, 55.0f, 6.0f); });
    } else if (name == "space_land") {    // legs take the weight: a thump and the struts' sigh
        Shot(out, 0.8f, [&](float t) { return Ping(t, 60.0f, 10.0f) + low(0.1f) * 1.5f * expf(-t * 14.0f) + high(0.2f) * 0.2f * Swell(t, 0.7f); });
    } else if (name == "space_impact") {  // a crunch of bent metal
        Shot(out, 0.7f, [&](float t) { return low(0.3f) * 2.0f * expf(-t * 9.0f) + Ping(t, 140.0f, 9.0f) + 0.5f * Ping(t - 0.05f, 377.0f, 12.0f) + 0.4f * Ping(t - 0.11f, 1013.0f, 16.0f); });
    } else if (name == "space_deploy") {  // clamps release, the core drifts free with a chime
        Shot(out, 1.3f, [&](float t) { return Ping(t, 120.0f, 14.0f) + low(0.15f) * expf(-t * 20.0f) + 0.5f * Ping(t - 0.25f, 523.0f, 4.0f) + 0.5f * Ping(t - 0.45f, 784.0f, 4.0f); });
    } else if (name == "space_dock") {    // hulls meet, then two latches bite
        Shot(out, 0.9f, [&](float t) { return Ping(t, 75.0f, 9.0f) + low(0.15f) * expf(-t * 18.0f) + 0.5f * Ping(t - 0.3f, 480.0f, 28.0f) + 0.5f * Ping(t - 0.46f, 560.0f, 28.0f); });
    } else if (name == "space_overheat") { // metal ticking and a sizzle
        Shot(out, 0.9f, [&](float t) { return high(0.4f) * 0.35f * Swell(t, 0.9f) + Ping(t - 0.1f, 1800.0f, 60.0f) + Ping(t - 0.34f, 1500.0f, 60.0f) + Ping(t - 0.5f, 2100.0f, 60.0f) + 0.5f * Beep(t, 420.0f, 0.3f); });
    } else if (name == "space_hatch_open") { // a seal breaks, the wheel clanks
        Shot(out, 0.6f, [&](float t) { return high(0.25f) * 0.5f * expf(-t * 8.0f) + Ping(t - 0.12f, 240.0f, 14.0f) + 0.4f * Ping(t - 0.12f, 660.0f, 20.0f); });
    } else if (name == "space_hatch_shut") { // a heavy clank, the seal squeezes
        Shot(out, 0.6f, [&](float t) { return Ping(t, 170.0f, 13.0f) + 0.4f * Ping(t, 450.0f, 18.0f) + high(0.25f) * 0.2f * Swell(t, 0.45f); });
    } else if (name == "space_pressurise") { // air let in: a hiss that rises and settles
        Shot(out, 1.6f, [&](float t) { return high(0.15f) * Swell(t, 1.6f) + low(0.03f) * Swell(t, 1.6f); });
    } else if (name == "space_vent") {    // air rushing out: loud at once, falling away
        Shot(out, 1.8f, [&](float t) { const float env = std::min(1.0f, t * 60.0f) * expf(-t * 2.2f);
            return (high(0.1f) + low(0.06f) * 3.0f) * env; });
    } else return false;
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

TEST(AudioSynthSpace, EverySoundIsBoundedShortAndRepeats) {
    for (const char* name : { "space_board", "space_exit", "space_fuel", "space_warp", "space_autopilot", "space_air_low",
                              "space_air_out", "space_launch", "space_land", "space_impact", "space_deploy", "space_dock",
                              "space_overheat", "space_hatch_open", "space_hatch_shut", "space_pressurise", "space_vent" }) {
        std::vector<float> a, b;
        ASSERT_TRUE(AudioSynth_Space(name, 7u, a)) << name;
        ASSERT_TRUE(AudioSynth_Space(name, 7u, b)) << name;
        EXPECT_EQ(a, b) << name;
        ASSERT_GT(a.size(), 0u) << name;
        EXPECT_LE(a.size(), (size_t)(3 * 44100)) << name;
        float peak = 0.0f;
        for (float v : a) peak = std::max(peak, fabsf(v));
        EXPECT_NEAR(peak, 0.7f, 1e-4f) << name;
        EXPECT_LT(fabsf(a.back()), 1e-3f) << name;
    }
    std::vector<float> none;
    EXPECT_FALSE(AudioSynth_Space("space_nope", 7u, none));
}

// A ramp is as far as a signal gets from looping: only the crossfade brings its end back to its start.
TEST(AudioSynthSpace, LoopJoinsItsEndToItsStart) {
    std::vector<float> a;
    Loop(a, 1.0f, 0.25f, [](float t) { return t; });
    ASSERT_EQ(a.size(), (size_t)44100);
    EXPECT_NEAR(a.front(), a.back(), 0.001f);
}

TEST(AudioSynthSpace, TheEngineLoopsWithoutASeam) {
    std::vector<float> a;
    ASSERT_TRUE(AudioSynth_Space("space_engine", 7u, a));
    ASSERT_EQ(a.size(), (size_t)(4 * 44100));
    float peak = 0.0f, step = 0.0f;
    for (size_t i = 0; i < a.size(); ++i) {
        peak = std::max(peak, fabsf(a[i]));
        if (i) step = std::max(step, fabsf(a[i] - a[i - 1]));
    }
    EXPECT_NEAR(peak, 0.7f, 1e-4f);
    EXPECT_LE(fabsf(a.front() - a.back()), step);
}
#endif // RAYLIBGAME_UNIT_TESTS
