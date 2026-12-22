#include "audiosynth_lines.h"

#include <algorithm>
#include <cmath>
#include <random>

namespace {
    constexpr int kRate = 44100;
    constexpr float kTau = 6.2831853f;

    // A seamless loop of `seconds`: f(t) over seconds + xfade, the tail blended into the head, then peak 0.7.
    template <typename F>
    std::vector<float> LineLoop(float seconds, float xfade, F f) {
        const int len = (int)(seconds * kRate), x = (int)(xfade * kRate);
        std::vector<float> a(len + x);
        for (int i = 0; i < len + x; ++i) a[i] = f((float)i / kRate);
        for (int i = 0; i < x; ++i) { const float w = (float)i / x; a[i] = a[i] * w + a[len + i] * (1.0f - w); }
        a.resize(len);
        float peak = 0.0f;
        for (float s : a) peak = std::max(peak, fabsf(s));
        if (peak > 0.0f) for (float& s : a) s *= 0.7f / peak;
        return a;
    }
}

bool AudioSynth_MachineLine(const std::string& name, unsigned seed, std::vector<float>& out) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<float> n(-1.0f, 1.0f), u(0.0f, 1.0f);
    float lp = 0.0f, lp2 = 0.0f, env = 0.0f;
    if (name == "hum_mana") { // a soft shimmer: high, slightly detuned sines, each swelling at its own slow rate
        out = LineLoop(4.0f, 0.5f, [&](float t) {
            static const float f[4] = { 440.0f, 660.5f, 881.0f, 1321.5f }, swell[4] = { 0.5f, 0.75f, 1.25f, 1.75f };
            float s = 0.0f;
            for (int k = 0; k < 4; ++k) s += sinf(kTau * f[k] * t) * (0.55f + 0.45f * sinf(kTau * swell[k] * t + (float)k)) / (float)(k + 1);
            return s;
        });
    } else if (name == "loop_belt") { // rollers ticking 12 times a second over a low rolling noise
        out = LineLoop(2.0f, 0.25f, [&](float t) {
            const float ph = fmodf(t * 12.0f, 1.0f), x = n(rng);
            lp += (x - lp) * 0.08f;
            lp2 += (x - lp2) * 0.35f;
            return lp * 1.6f + lp2 * 0.5f * expf(-ph * 25.0f);
        });
    } else if (name == "loop_pipe") { // water in a pipe: a muffled rush with a few bubbles
        out = LineLoop(3.0f, 0.5f, [&](float t) {
            lp += (n(rng) - lp) * 0.12f;
            lp2 += (lp - lp2) * 0.12f;
            if (u(rng) < 8.0f / kRate) env = 0.5f + 0.5f * u(rng);
            env *= 0.998f;
            return lp2 * 3.0f * (0.8f + 0.2f * sinf(kTau * t)) + env * 0.15f * sinf(kTau * (300.0f + 300.0f * env) * t);
        });
    } else if (name == "loop_cable") { // a powered cable: a thin 100 Hz buzz with a crackle now and then
        out = LineLoop(2.0f, 0.25f, [&](float t) {
            float s = 0.0f;
            for (int k = 1; k <= 11; k += 2) s += sinf(kTau * 100.0f * k * t) / (float)k;
            if (u(rng) < 3.0f / kRate) env = 1.0f;
            env *= 0.99f;
            return 0.3f * s + env * n(rng) * 0.3f;
        });
    } else return false;
    return true;
}
