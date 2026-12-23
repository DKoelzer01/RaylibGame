#include "audiosynth_spells.h"

#include <algorithm>
#include <cmath>
#include <random>

namespace {
    constexpr int kRate = 44100;
    constexpr float kTau = 6.2831853f;

    // How a mana kind sounds (all GUESSes, to be judged by ear): its pitch, the share of noise against tone, and a tremolo.
    struct Voice { const char* kind; float hz, noise, wobbleHz; };
    constexpr Voice kVoices[] = {
        { "earth", 110.0f, 0.50f, 5.0f },  { "water", 300.0f, 0.35f, 9.0f },  { "fire", 220.0f, 0.70f, 14.0f },
        { "air", 520.0f, 0.80f, 4.0f },    { "steam", 380.0f, 0.85f, 7.0f },  { "magma", 90.0f, 0.60f, 6.0f },
        { "life", 440.0f, 0.05f, 5.0f },   { "storm", 260.0f, 0.55f, 28.0f }, { "mist", 480.0f, 0.60f, 3.0f },
        { "shard", 880.0f, 0.30f, 18.0f }, { "frost", 720.0f, 0.15f, 11.0f }, { "void", 70.0f, 0.20f, 2.0f },
        { "still", 330.0f, 0.02f, 0.5f },  { "drought", 200.0f, 0.65f, 3.0f }, { "rot", 130.0f, 0.45f, 8.0f },
        { "aether", 600.0f, 0.05f, 6.0f }, { "none", 400.0f, 0.20f, 6.0f },
    };

    // `seconds` of f(t, u = t / seconds), peak-normalised to `peak`, the ends faded so nothing clicks.
    template <class F> std::vector<float> Render(float seconds, float peak, F f) {
        const int n = (int)(seconds * kRate), fade = kRate / 200;
        std::vector<float> a(n);
        float m = 0.0f;
        for (int i = 0; i < n; ++i) {
            a[i] = f((float)i / kRate, (float)i / n) * std::min(1.0f, (float)std::min(i, n - 1 - i) / fade);
            m = std::max(m, fabsf(a[i]));
        }
        if (m > 1e-6f) for (float& v : a) v *= peak / m;
        return a;
    }
}

bool AudioSynth_SpellCue(const std::string& name, unsigned seed, std::vector<float>& out) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<float> noise(-1.0f, 1.0f);
    float phase = 0.0f, lp = 0.0f;
    auto tone = [&](float hz) { phase = fmodf(phase + kTau * hz / kRate, kTau); return sinf(phase); };
    auto hiss = [&](float cut) { lp += (noise(rng) - lp) * cut; return lp; };

    if (name == "potion_drink") { // three gulps, each a short falling blip
        out = Render(0.55f, 0.4f, [&](float t, float) {
            const float g = fmodf(t, 0.18f) / 0.18f;
            return tone(420.0f - 250.0f * g) * powf(sinf(3.14159f * std::min(1.0f, g * 1.5f)), 2.0f) + hiss(0.1f) * 0.15f * (1.0f - g);
        });
        return true;
    }
    if (name == "essence_fizzle") { // a high sputter dying away
        float gate = 1.0f;
        int left = 0;
        out = Render(0.6f, 0.4f, [&](float, float u) {
            if (--left <= 0) { left = kRate / 80; gate = noise(rng) > -0.2f ? 1.0f : 0.1f; }
            const float x = noise(rng);
            lp += (x - lp) * (0.6f - 0.45f * u);
            return (x - lp) * gate * (1.0f - u) * (1.0f - u);
        });
        return true;
    }
    if (name == "ritual_start") { // a low chord swelling up
        out = Render(1.6f, 0.5f, [&](float t, float u) {
            const float s = sinf(kTau * 110.0f * t) + 0.6f * sinf(kTau * 165.0f * t) + 0.4f * sinf(kTau * 220.5f * t);
            return s * sinf(3.14159f * powf(u, 0.7f)) * (0.85f + 0.15f * sinf(kTau * 5.0f * t));
        });
        return true;
    }
    if (name == "ritual_refuse") { // two dull falling notes
        out = Render(0.5f, 0.4f, [&](float, float u) {
            const float n = u < 0.5f ? u * 2.0f : u * 2.0f - 1.0f;
            return (tone(u < 0.5f ? 196.0f : 139.0f) + hiss(0.05f) * 0.3f) * (1.0f - n);
        });
        return true;
    }

    int phaseKind = -1; // 0 wind-up, 1 release, 2 impact
    const char* const prefixes[] = { "spell_windup_", "spell_release_", "spell_impact_" };
    std::string kind;
    for (int i = 0; i < 3; ++i)
        if (name.rfind(prefixes[i], 0) == 0) { phaseKind = i; kind = name.substr(std::string(prefixes[i]).size()); break; }
    if (phaseKind < 0) return false;
    const Voice* v = nullptr;
    for (const Voice& c : kVoices) if (kind == c.kind) v = &c;
    if (!v) return false;
    const float cut = std::min(0.8f, v->hz * 4.0f / kRate * kTau); // the noise's low-pass follows the pitch
    auto body = [&](float hz, float t) {
        const float trem = 0.75f + 0.25f * sinf(kTau * v->wobbleHz * t);
        return (tone(hz) * (1.0f - v->noise) + hiss(cut) * v->noise * 2.0f) * trem;
    };
    if (phaseKind == 0) // swelling and rising
        out = Render(kSpellWindupSeconds, 0.35f, [&](float t, float u) { return body(v->hz * (0.6f + 0.8f * u), t) * u * sqrtf(u); });
    else if (phaseKind == 1) // a quick falling whoosh
        out = Render(0.3f, 0.5f, [&](float t, float u) { return body(v->hz * (2.0f - 1.2f * u), t) * sinf(3.14159f * std::min(1.0f, sqrtf(u))); });
    else // a crack and a low thump ringing out
        out = Render(0.45f, 0.6f, [&](float t, float u) {
            const float crack = noise(rng) * expf(-t * 60.0f);
            return crack * 0.6f + body(v->hz * (1.0f - 0.4f * u), t) * expf(-t * 9.0f);
        });
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(AudioSynthSpells, EveryCueIsBoundedAndRepeats) {
    std::vector<std::string> names = { "potion_drink", "essence_fizzle", "ritual_start", "ritual_refuse" };
    for (const char* k : { "earth", "water", "fire", "air", "steam", "magma", "life", "storm", "mist", "shard", "frost", "void",
                           "still", "drought", "rot", "aether", "none" })
        for (const char* p : { "spell_windup_", "spell_release_", "spell_impact_" }) names.push_back(std::string(p) + k);
    for (const std::string& n : names) {
        std::vector<float> a, b;
        ASSERT_TRUE(AudioSynth_SpellCue(n, 5u, a)) << n;
        ASSERT_TRUE(AudioSynth_SpellCue(n, 5u, b)) << n;
        EXPECT_EQ(a, b) << n;
        float m = 0.0f;
        for (float v : a) m = std::max(m, std::fabs(v));
        EXPECT_GT(m, 0.1f) << n;
        EXPECT_LE(m, 0.61f) << n;
    }
}

TEST(AudioSynthSpells, KindsAndPhasesDiffer) {
    std::vector<float> fire, frost, hit;
    ASSERT_TRUE(AudioSynth_SpellCue("spell_release_fire", 5u, fire));
    ASSERT_TRUE(AudioSynth_SpellCue("spell_release_frost", 5u, frost));
    ASSERT_TRUE(AudioSynth_SpellCue("spell_impact_fire", 5u, hit));
    EXPECT_NE(fire, frost);
    EXPECT_NE(fire, hit);
    std::vector<float> none;
    EXPECT_FALSE(AudioSynth_SpellCue("spell_release_coal", 5u, none));
    EXPECT_FALSE(AudioSynth_SpellCue("spell_sing_fire", 5u, none));
    EXPECT_FALSE(AudioSynth_SpellCue("drip", 5u, none));
}
#endif
