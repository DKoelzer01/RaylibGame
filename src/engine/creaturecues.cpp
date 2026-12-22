#include "creaturecues.h"

#include "audio.h"
#include "playercues.h" // CueRecipe, Cue_Synth

#include <algorithm>
#include <cmath>
#include <random>

namespace {
    constexpr int kRate = 44100;
    constexpr AudioPriority kLow = AudioPriority::Low, kNormal = AudioPriority::Normal, kHigh = AudioPriority::High;

    struct Row { const char* name; float volume; AudioPriority priority; float range; CueRecipe r; };
    const Row kRows[] = {
        // name             volume priority range   seconds  f0     f1     tone  noise lp     decay  hits
        { "shield_absorb",   0.7f,  kNormal, 40.0f, { 0.25f,  620,   540,   1.0f, 0.15f, 0.50f, 12.0f, 1 } },
        { "shield_break",    0.9f,  kHigh,   50.0f, { 0.6f,   1100,  180,   0.6f, 0.9f,  0.60f, 6.0f,  3 } },
        { "foe_shot_stone",  0.7f,  kNormal, 40.0f, { 0.28f,  160,   90,    0.2f, 1.0f,  0.14f, 9.0f,  1 } },
        { "foe_shot_spear",  0.7f,  kNormal, 40.0f, { 0.38f,  130,   70,    0.3f, 1.0f,  0.20f, 7.0f,  1 } },
        { "foe_shot_dart",   0.7f,  kNormal, 40.0f, { 0.3f,   1500,  500,   0.7f, 0.5f,  0.55f, 10.0f, 1 } },
        { "foe_shot_pass",   0.6f,  kNormal, 12.0f, { 0.22f,  700,   350,   0.2f, 1.0f,  0.35f, 8.0f,  1 } },
        { "foe_shot_impact", 0.5f,  kLow,    30.0f, { 0.14f,  210,   90,    0.4f, 1.0f,  0.20f, 30.0f, 1 } },
        { "shot_hit",        0.7f,  kHigh,   0.0f,  { 0.22f,  110,   50,    0.8f, 0.9f,  0.25f, 18.0f, 1 } },
        { "shot_parried",    0.7f,  kHigh,   0.0f,  { 0.35f,  1900,  2600,  1.0f, 0.15f, 0.60f, 10.0f, 1 } },
        { "shot_blocked",    0.7f,  kHigh,   0.0f,  { 0.2f,   240,   190,   0.7f, 0.7f,  0.12f, 22.0f, 2 } },
        { "shot_dodged",     0.5f,  kNormal, 0.0f,  { 0.2f,   500,   900,   0.1f, 1.0f,  0.25f, 11.0f, 1 } },
        { "foe_drop",        0.9f,  kHigh,   40.0f, { 0.5f,   90,    40,    0.8f, 1.0f,  0.07f, 8.0f,  1 } },
        { "foe_theft",       0.7f,  kHigh,   40.0f, { 0.32f,  880,   1320,  0.9f, 0.3f,  0.40f, 9.0f,  2 } },
        { "foe_feint",       0.6f,  kNormal, 30.0f, { 0.24f,  260,   140,   0.5f, 0.8f,  0.10f, 6.0f,  1 } },
        { "footfall_large",  0.5f,  kLow,    25.0f, { 0.16f,  75,    45,    0.7f, 0.8f,  0.05f, 26.0f, 1 } },
    };
    static_assert(sizeof kRows / sizeof kRows[0] == (size_t)CreatureCue::Count, "one row per cue");

    const Row* RowOf(CreatureCue c) { return (int)c >= 0 && c < CreatureCue::Count ? &kRows[(int)c] : nullptr; }

    // "creature_<event>_<voice>" for the passive voices: grazer (a low wavering bleat), fowl (short rising clucks),
    // neutral (a short plain "uh"). Each call: `calls` voiced bursts, the pitch sliding f0 -> f1.
    bool Passive(const std::string& name, unsigned seed, std::vector<float>& out) {
        if (name.rfind("creature_", 0) != 0) return false;
        const size_t us = name.find('_', 9);
        if (us == std::string::npos) return false;
        const std::string event = name.substr(9, us - 9), voice = name.substr(us + 1);
        const int e = event == "idle" ? 0 : event == "alert" ? 1 : event == "telegraph" ? 2 : event == "hurt" ? 3 : event == "death" ? 4 : -1;
        const int v = voice == "grazer" ? 0 : voice == "fowl" ? 1 : voice == "neutral" ? 2 : -1;
        if (e < 0 || v < 0) return false;
        static const float kLen[3][5] = { { 0.8f, 0.5f, 0.5f, 0.35f, 1.1f }, { 0.4f, 0.4f, 0.4f, 0.22f, 0.7f }, { 0.3f, 0.3f, 0.35f, 0.28f, 0.8f } };
        static const float kF0[5] = { 1.0f, 1.15f, 0.9f, 1.4f, 1.1f }, kF1[5] = { 0.95f, 1.15f, 1.2f, 1.05f, 0.55f };
        const float base = v == 0 ? 230.0f : v == 1 ? 620.0f : 170.0f;
        const int calls = v == 1 && (e == 0 || e == 1) ? 3 : 1;
        const float seconds = kLen[v][e], burst = seconds / calls;
        std::mt19937 rng(seed);
        std::uniform_real_distribution<float> n(-1.0f, 1.0f);
        out.assign((size_t)(seconds * kRate), 0.0f);
        float phase = 0.0f, lp = 0.0f, peak = 0.0f;
        for (size_t i = 0; i < out.size(); ++i) {
            const float t = (float)i / kRate, tau = fmodf(t, burst), u = tau / burst;
            const float slide = v == 1 && e != 4 ? 1.0f + 0.5f * u : kF0[e] + (kF1[e] - kF0[e]) * (t / seconds); // a cluck rises
            phase += 6.2831853f * base * slide / kRate;
            lp += (n(rng) - lp) * 0.2f;
            const float voiced = v == 0 ? (sinf(phase) + 0.6f * sinf(2 * phase) + 0.3f * sinf(3 * phase)) * (0.65f + 0.35f * sinf(6.2831853f * 9.0f * t))
                               : v == 1 ? sinf(phase) + 0.4f * sinf(3 * phase)
                                        : sinf(phase) + 0.5f * sinf(2 * phase) + 0.15f * sinf(3 * phase);
            const float env = std::min(1.0f, tau * 60.0f) * std::min(1.0f, (burst - tau) * (v == 1 ? 40.0f : 8.0f));
            out[i] = (voiced + lp * (v == 2 ? 0.3f : 0.2f)) * env;
            peak = std::max(peak, fabsf(out[i]));
        }
        if (peak > 1e-6f) for (float& s : out) s *= 0.7f / peak;
        return true;
    }
}

const char* CreatureCue_Name(CreatureCue c) { const Row* r = RowOf(c); return r ? r->name : ""; }
float CreatureCue_Range(CreatureCue c) { const Row* r = RowOf(c); return r ? r->range : 0.0f; }

void CreatureCue_Play(CreatureCue c) {
    const Row* r = RowOf(c);
    if (r && Audio_V2()) Audio_PlaySound(Audio_Sound(r->name), AudioBus::Effects, r->priority, r->volume);
}

void CreatureCue_PlayAt(CreatureCue c, const DVec3& at, float volume, float pitch) {
    const Row* r = RowOf(c);
    if (!r || !Audio_V2()) return;
    AudioAttenuation att;
    att.refDistance = 3.0f;
    att.maxDistance = r->range;
    att.lowpassDistance = 30.0f;
    Audio_PlaySoundAt(Audio_Sound(r->name), at, AudioBus::Creatures, r->priority, r->volume * volume, pitch, att);
}

bool AudioSynth_CreatureCue(const std::string& name, unsigned seed, std::vector<float>& out) {
    for (const Row& row : kRows)
        if (name == row.name) { out = Cue_Synth(row.r, seed); return true; }
    return Passive(name, seed, out);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

TEST(CreatureCues, EveryCueAndPassiveVoiceResolvesAndIsAudible) {
    std::vector<std::string> names;
    for (int i = 0; i < (int)CreatureCue::Count; ++i) names.push_back(CreatureCue_Name((CreatureCue)i));
    for (const char* e : { "idle", "hurt", "death" })
        for (const char* v : { "grazer", "fowl", "neutral" }) names.push_back(std::string("creature_") + e + "_" + v);
    for (const std::string& name : names) {
        EXPECT_TRUE(Audio_HasProcedural(name.c_str())) << name;
        std::vector<float> a;
        ASSERT_TRUE(AudioSynth_CreatureCue(name, 3u, a)) << name;
        float peak = 0.0f;
        for (float s : a) peak = std::max(peak, fabsf(s));
        EXPECT_NEAR(peak, 0.7f, 1e-3f) << name;
    }
    std::vector<float> none;
    EXPECT_FALSE(AudioSynth_CreatureCue("creature_idle_beast", 1u, none)); // AudioSynth_Creature's
    EXPECT_FALSE(AudioSynth_CreatureCue("creature_sing_grazer", 1u, none));
}
#endif
