#include "playercues.h"

#include "audio.h"

#include <algorithm>
#include <cmath>
#include <random>

namespace {
    constexpr int kRate = 44100;

    // A recipe: `hits` equal bursts over `seconds`, each a tone sliding f0 -> f1 (tone = its share) plus low-passed noise
    // (noise = its share, lp = the one-pole coefficient: small = dull), fading at `decay` 1/s. seconds of the Jetpack are a
    // seamless loop (decay 0). stepped: each burst holds one pitch, f0 for the first to f1 for the last (hits >= 2).
    struct Recipe { float seconds, f0, f1, tone, noise, lp, decay; int hits; bool stepped = false; };
    struct Row {
        const char* name;
        float volume;
        AudioPriority priority;
        Sfx old;                    // the old engine's placeholder; Sfx::Count: silent there
        float oldVolume, oldPitch;
        Recipe r;
    };
    constexpr Sfx kNone = Sfx::Count;
    constexpr AudioPriority kLow = AudioPriority::Low, kNormal = AudioPriority::Normal, kHigh = AudioPriority::High;
    constexpr AudioPriority kCritical = AudioPriority::Critical;

    const Row kRows[] = {
        // name               volume priority old          vol   pitch   seconds  f0     f1     tone  noise lp     decay  hits
        { "player_jump",      0.35f, kLow,    kNone,       0.0f, 1.0f, { 0.16f,   130,   260,   0.4f, 0.6f, 0.10f, 18.0f, 1 } },
        { "player_jetpack",   0.35f, kNormal, kNone,       0.0f, 1.0f, { 1.0f,    70,    70,    0.2f, 1.0f, 0.18f, 0.0f,  1 } },
        { "player_swim",      0.35f, kLow,    kNone,       0.0f, 1.0f, { 0.45f,   180,   120,   0.1f, 1.0f, 0.06f, 7.0f,  1 } },
        { "player_climb",     0.35f, kLow,    kNone,       0.0f, 1.0f, { 0.12f,   240,   200,   0.6f, 0.5f, 0.30f, 35.0f, 1 } },
        { "hurt_suffocate",   0.6f,  kHigh,   kNone,       0.0f, 1.0f, { 0.5f,    150,   90,    0.6f, 0.6f, 0.04f, 6.0f,  2 } },
        { "hurt_vacuum",      0.6f,  kHigh,   kNone,       0.0f, 1.0f, { 0.45f,   900,   300,   0.2f, 0.8f, 0.60f, 7.0f,  1 } },
        { "hurt_starve",      0.5f,  kNormal, kNone,       0.0f, 1.0f, { 0.6f,    80,    55,    0.8f, 0.5f, 0.03f, 4.0f,  1 } },
        { "hurt_poison",      0.5f,  kNormal, kNone,       0.0f, 1.0f, { 0.35f,   330,   210,   0.8f, 0.3f, 0.10f, 9.0f,  2 } },
        { "hurt_burn",        0.5f,  kNormal, kNone,       0.0f, 1.0f, { 0.3f,    100,   100,   0.1f, 1.0f, 0.70f, 9.0f,  4 } },
        { "hurt_bleed",       0.5f,  kNormal, kNone,       0.0f, 1.0f, { 0.25f,   200,   70,    0.7f, 0.5f, 0.15f, 20.0f, 1 } },
        { "player_death",     0.7f,  kHigh,   kNone,       0.0f, 1.0f, { 1.3f,    220,   55,    0.8f, 0.3f, 0.05f, 2.2f,  1 } },
        { "player_respawn",   0.6f,  kHigh,   kNone,       0.0f, 1.0f, { 0.8f,    220,   660,   0.9f, 0.1f, 0.20f, 2.0f,  1 } },
        { "player_eat",       0.5f,  kNormal, Sfx::Pickup, 0.5f, 0.8f, { 0.5f,    150,   120,   0.2f, 1.0f, 0.25f, 22.0f, 3 } },
        { "player_dodge",     0.45f, kNormal, kNone,       0.0f, 1.0f, { 0.28f,   120,   80,    0.1f, 1.0f, 0.12f, 9.0f,  1 } },
        { "player_ability",   0.6f,  kNormal, kNone,       0.0f, 1.0f, { 0.45f,   260,   780,   0.8f, 0.4f, 0.20f, 5.0f,  1 } },
        { "swing_melee",      0.4f,  kNormal, Sfx::Dig,   0.25f, 1.9f, { 0.18f,   300,   150,   0.05f, 1.0f, 0.22f, 14.0f, 1 } },
        { "hit_melee",        0.55f, kNormal, Sfx::Dig,    0.5f, 1.6f, { 0.16f,   170,   60,    0.8f, 0.8f, 0.30f, 28.0f, 1 } },
        { "shot_bow",         0.5f,  kNormal, Sfx::Jump,  0.35f, 1.7f, { 0.22f,   190,   150,   0.9f, 0.3f, 0.50f, 18.0f, 1 } },
        { "shot_throw",       0.4f,  kNormal, Sfx::Jump,  0.35f, 1.7f, { 0.2f,    240,   120,   0.1f, 1.0f, 0.15f, 12.0f, 1 } },
        { "foe_windup",       0.5f,  kHigh,   Sfx::Error,  0.5f, 0.35f, { 0.3f,    90,    150,   0.9f, 0.3f, 0.10f, 4.0f,  1 } },
        { "foe_windup_heavy", 0.8f,  kHigh,   Sfx::Error,  0.8f, 0.2f, { 0.55f,   55,    110,   0.9f, 0.4f, 0.06f, 2.0f,  1 } },
        { "foe_bite",         0.7f,  kHigh,   Sfx::Error,  0.7f, 0.5f, { 0.18f,   140,   60,    0.6f, 1.0f, 0.45f, 24.0f, 2 } },
        { "player_block",     0.7f,  kHigh,   Sfx::Error,  0.7f, 0.9f, { 0.22f,   320,   290,   0.9f, 0.6f, 0.35f, 20.0f, 1 } },
        { "player_parry",     0.7f,  kHigh,   Sfx::Error,  0.7f, 0.5f, { 0.4f,    1450,  1420,  1.0f, 0.2f, 0.60f, 9.0f,  1 } },
        { "grave_pickup",     0.6f,  kNormal, kNone,       0.0f, 1.0f, { 0.6f,    330,   495,   1.0f, 0.1f, 0.20f, 5.0f,  2 } },
        { "water_scoop",      0.5f,  kNormal, Sfx::Pickup, 0.6f, 0.6f, { 0.4f,    250,   520,   0.4f, 0.8f, 0.08f, 6.0f,  1 } },
        { "water_pour",       0.5f,  kNormal, Sfx::Dig,    0.5f, 1.6f, { 0.8f,    420,   220,   0.2f, 1.0f, 0.12f, 2.5f,  1 } },
        { "trap_dart",        0.6f,  kHigh,   Sfx::Jump,   0.6f, 1.8f, { 0.3f,    2600,  900,   0.2f, 1.0f, 0.75f, 10.0f, 1 } },
        { "meteor_impact",    0.9f,  kHigh,   Sfx::Dig,    1.0f, 0.35f, { 1.8f,    70,    30,    0.8f, 1.0f, 0.03f, 2.0f,  1 } },
        { "alarm_oxygen",          0.6f, kHigh,     kNone, 0.0f, 1.0f, { 0.6f, 880, 620, 1.0f, 0.0f, 0.50f, 1.5f, 2, true } },
        { "alarm_oxygen_critical", 0.8f, kCritical, kNone, 0.0f, 1.0f, { 0.6f, 880, 620, 1.0f, 0.0f, 0.50f, 1.5f, 2, true } },
    };
    static_assert(sizeof kRows / sizeof kRows[0] == (size_t)PlayerCue::Count, "one row per cue");

    std::vector<float> Make(const Recipe& r, unsigned seed) {
        std::mt19937 rng(seed);
        std::uniform_real_distribution<float> n(-1.0f, 1.0f);
        const bool loop = r.decay <= 0.0f;
        const int len = (int)(r.seconds * kRate), x = loop ? len / 4 : 0;
        std::vector<float> a(len + x);
        const float burst = r.seconds / r.hits;
        float lp = 0.0f, phase = 0.0f;
        for (int i = 0; i < len + x; ++i) {
            const float t = (float)i / kRate, tau = fmodf(t, burst), u = tau / burst;
            const float slide = r.stepped ? floorf(t / burst) / (r.hits - 1) : u; // 0..1 of the way f0 -> f1
            phase += 6.2831853f * (r.f0 + (r.f1 - r.f0) * slide) / kRate;
            lp += (n(rng) - lp) * r.lp;
            // Each burst: a 3 ms attack, the decay, and down to nothing at its end (no click).
            const float env = loop ? 1.0f : std::min(1.0f, tau * 330.0f) * expf(-tau * r.decay) * std::min(1.0f, (burst - tau) * 200.0f);
            a[i] = (sinf(phase) * r.tone + lp * r.noise / sqrtf(r.lp)) * env;
        }
        for (int i = 0; i < x; ++i) { const float w = (float)i / x; a[i] = a[i] * w + a[len + i] * (1.0f - w); }
        a.resize(len);
        float peak = 0.0f;
        for (float v : a) peak = std::max(peak, fabsf(v));
        if (peak > 1e-6f) for (float& v : a) v *= 0.7f / peak;
        return a;
    }
}

const char* PlayerCue_Name(PlayerCue c) { return (int)c >= 0 && c < PlayerCue::Count ? kRows[(int)c].name : ""; }
AudioPriority PlayerCue_Priority(PlayerCue c) { return (int)c >= 0 && c < PlayerCue::Count ? kRows[(int)c].priority : AudioPriority::Low; }

void PlayerCue_Play(PlayerCue c, float scale) {
    if ((int)c < 0 || c >= PlayerCue::Count) return;
    const Row& row = kRows[(int)c];
    if (Audio_V2()) Audio_PlaySound(Audio_Sound(row.name), AudioBus::Effects, row.priority, row.volume * scale);
    else if (row.old != kNone) Audio_Play(row.old, row.oldVolume * scale, row.oldPitch);
}

PlayerCue PlayerCue_ForHit(bool parried, bool dodged, bool blocked) {
    return parried ? PlayerCue::Parry : dodged ? PlayerCue::Count : blocked ? PlayerCue::Block : PlayerCue::Bite;
}

void PlayerCue_PlayHit(bool parried, bool dodged, bool blocked) {
    const PlayerCue c = PlayerCue_ForHit(parried, dodged, blocked);
    if (c != PlayerCue::Count) PlayerCue_Play(c);
    else if (!Audio_V2()) Audio_Play(Sfx::Error, 0.7f, blocked ? 0.9f : 0.5f);
}

bool AudioSynth_PlayerCue(const std::string& name, unsigned seed, std::vector<float>& out) {
    for (const Row& row : kRows)
        if (name == row.name) { out = Make(row.r, seed); return true; }
    return false;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

TEST(PlayerCues, EveryCueResolvesThroughTheAudioDispatchAndIsAudible) {
    for (int i = 0; i < (int)PlayerCue::Count; ++i) {
        const char* name = PlayerCue_Name((PlayerCue)i);
        EXPECT_TRUE(Audio_HasProcedural(name)) << name;
        std::vector<float> a;
        ASSERT_TRUE(AudioSynth_PlayerCue(name, 3u, a)) << name;
        float peak = 0.0f;
        for (float v : a) peak = std::max(peak, fabsf(v));
        EXPECT_NEAR(peak, 0.7f, 1e-3f) << name;
    }
    std::vector<float> none;
    EXPECT_FALSE(AudioSynth_PlayerCue("player_sing", 1u, none));
}

TEST(PlayerCues, TheOxygenAlarmIsTwoTonesAndCriticalWhenNearlyOut) {
    EXPECT_EQ(PlayerCue_Priority(PlayerCue::OxygenLow), AudioPriority::High);
    EXPECT_EQ(PlayerCue_Priority(PlayerCue::OxygenCritical), AudioPriority::Critical);
    std::vector<float> a;
    ASSERT_TRUE(AudioSynth_PlayerCue(PlayerCue_Name(PlayerCue::OxygenLow), 3u, a));
    const size_t half = a.size() / 2;
    int crossings[2] = { 0, 0 };
    for (size_t i = 1; i < a.size(); ++i)
        if ((a[i - 1] < 0.0f) != (a[i] < 0.0f)) ++crossings[i < half ? 0 : 1];
    EXPECT_NEAR(crossings[0], 528, 8); // 880 Hz over 0.3 s
    EXPECT_NEAR(crossings[1], 372, 8); // 620 Hz
}

TEST(PlayerCues, AHitSoundsByWhatMetItAndADodgeHasNoHitCue) {
    EXPECT_EQ(PlayerCue_ForHit(false, false, false), PlayerCue::Bite);
    EXPECT_EQ(PlayerCue_ForHit(true, false, false), PlayerCue::Parry);
    EXPECT_EQ(PlayerCue_ForHit(false, false, true), PlayerCue::Block);
    EXPECT_EQ(PlayerCue_ForHit(false, true, false), PlayerCue::Count);
}
#endif
