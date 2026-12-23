#include "uicues.h"

#include "audio.h"

#include <raylib.h>
#include <algorithm>
#include <cmath>
#include <random>

namespace {
    constexpr int kRate = 44100;

    // A recipe: `notes` equal notes over `seconds`, the k-th at f0 * step^k, plus a share of noise; each fades at `decay` 1/s.
    struct Recipe { float seconds, f0, step, noise, decay; int notes; };
    struct Row { const char* name; float volume; AudioPriority priority; double gap; Recipe r; };
    constexpr AudioPriority kLow = AudioPriority::Low, kNormal = AudioPriority::Normal, kHigh = AudioPriority::High;

    const Row kRows[] = {
        // name                volume priority gap     seconds  f0    step   noise decay  notes
        { "ui_hover",          0.12f, kLow,    0.05, { 0.02f,  1800, 1.0f,  0.1f, 150.0f, 1 } },
        { "ui_click",          0.30f, kNormal, 0.03, { 0.035f, 1200, 1.0f,  0.3f, 110.0f, 1 } },
        { "ui_slider",         0.18f, kLow,    0.08, { 0.02f,  1500, 1.0f,  0.2f, 150.0f, 1 } },
        { "ui_inventory_open", 0.30f, kNormal, 0.10, { 0.12f,  520,  1.5f,  0.1f, 30.0f,  2 } },
        { "ui_inventory_close",0.30f, kNormal, 0.10, { 0.12f,  780,  0.667f,0.1f, 30.0f,  2 } },
        { "ui_tab",            0.25f, kNormal, 0.05, { 0.04f,  900,  1.0f,  0.2f, 100.0f, 1 } },
        { "ui_hotbar",         0.22f, kLow,    0.04, { 0.03f,  700,  1.0f,  0.4f, 130.0f, 1 } },
        { "ui_level_up",       0.55f, kHigh,   1.00, { 0.60f,  523,  1.26f, 0.0f, 9.0f,   4 } },
        { "ui_quest_task",     0.45f, kNormal, 1.00, { 0.30f,  660,  1.5f,  0.0f, 12.0f,  2 } },
        { "ui_research",       0.45f, kNormal, 1.00, { 0.45f,  440,  1.335f,0.0f, 9.0f,   3 } },
        { "ui_chat",           0.30f, kNormal, 1.00, { 0.10f,  880,  1.335f,0.0f, 35.0f,  2 } },
        { "ui_invite",         0.45f, kHigh,   1.00, { 0.50f,  587,  1.335f,0.0f, 10.0f,  4 } },
        { "ui_trade",          0.40f, kNormal, 0.15, { 0.16f,  1320, 1.189f,0.1f, 35.0f,  2 } },
    };
    static_assert(sizeof kRows / sizeof kRows[0] == (size_t)UiCue::Count, "one row per cue");

    std::vector<float> Make(const Recipe& r, unsigned seed) {
        std::mt19937 rng(seed);
        std::uniform_real_distribution<float> n(-1.0f, 1.0f);
        const int len = (int)(r.seconds * kRate);
        std::vector<float> a(len);
        const float note = r.seconds / r.notes;
        float phase = 0.0f, peak = 0.0f;
        for (int i = 0; i < len; ++i) {
            const float t = (float)i / kRate;
            const int k = std::min(r.notes - 1, (int)(t / note));
            const float tau = t - k * note;
            phase += 6.2831853f * r.f0 * powf(r.step, (float)k) / kRate;
            // Each note: a 2 ms attack, the decay, and down to nothing at its end (no click).
            const float env = std::min(1.0f, tau * 500.0f) * expf(-tau * r.decay) * std::clamp((note - tau) * 300.0f, 0.0f, 1.0f);
            a[i] = (sinf(phase) * (1.0f - r.noise) + n(rng) * r.noise) * env;
            peak = std::max(peak, fabsf(a[i]));
        }
        if (peak > 1e-6f) for (float& v : a) v *= 0.7f / peak;
        return a;
    }
}

const char* UiCue_Name(UiCue c) { return (int)c >= 0 && c < UiCue::Count ? kRows[(int)c].name : ""; }

bool UiCue_Allow(double& last, double now, double gap) {
    if (now >= last && now - last < gap) return false;
    last = now;
    return true;
}

void UiCue_Play(UiCue c) {
    if ((int)c < 0 || c >= UiCue::Count || !Audio_V2()) return;
    static double last[(int)UiCue::Count];
    static bool init = false;
    if (!init) { init = true; std::fill(std::begin(last), std::end(last), -1e9); }
    const Row& row = kRows[(int)c];
    if (UiCue_Allow(last[(int)c], GetTime(), row.gap)) Audio_PlaySound(Audio_Sound(row.name), AudioBus::UI, row.priority, row.volume);
}

UiCue UiCue_ForChat(uint32_t from, uint32_t ownSession, const std::string& text) {
    if (from == 0) return text.rfind("You're invited to join ", 0) == 0 ? UiCue::Invite : UiCue::Count; // netclient.cpp's line
    return from == ownSession ? UiCue::Count : UiCue::Chat;
}

bool UiHover::update(uint64_t k, double now) {
    const bool arrived = k != key || now - seen > 0.25;
    key = k;
    seen = now;
    return arrived;
}

bool AudioSynth_UiCue(const std::string& name, unsigned seed, std::vector<float>& out) {
    for (const Row& row : kRows)
        if (name == row.name) { out = Make(row.r, seed); return true; }
    return false;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

TEST(UiCues, EveryCueResolvesThroughTheAudioDispatchAndIsShortAndAudible) {
    for (int i = 0; i < (int)UiCue::Count; ++i) {
        const char* name = UiCue_Name((UiCue)i);
        EXPECT_TRUE(Audio_HasProcedural(name)) << name;
        std::vector<float> a;
        ASSERT_TRUE(AudioSynth_UiCue(name, 3u, a)) << name;
        EXPECT_LE(a.size(), (size_t)kRate) << name;
        float peak = 0.0f;
        for (float v : a) peak = std::max(peak, fabsf(v));
        EXPECT_NEAR(peak, 0.7f, 1e-3f) << name;
    }
    std::vector<float> none;
    EXPECT_FALSE(AudioSynth_UiCue("ui_sing", 1u, none));
}

TEST(UiCues, RepeatsInsideTheGapAreDropped) {
    double last = -1e9;
    EXPECT_TRUE(UiCue_Allow(last, 10.0, 1.0));
    EXPECT_FALSE(UiCue_Allow(last, 10.5, 1.0));
    EXPECT_TRUE(UiCue_Allow(last, 11.1, 1.0));
    EXPECT_TRUE(UiCue_Allow(last, 0.0, 1.0)); // a clock that started again
}

TEST(UiCues, ChatSoundsForOthersAndInvitesOnly) {
    EXPECT_EQ(UiCue_ForChat(7, 3, "hello"), UiCue::Chat);
    EXPECT_EQ(UiCue_ForChat(3, 3, "hello"), UiCue::Count);
    EXPECT_EQ(UiCue_ForChat(0, 3, "Missing items for plank"), UiCue::Count);
    EXPECT_EQ(UiCue_ForChat(0, 3, "You're invited to join Pioneers: /team accept (or the Team screen)"), UiCue::Invite);
}

TEST(UiCues, HoverSoundsOncePerArrival) {
    UiHover h;
    EXPECT_TRUE(h.update(1, 0.0));
    EXPECT_FALSE(h.update(1, 0.016));
    EXPECT_TRUE(h.update(2, 0.032));
    EXPECT_FALSE(h.update(2, 0.1));
    EXPECT_TRUE(h.update(2, 1.0)); // left and came back
}
#endif
