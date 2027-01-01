#include "remoteactions.h"
#include "audio.h"
#include <algorithm>
#include <unordered_map>
#include <raymath.h>

namespace {

struct Watcher {
    int prevAction = 0;
    float prevPhase = 0.0f;
    bool fired = false;
    double lastCue = -1.0;
};

std::unordered_map<uint32_t, Watcher> watchers;
void (*cueSink)(uint32_t session, int sfx, float volume, float pitch, DVec3 at) = nullptr;

} // namespace

void HandSwing_Step(HandSwing& h, int swings, float swingTime, int kind, float dt) {
    if (h.seen >= 0 && swings != h.seen) {
        h.action = kind;
        h.phase = 0.0f;
    } else if (h.action != 0) {
        h.phase += dt / std::max(swingTime, 0.1f);
        if (h.phase >= 1.0f) { h.action = 0; h.phase = 0.0f; }
    }
    h.seen = swings;
}

void RemoteActionSounds_SetCueSink(void (*fn)(uint32_t session, int sfx, float volume, float pitch, DVec3 at)) {
    cueSink = fn;
}

void RemoteActionSounds_Update(const std::vector<AvatarState>& others, double now) {
    for (const auto& a : others) {
        Watcher& w = watchers[a.session];

        // 1. Reset fired on action change or idle
        if (a.action == 0 || a.action != w.prevAction)
            w.fired = false;

        // 2. Detect swing midpoint crossing: due -> fire, rate limit + cull, play
        if (a.action != 0 && !w.fired && w.prevPhase < 0.5f && a.actionPhase >= 0.5f) {
            w.fired = true;

            // Rate limit: skip when last cue was less than 0.2 s ago
            bool rateLimited = (w.lastCue >= 0.0 && now - w.lastCue < 0.2);

            // Cull: skip when beyond 48 m from the listener
            const DVec3 at = a.position;
            bool culled = Vector3Distance(at.toFloat(), Audio_GetListener().pos.toFloat()) > 48.0f;

            // Determine sound parameters
            int sfx = -1;
            float volume = 0.0f, pitch = 0.0f;
            switch (a.action) {
                case 1: sfx = (int)Sfx::Dig;   volume = 0.45f; pitch = 1.4f; break;
                case 2: sfx = (int)Sfx::Chop;   volume = 0.45f; pitch = 0.6f; break;
                case 3: sfx = (int)Sfx::Build; volume = 0.5f;  pitch = 1.2f; break;
                default: break;
            }

            if (!rateLimited && !culled && sfx >= 0) {
                if (cueSink)
                    cueSink(a.session, sfx, volume, pitch, at);
                else
                    Audio_PlayAt((Sfx)sfx, at, volume, pitch);
                w.lastCue = now;
            }
        }

        // 3. Wrapped: new swing (phase decreased)
        if (a.actionPhase < w.prevPhase)
            w.fired = false;

        // 4. Save state for next frame
        w.prevAction = a.action;
        w.prevPhase = a.actionPhase;
    }

    // Prune: keep only sessions present in others when the map grows too large
    if (watchers.size() > others.size() + 8) {
        std::unordered_map<uint32_t, Watcher> pruned;
        for (const auto& a : others) {
            auto it = watchers.find(a.session);
            if (it != watchers.end())
                pruned[a.session] = it->second;
        }
        watchers = std::move(pruned);
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

// Global variables for the test sink (function pointers can't capture)
static int g_cueCount = 0;
static uint32_t g_lastSession = 0;
static int g_lastSfx = 0;
static float g_lastVolume = 0.0f, g_lastPitch = 0.0f;
static DVec3 g_lastAt{};

static void TestCueSink(uint32_t session, int sfx, float volume, float pitch, DVec3 at) {
    ++g_cueCount;
    g_lastSession = session;
    g_lastSfx = sfx;
    g_lastVolume = volume;
    g_lastPitch = pitch;
    g_lastAt = at;
}

TEST(RemoteActionSounds, OneCuePerSwingEpisode) {
    RemoteActionSounds_SetCueSink(TestCueSink);
    g_cueCount = 0;

    // Avatar at DVec3(Vector3{10,0,0}), session 7
    AvatarState a;
    a.session = 7;
    a.position = DVec3(Vector3{ 10, 0, 0 });
    a.action = 1;

    // Phase sequence: 0.2, 0.6, 0.9, 0.1, 0.7, then action=0
    const float phases[] = { 0.2f, 0.6f, 0.9f, 0.1f, 0.7f };
    double now = 0.0;

    for (float phase : phases) {
        a.actionPhase = phase;
        RemoteActionSounds_Update({ a }, now);
        now += 0.25; // increments > 0.2 to avoid rate limit on second cue
    }

    // End episode
    a.action = 0;
    a.actionPhase = 0.0f;
    RemoteActionSounds_Update({ a }, now);

    // Expect exactly 2 cues (one per swing episode: phase crossed 0.5 twice)
    EXPECT_EQ(g_cueCount, 2);
    EXPECT_EQ(g_lastSession, 7u);
    EXPECT_EQ(g_lastSfx, (int)Sfx::Dig);
    EXPECT_FLOAT_EQ(g_lastVolume, 0.45f);
    EXPECT_FLOAT_EQ(g_lastPitch, 1.4f);
    EXPECT_DOUBLE_EQ(g_lastAt.x, 10.0);
    EXPECT_DOUBLE_EQ(g_lastAt.y, 0.0);
    EXPECT_DOUBLE_EQ(g_lastAt.z, 0.0);

    RemoteActionSounds_SetCueSink(nullptr);
}

TEST(RemoteActionSounds, CueValuesRateLimitAndCull) {
    RemoteActionSounds_SetCueSink(TestCueSink);

    // (a) Action 2 -> Chop 0.45/0.6
    g_cueCount = 0;
    {
        AvatarState a;
        a.session = 1;
        a.position = DVec3(Vector3{ 10, 0, 0 });
        a.action = 2;
        a.actionPhase = 0.6f;
        // Fresh watcher: prevAction=0, action=2 -> fired=false; prevPhase=0 < 0.5, actionPhase=0.6 >= 0.5 -> cue
        RemoteActionSounds_Update({ a }, 10.0);
        EXPECT_EQ(g_cueCount, 1);
        EXPECT_EQ(g_lastSfx, (int)Sfx::Chop);
        EXPECT_FLOAT_EQ(g_lastVolume, 0.45f);
        EXPECT_FLOAT_EQ(g_lastPitch, 0.6f);
    }

    // (a) Action 3 -> Build 0.5/1.2
    g_cueCount = 0;
    {
        AvatarState a;
        a.session = 10; // fresh session to avoid interference
        a.position = DVec3(Vector3{ 10, 0, 0 });
        a.action = 3;
        a.actionPhase = 0.6f;
        RemoteActionSounds_Update({ a }, 10.5);
        EXPECT_EQ(g_cueCount, 1);
        EXPECT_EQ(g_lastSfx, (int)Sfx::Build);
        EXPECT_FLOAT_EQ(g_lastVolume, 0.5f);
        EXPECT_FLOAT_EQ(g_lastPitch, 1.2f);
    }

    // (a) Action 9 -> none
    g_cueCount = 0;
    {
        AvatarState a;
        a.session = 11;
        a.position = DVec3(Vector3{ 10, 0, 0 });
        a.action = 9;
        a.actionPhase = 0.6f;
        RemoteActionSounds_Update({ a }, 11.0);
        EXPECT_EQ(g_cueCount, 0);
    }

    // (b) Episodes at now 0.0 and 0.1 -> 1 cue (rate limit)
    g_cueCount = 0;
    {
        AvatarState a;
        a.session = 20;
        a.position = DVec3(Vector3{ 10, 0, 0 });
        a.action = 1;
        a.actionPhase = 0.6f;
        RemoteActionSounds_Update({ a }, 0.0);
        EXPECT_EQ(g_cueCount, 1);

        // Second episode at now=0.1 (rate limit: 0.1 - 0.0 = 0.1 < 0.2 -> skip)
        a.action = 0;
        a.actionPhase = 0.0f;
        RemoteActionSounds_Update({ a }, 0.05);
        a.action = 1;
        a.actionPhase = 0.6f;
        RemoteActionSounds_Update({ a }, 0.1);
        EXPECT_EQ(g_cueCount, 1);
    }

    // (c) Distance culling
    g_cueCount = 0;
    {
        Audio_SetListener(DVec3(Vector3{ 0, 0, 0 }), Vector3{ 0, 1, 0 }, Vector3{ 0, 0, 1 });

        // Avatar at {60,0,0}: distance 60 > 48 -> no cue
        AvatarState a;
        a.session = 30;
        a.position = DVec3(Vector3{ 60, 0, 0 });
        a.action = 1;
        a.actionPhase = 0.6f;
        RemoteActionSounds_Update({ a }, 100.0);
        EXPECT_EQ(g_cueCount, 0);

        // Avatar at {10,0,0}: distance 10 <= 48 -> cue
        a.session = 40;
        a.position = DVec3(Vector3{ 10, 0, 0 });
        a.action = 1;
        a.actionPhase = 0.6f;
        RemoteActionSounds_Update({ a }, 100.5);
        EXPECT_EQ(g_cueCount, 1);
    }

    RemoteActionSounds_SetCueSink(nullptr);
}

TEST(RemoteActionSounds, PrunesSessionsThatLeft) {
    RemoteActionSounds_SetCueSink(TestCueSink);
    g_cueCount = 0;

    // 12 avatars, sessions 1..12, each action=1 phase=0.4, now=0 -> no cue (phase < 0.5)
    std::vector<AvatarState> many;
    for (uint32_t s = 1; s <= 12; ++s) {
        AvatarState a;
        a.session = s;
        a.position = DVec3(Vector3{ 10, 0, 0 });
        a.action = 1;
        a.actionPhase = 0.4f;
        many.push_back(a);
    }
    RemoteActionSounds_Update(many, 0.0);
    EXPECT_EQ(g_cueCount, 0);

    // Update with only session 1: prune triggers because watchers.size()=12 > others.size()=1+8=9
    AvatarState single;
    single.session = 1;
    single.position = DVec3(Vector3{ 10, 0, 0 });
    single.action = 0;
    single.actionPhase = 0.0f;
    RemoteActionSounds_Update({ single }, 0.5);

    // Now session 12 should be a fresh watcher: action=1, phase 0.2 -> 0.6 (now=1)
    g_cueCount = 0;
    AvatarState fresh;
    fresh.session = 12;
    fresh.position = DVec3(Vector3{ 10, 0, 0 });
    fresh.action = 1;
    fresh.actionPhase = 0.2f;
    RemoteActionSounds_Update({ fresh }, 1.0);
    EXPECT_EQ(g_cueCount, 0);

    fresh.actionPhase = 0.6f;
    RemoteActionSounds_Update({ fresh }, 1.25);
    EXPECT_EQ(g_cueCount, 1);
    EXPECT_EQ(g_lastSession, 12u);

    RemoteActionSounds_SetCueSink(nullptr);
}

// Our swing, as another player's client hears it: one cue per stroke, sampled every third frame (20 Hz).
TEST(RemoteActionSounds, OwnSwingsCueOnceEachAtTheWatcher) {
    RemoteActionSounds_SetCueSink(TestCueSink);
    Audio_SetListener(DVec3(Vector3{ 0, 0, 0 }), Vector3{ 0, 1, 0 }, Vector3{ 0, 0, 1 });
    g_cueCount = 0;
    HandSwing hands;
    AvatarState a;
    a.session = 50;
    a.position = DVec3(Vector3{ 10, 0, 0 });
    int swings = 4; // strokes made before joining make no swing
    for (int frame = 0; frame < 120; ++frame) {
        if (frame == 10 || frame == 28 || frame == 90) ++swings; // two strokes back to back, then one after a pause
        HandSwing_Step(hands, swings, 0.3f, 2, 1.0f / 60.0f);
        if (frame < 10) EXPECT_EQ(hands.action, 0);
        a.action = (uint8_t)hands.action;
        a.actionPhase = hands.phase;
        if (frame % 3 == 0) RemoteActionSounds_Update({ a }, 200.0 + frame / 60.0);
    }
    EXPECT_EQ(g_cueCount, 3);
    EXPECT_FLOAT_EQ(g_lastPitch, 0.6f);
    EXPECT_EQ(hands.action, 0);

    ++swings;
    HandSwing_Step(hands, swings, 0.3f, 0, 1.0f / 60.0f); // a shot
    EXPECT_EQ(hands.action, 0);

    RemoteActionSounds_SetCueSink(nullptr);
}

TEST(RemoteActionSounds, EmptyListIsSilent) {
    RemoteActionSounds_SetCueSink(TestCueSink);
    g_cueCount = 0;

    // Update with an empty list, now=0 -> no cue, no crash
    RemoteActionSounds_Update({}, 0.0);
    EXPECT_EQ(g_cueCount, 0);

    // One avatar session 3 swinging (phase 0.2 -> 0.6) -> 1 cue
    AvatarState a;
    a.session = 3;
    a.position = DVec3(Vector3{ 10, 0, 0 });
    a.action = 1;
    a.actionPhase = 0.2f;
    RemoteActionSounds_Update({ a }, 1.0);
    EXPECT_EQ(g_cueCount, 0);

    a.actionPhase = 0.6f;
    RemoteActionSounds_Update({ a }, 1.5);
    EXPECT_EQ(g_cueCount, 1);
    EXPECT_EQ(g_lastSession, 3u);

    RemoteActionSounds_SetCueSink(nullptr);
}

#endif // RAYLIBGAME_UNIT_TESTS
