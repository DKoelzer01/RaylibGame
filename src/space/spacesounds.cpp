#include "spacesounds.h"

#include "audio.h"

#include <algorithm>

namespace {
    struct Cue {
        const char* name;
        AudioBus bus;
        AudioPriority priority;
        float volume;
        Sfx old;                 // the old engine's effect (Sfx::Count: none)
        float oldVolume, oldPitch;
    };
    constexpr AudioBus kFx = AudioBus::Effects, kUi = AudioBus::UI;
    constexpr AudioPriority kNormal = AudioPriority::Normal, kHigh = AudioPriority::High, kCritical = AudioPriority::Critical;
    // In SpaceCue's order.
    const Cue kCues[] = {
        { "space_board",      kFx, kNormal,   0.6f, Sfx::Count, 0.0f, 1.0f },
        { "space_exit",       kFx, kNormal,   0.6f, Sfx::Count, 0.0f, 1.0f },
        { "space_fuel",       kFx, kNormal,   0.5f, Sfx::Count, 0.0f, 1.0f },
        { "space_warp",       kUi, kNormal,   0.35f, Sfx::Count, 0.0f, 1.0f },
        { "space_autopilot",  kUi, kNormal,   0.4f, Sfx::Count, 0.0f, 1.0f },
        { "space_air_low",    kFx, kHigh,     0.6f, Sfx::Count, 0.0f, 1.0f },
        { "space_air_out",    kFx, kCritical, 0.8f, Sfx::Count, 0.0f, 1.0f },
        { "space_launch",     kFx, kHigh,     0.8f, Sfx::Build, 0.6f, 0.6f },
        { "space_land",       kFx, kNormal,   0.7f, Sfx::Build, 0.6f, 0.5f },
        { "space_impact",     kFx, kHigh,     0.8f, Sfx::Dig,   0.8f, 0.5f },
        { "space_deploy",     kFx, kNormal,   0.7f, Sfx::Build, 0.7f, 0.7f },
        { "space_dock",       kFx, kNormal,   0.7f, Sfx::Build, 0.6f, 0.8f },
        { "space_overheat",   kFx, kHigh,     0.6f, Sfx::Error, 0.6f, 0.5f }, // (#4024) no toast any more: a low buzz
        { "space_hatch_open", kFx, kNormal,   0.5f, Sfx::Pickup, 0.4f, 0.8f },
        { "space_hatch_shut", kFx, kNormal,   0.5f, Sfx::Pickup, 0.4f, 0.6f },
        { "space_pressurise", kFx, kNormal,   0.6f, Sfx::Count, 0.0f, 1.0f },
        { "space_vent",       kFx, kHigh,     0.8f, Sfx::Count, 0.0f, 1.0f },
    };
    static_assert(sizeof(kCues) / sizeof(kCues[0]) == (size_t)SpaceCue::Count, "one row per SpaceCue");

    // The engine loop's levels, in SpaceEngine's order: volume just above zero throttle, what full throttle adds, pitch.
    struct Engine { float low, range, pitch; };
    const Engine kEngines[] = {
        { 0.25f,  0.55f,  1.0f }, // rocket (GUESS)
        { 0.125f, 0.275f, 1.6f }, // ship (GUESS)
    };
    SpaceEngineMix gAsked[2];    // what the last SpaceSound_Engines call asked of each loop
}

const char* SpaceSound_Name(SpaceCue c) { return (int)c < (int)SpaceCue::Count ? kCues[(int)c].name : "?"; }

void SpaceSound_Play(SpaceCue c, float pitch) {
    if ((int)c >= (int)SpaceCue::Count) return;
    const Cue& q = kCues[(int)c];
    if (Audio_V2()) {
        if (const int s = Audio_Sound(q.name); s >= 0) Audio_PlaySound(s, q.bus, q.priority, q.volume, pitch);
    } else if (q.old != Sfx::Count) Audio_Play(q.old, q.oldVolume, q.oldPitch * pitch);
}

void SpaceSound_PlayAt(SpaceCue c, const DVec3& posGlobal) {
    if ((int)c >= (int)SpaceCue::Count || !Audio_V2()) return;
    const Cue& q = kCues[(int)c];
    if (const int s = Audio_Sound(q.name); s >= 0) Audio_PlaySoundAt(s, posGlobal, q.bus, q.priority, q.volume);
}

SpaceEngineMix SpaceSound_EngineMix(SpaceEngine engine, float level) {
    if (!(level > 0.0f)) return {};
    const Engine& q = kEngines[(int)engine];
    return { true, q.low + q.range * std::min(level, 1.0f), q.pitch };
}

SpaceEngineMix SpaceSound_EngineAsked(SpaceEngine engine) { return gAsked[(int)engine]; }

void SpaceSound_Engines(float rocketLevel, float shipLevel) {
    gAsked[0] = SpaceSound_EngineMix(SpaceEngine::Rocket, rocketLevel);
    gAsked[1] = SpaceSound_EngineMix(SpaceEngine::Ship, shipLevel);
    if (!Audio_V2()) return;
    static int emitters[2] = { -1, -1 };
    for (int i = 0; i < 2; ++i) {
        const SpaceEngineMix mix = gAsked[i];
        if (emitters[i] < 0) {
            if (!mix.playing) continue;
            // Centred: the listener is aboard. The listener's muffle (vacuum) applies to it as to every sound.
            emitters[i] = Audio_EmitterCreate(Audio_Sound(kSpaceEngineSound), AudioBus::Effects, AudioPriority::High, {}, false);
        }
        if (mix.playing) {
            Audio_EmitterSetVolume(emitters[i], mix.volume);
            Audio_EmitterSetPitch(emitters[i], mix.pitch);
        }
        Audio_EmitterSetPlaying(emitters[i], mix.playing); // off: the engine fades it out (AudioEmitters::kFadeSeconds)
    }
}

SpaceCue SpaceSound_AirCue(float before, float after) {
    if (before > 0.0f && after <= 0.0f) return SpaceCue::AirOut;
    if (before >= kSpaceAirLowMinutes && after < kSpaceAirLowMinutes) return SpaceCue::AirLow;
    return SpaceCue::Count;
}

int SpaceSound_VentedRoom(const std::vector<AirRoom>& before, const std::vector<float>& beforePressure,
                           const std::vector<AirRoom>& after, const std::vector<float>& afterPressure) {
    for (size_t i = 0; i < before.size() && i < beforePressure.size(); ++i) {
        if (beforePressure[i] < 0.5f) continue;
        size_t kept = 0;
        for (const Int3& m : before[i].members)
            for (size_t j = 0; j < after.size() && j < afterPressure.size(); ++j)
                if (afterPressure[j] >= 0.5f && std::find(after[j].members.begin(), after[j].members.end(), m) != after[j].members.end()) { ++kept; break; }
        if (kept * 2 < before[i].members.size()) return (int)i;
    }
    return -1;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(SpaceSounds, EveryCueHasItsOwnSynth) {
    for (int i = 0; i < (int)SpaceCue::Count; ++i)
        EXPECT_TRUE(Audio_HasProcedural(SpaceSound_Name((SpaceCue)i))) << SpaceSound_Name((SpaceCue)i);
}

TEST(SpaceSounds, TheEngineLoopFollowsTheThrottle) {
    EXPECT_TRUE(Audio_HasProcedural(kSpaceEngineSound));
    for (SpaceEngine e : { SpaceEngine::Rocket, SpaceEngine::Ship }) {
        EXPECT_FALSE(SpaceSound_EngineMix(e, 0.0f).playing);
        EXPECT_FALSE(SpaceSound_EngineMix(e, -1.0f).playing);
        EXPECT_TRUE(SpaceSound_EngineMix(e, 0.01f).playing);
        EXPECT_LT(SpaceSound_EngineMix(e, 0.2f).volume, SpaceSound_EngineMix(e, 1.0f).volume);
        EXPECT_FLOAT_EQ(SpaceSound_EngineMix(e, 2.0f).volume, SpaceSound_EngineMix(e, 1.0f).volume);
    }
    const SpaceEngineMix rocket = SpaceSound_EngineMix(SpaceEngine::Rocket, 1.0f), ship = SpaceSound_EngineMix(SpaceEngine::Ship, 1.0f);
    EXPECT_LT(ship.volume, rocket.volume);
    EXPECT_GT(ship.pitch, rocket.pitch);
}

TEST(SpaceSounds, AirWarnsOnceAsItDropsAndOnceAsItEnds) {
    EXPECT_EQ(SpaceSound_AirCue(5.0f, 4.9f), SpaceCue::Count);
    EXPECT_EQ(SpaceSound_AirCue(kSpaceAirLowMinutes, kSpaceAirLowMinutes - 0.01f), SpaceCue::AirLow);
    EXPECT_EQ(SpaceSound_AirCue(1.0f, 0.9f), SpaceCue::Count);
    EXPECT_EQ(SpaceSound_AirCue(0.01f, 0.0f), SpaceCue::AirOut);
    EXPECT_EQ(SpaceSound_AirCue(0.0f, 0.0f), SpaceCue::Count);
}

TEST(SpaceSounds, ARoomVentsWhenMostOfItsAirIsGone) {
    AirRoom room;
    room.members = { { 0, 0, 0 }, { 1, 0, 0 }, { 2, 0, 0 } };
    AirRoom smaller;
    smaller.members = { { 0, 0, 0 }, { 1, 0, 0 } }; // a block placed in it
    EXPECT_EQ(SpaceSound_VentedRoom({ room }, { 1.0f }, {}, {}), 0);
    EXPECT_EQ(SpaceSound_VentedRoom({ room }, { 1.0f }, { room }, { 0.2f }), 0);
    EXPECT_EQ(SpaceSound_VentedRoom({ room }, { 1.0f }, { smaller }, { 1.0f }), -1);
    EXPECT_EQ(SpaceSound_VentedRoom({ room }, { 0.2f }, {}, {}), -1); // it had no air to lose
}
#endif // RAYLIBGAME_UNIT_TESTS
