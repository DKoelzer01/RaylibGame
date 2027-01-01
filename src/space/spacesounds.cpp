#include "spacesounds.h"

#include "audio.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <utility>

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
    Cue kCues[] = {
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
    bool gLevelsLoaded = false;  // the data file is read once, on first play
    void EnsureLevelsLoaded() {
        if (!gLevelsLoaded) { gLevelsLoaded = true; SpaceSound_LoadLevels(); }
    }
}

bool SpaceSound_ParseLevels(const std::string& text, std::vector<std::pair<std::string, float>>& out) {
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        const size_t first = line.find_first_not_of(" \t\r\n");
        if (first == std::string::npos || line[first] == '#') continue;
        const size_t last = line.find_last_not_of(" \t\r\n");
        line = line.substr(first, last - first + 1);
        size_t pos = 0;
        while (pos < line.size() && !std::isspace((unsigned char)line[pos]) && line[pos] != '=') ++pos;
        if (pos == 0 || pos >= line.size()) continue;
        const std::string name = line.substr(0, pos);
        while (pos < line.size() && (std::isspace((unsigned char)line[pos]) || line[pos] == '=')) ++pos;
        if (pos >= line.size()) continue;
        const char* begin = line.c_str() + pos;
        char* end = nullptr;
        const float value = std::strtof(begin, &end);
        if (end == begin || *end != '\0' || !std::isfinite(value) || value < 0.0f) continue;
        out.emplace_back(name, value);
    }
    return true;
}

bool SpaceSound_ApplyLevels(const std::vector<std::pair<std::string, float>>& levels) {
    bool matched = false;
    for (const auto& level : levels)
        for (Cue& cue : kCues)
            if (level.first == cue.name) { cue.volume = level.second; matched = true; }
    return matched;
}

float SpaceSound_Volume(SpaceCue c) {
    return (int)c >= 0 && (int)c < (int)SpaceCue::Count ? kCues[(int)c].volume : 0.0f;
}

bool SpaceSound_LoadLevels(const char* path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) return false;
    const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    std::vector<std::pair<std::string, float>> levels;
    SpaceSound_ParseLevels(text, levels);
    SpaceSound_ApplyLevels(levels);
    return true;
}

const char* SpaceSound_Name(SpaceCue c) { return (int)c < (int)SpaceCue::Count ? kCues[(int)c].name : "?"; }

float SpaceSound_Level(const char* name, float fallback) {
    static bool loaded = false;
    static std::map<std::string, float> levels;
    if (!loaded) {
        loaded = true;
        std::ifstream in("resources/data/sound_levels.txt", std::ios::binary);
        if (in) {
            const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
            std::vector<std::pair<std::string, float>> parsed;
            SpaceSound_ParseLevels(text, parsed);
            for (const auto& p : parsed) levels[p.first] = p.second;
        }
    }
    const auto it = levels.find(name);
    return it != levels.end() ? it->second : fallback;
}

void SpaceSound_Play(SpaceCue c, float pitch) {
    EnsureLevelsLoaded();
    if ((int)c >= (int)SpaceCue::Count) return;
    const Cue& q = kCues[(int)c];
    if (Audio_V2()) {
        if (const int s = Audio_Sound(q.name); s >= 0) Audio_PlaySound(s, q.bus, q.priority, q.volume, pitch);
    } else if (q.old != Sfx::Count) Audio_Play(q.old, q.oldVolume, q.oldPitch * pitch);
}

void SpaceSound_PlayAt(SpaceCue c, const DVec3& posGlobal) {
    EnsureLevelsLoaded();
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
TEST(SpaceSounds, LevelFallsBackAndReadsShippedFile) {
    EXPECT_FLOAT_EQ(SpaceSound_Level("no_such_cue", 0.42f), 0.42f);
    EXPECT_FLOAT_EQ(SpaceSound_Level("space_board", 0.99f), 0.6f);
    EXPECT_FLOAT_EQ(SpaceSound_Level("machine_stall", 0.99f), 0.6f);
    EXPECT_FLOAT_EQ(SpaceSound_Level("spell_windup", 0.99f), 0.8f);
}

TEST(SpaceSounds, LevelsFileOverridesDefaultsOnly) {
    std::vector<std::pair<std::string, float>> out;
    ASSERT_TRUE(SpaceSound_ParseLevels("# c\nspace_board 0.9\nspace_exit=-1\nspace_fuel nan\nspace_warp inf\nspace_autopilot junk\nunknown_cue 0.5\nspace_air_low 0.7 extra\n", out));
    ASSERT_EQ(out.size(), 2u);
    EXPECT_EQ(out[0].first, "space_board");
    EXPECT_FLOAT_EQ(out[0].second, 0.9f);
    EXPECT_EQ(out[1].first, "unknown_cue");
    EXPECT_FLOAT_EQ(out[1].second, 0.5f);
    const float savedBoard = SpaceSound_Volume(SpaceCue::Board);
    const float savedAirLow = SpaceSound_Volume(SpaceCue::AirLow);
    EXPECT_TRUE(SpaceSound_ApplyLevels(out));
    EXPECT_FLOAT_EQ(SpaceSound_Volume(SpaceCue::Board), 0.9f);
    EXPECT_FLOAT_EQ(SpaceSound_Volume(SpaceCue::AirLow), savedAirLow);
    EXPECT_FALSE(SpaceSound_LoadLevels("resources/data/does_not_exist.txt"));
    EXPECT_FLOAT_EQ(SpaceSound_Volume(SpaceCue::Board), 0.9f);
    SpaceSound_ApplyLevels({ { "space_board", savedBoard }, { "space_air_low", savedAirLow } });
}
#endif // RAYLIBGAME_UNIT_TESTS
