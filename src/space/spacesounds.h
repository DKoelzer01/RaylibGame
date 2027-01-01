#ifndef SPACESOUNDS_H
#define SPACESOUNDS_H

// (#5257) The sounds of rocket and station events. With the audio engine v2 each cue is its own synth ("space_*",
// audiosynth_space.h); the old engine keeps the effect it played for the event before, and stays silent where there was none.

#include "dvec3.h"
#include "stationvolumes.h"
#include <string>
#include <vector>

enum class SpaceCue {
    Board, Exit, Fuel, Warp, Autopilot, AirLow, AirOut, Launch, Land, Impact, Deploy, Dock, Overheat,
    HatchOpen, HatchShut, Pressurise, Vent, Count
};

// One-shot cue levels from resources/data/sound_levels.txt ("name value" per line, '#' comments).
// Missing file or a bad line keeps that cue's default in kCues.
bool SpaceSound_ParseLevels(const std::string& text, std::vector<std::pair<std::string, float>>& out);
bool SpaceSound_ApplyLevels(const std::vector<std::pair<std::string, float>>& levels);
float SpaceSound_Volume(SpaceCue c);
bool SpaceSound_LoadLevels(const char* path = "resources/data/sound_levels.txt");
// The level for `name` from resources/data/sound_levels.txt, or `fallback` when the file is missing, the line is bad,
// or the name is absent. Loaded once, on first call. For cues outside the SpaceCue table.
float SpaceSound_Level(const char* name, float fallback);
const char* SpaceSound_Name(SpaceCue c);
void SpaceSound_Play(SpaceCue c, float pitch = 1.0f);
void SpaceSound_PlayAt(SpaceCue c, const DVec3& posGlobal); // placed (v2 only)

// The engine loop (v2 only): one sound for both craft, the ship's quieter and higher.
constexpr const char* kSpaceEngineSound = "space_engine";
enum class SpaceEngine { Rocket, Ship };
struct SpaceEngineMix { bool playing = false; float volume = 0.0f, pitch = 1.0f; };
// How the loop sounds for an engine at `level` (throttle, 0..1; 0 or less: off).
SpaceEngineMix SpaceSound_EngineMix(SpaceEngine engine, float level);
// Once a frame: each craft's level now (0: off, left, destroyed, or out of play), which starts, sets or stops its loop.
void SpaceSound_Engines(float rocketLevel, float shipLevel);
// Tests: what the last SpaceSound_Engines call asked of this craft's loop (kept without engine v2 or an audio device).
SpaceEngineMix SpaceSound_EngineAsked(SpaceEngine engine);

// The minutes of cabin air at which the low warning sounds.
constexpr float kSpaceAirLowMinutes = 2.0f; // GUESS
// The warning for cabin air going from `before` to `after` minutes: AirOut as it reaches 0, AirLow as it drops under
// kSpaceAirLowMinutes, else Count (none).
SpaceCue SpaceSound_AirCue(float before, float after);
// The index in `before` of a room that was breathable (>= 0.5 atm) and lost its air in a rebuild: more than half of its cells are in no
// breathable room now (so a block placed or removed inside a room does not count). -1: none.
int SpaceSound_VentedRoom(const std::vector<AirRoom>& before, const std::vector<float>& beforePressure,
                           const std::vector<AirRoom>& after, const std::vector<float>& afterPressure);

#endif
