#ifndef SPACESOUNDS_H
#define SPACESOUNDS_H

// (#5257) The sounds of rocket and station events. With the audio engine v2 each cue is its own synth ("space_*",
// audiosynth_space.h); the old engine keeps the effect it played for the event before, and stays silent where there was none.

#include "dvec3.h"
#include "stationvolumes.h"
#include <vector>

enum class SpaceCue {
    Board, Exit, Fuel, Warp, Autopilot, AirLow, AirOut, Launch, Land, Impact, Deploy, Dock, Overheat,
    HatchOpen, HatchShut, Pressurise, Vent, Count
};

const char* SpaceSound_Name(SpaceCue c);
void SpaceSound_Play(SpaceCue c, float pitch = 1.0f);
void SpaceSound_PlayAt(SpaceCue c, const DVec3& posGlobal); // placed (v2 only)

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
