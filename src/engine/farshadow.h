// (#4881) The far shadow map redraw, spread over frames. The map is kept while the stepped light and a coarse box around
// the camera hold; a redraw fills a second map over kFarShadowSlices frames and then swaps it in. A map is described in
// the frame of the body it was drawn on, so reusing it follows the planet's spin. Art models (creatures, avatars, arrows,
// machine models) and vehicle bodies (rockets, contraptions, stations) are left out of the kept map and drawn every frame
// into a copy of it, which is what the frame samples.
#pragma once
#include "dvec3.h"
#include <raylib.h>
#include <cstdint>

constexpr int kFarShadowSlices = 4; // terrain and parts in three strips of the box, then trees
constexpr int kFarShadowTerrainSlices = kFarShadowSlices - 1;

struct FarShadowPose {
    uint64_t body = 0;        // 0: no spinning body; the vectors are world space
    DVec3 centre{};           // the box centre, body-local
    Vector3 sun{ 0, 1, 0 };   // towards the light, body-local
    Vector3 up{ 0, 0, 1 };    // the light camera's up, body-local
};

struct FarShadowSched {
    bool valid = false;       // `front` has been drawn
    int slice = -1;           // the next slice of the redraw in progress; -1: none
    FarShadowPose front, back;
    long long frame = 0, frontStart = 0, backStart = 0, dirtyFrame = -1;
    uint32_t seenDirty = 0;
    bool moversInCopy = false; // the sampled copy holds moving casters, to be wiped by the next copy
};

struct FarShadowAction {
    int render = -1;          // the slice to draw into the second map this frame, with `pose`; -1: none
    bool swap = false;        // that was the last slice: swap the maps (the second one is now `front`)
    FarShadowPose pose;
};

// One frame. `want` is the map a redraw started now would use; `casters` changes whenever a shadow caster did.
FarShadowAction FarShadow_Step(FarShadowSched& s, const FarShadowPose& want, uint32_t casters, float halfExtent);

// After FarShadow_Step: whether the kept map must be copied over the sampled one this frame. `swapped` is the action's
// swap, `movers` whether moving casters are to be drawn on the copy. False until the first map is complete.
bool FarShadow_Compose(FarShadowSched& s, bool swapped, bool movers);

// Terrain, parts, plants or building changed (dig, build, fell, a streamed chunk).
void FarShadow_CastersChanged();
uint32_t FarShadow_CasterVersion();
