#pragma once

// The shrine (#2402, Magic pass 2 U4; the magic doc section 6): a placeable ward against burden. About 16 m around it the
// burden symptoms pause (shimmer, wisp, later the shade), and a night spent there removes 10 burden (GUESS). The game has no
// sleeping yet, so "a night inside" is read as: the night passes (the sun comes back up) with the player in the ward for at
// least half of it. Behind RAYLIBGAME_MAGIC; gating the shrine on a Wards tome page comes with the casting slice.

#include "dvec3.h"
#include "plots.h"

class Scene;

constexpr float kShrineWard = 16.0f;       // m: the ward's reach (the doc)
constexpr float kShrineNightCure = 10.0f;  // burden removed by a night in the ward (GUESS)
constexpr float kShrineMinNight = 30.0f;   // s of darkness before it counts as a night at all (a dusk flicker is not)

// Is `bodyLocal` within `range` of a shrine in `plots`? (Plot-space distances: no planet-scale float.)
bool Shrine_InWard(const PlotSet& plots, const DVec3& bodyLocal, float range = kShrineWard);

// Counts one night: dark seconds, and how many of them the player spent in the ward.
struct ShrineNight {
    float dark = 0.0f, inWard = 0.0f;
    bool wasDark = false;
};
// Steps it; returns the burden to remove (0 except at dawn after a night mostly spent in the ward).
float ShrineNight_Step(ShrineNight& n, float dt, bool dark, bool inWard);

// (#5327) Whether `who` stands in a ward, and whether it is night where it stands (the local player or a server's remote).
void Shrine_Look(const Scene& world, const class Player& who, bool& inWard, bool& dark);

bool Shrine_LocalInWard();                  // for the symptoms' quiet check (last frame's answer)
void Shrine_Update(Scene& world, float dt); // the local player: the ward and the night cure (called from the magic update)
void Shrine_DrawWards(Scene& world);        // (#2776) the wards of shrines near the player as domes (magic sight shows them)
