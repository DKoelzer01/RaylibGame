#pragma once

// Magic (#1001, the magic doc; steps #1248-#1259). Magic is on by default (#3792, user ruling 2026-12-11); RAYLIBGAME_MAGIC=0
// (or "false"/"off") turns it off. Step 1 (#1248): the mana field of the start planet and a debug overlay.

#include "manafield.h"

class Scene;

bool Magic_Enabled(); // on by default (#3792); RAYLIBGAME_MAGIC=0 turns it off

// The start planet's mana field (built on first use from its terrain seed; nullptr without a planet with air, or with
// magic off).
const ManaField* Magic_Field(Scene& world);
// The field of this body if it is the one built (the start planet; any thread may read it once built), else nullptr.
const ManaField* Magic_FieldFor(const class Planetoid& body);
// (#2868) The conjure shell's tint for a mana kind (a Mana_Find index, e.g. Mana_Find("earth")): the kind's colour
// from mana.txt. -1, or an index out of range (Mana not loaded yet), gives the shell's default single tint
// (150,175,255), the one object.cpp's uploadTranslucent bakes today.
Color Magic_ShellTint(int kind);
// What the place adds at a body-local direction on the start planet now: height, climate, biome, wind and storms (the
// weather is a pure function of place and world time, so clients agree), depth = m under the surface.
ManaEnv Magic_EnvAt(Scene& world, Vector3 dir, float depth = 0.0f);

// The debug overlay (RAYLIBGAME_MAGIC=1 and RAYLIBGAME_MANA_DEBUG=1): ley lines within ~300 m of the camera coloured by kind,
// nodes as beacons, and a HUD line with the densities at the camera and the nearest node.
void Magic_DrawDebug3D(Scene& world);
void Magic_DrawDebugHUD(Scene& world);

// Magic sight's look (#1249): ribbons within `range` m of the camera, nodes within 1.5 x range.
void Magic_DrawSight3D(Scene& world, float range, bool throughRock);
// (#2772) The ground glow under the ribbons: its alpha at full flow for the sun's height (dot of the sun direction with the
// ground's up): faint by day (0.08), rising through dusk to 0.3 at night. Bands drawn by the last Magic_DrawSight3D.
float Magic_LeyGroundGlow(float sunUp);
int Magic_LeyGlowDrawn();
void Magic_SetLeyGroundGlowScale(float s); // 1 normally; 0 hides it (visual/ley-glow measures what it adds)
// The node whose glow is under the crosshair within `range` m (of those magic sight last drew): false if none.
bool Magic_SightNodeAhead(Scene& world, float range, ManaNode& out, float& dist);
