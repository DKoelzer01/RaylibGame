#pragma once

// (#1613 slice 3) The forging minigame at the anvil, the play layer: a head's pattern is on the anvil as a 12x8 height grid
// (Factory::ForgeSession), the player moves a cursor over it, picks a stroke and hammers it in (RMB, one stroke a press); heat,
// the stroke count and the quality so far are on the HUD. End calls the piece done (the factory scores it); Insert switches the
// Quick forge (one strike, 95, the fixed wear below). Every stroke wears the hammer (BuildTool_StrokeAnvil) and pays Smithing XP
// ("forge_stroke"); the player's Smithing level sets the quality cap (Skills_SmithingCap -> Factory::SetSmithingSkillCap).
// Keys (no letter is free, the arrows turn the camera): the crosshair also picks the cell, numpad 8/4/6/2 move the cursor (a
// Draw goes the way the cursor last moved), PageUp/PageDown change the stroke, End finishes, Insert is the Quick forge.

#include "skills.h"
#include <cstdint>
#include <raylib.h>
#include "dvec3.h"
#include "forge.h"

constexpr int kForgeStrokeKinds = 5; // Flatten, Draw, Upset, Punch, Reheat
constexpr int kHudCell = 26; // the grid's cell on the HUD (px; the panel around it: forgehud.h)
constexpr int kQuickForgeWear = 6; // GUESS: the strokes' hammer wear a Quick forge charges (the design comment does not pin it)

struct ForgeAimRay { DVec3 origin; Vector3 dir; }; // body-local (Player::aimRay)

struct ForgePlayState {
    int cx = kForgeW / 2, cy = kForgeH / 2;      // the cursor
    ForgeStroke stroke = ForgeStroke::Draw;
    int dx = 1, dy = 0;                           // a Draw's direction: the cursor's last step
    int ax = -1, ay = -1;                         // (#5123) the cell last aimed at
    ForgeAimRay ray{};                            // (#5123) the ray that picked it (dir zero: none yet)
};
// (#5123) The crosshair is on cell (x, y), or on none (-1, -1). The cursor follows when the aimed cell changes (so the
// numpad still moves it while the aim rests), and a Draw goes the way it moved, along the longer side.
void ForgePlay_Aim(ForgePlayState& s, int x, int y);
// The same for the cell a ray picked, taken only when the ray itself has moved: a stroke that lowers the column under a
// resting crosshair uncovers the cell behind, which must not take the cursor from the numpad.
void ForgePlay_AimRay(ForgePlayState& s, const ForgeAimRay& ray, int x, int y);
void ForgePlay_Step(ForgePlayState& s, int dx, int dy);   // moves the cursor (clamped to the grid) and aims a Draw that way
void ForgePlay_CycleStroke(ForgePlayState& s, int by);    // Flatten, Draw, Upset, Punch, Reheat, round
ForgeMove ForgePlay_MakeMove(const ForgePlayState& s);    // the stroke at the cursor (tick is the factory's)
const char* ForgePlay_StrokeName(ForgeStroke t);
int ForgePlay_SkillCap(const SkillState& s);             // what the player's Smithing level and perks let a piece reach
const ForgePlayState& ForgePlay_State();                  // the local player's, for tests

// The aimed anvil, each frame (the aim: BuildTool's machine aim; aim: the crosshair's ray, which picks the cursor's cell). rmbPressed: RMB went down this frame; rmbDown: it is held. Keeps the factory's
// skill cap at the local player's, handles the keys and the stroke. True when RMB is a stroke of the player's own session (the
// caller then skips the old hold-RMB strike); false with no session, the Quick forge on, or no hammer held.
bool ForgePlay_Update(uint64_t body, uint32_t plot, int part, bool hammerHeld, bool rmbPressed, bool rmbDown, const ForgeAimRay* aim = nullptr);
// The grid and its readouts at the right of the screen (the left edge when there is no room), while the aimed anvil has a
// session. aimPanel: the anvil's readout, which it keeps off.
void ForgePlay_Draw(uint64_t body, uint32_t plot, int part, Rectangle aimPanel);
Rectangle ForgePlay_LeftPanel(); // this frame's panel when it went to the left edge, else zero size
// True once after a ForgePlay_Draw whose panel went to the left edge (a small window): the quest tracker stays hidden that frame.
bool ForgePlay_TookTopLeft();
