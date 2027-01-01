#pragma once
// Status effects on the HUD (#1777): a stack of entries near the middle of the screen's left edge, each a label (and an
// optional item icon) over a bar that starts full and drains over the effect's duration. The first user is the parry window
// (#1776); buffs, debuffs, wetness and poison come later. Timed on the sim clock (SimTime): bars freeze under the pause menu.
// An entry is removed when it runs out. The label is always drawn (no colour-only cue); the widget follows the HUD's size.
#include <raylib.h>
#include "damage.h"
#include <vector>

struct StatusHudEntry { const char* id; const char* label; const char* glyph; float seconds; int stacks; Color color; };
// One entry per active effect, in order Burn, Poison, Bleed, Chill, Frozen. Pure: no drawing, no globals.
std::vector<StatusHudEntry> StatusHud_List(const StatusState& s);

// Starts the effect `id` full, draining over `seconds`. Re-adding an id restarts it in place (it keeps its slot in the stack).
// icon: an item id drawn from the item icon atlas, or nullptr.
void StatusBar_Add(const char* id, float seconds, const char* label, Color color, const char* icon = nullptr);
void StatusBar_Remove(const char* id);      // an early end (the parry landed)
bool StatusBar_Active(const char* id);
float StatusBar_Remaining(const char* id);  // 1 full -> 0 empty; 0 when not active
int StatusBar_Count();                      // entries showing
void StatusBar_Clear();                     // all gone (a new world: its sim clock starts again)
// From GameUI_DrawHUD. forgePanel: the forge HUD's panel when it is at the left edge (the stack stands right of it).
void StatusBar_Draw(Rectangle forgePanel = {}, const StatusState* status = nullptr);
int StatusBar_LastStatusRows(); // status rows drawn by the last StatusBar_Draw (0 when none or no draw yet)
