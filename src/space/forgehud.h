#pragma once

// Where the forging HUD's panel goes (forgeplay.cpp) and how its text fits it: pure, so it is unit tested.

#include <raylib.h>
#include <functional>
#include <string>
#include <vector>

constexpr int kForgeHudPad = 12, kForgeHudTop = 64;  // the panel's side padding; its top to the grid's top
constexpr int kForgeHudMinW = 340, kForgeHudH = 372; // the grid with two title rows above and up to five text rows below
constexpr int kForgeHudEdge = 8, kForgeHudMargin = 28; // the gap to the screen's edge and other HUD; the usual right margin
constexpr int kForgeHudBottom = 150;                 // the status bars and the hotbar at the bottom of the screen

int ForgeHud_PanelWidth(int widestTitlePx);
Rectangle ForgeHud_Union(Rectangle a, Rectangle b); // the box round both; a zero-width one does not count
// At the right, centred, clear of `column` (the minimap and its caption) and `aimPanel` (the anvil's readout, right of and below
// the crosshair; either may be zero size: none). Else below the column, else left of it short of the screen's centre (the
// crosshair), else at the left edge above the status bars.
Rectangle ForgeHud_PanelRect(float screenW, float screenH, float w, float h, Rectangle column, Rectangle aimPanel);
// The status-effect stack's left x: `usualX`, or right of the forge panel when that is at the left edge (zero size: it is not).
float ForgeHud_StackX(float usualX, Rectangle leftPanel);
// Rows no wider than maxW: broken between the groups three spaces apart, a group too wide by itself between its words.
std::vector<std::string> ForgeHud_Wrap(const std::string& text, int maxW, const std::function<int(const std::string&)>& measure);
