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
// At the right, centred; below `column` (the minimap and its caption, zero size: none) when it would cover it; with no room
// below, left of it; with no room there short of the screen's centre (the crosshair), at the left edge above the status bars.
Rectangle ForgeHud_PanelRect(float screenW, float screenH, float w, float h, Rectangle column);
// Rows no wider than maxW: broken between the groups three spaces apart, a group too wide by itself between its words.
std::vector<std::string> ForgeHud_Wrap(const std::string& text, int maxW, const std::function<int(const std::string&)>& measure);
