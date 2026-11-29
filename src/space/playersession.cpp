#include "playersession.h"

namespace {
PlayerSession gLocal; // single-player: the one session
// (F8b-4c, #2113) The local player flies the scene's camera; remote and bench players never do.
[[maybe_unused]] const bool gLocalOwnsCamera = (gLocal.player.cameraOwner = true);
}

PlayerSession& LocalSession() { return gLocal; }

// The old globals, now the local session's members (#313).
Player& player = gLocal.player;
Inventory& inventory = gLocal.inventory;
SurvivalState& survival = gLocal.survival;
TerrainToolSettings& terrainTool = gLocal.terrainTool;
BuildToolState& buildTool = gLocal.buildTool;
