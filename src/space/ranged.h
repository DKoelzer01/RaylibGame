#pragma once

// The player's ranged weapons (#1221 Combat 7, PR 2: combat doc section 7). Thrown for now: a throwing stone (15 m/s, blunt)
// and the spear (20 m/s, pierce). Hold RMB with one in hand to aim (the arc is shown), LMB throws it. What was thrown lands
// where it stops as a pile (walk back to it to take it), unless it breaks (a stone, 15 %). The flight is the projectile
// core's (projectiles.h, listener 2). Single player and a host for now; a joined client's throws come with #1222.
// RAYLIBGAME_COMBAT7=0: off (no throwing: today's RMB and LMB).

#include <string>

class Scene;
class Planetoid;
struct PlayerInput;

bool Combat7_On();
// Does RMB with `held` in hand aim a throw even with a shield in the off hand? (A throwing stone: yes. A spear: no, the
// shield blocks, GUESS.)
bool Ranged_RmbAims(const std::string& held);
// Once a frame, before the melee step (Animals_Aim): the aim and the throw.
void Ranged_Frame(Scene& world, const PlayerInput& in, Planetoid* here);
bool Ranged_Aiming();
void Ranged_Draw3D(Scene& world); // the aimed arc
// Tests: throws made, and creature hits landed.
int Ranged_Throws();
int Ranged_Hits();
