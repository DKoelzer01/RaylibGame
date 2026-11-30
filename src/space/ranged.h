#pragma once

// The player's ranged weapons (#1221 Combat 7, PR 2: combat doc section 7). Hold RMB with one in hand to aim (the arc is
// shown), LMB shoots:
//   a throwing stone (15 m/s, blunt) and the spear (20 m/s, pierce), thrown themselves;
//   a sling (30 m/s, blunt): a throwing stone, stone or gravel carried;
//   a bow (45 m/s quick, 60 m/s at a full 0.8 s draw; the view narrows while drawn): the best arrow carried (iron,
//   bronze, flint).
// What was shot lands where it stops as a pile (walk back to it to take it), unless it breaks (projectiles.txt). The
// flight is the projectile core's (projectiles.h, listener 2). Single player and a host for now; a joined client's shots
// come with #1222. RAYLIBGAME_COMBAT7=0: off (today's RMB and LMB).

#include <string>

class Scene;
class Planetoid;
struct PlayerInput;

bool Combat7_On();
// Does RMB with `held` in hand aim even with a shield in the off hand? (A throwing stone, a sling, a bow: yes. A spear:
// no, the shield blocks, GUESS.)
bool Ranged_RmbAims(const std::string& held);
// Once a frame, before the melee step (Animals_Aim): the aim and the shot.
void Ranged_Frame(Scene& world, const PlayerInput& in, Planetoid* here);
bool Ranged_Aiming();
float Ranged_Draw();     // a bow's draw, 0..1 (0: not drawing)
float Ranged_FovScale(); // the view's field of view x this (a drawn bow narrows it; 1 otherwise)
void Ranged_Draw3D(Scene& world); // the aimed arc
// Tests: shots made, and creature hits landed.
int Ranged_Throws();
int Ranged_Hits();
