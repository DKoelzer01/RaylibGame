#pragma once

// The player's ranged weapons (#1221 Combat 7, PR 2: combat doc section 7). Hold RMB with one in hand to aim (the arc is
// shown), LMB shoots:
//   a throwing stone (15 m/s, blunt) and the spear (20 m/s, pierce), thrown themselves;
//   a sling (30 m/s, blunt): a throwing stone, stone or gravel carried;
//   a bow (45 m/s quick, 60 m/s at a full 0.8 s draw; the view narrows while drawn): the best arrow carried (iron,
//   bronze, flint).
// What was shot lands where it stops as a pile (walk back to it to take it), unless it breaks (projectiles.txt). The
// flight is the projectile core's (projectiles.h, listener 2). A joined player's shot (#1222) is a Fire request: the server
// makes the same shot from what it keeps for that player (Ranged_MakeShot), flies it (listener 3) and credits a kill to
// them; every client flies a host's shots from the creature fx. RAYLIBGAME_COMBAT7=0: off (today's RMB and LMB).

#include "dvec3.h"
#include <raylib.h>
#include <cstdint>
#include <functional>
#include <string>

class Scene;
class Planetoid;
class Inventory;
struct PlayerInput;
struct ProjSpawn;
struct MsgFire;
struct DamageEvent;

// (#1222) A joined client's shot, to the server (main.cpp sets it while joined).
extern std::function<void(const MsgFire&)> gFireRequest;
// (#1222) A host: a joined player's shot hit creature `creature` (an index): the server applies it and credits the kill
// (hostserver.cpp sets it: Host_HitCreature).
extern std::function<void(uint32_t session, int creature, const DamageEvent& e)> gRemoteShotHit;
// (#1222) The shot `held` makes, from `from` along `dir` (body-local) at a bow's `draw` (0..1), paid from `inv` (the ammo,
// or the held item itself from `cell`; -1: the first cell holding it). owner 0: the local player's; else a joined player's
// session (its hits go to gRemoteShotHit). False (nothing paid) with why: not a ranged weapon, no ammo.
bool Ranged_MakeShot(const std::string& held, Inventory& inv, int cell, uint64_t body, const DVec3& from, Vector3 dir, float draw,
                     uint64_t owner, ProjSpawn& out, std::string& why);
uint32_t Ranged_Spawn(const ProjSpawn& s); // flies it (and on a host, to the clients too)
double Ranged_Cooldown();                  // s between shots
float Ranged_StaminaCost();                // a shot's stamina
int Ranged_RemoteHits();                   // (tests) joined players' shots that hit a creature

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
