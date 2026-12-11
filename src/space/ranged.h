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
#include <vector>

class Scene;
class Planetoid;
class Inventory;
struct PlayerInput;
struct ProjSpawn;
struct MsgFire;
struct DamageEvent;
struct SkillState;

// (#1222) A joined client's shot, to the server (main.cpp sets it while joined), and this client's session (its own shots
// come back in the creature fx with it as their owner, #2682).
extern std::function<void(const MsgFire&)> gFireRequest;
extern uint32_t gFireSession;

// (#2682) A joined client's own shots fly at once (a flight only) instead of a round trip later. Each waits for the server's
// copy in the creature fx: the oldest waiting one of the same kind takes it (the server's copy is not flown; its end ends
// ours). One the server never sends (refused: cooldown, ammo, reach) ends after kWait.
struct ShotPredictor {
    static constexpr double kWait = 1.5;  // s a shot waits for the server's (GUESS: well over a round trip)
    static constexpr double kKeep = 30.0; // s a matched one is kept for the server's end (longer than any shot's life)
    struct Shot { uint32_t local = 0; uint8_t kind = 0; double at = 0.0; uint32_t server = 0; };
    std::vector<Shot> shots;
    uint32_t next = 0x80000000u; // (local ids: the high bit, never a server's id)
    uint32_t Fire(uint8_t kind, double now);                    // a new shot's local id
    uint32_t Claim(uint32_t server, uint8_t kind, double now);  // the server's copy: our shot's local id (0: not ours)
    uint32_t Ended(uint32_t server);                            // the server's end: our shot's local id (0: none)
    void Expire(double now, std::vector<uint32_t>& end);        // unanswered shots to end now
};
ShotPredictor& Ranged_Predictor();
// (#1222) A host: a joined player's shot hit creature `creature` (an index) with `e`: the server applies it and credits the kill
// (hostserver.cpp sets it: Host_RemoteShotHit -> Host_HitCreature). #3433: `launcher` the shot's item and `shotDamage` its base damage
// (the hit as the client made it): the server's own XP, perks and tier are read there.
extern std::function<void(uint32_t session, int creature, const DamageEvent& e, const std::string& launcher, float shotDamage)> gRemoteShotHit;
// (#1222) The shot `held` makes, from `from` along `dir` (body-local) at a bow's `draw` (0..1), paid from `inv` (the ammo,
// or the held item itself: `data` (#3472) its copy's record, "" the first copy of it). owner 0: the local player's; else a
// joined player's session (its hits go to gRemoteShotHit). False (nothing paid) with why: not a ranged weapon, no ammo.
// skills: the shooter's perks (speed, crit, recovery; the local player's SkillState or a joined player's), nullptr: none.
bool Ranged_MakeShot(const std::string& held, Inventory& inv, const std::string& data, uint64_t body, const DVec3& from, Vector3 dir, float draw,
                     uint64_t owner, ProjSpawn& out, std::string& why, const SkillState* skills = nullptr);
uint32_t Ranged_Spawn(const ProjSpawn& s); // flies it (and on a host, to the clients too)
double Ranged_Cooldown(const std::string& held); // s between shots (held's launcher row; the Launcher{} defaults when it is not a launcher)
float Ranged_StaminaCost(const std::string& held); // a shot's stamina (held's launcher row; the Launcher{} defaults when it is not a launcher)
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
