#ifndef COMBAT_H
#define COMBAT_H

// Combat (#165): hits on players resolved in one place, stamina, blocking and knockback.
// Combat_Damage is the only way a hit lands on a player. It takes everything it needs from the event and the
// target's session (no input, no camera, no globals of the local player), so a server can call it for any
// connected player (rolls are server-side, #309).

#include "dvec3.h"
#include "netid.h"
#include "damage.h" // (#1215) damage types and status effects

#include <cstdint>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

struct PlayerSession;
struct PlayerInput;
struct Player;
class Scene;

enum class DamageKind { Melee, Bite, Projectile, Other };

struct DamageEvent {
    float amount = 0.0f;          // health points before any block
    DamageKind kind = DamageKind::Melee;
    bool hasSource = false;       // a source position: a block must face it, knockback pushes away from it
    DVec3 source{};               // the attacker, world space (double: planet scale)
    float knockback = 0.0f;       // m/s away from the source along the ground, before a block
    NetId sourceId = 0;           // who hit (0: the world)
    // (#1215, combat step 1) What the hit is made of. The defaults (blunt, no effect) leave today's damage unchanged.
    DamageType type = DamageType::Blunt;
    StatusKind status = StatusKind::None; // an explicit effect (None: from the type, the heavy / back flags and a bite)
    float poise = 0.0f;           // poise damage (#1217)
    float extraAmount = 0.0f;     // (#3368) a second component: added elemental damage (0: none)
    DamageType extraType = DamageType::Heat; // its type (only read when extraAmount > 0)
    uint8_t faction = 0;          // the attacker's faction (friendly fire, #1223)
    bool parryable = true;        // a hit a parry can turn: melee, bites, projectiles (#1218, #1776)
    float hitWindow = 0.15f;      // (#1776) s the attack was live before contact: a parry whose window overlaps [t - this, t] turns it (GUESS)
    bool heavy = false;           // a heavy attack (a slash heavy bleeds)
    bool fromBehind = false;      // landed on the target's back (a slash bleeds)
    bool fromFront = false;       // (#1227) came at the target's face (a front shield can take it)
    bool crit = false; // (#3356) rolled a critical hit: amount and extraAmount are already multiplied
    bool creatureStrike = false; // (#3685) a creature's melee strike: held for a remote's parry, its leech and bite memory run when it resolves
    uint8_t shot = 0; // (#3907) a creature's shot: 1 stone, 2 spear, 3 dart (ProjKind + 1); 0 not a shot. Only names the caption.
};

struct DamageResult {
    float dealt = 0.0f;           // health taken
    bool blocked = false;         // a block took part of it
    bool guardBroken = false;     // the block ran out of stamina
    bool killed = false;          // this hit took the last health
    bool staggered = false;       // (#1217) it broke the player's poise
    bool parried = false;         // (#1218) a parry stopped it whole (the attacker staggers)
    bool dodged = false;          // (#1218) a dodge's invulnerability let it pass
};

// (#3356) Critical hits exist only as affix stats (crit_chance, crit_dmg) plus a small base crit on knives (gear-rarity.md).
// chance: 0..1 per hit; bonus: the crit_dmg affix as a fraction added to the base multiplier (x1.5), so bonus 0.5 means x2.0.
struct CritStats { float chance = 0.0f; float bonus = 0.0f; };
constexpr float kCritBaseMultiplier = 1.5f; // GUESS
// Rolls one crit for a hit and applies it to the event. Chance <= 0 returns false and does not advance the generator.
// The 3-arg form takes its own generator state (tests); the 2-arg form uses the shared one (Crit_Seed), so a server's crits are
// deterministic for a given seed and hit sequence.
bool Crit_Roll(DamageEvent& e, const CritStats& c, uint32_t& state);
bool Crit_Roll(DamageEvent& e, const CritStats& c);
// (#3473) predicted == true is a joined client's prediction (the server rolls the crit and sends the real hit): it never rolls,
// e stays unchanged and the result is false; otherwise it is Crit_Roll(e, c).
bool Crit_RollAuthoritative(DamageEvent& e, const CritStats& c, bool predicted);
void Crit_Seed(uint32_t seed);

DamageResult Combat_Damage(PlayerSession& target, const DamageEvent& e);
struct SurvivalState;
struct SkillState; // defined in skills.h
struct SkillXpEvent; // defined in skillplay.h
void Combat_ApplyArmourPerks(SurvivalState& sv, const SkillState& skills);
void Combat_BlockStepFor(SurvivalState& sv, const SkillState& skills, const std::string& offHandId, bool rmbBlocks, bool rmbDown, float dt, bool announceParry);
void Combat_MoveStepFor(SurvivalState& sv, Player& p, const SkillState& skills, const std::string& offHandId, float dt, const PlayerInput& in);
bool Combat_IsShield(const std::string& id);
// (#3685) The defence a player had up as a held hit struck. A dodge or a block then still counts when the hit is judged
// (Planner's decision 2026-12-31, board 16480).
struct StrikeDefence {
    bool dodging = false;    // a dodge's invulnerability was running
    bool guarding = false;   // blocking and facing the source, both at that moment
    float shieldStops = 0.0f; // that block's share
};
StrikeDefence Combat_DefenceNow(const SurvivalState& survival, const Player& player, const DamageEvent& e);
// (#3685) seenAt: the sim time the parry is judged at, for a hit a server held until its defender saw it; < 0: now.
// atStrike: that held hit's defence at the strike (nullptr: not held); then the order is parry, dodge, block.
DamageResult Combat_DamageFor(SurvivalState& survival, Player& player, const DamageEvent& e, const SkillState* skills = nullptr, double seenAt = -1.0, const StrikeDefence* atStrike = nullptr); // (#337) any player's state (a server's remote players)
// (#1776) A parry: the window opened at pressAt overlaps the attack's live span [strikeAt - hitWindow, strikeAt].
bool Combat_ParryOverlaps(double pressAt, double window, double strikeAt, double hitWindow);
// (#3685) Latency-fair parries (ruling 2026-12-11: the defender wins, capped): a server holds a remote player's parryable
// hit this long, its round-trip ping (ms) capped at kParryLatencyCapSec (a GUESS), and judges it then: the defender saw
// the strike half a round trip late and its press takes another half to arrive. Unknown ping (< 0): no hold.
constexpr float kParryLatencyCapSec = 0.15f;
float Combat_ParryHoldSec(int pingMs);
// (#3433) The defence XP one hit pays, in order: "parry" or "block", and "armour_hit_" + the load class ("light", "medium" or
// "heavy") for a blow the armour stopped; n = Skills_CombatXpScale(Skills_DamageTier(e.amount), 0) for each.
std::vector<SkillXpEvent> Combat_DefendEvents(const SurvivalState& sv, const DamageEvent& e, const DamageResult& r);

// One sim step of a player's combat state: the block (RMB with a shield in the off hand), stamina back at rest.
float Combat_WalkSpeedFactor(const SurvivalState& sv); // (#5840) status effects x stagger slow, shared by Combat_Step and the host
void Combat_Step(PlayerSession& s, float dt, const PlayerInput& in);
void Combat_CurePoison(PlayerSession& s); // (#1215) what bitterroot does (#1374: eating it cures through Survival_UseItemFor)
inline bool gDoubleTapDodge = true; // (#1218) double-tapping a direction dodges (Settings, on by default)
struct ArmourWorn; // armour.h
void Combat_RefreshArmour(SurvivalState& sv, float weaponKg); // (#1220) resist, armourPoise, loadKg, loadClass, staminaScale from sv.worn
void Combat_CueArmourBreaks(const ArmourWorn& before, const ArmourWorn& after); // (#4024) first newly-broken slot: sound + caption (local session only)

// Hit feel, the local view only (never the simulation): a short camera shake after applyToCamera, and whether the held
// tool's animation pauses (hit-stop). Reduce motion turns both off.
void Combat_ShakeCamera(Scene& world, const PlayerSession& s, bool reduceMotion);
bool Combat_HitStop(const PlayerSession& s, bool reduceMotion);

// Death losses by the world's difficulty (#165): peaceful, tools wear a tenth; normal, also a tenth of the total
// carried of each resource kind (inventory plus every held pack), rounded down to whole units; hard, everything
// goes into a grave at the death spot (a waypoint; walk up to it to take it all back).
void Combat_OnDeath(PlayerSession& s);
int Combat_GraveCount();
// (#828) Whether the waypoint `name` on `body` is a grave; `label` then reads as the map shows it ("bob's grave 2, open to
// all in 12 min" in multiplayer, its name alone in single player, where anyone may take it).
bool Combat_GraveMark(const std::string& body, const std::string& name, std::string& label);
// Drops a stack at the player's feet as a pile (#564), picked up by walking back to it after leaving; false: nowhere.
bool Combat_Drop(PlayerSession& s, const struct InvSlot& stack);
// (#865) A pile at `at` (body-local) on that body: a server dropping a remote player's stack (who: its name, the pile's owner;
// only their walk arms it). A joined client's
// Combat_Drop sends gDropRequest instead (the item, hundredths of a unit): the server makes the pile and the deltas.
bool Combat_DropFor(const std::string& body, const DVec3& at, const struct InvSlot& stack, const std::string& who); // at: body-local feet
inline std::function<void(const std::string& item, int64_t centi, const std::string& data)> gDropRequest; // data (#1446): that one item's record
int Combat_DroppedPiles();
// (#1225) Cave scavengers steal dropped piles: the nearest within radius (body-local), and taking it whole.
bool Combat_PileNear(const std::string& body, Vector3 at, float radius, Vector3& pileAt);
bool Combat_TakePileNear(const std::string& body, Vector3 at, float radius, std::vector<struct InvSlot>& out);
void Combat_DrawGraves(Scene& world);
void Combat_Reset();                          // a new world: no graves
void Combat_Save(FILE* f);
bool Combat_LoadLine(const char* tok, FILE* f);
void Combat_LoadDone(int64_t savedAt);       // (#3553) shift owned graves' decay clocks by the time since savedAt (0: unknown, none)

// ---- Graves in multiplayer (#804; the user's rules, 2026-11-18 on #337) ----
// death_drops (a server setting, --death-drops): by the world's difficulty (single player's rules, #165), keep everything,
// or always a grave.
enum class DeathDrops : uint8_t { Difficulty, Keep, Grave };
class Inventory; struct ToolWearState;
// One player's losses at death (Combat_OnDeath is this for the local player). owner: the player's name ("" in single player:
// anyone may loot). wear: their tool wear (nullptr: none kept, a server's remote player). True when a grave was made.
bool Combat_OnDeathFor(Inventory& inv, ToolWearState* wear, const Player& p, const std::string& owner, DeathDrops mode, bool local);
// One player walking up to graves takes what they may (Combat_Step does this for the local player). True when anything moved.
// body, me: the player's body and body-local feet (a server: from its netState, right between its steps, #856).
bool Combat_PickUpGravesFor(const std::string& body, const DVec3& me, Inventory& inv, const std::string& who, bool dead, bool local);
// Who may loot a grave: the owner and their team at once; anyone else 15 minutes after the death, never inside the owner's
// team claim. Times are wall-clock seconds (graves outlive server restarts). An owner "" (single player): anyone.
bool Combat_CanLoot(const std::string& owner, int64_t diedAt, const std::string& who, int64_t now, bool inOwnerClaim);
constexpr int64_t kGraveOpenToAllSeconds = 15 * 60;
constexpr int64_t kGraveDecaySeconds = 14 * 24 * 3600; // the claims clock (#343): 14 days without the owner's team online
// Teams and claims arrive with #343; until then the same name is the only team, and no grave lies in a claim.
inline std::function<bool(const std::string& a, const std::string& b)> gSameTeam;
inline std::function<bool(const std::string& owner, const std::string& body, const DVec3& local)> gInOwnerTeamClaim;
bool Combat_SameTeam(const std::string& a, const std::string& b);
// Decay (server): the names online now keep their team's graves fresh; a grave whose owner's team has been away 14 days is
// removed with what it holds. Returns the graves removed.
int Combat_UpdateGraveOwners(const std::vector<std::string>& online, int64_t now);
// (#3802) Authority only, in sim ticks: food on the ground (dropped piles) ages and rots; graves stay frozen.
void Combat_SpoilPiles(int64_t dtTicks);
// Replication (#804, NetMsg 31): the graves (not dropped piles) as the server lists them, and a client's mirror of them
// (drawn; its own and its team's get a compass waypoint and a toast when new). Version: bumps on every change.
struct GraveInfo { uint32_t id = 0; std::string body; DVec3 local{}; std::string owner, name; uint8_t style = 0; int64_t diedAt = 0;
                   bool dropped = false; std::vector<std::string> items; }; // (#865) a dropped pile and up to 3 of its item ids
std::vector<GraveInfo> Combat_GraveList();
int Combat_TestGraveOffHand(size_t index); // (#1856 tests) the off hand's item index in the index-th grave or pile (-1 none)
void Combat_SetGraveMirror(const std::vector<GraveInfo>& list, const std::string& me);
uint32_t Combat_GraveVersion();
uint8_t Combat_GraveStyle(const std::string& body, const DVec3& local, uint32_t id); // 0 cross, 1 headstone, 2 monolith
void Combat_TestAddGrave(const std::string& body, const DVec3& local, uint8_t style, const std::string& owner); // --shot-graves

// --test-combat: called once a frame once the world is idle; true when finished (it prints PASS or FAIL).
bool Combat_TestFrame(Scene& world);

#endif
