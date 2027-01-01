#pragma once

// Skills in play (#883): the local player's SkillState (PlayerSession::skills) fed by the game's events and read for its
// multipliers. skills.h is the model (no game state); this connects it: the terrain tool's hooks (gSkillEvent,
// gSkillStat), the world's XP rate, the anti-farming cell share for strokes, level-up toasts and pick wear.
// A joined client's strokes are the server's (no local XP yet): server-side XP is slice 2.

#include <cstdint>
#include <string>
#include <vector>
#include <raylib.h>
#include "combat.h" // (#3433) CritStats: the weapon's own crit, the crit perks add to

enum class PartType : uint8_t;
class Planetoid;
struct SkillState;
struct DamageEvent;
struct SurvivalState;
struct ProjSpawn;

void SkillPlay_Init();                                              // once at start-up: sets the terrain tool's hooks
// Tool wear for `strokes` strokes with `toolId` in hand, after the perks (pick_wear for picks; #919: shovel_wear for shovels and hoes,
// axe_wear for axes): the strokes that wear it.
int SkillPlay_WearStrokes(const std::string& toolId, int strokes);
int SkillPlay_LevelUps();                                           // (tests) level-ups the local player has had since start-up
// (#3358) Combat. The local player's multiplier for the held item's skill: Skills_Stat(LocalSession().skills, <Skills_WeaponSkill(heldItem)> + "_" + suffix); 1.0 when the item trains no skill. heldItem "" = bare hands.
double SkillPlay_MeleeStat(const std::string& heldItem, const char* suffix);
// (#3355) the XP n of one melee hit: Skills_CombatXpScale(Creature_Tier(speciesId, targetMaxHealth), Skills_WeaponTier(baseDamage), elite). An empty speciesId falls back to the health band.
double SkillPlay_MeleeXp(float baseDamage, float targetMaxHealth, const std::string& speciesId = "", bool elite = false);
// (#3477) A landed melee hit pays the held weapon's skill: event "hit_<skill>" with n = SkillPlay_MeleeXp(baseDamage, targetMaxHealth, speciesId, elite) x kFightHits x kHitShare; when killed, "kill_<skill>" too with n = SkillPlay_MeleeXp(...) x kFightHits x (1 - kHitShare). Nothing when the item trains no skill.
// dealt = the health the hit took (after resistances), healthBefore = the creature's health before it; dealt < 0 means unknown = the whole creature.
// paid = the hit share already paid for this creature (0..kHitShare), updated; nullptr = no cap.
void SkillPlay_MeleeHitXp(const std::string& heldItem, float baseDamage, float targetMaxHealth, const std::string& speciesId = "", bool elite = false, bool killed = false, float dealt = -1.0f, float healthBefore = -1.0f, double* paid = nullptr);
// (#3359) Combat. The local player's multiplier for the launcher's skill: Skills_Stat(LocalSession().skills, Skills_RangedSkill(launcherItem) + "_" + suffix); 1.0 when the item is no launcher.
double SkillPlay_RangedStat(const std::string& launcherItem, const char* suffix);
// (#3433) The same perks and XP events for ANY player's SkillState (a joined player's, as the host keeps it).
double SkillPlay_MeleeStatOf(const SkillState& s, const std::string& heldItem, const char* suffix);   // Skills_Stat(s, Skills_WeaponSkill(heldItem) + "_" + suffix); 1.0 when no skill
double SkillPlay_RangedStatOf(const SkillState& s, const std::string& launcherItem, const char* suffix); // same with Skills_RangedSkill
void SkillPlay_ApplyMeleePerks(const SkillState& s, const std::string& heldItem, DamageEvent& e); // e.amount *= "damage" stat; e.poise *= "poise" stat; a fromBehind hit also *= "backhit" stat
// (#3362) The Riposte synergy: a blade hit within riposte_window - 1 seconds of this player's last parry does riposte_bonus
// times the damage (both parts), and uses the parry up. Any other weapon, a late hit or the synergy off: e is unchanged.
void SkillPlay_ApplyRiposte(const SkillState& s, SurvivalState& sv, const std::string& heldItem, DamageEvent& e);
// (#3433) The slotted combat keystones' conditions on one landed hit: `stat` = Skills_Stat(s, <name>) (1.0 unslotted), `flag` = Skills_Flag(s, <name>).
// In order: flag bleed_on_hit and flag poison_on_knife (heldItem's skill "knives_unarmed") set e.status when it is still StatusKind::None;
// e.amount *= stat low_health_dmg when targetHealthFrac < 0.30, else stat not_low_health_dmg; stat half_health_dmg when targetHealthFrac < 0.50;
// stat armoured_dmg when targetFlatArmour > 0; stat 1 + (berserk_dmg - 1) x (1 - playerHealthFrac) x 0.5;
// stat after_dodge_dmg when airborneOrDodged (airborne, within 0.5 s of leaving the ground, or dodging; call sites compute it); stat grounded_light_dmg when !airborneOrDodged and !e.heavy;
// stat front_dmg when fromFront; flag backhit_crit and e.fromBehind set e.crit. e.poise, e.extraAmount, e.type and a preset e.status stay.
void SkillPlay_ApplyKeystoneHit(const SkillState& s, const std::string& heldItem, DamageEvent& e, float targetHealthFrac, float targetFlatArmour, float playerHealthFrac, bool airborneOrDodged, bool fromFront);
void SkillPlay_ApplyShotPerks(const SkillState& s, const std::string& launcherItem, DamageEvent& e); // e.amount *= ranged "damage"; e.extraAmount *= ranged "damage"; e.poise *= ranged "poise"
// (#3433) base plus the item's skill crit perks: chance += stat "crit_chance" - 1, bonus += stat "crit_dmg" - 1 (ranged: Skills_RangedSkill, else Skills_WeaponSkill).
CritStats SkillPlay_CritStatsOf(const SkillState& s, const std::string& item, bool ranged, CritStats base);
// (#3433) a shot as it leaves: vel *= ranged "speed" stat; critChance, critBonus add the "crit_chance" and "crit_dmg" stats minus 1; recoverBonus += stat "recover" - 1.
void SkillPlay_ApplyShotLaunch(const SkillState& s, const std::string& launcherItem, ProjSpawn& out);
struct SkillXpEvent { std::string event; double n = 0.0; int element = -1; }; // element: a spell hit's DamageType, -1 none
constexpr double kFightHits = 5.0; // GUESS: typical hits to kill; a whole fight pays SkillPlay_MeleeXp x this (in event n)
constexpr double kHitShare = 0.6;  // the share of the fight paid by hits; the kill pays 1 - this
// (#3433) (#3477) The XP events of one landed hit, in order: melee (ranged=false) pays "hit_<Skills_WeaponSkill(item)>", ranged "hit_<Skills_RangedSkill(item)>"; both pay "kill_<same skill>" too when killed.
// n = SkillPlay_MeleeXp(damage, targetMaxHealth, speciesId, elite) x kFightHits x kHitShare for a hit, x kFightHits x (1 - kHitShare) for the kill.
// dealt = the health the hit took (after resistances), healthBefore = the creature's health before it; dealt < 0 means unknown = the whole creature. paid = the hit share already paid for this creature (0..kHitShare), updated; nullptr = no cap. Empty when the item trains no skill.
std::vector<SkillXpEvent> SkillPlay_HitEvents(bool ranged, const std::string& item, float damage, float targetMaxHealth, bool killed, const std::string& speciesId, bool elite, float dealt = -1.0f, float healthBefore = -1.0f, double* paid = nullptr);
// (#3675) The XP events of one landed spell hit: "hit_arcane", then "kill_arcane" when killed, split and capped as SkillPlay_HitEvents
// (kFightHits, kHitShare, `paid`), with the damage's element on each. No gear tier: a spell is never "outgrown" (GUESS).
std::vector<SkillXpEvent> SkillPlay_SpellHitEvents(DamageType element, float targetMaxHealth, bool killed, const std::string& speciesId, bool elite, float dealt, float healthBefore, double* paid);
// (#3675) The local player's spell on creature `creature` (its index): Animals_HitEvent, and the Arcane XP for what it took.
void SkillPlay_SpellHitCreature(int creature, const DamageEvent& e);
// (#3433) (#3477) A landed ranged hit pays the launcher's skill: event "hit_<skill>", and "kill_<skill>" too when killed.
// n = SkillPlay_MeleeXp(shotDamage, targetMaxHealth, speciesId, elite) - the species' real tier (Creature_Tier) and the elite flag, the same formula as melee -
// x kFightHits x kHitShare for a hit, x kFightHits x (1 - kHitShare) for the kill; nothing when the item trains no skill.
// dealt = the health the hit took (after resistances), healthBefore = the creature's health before it; dealt < 0 means unknown = the whole creature. paid = the hit share already paid for this creature (0..kHitShare), updated; nullptr = no cap.
void SkillPlay_RangedHitXp(const std::string& launcherItem, float shotDamage, float targetMaxHealth, bool killed, const std::string& speciesId = "", bool elite = false, float dealt = -1.0f, float healthBefore = -1.0f, double* paid = nullptr);
// The local player turned or took a hit: kind "block" or "parry" (event "block"/"parry") or "armour_hit" (event "armour_hit_" + loadClass, "light", "medium" or "heavy"); n = Skills_CombatXpScale(Skills_DamageTier(damage), 0).
void SkillPlay_DefendXp(const char* kind, float damage, const char* loadClass);
// (#919) (#5648) After a step on foot: adds the ground distance to walked and returns the whole 10 m stretches completed
// (walk_10m events). The local player and the host's copy of a joined one count by this.
struct Player;
int SkillPlay_WalkEvents(double& walked, const Player& p, float dt);
// (#919) Once a sim step on foot: Athletics' walk_10m (every 10 m walked on the ground) and Survival's night (a night
// lived through: the sun was down a minute or more and came up again with the player alive).
class Scene;
void SkillPlay_Step(Scene& world, float dt);

bool SkillPlay_IsStationPart(PartType t);   // parts a keystone swap counts as a camp, bed or bench
double SkillPlay_StationDistanceAt(const Planetoid& body, Vector3 bodyLocal); // m from bodyLocal (body-local) to the nearest station part on body; -1 when none
double SkillPlay_StationDistance(Scene& world); // m from the local player's feet to the nearest such part on the body they are on; -1 when none
