#pragma once

// Skills (#167, #883): use-based XP. Doing a thing earns its skill XP; each level gives a point to spend in that skill's
// perk tree (resources/data/skills.txt). Each tree has six tiers, opening at skill levels 1, 15, 30, 50, 75 and 99; a node
// is passive, keystone, ability, capstone or infinite (infinite perks open at level 100 and stack with diminishing returns).
// Perks multiply stats (+10% a rank, capped by ranks), stacking with the suit's modules. Skills never gate tech and have
// no cap. The user's answers on #167 (2026-11-18): respec with a craftable item, death costs some XP toward the next level
// (never a level), an XP-rate world setting, 10% team sharing.
//
// The model holds no UI and no game state beyond one player's SkillState: the game feeds events (Skills_Event) and reads
// multipliers (Skills_Stat); the Skills tab draws from it; saves and player records keep it as text lines.

#include <cstdint>
#include <functional>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>

class Inventory;

enum class PerkKind { Passive, Keystone, Ability, Capstone, Infinite }; // what a node in the tree is
enum class Loadout { Combat = 0, Work = 1 }; // the two keystone loadouts; index = (int)Loadout
struct SkillDef { std::string id, name; std::map<std::string, double> xp; std::string group = "work"; }; // xp: per event; group: "combat" or "work"
struct PerkDef {
    std::string id, skill, name, text;
    int tier = 1, cost = 1, ranks = 1;
    std::vector<std::string> needs;                       // perks it needs (a rank of each)
    std::vector<std::pair<std::string, double>> effects;  // stat, per rank (an infinite perk's value is its max bonus)
    std::string ability;                                  // "" none
    PerkKind kind = PerkKind::Passive;
    std::string family;                                   // "" = the keystone family is its skill id
};
struct AbilityDef { std::string id, family, kind; float stamina = 0.0f; double cooldown = 0.0; std::vector<double> params; }; // (#3433) params: the kind's numbers

// (#3362) A synergy perk: on while both skills are at `level` or higher. Derived from the levels, so it costs no point and
// is in no save or message; its effects add into Skills_Stat like a tree perk's.
struct SynergyDef {
    std::string id, skill[2], name, text;
    int level = 30;
    std::vector<std::pair<std::string, double>> effects;  // stat, value (no ranks)
};

// One player's skills: XP per skill and perk ranks. Levels and points follow from them.
struct SkillState {
    std::map<std::string, double> xp;                     // by skill id
    std::map<std::string, int> ranks;                     // by perk id
    std::vector<std::string> slotted[2];                  // keystone perk ids in the Combat / Work loadout (index = (int)Loadout)
    std::map<std::string, std::string> abilityBind; // (#3433) family -> ability perk id; empty id unbinds
    // Anti-farming (not saved): ground this player filled (a cell key) and when, so filling a hole and digging it out again
    // pays little (digging on into the same spot, a hole going down, pays in full).
    std::unordered_map<uint64_t, double> filledCells;
    std::map<int, int> machineRemovals; // (#3361) PartType cast to int -> unused removal credits for that type
};

// The tables (resources/data/skills.txt), loaded once. Tests may load their own text.
bool Skills_Load(const char* path = "resources/data/skills.txt");
bool Skills_LoadText(const std::string& text);
const std::vector<SkillDef>& Skills_All();
const std::vector<PerkDef>& Skills_Perks();
const std::vector<SynergyDef>& Skills_Synergies();
const char* Skills_StatName(const std::string& stat); // the Stats panel's name for a perk stat; the id itself if unnamed
bool Skills_SynergyActive(const SkillState& s, const SynergyDef& y); // (#3362) both skills at y.level or higher
const SkillDef* Skills_Find(const std::string& id);
const PerkDef* Skills_FindPerk(const std::string& id);
const std::vector<AbilityDef>& Skills_Abilities();
const AbilityDef* Skills_FindAbility(const std::string& id); // nullptr when unknown

// The curve: the RuneScape curve; level 99 = 13,034,431 XP; no cap.
double Skills_XpForLevel(int n);                          // the step to reach n (n >= 1; step(1) = 0)
int Skills_LevelOf(double xp);                            // the level a total XP gives (1 with no XP)
double Skills_Progress(double xp);                        // 0..1 toward the next level
constexpr int kSkillTiers = 6;                            // tiers per tree
constexpr int kSkillTierLevel[kSkillTiers] = { 1, 15, 30, 50, 75, 99 }; // tiers open at these skill levels
constexpr int kInfiniteLevel = 100;                       // infinite perks open at this skill level

// XP. rate: the world's XP-rate setting (0.5 / 1 / 2 / 5). Returns the levels gained (for a toast).
int Skills_AddXp(SkillState& s, const std::string& skill, double xp, double rate = 1.0);
// An event the game counted (rock_stroke, ore_stroke, gem, chop, ...): every skill that pays for it gains its XP x n.
// Returns the levels gained across skills; levelled (if given) gets each skill that levelled.
int Skills_Event(SkillState& s, const std::string& event, double n = 1.0, double rate = 1.0, std::vector<std::string>* levelled = nullptr);
// (#3358) Combat XP. There is no creature tier field: a creature's tier is its max-health band (GUESS).
int Skills_CreatureTier(float maxHealth);   // <=15 1, <=30 2, <=50 3, <=80 4, else 5
int Skills_DamageTier(float amount);        // a hit taken: <=8 1, <=14 2, <=24 3, <=40 4, else 5
int Skills_WeaponTier(float baseDamage);    // a held weapon's light-hit damage: <5 1, <8 2, <12 3, <18 4, else 5
// x1.8 per tier above 1, x3 more for an elite; targetTier + 2 < gearTier (gearTier > 0) pays 10% of that.
double Skills_CombatXpScale(int targetTier, int gearTier, bool elite = false);
// The combat skill a held item trains: sword, axe, greatsword -> "blades"; mace, hammer, club, maul -> "blunt"; spear -> "polearms"; knife, dagger and an EMPTY id (bare hands) -> "knives_unarmed"; any other tool -> "".
std::string Skills_WeaponSkill(const std::string& itemId);
// (#3359) The ranged skill a launcher class trains: Thrown and Sling -> "thrown"; Bow and Crossbow -> "bows"; Firearm -> "firearms"; Energy, Turret, Cast -> "".
std::string Skills_LauncherSkill(int launcherClass); // a LauncherClass cast to int
// The ranged skill the launcher fired by held item `itemId` trains (Launcher_ForItem); "" when the item is not a launcher. A thrown spear is Thrown (not Polearms).
std::string Skills_RangedSkill(const std::string& itemId);
// Cells are any stable key (a 1 m cell's coordinates packed); now in seconds. A fill notes its cell; a dig stroke pays
// 0.1 of its XP in a cell this player filled within the last 10 minutes, else all of it.
void Skills_NoteFill(SkillState& s, uint64_t cell, double now);
double Skills_DigShare(const SkillState& s, uint64_t cell, double now);
// (#3361) A removal earns a credit for that part type; the next place of the same type spends it and pays no XP.
void Skills_NoteMachineRemoved(SkillState& s, int partType);
bool Skills_MachinePlacePays(SkillState& s, int partType);
// Death (Q2): loses `share` of the progress toward the next level in every skill, never a level.
void Skills_OnDeath(SkillState& s, double share = 0.25);

int Skills_Level(const SkillState& s, const std::string& skill);
// (#1613) The quality ceiling (%) a Smithing level allows at the anvil: 105 at the start, 130 at level 25 (a step).
int Skills_SmithingCap(int level);
// (#3361 slice 2) A smith's own cap (the level's plus forge_cap, never past 130) and a forge perk stat as whole percent.
int Skills_SmithingCapOf(const SkillState& s);
int Skills_ForgePercent(const SkillState& s, const std::string& stat);
int Skills_CombatLevel(const SkillState& s); // the sum of the levels of every "combat" skill (an unstarted one counts 1)
int Skills_PointsSpent(const SkillState& s, const std::string& skill);
int Skills_PointsFree(const SkillState& s, const std::string& skill); // its level, less what its tree has spent
bool Skills_TreePending(const std::string& skill); // true only for the known skills whose perk tree has not arrived yet (arcane, engineering); the single list the level-up text and the tree-coverage test share
std::string Skills_LevelUpText(const std::string& skill, int level); // "Name level: a point to spend (Skills)", or just "Name level" when Skills_TreePending

// Perks. CanBuy explains why not ("" when it can).
std::string Skills_CanBuy(const SkillState& s, const std::string& perk);
bool Skills_Buy(SkillState& s, const std::string& perk);
// (#920) Set while joined (main.cpp): a perk point is a request to the server (its SkillState answers), not spent here.
inline std::function<void(const std::string& perk)> gSkillSpendRequest;
Loadout Skills_LoadoutOf(const std::string& skill); // Combat if the skill's group is "combat", else Work
std::string Skills_Family(const PerkDef& p); // p.family if not empty, else p.skill
int Skills_SlotCount(const SkillState& s, Loadout l); // 2 + skills in the group with level >= 99; no maximum
bool Skills_IsSlotted(const SkillState& s, const std::string& perk);
std::string Skills_CanSlot(const SkillState& s, const std::string& perk); // "" when it can be slotted
bool Skills_Slot(SkillState& s, const std::string& perk);
bool Skills_Unslot(SkillState& s, const std::string& perk);
std::string Skills_CanBind(const SkillState& s, const std::string& family, const std::string& perk); // "" when bindable, else why
bool Skills_BindAbility(SkillState& s, const std::string& family, const std::string& perk);
const std::string* Skills_BoundAbility(const SkillState& s, const std::string& family); // bound perk id, nullptr when none
// Swapping keystones needs a crafting station, bed or camp nearby (GUESS: no such helper exists yet, so the game sets this
// to the nearest one in metres; unset or a negative result means none).
constexpr double kSkillSwapRange = 4.0; // m (GUESS: no camp/bed/bench helper exists yet, so any crafting station within 4 m)
inline std::function<double()> gSkillNearestStation; // metres to the nearest crafting station, bed or camp; unset or a negative result means none
std::string Skills_SwapBlocked(); // "" when keystones may be swapped here, else why not
std::string Skills_SwapBlockedAt(double stationDist); // "" when a swap is allowed at that distance (m; negative: no station), else why not
bool Skills_ApplySlot(SkillState& s, const std::string& perk, bool slot, double stationDist, std::string* why = nullptr); // the server's slot change: swap range, then the slot rules
inline std::function<void(const std::string& perk, bool slot)> gSkillSlotRequest; // (#3377) set while joined (main.cpp): slotting is a request to the server
void Skills_Respec(SkillState& s, const std::string& skill); // every point of that tree back (the cost is the caller's: an item)
// Retraining: one manual from `inv`, every point of the tree back. False (nothing taken) with no points spent there or no manual.
bool Skills_Retrain(SkillState& s, Inventory& inv, const std::string& skill);
constexpr const char* kSkillRetrainPrefix = "retrain:"; // (#5648) joined: MsgSkillSpend's perk is this + the skill id

// A stat's multiplier: 1 + the sum over perks of ranks x per rank, plus the active synergy perks' values (negative for wear: 1 - 0.1 x ranks, never below 0.1).
// Stats in slice 1: rock_speed, ore_speed, ore_yield, stone_yield, gem_sense (#1474: the suit scan shows gem formations, 32 m a rank), pick_wear, rock_radius. (#919) Slice 2a:
// soil_speed, soil_radius, shovel_wear (Digging); chop_speed, log_yield, axe_wear (Woodcutting); fibre_yield, stone_find
// (Foraging); crop_yield, seed_yield (Farming); break_speed (Building); walk_speed, fall_safe (Athletics); hunger, cold
// (Survival). All act for the local player only until the server reads them (#920).
double Skills_Stat(const SkillState& s, const std::string& stat);
// (#3433) A keystone drawback flag: true while a slotted keystone carries the stat (a table line
// "effect <id> <flag> 1" on a slotted keystone). The five flags: no_block, no_parry, no_dodge_roll, no_sprint, no_charge_heavy.
bool Skills_Flag(const SkillState& s, const std::string& flag);
// An infinite perk's bonus at `rank`: maxBonus * (1 - 0.97^rank), 0 for rank <= 0 (the table's value is the max bonus).
double Skills_InfiniteBonus(double maxBonus, int rank);

// (#3379) The Skills tab's texts and layout, pure so tests can read them.
// "rank 2/3"; an infinite perk has no cap, so "rank N" and its current bonus ("rank 10  +3.9%").
std::string Skills_RankText(const PerkDef& p, int rank);
// "1 point a rank, 3 ranks"; an infinite perk: "1 point a rank, no rank cap".
std::string Skills_CostText(const PerkDef& p);
// The learnt, unslotted keystones of `skill` when its loadout is `l` (else none), in table order.
std::vector<std::string> Skills_SlotCandidates(const SkillState& s, const std::string& skill, Loadout l);
// A perk tile's height (px): name, the whole wrapped description (descPx tall), the footer (1 or 2 rows); at least 5 font heights.
float Skills_NodeHeight(float fontPx, float descPx, int footerRows = 1);
// The footer of a perk tile: the state word left, the rank text. They share a row when both fit innerW with a gap,
// else they stack: the state word above, the rank text right-aligned on the bottom row. x from the inner left edge;
// y is the row's top, px above the bottom row's top.
struct SkillsFooter { int rows; float statusUp, rankX; };
SkillsFooter Skills_Footer(float fontPx, float innerW, float statusW, float rankW);

// The world's XP rate (Q6: 0.5, 1, 2 or 5; saved with the world as "xp_rate", new worlds take the New World screen's).
inline float worldXpRate = 1.0f;

// The world length preset (#4284): short 0.6x, normal 1.0x, long 1.5x — a host world setting saved with the world
// (like worldXpRate, #883), never client-local. The preset scales every XP the world pays (#4284).
enum class WorldLength : int { Short = 0, Normal = 1, Long = 2 }; // (#4284)
inline WorldLength worldLengthPreset = WorldLength::Normal;
inline float WorldLengthFactor(WorldLength l) { return l == WorldLength::Short ? 0.6f : l == WorldLength::Long ? 1.5f : 1.0f; }
inline float WorldLengthFactor() { return WorldLengthFactor(worldLengthPreset); }
inline void World_SetLength(WorldLength l) { worldLengthPreset = l; } // (step 2) UI and save load
inline WorldLength World_GetLength() { return worldLengthPreset; }

// Team sharing (#920): a teammate `distance` m from the earner gets kTeamXpShare of the earner's event count n (the user's
// answer on #167: 10%), within teamXpRange (64 m, the user's choice on #920, 2026-11-20; RAYLIBGAME_TEAM_XP_RANGE overrides it); 0 beyond.
constexpr double kTeamXpShare = 0.10;
inline double teamXpRange = 64.0; // m
double Skills_TeamShare(double n, double distance);

// Saves and player records: "skill_xp <id> <xp>", "perk <id> <rank>" and "keystone_slot <combat|work> <perk>" lines.
std::string Skills_SaveText(const SkillState& s);
bool Skills_LoadLine(SkillState& s, const char* line);     // true when it was one of ours
void Skills_ValidateSlots(SkillState& s); // drops slots that are no longer valid
