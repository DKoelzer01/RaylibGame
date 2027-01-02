#ifndef SURVIVAL_H
#define SURVIVAL_H

#include <cstdint>
#include <cstdio>
#include <functional>
#include <string>
#include <map>
#include "damage.h" // (#1215) resistances and status effects
#include "defense.h" // (#1218)
#include "armour.h" // (#1220) armour worn over the suit
#include <set>
#include <unordered_map>
#include <utility>
#include <vector>
#include <raylib.h>

class Scene;

// Suit survival loop: oxygen drains outside the ship's life-support field, power drains with
// recharging the jetpack and the headlamp, health drops when suffocating or from hard landings. Death
// respawns you at the ship.
struct SurvivalState {
    float oxygen = 100.0f, power = 100.0f, health = 100.0f;   // 0..100
    Resistances resist;              // (#1215) per damage type and flat armour; Combat_RefreshArmour sets it from the worn armour (#1220)
    ArmourWorn worn;                 // (#1220) armour worn over the suit, one id per slot (saved: armour_worn line; local player only)
    float armourPoise = 0.0f;        // (#1220) extra max poise from the worn pieces (Combat_DamageFor adds it to Poise_PlayerMax)
    float loadKg = 0.0f;             // (#1220) worn armour + the held weapon, kg (not saved)
    LoadClass loadClass = LoadClass::Light; // (#1220) from loadKg (Armour_LoadClassOf)
    float staminaScale = 1.0f;       // (#1220) the load class's stamina cost multiplier (sprint, dodge, block, swing)
    StatusState status;              // (#1215) burn, chill, bleed, poison (shock is an instant interrupt)
    float fallDamageTaken = 0.0f;   // health lost to hard landings so far (not saved; tests tell it from other damage, #439)
    const char* lastHarm = "";      // (#844) what last took health: fall, hit, vacuum, suffocation, starvation, heat (not saved; logs)
    float lastFallSpeed = 0.0f;     // (#844) m/s into the ground at the last harmful landing (logs)
    float oxygenDrainPerSec = 0.35f;                          // ~5 minutes per tank
    float powerDrainPerSec = 0.05f;                           // life support baseline
    float jetpackPowerPerTank = 25.0f;                        // suit power to recharge an empty jetpack tank
    float lastJetpackFuel = 1.0f;                             // fuel at the end of the last update (recharge tracking)
    float suffocationDamagePerSec = 6.0f;
    float lifeSupportRefillPerSec = 12.0f;                    // inside / near the ship
    float headlampPowerPerSec = 0.15f;                        // ~11 min of lamp on a full suit
    bool headlamp = false;                                    // L toggles; goes out at 0 power
    // Hunger: the food bar empties in ~45 min of play (faster running or on the jetpack, and in the
    // cold); at 0 health falls slowly, above 80 it heals.
    float food = 100.0f;
    int64_t copper = 0;          // (#5643) the wallet, one for every trader; kept on death (saved: copper line)
    float foodDrainPerSec = 100.0f / (45.0f * 60.0f);
    float starvationDamagePerSec = 0.5f;
    float wellFedHealPerSec = 0.25f;
    // The air around you (deg C): latitude, height, day and night, shelter underground; NaN in
    // vacuum (the suit regulates). Below 5 C food drains faster; above 35 C slow damage.
    float temperature = 20.0f;   // felt air temperature, C (#1099: eased toward the air's, so it changes over seconds; NaN: none)
    int tempBand = 0;            // (#1099) -1 cold, 0 fine, 1 hot: what the readout shows, with 1 C of hysteresis at each edge
    // (#1472) Heat: the depth band's (or hot air's) heat level against the suit's heat rating. A suit one rating short fills
    // the heat bar in 3 min, two short in 30 s; full, it hurts. A suit that stands the heat cools it twice as fast.
    float heat = 0.0f;           // 0..100
    int heatLevel = 0;           // 0..2: the heat here (0 above 250 m, 1 to 500 m, 2 below; hot air counts too)
    bool heatWarned = false;     // the half-full warning was shown (again after the bar falls below a quarter)
    float sickUntil = 0.0f;                                   // raw meat: food drains faster for a while
    bool inLifeSupport = false;
    float breathableAltitude = 15000.0f;                      // a planet's air is breathable below this (m above sea level)
    float airRefillPerSec = 4.0f;                             // suit oxygen top-up from breathable air
    bool breathable = false;
    bool inGas = false;                                       // in a dungeon's poison gas (#719) or a cave gas pocket (#1472): not breathable
    uint8_t caveGas = 0;                                      // (#1472) the cave gas at the head: 0 none, 1 CO2 (oxygen x3), 2 methane (x1.5); see Survival_GasDrain
    uint32_t lastGasBlast = 0;                                // (#1472) the last methane blast this player took (CaveGas_BlastDamage)
    bool underwater = false;                                  // the head is in water (oxygen drains faster)
    bool inVacuum = false;                                    // outside any breathable air (space, the moon, ring rocks)
    float vacuumTime = 0.0f;                                  // seconds in vacuum in a suit not rated for it (60 s, then it hurts)
    // Stamina (#165, combat.cpp): sprinting, swings and blocked hits spend it; it comes back after a short rest.
    float stamina = 100.0f;                                   // 0..100
    double staminaUsedAt = -1e9;                              // sim time of the last spend (regen waits a moment)
    bool blocking = false;                                    // holding a block this step
    float hitDamageTaken = 0.0f;                              // health lost to hits so far (not saved; tests)
    double lastHitAt = -1e9;                                  // sim time of the last hit taken (the camera shake, hit-stop)
    float lastHitStrength = 0.0f;                             // 0..1 (20 damage = 1)
    double lastDealtAt = -1e9;                                // (#1216) sim time of the last melee hit landed (the hit-stop)
    float lastDealtDamage = -1.0f; // (#3758) damage of the last hit the player landed (the hit-stop length); -1: none recorded, 0: fully resisted; runtime only, not saved
    int shocks = 0;                                           // (#1216) shocks taken (a melee wind-up sees each one)
    PoiseState poise;                                         // (#1217) from armour (combat.cpp sets its size)
    int staggers = 0;                                         // (#1217) times staggered (a melee wind-up sees each one)
    bool hyperArmour = false;                                 // (#1217) in a heavy or two-handed wind-up now: hits don't stagger
    // (#1218) Parry, dodge and the winded state (defense.h).
    double blockStartedAt = -1e9;                             // sim time the block was raised (the parry window counts from it)
    // (#1776) An RMB tap parries, a hold blocks: the press opens the parry window; held past it (or past a parry that
    // landed) is the block. parryReadyAt: the next tap that can parry (a short recovery after each).
    bool rmbHeld = false, parrying = false, parryLanded = false;
    double rmbDownAt = -1e9, parryStartedAt = -1e9, parryReadyAt = 0.0;
    double lastParryTapAt = -1e9; int parrySpam = 0; // (#3688) repeat-tap anti-spam (combat.cpp)
    float windedLeft = 0.0f;                                  // s winded left (ran out of stamina: no heavies, no dodge, slow walk)
    bool staminaEmpty = false;                                // at 0 last step (the winded state starts once per emptying)
    float dodgeInvuln = 0.0f;                                 // s of a dodge's invulnerability left
    bool invulnerable = false;                                // (#1561) creative mode: no damage of any kind, no death (set every step)
    int dodges = 0, parries = 0;                              // counters (a melee swing sees dodges; tests)
    double riposteParryAt = -1e9;                             // (#3362) sim time of the last parry a blade hit has not used yet (not saved)
    float shieldStops = 0.75f, shieldArcDeg = 60.0f, shieldParryWindow = 0.15f; // the off hand's shield (Combat_Step sets it)
    DoubleTap taps;                                           // the double-tap dodge's last presses
    bool dead = false;
    double deathTime = 0.0;
    int deaths = 0;
    // The bed this player set as their spawn (#800): body name, plot id and the bed's first cell. Respawn goes there while a
    // bed still stands in that cell with room to stand on it; otherwise at the start (and the bed is forgotten).
    bool hasBed = false;
    std::string bedBody;
    uint32_t bedPlot = 0;
    int bedCell[3] = { 0, 0, 0 };
};
extern SurvivalState& survival; // the local PlayerSession's (#313)

// The world's difficulty (saved with it; new worlds take settings.difficulty): 0 peaceful (no night
// threats or hostile animals, hunger x0.6, extra food to start), 1 normal, 2 hard (no Map in the
// starting kit, hunger x1.25, threats bite harder and come more often),
// 3 easy (hostiles on, threat x0.6, hunger x0.8, night spawns as normal).
constexpr int kDifficultyMax = 3; // highest world difficulty value (3 = easy, appended after hard so saves keep their numbers, #3278)
extern int worldDifficulty;
float Difficulty_HungerScale();
float Difficulty_ThreatScale(); // 0 peaceful, 0.6 easy, 1 normal, 1.5 hard
const char* Difficulty_Name(int d);
const char* Difficulty_Blurb(int d); // one line for menus: 0 peaceful, 3 easy, 2 hard, else normal
int Difficulty_MenuOrder(int slot);  // menu slot 0..3 -> difficulty value: {0, 3, 1, 2}
int Difficulty_MenuSlot(int d);      // inverse: 0->0, 3->1, 1->2, 2->3

struct PlayerInput;
void Survival_Update(Scene& world, float dt, const PlayerInput& in);
// Consumables (the hotbar uses them): oxygen canister, power cell (charges the ship while piloting).
bool Survival_IsUsable(const std::string& id);
bool Survival_UseItem(const std::string& id);
// #337: a client process's item use goes to the server (set by the join); a server applies one for a remote player.
inline std::function<void(const std::string& id)> gSurvivalUseRequest;
struct SuitStats; class Inventory; struct ResearchState;
// (#1614) Reads one held research note into `team`'s research: the units granted (the note is consumed), 0 when not held,
// not a note, or the node takes no more from notes (nothing consumed). No UI: local play and the server share it.
int Survival_ReadNoteFor(const std::string& id, Inventory& inventory, ResearchState& team);
bool Survival_UseItemFor(const std::string& id, SurvivalState& survival, Inventory& inventory, const SuitStats& stats, bool local, float cookedScale = 1.0f); // cookedScale (#3361): that player's food_value perk
// (#3907) A joined client's MsgVitals sick flag (32): starts the 60 s sick window the host's raw-meat eat set, only on the not-sick to sick transition. True when newly sick.
bool Survival_ApplySickFlag(SurvivalState& survival, bool sick);
bool Survival_IsFood(const std::string& id);  // resources/data/foods.txt
float Survival_FoodValue(const std::string& id);
int Survival_ShelfDays(const std::string& id); // (#3802) shelf days from foods.txt column 4; 0 = not food
void Survival_OnLanding(float impactSpeed);   // fall damage
void Survival_Respawn(Scene& world);
// #337: the same for a given player (a server's remote players: local false - no UI, sounds, quests, rocket or ship; the weather
// and temperature where that player is). Survival_Update / _Respawn / _OnLanding are these for the local player.
// `skills`: a remote player's, for his perks (hunger, cold, fall_safe; #5539). The local player's own are used when local.
struct Player; class Inventory; struct SuitStats; struct SkillState;
void Survival_StepFor(Scene& world, float dt, const PlayerInput& in, SurvivalState& survival, Player& player, Inventory& inventory, const SuitStats& stats, bool local, const SkillState* skills = nullptr);
void Survival_RespawnFor(Scene& world, SurvivalState& survival, Player& player, bool local);
// Beds (#800). SetBedFor: the part at (body, plot, part) is a bed: make it this player's spawn (false: not a bed). BedSpawnFor: where
// the player would wake on their bed (render-space feet on top of it), false when it is gone or something stands on it.
class Planetoid; class Plot;
bool Survival_SetBedFor(SurvivalState& survival, const Planetoid& body, const Plot& plot, int part, bool local);
bool Survival_BedSpawnFor(const SurvivalState& survival, Planetoid*& body, Vector3& renderFeet);
// A joined game (#800): right-clicking a bed asks the server (main.cpp sets it); unset, the bed is set locally.
inline std::function<void(const Planetoid& body, const Plot& plot, int part)> gBedUseRequest;
// True: a soft landing that earns Athletics XP (at most one every 10 s). The local player's is paid inside; a remote's
// (#3907) is the caller's to pay, with its own lastSoft time (nullptr: never due).
bool Survival_OnLandingFor(SurvivalState& survival, const SuitStats& stats, float impactSpeed, bool local, const SkillState* skills = nullptr, double* lastSoft = nullptr);
void Survival_DrawHUD();
int Survival_HudHeatRating();        // (#3668) the heat rating the HUD shows: the best of the suit, a heat draught and worn armour
int Survival_HeatRating(const SuitStats& stats, const ArmourWorn& worn); // (#3668) the better of the two, no stacking
bool Survival_VacuumRated(const SuitStats& stats, const ArmourWorn& worn); // (#3668) suit module or one vacuum_seal piece
float Survival_ColdShare(const SuitStats& stats, const ArmourWorn& worn); // (#3668) the smaller of the suit's cold share and worn armour's capped coldShare
bool Survival_VitalsShown(); // (#575) settings.showVitals: the vitals bars hide when it is off
SuitStats Survival_HudSuit(); // (#5294) the suit with potion effects, as the HUD shows it
const char* Survival_BiomeName();   // the biome where the player stands: "Birch grove (Forest)" ("" off-planet; #1977)
// (#1987) The caption's biome line in parts: the variant's display name where the player stands ("Birch grove";
// "" off-planet, or when the variant has no name of its own), and the type's name ("Forest"; "" off-planet).
const char* Survival_VariantLabel();
const char* Survival_BiomeTypeLabel();
// (#1099) The felt temperature eases toward `air` (C, NaN: none) over a few seconds; the readout's cold/hot band changes only
// 1 C past each edge (5 C, 35 C).
void Survival_FeelTemperature(SurvivalState& s, float air, float dt);
// (#1472) Heat with depth (the user's numbers, 2026-11-27). The heat level at `depth` m under the generated surface (0 above
// 250 m, 1 to 500 m, 2 below), raised by hot felt air (`airC`, NaN: none; above 35 C: 1, above 50 C: 2).
int Survival_HeatLevel(float depth, float airC);
// The heat bar after dt s at `level` in a suit of heat `rating` (SuitStats::heat): one short fills it in 180 s, two in 30 s;
// a suit that stands the heat cools it in 90 s from full.
float Survival_HeatStep(float heat, int level, int rating, float dt);
constexpr float kHeatDamagePerSec = 0.5f; // (#1472, the user's 2026-11-27) health a second while the bar is full (200 s from full health)

// (#3668) How much faster than normal the oxygen drains in gas: CO2 and vent gas 3x, methane 1.5x (`caveGas` as
// SurvivalState::caveGas). The one rule for every gas protection (a draught's SuitStats::gasFilter, the armour affix):
// protected, the rate is the normal 1x, however many there are. The air stays unbreathable and methane still explodes.
float Survival_GasDrain(bool ventGas, uint8_t caveGas, const SuitStats& stats, const ArmourWorn& worn);

// Lightweight objective tracker for the vertical slice.
void Objectives_Update(Scene& world);
void Objectives_DrawHUD();
// Quest book (tiers.txt): current tier, advanced when its gate item is made or placed.
// One quest book's progress (#338): single player has one (the local game's); a server keeps one per team (quests and tiers
// belong to teams, user 2026-11-16 on #303). Every QuestBook_* / QuestTree_* call works on the selected book.
struct QuestBookState {
    int tier = 0;
    std::set<std::string> placed;                    // items placed ("place" tasks, tier gates)
    std::set<int> visitedBodies;
    bool reachedOrbit = false, visitedMoon = false, visitedRing = false;
    std::map<std::string, double> counts;            // events for "do" tasks: eat, feed, penned, till, plant, harvest, ...
    std::set<std::pair<int, int>> tasksDone;         // main line: (tier, task)
    std::set<std::string> treeDone;                  // side lines: node ids (questtree.cpp)
    std::map<int, double> tierSeconds;               // (#1199) the tier clock: seconds of play in each tier (sim time: not loading or paused)
    // "get" tasks count what was obtained. The local book reads the local inventory's totals (saved with them, as before);
    // a team book keeps its own, the sum of what its members obtained on the server.
    bool ownObtained = false;
    std::unordered_map<std::string, double> obtained;
    // (#1728) What the book's machines finished (a recipe's outputs, whether or not anyone took them). A "get" task counts the larger
    // of obtained and made per item (an item both made and taken counts once). Saved as "made" lines (old saves: empty).
    std::unordered_map<std::string, double> made;
};
QuestBookState& QuestBook_LocalState();
void QuestBook_Select(QuestBookState* book);         // nullptr: the local one again
QuestBookState& QuestBook_Selected();
// Rewards and announcements (#816): unset, a finished side-line node pays the local inventory and toasts; a server sets
// these while it evaluates a team's book (the completing player is paid through Host_Give; the team hears the news).
inline std::function<void(const std::string& item, int count)> gQuestReward;
inline std::function<void(const std::string& text)> gQuestNews;
// (#1271 L6b-2) Whether a tier may close beyond its tasks (the research milestone of tiers 3-7); unset: tasks alone.
inline std::function<bool(int tier)> gQuestTierGate;
// (#3770) Whether a tier gates on its milestone count instead of its tasks; unset: tasks gate it, as today.
inline std::function<bool(int tier)> gQuestTierOnMilestones;
void QuestBook_Update();
void QuestBook_NotePlaced(const std::string& item);
void QuestBook_NoteMade(const std::string& item, double n = 1.0, bool fromFactory = false); // (#1728) a machine of this book finished n of item; (#2358) fromFactory: the host's team is credited by Host_Start's claim lookup instead of the mirror
double QuestBook_MadeCap(const std::string& item);                 // (#1728) the most any "get" task or node asks of it (0: none)
// Events counted for "do <event> <n>" tasks (eat, feed, penned, till, plant, harvest, waypoint, modules, explored).
void QuestBook_Count(const std::string& event, double n = 1.0);
void QuestBook_AtLeast(const std::string& event, double value); // a running maximum (penned animals, modules fitted)
double QuestBook_CountOf(const std::string& event);
// Whether a task spec ("get iron_ingot 3", "place kiln", "do eat 1", ...) is met now (the quest tree).
bool QuestBook_Met(const std::string& kind, const std::string& target, double n);
int QuestBook_Tier();
void QuestBook_SetTier(int tier);
// (#1199) The tier clock: call once a frame with the sim time (negative while loading); the time since the last call (none after a load or a jump
// back) goes to the current tier. QuestBook_TierSeconds: that tier's seconds so far.
void QuestBook_TickClock(double simTime);
double QuestBook_TierSeconds(int tier);
int QuestBook_TierReport(const char* savePath); // (#1199) --tier-report: prints each quest book's hours per tier
void QuestBook_Reset();                         // a new game: tier 0, nothing done
void QuestBook_Save(FILE* f);                   // tier, done tasks, placed machines, obtained totals
bool QuestBook_LoadLine(const char* tok, FILE* f);
// The tiers and their tasks (HUD, the Quests tab).
int QuestBook_TierCount();
const char* QuestBook_TierName(int tier);
const char* QuestBook_TierText(int tier);
int QuestBook_TaskCount(int tier);
const char* QuestBook_TaskText(int tier, int task);
bool QuestBook_TaskDone(int tier, int task);
// Pinned quests (#825): up to kMaxPins tasks shown on the HUD; the player's own (their record), not the team's.
constexpr int kMaxPins = 3;
bool QuestBook_Pin(int tier, int task, bool on);   // false: already kMaxPins pinned (or no such task)
bool QuestBook_Pinned(int tier, int task);
const std::vector<std::pair<int, int>>& QuestBook_Pins();
// (#5637) The text of the first pinned, unfinished task that needs more than `kept` of `item`: a "get" of it, or a "get" /
// "place" whose own recipe takes it (one step, no deeper). "" = none.
std::string QuestBook_PinnedNeed(const std::string& item, double kept);
void QuestBook_ClearPins();
void QuestBook_SavePins(FILE* f);
bool QuestBook_LoadPinLine(const char* tok, FILE* f);
void Objectives_MarkVisitedBody(int bodyIndex);

#endif
