#ifndef CREATURES_H
#define CREATURES_H

// Creature framework (#1223, Plan 12 step 1): what makes an animal a creature. Species keep their body, model, health
// and drops in animals.txt; resources/data/creatures.txt adds, per species, a faction, senses, behaviour, an attack,
// resistances, spawn rules and extra loot, and resources/data/factions.txt says which factions hunt, fear or ignore
// which. A species with a creatures.txt row is driven by the brain below (idle, wander, alert, chase, attack, retreat,
// flee, sleep); the rest stay plain animals.
//
// This file is the logic only (no world): data parsing, the faction table, senses (sight scaled by light, hearing from
// noise events) and the brain, a pure step function animals.cpp feeds with what the creature perceives.

#include "damage.h"

#include <raylib.h>
#include <cmath>
#include <cstdint>
#include <functional>
#include <map>
#include <string>
#include <utility>
#include <vector>

// ---- Factions ----
enum class Stance : uint8_t { Neutral, Hostile, Fears, Friendly };

struct FactionTable {
    std::vector<std::string> names;
    std::vector<Stance> m;                 // names.size()^2, row = the one deciding, column = the other
    int find(const std::string& name) const;
    int add(const std::string& name);      // the index (existing or new)
    Stance stance(int a, int b) const;     // a toward b (Neutral when unknown; a faction is Friendly to itself)
    void set(int a, int b, Stance s);
};
// Lines "faction | hostile: a, b | fears: c | friendly: d" ('#' comments). Factions named only as targets exist too.
bool Factions_Parse(const std::string& text, FactionTable& out, std::string* error = nullptr);
const FactionTable& Factions();            // resources/data/factions.txt (loaded once)
int Faction_Player();                      // the "player" faction's index

// ---- Species data ----
enum class Aggro : uint8_t { Passive, Defensive, Territorial, Predator };
enum class LightPref : uint8_t { None, Avoids, Drawn };
enum class Habitat : uint8_t { Surface, Night, Cave, Mouth, Dungeon };

// (#3092) Scavenger moves: what the attack picker can choose besides the plain strike.
enum class MoveKind : uint8_t { Approach, Light, Circle, BackOff, Heavy, Feint, Count };
const char* Move_Name(MoveKind k);  // "approach","light","circle","back","heavy","feint"

// (#3248) Picker tunables: the literals of Move_Weights and Brain_Moves as data (creatures.txt keys mt_<field lowercase>); defaults are today's values.
struct MoveTune {
    float circleRange = 3.5f, backRange = 2.5f;                 // circle / back-off allowed inside this x reach
    float avoidHeavy = 0.7f, avoidFeint = 2.0f, avoidCircle = 1.0f; // gains per share of its strikes avoided
    float swingBack = 2.0f, swingHeavy = 0.7f, swingCircle = 1.0f;  // gains per swing memory (0..1)
    float calmAfter = 5.0f, calmHeavy = 1.8f, calmLight = 1.3f;     // s since the last swing, then heavy and light x
    float swingDecay = 6.0f, avoidDecay = 20.0f;                    // memory time constants (s)
    float circleLen = 1.0f, circleVar = 0.8f, backLen = 0.8f, backVar = 0.4f; // move length = Len + Var * rand
    float circleSpeed = 0.6f, backSpeed = 0.7f;
    float repickMin = 0.3f, repickVar = 0.4f, approachRepick = 0.25f; // s to the next pick
    float feintBreak = 0.55f;                                       // share of the wind-up a feint breaks at
    float effLow = 0.3f, effBack = 2.5f, effAttack = 0.5f, effDecay = 20.0f; // (#3280) own-hit efficacy under effLow: back-off x effBack and attacks x effAttack at efficacy 0 (linear in between); efficacy recovers to 1 with time constant effDecay s
};
// (#3248) What cunning species do with what they see (keys cn_<field lowercase>). Each value is the weight multiplier at cunning=1; 1 = no effect.
struct CunningTune {
    float recoverAttack = 2.0f;   // light and heavy x while the target is in its recovery
    float windBack = 2.5f;        // back-off x while the target winds up or hits
    float windAttack = 0.5f;      // light and heavy x while the target winds up or hits
    float guardFeint = 2.0f, guardCircle = 1.5f, guardLight = 0.6f, guardHeavy = 1.3f; // target's guard up
    float windedAttack = 1.6f;    // light and heavy x while the target is winded
    float outreachBack = 2.0f, outreachCircle = 1.5f; // inside the target weapon's reach but outside its own
    float hurtBelow = 0.4f, hurtBack = 2.0f, hurtAttack = 0.7f; // own health01 below hurtBelow: back-off x, light and heavy x
    float allyAttack = 1.2f;      // light and heavy x per ally near (at most 2)
    // (#3283) Counter-play per player weapon class: each value is the multiplier at cunning 1 (1 = no effect); see Weapon_Shifts in creatures.cpp. Keys cn_<field lowercase>.
    float spearCircle = 1.8f, spearClose = 1.6f;                 // spear: circle x while inside its reach; approach x to close in
    float knifeBack = 1.8f, knifeLight = 1.4f, knifeEdge = 0.6f; // knife: back-off x closer than knifeEdge * own reach; light x between that and own reach
    float twoHandFeint = 1.8f, twoHandPunish = 1.6f;             // two-handed: feint x while its swing is idle; light and heavy x in its recovery
    float shieldCircle = 1.6f, shieldHeavy = 1.5f;               // a shield: circle x and heavy x
    // (#3284) The target draws or aims a ranged weapon: approach x (close in), circle x (sidestep the line), back-off x (below 1: do not give it range). GUESS.
    float aimClose = 2.0f, aimCircle = 1.6f, aimBack = 0.5f;
};
// (#3248) What a target shows (visible state, already behind the reaction delay) and what the creature knows of itself.
struct Senses {
    bool known = false;        // the target fields below are filled
    uint8_t phase = 0;         // the target's melee phase: 0 idle, 1 wind-up, 2 hit, 3 recovery
    bool heavy = false;        // the swing is a heavy
    bool guardUp = false;      // blocking or parrying
    bool winded = false;
    uint8_t weaponClass = 0;   // WeaponClass value
    float weaponReach = 0.0f, weaponArcDeg = 0.0f;
    float health01 = 1.0f;     // its own health (Brain_Moves copies BrainInput::health01)
    int alliesNear = 0;
    bool shield = false;       // (#3283) it holds a shield
    bool aiming = false;       // (#3284) it is drawing or aiming a ranged weapon (bow, sling, throw)
};
// A short history of the target's Senses, so a creature sees them `delay` s late (Senses_Delayed, implemented later).
struct SenseHistory {
    struct Entry { double t = 0.0; Senses s; };
    Entry e[32];
    int count = 0, next = 0;   // ring: the newest is e[(next + 31) % 32]
};
Senses Senses_Delayed(SenseHistory& h, const Senses& cur, double now, float delay);
// (#3290) One SenseHistory per target (keyed by session id), so one player's delayed samples never reach another's creature.
// A slot untouched for 30 s of `now` is dropped (the session left).
struct SenseBook {
    struct Slot { SenseHistory hist; double touched = 0.0; };
    std::map<uint32_t, Slot> slots;
    SenseHistory& For(uint32_t session, double now); // creates the slot, marks it touched, drops OTHER slots with touched < now - 30
    int Size() const { return (int)slots.size(); }
};
// (#3290) A creature builds Senses only for the local player within this range (animals.cpp); the gym (spar.cpp) uses the same rule.
constexpr float kSenseRange = 6.0f;

// (#3249) Per-individual knobs, each 0..1, 0.5 = neutral (no effect). m = Knob_M(k) in [-1,1].
struct Knobs { float aggression = 0.5f, caution = 0.5f, patience = 0.5f, cunning = 0.5f; };
inline float Knob_M(float k) { return 2.0f * (k - 0.5f); }               // exactly 0 at 0.5
inline float Knob_Mul(float k, float strength) { return k == 0.5f ? 1.0f : exp2f(Knob_M(k) * strength); } // exactly 1 at 0.5
// One named personality of a species: knobs, its share of the species, and its tell (resolved, not drawn yet: art and audio wire it).
struct Personality { std::string name = "default"; float share = 1.0f; Knobs k; std::string tellStance, tellSound; };
enum class Mind : uint8_t { Beast, Instinct, Cunning1, Cunning2, Intelligent }; // (#3280) what a creature may sense and remember
struct MindDiffTune { float cunningCap = 1.0f, habitCap = 1.5f, habitEvidence = 4.0f, habitTau = 20.0f, aimSigma = 3.5f; int tokenDelta = 0, tokenBigBonus = 0, tokenBigAt = 4; };
struct CreatureSpec {
    std::string id, faction;
    std::string rowLine; // (#3265) the row text this was parsed from (re-resolved when the difficulty changes)
    int factionIdx = -1;
    // Senses: sight reach in full light (m), times darkSight..1 with the light at what it looks at; hearing reach (m) for a
    // noise of loudness 1.
    float sight = 25.0f, darkSight = 0.35f, hearing = 15.0f;
    LightPref light = LightPref::None;
    // Behaviour.
    Aggro aggro = Aggro::Passive;
    float aggroRange = 12.0f;  // m: a hostile target this near (and seen) is chased
    float chaseRange = 30.0f;  // m: further than this it gives up
    float angryTime = 20.0f;   // s a hit keeps a defensive or territorial creature after its attacker
    float retreatAt = 0.0f;    // health share under which it retreats (0: never)
    float threat = 1.0f;       // how dangerous it looks to others (fear and target choice)
    bool sleepsByDay = false;  // a night creature: rests in daylight
    bool fireScares = false;   // keeps 14 m from fires
    bool fireSafe = true;      // (#1225) a player by a fire within 10 m, or carrying a light, is safe from it (beasts); torch-bearing
                               // humanoids (scavengers: firesafe=0) attack them anyway
    // (#1224) Movement: clings to cave ceilings while it waits and drops on what passes under (the drop: damage x dropScale, a
    // heavy hit); runs in bursts (full speed for burstOn s, then a third of it for burstOff s).
    bool ceiling = false;
    float dropScale = 1.5f, dropRange = 3.0f;
    bool burst = false;
    float burstOn = 1.2f, burstOff = 0.8f;
    // (#1225) Groups and roles: spawns in groups of up to `group`; with thrower=1 the first of a group keeps its distance and
    // throws (a rock or spear on a ballistic arc: throwDamage, from throwMin to throwRange m, a throwWindUp telegraph, then
    // throwCooldown); thief=1 takes dropped piles within 12 m and runs with them; torch=1 carries a lit torch (a light).
    int group = 1;
    bool thrower = false, thief = false, torch = false;
    float throwDamage = 6.0f, throwMin = 5.0f, throwRange = 14.0f, throwWindUp = 0.6f, throwCooldown = 2.8f;
    // (#3252) squad=1: roles (thrower / front / flanker) and attack tokens for a group. Off (0) for every species unless its row says so.
    bool squad = false;
    bool memory = false; // (#3268) remembers its target's last known place and searches there
    int squadTokens = 2;                       // at most this many group members in an attack (wind-up or recovery) at once
    float squadFlankCircle = 3.0f, squadFlankAttack = 0.4f; // a flanker: circle weight x, attack weights (light, heavy, feint) x
    float squadBackMargin = 2.0f;              // the thrower backs off under throwMin + this
    // (#1228) ranged=1: every one of its kind shoots (not just a group's thrower) - darts (dart=1: pierce, fast and flat) at
    // dartSpeed m/s; immune=bleed,poison: those effects never take.
    bool ranged = false, dart = false, immuneBleed = false, immunePoison = false;
    float dartSpeed = 28.0f;
    std::string launcher; // (#3291) ranged=<id>: the launcher row (ranged_weapons.txt) that filled the throw/dart fields; "" none
    // (#1226) split=1: a slashing or piercing hit that leaves it with more than 6 health splits it in two (blunt and fire's burn
    // don't), up to two generations; corrode=N: its touch wears a held tool by N strokes (and a tool that hits it by a third of
    // that); wet=1: it spawns only where the cave is wet (by the water and sumps).
    bool split = false, wet = false;
    int corrode = 0;
    // Its attack (the combat steps' timing: telegraphed wind-up, the strike, a cooldown).
    float damage = 8.0f, reach = 1.0f, windUp = 0.5f, cooldown = 1.2f, knockback = 6.0f, poise = 0.0f;
    bool parryResist = false; // (#3686) bosses/heavies resist a parry's stagger: the parry wears their poise instead (damage.h Poise_Parry); creatures.txt parry_resist=1
    // (#3250) A horn charge: from chargemin to charge m from its target it winds up chargewind s, then rushes at chargespeed m/s
    // in a straight line; one every chargecooldown s. charge=0: none. The hit is its damage, with 1.5 x the knockback.
    float charge = 0.0f, chargeMin = 4.5f, chargeWindUp = 0.9f, chargeSpeed = 11.0f, chargeCooldown = 6.0f;
    // (#3250) a pounce: from pouncemin to pounce m it crouches pouncewind s, then leaps at pouncespeed m/s in a straight
    // line; one every pouncecooldown s. pounce=0: none. Same damage, 1.5 x knockback.
    float pounce = 0.0f, pounceMin = 3.5f, pounceWindUp = 0.8f, pounceSpeed = 12.0f, pounceCooldown = 6.0f;
    // (#3092) Scavenger moves: picker weights (0 = never; all four of circle/back/heavy/feint at 0 = the old attack code),
    float mvLight = 1.0f, mvCircle = 0.0f, mvBack = 0.0f, mvHeavy = 0.0f, mvFeint = 0.0f;
    float cunning = 0.0f; MoveTune mt; CunningTune cn; // (#3248) cunning 0..1: 0 is a beast (ignores the target's guard and weapon)
    Mind mind = Mind::Cunning2; bool mindSet = false; // (#3280) the struct default is Cunning2 so specs built by hand keep today's behaviour; Creatures_ParseLine sets it: the mind= key, else Cunning2 when cunning>0 and Beast otherwise
    MindDiffTune md; bool mdCunningOverride = false, mdTokensOverride = false; // (#3294) the resolved table row for the world difficulty; true when this row has a cunning@ / squadtokens@ exception for it (the exception wins over the table)
    std::vector<Personality> personalities; // (#3249) empty = one implicit "default" at neutral knobs
    float heavyWind = 1.8f, heavyDamage = 1.7f, feintGap = 0.7f; // heavy: wind-up and damage multipliers; feintGap: min s after a feint before a real wind-up
    DamageType type = DamageType::Blunt;
    bool bite = false;         // a bite (poisons through Status_FromHit)
    Resistances resist;
    // Spawning.
    Habitat habitat = Habitat::Surface;
    float depthMin = 0.0f, depthMax = 1e9f; // m under the surface (caves)
    float darkMax = 1.0f;      // spawns only where the light is at most this (0..1)
    int capPerChunk = 2;       // alive at once per 64 m chunk
    float respawn = 600.0f;    // s for a chunk to refill one, after it was cleared
    bool nests = false;        // larger caves hold a nest: destroyed, the chunk stops respawning
    bool elite = true;     // (#3355) elite=0 opts a species out of the elite roll (default: a non-passive species may spawn as an elite)
    uint32_t regions = 0;      // (#1740, #1465) region=karst,flooded: a bit per UndergroundRegion it spawns in; 0 any region
    std::vector<std::pair<std::string, int>> loot; // extra drops on top of animals.txt's
    // (#1227) A front shield: shield= of a non-blunt hit from in front (within shieldArc degrees of its facing) is stopped; blunt
    // and hits from the side or back land whole. wake=light: it sleeps until a light comes within wakeRange m (or it is hit),
    // then stays awake a minute after the last. rare=item:n:chance,...: drops that come only sometimes.
    float frontShield = 0.0f, shieldArcDeg = 60.0f;
    bool wakeByLight = false;
    float wakeRange = 10.0f;
    // essence=aspect:n:chance,... (#2405) is a rare drop of essence_<aspect> that falls only in a world with magic on (the
    // essence items exist without it, and would be dead weight).
    struct Rare { std::string item; int n; float chance; bool magicOnly = false; };
    std::vector<Rare> rare;
    // Sound names per event (sound_idle= ... sound_death=; empty: none). The audio side (#1246) maps names to sounds; this
    // framework only names them and raises Creature_Event.
    std::string sounds[5];
    // (#1635) What the player reads: the wind-up ("raises its pick": "The Lost miner raises its pick!", also the caption of
    // its telegraph sound) and the hit ("swings its pick into you"). say_windup= / say_hit= with '_' for spaces; empty: the
    // generic lines.
    std::string sayWindup, sayHit;
};

// (#3092) A species with a move picker: false means the brain runs the old attack code alone.
inline bool Creature_HasMoves(const CreatureSpec& c) { return c.mvCircle > 0.0f || c.mvBack > 0.0f || c.mvHeavy > 0.0f || c.mvFeint > 0.0f; }

// "id | faction | key=value ..." (see creatures.txt). False with a reason on an unknown key or a bad value.
// difficulty -1: key@peaceful|normal|hard|easy= tokens are checked but not applied; 0/1/2/3: those for that difficulty are applied after all plain tokens
bool Creatures_ParseLine(const std::string& line, CreatureSpec& out, std::string* error = nullptr, int difficulty = -1);
const CreatureSpec* Creature_Spec(const std::string& speciesId); // resources/data/creatures.txt; nullptr: a plain animal
bool Creature_CanBeElite(const CreatureSpec* cs); // (#3355) a creatures.txt species that is not Passive, not a nest species and not opted out (elite=0); nullptr: false
const std::vector<CreatureSpec>& Creature_All();
bool Creatures_TestAdd(const std::string& line, std::string* error = nullptr); // tests: add or replace a row
bool Creatures_On(); // RAYLIBGAME_CREATURES=0: the old hostile/night animal code (A/B)

// (#3265) Difficulty index = worldDifficulty: 0 peaceful, 1 normal, 2 hard, 3 easy (#3278).
constexpr int kDifficulties = 4;
int Difficulty_Index(const std::string& name);       // 0..3 for exactly the lowercase names peaceful, normal, hard, easy, else -1
struct DifficultyTune { float react = 0.18f; float sight = 1.0f, hearing = 1.0f, cooldown = 1.0f; }; // react: s a creature sees its target's melee phase late; the others multiply every creature row
struct DifficultyTable { DifficultyTune t[kDifficulties]; DifficultyTable() { t[0].react = 0.25f; t[1].react = 0.18f; t[2].react = 0.12f; t[3].react = 0.30f; } };
bool Difficulty_ParseTable(const std::string& text, DifficultyTable& out, std::string* error = nullptr);
const DifficultyTable& Difficulty_Table();           // resources/data/difficulty.txt, loaded once (missing file or a bad line: the defaults)
const DifficultyTune& Difficulty_Tune(int d);        // d clamped to 0..3
float Difficulty_ReactDelay(int d);                  // Difficulty_Tune(d).react
void Difficulty_Apply(CreatureSpec& c, int d);       // c.sight, c.hearing, c.cooldown *= the multipliers of d

// (#3294) Per-difficulty tuning of the mind features (mind_difficulty.txt): the same shape as difficulty.txt.
struct MindDiffTable { MindDiffTune t[kDifficulties]; MindDiffTable(); }; // defaults = the four rows above
bool MindDiff_ParseTable(const std::string& text, MindDiffTable& out, std::string* error = nullptr);
const MindDiffTable& MindDiff_Table(); // resources/data/mind_difficulty.txt, loaded once; missing file or a bad line: the defaults
const MindDiffTune& MindDiff_Tune(int d); // d clamped to 0..3
void MindDiff_Apply(CreatureSpec& c, int d); // c.md = MindDiff_Tune(d)
bool Creature_ResolveFor(const std::string& id, int d, CreatureSpec& out); // the row of Creature_Spec(id) re-parsed from its rowLine for difficulty d, Difficulty_Apply and MindDiff_Apply done; false if there is no such row
int Squad_Tokens(const CreatureSpec& c, int members); // mdTokensOverride ? c.squadTokens : max(1, c.squadTokens + md.tokenDelta + (members >= md.tokenBigAt ? md.tokenBigBonus : 0))
float Mind_EffCunningCap(const CreatureSpec& c); // Mind_CunningCap(c.mind) * (mdCunningOverride ? 1 : md.cunningCap)
struct MindDiffMeasure { float aimSigmaDeg = 0, cunningCap = 0, habitUp = 0, habitEvidence = 0, habitTau = 0; int tokens = 0; };
bool MindDiff_Measure(const std::string& species, int d, int members, MindDiffMeasure& out); // the row resolved for d, measured: false if there is no such row

// Events for sound and effects (#1246 plugs in as data): idle now and then, alert (a noise or a sighting), the attack's
// telegraph (its wind-up), hurt, death. The hook gets the species, the event, where, and the row's sound name for it.
enum class CreatureEvent : uint8_t { Idle, Alert, Telegraph, Hurt, Death };
const char* CreatureEvent_Name(CreatureEvent e);
inline std::function<void(const std::string& species, CreatureEvent e, uint64_t body, Vector3 local, const std::string& sound)> gCreatureEvent;
void Creature_Event(const CreatureSpec& c, CreatureEvent e, uint64_t body, Vector3 local); // calls the hook (counts for tests)
int Creature_EventCount(CreatureEvent e);

// ---- Senses ----
// Light (0..1) at what is looked at: the sky's light there, or a carried light. Seen within sight x (darkSight..1).
float Sense_SightRange(const CreatureSpec& c, float lightAtTarget);
bool Sense_Sees(const CreatureSpec& c, float dist, float lightAtTarget, bool lineOfSight);
bool Sense_Hears(const CreatureSpec& c, float dist, float loudness);

// Noise events (body-local, kept 1.5 s): footsteps and sprinting, digging, combat, falls. Loudness 1 ~ a sprint; 2 a hit.
struct NoiseEvent { uint64_t body = 0; Vector3 pos{}; float loudness = 1.0f; double at = 0.0; uint64_t source = 0; mutable bool counted = false; }; // counted: by the menace director (#3690)
constexpr uint64_t kPlayerSource = 1ull << 63; // (#1224) a noise source (or percept id) that is a player (| its session)
namespace NoiseTune { constexpr double kKeep = 1.5; constexpr float kWalk = 0.4f, kSprint = 1.0f, kDig = 1.2f, kHit = 2.0f; }
void Noise_Emit(uint64_t body, Vector3 local, float loudness, double now, uint64_t source = 0);
const std::vector<NoiseEvent>& Noise_Recent(double now); // drops the old ones
void Noise_Clear();

// ---- The brain ----
enum class Mood : uint8_t { Idle, Wander, Alert, Chase, Attack, Retreat, Flee, Sleep, Warn, Withdraw }; // (#3690) Warn: agitated, not yet attacking; Withdraw: going home at the menace cap
const char* Mood_Name(Mood m);

// One thing it perceives (another creature or a player), as animals.cpp found it.
struct Percept {
    uint64_t id = 0;           // a creature's net id, or a player's (any stable id)
    Vector3 pos{};             // body-local
    float dist = 1e9f;
    int faction = -1;
    float threat = 1.0f;
    bool seen = false;         // within sight (light, line of sight)
    bool heard = false;        // (#1224) it made a noise this one heard lately (a blind hunter goes by this alone)
    bool safe = false;         // a player by a fire it fears: untouchable
    bool vulnerable = true;    // a player inside a cockpit is not
};

enum class SquadRole : uint8_t { None, Thrower, Front, Flanker };
const char* Squad_RoleName(SquadRole r); // "none","thrower","front","flanker"
struct SquadMate { uint64_t id = 0; bool thrower = false; bool alive = true; };
// Roles for a group (n mates incl. the caller). out[i] belongs to mates[i]. Dead -> None; the alive mate with thrower=true -> Thrower (only the first such); the other alive mates sorted by id ascending get Front, Flanker, Flanker... (one Front: the lowest id). Deterministic from the ids alone.
void Squad_Assign(const SquadMate* mates, int n, SquadRole* out);
enum class ThrowerAct : uint8_t { Retreat, Throw, Close };
// What a thrower does at distance dist from its target: Retreat when dist < throwMin (+ squadBackMargin when c.squad), Throw up to throwRange, else Close.
ThrowerAct Squad_ThrowerAct(const CreatureSpec& c, float dist);
inline bool Squad_TokenFree(int tokens, int busyOthers) { return busyOthers < tokens; }

struct BrainInput {
    double now = 0.0;
    float health01 = 1.0f;
    bool daylight = true;
    bool peaceful = false;     // no hostility at all (decided: peaceful has no hostile creatures)
    bool nearFire = false;     // a fire within 14 m (fireScares: it backs off)
    Vector3 fire{};
    Vector3 self{};
    std::vector<Percept> others;
    bool hurt = false; uint64_t hurtBy = 0; Vector3 hurtFrom{}; // hit this step, and by whom
    bool heardNoise = false; Vector3 noiseAt{};
    bool lightNear = false;    // (#1227) a light within its wake range (a carried one, a lamp, a fire)
    bool targetSwinging = false; // the player's melee swing runs within 6 m
    Senses sense; // (#3248)
    SquadRole role = SquadRole::None; // (#3252) from Squad_Assign; used only when the species has squad=1
    bool attackDenied = false;        // (#3252) no attack token free: it may not start an attack (used only when squad=1)
    bool cave = false;                // (#3690) under the menace director: it warns a player before it attacks
    bool withdraw = false;            // (#3690) the menace cap is reached: go to `home`
    Vector3 home{};
};

// (#3091) The motor action machine: owns every timer of an attack (wind-up start, wind-up length, strike, cooldown). The brain only asks.
// Phases: Ready (no wind-up, cooldown over), WindUp, Cooldown (since the last strike). The strike is instantaneous today (no hit window or recovery yet).
enum class MotorPhase { Ready, WindUp, Cooldown };
struct MotorState {
    double windUpAt = -1.0;    // an attack winding up since (-1 none)
    double lastStrike = -1e9;  // when the last strike landed (or a drop started), for the cooldown
};
inline bool Motor_Winding(const MotorState& m) { return m.windUpAt >= 0.0; }
inline MotorPhase Motor_Phase(const MotorState& m, double now, float cooldown) {
    if (m.windUpAt >= 0.0) return MotorPhase::WindUp;
    return now - m.lastStrike > cooldown ? MotorPhase::Ready : MotorPhase::Cooldown;
}
inline void Motor_Cancel(MotorState& m) { m.windUpAt = -1.0; }  // a wind-up broken off never lands later
// Ask for an attack: starts the wind-up when none runs and the cooldown is over. True when the wind-up started now.
inline bool Motor_RequestAttack(MotorState& m, double now, float cooldown) {
    if (m.windUpAt < 0.0 && now - m.lastStrike > cooldown) { m.windUpAt = now; return true; }
    return false;
}
// Advance the wind-up: true when it has run `windUp` seconds, the strike lands now (the wind-up ends, the cooldown starts).
inline bool Motor_Tick(MotorState& m, double now, float windUp) {
    if (m.windUpAt >= 0.0 && now - m.windUpAt >= windUp) { m.windUpAt = -1.0; m.lastStrike = now; return true; }
    return false;
}
// The cooldown starts now without a strike (the lurker's drop).
inline void Motor_StartCooldown(MotorState& m, double now) { m.lastStrike = now; }
// (#3252) A member holds an attack token from the wind-up through the end of its cooldown.
inline bool Squad_Busy(const MotorState& m, double now, float cooldown) { return Motor_Phase(m, now, cooldown) != MotorPhase::Ready; }

struct FightMemory {            // (#3092) what it learned of the player in this fight; decays, reset when the fight ends
    float swings = 0.0f;        // the player's recent melee swings (+1 each, decays with a 6 s time constant)
    float avoided = 0.0f;       // 0..1: share of its recent strikes the player dodged or parried
    bool swingOn = false;       // a swing was in progress last step (a rising edge counts)
    double lastSwing = -1e9;    // sim time of the last swing start
    float efficacy = 1.0f;     // (#3280) 0..1: share of its own hits' raw damage that got through (EMA); 1 = unknown or full
    float defN = 0.0f;        // (#3281) its own strikes the player answered, recently (+1 each, time decay tau 20 s): confidence
    float blockS = 0.0f, parryS = 0.0f, dodgeS = 0.0f; // 0..1 shares of those strikes the player blocked / parried / dodged (EMA 0.7/0.3 per strike). The side of a dodge is not known: no left/right.
    float atkN = 0.0f;        // the player's swings seen recently (+1 each, tau 20 s)
    float heavyS = 0.0f;      // 0..1 share of those swings that were heavy (EMA 0.7/0.3)
    float rangeEma = 0.0f;    // m: EMA 0.7/0.3 of the distance at the start of the player's swings (first swing sets it)
    float afterBlockS = 0.0f; // 0..1 share of the player's blocks followed by a swing within 1.2 s (EMA 0.7/0.3)
    float blkN = 0.0f;        // blocks watched recently (+1 each, tau 20 s)
    float blockWatch = 0.0f;  // s left in which a swing counts as 'after the block just made' (0: none)
    bool seenSwing = false;   // a swing was visible in Senses last step (rising edge counts)
};
enum class StrikeResult { Hit, Dodged, Parried, Blocked };
inline uint32_t& Move_RngStep(uint32_t& s) { s = s * 1664525u + 1013904223u; return s; }
inline float Move_Rand01(uint32_t& s) { return (float)(Move_RngStep(s) >> 8) * (1.0f / 16777216.0f); }
// (#3267) Why a pick went the way it did. Observation only: no weight or roll reads it. No allocation (fixed array, string literals).
struct PickStep { const char* tag; const char* why; uint8_t move; float f; }; // factor f applied to the weight of MoveKind `move`
struct PickTrace {
    PickStep st[48]; int n = 0;
    void add(const char* tag, const char* why, MoveKind m, float f) { if (n < 48 && f != 1.0f) st[n++] = { tag, why, (uint8_t)m, f }; }
};
// Weights per MoveKind (index = (int)MoveKind). dist = distance to the target; attackOk = motor ready and any feint gap over.
// sn = what the target shows and what it knows of itself (null, or cunning 0: no effect on the weights).
// kn = the individual's personality (null, or all 0.5: no effect on the weights). With m = Knob_M(knob):
//   aggression: Light, Heavy, Feint x 2^m; Circle, BackOff x 2^(-0.5m).
//   caution: BackOff x 2^(1.5m); Circle x 2^(0.5m); the back-off range gate mt.backRange x (1 + 0.5m);
//            retreat health retreatAt + 0.15m (clamped 0.05..0.9, only when retreatAt > 0).
//   patience: mt.calmAfter x 2^m; circleLen, circleVar, backLen, backVar, repickMin, repickVar, approachRepick x 2^m.
//   cunning: effective cunning = clamp(spec cunning + m, 0, 1).
// tr = null (no reason built) or where to remember each factor, for Move_Reason only; it never feeds the weights.
void Move_Weights(const CreatureSpec& c, const FightMemory& m, float dist, bool attackOk, double now, float out[(int)MoveKind::Count], const Senses* sn = nullptr, const Knobs* kn = nullptr, PickTrace* tr = nullptr);
// Roulette over w with u01 in [0,1); MoveKind::Approach when all weights are 0.
MoveKind Move_Pick(const float w[(int)MoveKind::Count], float u01);
// "heavy w=1.2 [light 0.9 circle 0.7] tip=cn_recoverattack x2 (target recovering)": the chosen move and its weight w[chosen], up to 2 other
// moves with the highest weight above 0 (descending), then the tip. tip = the PickStep with the largest score: for a step on the chosen move
// with f>1 score = ln(f); for a step on another move with f<1 score = -ln(max(f,1e-6)); other steps score 0; first wins a tie; no score > 0
// prints "tip=none". Format: snprintf "%s w=%.2g [%s %.2g %s %.2g] tip=%s x%.2g (%s)" (the bracket lists only moves that exist; empty
// bracket "[]" when none). Writes at most cap bytes, always terminated; returns the length.
int Move_Reason(char* buf, int cap, const float w[(int)MoveKind::Count], MoveKind chosen, const PickTrace& tr);
bool Move_FromName(const char* name, MoveKind& out); // inverse of Move_Name (exact names)
bool Creatures_Reasons();            // true when pick reasons are built (RAYLIBGAME_CREATURE_LOG set, or Creatures_SetReasons(true))
void Creatures_SetReasons(bool on);
void Move_SquadAdjust(const CreatureSpec& c, SquadRole role, bool denied, float dist, float w[(int)MoveKind::Count], PickTrace* tr = nullptr); // (#3252) roles and tokens on the weights
int Creatures_ForceMove(const std::string& species); // RAYLIBGAME_FORCE_MOVE=<species>:<move> or =<move> (every species): the MoveKind, else -1

void Move_NoteStrike(FightMemory& m, StrikeResult r); // avoided = avoided*0.6 + 0.4*(Dodged or Parried ? 1 : 0)

const char* Mind_Name(Mind m);                    // "beast","instinct","cunning1","cunning2","intelligent"
bool Mind_FromName(const std::string& s, Mind& out); // exact names; false otherwise
float Mind_CunningCap(Mind m);                    // 0, 0, 0.6, 1, 1 (the personality knob moves cunning only inside it)
// (#3252 finding 10) Squads (roles, tokens, thrower back-off) apply only to minds with cunning above 0 (cunning1 and up); beasts and instinct minds act as before with no role. GUESS: the tier the plan names is not written down; cunning1 is the lowest.
inline bool Squad_On(const CreatureSpec& c) { return c.squad && Mind_CunningCap(c.mind) > 0.0f; }
Senses Mind_Senses(Mind m, const Senses& s);      // Beast, Instinct: Senses{}; Cunning1: s with weaponClass=0 and weaponArcDeg=0; Cunning2, Intelligent: s
FightMemory Mind_Memory(Mind m, const FightMemory& mem); // Beast: FightMemory{} (zeroed); others: mem
void Move_NoteHit(FightMemory& m, float dealt, float raw); // raw <= 0: no change; else efficacy = efficacy*0.6 + 0.4*clamp(dealt/raw,0,1)
// (#3290) One bite's outcome into the creature's memory: Move_NoteStrike(Parried, Dodged, Blocked, else Hit, in that priority), then Move_NoteHit(dealt, raw) unless parried or dodged. The local and the remote player path both call it.
void Move_NoteBite(FightMemory& m, bool parried, bool dodged, bool blocked, float dealt, float raw);
void Move_NoteSwing(FightMemory& m, bool heavy, float dist); // (#3281) a player swing seen: atkN += 1; heavyS = heavyS*0.7 + 0.3*(heavy?1:0); rangeEma = (atkN before the add < 0.5 ? dist : rangeEma*0.7 + 0.3*dist); if blockWatch > 0: afterBlockS = afterBlockS*0.7 + 0.3, blockWatch = 0
void Habit_Decay(FightMemory& m, float dt, float tau = 20.0f); // (#3281) defN, atkN, blkN *= expf(-dt/tau); if blockWatch > 0: blockWatch -= dt; when it reaches <= 0: blockWatch = 0 and afterBlockS *= 0.7 (no swing came)
bool Creatures_WeaponRules();                     // (#3283) per-weapon-class counter-play on: unless RAYLIBGAME_WEAPONRULES is 0, false or off (read once); Creatures_SetWeaponRules overrides it (gym A/B, tests)
void Creatures_SetWeaponRules(bool on);
bool Creatures_Habits(); // (#3281) true unless env RAYLIBGAME_HABITS is set to 0, false or off; read once, cached
void Creatures_SetHabits(bool on); // overrides it (the gym A/B flag)

// (#3268) One slot: where the last target was last seen/heard. Pack sharing is a later slice.
struct TargetMemory {
    uint64_t id = 0;           // percept id the memory is about (0 = none)
    Vector3 lastSeen{};        // where it last saw that target
    double lastSeenAt = -1.0;  // sim time (BrainInput::now) of that sighting
    double lastHeardAt = -1.0; // sim time of the last time it heard that target
    bool has = false;
};

constexpr uint32_t kBrainRngDefault = 0x9E3779B9u;
struct BrainState {
    Mood mood = Mood::Idle;
    float timer = 0.0f;        // s left in idle / wander / alert / retreat / flee
    uint64_t target = 0;       // the one chased or attacked
    double angryUntil = -1.0;  // defensive / territorial: after a hit
    uint64_t angryAt = 0;
    MotorState motor;          // (#3091) attack timers
    MoveKind move = MoveKind::Approach; double moveEnd = 0.0, gapUntil = -1e9, nextPick = 0.0; bool heavy = false; int strafe = 1; uint32_t rng = kBrainRngDefault; FightMemory mem; TargetMemory tmem;
    Vector3 goal{};            // alert: where the noise was; flee / retreat: what it runs from
    double awakeUntil = -1.0;  // (#1227) a light sleeper: awake until (a minute after the last light near, or a hit)
    double warnUntil = -1.0;   // (#3690) the warning runs until then (-1 none)
    uint64_t warnedIds[4] = {}; int warnedN = 0; // (#3690) the players warned (or who hit it); once full nobody else is; forgotten after WarnTune::kForget without a target
    double targetAt = -1e9;    // (#3690) when it last had a target
    double corneredUntil = -1.0; // (#3690) hit while withdrawing: it fights until then
    Knobs knobs; bool personaSet = false; // (#3249) from the creature's id, never saved
    int8_t forceMove = -1; char reason[160] = {}; // (#3267) forceMove: a MoveKind the picker is made to choose (-1 none; debug, never saved); reason: why the last pick went so (empty unless Creatures_Reasons())
};

inline void Brain_SeedFromId(BrainState& s, uint64_t id) { if (s.rng == kBrainRngDefault) s.rng = (uint32_t)(id * 2654435761ull) | 1u; }

int Personality_Index(const CreatureSpec& c, uint64_t id);               // 0 when it has 0 or 1 presets
const Personality& Creature_Personality(const CreatureSpec& c, uint64_t id); // the preset id picks (a static neutral "default" when none)
const Personality& Creature_Personality(const std::string& species, uint64_t id); // by species id; neutral default if unknown
const Personality* Personality_Find(const CreatureSpec& c, const std::string& name); // null when no such preset
void Brain_SeedPersonality(BrainState& s, const CreatureSpec& c, uint64_t id);       // sets s.knobs once (s.personaSet)

struct BrainOut {
    Mood mood = Mood::Idle;
    bool move = false;         // toward goal (chase, alert) or away from it (flee, retreat)
    bool away = false;
    Vector3 goal{};
    float speed = 0.0f;        // 0..1 of its run (walk ~0.3)
    bool windUpStarted = false;// the telegraph (a sound, a toast)
    bool warnStarted = false;  // (#3690) the warning begins (a sound, a caption)
    bool strike = false;       // the attack lands now (if the target is still in reach + 0.4 m)
    uint64_t target = 0;
    MoveKind moveKind = MoveKind::Approach; bool picked = false, heavy = false, feint = false; int strafe = 0; float windUp = 0.0f; // moveKind: the circle/back-off running, or the attack that just started; picked: a pick this step; feint: a feint broke off this step; strafe -1/0/1
};

BrainOut Brain_Step(BrainState& s, const CreatureSpec& c, const BrainInput& in, float dt);
namespace WarnTune { // (#3690) all GUESS
    constexpr double kWarnFor = 2.0;   // s it stands and warns before the first attack
    constexpr float kRange = 8.0f;     // m: it warns once the player is this near
    constexpr double kForget = 10.0;   // s without a target before it warns again
    constexpr double kCornered = 5.0;  // s a hit keeps a withdrawing creature fighting
}

// (#3689) The mind scheduler: a hard per-frame time budget for creature AI, round-robin over the minds, in place of the
// distance tiers of #1650. Overload shows as reaction delay (a mind decides less often), never as a longer frame.
// GUESS numbers, #3689; the ruling behind them is decisions.md 2026-11-23.
namespace MindSched {
    constexpr double kBudgetMs = 2.0;        // ms of AI time per frame
    constexpr int kMaxActive = 200;          // most minds deciding in one frame
    constexpr int kMaxEngaged = 30;          // most of them engaged (a target, or in combat)
    constexpr double kDefaultMindMs = 0.05;  // ms one mind is assumed to cost before anything is measured
    constexpr double kIdleShare = 0.2;       // (#5278) GUESS: share of the turns kept for non-engaged minds while any are engaged; one in five, coprime with the 2 and 4 update distance tiers
}
struct MindPlanIn {
    int count = 0;                            // minds this frame
    const uint8_t* engaged = nullptr;         // count flags, 0/1: engaged[k] is mind k
    int cursor = 0;                           // round-robin start of the non-engaged, 0 <= cursor < count
    int engagedCursor = 0;                    // (#5278) the engaged's own start, so they split their turns evenly
    double idleCredit = 0.0;                  // (#5278) the fraction of a non-engaged turn saved up so far
    double budgetMs = MindSched::kBudgetMs;   // ms of AI time this frame
    double perMindMs = MindSched::kDefaultMindMs; // the measured mean ms one mind cost last frame
    int maxActive = MindSched::kMaxActive;
    int maxEngaged = MindSched::kMaxEngaged;
};
struct MindPlanOut {
    std::vector<int> order;   // the minds to run this frame, engaged first
    int nextCursor = 0;       // where the next frame's non-engaged start: past the last one run
    int nextEngagedCursor = 0; // (#5278) the same for the engaged
    double nextIdleCredit = 0.0;
};
// Which minds run this frame, in run order: the engaged first, then the rest, each group round-robin from its own cursor;
// while both groups exist, MindSched::kIdleShare of the turns stay with the non-engaged (#5278, saved up across frames);
// at most min(in.maxActive, in.budgetMs / in.perMindMs) minds (never fewer than one, #4746), at most in.maxEngaged engaged.
void Mind_Plan(const MindPlanIn& in, MindPlanOut* out);

// (#1225) A creature's throw: the launch velocity (body-local) from `from` to land on `to`, at `speed` m/s under gravity `g` along
// -up (the flatter of the two arcs). False when out of reach at that speed (vel is then the 45-degree lob toward it).
bool Throw_Aim(Vector3 from, Vector3 to, Vector3 up, float speed, float g, Vector3& vel);
// (#3296) The aim model. Throw_Lead: the point to aim at so a shot at `speed` under gravity g along -up meets a target at `to` moving at targetVel (body-local, per second): two refinements of t = flat distance / flat speed of the Throw_Aim arc, point = to + targetVel * t.
Vector3 Throw_Lead(Vector3 from, Vector3 to, Vector3 targetVel, Vector3 up, float speed, float g);
float Aim_SigmaDeg(int difficulty); // GUESS: 1-sigma aim error: 3 (Easy) 6, 1 (Normal) 3.5, 2 (Hard) 2, anything else (0 Peaceful) 0
void Aim_Error(uint32_t& rng, float sigmaDeg, float& yawRad, float& pitchRad); // two Gaussian draws (Box-Muller from Move_Rand01(rng); u1 clamped to >= 1e-6), each * sigmaDeg in radians
Vector3 Aim_Apply(Vector3 vel, Vector3 up, float yawRad, float pitchRad); // rotate vel: yaw about `up`, then pitch about the horizontal axis cross(up, vel dir) (if vel is within 1e-3 of parallel to up, skip the pitch); length kept
bool Throw_LineClear(Vector3 from, Vector3 to, const std::function<float(Vector3)>& density, float iso); // false when density(p) >= iso at any sample p = from + (to-from)*t, t in [0.04,0.96], one sample per metre (at least 3, at most 48)
bool Throw_AllyInLine(Vector3 from, Vector3 to, const std::vector<Vector3>& allies, float radius); // true when an ally centre is within `radius` of the segment from->to AND its projection parameter along it is in (0, 0.9) (before the target)

// ---- Spawning (#1223) ----
// A place a creature could appear: a cave floor (body-local) with what it is (the segment kind: 0 passage, 1 mouth, 3 chamber,
// 4 slot; its radius), how deep under the surface, the light there (0..1), and whether a cave entrance is near (20 m).
struct SpawnSite { Vector3 floor{}, up{}; int kind = 0; float radius = 0.0f, depth = 0.0f, light = 0.0f; bool nearMouth = false, wet = false;
                   bool openSky = false;    // (#1592) openSky: no rock over the floor within 80 m (the open ground under the sky)
                   uint8_t region = 0; };   // (#1740) the UndergroundRegion (underground.h) at the floor
bool Spawn_Fits(const CreatureSpec& c, const SpawnSite& s);
// (#1740) A site's light (0..1): the brighter of the sky's (0.5 by a cave mouth, 0.6 near the surface or under open sky, else
// 0: a GUESS kept from before the grid) and the light grid's level 1 m over the floor (0-255; the grid holds torches and lamps).
float SpawnSite_Light(bool nearMouth, float depth, bool openSky, int gridLevel);
// One species in one 64 m chunk: what has spawned there. The first visit fills it to the cap; after that one more every
// respawn seconds while below the cap, and none once a nest there was destroyed (species with nests=1; decided).
struct SpawnChunk { double nextAt = 0.0; bool filled = false; bool hasNest = false; bool nestDestroyed = false; uint64_t nest = 0;
    int returned = 0; double returnAt = 0.0; }; // (#1740) creatures that went home (the player left): back one every kReturnEvery
int Spawn_Due(const CreatureSpec& c, SpawnChunk& ch, int alive, double now);
namespace SpawnTune { constexpr float kChunk = 64.0f, kMinFromPlayer = 24.0f, kNestChamber = 5.0f;
    constexpr float kMaxFromPlayer = 64.0f, kDarkFromLight = 12.0f; // (#1740) sites 24-64 m from an underground player, 12 m from any light
    constexpr int kDarkLevel = 16; // (#1739) and the light grid at the site at most this (0-255, 8 a metre: "light <= 1" of 15 on the issue)
    constexpr float kReleaseRange = 96.0f; constexpr double kReturnEvery = 20.0; // (#1740) gone home past 96 m; back one at a time (GUESS 20 s)
    constexpr double kPass = 2.0; }

#endif
