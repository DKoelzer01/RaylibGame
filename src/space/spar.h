#ifndef SPAR_H
#define SPAR_H

// The sparring bot (#3093): a pure opponent for the combat tests - no world, no window, no wall clock (the sim's own time).
// A SparBot is a fighter with the same stamina, winded, shield, parry and dodge rules as the player (combat steps 1-4),
// driven by Spar_Think (a policy: reaction times, dodge/block odds, a swing rate) and hurt through Spar_Receive. The Gym
// types below run the bot against a creature spec from the combat data and report the outcome (later chunks define them).

#include "creatures.h"
#include "defense.h"
#include "melee.h"
#include "damage.h"
#include "armour.h"

#include <raylib.h>
#include <cstdint>
#include <string>
#include <vector>

namespace SparTune {
// Stamina comes from DefenseTune (defense.h, shared with combat.cpp), so the bot spends and wins back the player's
// numbers; only the block cost is a copy of combat.cpp's kBlockCostPerDamage.
constexpr float kBlockCostPerDamage = 1.5f, kBlockHold = 0.6f, kWalk = 4.0f;
}

// What the bot's decisions are made of (all guesses, to tune from play): how long it waits before it answers a telegraph,
// the odds it dodges or blocks rather than one, how far ahead it leads a swing, and how often it swings.
struct SparPolicy {
    float reactMin = 0.15f, reactMax = 0.35f; // s between seeing a wind-up and answering it
    float pDodge = 0.3f, pBlock = 0.5f;       // odds of a dodge, of a block, when it answers
    float leadMin = 0.04f, leadMax = 0.40f;   // s of lead on a swing (a swing started early enough to land)
    float swingPerSec = 2.0f;                 // swings per second it wants when the target is in reach
    // (#3245) Fidelity: it turns at a finite rate (rad/s, GUESS; not at all during a swing's hit window, half while it
    // guards) and only sees a wind-up in front of it (+-visionDeg, GUESS); an answer it has planned is dropped when the
    // wind-up it saw is no longer visible (a feint broken off), so only the plans made before the break are baited.
    // false: the old bot (always faces its attacker, reads every wind-up to the end), kept for A/B (--gym-legacy).
    float turnRate = 4.0f, visionDeg = 110.0f;
    bool faces = true;
    float timingErr = 0.0f;   // s: uniform +-error on when a planned block or dodge is carried out
    float heavyOdds = 0.0f;   // odds a swing is held into a heavy
    float staminaFloor = 0.0f; // stamina (0..100) below which it starts no swing
    float spacing = 0.0f;     // >0: keeps this fraction of the weapon's reach from the target, backing off when nearer
    float counterBoost = 1.0f; // x on swingPerSec for 1 s after its own parry, block or dodge
};

struct SparBot {
    Vector3 pos{};                            // m, a flat arena frame (y = 0): the gym has no world
    float health = 100.0f, stamina = 100.0f;
    double staminaUsedAt = -1e9, windedUntil = -1.0;
    MeleeState melee;
    WeaponSpec weapon = Weapon_Spec(WeaponClass::Sword);
    float baseDamage = 9.0f;
    const ShieldSpec* shield = Shield_Of("wooden_shield");
    Resistances resist;
    bool blocking = false, parryLanded = false;
    double blockStartedAt = -1e9, blockUntil = -1.0, dodgeStart = -1e9, invulnUntil = -1.0;
    Vector3 dodgeDir{};
    int plan = 0;                             // what it decided to do next (0: nothing yet)
    double noticeAt = -1.0, planAt = 0.0, strikeAt = 0.0;
    uint32_t rng = 1u;
    SparPolicy pol;
    int swings = 0, parries = 0, blocks = 0, dodges = 0; // counters (tests)
    // (#3245) The game's player rules: facing (rad, atan2(dx, dz); the shield and the sweep are measured from it), poise
    // from armour (resist.armour) with its stagger, which breaks a wind-up that has no hyper-armour.
    float heading = 0.0f;
    PoiseState poise;
    bool hyper = false, interrupt = false;    // the wind-up now running holds against a stagger; a stagger broke the wind-up (next step)
    int staggers = 0;
    double lastDefAt = -1e9; bool holdHeavy = false; // s of its own parry, block or dodge; this wind-up is held into a heavy
};

// One step's orders, as the player's input would give them.
struct SparInput {
    bool swing = false, raise = false, dodge = false;
    bool heavy = false;
    Vector3 dodgeDir{}, move{};
};

// What the bot perceives this step: where the target is, how far, and whether (and for how long) it is winding up.
struct SparSense {
    Vector3 target{};
    float dist = 1e9f;
    bool windUpStarted = false;               // a wind-up it can see just started (visible state only: never the creature's intent)
    float windUp = 0.0f;                      // how long that kind of wind-up takes to land (known from the species, heavy or light)
    bool windVisible = true;                  // some wind-up in front of it still runs (a feint broken off ends it)
    float bearingErr = 0.0f;                  // rad: bearing to the target minus its heading (0: dead ahead)
    double now = 0.0;
};

bool Spar_Winded(const SparBot& b, double now);
// One step of the bot: stamina, the shield's hold, the dodge, the swing and the movement.
MeleeStep Spar_Apply(SparBot& b, double now, float dt, const SparInput& in);
// A hit on the bot (it always faces its attacker): the dodge's invulnerability, then the parry, then the shield's stop.
// (#3245) facing: the attacker is inside the shield's arc (Spar_Faces); a shield only parries and blocks what it faces.
// poise: the hit's poise damage (<= 0: amount x PoiseTune::kAttackPoisePerDamage, as combat.cpp); heavy: a heavy blow.
// A broken poise staggers the bot (b.staggers, b.interrupt: its wind-up breaks on the next Spar_Apply).
StrikeResult Spar_Receive(SparBot& b, double now, float amount, DamageType type, bool parryable, bool facing = true, float poise = -1.0f, bool heavy = false);
// Is `from` inside the bot's shield arc around its heading (always true for the old bot, pol.faces == false)?
bool Spar_Faces(const SparBot& b, Vector3 from);
// Turn the heading toward `bearing` (atan2(dx, dz)) for one step at pol.turnRate (the old bot snaps to it).
void Spar_Turn(SparBot& b, float bearing, float dt);
SparInput Spar_Think(SparBot& b, double now, float dt, const SparSense& s);
// The policy at a bot difficulty level (gym only): level 1 is p as it is, below 1 the bot is slower to answer and swings
// less. The player-facing rules never use this.
SparPolicy Spar_PolicyAtLevel(const SparPolicy& p, float level);

// ---- The gym (later chunks define these) ----
enum class SparStyle : uint8_t { Spammer, Turtle, Heavy, Dodger, Kiter, Counter, Count }; // Kiter and Counter are held out of training
enum class SparTier : uint8_t { Novice, Mid, Competent, Expert, Count };
enum class SparKit : uint8_t { SwordShield, Spear, TwoHander, Unarmed, Count };
struct SparRosterEntry { SparStyle style = SparStyle::Spammer; SparTier tier = SparTier::Competent; SparKit kit = SparKit::SwordShield; };
// (#3282) A sparring bot's per-fight kit: weapon class, shield, flat armour, a ranged option. ranged: 0 none, 1 sling, 2 bow (rows "sling" and "bow" of resources/data/ranged_weapons.txt).
struct GymKit { WeaponClass weapon = WeaponClass::Sword; bool shield = true; float armour = 0.0f; uint8_t ranged = 0;
    uint8_t armourSet = 0; // (#1220) 1-based index into Armour_Sets(), 0 none
};
// One fight step as a trace row (read-only: the trace never changes the sim's results).
struct GymTraceRow {
    int fight = 0, step = 0;                 // fight number, sim step (60 Hz)
    float bx = 0, bz = 0, bhead = 0, bhp = 0, bstam = 0, bswing = 0; // bot: arena pos (m), heading atan2f(dx,dz) toward the creature, health, stamina, swing progress 0..1
    int bphase = 0, bblock = 0, bdodge = 0, bhit = 0; // bot MeleePhase, blocking, inside the dodge, its sweep hit this step
    float cx = 0, cz = 0, chead = 0, chp = 0, cwind = 0; // creature: pos, heading toward the bot, health, wind-up progress 0..1
    int cmove = 0, cmotor = 0, cheavy = 0, cfeint = 0, cstun = 0; // BrainState.move (MoveKind), MotorPhase, BrainState.heavy, BrainOut.feint, stunned this step
    int strike = -1;                         // creature's strike this step: -1 none, 0..3 StrikeResult, 4 missed
    std::string reason; // (#3267) why the creature's last pick since the previous row went so (empty: no pick)
};

struct GymConfig {
    std::string creature = "cave_scavenger";
    uint32_t seed = 1;
    int fights = 20;
    float maxSeconds = 90.0f, creatureHealth = 0.0f, walk = 0.0f, run = 0.0f, botBaseDamage = 9.0f; // 0: take from species row (animals.txt) at Gym_RunAll
    float botLevel = 1.0f;               // bot difficulty 0..1 (1: the policy as written); only the gym reads it
    int group = 1;                       // (#3245) creatures in the fight: 3 = a Scavenger group (the thrower first, if the species has one)
    float cunning = -1.0f;      // (#3248) >= 0: overrides the species row's cunning (the A/B of the picker's senses); -1 keeps the data
    int squad = -1; int squadTokens = 0; // (#3252) squad: -1 keeps the species row, 0/1 overrides CreatureSpec::squad; squadTokens > 0 overrides squadTokens (the A/B of the roles)
    std::string setSpec; // (#3253) "key=value,..." overrides of the species row, gym only: mv_light mv_circle mv_back mv_heavy mv_feint heavywind heavydamage cooldown windup damage feintgap
    std::string personality; // (#3249) force this preset of the species ("" = pick from the creature id as the game does)
    bool knobsSet = false; Knobs knobs; // (#3249) force these knobs (candidate presets in the search / A-B); wins over personality
    float senseDelay = 0.18f;   // (#3248) s the creatures see the bot's phase and guard late (the game's normal difficulty)
    int difficulty = -1; float threatScale = 1.0f; // (#3265) difficulty 0 easy / 1 normal / 2 hard: Gym_RunAll runs the fight at that world difficulty (rows resolve their @difficulty overrides and the table's multipliers, senseDelay = the table's react, threatScale = the game's creature damage scale); -1 leaves everything as set. threatScale multiplies creature melee and stone damage.
    bool legacy = false;                 // (#3245) the old gym: no poise or stagger, the bot always faces, no sweep arc, a feint is read to the end
    uint8_t rosterTiers = 0; int rosterSet = 0; // (#3246) rosterTiers: bit per SparTier, 0 = no roster; rosterSet 0 training styles, 1 held-out styles, 2 all
    const SparRosterEntry* rosterFixed = nullptr; // (#3246) a report cell: every fight runs this entry (rosterTiers must be non-zero)
    SparPolicy policy;
    std::vector<GymTraceRow>* trace = nullptr; int traceEvery = 1; int fightNo = 0;
    int forceMove = -1; // (#3267) a MoveKind every creature is made to pick (--gym-force-move <name>); -1 none
    int kitMode = 0; const GymKit* kitFixed = nullptr; // (#3282) kitMode 0: no kit (today), 1: a training kit per fight, 2: only the held-out kit, 3: any kit; kitFixed: every fight runs this kit
    bool kitOnRoster = false; bool kitMelee = false; // (#3251) kitOnRoster: with a roster, the kit sets the gear and the roster only the style and tier; kitMelee: the drawn kit's ranged is forced 0 (the gym's bow always hits)
    float styleSwitch = 0.0f; // (#3281) > 0: the bot plays a blocker until this sim time (s), then a dodger; 0 = today's policy
};

struct GymFight {
    int winner = 0;                           // 0: nobody in time, 1: the bot, 2: the creature
    int style = -1, tier = -1, kit = -1; // (#3246) the roster cell it ran against
    double seconds = 0.0;
    int steps = 0;
    int strikes[5] = { 0, 0, 0, 0, 0 };        // per StrikeResult
    int moves[(int)MoveKind::Count] = {};      // the creature's moves, per MoveKind
    int botSwings = 0, botHits = 0;
    float botHealth = 0.0f, creatureHealth = 0.0f, botStaminaMin = 100.0f; // creatureHealth: what is left, over all of them
    // (#3245) Fidelity counters: staggers each side took, creature wind-ups a stagger broke, feints that broke off, those the bot
    // had already answered (a block or dodge begun during the wind-up: baited), real strikes that then landed whole (paid),
    // stones thrown and the ones that hit, creatures left standing.
    int botStaggers = 0, creatureStaggers = 0, windsBroken = 0, feints = 0, feintsBaited = 0, baitPaid = 0, stones = 0, stoneHits = 0, left = 0;
    int peakBusy = 0; // (#3252) most group members in an attack (wind-up through cooldown, a throw's wind-up) at the same step
    bool gymKitOn = false; GymKit gymKit; float efficacy = 1.0f, efficacyMin = 1.0f; int hitsNoted = 0, botShots = 0, botShotHits = 0; // (#3282) the kit this fight ran; the first creature's own-hit efficacy at the end and its lowest; creature hits fed to Move_NoteHit; arrows or stones the bot shot and those that hit
    bool switched = false; // (#3281) the fight reached cfg.styleSwitch
};

// (#3245) One creature of a gym fight, with the game's poise (animals.cpp TypedAmount): a bot hit wears it, broken it staggers.
struct GymBeast {
    Vector3 pos{};
    float hp = 0.0f, maxHp = 0.0f;
    BrainState bs;
    SenseHistory sh; // (#3248) the bot's senses as this creature sees them (delayed)
    PoiseState poise;
    bool thrower = false, hurt = false;
    double stunUntil = -1.0, throwWindAt = -1.0, lastThrow = -1e9, windStart = -1e9; // stunUntil: the old gym's parry stun
};
// A hit by the bot's swing on b, as the game takes it: the weapon's poise damage, x1.5 when it is staggered, the type through its
// resistances; a stagger cancels its wind-up. Returns the health taken; staggered says the poise broke.
float Gym_HitBeast(GymBeast& g, const CreatureSpec& c, float baseDamage, const MeleeState& m, const WeaponSpec& w, bool poiseOn, bool* staggered = nullptr);

GymFight Gym_RunFight(const CreatureSpec& c, const GymConfig& cfg, uint32_t fightSeed);
std::vector<GymFight> Gym_RunAll(const GymConfig& cfg);
int Gym_Main(int argc, char** argv);

bool Gym_TraceWrite(const char* path, const std::vector<GymTraceRow>& rows); // false when the file cannot be opened
bool Gym_TraceRead(const char* path, std::vector<GymTraceRow>& rows);       // clears rows; false on open failure, wrong header or malformed row
struct GymTraceSummary { int winner = 0; int strikes = 0; int steps = 0; };  // winner as GymFight (0 none, 1 bot, 2 creature)
GymTraceSummary Gym_TraceSummarise(const std::vector<GymTraceRow>& rows, int fight);

#endif
