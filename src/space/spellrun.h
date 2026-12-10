#ifndef SPELLRUN_H
#define SPELLRUN_H

// (#2594, the spell grammar #2578; spec build/spec-spell-phase1.md section 4.2) The interpreter: a cast starts an instance of a
// compiled plan (spellcompile.h); it fires carriers on their ticks, applies their effects through the world interface, releases
// triggers (on hit, after) and pays back what a branch not taken or a miss leaves unspent. Pure: it knows no world, only
// SpellWorldApi; integer ticks and one ordered event queue make a run the same on every machine. The server (spellhost, a later
// PR) is its only caller in the game; the tests give it a fake world.

#include "dvec3.h"
#include "spellcompile.h"

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

struct SpellTarget { enum Kind : uint8_t { None, Creature, Player, Point } kind = None; uint64_t id = 0; };

struct SpellCtx {
    uint64_t caster = 0, body = 0;
    DVec3 origin{};
    Vector3 dir{ 0.0f, 0.0f, 1.0f };
    SpellTarget target;     // a payload's: what the trigger's carrier hit (or the point it reached)
    uint64_t hint = 0;      // the creature id the caster's client aimed at; a payload sets it to its target
    int speedPermille = 1000;   // (#2899) a bolt's flight speed as a share of its carrier's; set by the interpreter at launch
    int bounces = 0;            // (#2786, #2899) surfaces a bolt may bounce off; set at launch
    int pierce = 0;             // (#2899) creatures a bolt flies through, and whether it flies straight (no gravity); set at launch
    bool flat = false;
    int durationPermille = 1000;   // (#2899) how long the effects last (a Light's glow); set where the effects apply
};

enum SpellRefundReason : int { kRefundBranch = 1, kRefundMiss = 2, kRefundEnded = 3 };

struct SpellWorldApi {
    virtual ~SpellWorldApi() = default;
    virtual bool Alive(uint64_t caster) = 0;
    virtual void Aim(uint64_t caster, DVec3& eye, Vector3& dir) = 0;                              // the server's own, now
    virtual bool Touch(const SpellCtx& from, float reachM, SpellTarget& hit, DVec3& at) = 0;      // false: nothing hit; `at` = the end of the reach
    virtual bool Test(const SpellCtx& ctx, SpellCond cond) = 0;
    virtual void Apply(const SpellCtx& ctx, const SpellTarget& target, const DVec3& at, int effectToken, int powerPermille, uint32_t castId) = 0;
    virtual void Refund(uint64_t caster, int tenths, float costFactor, uint32_t castId, int reason) = 0;
    // Carriers that fly (bolt) or burst (spec build/spec-spell-phase2.md 4.1). Each has a default body so an adapter written
    // before them still compiles.
    // Starts a flying carrier from `from` (origin, dir). `finds` = the OR of its effects' kFind* bits. Returns its id, 0: none.
    virtual uint32_t Launch(const SpellCtx& from, int carrierToken, int manaKind, uint8_t finds, uint32_t castId) { (void)from; (void)carrierToken; (void)manaKind; (void)finds; (void)castId; return 0; }
    // Ends a carrier now, without an event; returns where it was.
    virtual DVec3 EndCarrier(uint32_t carrier) { (void)carrier; return {}; }
    // (#2898) Where a flying carrier is now (a pulse releases its payload from there); false: it is gone.
    virtual bool Where(uint32_t carrier, DVec3& at) { (void)carrier; (void)at; return false; }
    // (#2900, `seek`) Turns a flying carrier toward the creature `hint` or the nearest hostile creature within rangeM; false: it stayed.
    virtual bool Steer(uint32_t carrier, uint64_t hint, float rangeM) { (void)carrier; (void)hint; (void)rangeM; return false; }
    // The creatures and players within radiusM of from.origin, nearest first (ties: lower id), at most `max`; returns the count.
    virtual int Burst(const SpellCtx& from, float radiusM, int max, std::vector<SpellTarget>& hits, std::vector<DVec3>& at) { (void)from; (void)radiusM; (void)max; hits.clear(); at.clear(); return 0; }
    // May the caster's damage reach that player (pvp on and another team).
    virtual bool Hostile(uint64_t caster, uint64_t player) { (void)caster; (void)player; return false; }
};

constexpr int kSpellSeekTicks = 6;            // (#2900) a seeking bolt looks for its target this often
constexpr float kSpellChainRangeM = 6.0f;     // (#2900) a chain jumps to a creature this near the last one
constexpr int kSpellCarriersPerCaster = 16;   // live flying carriers a caster; one more is not launched
enum class CarrierEnd : uint8_t { Creature, Player, Solid, Expire, Pass, Bounce };   // Solid: ground or a part; Pass (#2899): a `pierce` bolt struck a creature and flies on

constexpr int kSpellFiringsPerTick = 64;    // node firings a tick over all casters; the rest wait their turn in order
constexpr int kSpellInstancesPerCaster = 8; // a ninth ends the oldest early
constexpr int kSpellInstanceTicks = 900;    // an instance never lives longer (the compiler keeps plans under kSpellMaxTicks)

struct SpellRun;   // instances, the event queue, counters
SpellRun* SpellRun_Create(uint64_t seed);   // the world seed
void SpellRun_Destroy(SpellRun* r);

// The decisions of one scope's ifs (decided[ifId]: 1 then, 0 else, -1 not this scope's), taken by `api.Test` once, now.
std::vector<int8_t> SpellRun_Decide(const SpellPlan& plan, int step, int scope, const SpellCtx& ctx, SpellWorldApi& api);
// Starts an instance of `step`: `decided` is the cast scope's (SpellRun_Decide), already paid for. Returns its cast id (never 0).
uint32_t SpellRun_Start(SpellRun& r, std::shared_ptr<const SpellPlan> plan, int step, const SpellCtx& ctx, const std::vector<int8_t>& decided, float costFactor, long long tick);
// Runs everything due at `tick`. Call once a sim tick, in increasing tick order.
void SpellRun_Step(SpellRun& r, long long tick, SpellWorldApi& api);
int SpellRun_Live(const SpellRun& r, uint64_t caster);
// The world reports the end of a carrier it launched (from the projectile listener). Queued, applied by the next SpellRun_Step.
void SpellRun_OnCarrier(SpellRun& r, uint32_t carrier, CarrierEnd what, const SpellTarget& target, const DVec3& at, long long tick);
bool SpellRun_IsBig(const SpellRun& r, uint32_t castId);   // the instance's step is big (for the strain refund); false if unknown
// The cast's first random draw, in [0, 1): the misfire roll. A pure function of (world seed, caster, the cast's tick, the caster's cast counter).
float SpellRun_Roll(const SpellRun& r, uint64_t caster, long long tick, uint32_t castCounter);
// One line an event, integers only; for the golden test and for the runner's greps.
void SpellRun_SetTrace(SpellRun& r, bool on);
const std::string& SpellRun_Trace(const SpellRun& r);

#endif
