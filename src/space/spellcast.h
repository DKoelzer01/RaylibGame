#pragma once

// Casting, the pure core (#1253 step 6, U3 slice a; the magic doc section 2 and 6). What a cast costs in the pool, whether it
// is refused, fizzles, or goes off, the strain and burden it leaves, and the wind-up that a stagger interrupts. The effects
// themselves (heal, light, dig, burn), the cast key, the server's cast message and foci come in the next slices. Behind
// RAYLIBGAME_MAGIC. Every number here is a GUESS for the user to tune after a playtest.

#include "magicsight.h"
#include "spellcompile.h"

enum class CastOutcome {
    Cast,      // goes off: the caller runs the effects
    Fizzled,   // a misfire at Frayed and up on a big spell: half the mana is spent, nothing happens, nobody is hurt
    NoMana,    // the pool (less what magic sight holds back) can't pay for it
    Refused,   // nothing to pay for (a price of 0)
};

struct CastResult {
    CastOutcome outcome = CastOutcome::Refused;
    float spent = 0.0f;       // pool units taken
    bool backlash = false;    // the strain reached its backlash point: the caller applies Burden_BacklashHealth and empties the pool
    float costFactor = 1.0f;  // Burden_CostFactor at the attempt: a refund of `tenths` gives back tenths / 10 x this (#2594)
};

constexpr float kCastStrainPerUnit = 0.5f;  // strain per pool unit spent on a big spell (5+ parts only)
constexpr float kCastDirectBurden = 2.0f;   // burden a spell with a Void or Rot effect leaves, cast or fizzled (the doc: 1-5 each)
constexpr float kCastDissonanceStrain = 5.0f; // strain each pair of cancelling kinds in one cast leaves (#2594)
constexpr int kBigSpellParts = 5;          // parts at which a spell counts as big (strain, and misfires at Frayed)

// (#2594, the spell grammar; spec 3.4) Attempts one step of a compiled plan. `priceTenths` = SpellPlan_Price of the step with the
// cast scope's ifs decided, taken at the fire tick; the cost is that / 10 x Burden_CostFactor, rounded to a tenth once, here.
// Misfire (roll < Burden_MisfireChance for the step's `casts`): half spent, nothing runs. Cast or fizzle: burden += min(5, 2 per
// Void/Rot node), strain += 0.5 per unit spent on a big step, strain += 5 per dissonant pair at any size.
CastResult Cast_AttemptStep(MagicPlayerState& s, const PlanStep& step, int priceTenths, float roll);

// (#2596; user 2026-11-30, U15: a refund takes back strain too) Gives back `tenths` of a step's price: tenths / 10 x costFactor,
// rounded to a tenth, added to the pool (never above poolMax). When the step was big (it added 0.5 strain a pool unit) the strain
// that refund added comes off too (never below 0); the strain of dissonant pairs stays (GUESS: the weave was made). Returns the
// refund before the pool's cap.
float Cast_RefundStep(MagicPlayerState& s, int tenths, float costFactor, bool bigStep);

// The wind-up: a cast takes a moment (like a melee attack) and a stagger interrupts it, spending nothing.
struct CastWindup {
    bool active = false;
    float left = 0.0f;        // s until it goes off
};
constexpr float kCastWindupBase = 0.35f;    // s
constexpr float kCastWindupPerPart = 0.08f; // s each part beyond the first
void Windup_Start(CastWindup& w, float seconds);
enum class WindupStep { Idle, Pending, Ready, Interrupted };
WindupStep Windup_Step(CastWindup& w, float dt, bool staggered);
