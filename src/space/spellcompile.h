#ifndef SPELLCOMPILE_H
#define SPELLCOMPILE_H

// (#2593, the spell grammar #2578; spec build/spec-spell-phase1.md section 3) The compiler: a spell graph (spellgraph.h) and the
// focus it is built into become a plan, a finite tree of carriers with their effects, modifiers, triggers and conditions, each
// priced up front, or a list of issues the editor shows on the graph. Pure and integer only: the editor, the server and the
// tests run this same code. Costs are tenths of a mana measure; ticks are 60 Hz.

#include "foci.h"
#include "spellgraph.h"
#include "spelltokens.h"

#include <cstdint>
#include <string>
#include <vector>

// children: plan node indices. pulseTick (#2898): above 0 the trigger is one pulse of a flying carrier, released that many
// ticks after the launch from where the carrier is then (never, if the flight ended first); 0: released at the carrier's end.
// bounceIdx (#2899): above 0 the trigger is the payload of that bounce (1 the first) of a bouncing carrier.
struct PlanTrigger { int token = -1; int param = 0; std::vector<int> children; int pulseTick = 0; int bounceIdx = 0; };
struct PlanCond { int ifId = 0; bool want = true; };   // index into SpellPlan::ifs; `want`: the then side (true) or the else side

// A decision node of the plan: sampled once per scope (the cast press or the release of a trigger), never again inside it.
struct PlanIf {
    SpellCond cond = SpellCond::None;
    int step = 0;                      // the step it belongs to
    int scope = -1;                    // the plan node whose trigger releases it; -1 = the cast press
    int parentIf = -1, parentWant = 0; // the if (and side) it is nested in, in the same scope; -1: at the top of the scope
    int thenTenths = 0, elseTenths = 0;// what each side costs with the ifs below it at their dearer side (display)
};

struct PlanNode {
    int carrier = -1;                  // token
    std::vector<int> effects;          // tokens, in wire order
    std::vector<int> mods;             // modifier tokens that apply, in order
    int powerPermille = 1000, reachDm = 0;
    int delayTicks = 0;                // after its scope starts (repeat spacing), 60 Hz ticks
    int lifeTicks = 0;                 // a bolt's flight (range / speed, floored, at least 1); its triggers start when it ends. 0 for the rest
    std::vector<PlanCond> conds;       // every one must have been decided its way; the innermost is last
    std::vector<PlanTrigger> triggers;
    int parent = -1;                   // plan node whose trigger holds it (-1: fired by the cast)
    int depth = 0;                     // trigger nesting in the graph (the focus cap); echo unrolling adds none
    int level = 0;                     // trigger edges above it, echo unrolling included (the cost: +10% a level)
    int costTenths = 0, graphNode = -1;
    int speedPermille = 1000;          // (#2899) the speed modifiers' product: the carrier flies this much of its own speed
    int areaAdd = 0;                   // (#2899) the area modifiers' sum: extra targets for a burst
    int durationPermille = 1000;       // (#2899) the duration modifiers' product: how long its effects last
    int bounces = 0;                   // (#2786, #2899) the bounce modifiers' sum: surfaces a bolt bounces off
    int seekM = 0;                     // (#2900) the largest seek range: a bolt turns toward a target within it (0: it flies as thrown)
    int chain = 0;                     // (#2900) the chain modifiers' sum: jumps an effect makes from a creature to the next
    int pierce = 0;                  // (#2899) the pierce modifiers' sum: creatures a bolt flies through
    bool flat = false;                 // (#2899) a flat modifier: a bolt without gravity
    int yawTenths = 0;                // (#2899) a split's fan: its direction is the scope's turned by this about the local up, tenths of a degree
};

struct PlanStep {
    std::vector<int> fire;             // plan nodes fired by the cast press
    int first = 0, count = 0;          // its nodes are plan.nodes[first .. first+count)
    int costTenths = 0;                // every if at its dearer side: the most a cast can cost
    int casts = 0;                     // plan nodes on the largest path through the ifs: wind-up, big, misfire size
    int burdenNodes = 0, dissonancePairs = 0, windupMs = 0, lastTick = 0;
    bool big = false;                  // casts >= kBigSpellParts (spellcast.h)
};

struct SpellPlan { std::vector<PlanNode> nodes; std::vector<PlanIf> ifs; std::vector<PlanStep> steps; };

enum class SpellError : uint8_t {
    None, BadFormat, TooLong, UnknownToken, Locked, BadParam, BadWire, WireType, PinFull, Cycle, TooManyNodes, Empty,
    DanglingModifier, EmptyMulti, EmptyBranch, EchoOutside, NoEffect, TooManyEffects, InverseOnCarrier, NoTarget,
    TriggerCarrier, EmptyTrigger, TooDeep, TooManyCasts, TooSlow, TooCostly,
    Unreachable, NoUse   // warnings
};
const char* SpellError_Name(SpellError e);   // "Cycle": for logs and tests
// (#3698) "NoEffect: A carrier carries no effect."; None -> "".
std::string SpellError_Text(SpellError e);

struct SpellIssue { SpellError code = SpellError::None; int node = -1, wire = -1; bool warning = false; std::string text; };

// (#3698) The first error (not a warning) as one line, "NoEffect: Touch carries no effect."; "" when there is none.
std::string Spell_ErrorLine(const std::vector<SpellIssue>& issues);
// (#3698) SpellGraph_Parse's error (an error's name, or "UnknownVersion") as an issue.
SpellIssue Spell_ParseIssue(const std::string& parseError);

struct CompileInput {
    const SpellGraph* graph = nullptr;
    const FocusType* focus = nullptr;
    const std::vector<bool>* unlocked = nullptr;   // per token; nullptr: every token is unlocked
    int poolMaxTenths = 1000;                      // a full pool (100) in tenths
};

constexpr int kSpellMaxTicks = 840;                // a cast instance lives 900 ticks; 60 are slack
constexpr int kSpellRepeatTicks = 9;               // repeat spacing: 0.15 s
constexpr int kSpellTenthTicks = 6;                // one tenth of a second (an `after` unit) in ticks

// True when there is no error (warnings may be listed). `out` is filled only on success; `issues` is always cleared first.
bool Spell_Compile(const CompileInput& in, SpellPlan& out, std::vector<SpellIssue>& issues);
// The price of one scope (-1: the cast press) of a step, the ifs decided as given (decided[ifId]: 1 then, 0 else, -1 undecided
// = the dearer side). Nodes of deeper scopes are included, their ifs at the dearer side.
int SpellPlan_Price(const SpellPlan& p, int step, int scope, const std::vector<int8_t>& decided);
std::string SpellPlan_Dump(const SpellPlan& p);                 // golden-test text, one line a node
std::string SpellPlan_Describe(const SpellPlan& p, int step);   // the editor's sentence
// (#3694) The words SpellPlan_Describe uses, shared with the editor's cast tree:
std::string SpellPlan_NodeText(const SpellPlan& p, int i);   // conds, mods, carrier, reach, effects, delay: "Power Touch 3.0 m: Burn (+0.50 s)"
std::string SpellPlan_TriggerText(const SpellPlan& p, int node, const PlanTrigger& t);   // token, pulses, bounces, param: "Pulse x4", "After 1.5 s"

#endif
