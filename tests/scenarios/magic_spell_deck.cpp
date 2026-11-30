// magic/spell-deck (#2596; the spell grammar #2578, PR F1): the cast deck's timing and the interpreter's multi-step, repeat and
// branch behaviour, seen through SpellHost_Request / SpellHost_Events. RAYLIBGAME_MAGIC=1 and RAYLIBGAME_MAGIC_ALL=1. The local
// player holds an inscribed staff (delay 350 ms = 21 ticks between steps, recharge 1200 ms = 72 ticks after the last step,
// wind-up of a one-cast step 350 x 1.15 = 402 ms = 24 ticks) with three programs:
//   slot 0, two steps (a root pin each):  Cast pin 0 -> Touch -> Burn;  Cast pin 1 -> Self -> Heal
//       g1/rt,to,bu,se,he/0.0-1,0.1-3,1.0-2,3.0-4
//   slot 1, repeat 3:                     Cast -> Repeat 3 -> Self -> Heal          g1/rt,rp:3,se,he/0.0-1,1.0-2,2.0-3
//   slot 2, a branch:                     Cast -> If hurt -> Self Heal, else Touch Burn
//       g1/rt,ih,se,he,to,bu/0.0-1,1.0-2,1.1-4,2.0-3,4.0-5       (the compiler's row 4)
// What it checks, with a hornhide held 2 m ahead (hint = its NetId) and the probes asking every frame:
//   slot 0: three casts: the events' step runs 0, 1, 0; the burn drops the creature's health (12..16, or it fell), the heal
//     raises the player's by 25 (health starts at 40); the wind-up (acceptance tick to the event's tick) is Deck_Ticks(windupMs);
//     the request after the first cast is accepted Deck_Ticks(350) = 21 ticks after its event, the one after the second
//     Deck_Ticks(1200) = 72 ticks after its event.
//   slot 1: with health 20, three heals land 9 ticks apart (kSpellRepeatTicks): 45, 70, 95.
//   slot 2: with health 40 ("hurt"), the cast only heals (65) and a fresh hornhide loses nothing.
// Ticks: the probes run once a frame and the scenario run steps once a frame (fixed dt), so a tick check allows 1 tick of slack;
// the notes carry the exact differences. Left out: the health-100 control of the branch (else side burns): Test(Hurt)'s edge case
// at full health is not read here, so it is not asserted.
#include "scenario.h"
#include "animals.h"
#include "focusbooks.h"
#include "foci.h"
#include "hotbar.h"
#include "inventory.h"
#include "magicsight.h"
#include "player.h"
#include "playersession.h"
#include "simclock.h"
#include "spellcompile.h"
#include "spelldeck.h"
#include "spellgraph.h"
#include "spellhost.h"
#include "spellplans.h"
#include "survival.h"
#include "tome.h"
#include "world.h"
#include <memory>
#include <raymath.h>
#include <string>

namespace {
const char* kTwoStep = "g1/rt,to,bu,se,he/0.0-1,0.1-3,1.0-2,3.0-4";
const char* kRepeat = "g1/rt,rp:3,se,he/0.0-1,1.0-2,2.0-3";
const char* kIfHurt = "g1/rt,ih,se,he,to,bu/0.0-1,1.0-2,1.1-4,2.0-3,4.0-5";

struct Run {
    int phase = 0;
    uint32_t seq0 = 0;
    long long accepted = -1;
    int windupMs = 0;
    SpellHostEvent ev;
};
struct St {
    uint64_t net = 0;
    Vector3 at{}, face{};
    uint32_t book = 0;
    std::shared_ptr<const SpellPlan> plan[3];
    Run run;
    SpellHostEvent e1, e2;
    float hpCreature = 0.0f, hpPlayer = 0.0f, prevHealth = 0.0f;
    std::vector<long long> heals;
    double tDone = -1.0;
    int delayMs = 0, rechargeMs = 0;
} S;

Vector3 GroundAhead(ScenarioCtx& c, float d, Vector3& right) {
    const Vector3 feet = c.body->toLocalD(player.position).toFloat();
    const Vector3 up = Vector3Normalize(feet);
    const Vector3 f = c.body->dirToLocal(player.forward);
    const Vector3 flat = Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
    right = Vector3Normalize(Vector3CrossProduct(flat, up));
    const Vector3 dir = Vector3Normalize(Vector3Add(feet, Vector3Scale(flat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
int Idx() { return S.net ? Animals_FindNet(S.net) : -1; }
void Hold() { const int i = Idx(); if (i >= 0) Animals_TestPin(i, S.at, S.face); }
uint32_t LastSeq() { const auto& e = SpellHost_Events(); return e.empty() ? 0u : e.back().seq; }
bool NewEvent(uint32_t after, bool refund, SpellHostEvent& out) {
    for (const SpellHostEvent& e : SpellHost_Events())
        if (e.seq > after && e.caster == kSpellLocalCaster && e.refund == refund) { out = e; return true; }
    return false;
}
void FillPool() { MagicPlayerState& m = LocalSession().magic; m.poolMax = 100.0f; m.pool = 100.0f; }
float PlayerHealth() { return LocalSession().survival.health; }

std::string Canon(const char* text) {
    SpellGraph g;
    return SpellGraph_Parse(text, g) ? SpellGraph_Text(g) : std::string();
}

// One cast: probes a request every frame (the pool full) until one is accepted, then waits for its Cast event.
// Returns true once the event is in r.ev (phase 3).
bool Drive(ScenarioCtx& c, Run& r, int slot, uint64_t hint) {
    if (r.phase == 0) { r.seq0 = LastSeq(); r.phase = 1; }
    if (r.phase == 1) {
        FillPool();
        const SpellCastAnswer a = SpellHost_Request(c.world, SimTick(), kSpellLocalCaster, slot, hint);
        c.waitingFor("a request on slot " + std::to_string(slot) + " to be accepted (last answer " + std::to_string((int)a.reason) + ")");
        if (a.reason != DeckReason::None) return false;
        r.accepted = SimTick();
        r.windupMs = a.windupMs;
        r.phase = 2;
        return false;
    }
    if (r.phase == 2) {
        c.waitingFor("the Cast event of slot " + std::to_string(slot));
        if (!NewEvent(r.seq0, false, r.ev)) return false;
        r.phase = 3;
    }
    return r.phase == 3;
}
}

SCENARIO("magic/spell-deck") {
    s.tags = { "magic", "factory" }; // "factory": the runner scenario part that carries the magic ones
    s.world = ScenarioWorld::Sandbox;
    s.env = { { "RAYLIBGAME_MAGIC", "1" }, { "RAYLIBGAME_MAGIC_ALL", "1" } };
    s.timeout = 90.0;

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        SpellHost_EnsureTables();
        SpellHost_Reset();
        FocusBooks_Clear();
        const char* programs[3] = { kTwoStep, kRepeat, kIfHurt };
        const int staff = Foci_Find("staff");
        S.book = FocusBooks_New();
        for (int k = 0; k < 3; ++k) {
            const std::string canon = Canon(programs[k]);
            if (!c.check("program " + std::to_string(k) + " parses", !canon.empty())) { c.fail("bad program"); return true; }
            c.check("program " + std::to_string(k) + " is stored", FocusBooks_Set(S.book, k, canon));
            std::vector<SpellIssue> issues;
            S.plan[k] = SpellPlans_Get(staff, canon, TomeState{}, true, &issues);
            if (!c.check("program " + std::to_string(k) + " compiles for a staff", S.plan[k] != nullptr, issues.empty() ? "" : issues[0].text)) { c.fail("no plan"); return true; }
        }
        c.eq("slot 0 has two steps", (int)S.plan[0]->steps.size(), 2);
        S.delayMs = Foci_Types()[staff].delayMs;
        S.rechargeMs = Foci_Types()[staff].rechargeMs;
        c.note("the staff: delay " + std::to_string(S.delayMs) + " ms = " + std::to_string(Deck_Ticks(S.delayMs)) + " ticks, recharge " + std::to_string(S.rechargeMs) + " ms = " + std::to_string(Deck_Ticks(S.rechargeMs)) + " ticks");
        PlayerSession& ses = LocalSession();
        ses.inventory.grid()[Inventory::kGrid + ses.hotbar.selected] = InvSlot{ "staff", 100, 0.0f, Focus_Record(S.book) };
        MagicSight_SetCastSlot(0);
        FillPool();
        return true;
    });
    s.step("stand", 5.0, [](ScenarioCtx& c) { return c.t >= 0.5; });
    s.step("a hornhide 2 m ahead, held in place", 5.0, [](ScenarioCtx& c) {
        Vector3 right;
        S.at = GroundAhead(c, 2.0f, right);
        S.face = right;
        const int before = Animals_Count();
        Animals_Spawn(c.world, *c.body, "hornhide", S.at, 1, false, 0.01f);
        if (!c.check("a hornhide spawned", Animals_Count() > before)) { c.fail("no hornhide"); return true; }
        S.net = Animals_NetId(Animals_Count() - 1);
        Hold();
        const float d = Animals_DistanceToPlayer(S.net);
        c.note("the hornhide is " + std::to_string(d) + " m from the player (feet)");
        c.lt("the hornhide is within reach", d, 4.0);
        return true;
    });
    s.step("slot 0, cast 1: step 0 (Touch Burn)", 10.0, [](ScenarioCtx& c) {
        Hold();
        if (S.run.phase == 0) { LocalSession().survival.health = 40.0f; S.hpCreature = Animals_HealthOf(Idx()); }
        if (!Drive(c, S.run, 0, S.net)) return false;
        const SpellHostEvent& e = S.run.ev;
        c.check("cast 1: a Cast event", e.outcome == SpellCastOutcome::Cast, "outcome " + std::to_string((int)e.outcome));
        c.eq("cast 1: step 0", e.step, 0);
        c.eq("cast 1: the answer's wind-up is the plan's", S.run.windupMs, S.plan[0]->steps[0].windupMs);
        c.near("cast 1: wind-up in ticks (acceptance to event)", (double)(e.tick - S.run.accepted), (double)Deck_Ticks(S.run.windupMs), 1.0);
        const int i = Idx();
        if (c.check("cast 1: the hornhide is still there", i >= 0)) {
            const float lost = S.hpCreature - Animals_HealthOf(i);
            c.between("cast 1: creature health lost (burn 12 plus status)", lost, 12.0 - 1e-3, 16.0);
            c.note("cast 1: creature lost " + std::to_string(lost));
        }
        S.e1 = e;
        S.run = Run{};
        return true;
    });
    s.step("slot 0, cast 2: step 1 (Self Heal) after the delay", 10.0, [](ScenarioCtx& c) {
        Hold();
        if (S.run.phase == 0) S.hpPlayer = PlayerHealth();
        if (!Drive(c, S.run, 0, S.net)) return false;
        const SpellHostEvent& e = S.run.ev;
        c.check("cast 2: a Cast event", e.outcome == SpellCastOutcome::Cast);
        c.eq("cast 2: step 1", e.step, 1);
        c.near("cast 2: accepted a delay (350 ms) after cast 1 (ticks)", (double)(S.run.accepted - S.e1.tick), (double)Deck_Ticks(S.delayMs), 1.0);
        c.note("cast 2: accepted " + std::to_string(S.run.accepted - S.e1.tick) + " ticks after cast 1; expected " + std::to_string(Deck_Ticks(S.delayMs)));
        c.eq("cast 2: the answer's wind-up is the plan's", S.run.windupMs, S.plan[0]->steps[1].windupMs);
        c.near("cast 2: wind-up in ticks", (double)(e.tick - S.run.accepted), (double)Deck_Ticks(S.run.windupMs), 1.0);
        c.near("cast 2: the player's health rose by 25", PlayerHealth() - S.hpPlayer, 25.0, 2.0);
        S.e2 = e;
        S.run = Run{};
        return true;
    });
    s.step("slot 0, cast 3: step 0 again after the recharge", 15.0, [](ScenarioCtx& c) {
        Hold();
        if (S.run.phase == 0) { S.hpPlayer = PlayerHealth(); S.hpCreature = Animals_HealthOf(Idx()); }
        if (!Drive(c, S.run, 0, S.net)) return false;
        const SpellHostEvent& e = S.run.ev;
        c.check("cast 3: a Cast event", e.outcome == SpellCastOutcome::Cast);
        c.eq("cast 3: step 0 again", e.step, 0);
        c.near("cast 3: accepted a recharge (1200 ms) after cast 2 (ticks)", (double)(S.run.accepted - S.e2.tick), (double)Deck_Ticks(S.rechargeMs), 1.0);
        c.note("cast 3: accepted " + std::to_string(S.run.accepted - S.e2.tick) + " ticks after cast 2; expected " + std::to_string(Deck_Ticks(S.rechargeMs)));
        c.near("cast 3: wind-up in ticks", (double)(e.tick - S.run.accepted), (double)Deck_Ticks(S.run.windupMs), 1.0);
        const int i = Idx();
        if (i >= 0) c.gt("cast 3: creature health fell again", S.hpCreature - Animals_HealthOf(i), 11.9); // (it may also have died: gone counts)
        else c.note("cast 3: the hornhide is gone (the burns killed it): counts as fallen");
        c.near("cast 3: the player's health did not change", PlayerHealth(), S.hpPlayer, 2.0);
        S.run = Run{};
        return true;
    });
    s.step("slot 1: Repeat 3 heals nine ticks apart", 20.0, [](ScenarioCtx& c) {
        Hold();
        if (S.run.phase == 0) {
            MagicSight_SetCastSlot(1);
            LocalSession().survival.health = 20.0f;
            S.prevHealth = 20.0f;
            S.heals.clear();
        }
        const float h = PlayerHealth();
        if (h > S.prevHealth + 10.0f) S.heals.push_back(SimTick());
        S.prevHealth = h;
        if (S.run.phase < 3) Drive(c, S.run, 1, 0);
        if (S.run.phase < 3 || S.heals.size() < 3) { c.waitingFor("three heals (" + std::to_string(S.heals.size()) + " so far)"); return false; }
        c.eq("repeat: three heals", (double)S.heals.size(), 3.0);
        c.check("repeat: a Cast event", S.run.ev.outcome == SpellCastOutcome::Cast);
        c.eq("repeat: the answer's wind-up is the plan's", S.run.windupMs, S.plan[1]->steps[0].windupMs);
        c.near("repeat: the second heal comes 9 ticks after the first", (double)(S.heals[1] - S.heals[0]), (double)kSpellRepeatTicks, 1.0);
        c.near("repeat: the third heal comes 9 ticks after the second", (double)(S.heals[2] - S.heals[1]), (double)kSpellRepeatTicks, 1.0);
        c.note("repeat: heals at ticks " + std::to_string(S.heals[0]) + ", " + std::to_string(S.heals[1]) + ", " + std::to_string(S.heals[2]));
        c.near("repeat: health 20 + 3 x 25", PlayerHealth(), 95.0, 2.0);
        S.run = Run{};
        return true;
    });
    s.step("a fresh hornhide for the branch", 5.0, [](ScenarioCtx& c) {
        if (S.net) Animals_Despawn(S.net);
        Vector3 right;
        S.at = GroundAhead(c, 2.0f, right);
        S.face = right;
        const int before = Animals_Count();
        Animals_Spawn(c.world, *c.body, "hornhide", S.at, 1, false, 0.01f);
        if (!c.check("a fresh hornhide spawned", Animals_Count() > before)) { c.fail("no hornhide"); return true; }
        S.net = Animals_NetId(Animals_Count() - 1);
        Hold();
        c.lt("the fresh hornhide is within reach", Animals_DistanceToPlayer(S.net), 4.0);
        return true;
    });
    s.step("slot 2: If hurt at health 40 only heals", 20.0, [](ScenarioCtx& c) {
        Hold();
        if (S.run.phase == 0) {
            MagicSight_SetCastSlot(2);
            LocalSession().survival.health = 40.0f;
            S.hpCreature = Animals_HealthOf(Idx());
            S.tDone = -1.0;
        }
        if (S.run.phase < 3 && !Drive(c, S.run, 2, S.net)) return false;
        c.waitingFor("the heal and a quiet half second");
        if (PlayerHealth() < 55.0f) return false;
        if (S.tDone < 0.0) { S.tDone = c.t; return false; }
        if (c.t < S.tDone + 0.5) return false;
        c.check("branch: a Cast event", S.run.ev.outcome == SpellCastOutcome::Cast);
        c.near("branch: spent is the then side's price", S.run.ev.spent, SpellPlan_Price(*S.plan[2], 0, -1, { 1 }) / 10.0, 0.05);
        c.near("branch: hurt, so Self Heal ran (health 65)", PlayerHealth(), 65.0, 2.0);
        const int i = Idx();
        if (c.check("branch: the fresh hornhide is still there", i >= 0)) c.near("branch: the hornhide lost nothing (Touch Burn did not run)", Animals_HealthOf(i), S.hpCreature, 0.5);
        S.run = Run{};
        return true;
    });
}
