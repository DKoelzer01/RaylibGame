// magic/spell-refund (#2596; the spell grammar #2578, PR F1): what a cast pays and what a miss gives back. RAYLIBGAME_MAGIC=1 and
// RAYLIBGAME_MAGIC_ALL=1. The local player holds an inscribed staff whose slot 0 is
//     Cast -> Power -> Touch -> Burn; Touch -on hit-> Self -> Heal      g1/rt,pw,to,bu,oh,se,he/0.0-1,1.0-2,2.0-3,2.1-4,4.0-5,5.0-6
// (the compiler's worked example, spec 3.2 row 2). The expected numbers come from the compiled plan (SpellPlans_Get): the whole
// step costs plan.steps[0].costTenths = 316 (31.6), the payload (Self Heal) SpellPlan_Price(plan, 0, 0) = 148 (14.8). The spec's
// literal numbers (31.6 spent, 14.8 returned) are also checked, so a mismatch with the plan shows as its own line.
//   miss: health 40, a request with hint 0 (no creature in reach): the Cast event's spent is the full price, a refund event
//         with reason kRefundMiss gives back the payload's price, and health stays 40 (Heal never fired).
//   hit:  a hornhide held 2 m ahead, a request with its NetId as hint: Touch hits, the on-hit Self Heal fires (health 65),
//         and no refund event follows that cast.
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
const char* kProgram = "g1/rt,pw,to,bu,oh,se,he/0.0-1,1.0-2,2.0-3,2.1-4,4.0-5,5.0-6";

struct St {
    uint64_t net = 0;
    Vector3 at{}, face{};
    int phase = 0;
    uint32_t seq0 = 0, book = 0;
    double full = 0.0, payload = 0.0;   // from the plan, pool units
    double tDone = -1.0;
    float hp0 = 0.0f;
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
bool Accepted(ScenarioCtx& c, uint64_t hint, const char* what) {
    const SpellCastAnswer a = SpellHost_Request(c.world, SimTick(), kSpellLocalCaster, 0, hint);
    return c.check(std::string(what) + ": the request is accepted", a.reason == DeckReason::None, "reason " + std::to_string((int)a.reason));
}
}

SCENARIO("magic/spell-refund") {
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
        SpellGraph g;
        std::string err;
        if (!c.check("the program parses", SpellGraph_Parse(kProgram, g, &err), err)) { c.fail("bad program"); return true; }
        const std::string canon = SpellGraph_Text(g);
        S.book = FocusBooks_New();
        c.check("the program is stored in slot 0", FocusBooks_Set(S.book, 0, canon));
        const int staff = Foci_Find("staff");
        std::vector<SpellIssue> issues;
        const std::shared_ptr<const SpellPlan> plan = SpellPlans_Get(staff, canon, TomeState{}, true, &issues);
        if (!c.check("the program compiles for a staff", plan != nullptr && !plan->steps.empty(), issues.empty() ? "" : issues[0].text)) { c.fail("no plan"); return true; }
        S.full = plan->steps[0].costTenths / 10.0;
        S.payload = SpellPlan_Price(*plan, 0, 0, {}) / 10.0;
        c.note("from the plan: the cast costs " + std::to_string(S.full) + ", the payload " + std::to_string(S.payload) + " (spec: 31.6 and 14.8)");
        PlayerSession& ses = LocalSession();
        ses.inventory.grid()[Inventory::kGrid + ses.hotbar.selected] = InvSlot{ "staff", 100, 0.0f, Focus_Record(S.book) };
        MagicSight_SetCastSlot(0);
        FillPool();
        return true;
    });
    s.step("stand", 5.0, [](ScenarioCtx& c) { return c.t >= 0.5; });
    s.step("miss: no creature, hint 0", 10.0, [](ScenarioCtx& c) {
        if (S.phase == 0) {
            LocalSession().survival.health = 40.0f;
            FillPool();
            S.seq0 = LastSeq();
            if (!Accepted(c, 0, "miss")) { c.fail("not accepted"); return true; }
            S.phase = 1;
            return false;
        }
        c.waitingFor("the Cast event and the refund event");
        SpellHostEvent cast, refund;
        if (!NewEvent(S.seq0, false, cast) || !NewEvent(S.seq0, true, refund)) return false;
        c.check("miss: a Cast event", cast.outcome == SpellCastOutcome::Cast);
        c.near("miss: spent is the plan's full price", cast.spent, S.full, 0.05);
        c.near("miss: spent is the spec's 31.6", cast.spent, 31.6, 0.05);
        c.eq("miss: the refund reason is kRefundMiss", refund.reason, (int)kRefundMiss);
        c.near("miss: refunded is the plan's payload price", refund.refunded, S.payload, 0.05);
        c.near("miss: refunded is the spec's 14.8", refund.refunded, 14.8, 0.05);
        c.near("miss: health stays 40 (Heal never fired)", LocalSession().survival.health, 40.0, 1.5);
        c.note("miss: spent " + std::to_string(cast.spent) + ", refunded " + std::to_string(refund.refunded) + ", pool now " + std::to_string(LocalSession().magic.pool));
        S.phase = 0;
        return true;
    });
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
    s.step("hit: the hornhide as hint", 15.0, [](ScenarioCtx& c) {
        Hold();
        if (S.phase == 0) {
            c.waitingFor("the deck to be ready"); // after the miss: the staff's 1.2 s recharge (a one-step slot)
            FillPool();
            LocalSession().survival.health = 40.0f;
            S.seq0 = LastSeq();
            S.hp0 = Animals_HealthOf(Idx());
            const SpellCastAnswer a = SpellHost_Request(c.world, SimTick(), kSpellLocalCaster, 0, S.net);
            if (a.reason == DeckReason::Busy) return false;
            if (!c.check("hit: the request is accepted", a.reason == DeckReason::None, "reason " + std::to_string((int)a.reason))) { c.fail("not accepted"); return true; }
            S.phase = 1;
            return false;
        }
        c.waitingFor("the Cast event and the heal");
        SpellHostEvent cast;
        if (!NewEvent(S.seq0, false, cast)) return false;
        if (LocalSession().survival.health < 55.0f) return false;
        if (S.tDone < 0.0) { S.tDone = c.t; return false; }
        if (c.t < S.tDone + 0.5) return false; // a refund, if one came, would be here by now
        SpellHostEvent refund;
        c.check("hit: a Cast event", cast.outcome == SpellCastOutcome::Cast);
        c.near("hit: spent is the plan's full price", cast.spent, S.full, 0.05);
        c.near("hit: the on-hit Self Heal gave 25 (health 65)", LocalSession().survival.health, 65.0, 1.5);
        c.check("hit: no refund event for that cast", !NewEvent(S.seq0, true, refund), "reason " + std::to_string(refund.reason));
        const int i = Idx();
        if (i >= 0) c.note("hit: the hornhide lost " + std::to_string(S.hp0 - Animals_HealthOf(i)) + " health (burn at power 1.5)");
        return true;
    });
}
