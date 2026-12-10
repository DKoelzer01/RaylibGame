// magic/spell-bolt-wall (#2767; the spell grammar #2578, phase 2 PR P4): a bolt that meets nothing alive gives its payload back.
// RAYLIBGAME_MAGIC=1 and RAYLIBGAME_MAGIC_ALL=1. The local player holds an inscribed staff whose slot 0 is
//     Cast -> Bolt -> Burn; Bolt -on hit-> Self -> Heal      g1/rt,bo,bu,oh,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5
//   solid: the player aims at the ground 5 m ahead. Within 30 ticks of the Cast event a refund with reason kRefundMiss gives
//          back the payload's price (the plan's; the spec's 14.8), the shot is gone, health is unchanged (Heal never fired).
//          The solid thing is the ground, not a built wall: the projectile core reports both the same way to listener 1 (the
//          unit test SpellCarriers.ListenerMapsEvents covers a part).
//   up:    the player aims straight up. Nothing is met: the interpreter ends the bolt at the end of its life (90 m at 30 m/s:
//          180 ticks, +-2) with the same refund, and the shot is gone.
#include "scenario.h"
#include "focusbooks.h"
#include "foci.h"
#include "hotbar.h"
#include "inventory.h"
#include "magicsight.h"
#include "player.h"
#include "playersession.h"
#include "projectiles.h"
#include "simclock.h"
#include "spellcarriers.h"
#include "spelldeck.h"
#include "spellgraph.h"
#include "spellhost.h"
#include "spellplans.h"
#include "spellworld.h"
#include "survival.h"
#include "tome.h"
#include "world.h"
#include <algorithm>
#include <memory>
#include <raymath.h>
#include <string>

namespace {
const char* kProgram = "g1/rt,bo,bu,oh,se,he/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5";

struct St {
    int phase = 0;
    uint32_t seq0 = 0, book = 0;
    double full = 0.0, payload = 0.0;
    int life = 0;
    int shots0 = 0, mostShots = 0, terrain0 = 0;
    Vector3 aim{};   // body-local
} S;

Vector3 Feet(ScenarioCtx& c) { return c.body->toLocalD(player.position).toFloat(); }
uint32_t LastSeq() { const auto& e = SpellHost_Events(); return e.empty() ? 0u : e.back().seq; }
bool NewEvent(uint32_t after, bool refund, SpellHostEvent& out) {
    for (const SpellHostEvent& e : SpellHost_Events())
        if (e.seq > after && e.caster == kSpellLocalCaster && e.refund == refund) { out = e; return true; }
    return false;
}
void FillPool() { MagicPlayerState& m = LocalSession().magic; m.poolMax = 100.0f; m.pool = 100.0f; }
// One cast along S.aim and its refund. True when the step is over; `ticks` = from the Cast event to the refund.
bool CastAndRefund(ScenarioCtx& c, const char* what, long long& ticks, bool& done) {
    done = false;
    player.forward = c.body->dirToWorld(S.aim);
    S.mostShots = std::max(S.mostShots, Projectiles_Count());
    if (S.phase == 0) {
        c.waitingFor("the deck to be ready");
        FillPool();
        LocalSession().survival.health = 40.0f;
        S.seq0 = LastSeq();
        S.shots0 = Projectiles_Count(); S.mostShots = S.shots0;
        S.terrain0 = Projectiles_Events(ProjEvent::Terrain);
        const SpellCastAnswer a = SpellHost_Request(c.world, SimTick(), kSpellLocalCaster, 0, 0);
        if (a.reason == DeckReason::Busy) return false;
        if (!c.check(std::string(what) + ": the request is accepted", a.reason == DeckReason::None, "reason " + std::to_string((int)a.reason))) { c.fail("not accepted"); return true; }
        S.phase = 1;
        return false;
    }
    SpellHostEvent cast, refund;
    c.waitingFor("the Cast event and the refund (shots " + std::to_string(Projectiles_Count()) + ")");
    if (!NewEvent(S.seq0, false, cast) || !NewEvent(S.seq0, true, refund)) return false;
    c.check(std::string(what) + ": a Cast event", cast.outcome == SpellCastOutcome::Cast);
    c.near(std::string(what) + ": spent is the plan's full price", cast.spent, S.full, 0.05);
    c.eq(std::string(what) + ": the refund reason is kRefundMiss", refund.reason, (int)kRefundMiss);
    c.near(std::string(what) + ": refunded is the plan's payload price", refund.refunded, S.payload, 0.05);
    c.near(std::string(what) + ": refunded is the spec's 14.8", refund.refunded, 14.8, 0.05);
    c.gt(std::string(what) + ": a shot flew", S.mostShots - S.shots0, 0.5);
    c.eq(std::string(what) + ": the shot is gone", Projectiles_Count(), S.shots0);
    c.eq(std::string(what) + ": no carrier is left", SpellCarriers_Live(), 0);
    c.near(std::string(what) + ": health stays 40 (Heal never fired)", LocalSession().survival.health, 40.0, 1.5);
    ticks = refund.tick - cast.tick;
    c.note(std::string(what) + ": refund " + std::to_string(ticks) + " ticks after the Cast event; spent " + std::to_string(cast.spent) + ", refunded " + std::to_string(refund.refunded));
    S.phase = 0;
    done = true;
    return true;
}
}

SCENARIO("magic/spell-bolt-wall") {
    s.tags = { "magic", "factory" }; // "factory": the runner scenario part that carries the magic ones
    s.world = ScenarioWorld::Sandbox;
    s.env = { { "RAYLIBGAME_MAGIC", "1" }, { "RAYLIBGAME_MAGIC_ALL", "1" } };
    s.timeout = 120.0;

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
        std::vector<SpellIssue> issues;
        const std::shared_ptr<const SpellPlan> plan = SpellPlans_Get(Foci_Find("staff"), canon, TomeState{}, true, &issues);
        if (!c.check("the program compiles for a staff", plan != nullptr && !plan->steps.empty(), issues.empty() ? "" : issues[0].text)) { c.fail("no plan"); return true; }
        S.full = plan->steps[0].costTenths / 10.0;
        S.payload = SpellPlan_Price(*plan, 0, 0, {}) / 10.0;
        S.life = plan->nodes[plan->steps[0].first].lifeTicks;
        c.note("from the plan: the cast costs " + std::to_string(S.full) + ", the payload " + std::to_string(S.payload) + ", the bolt lives " + std::to_string(S.life) + " ticks");
        c.eq("the bolt's life (90 m at 30 m/s)", S.life, 180);
        PlayerSession& ses = LocalSession();
        ses.inventory.grid()[Inventory::kGrid + ses.hotbar.selected] = InvSlot{ "staff", 100, 0.0f, Focus_Record(S.book) };
        MagicSight_SetCastSlot(0);
        FillPool();
        return true;
    });
    s.step("stand", 5.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        // The ground 5 m ahead, seen from the spell's eye.
        const Vector3 feet = Feet(c), up = Vector3Normalize(feet);
        const Vector3 f = c.body->dirToLocal(player.forward);
        const Vector3 flat = Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
        const Vector3 dir = Vector3Normalize(Vector3Add(feet, Vector3Scale(flat, 5.0f)));
        const Vector3 ground = Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
        S.aim = Vector3Normalize(Vector3Subtract(ground, Vector3Add(feet, Vector3Scale(up, kSpellEyeHeightM))));
        return true;
    });
    s.step("solid: a bolt into the ground 5 m ahead", 20.0, [](ScenarioCtx& c) {
        long long ticks = 0; bool done = false;
        if (!CastAndRefund(c, "solid", ticks, done)) return false;
        if (!done) return true;
        c.lt("solid: ticks from the Cast event to the refund", (double)ticks, 30.5);
        c.eq("solid: one terrain event of the projectile core", Projectiles_Events(ProjEvent::Terrain) - S.terrain0, 1);
        S.aim = Vector3Normalize(Feet(c));   // next: straight up
        return true;
    });
    s.step("up: a bolt that meets nothing ends with its life", 30.0, [](ScenarioCtx& c) {
        long long ticks = 0; bool done = false;
        if (!CastAndRefund(c, "up", ticks, done)) return false;
        if (!done) return true;
        c.between("up: ticks from the Cast event to the refund (the bolt's life)", (double)ticks, S.life - 2.0, S.life + 2.0);
        c.eq("up: no terrain event", Projectiles_Events(ProjEvent::Terrain) - S.terrain0, 0);
        return true;
    });
}
