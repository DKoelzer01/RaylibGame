// magic/spell-bounce (#2786, #2899; the spell grammar #2578): a Bounce + each_bounce bolt bounces off terrain once; the
// payload (Self Heal +25 on the caster) fires once per bounce; the bounce that never came is refunded at life end.
// RAYLIBGAME_MAGIC=1 and RAYLIBGAME_MAGIC_ALL=1. The local player holds an inscribed staff whose slot 0 is
//     Cast -> Bounce -> Bolt -> Burn; Bolt -each bounce-> Self -> Heal      g1/rt,bn,bo,bu,eb,se,he/0.0-1,1.0-2,2.0-3,2.1-4,4.0-5,5.0-6
// The player aims 39 deg down at the ground 2 m ahead. One terrain bounce is expected about 7 ticks after launch; the rise
// outlasts the bolt's 180-tick life.
//   bounce: the cast costs the plan's price. Within 120 ticks of the Cast event health reaches at least hp0 + 24 (Heal 25:
//           spelleffects.cpp:52,92), before the life end; health is below hp0 + 40 (one payload, not two) and the bolt is
//           still flying. A refund event with reason kRefundBranch gives back the bounce that never came. Afterwards no
//           carrier is left, the shot is gone, and no second payload ever came.
// A kRefundEnded refund may also arrive at life end; its absence is not asserted.
// Not checked here: which creature or terrain part the bolt bounced off (terrain is expected in a sandbox).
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
#include "spellrun.h"
#include "spellworld.h"
#include "survival.h"
#include "tome.h"
#include "world.h"
#include <algorithm>
#include <memory>
#include <raymath.h>
#include <string>

namespace {
const char* kProgram = "g1/rt,bn,bo,bu,eb,se,he/0.0-1,1.0-2,2.0-3,2.1-4,4.0-5,5.0-6";

struct St {
    Vector3 at{}, face{};
    int phase = 0;
    uint32_t seq0 = 0, book = 0;
    double full = 0.0;
    float hp0 = 0.0f;
    int shots0 = 0;
    long long castTick = -1, refundTick = -1;
} S;

Vector3 Feet(ScenarioCtx& c) { return c.body->toLocalD(player.position).toFloat(); }
Vector3 GroundAhead(ScenarioCtx& c, float d, Vector3& right) {
    const Vector3 feet = Feet(c);
    const Vector3 up = Vector3Normalize(feet);
    const Vector3 f = c.body->dirToLocal(player.forward);
    const Vector3 flat = Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
    right = Vector3Normalize(Vector3CrossProduct(flat, up));
    const Vector3 dir = Vector3Normalize(Vector3Add(feet, Vector3Scale(flat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
// The player looks from the spell's eye (feet + 1.6 m) down at the point S.at.
void Aim(ScenarioCtx& c) {
    const Vector3 feet = Feet(c);
    const Vector3 eye = Vector3Add(feet, Vector3Scale(Vector3Normalize(feet), kSpellEyeHeightM));
    player.forward = c.body->dirToWorld(Vector3Normalize(Vector3Subtract(S.at, eye)));
}
uint32_t LastSeq() { const auto& e = SpellHost_Events(); return e.empty() ? 0u : e.back().seq; }
bool NewEvent(uint32_t after, bool refund, SpellHostEvent& out) {
    for (const SpellHostEvent& e : SpellHost_Events())
        if (e.seq > after && e.caster == kSpellLocalCaster && e.refund == refund) { out = e; return true; }
    return false;
}
void FillPool() { MagicPlayerState& m = LocalSession().magic; m.poolMax = 100.0f; m.pool = 100.0f; }
// 0: the deck is busy (ask again), 1: accepted, -1: refused.
int Ask(ScenarioCtx& c, const char* what) {
    const SpellCastAnswer a = SpellHost_Request(c.world, SimTick(), kSpellLocalCaster, 0, 0);
    if (a.reason == DeckReason::Busy) return 0;
    if (!c.check(std::string(what) + ": the request is accepted", a.reason == DeckReason::None, "reason " + std::to_string((int)a.reason))) { c.fail("not accepted"); return -1; }
    return 1;
}
}

SCENARIO("magic/spell-bounce") {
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
        if (!c.check("Bounce Bolt Burn; each bounce Self Heal compiles for a staff", plan != nullptr && !plan->steps.empty(), issues.empty() ? "" : issues[0].text)) { c.fail("no plan"); return true; }
        S.full = plan->steps[0].costTenths / 10.0;
        c.note("from the plan: the cast costs " + std::to_string(S.full));
        PlayerSession& ses = LocalSession();
        ses.inventory.grid()[Inventory::kGrid + ses.hotbar.selected] = InvSlot{ "staff", 100, 0.0f, Focus_Record(S.book) };
        MagicSight_SetCastSlot(0);
        FillPool();
        return true;
    });
    s.step("stand", 5.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        survival.health = 40.0f;
        return true;
    });
    s.step("bounce: one bounce releases the payload, the rest is refunded", 25.0, [](ScenarioCtx& c) {
        S.at = GroundAhead(c, 2.0f, S.face);
        Aim(c);
        if (S.phase == 0) {
            if (c.t < 0.5) return false;
            FillPool();
            S.hp0 = survival.health;
            S.shots0 = Projectiles_Count();
            S.seq0 = LastSeq();
            const int a = Ask(c, "bounce");
            if (a < 0) return true;
            if (a == 1) S.phase = 1;
            return false;
        }
        SpellHostEvent cast;
        c.waitingFor("the Cast event");
        if (!NewEvent(S.seq0, false, cast)) return false;
        if (S.castTick < 0) {
            S.castTick = cast.tick;
            c.check("bounce: a Cast event", cast.outcome == SpellCastOutcome::Cast);
            c.near("bounce: spent is the plan's price", cast.spent, S.full, 0.05);
        }
        c.waitingFor("health to reach at least hp0 + 24 (lost " + std::to_string(survival.health - S.hp0) + ")");
        if (survival.health < S.hp0 + 24.0f) {
            if (SimTick() - S.castTick > 150) { c.fail("the bolt never bounced (no payload)"); return true; }
            return false;
        }
        if (S.phase != 2) {
            S.phase = 2;
            c.check("the payload came on the bounce, not at life end", SimTick() - S.castTick < 120);
            c.lt("one payload, not two", survival.health, S.hp0 + 40.0f);
            c.eq("the bolt bounced and is still flying", SpellCarriers_Live(), 1);
        }
        for (const SpellHostEvent& e : SpellHost_Events())
            if (e.seq > S.seq0 && e.caster == kSpellLocalCaster && e.refund && e.reason == kRefundBranch) {
                S.refundTick = e.tick;
                break;
            }
        if (S.refundTick < 0) {
            c.waitingFor("the branch refund");
            return false;
        }
        c.eq("no carrier is left", SpellCarriers_Live(), 0);
        c.eq("the shot is gone", Projectiles_Count(), S.shots0);
        c.lt("no second payload ever came", survival.health, S.hp0 + 40.0f);
        c.note("bounce: payload and refund " + std::to_string(S.refundTick - S.castTick) + " ticks after the Cast event; health now " + std::to_string(survival.health));
        return true;
    });
}
