// magic/spell-bolt (#2767; the spell grammar #2578, phase 2 PR P4): a bolt in the game. RAYLIBGAME_MAGIC=1 and
// RAYLIBGAME_MAGIC_ALL=1. The local player holds an inscribed staff whose slot 0 is
//     Cast -> Bolt -> Burn      g1/rt,bo,bu/0.0-1,1.0-2
// and aims 1 m above the feet of a hornhide held 15 m ahead.
//   hit:  the cast costs the plan's price; a shot of the projectile core leaves (Projectiles_Count +1) and within 60 ticks of
//         the Cast event the hornhide has lost Burn's 12 (the burn status may add a little), the core counted one creature
//         event, the shot is gone and no refund came.
//   kill: the hornhide is brought down to a few health by hand; a second bolt kills it.
// Not checked here: who is credited with the kill (the local caster has no counter to read).
#include "scenario.h"
#include "animals.h"
#include "combat.h"
#include "focusbooks.h"
#include "foci.h"
#include "hotbar.h"
#include "inventory.h"
#include "magicsight.h"
#include "player.h"
#include "playersession.h"
#include "projectiles.h"
#include "skills.h"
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
const char* kProgram = "g1/rt,bo,bu/0.0-1,1.0-2";

struct St {
    uint64_t net = 0;
    Vector3 at{}, face{};
    int phase = 0;
    uint32_t seq0 = 0, book = 0;
    double full = 0.0;
    float hp0 = 0.0f;
    int shots0 = 0, creatureEvents0 = 0, mostShots = 0;
    long long castTick = -1, hitTick = -1;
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
// The player looks from the spell's eye (feet + 1.6 m) at a point 1 m above the hornhide's feet.
void Aim(ScenarioCtx& c) {
    const Vector3 feet = Feet(c);
    const Vector3 eye = Vector3Add(feet, Vector3Scale(Vector3Normalize(feet), kSpellEyeHeightM));
    const Vector3 target = Vector3Add(S.at, Vector3Scale(Vector3Normalize(S.at), 1.0f));
    player.forward = c.body->dirToWorld(Vector3Normalize(Vector3Subtract(target, eye)));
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
// 0: the deck is busy (ask again), 1: accepted, -1: refused.
int Ask(ScenarioCtx& c, const char* what) {
    const SpellCastAnswer a = SpellHost_Request(c.world, SimTick(), kSpellLocalCaster, 0, 0);
    if (a.reason == DeckReason::Busy) return 0;
    if (!c.check(std::string(what) + ": the request is accepted", a.reason == DeckReason::None, "reason " + std::to_string((int)a.reason))) { c.fail("not accepted"); return -1; }
    return 1;
}
}

SCENARIO("magic/spell-bolt") {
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
        if (!c.check("Bolt Burn compiles for a staff", plan != nullptr && !plan->steps.empty(), issues.empty() ? "" : issues[0].text)) { c.fail("no plan"); return true; }
        S.full = plan->steps[0].costTenths / 10.0;
        c.note("from the plan: the cast costs " + std::to_string(S.full) + " (spec 8.2 says 15.0)");
        PlayerSession& ses = LocalSession();
        ses.inventory.grid()[Inventory::kGrid + ses.hotbar.selected] = InvSlot{ "staff", 100, 0.0f, Focus_Record(S.book) };
        MagicSight_SetCastSlot(0);
        FillPool();
        return true;
    });
    s.step("stand", 5.0, [](ScenarioCtx& c) { return c.t >= 0.5; });
    s.step("a hornhide 15 m ahead, held in place", 5.0, [](ScenarioCtx& c) {
        Vector3 right;
        S.at = GroundAhead(c, 15.0f, right);
        S.face = right;
        const int before = Animals_Count();
        Animals_Spawn(c.world, *c.body, "hornhide", S.at, 1, false, 0.01f);
        if (!c.check("a hornhide spawned", Animals_Count() > before)) { c.fail("no hornhide"); return true; }
        S.net = Animals_NetId(Animals_Count() - 1);
        Hold();
        c.between("the hornhide's distance (m)", Vector3Distance(S.at, Feet(c)), 14.0, 16.0);
        return true;
    });
    s.step("hit: the bolt burns the hornhide", 20.0, [](ScenarioCtx& c) {
        Hold(); Aim(c);
        S.mostShots = std::max(S.mostShots, Projectiles_Count());
        if (S.phase == 0) {
            if (c.t < 0.5) return false;   // the hornhide is pinned and settled
            FillPool();
            S.seq0 = LastSeq();
            S.hp0 = Animals_HealthOf(Idx());
            S.shots0 = Projectiles_Count(); S.mostShots = S.shots0;
            S.creatureEvents0 = Projectiles_Events(ProjEvent::Creature);
            const int a = Ask(c, "hit");
            if (a < 0) return true;
            if (a == 1) S.phase = 1;
            return false;
        }
        SpellHostEvent cast;
        c.waitingFor("the Cast event");
        if (!NewEvent(S.seq0, false, cast)) return false;
        if (S.castTick < 0) {
            S.castTick = cast.tick;
            c.check("hit: a Cast event", cast.outcome == SpellCastOutcome::Cast);
            c.near("hit: spent is the plan's price", cast.spent, S.full, 0.05);
        }
        const int i = Idx();
        if (i < 0) { c.fail("hit: the hornhide is gone"); return true; }
        const float lost = S.hp0 - Animals_HealthOf(i);
        c.waitingFor("the hornhide to lose health (lost " + std::to_string(lost) + ", shots " + std::to_string(Projectiles_Count()) + ")");
        if (lost < 1.0f) {
            if (SimTick() - S.castTick > 240) { c.fail("the bolt never hurt the hornhide"); return true; }
            return false;
        }
        if (S.hitTick < 0) S.hitTick = SimTick();
        if (SimTick() - S.hitTick < 30) return false;   // a refund, if one came, would be here by now
        c.lt("hit: ticks from the Cast event to the hit", (double)(S.hitTick - S.castTick), 60.5);
        c.gt("hit: the bolt paid Arcane XP (#3675)", LocalSession().skills.xp["arcane"], 0.0);
        c.between("hit: health lost (Burn 12; the burn status may add a little)", S.hp0 - Animals_HealthOf(Idx()), 12.0 - 1e-3, 16.0);
        c.eq("hit: one creature event of the projectile core", Projectiles_Events(ProjEvent::Creature) - S.creatureEvents0, 1);
        c.gt("hit: a shot flew", S.mostShots - S.shots0, 0.5);
        c.eq("hit: the shot is gone", Projectiles_Count(), S.shots0);
        c.eq("hit: no carrier is left", SpellCarriers_Live(), 0);
        SpellHostEvent refund;
        c.check("hit: no refund", !NewEvent(S.seq0, true, refund), "reason " + std::to_string(refund.reason));
        c.note("hit: " + std::to_string(S.hitTick - S.castTick) + " ticks from the Cast event, lost " + std::to_string(lost));
        S.phase = 0; S.castTick = S.hitTick = -1;
        return true;
    });
    s.step("kill: a second bolt kills the weakened hornhide", 25.0, [](ScenarioCtx& c) {
        Hold(); Aim(c);
        if (S.phase == 0) {
            const int i = Idx();
            if (i < 0) { c.fail("kill: the hornhide is gone"); return true; }
            // Down to a few health by hand (a hit may be reduced: again until it is low enough; never a killing blow).
            const float hp = Animals_HealthOf(i);
            if (hp > 6.0f) {
                DamageEvent e;
                e.amount = std::max(0.5f, std::min(hp - 4.0f, (hp - 3.0f) * 0.5f));
                e.kind = DamageKind::Other;
                Animals_HitEvent(i, e);
                return false;
            }
            FillPool();
            S.seq0 = LastSeq();
            const int a = Ask(c, "kill");
            if (a < 0) return true;
            if (a == 1) { S.phase = 1; S.hp0 = hp; }
            return false;
        }
        SpellHostEvent cast;
        c.waitingFor("the Cast event");
        if (!NewEvent(S.seq0, false, cast)) return false;
        const int i = Idx();
        const float hp = i >= 0 ? Animals_HealthOf(i) : 0.0f;
        c.waitingFor("the hornhide to die (health " + std::to_string(hp) + ")");
        if (i >= 0 && hp > 0.0f) {
            if (SimTick() - cast.tick > 240) { c.fail("the bolt did not kill the hornhide"); return true; }
            return false;
        }
        c.check("kill: the hornhide died of the bolt", true);
        c.note("kill: from " + std::to_string(S.hp0) + " health, " + std::to_string(SimTick() - cast.tick) + " ticks after the Cast event");
        return true;
    });
}
