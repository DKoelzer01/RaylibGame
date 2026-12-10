// magic/spell-burst (#2808; the spell grammar #2578, phase 2 PR P5): a burst in the game. RAYLIBGAME_MAGIC=1 and
// RAYLIBGAME_MAGIC_ALL=1. The local player holds an inscribed scepter whose slot 0 is
//     Cast -> Bolt -> Burn; on hit -> Burst -> Chill      g1/rt,bo,bu,oh,br,ch/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5
// and whose slot 1 is a burst cast directly (a nova round the caster)
//     Cast -> Burst -> Burn                               g1/rt,br,bu/0.0-1,1.0-2
// Four hornhides are held in place: A 12 m ahead, B and C 1.5 m to its right and left (inside the burst's 4 m), D 10 m
// further (outside it). The player aims 1 m above A's feet.
//   burst: the cast costs the plan's price; the bolt burns A (12) and the burst from the hit chills A, B and C (8 each); D
//          loses nothing; one ring was started (SpellFx kind 2, shown here and sent to joined players); no refund.
//   nova:  slot 1 with nothing within 4 m of the caster: the cast is paid, nobody is hurt, a ring is still shown, no refund
//          (an empty burst is not a miss).
// Not checked here: that a joined client receives and draws the ring (no join in this scenario), and how the ring looks.
#include "scenario.h"
#include "animals.h"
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
#include "spellfx.h"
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
const char* kBoltBurst = "g1/rt,bo,bu,oh,br,ch/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5";
const char* kNova = "g1/rt,br,bu/0.0-1,1.0-2";
constexpr int kN = 4;   // A, B, C, D

struct St {
    uint64_t net[kN] = {};
    Vector3 at[kN] = {}, face{};
    float hp0[kN] = {};
    int phase = 0;
    uint32_t seq0 = 0, book = 0;
    double full = 0.0, novaFull = 0.0;
    int creatureEvents0 = 0, rings0 = 0;
    long long castTick = -1, hitTick = -1;
} S;

Vector3 Feet(ScenarioCtx& c) { return c.body->toLocalD(player.position).toFloat(); }
Vector3 OnGround(ScenarioCtx& c, Vector3 local) {
    const Vector3 dir = Vector3Normalize(local);
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
// The ground `ahead` m in front of the player and `side` m to its right; flat: the level direction the player faces.
Vector3 GroundAt(ScenarioCtx& c, float ahead, float side, Vector3& flat) {
    const Vector3 feet = Feet(c);
    const Vector3 up = Vector3Normalize(feet);
    const Vector3 f = c.body->dirToLocal(player.forward);
    flat = Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
    const Vector3 right = Vector3Normalize(Vector3CrossProduct(flat, up));
    return OnGround(c, Vector3Add(feet, Vector3Add(Vector3Scale(flat, ahead), Vector3Scale(right, side))));
}
// The player looks from the spell's eye (feet + 1.6 m) at a point 1 m above A's feet.
void Aim(ScenarioCtx& c) {
    const Vector3 feet = Feet(c);
    const Vector3 eye = Vector3Add(feet, Vector3Scale(Vector3Normalize(feet), kSpellEyeHeightM));
    const Vector3 target = Vector3Add(S.at[0], Vector3Scale(Vector3Normalize(S.at[0]), 1.0f));
    player.forward = c.body->dirToWorld(Vector3Normalize(Vector3Subtract(target, eye)));
}
int Idx(int k) { return S.net[k] ? Animals_FindNet(S.net[k]) : -1; }
void Hold() { for (int k = 0; k < kN; ++k) { const int i = Idx(k); if (i >= 0) Animals_TestPin(i, S.at[k], S.face); } }
float Lost(int k) { const int i = Idx(k); return i >= 0 ? S.hp0[k] - Animals_HealthOf(i) : 1e9f; }
uint32_t LastSeq() { const auto& e = SpellHost_Events(); return e.empty() ? 0u : e.back().seq; }
bool NewEvent(uint32_t after, bool refund, SpellHostEvent& out) {
    for (const SpellHostEvent& e : SpellHost_Events())
        if (e.seq > after && e.caster == kSpellLocalCaster && e.refund == refund) { out = e; return true; }
    return false;
}
void FillPool() { MagicPlayerState& m = LocalSession().magic; m.poolMax = 100.0f; m.pool = 100.0f; }
// 0: the deck is busy (ask again), 1: accepted, -1: refused.
int Ask(ScenarioCtx& c, const char* what, int slot) {
    const SpellCastAnswer a = SpellHost_Request(c.world, SimTick(), kSpellLocalCaster, slot, 0);
    if (a.reason == DeckReason::Busy) return 0;
    if (!c.check(std::string(what) + ": the request is accepted", a.reason == DeckReason::None, "reason " + std::to_string((int)a.reason))) { c.fail("not accepted"); return -1; }
    return 1;
}
// Parses `program`, stores it in `slot` of the book and returns the price of its first step on a scepter (-1: failed).
double Inscribe(ScenarioCtx& c, const char* program, int slot, const char* what) {
    SpellGraph g;
    std::string err;
    if (!c.check(std::string(what) + ": the program parses", SpellGraph_Parse(program, g, &err), err)) return -1.0;
    const std::string canon = SpellGraph_Text(g);
    c.check(std::string(what) + ": stored in slot " + std::to_string(slot), FocusBooks_Set(S.book, slot, canon));
    std::vector<SpellIssue> issues;
    const std::shared_ptr<const SpellPlan> plan = SpellPlans_Get(Foci_Find("scepter"), canon, TomeState{}, true, &issues);
    if (!c.check(std::string(what) + ": compiles for a scepter", plan != nullptr && !plan->steps.empty(), issues.empty() ? "" : issues[0].text)) return -1.0;
    return plan->steps[0].costTenths / 10.0;
}
}

SCENARIO("magic/spell-burst") {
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
        S.book = FocusBooks_New();
        S.full = Inscribe(c, kBoltBurst, 0, "Bolt Burn, on hit Burst Chill");
        S.novaFull = Inscribe(c, kNova, 1, "Burst Burn");
        if (S.full < 0.0 || S.novaFull < 0.0) { c.fail("no plan"); return true; }
        c.near("the plan's price is the spec's (8.2: 150 + 181 tenths)", S.full, 33.1, 0.05);
        c.near("a direct burst's price (spec 3: 165 tenths)", S.novaFull, 16.5, 0.05);
        PlayerSession& ses = LocalSession();
        ses.inventory.grid()[Inventory::kGrid + ses.hotbar.selected] = InvSlot{ "scepter", 100, 0.0f, Focus_Record(S.book) };
        MagicSight_SetCastSlot(0);
        FillPool();
        return true;
    });
    s.step("stand", 5.0, [](ScenarioCtx& c) { return c.t >= 0.5; });
    s.step("four hornhides, held in place: three together 12 m ahead, one 10 m further", 5.0, [](ScenarioCtx& c) {
        Vector3 flat;
        S.at[0] = GroundAt(c, 12.0f, 0.0f, flat);
        S.at[1] = GroundAt(c, 12.0f, 1.5f, flat);
        S.at[2] = GroundAt(c, 12.0f, -1.5f, flat);
        S.at[3] = GroundAt(c, 22.0f, 0.0f, flat);
        S.face = flat;   // lengthwise along the view: the narrow side to the bolt, so it meets A and not a neighbour
        for (int k = 0; k < kN; ++k) {
            const int before = Animals_Count();
            Animals_Spawn(c.world, *c.body, "hornhide", S.at[k], 1, false, 0.01f);
            if (!c.check("hornhide " + std::to_string(k) + " spawned", Animals_Count() == before + 1)) { c.fail("no hornhide"); return true; }
            S.net[k] = Animals_NetId(Animals_Count() - 1);
        }
        Hold();
        c.between("A's distance (m)", Vector3Distance(S.at[0], Feet(c)), 11.0, 13.0);
        c.lt("B is within 3 m of A", Vector3Distance(S.at[1], S.at[0]), 3.0);
        c.lt("C is within 3 m of A", Vector3Distance(S.at[2], S.at[0]), 3.0);
        c.between("B to C (m): three within 3 m of each other", Vector3Distance(S.at[1], S.at[2]), 2.0, 3.2);
        c.gt("D is well outside the burst (m from A)", Vector3Distance(S.at[3], S.at[0]), 8.0);
        return true;
    });
    s.step("burst: the bolt burns A and the burst chills A, B and C", 25.0, [](ScenarioCtx& c) {
        Hold(); Aim(c);
        if (S.phase == 0) {
            if (c.t < 0.5) return false;   // the hornhides are pinned and settled
            FillPool();
            S.seq0 = LastSeq();
            for (int k = 0; k < kN; ++k) S.hp0[k] = Animals_HealthOf(Idx(k));
            S.creatureEvents0 = Projectiles_Events(ProjEvent::Creature);
            S.rings0 = SpellFx_RingsMade();
            const int a = Ask(c, "burst", 0);
            if (a < 0) return true;
            if (a == 1) S.phase = 1;
            return false;
        }
        SpellHostEvent cast;
        c.waitingFor("the Cast event");
        if (!NewEvent(S.seq0, false, cast)) return false;
        if (S.castTick < 0) {
            S.castTick = cast.tick;
            c.check("burst: a Cast event", cast.outcome == SpellCastOutcome::Cast);
            c.near("burst: spent is the plan's price", cast.spent, S.full, 0.05);
        }
        for (int k = 0; k < kN; ++k) if (Idx(k) < 0) { c.fail("burst: hornhide " + std::to_string(k) + " is gone"); return true; }
        c.waitingFor("A to lose health (lost " + std::to_string(Lost(0)) + ", shots " + std::to_string(Projectiles_Count()) + ")");
        if (Lost(0) < 1.0f) {
            if (SimTick() - S.castTick > 240) { c.fail("the bolt never hurt A"); return true; }
            return false;
        }
        if (S.hitTick < 0) {
            S.hitTick = SimTick();
            // The hit tick, or the one after: Burn and the burst's Chill land in the same step of the cast host.
            c.note("burst: on the hit tick A lost " + std::to_string(Lost(0)) + ", B " + std::to_string(Lost(1)) + ", C " + std::to_string(Lost(2)));
        }
        if (SimTick() - S.hitTick < 30) return false;   // a refund, if one came, would be here by now
        c.lt("burst: ticks from the Cast event to the hit", (double)(S.hitTick - S.castTick), 60.5);
        c.between("burst: A lost Burn 12 and Chill 8 (the burn status may add a little)", Lost(0), 20.0 - 1e-3, 26.0);
        c.between("burst: B lost Chill 8", Lost(1), 8.0 - 1e-3, 10.0);
        c.between("burst: C lost Chill 8", Lost(2), 8.0 - 1e-3, 10.0);
        c.lt("burst: D, 10 m further, lost nothing", Lost(3), 0.01);
        c.eq("burst: one creature event of the projectile core (the bolt met A)", Projectiles_Events(ProjEvent::Creature) - S.creatureEvents0, 1);
        c.eq("burst: one ring was started", SpellFx_RingsMade() - S.rings0, 1);
        c.eq("burst: no carrier is left", SpellCarriers_Live(), 0);
        SpellHostEvent refund;
        c.check("burst: no refund", !NewEvent(S.seq0, true, refund), "reason " + std::to_string(refund.reason));
        c.note("burst: " + std::to_string(S.hitTick - S.castTick) + " ticks from the Cast event; lost A " + std::to_string(Lost(0)) + ", B " +
               std::to_string(Lost(1)) + ", C " + std::to_string(Lost(2)) + ", D " + std::to_string(Lost(3)));
        S.phase = 0; S.castTick = S.hitTick = -1;
        return true;
    });
    s.step("nova: a direct burst with nothing near pays, hurts nobody and still shows its ring", 25.0, [](ScenarioCtx& c) {
        Hold(); Aim(c);
        if (S.phase == 0) {
            FillPool();
            MagicSight_SetCastSlot(1);
            S.seq0 = LastSeq();
            for (int k = 0; k < kN; ++k) S.hp0[k] = Animals_HealthOf(Idx(k));
            S.rings0 = SpellFx_RingsMade();
            const int a = Ask(c, "nova", 1);
            if (a < 0) return true;
            if (a == 1) S.phase = 1;
            return false;
        }
        SpellHostEvent cast;
        c.waitingFor("the Cast event");
        if (!NewEvent(S.seq0, false, cast)) return false;
        if (S.castTick < 0) {
            S.castTick = cast.tick;
            c.check("nova: a Cast event", cast.outcome == SpellCastOutcome::Cast);
            c.near("nova: spent is the plan's price", cast.spent, S.novaFull, 0.05);
        }
        if (SimTick() - S.castTick < 30) return false;
        c.eq("nova: one ring was started", SpellFx_RingsMade() - S.rings0, 1);
        c.eq("nova: nothing flew", SpellCarriers_Live(), 0);
        for (int k = 1; k < kN; ++k) c.lt("nova: hornhide " + std::to_string(k) + ", over 4 m away, lost nothing", Lost(k), 0.01);
        SpellHostEvent refund;
        c.check("nova: no refund (an empty burst is not a miss)", !NewEvent(S.seq0, true, refund), "reason " + std::to_string(refund.reason));
        return true;
    });
}
