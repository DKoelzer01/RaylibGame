// magic/spell-pulse (#2898, #2901; the spell grammar #2578, phase 3 PR 3A): a pulse in the game. RAYLIBGAME_MAGIC=1 and
// RAYLIBGAME_MAGIC_ALL=1. The local player holds an inscribed scepter whose slot 0 is
//     Cast -> Orb -> Light; pulse -> Burst -> Chill       g1/rt,ob,li,pu,br,ch/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5
// Two hornhides are held in place: A 2 m ahead and 2.5 m to the right (beside the orb's path, inside every burst's 4 m),
// D 12 m to the left (outside them). The player looks level, a little up, so the orb (2 m/s, 6 s) clears the ground.
//   pulse: the cast costs the plan's price (85.9); A is chilled four times (8 each), the hits 13 to 17 ticks apart and
//          the first 13 to 20 ticks after the Cast event; D loses nothing; four rings; the orb still flies at tick 100.
//   fade:  400 ticks after the cast no carrier is left and nothing was refunded (every pulse happened).
// Not checked here: how the orb and the rings look, a joined client, and a pulse cut short (unit tests cover the refund).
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
#include <vector>

namespace {
const char* kOrbPulse = "g1/rt,ob,li,pu,br,ch/0.0-1,1.0-2,1.1-3,3.0-4,4.0-5";
constexpr int kN = 2;   // A, D

struct St {
    uint64_t net[kN] = {};
    Vector3 at[kN] = {}, face{};
    float hp0[kN] = {};
    int phase = 0;
    uint32_t seq0 = 0, book = 0;
    double full = 0.0;
    int rings0 = 0;
    long long castTick = -1;
    float lastLost = 0.0f;
    std::vector<long long> hitTicks;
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
void Aim(ScenarioCtx& c) {
    const Vector3 up = Vector3Normalize(Feet(c));
    player.forward = c.body->dirToWorld(Vector3Normalize(Vector3Add(S.face, Vector3Scale(up, 0.15f))));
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

SCENARIO("magic/spell-pulse") {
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
        S.full = Inscribe(c, kOrbPulse, 0, "Orb Light, pulse Burst Chill");
        if (S.full < 0.0) { c.fail("no plan"); return true; }
        c.near("the plan's price (135 + 4 x 181 tenths)", S.full, 85.9, 0.05);
        PlayerSession& ses = LocalSession();
        ses.inventory.grid()[Inventory::kGrid + ses.hotbar.selected] = InvSlot{ "scepter", 100, 0.0f, Focus_Record(S.book) };
        MagicSight_SetCastSlot(0);
        FillPool();
        return true;
    });
    s.step("stand", 5.0, [](ScenarioCtx& c) { return c.t >= 0.5; });
    s.step("two hornhides", 5.0, [](ScenarioCtx& c) {
        Vector3 flat;
        S.at[0] = GroundAt(c, 2.0f, 2.5f, flat);
        S.at[1] = GroundAt(c, 2.0f, -12.0f, flat);
        S.face = flat;
        for (int k = 0; k < kN; ++k) {
            const int before = Animals_Count();
            Animals_Spawn(c.world, *c.body, "hornhide", S.at[k], 1, false, 0.01f);
            if (!c.check("hornhide " + std::to_string(k) + " spawned", Animals_Count() == before + 1)) { c.fail("no hornhide"); return true; }
            S.net[k] = Animals_NetId(Animals_Count() - 1);
        }
        Hold();
        c.between("A's distance (m)", Vector3Distance(S.at[0], Feet(c)), 2.5, 4.0);
        c.gt("D is far (m)", Vector3Distance(S.at[1], Feet(c)), 10.0);
        return true;
    });
    s.step("pulse: the orb's four bursts chill A fifteen ticks apart", 30.0, [](ScenarioCtx& c) {
        Hold(); Aim(c);
        if (S.phase == 0) {
            if (c.t < 0.5) return false;   // the hornhides are pinned and settled
            FillPool();
            S.seq0 = LastSeq();
            for (int k = 0; k < kN; ++k) S.hp0[k] = Animals_HealthOf(Idx(k));
            S.rings0 = SpellFx_RingsMade();
            S.lastLost = 0.0f;
            S.hitTicks.clear();
            const int a = Ask(c, "pulse", 0);
            if (a < 0) return true;
            if (a == 1) S.phase = 1;
            return false;
        }
        SpellHostEvent cast;
        c.waitingFor("the Cast event");
        if (!NewEvent(S.seq0, false, cast)) return false;
        if (S.castTick < 0) {
            S.castTick = cast.tick;
            c.check("pulse: a Cast event", cast.outcome == SpellCastOutcome::Cast);
            c.near("pulse: spent is the plan's price", cast.spent, S.full, 0.05);
        }
        for (int k = 0; k < kN; ++k) if (Idx(k) < 0) { c.fail("pulse: hornhide " + std::to_string(k) + " is gone"); return true; }
        // Every call: track Lost(0) changes >= 7.0f
        if (Lost(0) - S.lastLost >= 7.0f) S.hitTicks.push_back(SimTick());
        S.lastLost = Lost(0);
        if (SimTick() - S.castTick < 100) return false;
        // Once: verify the four bursts
        c.eq("pulse: A was chilled four times", (int)S.hitTicks.size(), 4);
        if ((int)S.hitTicks.size() == 4) {
            c.between("pulse: the first burst, ticks after the Cast event", (double)(S.hitTicks[0] - S.castTick), 13.0, 20.0);
            for (int i = 1; i < 4; ++i)
                c.between("pulse: ticks between bursts", (double)(S.hitTicks[i] - S.hitTicks[i-1]), 13.0, 17.0);
        }
        c.between("pulse: A lost four Chills of 8", Lost(0), 32.0 - 1e-3, 38.0);
        c.lt("pulse: D, 12 m to the side, lost nothing", Lost(1), 0.01);
        c.eq("pulse: four rings were started", SpellFx_RingsMade() - S.rings0, 4);
        c.eq("pulse: the orb still flies", SpellCarriers_Live(), 1);
        std::string ticks;
        for (long long t : S.hitTicks) ticks += (ticks.empty() ? "" : ", ") + std::to_string(t - S.castTick);
        c.note("pulse: bursts at ticks " + ticks + " after the Cast event; A lost " + std::to_string(Lost(0)) + ", D lost " + std::to_string(Lost(1)));
        S.phase = 0;
        return true;
    });
    s.step("the orb fades after its 6 s and nothing is refunded", 20.0, [](ScenarioCtx& c) {
        Hold();
        if (SimTick() - S.castTick < 400) return false;
        c.eq("no carrier is left", SpellCarriers_Live(), 0);
        SpellHostEvent refund;
        c.check("no refund: every pulse happened", !NewEvent(S.seq0, true, refund), "reason " + std::to_string(refund.reason));
        return true;
    });
}
