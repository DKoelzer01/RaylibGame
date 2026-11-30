// magic/spell-cast (#2596; the spell grammar #2578, PR F1): the local player casts the wand's starter spell (Cast -> Touch ->
// Burn, 12.0 pool, 12 heat damage) through SpellHost_Request and through the keys. RAYLIBGAME_MAGIC=1 (not MAGIC_ALL: the
// starter is always unlocked). A plain wand sits in the selected hotbar cell, the pool is 100, a hornhide is held in place 2 m
// ahead (pinned, so it stays in the 3 m + 1.5 m reach of the eye).
//   A: a request with the hornhide's NetId as hint is accepted; after the wind-up a Cast event arrives (spent 12.0), the
//      creature lost 12 health (the burn status may take a little more: 12..16), SpellHost_CastsRun rose by one.
//   B: a second request right away answers DeckReason::Busy (inside the cast delay); asking again every frame is accepted
//      no earlier than the deck's readyTick, and a second Cast event follows.
//   C: the cast key (Act::Cast, one frame of a scripted press through the real input path): one more Cast event, the pool fell.
//   D: right click (Act::Secondary, the wand selected): one more Cast event.
// Not covered (no cheap reliable assert in the harness, and no guessing one): "no ground was placed" by the right click, build
// mode (RMB then builds, no cast) and an aimed chest (RMB opens it, no cast). Both need a placed plot part and the real aim, as
// input/rmb-* does; a cast there belongs in those scenarios.
// A tick in a check is the sim tick (SimTick()); the probes assume the fixed-dt scenario run steps once a frame, so a tick
// check allows 1 tick of slack and the notes carry the exact value.
#include "scenario.h"
#include "animals.h"
#include "hotbar.h"
#include "inventory.h"
#include "magicsight.h"
#include "player.h"
#include "playerinput.h"
#include "playersession.h"
#include "simclock.h"
#include "spelldeck.h"
#include "spellhost.h"
#include "world.h"
#include <raymath.h>
#include <string>

namespace {
struct St {
    uint64_t net = 0;
    Vector3 at{}, face{};
    float hp0 = 0.0f;
    int casts0 = 0, phase = 0;
    uint32_t seq0 = 0;
    long long accepted = -1, ready = -1;
    long pressFrame = -1;
} S;

constexpr uint64_t kCastBit = 1ull << (int)Act::Cast;
constexpr uint64_t kRmbBit = 1ull << (int)Act::Secondary;

// The ground point d m ahead of the player on the flat (body-local), and the flat's right.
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
// The oldest event of the local caster newer than `after` (a cast event, or a refund one).
bool NewEvent(uint32_t after, bool refund, SpellHostEvent& out) {
    for (const SpellHostEvent& e : SpellHost_Events())
        if (e.seq > after && e.caster == kSpellLocalCaster && e.refund == refund) { out = e; return true; }
    return false;
}
void FillPool() { MagicPlayerState& m = LocalSession().magic; m.poolMax = 100.0f; m.pool = 100.0f; }
bool DeckReady() {
    const FocusDeck* d = SpellHost_Deck(kSpellLocalCaster);
    return d && !d->winding && SimTick() > d->readyTick;
}

// One scripted press of `bit`, then the wait for a Cast event. Phases: 0 wait for the deck, 1 pressed, 2 released and waiting.
bool PressAndWait(ScenarioCtx& c, uint64_t bit, const char* what) {
    Hold();
    if (S.phase == 0) {
        c.waitingFor(std::string("the deck to be ready for ") + what);
        if (!DeckReady()) return false;
        gScenarioInput = true;
        MagicSight_SetCastSlot(0);
        FillPool();
        S.seq0 = LastSeq();
        S.casts0 = SpellHost_CastsRun();
        gFakeHeld |= bit;
        S.pressFrame = c.frame;
        S.phase = 1;
        return false;
    }
    if (S.phase == 1 && c.frame > S.pressFrame) { gFakeHeld &= ~bit; S.phase = 2; }
    c.waitingFor(std::string("a Cast event from ") + what);
    SpellHostEvent e;
    if (!NewEvent(S.seq0, false, e)) return false;
    gFakeHeld &= ~bit;
    gScenarioInput = false;
    c.check(std::string(what) + ": a Cast event", e.outcome == SpellCastOutcome::Cast, "outcome " + std::to_string((int)e.outcome));
    c.near(std::string(what) + ": spent", e.spent, 12.0, 1e-3);
    c.eq(std::string(what) + ": one more cast run", SpellHost_CastsRun(), S.casts0 + 1);
    c.lt(std::string(what) + ": the pool fell", LocalSession().magic.pool, 95.0);
    c.note(std::string(what) + ": event seq " + std::to_string(e.seq) + " at tick " + std::to_string(e.tick) + ", pool now " + std::to_string(LocalSession().magic.pool));
    S.phase = 0;
    return true;
}
}

SCENARIO("magic/spell-cast") {
    s.tags = { "magic", "factory" }; // "factory": the runner scenario part that carries the magic ones
    s.world = ScenarioWorld::Sandbox;
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 90.0;

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        SpellHost_EnsureTables();
        SpellHost_Reset();
        PlayerSession& ses = LocalSession();
        ses.inventory.grid()[Inventory::kGrid + ses.hotbar.selected] = InvSlot{ "wand", 100, 0.0f };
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
        c.note("the hornhide is " + std::to_string(d) + " m from the player (feet); the eye is 1.6 m higher; reach is 3 m + 1.5 m");
        c.lt("the hornhide is within reach", d, 4.0);
        return true;
    });
    s.step("A: a request with the hornhide as hint casts Burn", 10.0, [](ScenarioCtx& c) {
        Hold();
        if (S.phase == 0) {
            FillPool();
            S.hp0 = Animals_HealthOf(Idx());
            S.casts0 = SpellHost_CastsRun();
            S.seq0 = LastSeq();
            const SpellCastAnswer a = SpellHost_Request(c.world, SimTick(), kSpellLocalCaster, 0, S.net);
            if (!c.check("A: the request is accepted", a.reason == DeckReason::None, "reason " + std::to_string((int)a.reason))) { c.fail("not accepted"); return true; }
            S.accepted = SimTick();
            c.gt("A: the wind-up (ms)", a.windupMs, 0);
            c.near("A: the wand's wind-up is 350 ms", a.windupMs, 350.0, 0.5);
            S.ready = a.windupMs; // (kept here until the event: the wind-up)
            S.phase = 1;
            return false;
        }
        c.waitingFor("the Cast event");
        SpellHostEvent e;
        if (!NewEvent(S.seq0, false, e)) return false;
        c.check("A: a Cast event", e.outcome == SpellCastOutcome::Cast, "outcome " + std::to_string((int)e.outcome));
        c.eq("A: step 0", e.step, 0);
        c.near("A: spent", e.spent, 12.0, 1e-3);
        c.near("A: the cast fires after the wind-up (ticks)", (double)(e.tick - S.accepted), (double)Deck_Ticks((int)S.ready), 1.0);
        c.eq("A: one more cast run", SpellHost_CastsRun(), S.casts0 + 1);
        const int i = Idx();
        if (!c.check("A: the hornhide is still there", i >= 0)) { c.fail("hornhide gone"); return true; }
        const float lost = S.hp0 - Animals_HealthOf(i);
        c.between("A: creature health lost (burn 12, the status may add a little)", lost, 12.0 - 1e-3, 16.0);
        c.note("A: creature health lost " + std::to_string(lost) + " (before " + std::to_string(S.hp0) + ")");
        S.phase = 0;
        return true;
    });
    s.step("B: Busy inside the delay, then accepted from readyTick", 10.0, [](ScenarioCtx& c) {
        Hold();
        if (S.phase == 0) {
            const FocusDeck* d = SpellHost_Deck(kSpellLocalCaster);
            if (!c.check("B: the local caster has a deck", d != nullptr)) { c.fail("no deck"); return true; }
            S.ready = d->readyTick;
            S.seq0 = LastSeq();
            S.casts0 = SpellHost_CastsRun();
            FillPool();
            const SpellCastAnswer a = SpellHost_Request(c.world, SimTick(), kSpellLocalCaster, 0, S.net);
            c.eq("B: right after the cast: Busy", (int)a.reason, (int)DeckReason::Busy);
            c.check("B: the delay is still running", SimTick() < S.ready, "tick " + std::to_string(SimTick()) + ", readyTick " + std::to_string(S.ready));
            S.phase = 1;
            return false;
        }
        if (S.phase == 1) {
            c.waitingFor("the deck to accept again (readyTick " + std::to_string(S.ready) + ")");
            FillPool();
            const SpellCastAnswer a = SpellHost_Request(c.world, SimTick(), kSpellLocalCaster, 0, S.net);
            if (a.reason != DeckReason::None) return false;
            S.accepted = SimTick();
            c.check("B: accepted no earlier than readyTick", S.accepted >= S.ready, "tick " + std::to_string(S.accepted) + ", readyTick " + std::to_string(S.ready));
            c.between("B: accepted within 2 ticks of readyTick", (double)(S.accepted - S.ready), 0.0, 2.0);
            S.phase = 2;
            return false;
        }
        c.waitingFor("the second Cast event");
        SpellHostEvent e;
        if (!NewEvent(S.seq0, false, e)) return false;
        c.check("B: a second Cast event", e.outcome == SpellCastOutcome::Cast);
        c.eq("B: one more cast run", SpellHost_CastsRun(), S.casts0 + 1);
        S.phase = 0;
        return true;
    });
    s.step("C: the cast key", 15.0, [](ScenarioCtx& c) { return PressAndWait(c, kCastBit, "C key"); });
    s.step("D: right click with the wand selected", 15.0, [](ScenarioCtx& c) {
        const bool done = PressAndWait(c, kRmbBit, "D right click");
        if (done) gFakeHeld &= ~(kCastBit | kRmbBit);
        return done;
    });
}
