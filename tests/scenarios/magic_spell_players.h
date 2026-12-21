#pragma once

// (#2820; the spell grammar #2578, phase 2 PR P6) The rig of magic/spell-heal-other and magic/spell-pvp: the game hosts, bob
// joins as a client in this process, and the host's own player casts from an inscribed staff at bob, whom the server holds in
// place ahead of it. A scenario's client sends no input, so everything about bob is the server's copy (Host_SpellCaster);
// "the client's side" is what bob's NetClient heard (Vitals, Damage, SpellFx).
#include "scenario.h"
#include "animals.h"
#include "focusbooks.h"
#include "foci.h"
#include "hostserver.h"
#include "hotbar.h"
#include "inventory.h"
#include "magic.h"
#include "magicsight.h"
#include "netclient.h"
#include "netproto.h"
#include "net.h"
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
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <memory>
#include <string>
#include <thread>

namespace spellplayers {
struct Rig {
    NetClient bob;
    double t0 = 0.0, castAt = -1.0;
    bool skip = false;
    Vector3 flat{};             // the heading bob is placed along (body-local, level), taken once
    Vector3 bobAt{};            // where the server holds bob (body-local feet)
    int phase = 0, teleports = 0;
    uint32_t seq0 = 0;
    float hp0 = 0.0f, hostHp0 = 0.0f;
    int playerEvents0 = 0, terrainEvents0 = 0, fx0 = 0, damage0 = 0;
};
inline Rig R;

// A frame at most every 1/60 s of wall time (as net/magic-state: a client polled thousands of times a second floods).
inline void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
inline void Update() { RealTime(); if (R.bob.state != NetClient::State::Idle) NetClient_Update(R.bob); }
inline uint32_t Bob() { return R.bob.welcome.session; }
inline Vector3 Feet(ScenarioCtx& c) { return c.body->toLocalD(player.position).toFloat(); }
inline SurvivalState* BobSurvival() { HostSpellCaster h; return Host_SpellCaster(Bob(), h) ? h.survival : nullptr; }
inline float BobHealth() { const SurvivalState* s = BobSurvival(); return s ? s->health : -1.0f; }

// "bob joins": true when he is in (or the build cannot listen: R.skip, one passing SKIP check).
inline bool Join(ScenarioCtx& c, int port) {
    c.waitingFor("an idle world");
    if (c.T < 1.0 || !WorldIdle()) return false;
    if (!Host_Listening()) { // (the harness has no SKIP verdict: one passing check, said plainly)
        c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
        R.skip = true; return true;
    }
    if (R.bob.state == NetClient::State::Idle) {
        c.check("magic is on", Magic_Enabled());
        NetClient_Connect(R.bob, TextFormat("127.0.0.1:%d", port), "bob");
        R.t0 = c.clock;
    }
    Update();
    c.waitingFor(TextFormat("bob %s", NetClient_StateName(R.bob.state)));
    if (R.bob.state != NetClient::State::Joined) {
        if (c.clock - R.t0 > 30.0) c.fail("bob not joined after 30 s");
        return false;
    }
    return true;
}

// The host's own player on the ground at the spawn, a fresh cast host, and the heading bob will stand along.
inline void Stand(ScenarioCtx& c) {
    player.flyMode = false;
    player.spawnOn(c.world, *c.body, c.spawnDirWorld());
    SpellHost_EnsureTables();
    SpellHost_Reset();
    const Vector3 feet = Feet(c);
    const Vector3 up = Vector3Normalize(feet);
    const Vector3 f = c.body->dirToLocal(player.forward);
    Vector3 flat = Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up)));
    if (Vector3Length(flat) < 0.1f) flat = Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 });
    R.flat = Vector3Normalize(flat);
}
// The spot on the ground d m ahead of the host's player along the heading.
inline Vector3 Ahead(ScenarioCtx& c, float d) {
    const Vector3 dir = Vector3Normalize(Vector3Add(Feet(c), Vector3Scale(R.flat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
// The server holds bob at R.bobAt, on foot (put back when he is more than 0.25 m off). False: the server has no such player.
inline bool Place(ScenarioCtx& c) {
    uint64_t body = 0; DVec3 feet;
    if (!Host_PlayerLocal(c.world, Bob(), body, feet)) return false;
    HostSpellCaster h;
    if (Host_SpellCaster(Bob(), h) && h.player) h.player->flyMode = false;
    if (body != c.body->netId || Vector3Distance(feet.toFloat(), R.bobAt) > 0.25f) {
        Host_TeleportPlayer(c.world, Bob(), c.body->netId, DVec3(R.bobAt), false);
        ++R.teleports;
    }
    return true;
}
// How far the creatures' and the projectile core's list (gAnimalTargets) has bob from where the server holds him; -1: not listed.
inline float ListedOff() {
    for (const AnimalTarget& t : gAnimalTargets) if (t.session == Bob()) return t.vulnerable ? Vector3Distance(t.local, R.bobAt) : -2.0f;
    return -1.0f;
}
// The host's player looks from the spell's eye (feet + 1.6 m) at a body-local point.
inline void AimAt(ScenarioCtx& c, Vector3 point) {
    const Vector3 feet = Feet(c);
    const Vector3 eye = Vector3Add(feet, Vector3Scale(Vector3Normalize(feet), kSpellEyeHeightM));
    player.forward = c.body->dirToWorld(Vector3Normalize(Vector3Subtract(point, eye)));
}
inline void AimAtBob(ScenarioCtx& c) { AimAt(c, Vector3Add(R.bobAt, Vector3Scale(Vector3Normalize(R.bobAt), 1.0f))); }   // 1 m above his feet

// A new book whose slot 0 is `program`; price: what its one step costs on a staff. 0: it does not parse or compile.
inline uint32_t Book(ScenarioCtx& c, const char* name, const char* program, double& price) {
    SpellGraph g; std::string err;
    if (!c.check(std::string(name) + " parses", SpellGraph_Parse(program, g, &err), err)) return 0;
    const std::string canon = SpellGraph_Text(g);
    const uint32_t book = FocusBooks_New();
    c.check(std::string(name) + " is stored in slot 0 of a new book", FocusBooks_Set(book, 0, canon));
    std::vector<SpellIssue> issues;
    const std::shared_ptr<const SpellPlan> plan = SpellPlans_Get(Foci_Find("staff"), canon, TomeState{}, true, &issues);
    if (!c.check(std::string(name) + " compiles for a staff", plan != nullptr && !plan->steps.empty(), issues.empty() ? "" : issues[0].text)) return 0;
    price = plan->steps[0].costTenths / 10.0;
    return book;
}
// The host's player holds a staff inscribed with that book, a full pool of 100.
inline void Hold(uint32_t book) {
    PlayerSession& ses = LocalSession();
    ses.inventory.grid()[Inventory::kGrid + ses.hotbar.selected] = InvSlot{ "staff", 100, 0.0f, Focus_Record(book) };
    MagicSight_SetCastSlot(0);
    ses.magic.poolMax = 100.0f; ses.magic.pool = 100.0f;
}
inline uint32_t LastSeq() { const auto& e = SpellHost_Events(); return e.empty() ? 0u : e.back().seq; }
inline bool NewEvent(uint32_t after, bool refund, SpellHostEvent& out) {
    for (const SpellHostEvent& e : SpellHost_Events())
        if (e.seq > after && e.caster == kSpellLocalCaster && e.refund == refund) { out = e; return true; }
    return false;
}
// One cast of `book` by the host's player at what it aims at now. 0: not yet (settling, the deck busy, the wind-up), 1: the Cast
// event came (R.castAt: when; R.hp0 and the counters: as they were at the request), -1: refused (failed).
inline int Cast(ScenarioCtx& c, const std::string& what, uint32_t book, double price) {
    if (R.phase == 0) {
        if (c.t < 0.7) return 0;   // bob is placed and the aim taken
        Hold(book);
        R.seq0 = LastSeq();
        R.hp0 = BobHealth(); R.hostHp0 = LocalSession().survival.health;
        R.playerEvents0 = Projectiles_Events(ProjEvent::Player); R.terrainEvents0 = Projectiles_Events(ProjEvent::Terrain);
        R.fx0 = R.bob.spellFxMsgs; R.damage0 = R.bob.damageTaken;
        const SpellCastAnswer a = SpellHost_Request(c.world, SimTick(), kSpellLocalCaster, 0, 0);
        if (a.reason == DeckReason::Busy) return 0;
        if (!c.check(what + ": the request is accepted", a.reason == DeckReason::None, "reason " + std::to_string((int)a.reason))) { c.fail("not accepted"); return -1; }
        R.phase = 1;
        return 0;
    }
    SpellHostEvent cast;
    c.waitingFor("the Cast event");
    if (!NewEvent(R.seq0, false, cast)) return 0;
    if (R.castAt < 0.0) {
        R.castAt = c.t; // sim seconds since the step began: c.clock freezes while the sim keeps advancing in a realTime scenario (#4825)
        c.check(what + ": a Cast event", cast.outcome == SpellCastOutcome::Cast, "outcome " + std::to_string((int)cast.outcome));
        c.near(what + ": spent is the plan's price", cast.spent, price, 0.05);
    }
    return 1;
}
inline bool Refunded(int& reason) { SpellHostEvent e; if (!NewEvent(R.seq0, true, e)) return false; reason = e.reason; return true; }
inline void Done() { R.phase = 0; R.castAt = -1.0; }
}
