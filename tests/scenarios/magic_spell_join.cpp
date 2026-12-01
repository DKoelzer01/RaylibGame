// magic/spell-join (#2597; the spell grammar #2578, PR F2): a joined player's spell is the server's. The game hosts (--host; needs
// a GameNetworkingSockets build, else one SKIP check passes) with RAYLIBGAME_MAGIC=1 and RAYLIBGAME_MAGIC_ALL=1; bob joins in this
// process. The host gives bob a plain wand (his loadout holds it) and a pool of 100, and pins a hornhide 2 m from where the server
// has him.
//   A: bob casts slot 0 (the starter: Touch -> Burn) through NetClient_Cast with the hornhide as hint. The gate lets one request
//      out (a second call in the wind-up sends nothing). He hears WindupStarted (the wand's 350 ms), then Cast (12.0 spent) with
//      his request's seq; the hornhide lost 12..16 health on the host; he hears a SpellFx Deliver "bu" on the hornhide; his pool
//      as his client has it matches the server's within 0.5 s of the Cast (a MagicState sent at once), and nothing is pending.
//   B: 30 raw CastRequests in one frame (below the gate): at most 12 reach the spell host, the rest are NetGuard drops, nobody is
//      kicked, exactly one cast lands (the others answer Busy).
//   C: a request with slot 6 never parses: a NetGuard drop, not a cast request.
//   D: bob leaves: his deck is dropped on the host.
// The client runs in this process, so creatures are the host's own: "both sides agree on the creature's health" is checked as
// the host's health and the SpellFx the client heard for that creature, not as two copies of the creature.
#include "scenario.h"
#include "animals.h"
#include "hostserver.h"
#include "magic.h"
#include "netclient.h"
#include "netproto.h"
#include "net.h"
#include "simclock.h"
#include "spellhost.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time (as net/magic-state: a client polled thousands of times a second floods).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27961;
struct State {
    NetClient bob;
    double t0 = 0.0, castAt = -1.0;
    bool skip = false;
    uint64_t net = 0;
    Vector3 at{}, face{};
    float hp0 = 0.0f;
    uint32_t seq = 0;
    int results0 = 0, fx0 = 0, states0 = 0, casts0 = 0;
    int requests0 = 0, refused0 = 0, dropped0 = 0, kicks0 = 0;
    bool sawWindup = false, sent = false;
    int windupMs = 0;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void Update() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); }
uint32_t Bob() { return S.bob.welcome.session; }
int Idx() { return S.net ? Animals_FindNet(S.net) : -1; }
void Pin() { if (Idx() >= 0) Animals_TestPin(Idx(), S.at, S.face); }
float HostPool() { HostSpellCaster h; return Host_SpellCaster(Bob(), h) && h.magic ? h.magic->pool : -1.0f; }
}

SCENARIO("magic/spell-join") {
    s.tags = { "magic", "factory" }; // "factory": the runner scenario part that carries the magic ones
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-magic-spell-join.sav", "--port", std::to_string(kPort), "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" }, { "RAYLIBGAME_MAGIC_ALL", "1" } };
    s.timeout = 150.0;
    s.realTime = true; // joins over real sockets
    s.step("bob joins", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (the harness has no SKIP verdict: one passing check, said plainly)
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            c.check("magic is on", Magic_Enabled());
            NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob");
            S.t0 = c.clock;
        }
        Update();
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (!Joined(S.bob)) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        return true;
    });
    s.step("bob holds a plain wand; a hornhide 2 m from him", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        uint64_t body = 0; DVec3 feet;
        if (!Host_PlayerLocal(c.world, Bob(), body, feet) || body != c.body->netId) { c.waitingFor("bob's player on the scenario body"); return false; }
        if (!S.net) {
            if (Host_ItemCount(Bob(), "wand") < 1) c.check("the host gives bob a plain wand", Host_TestGive(Bob(), "wand", 1));
            NetClient_SetLoadout(S.bob, "wand", false, 0);
            const Vector3 up = Vector3Normalize(feet.toFloat());
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 0, 1 }));
            const Vector3 dir = Vector3Normalize(Vector3Add(up, Vector3Scale(side, 2.0f / c.field->radius)));
            S.at = Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
            S.face = Vector3Normalize(Vector3CrossProduct(side, up));
            const int before = Animals_Count();
            Animals_Spawn(c.world, *c.body, "hornhide", S.at, 1, false, 0.01f);
            if (!c.check("a hornhide for the target", Animals_Count() > before)) { c.fail("no hornhide"); return true; }
            S.net = Animals_NetId(Animals_Count() - 1);
            S.t0 = c.clock;
        }
        Pin();
        c.waitingFor(TextFormat("the server to let bob hold the wand (holds '%s')", Host_HeldItem(Bob()).c_str()));
        if (Host_HeldItem(Bob()) != "wand" || c.clock - S.t0 < 1.0) return false;
        c.check("a pool of 100 on the server", Host_TestMagic(Bob(), 100.0f, 0));
        S.t0 = c.clock;
        return true;
    });
    s.step("A: bob's cast burns the hornhide on the host", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update(); Pin();
        if (!S.sent) {
            if (c.clock - S.t0 < 0.5) return false; // (the pool's MagicState first)
            S.hp0 = Animals_HealthOf(Idx());
            S.results0 = S.bob.castResultMsgs; S.fx0 = S.bob.spellFxMsgs; S.casts0 = SpellHost_CastsRun();
            S.seq = NetClient_Cast(S.bob, 0, 0, S.net);
            c.check("A: the gate lets the request out", S.seq != 0);
            c.eq("A: a second press in the wind-up sends nothing", (int)NetClient_Cast(S.bob, 0, 0, S.net), 0);
            c.eq("A: one request sent", S.bob.castsSent, 1);
            float f = 0.0f;
            c.check("A: the wind-up bar shows at once", CastGate_Winding(S.bob.cast, GetTime(), f)); // wall-clock: the gate's time base
            S.sent = true; S.t0 = c.clock;
            return false;
        }
        while (!S.bob.castResults.empty()) {
            const MsgCastResult m = S.bob.castResults.front();
            S.bob.castResults.pop_front();
            if (m.seq != S.seq) continue;
            if (m.outcome == (uint8_t)NetCastOutcome::WindupStarted) { S.sawWindup = true; S.windupMs = m.waitMs; }
            else if (S.castAt < 0.0) {
                S.castAt = c.clock;
                S.states0 = S.bob.magicStates;
                c.check("A: WindupStarted came first", S.sawWindup);
                c.near("A: the wand's wind-up (ms)", S.windupMs, 350.0, 0.5);
                c.eq("A: the outcome is Cast", (int)m.outcome, (int)NetCastOutcome::Cast);
                c.eq("A: spent 12.0 (tenths)", (int)m.spentTenths, 120);
                c.eq("A: step 0", (int)m.pos, 0);
                c.eq("A: of 1 step", (int)m.steps, 1);
                c.eq("A: no flags", (int)m.flags, 0);
                c.gt("A: a wait before the next cast (ms)", (double)m.waitMs, 0.0);
            }
        }
        c.waitingFor(TextFormat("the Cast result (heard %d results, windup %d)", S.bob.castResultMsgs - S.results0, (int)S.sawWindup));
        if (S.castAt < 0.0) {
            if (c.clock - S.t0 > 10.0) c.fail("no Cast result within 10 s");
            return false;
        }
        // The pool: the cast sets magicSentAt back, so a MagicState follows in the same host frame.
        const float host = HostPool();
        c.waitingFor(TextFormat("bob's pool %.2f to match the server's %.2f", S.bob.magic.pool, host));
        if (std::fabs(S.bob.magic.pool - host) > 0.25f || S.bob.magic.pool > 95.0f) {
            if (c.clock - S.castAt > 0.5) { c.fail(TextFormat("bob's pool %.2f does not match the server's %.2f 0.5 s after the cast", S.bob.magic.pool, host)); return true; }
            return false;
        }
        c.lt("A: s from the Cast result to the matching pool", c.clock - S.castAt, 0.5);
        c.between("A: the pool after one cast", S.bob.magic.pool, 86.0, 90.0);
        c.eq("A: nothing spent is pending after the MagicState", S.bob.cast.pendingSpentTenths, 0);
        c.eq("A: one cast ran on the host", SpellHost_CastsRun(), S.casts0 + 1);
        const int i = Idx();
        if (!c.check("A: the hornhide is still there", i >= 0)) return true;
        c.between("A: creature health lost (burn 12, the status may add a little)", S.hp0 - Animals_HealthOf(i), 12.0 - 1e-3, 16.0);
        c.gt("A: SpellFx heard", S.bob.spellFxMsgs - S.fx0, 0.5);
        c.eq("A: the last SpellFx is a Deliver", (int)S.bob.lastSpellFx.kind, (int)kNetSpellFxDeliver);
        c.check("A: of Burn", S.bob.lastSpellFx.code[0] == 'b' && S.bob.lastSpellFx.code[1] == 'u');
        c.check("A: on the hornhide", S.bob.lastSpellFx.target == S.net);
        c.check("A: on the scenario body", S.bob.lastSpellFx.body == c.body->netId);
        const Vector3 fxAt{ (float)S.bob.lastSpellFx.x, (float)S.bob.lastSpellFx.y, (float)S.bob.lastSpellFx.z };
        c.lt("A: at the hornhide (m)", Vector3Distance(fxAt, S.at), 2.0);
        S.sent = false; S.t0 = c.clock;
        return true;
    });
    s.step("B: 30 raw requests in a frame: at most 12 admitted, no kick, one cast", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update(); Pin();
        if (!S.sent) {
            c.waitingFor(TextFormat("bob's deck to be ready (%d ms)", SpellHost_WaitMs(Bob(), SimTick())));
            if (SpellHost_WaitMs(Bob(), SimTick()) > 0 || c.clock - S.t0 < 2.5) return false; // (2.5 s: NetGuard's bucket is full again)
            Host_TestMagic(Bob(), 100.0f, 0);
            S.requests0 = Host_CastRequests(); S.refused0 = Host_CastsRefused(); S.dropped0 = Host_GuardDropped(); S.kicks0 = Host_GuardKicks();
            S.casts0 = SpellHost_CastsRun();
            for (uint32_t i = 0; i < 30; ++i) NetClient_SendCastRaw(S.bob, MsgCastRequest{ 1000 + i, 0, 0, S.net });
            S.sent = true; S.t0 = c.clock;
            return false;
        }
        c.waitingFor(TextFormat("requests %d, guard drops %d, casts %d", Host_CastRequests() - S.requests0, Host_GuardDropped() - S.dropped0, SpellHost_CastsRun() - S.casts0));
        if (c.clock - S.t0 < 2.0) return false; // (the wind-up, and time for a wrong second cast)
        const int admitted = Host_CastRequests() - S.requests0;
        c.between("B: requests that reached the spell host", admitted, 1.0, 12.0);
        c.eq("B: the rest are NetGuard drops", Host_GuardDropped() - S.dropped0, 30 - admitted);
        c.eq("B: nobody is kicked", Host_GuardKicks() - S.kicks0, 0);
        c.check("B: bob is still joined", Joined(S.bob));
        c.eq("B: exactly one cast landed", SpellHost_CastsRun() - S.casts0, 1);
        c.eq("B: the others answered Busy", Host_CastsRefused() - S.refused0, admitted - 1);
        S.bob.castResults.clear();
        S.sent = false; S.t0 = c.clock;
        return true;
    });
    s.step("C: slot 6 never parses", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update(); Pin();
        if (!S.sent) {
            if (c.clock - S.t0 < 2.5) return false;
            S.requests0 = Host_CastRequests(); S.dropped0 = Host_GuardDropped(); S.results0 = S.bob.castResultMsgs;
            NetClient_SendCastRaw(S.bob, MsgCastRequest{ 2000, 0, 6, S.net });
            S.sent = true; S.t0 = c.clock;
            return false;
        }
        if (c.clock - S.t0 < 1.0) return false;
        c.eq("C: a NetGuard drop", Host_GuardDropped() - S.dropped0, 1);
        c.eq("C: not a cast request", Host_CastRequests() - S.requests0, 0);
        c.eq("C: no answer", S.bob.castResultMsgs - S.results0, 0);
        c.check("C: bob is still joined", Joined(S.bob));
        c.check("D: bob has a deck on the host", SpellHost_Deck(Bob()) != nullptr);
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        S.t0 = c.clock;
        return true;
    });
    s.step("D: bob leaves and his deck is dropped", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime();
        HostSpellCaster h;
        c.waitingFor("the host to see bob go");
        if (Host_SpellCaster(Bob(), h)) {
            if (c.clock - S.t0 > 12.0) c.fail("bob's player is still on the host 12 s after he left");
            return false;
        }
        c.check("D: no deck for bob's session", SpellHost_Deck(Bob()) == nullptr);
        return true;
    });
}
