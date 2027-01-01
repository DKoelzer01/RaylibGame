// magic/spell-bolt-join (#2767; the spell grammar #2578, phase 2 PR P4): a joined player's bolt is the server's. The game hosts
// (--host; needs a GameNetworkingSockets build, else one SKIP check passes) with RAYLIBGAME_MAGIC=1 and RAYLIBGAME_MAGIC_ALL=1;
// bob joins in this process. The host gives bob a staff inscribed with
//     Cast -> Bolt -> Burn      g1/rt,bo,bu/0.0-1,1.0-2
// and a pool of 100, pins a hornhide 15 m from where the server has him and turns his view to 1 m above its feet
// (Host_TestLook: a scenario's client sends no input).
//   bob casts slot 0 of that book through NetClient_Cast (no hint: a bolt needs none). He hears Cast with the plan's price; a
//   shot of the projectile core flies on the host and is gone again; 1 s after the Cast the hornhide has lost Burn's 12 on the
//   host, bob heard a SpellFx Deliver "bu" on it, and his pool as his client has it matches the server's.
// The client runs in this process, so there is one projectile store and one set of creatures (the host's): "the client's
// Projectiles_Count rose then fell" and "both sides agree on the health" of spec 8.2 are checked as the host's shot count and
// health plus what the client heard, not as two copies.
#include "scenario.h"
#include "animals.h"
#include "focusbooks.h"
#include "foci.h"
#include "hostserver.h"
#include "magic.h"
#include "netclient.h"
#include "netproto.h"
#include "net.h"
#include "projectiles.h"
#include "simclock.h"
#include "skills.h"
#include "spellcarriers.h"
#include "spellgraph.h"
#include "spellhost.h"
#include "spellplans.h"
#include "spellworld.h"
#include "tome.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <memory>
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
constexpr uint16_t kPort = 27963;
const char* kProgram = "g1/rt,bo,bu/0.0-1,1.0-2";
struct State {
    NetClient bob;
    double t0 = 0.0, castAt = -1.0;
    double hitAt = -1.0;
    bool skip = false, sent = false;
    uint64_t net = 0;
    Vector3 at{}, face{}, look{};
    float hp0 = 0.0f;
    uint32_t seq = 0, book = 0;
    int costTenths = 0;
    int fx0 = 0, casts0 = 0, shots0 = 0, mostShots = 0, creatureEvents0 = 0;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void Update() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); }
uint32_t Bob() { return S.bob.welcome.session; }
int Idx() { return S.net ? Animals_FindNet(S.net) : -1; }
void Pin() { if (Idx() >= 0) Animals_TestPin(Idx(), S.at, S.face); Host_TestLook(Bob(), S.look); }
float HostPool() { HostSpellCaster h; return Host_SpellCaster(Bob(), h) && h.magic ? h.magic->pool : -1.0f; }
}

SCENARIO("magic/spell-bolt-join") {
    s.tags = { "magic", "factory" }; // "factory": the runner scenario part that carries the magic ones
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-magic-spell-bolt-join.sav", "--port", std::to_string(kPort), "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" }, { "RAYLIBGAME_MAGIC_ALL", "1" } };
    s.timeout = 150.0;
    s.realTime = true; // joins over real sockets
    s.step("bob joins", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (#3435: a skip without GNS, a failure with it)
            Scenario_NotListening(c);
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
    s.step("bob holds a staff with Bolt Burn; a hornhide 15 m from him, in his view", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        uint64_t body = 0; DVec3 feet;
        if (!Host_PlayerLocal(c.world, Bob(), body, feet) || body != c.body->netId) { c.waitingFor("bob's player on the scenario body"); return false; }
        if (!S.net) {
            SpellHost_EnsureTables();
            SpellGraph g; std::string err;
            if (!c.check("the program parses", SpellGraph_Parse(kProgram, g, &err), err)) { c.fail("bad program"); return true; }
            const std::string canon = SpellGraph_Text(g);
            S.book = FocusBooks_New();
            c.check("the program is stored in slot 0 of a new book", FocusBooks_Set(S.book, 0, canon));
            std::vector<SpellIssue> issues;
            const std::shared_ptr<const SpellPlan> plan = SpellPlans_Get(Foci_Find("staff"), canon, TomeState{}, true, &issues);
            if (!c.check("Bolt Burn compiles for a staff", plan != nullptr && !plan->steps.empty(), issues.empty() ? "" : issues[0].text)) { c.fail("no plan"); return true; }
            S.costTenths = plan->steps[0].costTenths;
            c.check("the host gives bob the inscribed staff", Host_TestGiveInstance(Bob(), "staff", Focus_Record(S.book)));
            NetClient_SetLoadout(S.bob, "staff", false, 0);
            const Vector3 f = feet.toFloat();
            const Vector3 up = Vector3Normalize(f);
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 0, 1 }));
            const Vector3 dir = Vector3Normalize(Vector3Add(up, Vector3Scale(side, 15.0f / c.field->radius)));
            S.at = Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
            S.face = Vector3Normalize(Vector3CrossProduct(side, up));
            const Vector3 eye = Vector3Add(f, Vector3Scale(up, kSpellEyeHeightM));
            S.look = Vector3Normalize(Vector3Subtract(Vector3Add(S.at, Vector3Scale(Vector3Normalize(S.at), 1.0f)), eye));
            // A hornhide from a previous run of this scenario is reloaded from the persistent host save
            // (saves/scenario-magic-spell-bolt-join.sav): it wanders near S.at and can intercept this run's
            // bolt (Animals_SegmentHit takes the nearest creature), leaving the dummy unhurt (#3535).
            for (int i = Animals_Count() - 1; i >= 0; --i)
                if (Animals_SpeciesOf(i).first == "hornhide") Animals_Despawn(Animals_NetId(i));
            const int before = Animals_Count();
            Animals_Spawn(c.world, *c.body, "hornhide", S.at, 1, false, 0.01f);
            if (!c.check("a hornhide for the target", Animals_Count() > before)) { c.fail("no hornhide"); return true; }
            S.net = Animals_NetId(Animals_Count() - 1);
            int hornhides = 0;
            for (int i = 0; i < Animals_Count(); ++i)
                if (Animals_SpeciesOf(i).first == "hornhide") ++hornhides;
            c.eq("exactly one hornhide in the world", hornhides, 1);
            c.between("the hornhide's distance from bob (m)", Vector3Distance(S.at, f), 14.0, 16.5);
            Animals_HitTrace(true); // (#3340 diagnostics) hits on the hornhide, in the failure text and on stderr
            S.t0 = c.clock;
        }
        Pin();
        c.waitingFor(TextFormat("the server to let bob hold the staff (holds '%s')", Host_HeldItem(Bob()).c_str()));
        if (Host_HeldItem(Bob()) != "staff" || c.clock - S.t0 < 1.0) return false;
        c.check("a pool of 100 on the server", Host_TestMagic(Bob(), 100.0f, 0));
        S.t0 = c.clock;
        return true;
    });
    s.step("bob's bolt burns the hornhide on the host", 25.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update(); Pin();
        S.mostShots = std::max(S.mostShots, Projectiles_Count());
        if (!S.sent) {
            if (c.clock - S.t0 < 0.5) return false; // (the pool's MagicState first)
            S.hp0 = Animals_HealthOf(Idx());
            S.fx0 = S.bob.spellFxMsgs; S.casts0 = SpellHost_CastsRun();
            S.shots0 = Projectiles_Count(); S.mostShots = S.shots0;
            S.creatureEvents0 = Projectiles_Events(ProjEvent::Creature);
            S.seq = NetClient_Cast(S.bob, S.book, 0, 0);
            c.check("the gate lets the request out", S.seq != 0);
            S.sent = true; S.t0 = c.clock;
            return false;
        }
        while (!S.bob.castResults.empty()) {
            const MsgCastResult m = S.bob.castResults.front();
            S.bob.castResults.pop_front();
            if (m.seq != S.seq || m.outcome == (uint8_t)NetCastOutcome::WindupStarted || S.castAt >= 0.0) continue;
            S.castAt = c.clock;
            c.eq("the outcome is Cast", (int)m.outcome, (int)NetCastOutcome::Cast);
            c.eq("spent the plan's price (tenths)", (int)m.spentTenths, S.costTenths);
        }
        c.waitingFor(TextFormat("the Cast result (heard %d)", S.bob.castResultMsgs));
        if (S.castAt < 0.0) {
            if (c.clock - S.t0 > 10.0) c.fail("no Cast result within 10 s");
            return false;
        }
        const int i = Idx();
        const float lost = i >= 0 ? S.hp0 - Animals_HealthOf(i) : 0.0f;
        c.waitingFor(TextFormat("the hornhide to lose health (lost %.1f, shots %d)", lost, Projectiles_Count() - S.shots0));
        if (lost < 0.05f) {
            if (c.clock - S.castAt > 10.0) {
                c.fail(TextFormat("the bolt never hurt the hornhide within 10 s of the Cast (lost %.1f, shots %d, creature events %d)",
                                  lost, Projectiles_Count() - S.shots0, Projectiles_Events(ProjEvent::Creature) - S.creatureEvents0));
                return true;
            }
            return false;
        }
        // c.t (sim seconds), not c.clock: c.clock leaves out the sim time held by world work, but the Burn ticks in sim time, so on
        // a loaded runner (structures building) the clock's 1 s covered the whole 4 s Burn: 24.1 lost, not 15 (#3340).
        if (S.hitAt < 0.0) S.hitAt = c.t;
        if (c.t - S.hitAt < 1.0) return false; // the Burn status' ticks land
        if (!c.check("the hornhide is still there", i >= 0)) return true;
        c.eq("one cast ran on the host", SpellHost_CastsRun(), S.casts0 + 1);
        const std::string lostLabel = "creature health lost on the host (Burn 12; the status may add a little) [" + std::to_string(Animals_HitTraceCount()) +
                                      " health hits (Animals_Hit, Animals_HitNetEvent): " + Animals_HitTraceLog() + "]"; // (TextFormat's buffer is short)
        c.between(lostLabel.c_str(), S.hp0 - Animals_HealthOf(i), 12.0 - 1e-3, 16.0);
        c.eq("one creature event of the projectile core", Projectiles_Events(ProjEvent::Creature) - S.creatureEvents0, 1);
        c.gt("a shot flew on the host", S.mostShots - S.shots0, 0.5);
        c.eq("the shot is gone", Projectiles_Count(), S.shots0);
        c.eq("no carrier is left", SpellCarriers_Live(), 0);
        const float host = HostPool();
        // (#5300) The server's refill since the cast is not resent (a client refills its own copy; this one runs no game): what
        // bob got is the pool right after the cast.
        c.near("bob's pool is the server's after the cast", S.bob.magic.pool, 100.0 - S.costTenths / 10.0, 0.25);
        c.lt("the pool went down", host, 95.0);
        c.gt("SpellFx heard", S.bob.spellFxMsgs - S.fx0, 0.5);
        c.eq("the last SpellFx is a Deliver", (int)S.bob.lastSpellFx.kind, (int)kNetSpellFxDeliver);
        c.check("of Burn", S.bob.lastSpellFx.code[0] == 'b' && S.bob.lastSpellFx.code[1] == 'u');
        c.check("on the hornhide", S.bob.lastSpellFx.target == S.net);
        const Vector3 fxAt{ (float)S.bob.lastSpellFx.x, (float)S.bob.lastSpellFx.y, (float)S.bob.lastSpellFx.z };
        c.lt("near the hornhide (m)", Vector3Distance(fxAt, S.at), 3.0);
        if (S.bob.skills.xp["arcane"] <= 0.0 && c.t - S.hitAt < 5.0) { c.waitingFor("bob's Arcane XP"); return false; }
        c.gt("bob's Arcane XP reached his client (#3675)", S.bob.skills.xp["arcane"], 0.0);
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
