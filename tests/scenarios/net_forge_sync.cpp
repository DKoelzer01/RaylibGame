// net/forge-sync (#1613 slice 4): a joined smith forges a hammer head at an anvil on the host. His strokes go to the host as
// ForgeAction requests; the host checks them (his held hammer, reach, claims), replays them through Factory::ForgeStroke and
// sends the session back (ForgeState), and the head the host makes scores what Forge_Replay gives for the same strokes at
// his own Smithing cap (105 at level 1), not the host's.
#include "scenario.h"
#include "buildtool.h"
#include "composed.h"
#include "factory.h"
#include "forge.h"
#include "hostserver.h"
#include "itemdata.h"
#include "machineact.h"
#include "netclient.h"
#include "net.h"
#include "plots.h"
#include "skills.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time (a socket client polled thousands of times a second floods the host).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client, not a deadline
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27975;
struct State {
    NetClient bob;
    uint64_t bodyNet = 0, bodyId = 0;
    uint32_t plotId = 0;
    int anvil = -1;
    double t0 = 0.0, lastSent = 0.0;
    bool skip = false, watched = false, loadoutSent = false;
    std::vector<ForgeMove> plan;   // the solver's strokes for the head's pattern, the ones bob plays
    std::vector<ForgeMove> played; // as bob sent them, with the ticks the replay is given
    size_t next = 0;
    int n0 = 0;        // the ForgeStates heard when the last stroke went out (its answer carries the tick the host stamped)
    bool waiting = false;
    int firstQ = -1;
    double xp0 = 0.0; int refused0 = 0, strokesBefore = 0;
    int sub = 0;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void UpdateAll() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); }
uint32_t Bob() { return S.bob.welcome.session; }
void Reach(ScenarioCtx& c) { Host_TestPutPlayerAt(c.world, Bob(), Bob()); } // the host's copy of bob stands by the anvil
void Tick(ScenarioCtx& c) { Factory::Sync(c.world); Factory::WaitTicks(1); } // once a frame, as the game does: the sim runs on granted ticks
bool Heard(const char* text) { for (const MsgChat& m : S.bob.chat) if (m.text.find(text) != std::string::npos) return true; return false; }
}

SCENARIO("net/forge-sync") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-forge-sync.sav", "--port", std::to_string(kPort) };
    s.timeout = 150.0;
    s.realTime = true;
    s.step("bob joins; an anvil with an iron ingot and a hammer head picked, a bronze hammer in his hand", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) {
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            const std::string addr = TextFormat("127.0.0.1:%d", kPort);
            NetClient_Connect(S.bob, addr.c_str(), "bob");
            S.t0 = c.clock;
        }
        UpdateAll();
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (!Joined(S.bob)) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        Host_TestPutPlayerAt(c.world, Bob(), Bob());
        uint64_t body = 0; DVec3 local;
        if (!c.check("bob is in the world on the host", Host_PlayerLocal(c.world, Bob(), body, local))) return true;
        Planetoid* b = Planetoid::findNet(body);
        if (!c.check("on the scenario's body", b == c.body)) return true;
        S.bodyNet = body; S.bodyId = b->id;
        terrainTool.creative = true; // the host's own player builds the anvil; bob is not creative
        const Vector3 up = Vector3Normalize(local.toFloat());
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(up, Vector3Length(local.toFloat())), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(ground, 0.0f, true);
        if (!c.check("anvil placed", BuildTool_Place(*c.body, *plot, { PartType::Anvil, { 0, 0, 0 }, 0, 0 }, false))) return true;
        S.plotId = plot->id; S.anvil = plot->partAt({ 0, 0, 0 });
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::View(S.bodyId, S.plotId, S.anvil);
        Factory::SetPick(S.bodyId, S.plotId, S.anvil, "iron_hammer_head");
        Factory::Insert(S.bodyId, S.plotId, S.anvil, "iron_ingot", 1);
        c.check("bob is given a bronze hammer", Host_TestGiveInstance(Bob(), "tool_hammer", Composed_MakeData("bronze")));
        S.t0 = c.clock;
        return true;
    });
    s.step("bob holds the hammer; watching the anvil, the host sends him its forge session", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        Tick(c);
        if (!S.loadoutSent) { NetClient_SetLoadout(S.bob, "tool_hammer", false, 0); S.loadoutSent = true; }
        c.waitingFor(TextFormat("the host to let bob hold the hammer (holds '%s')", Host_HeldItem(Bob()).c_str()));
        if (Host_HeldItem(Bob()) != "tool_hammer") return false;
        if (!S.watched || c.clock - S.t0 > 1.0) { Reach(c); NetClient_MachineAction(S.bob, S.bodyNet, S.plotId, S.anvil, 6, std::string(), 0, 0, 0); S.watched = true; S.t0 = c.clock; } // (watch: 6)
        c.waitingFor("a forge session from the host");
        if (!S.bob.lastForge.active) return false;
        const MsgForgeState& f = S.bob.lastForge;
        c.check("the session is on the head's pattern", f.pattern == "hammer_head", f.pattern);
        c.eq("the bronze anvil's cap", (int)f.anvilCap, Forge_AnvilCap(1));
        c.eq("no stroke yet", (int)f.strokes, 0);
        const ForgePattern* pat = Forge_Pattern(f.pattern);
        if (!c.check("a pattern bob's side knows", pat != nullptr)) return true;
        const ForgeState fresh = Forge_Start(pat->ingots, kForgeHeatFull);
        c.check("the grid is the fresh block", std::equal(f.h.begin(), f.h.end(), fresh.h.begin()));
        S.plan = Forge_Solve(*pat, f.metalTier);
        c.note("the solver's plan is " + std::to_string(S.plan.size()) + " strokes");
        c.check("a plan to play", !S.plan.empty());
        S.t0 = c.clock; S.lastSent = 0.0; S.xp0 = Host_TestXpOf(Bob(), "smithing");
        return true;
    });
    s.step("bob plays the whole plan as requests, one stroke at a time", 90.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        Tick(c);
        Reach(c);
        if (S.waiting) { // one stroke at a time: the state the host sends after it carries the tick it stamped it with (a stroke in the same tick as the last changes nothing to send: wait 1 s, then take the last tick)
            if (S.bob.forgeStates > S.n0) { S.played.back().tick = S.bob.lastForge.tick; S.waiting = false; }
            else if (c.clock - S.lastSent > 1.0) { S.played.back().tick = S.bob.lastForge.tick; S.waiting = false; }
            else return false;
        }
        if (S.next < S.plan.size()) {
            const ForgeMove& m = S.plan[S.next];
            NetClient_ForgeAction(S.bob, S.bodyNet, S.plotId, S.anvil, 1, (int)m.type, m.x, m.y, m.dx, m.dy);
            S.played.push_back(m);
            ++S.next; S.lastSent = c.clock; S.t0 = c.clock; S.n0 = S.bob.forgeStates; S.waiting = true;
            return false;
        }
        c.waitingFor("the host to have played the last stroke");
        if (c.clock - S.t0 < 1.5) return false; // (the state goes out at 5 Hz)
        const MsgForgeState& f = S.bob.lastForge;
        c.check("the session is still bob's to finish", f.active && !f.finished);
        c.check("the host played strokes that changed the grid", f.strokes > 0, std::to_string(f.strokes));
        ForgeState off;
        const ForgeResult r = Forge_Replay(*Forge_Pattern(f.pattern), kForgeHeatFull, f.metalTier, f.metalTier, f.anvilCap, 130, S.played, &off);
        c.check("the grid bob sees is what the offline replay of his strokes gives", std::equal(f.h.begin(), f.h.end(), off.h.begin()));
        c.eq("and the host's stroke count is the replay's", (int)f.strokes, off.strokes);
        c.check("the accepted strokes paid Smithing XP", Host_TestXpOf(Bob(), "smithing") > S.xp0, std::to_string(Host_TestXpOf(Bob(), "smithing")));
        S.strokesBefore = (int)f.strokes; S.xp0 = Host_TestXpOf(Bob(), "smithing"); S.refused0 = Host_ForgeRefused();
        c.note("offline replay: q " + std::to_string(r.q) + ", " + std::to_string(r.strokes) + " strokes");
        return true;
    });
    s.step("the host refuses a stroke, the Quick forge switch and a Quick strike at a part that is no anvil, and a stroke from bare hands", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        Tick(c);
        Reach(c);
        if (S.sub == 0) {
            NetClient_ForgeAction(S.bob, S.bodyNet, S.plotId, 9999, 1, 1, 5, 4, 1, 0);
            NetClient_ForgeAction(S.bob, S.bodyNet, S.plotId, 9999, 3);
            NetClient_ForgeAction(S.bob, S.bodyNet, S.plotId, 9999, 5);
            S.sub = 1; S.lastSent = c.clock; return false;
        }
        c.waitingFor("three refusals");
        if (S.sub == 1) {
            if (Host_ForgeRefused() - S.refused0 < 3 || !Heard("isn't there any more")) { if (c.clock - S.lastSent > 8.0) c.fail("fewer than three refusals within 8 s"); return false; }
            c.check("the stroke, the Quick switch and the strike were all refused", Host_ForgeRefused() - S.refused0 == 3, std::to_string(Host_ForgeRefused() - S.refused0));
            c.check("and said so as chat", Heard("isn't there any more"));
            NetClient_SetLoadout(S.bob, "", false, 0); // bare hands
            S.sub = 2; return false;
        }
        if (S.sub == 2) {
            if (!Host_HeldItem(Bob()).empty()) return false;
            NetClient_ForgeAction(S.bob, S.bodyNet, S.plotId, S.anvil, 1, 1, 5, 4, 1, 0);
            S.sub = 3; S.lastSent = c.clock; return false;
        }
        if (S.sub == 3) {
            if (!Heard("smith's hammer in hand")) { if (c.clock - S.lastSent > 8.0) c.fail("no refusal for the bare hands within 8 s"); return false; }
            c.check("a stroke without the hammer was refused too", Host_ForgeRefused() - S.refused0 == 4, std::to_string(Host_ForgeRefused() - S.refused0));
            c.check("none of the refused requests paid XP", Host_TestXpOf(Bob(), "smithing") == S.xp0);
            NetClient_SetLoadout(S.bob, "tool_hammer", false, 0);
            S.sub = 0;
            return true;
        }
        return false;
    });
    s.step("bob leaves and rejoins: the host sends him the anvil's session again", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        Tick(c);
        if (S.sub == 0) { if (Host_HeldItem(Bob()) != "tool_hammer") return false; NetClient_Disconnect(S.bob); S.bob = NetClient{}; S.watched = false; S.t0 = c.clock; S.sub = 1; return false; }
        if (S.sub == 1) {
            if (c.clock - S.t0 < 1.0) return false;
            const std::string addr = TextFormat("127.0.0.1:%d", kPort);
            NetClient_Connect(S.bob, addr.c_str(), "bob");
            S.t0 = c.clock; S.sub = 2; return false;
        }
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (!Joined(S.bob)) { if (c.clock - S.t0 > 30.0) c.fail("bob not rejoined after 30 s"); return false; }
        if (S.sub == 2) {
            Host_TestPutPlayerAt(c.world, Bob(), Bob());
            if (Host_ItemCount(Bob(), "tool_hammer") == 0) Host_TestGiveInstance(Bob(), "tool_hammer", Composed_MakeData("bronze"));
            NetClient_SetLoadout(S.bob, "tool_hammer", false, 0);
            S.sub = 3; S.t0 = c.clock; return false;
        }
        if (Host_HeldItem(Bob()) != "tool_hammer") return false;
        if (!S.watched || c.clock - S.t0 > 1.0) { Reach(c); NetClient_MachineAction(S.bob, S.bodyNet, S.plotId, S.anvil, 6, std::string(), 0, 0, 0); S.watched = true; S.t0 = c.clock; }
        c.waitingFor("the session again from the host");
        if (!S.bob.lastForge.active) return false;
        c.eq("the same grid state: his strokes so far", (int)S.bob.lastForge.strokes, S.strokesBefore);
        S.t0 = c.clock;
        return true;
    });
    s.step("bob calls it done: the head comes out at the offline replay's quality, held to his cap of 105", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        Tick(c);
        if (S.firstQ == -1) { Reach(c); NetClient_ForgeAction(S.bob, S.bodyNet, S.plotId, S.anvil, 2); S.firstQ = -2; S.t0 = c.clock; }
        c.waitingFor("the head on the anvil");
        if (Factory::Workpiece(S.bodyId, S.plotId, S.anvil) != "iron_hammer_head") { if (c.clock - S.t0 > 20.0) c.fail("no head within 20 s"); return false; }
        const MachineView v = Factory::View(S.bodyId, S.plotId, S.anvil);
        int q = -1;
        for (size_t i = 0; i < v.outData.size(); ++i) if (!v.outData[i].empty()) q = ItemData::GetInt(v.outData[i], "q", -1);
        if (q < 0) { if (c.clock - S.t0 > 20.0) c.fail("the head carries no quality"); return false; }
        const ForgePattern* pat = Forge_Pattern("hammer_head");
        const int cap = Skills_SmithingCap(1);
        const ForgeResult r = Forge_Replay(*pat, kForgeHeatFull, S.bob.lastForge.metalTier, S.bob.lastForge.metalTier, Forge_AnvilCap(1), cap, S.played);
        c.eq("the head's quality is the offline replay's at bob's own cap", q, r.q);
        c.check("held to a level-1 smith's cap (105), not the host's 130", q <= 105, std::to_string(q));
        c.eq("the host's own cap was never his", Factory::SmithingSkillCap(), 130);
        S.firstQ = q;
        S.t0 = c.clock;
        return true;
    });
    s.step("the session ends: the host tells bob there is none, and nothing failed to send", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.waitingFor("the word that the anvil has no session");
        if (S.bob.lastForge.active) { if (c.clock - S.t0 > 10.0) c.fail("bob still holds a session 10 s after the head was made"); return false; }
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
