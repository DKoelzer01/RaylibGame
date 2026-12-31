// net/alt-recipe (#2072 slice 2b): a joined player chooses a ruin cache's alternate recipe for a machine (MachineAction
// 14), and the host checks the requester's team has it. The game hosts (--host; needs a GameNetworkingSockets build, else
// one SKIP check passes); bob and carol join, each in a team of one, and stand by a coke oven on the host. bob's team has
// packed_coke, carol's doesn't: carol's request is refused (the oven keeps its base recipes, she hears why), bob's sets
// it, and bob's "" request goes back to the base recipes. Then (#5558) a coke oven battery: unformed, its controller is
// refused; formed, bob watches it (6), gets its view and picks the alternate (14).
#include "scenario.h"
#include "buildtool.h"
#include "caches.h"
#include "factory.h"
#include "hostserver.h"
#include "machineact.h"
#include "multiblock.h"
#include "netclient.h"
#include "net.h"
#include "playerrecord.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time (as net/late-join-lag: a client polled thousands of times a second floods).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client, not a deadline
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27956;
struct State {
    NetClient bob, carol;
    uint64_t bodyNet = 0;
    uint32_t plotId = 0;
    int oven = -1, battery = -1;
    size_t chatFrom = 0;
    double t0 = 0.0;
    bool skip = false;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void UpdateAll() { RealTime(); for (NetClient* n : { &S.bob, &S.carol }) if (n->state != NetClient::State::Idle) NetClient_Update(*n); }
bool Heard(const NetClient& n, const char* text) { for (const MsgChat& m : n.chat) if (m.text.find(text) != std::string::npos) return true; return false; }
std::string ChatTail(const NetClient& n) { std::string out; const size_t from = n.chat.size() > 4 ? n.chat.size() - 4 : 0; for (size_t i = from; i < n.chat.size(); ++i) out += (out.empty() ? "" : " | ") + n.chat[i].text; return out.empty() ? std::string("-") : out; }
std::string AltOf(ScenarioCtx& c, int part) {
    Factory::View(c.body->id, S.plotId, part); Factory::WaitTicks(2); // (View follows one machine: the first call after a switch is stale)
    return Factory::View(c.body->id, S.plotId, part).alt;
}
std::string OvenAlt(ScenarioCtx& c) { return AltOf(c, S.oven); }
// The host's reach check uses the player's stored world position, stale as the body spins: put the sender on his own spot to refresh it.
void SendTo(ScenarioCtx& c, NetClient& n, int part, int action, const std::string& id) {
    Host_TestPutPlayerAt(c.world, n.welcome.session, n.welcome.session);
    NetClient_MachineAction(n, S.bodyNet, S.plotId, part, action, id, 0, 0, 0);
}
void Send(ScenarioCtx& c, NetClient& n, const std::string& id) { SendTo(c, n, S.oven, kMachineActChooseAlt, id); }
bool Refused(const NetClient& n) {
    for (size_t i = S.chatFrom; i < n.chat.size(); ++i) if (n.chat[i].text.find("isn't there any more") != std::string::npos) return true;
    return false;
}
}

SCENARIO("net/alt-recipe") {
    s.tags = { "multiplayer", "net" }; // (not "factory": the runner's part 1 takes that tag, part 2 takes "net")
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-alt-recipe.sav", "--port", std::to_string(kPort) };
    s.timeout = 120.0;
    s.realTime = true; // (#1972) joins over real sockets
    s.step("bob and carol join, each in a team of one", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (#3435: a skip without GNS, a failure with it)
            Scenario_NotListening(c);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            for (const char* n : { "bob", "carol" }) Teams_CreateSolo(PlayerId_FromName(n), n); // (fresh teams: the save outlives a run)
            const std::string addr = TextFormat("127.0.0.1:%d", kPort);
            NetClient_Connect(S.bob, addr.c_str(), "bob");
            NetClient_Connect(S.carol, addr.c_str(), "carol");
            S.t0 = c.clock;
        }
        UpdateAll();
        c.waitingFor(TextFormat("bob %s, carol %s", NetClient_StateName(S.bob.state), NetClient_StateName(S.carol.state)));
        if (!(Joined(S.bob) && Joined(S.carol))) {
            if (c.clock - S.t0 > 30.0) c.fail("bob and carol not both joined after 30 s");
            return false;
        }
        const int bobTeam = Teams_Of(PlayerId_FromName("bob")), carolTeam = Teams_Of(PlayerId_FromName("carol"));
        c.check("two teams", bobTeam && carolTeam && bobTeam != carolTeam, TextFormat("bob %d, carol %d", bobTeam, carolTeam));
        Caches_ResetTeams();
        Caches_AddTeamAlt(bobTeam, "packed_coke"); // as a cache's alt reward does (Caches_ApplyTeam)
        return true;
    });
    s.step("a coke oven by them on the host", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        Host_TestPutPlayerAt(c.world, S.carol.welcome.session, S.bob.welcome.session);
        uint64_t body = 0; DVec3 local;
        if (!c.check("bob is in the world on the host", Host_PlayerLocal(c.world, S.bob.welcome.session, body, local))) return true;
        Planetoid* b = Planetoid::findNet(body);
        if (!c.check("on the scenario's body", b == c.body)) return true;
        S.bodyNet = body;
        terrainTool.creative = true;
        const Vector3 up = Vector3Normalize(local.toFloat());
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(up, Vector3Length(local.toFloat())), Vector3Scale(east, 3.0f)));
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(ground, 0.0f, true);
        if (!c.check("coke oven placed", BuildTool_Place(*c.body, *plot, { PartType::CokeOven, { 0, 0, 0 }, 0 }, false))) return true;
        S.plotId = plot->id;
        S.oven = plot->partAt({ 0, 0, 0 });
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        c.check("no alternate chosen yet", OvenAlt(c).empty());
        Send(c, S.carol, "packed_coke");
        S.t0 = c.t;
        return true;
    });
    s.step("carol's team hasn't found it: refused", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.waitingFor("carol hears the refusal");
        if (!Heard(S.carol, "hasn't found that recipe")) {
            if (c.t - S.t0 > 5.0) c.fail(TextFormat("no refusal for carol after 5 s (%zu chat lines; last: %s)", S.carol.chat.size(), ChatTail(S.carol).c_str()));
            return false;
        }
        c.check("the oven keeps its base recipes", OvenAlt(c).empty(), OvenAlt(c).c_str());
        Send(c, S.bob, "packed_coke");
        S.t0 = c.t;
        return true;
    });
    s.step("bob's team has it: the oven runs packed coke", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const std::string alt = OvenAlt(c);
        c.waitingFor(TextFormat("the oven's alternate '%s'", alt.c_str()));
        if (alt != "packed_coke") {
            if (c.t - S.t0 > 5.0) c.fail(TextFormat("bob's choice not applied after 5 s (%zu chat lines; last: %s)", S.bob.chat.size(), ChatTail(S.bob).c_str()));
            return false;
        }
        c.check("bob heard no refusal", !Heard(S.bob, "hasn't found") && !Heard(S.bob, "out of reach") && !Heard(S.bob, "no such recipe"));
        Send(c, S.bob, "");
        S.t0 = c.t;
        return true;
    });
    s.step("bob's \"\" goes back to the base recipes", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const std::string alt = OvenAlt(c);
        c.waitingFor(TextFormat("the oven's alternate '%s'", alt.c_str()));
        if (!alt.empty()) {
            if (c.t - S.t0 > 5.0) c.fail(TextFormat("bob's \"\" not applied after 5 s (last chat: %s)", ChatTail(S.bob).c_str()));
            return false;
        }
        // (#5558) a coke oven battery beside the oven, not formed yet
        const MbDef* d = Multiblock_All().find("coke_oven_battery");
        Plot* plot = c.body->plots->byId(S.plotId);
        PartType type; int material = 0;
        if (!c.check("coke_oven_battery defined", d && plot && Multiblock_ItemPart("coke_oven_battery_controller", type, material))) return true;
        S.battery = plot->place({ type, { 6, 0, 0 }, 0, (uint8_t)material });
        if (!c.check("controller placed", S.battery >= 0)) return true;
        const MbResult r = Multiblock_CheckController(*plot, S.battery);
        const MbPlan plan = Multiblock_Plan(*d, Multiblock_All(), r);
        for (size_t i = 0; i < r.cells.size(); ++i) {
            if (plan.part[i].empty() || !Multiblock_ItemPart(plan.part[i], type, material)) continue;
            plot->place({ type, { r.cells[i].world.x, r.cells[i].world.y, r.cells[i].world.z }, 0, (uint8_t)material });
        }
        S.battery = plot->partAt({ 6, 0, 0 });
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        S.chatFrom = S.bob.chat.size();
        SendTo(c, S.bob, S.battery, kMachineActChooseAlt, "packed_coke");
        S.t0 = c.t;
        return true;
    });
    s.step("an unformed controller is refused", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.waitingFor("bob hears the refusal");
        if (!Refused(S.bob)) {
            if (c.t - S.t0 > 5.0) c.fail(TextFormat("no refusal for the unformed controller after 5 s (last chat: %s)", ChatTail(S.bob).c_str()));
            return false;
        }
        Plot* plot = c.body->plots->byId(S.plotId);
        if (!c.check("the battery forms", Multiblock_CheckController(*plot, S.battery).formed)) return true;
        Multiblock_SetFormed(*plot, S.battery, true);
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        S.chatFrom = S.bob.chat.size();
        SendTo(c, S.bob, S.battery, 6, ""); // (watch: what his client sends for the panel's recipe line)
        SendTo(c, S.bob, S.battery, kMachineActChooseAlt, "packed_coke");
        S.t0 = c.t;
        return true;
    });
    s.step("formed: bob watches it and picks packed coke", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const std::string alt = AltOf(c, S.battery);
        const bool seen = S.bob.lastMachineView.part == S.battery && S.bob.lastMachineView.view.alt == "packed_coke";
        c.waitingFor(TextFormat("the battery's alternate '%s', bob's view of it %d", alt.c_str(), (int)seen));
        if (alt != "packed_coke" || !seen) {
            if (c.t - S.t0 > 5.0) c.fail(TextFormat("battery alternate '%s', in bob's view %d after 5 s (last chat: %s)", alt.c_str(), (int)seen, ChatTail(S.bob).c_str()));
            return false;
        }
        c.check("bob heard no refusal", !Refused(S.bob));
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        for (NetClient* n : { &S.bob, &S.carol }) NetClient_Disconnect(*n);
        return true;
    });
}
