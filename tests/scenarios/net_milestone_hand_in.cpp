// net/milestone-hand-in: a joined player hands his 50 steel plates in at a steam lab; the host runs the milestone on his
// inventory and his team, sends the completed line back as chat, and the team's store carries it within the 5 s resend.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "hostserver.h"
#include "machineact.h"
#include "netclient.h"
#include "net.h"
#include "playerrecord.h"
#include "plots.h"
#include "research.h"
#include "survival.h"
#include "teamquests.h"
#include "world.h"
#include "terraintool.h"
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
constexpr uint16_t kPort = 27971;
struct State {
    NetClient bob;
    uint64_t bodyNet = 0;
    uint32_t plotId = 0;
    int lab = -1;
    int bobTeam = 0;
    double t0 = 0.0;
    bool skip = false;
    bool sent = false;

} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void UpdateAll() { RealTime(); for (NetClient* n : { &S.bob }) if (n->state != NetClient::State::Idle) NetClient_Update(*n); }
bool Heard(const NetClient& n, const char* text) { for (const MsgChat& m : n.chat) if (m.text.find(text) != std::string::npos) return true; return false; }
void Use(ScenarioCtx& c) {
    Host_TestPutPlayerAt(c.world, S.bob.welcome.session, S.bob.welcome.session);
    NetClient_MachineAction(S.bob, S.bodyNet, S.plotId, S.lab, kMachineActHandIn, std::string(), 0, 0, 0);
}
int Have(const char* item) { return Host_ItemCount(S.bob.welcome.session, item); }
}

SCENARIO("net/milestone-hand-in") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-milestone-hand-in.sav", "--port", std::to_string(kPort) };
    s.timeout = 120.0;
    s.realTime = true;
    s.step("bob joins; a steam lab by him on the host", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) {
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            Teams_CreateSolo(PlayerId_FromName("bob"), "bob");
            const std::string addr = TextFormat("127.0.0.1:%d", kPort);
            NetClient_Connect(S.bob, addr.c_str(), "bob");
            S.t0 = c.clock;
        }
        UpdateAll();
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (!(Joined(S.bob))) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        Host_TestPutPlayerAt(c.world, S.bob.welcome.session, S.bob.welcome.session);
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
        if (!c.check("steam lab placed", BuildTool_Place(*c.body, *plot, { PartType::SteamLab, { 0, 0, 0 }, 0 }, false))) return true;
        S.plotId = plot->id;
        S.lab = plot->partAt({ 0, 0, 0 });
        Factory::Sync(c.world);
        Factory::WaitTicks(3); // the sim takes the layout only on granted ticks (as magic/alchemy)
        S.bobTeam = Teams_Of(PlayerId_FromName("bob"));
        c.check("bob is in a team", S.bobTeam != 0);
        TeamQuests_Book(S.bobTeam).tier = 3; // (tiers.txt:41: a 50 steel-plate delivery)
        c.check("bob is given 50 steel plates", Host_TestGive(S.bob.welcome.session, "steel_plate", 50));
        S.sent = false;
        S.t0 = 0.0;
        return true;
    });
    s.step("the host hands in his 50 steel plates at the lab", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!S.sent) {
            if (c.t - S.t0 < 0.5) return false;
            Use(c);
            S.sent = true;
            S.t0 = c.t;
            return false;
        }
        c.waitingFor(TextFormat("steel plates %d", Have("steel_plate")));
        if (Have("steel_plate") != 0) {
            if (c.t - S.t0 > 5.0) c.fail(TextFormat("hand-in did not run (plates %d, bob %s)", Have("steel_plate"), NetClient_StateName(S.bob.state)));
            return false;
        }
        if (!Heard(S.bob, "Tier 3 milestone")) { // the completed line is still on the wire when the plates vanish on the host
            c.waitingFor("the completed line as chat");
            if (c.t - S.t0 > 5.0) c.fail("the completed line did not come back as chat within 5 s");
            return false;
        }
        c.check("the lab took his 50 steel plates", Have("steel_plate") == 0);
        c.check("tier 3 line 0 latched in his team's research", Research_Team(S.bobTeam).milestoneDone.count({ 3, 0 }) == 1);
        c.check("the completed line came back as chat", Heard(S.bob, "Tier 3 milestone"));
        S.t0 = 0.0;
        return true;
    });
    s.step("his store carries milestone 3 0 within the 5 s resend", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.waitingFor("bob's store to carry milestone 3 0");
        if (S.bob.teamStoreText.find("milestone 3 0") == std::string::npos) {
            if (c.t - S.t0 > 10.0) c.fail(TextFormat("no milestone line in store 10 s after hand-in (team %d)", S.bob.teamStoreTeam));
            return false;
        }
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
