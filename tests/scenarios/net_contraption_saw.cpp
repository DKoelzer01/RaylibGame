// net/contraption-saw (#6060): in a hosted game the host's saw arm fells a planted tree and the joined player is told it is
// gone. The arm's own motion is net/contraption-host's. (--host; needs a GameNetworkingSockets build, else one SKIP check.)
#include "scenario.h"
#include "contraption.h"
#include "hostserver.h"
#include "net.h"
#include "netclient.h"
#include "plots.h"
#include "rotationplot.h"
#include "treeplants.h"
#include "trees.h"
#include "world.h"
#include <algorithm>
#include <raymath.h>
#include <string>
#include <thread>

namespace {
void RealTime() { // a frame at most every 1/60 s of wall time (see net/late-join-lag)
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27973;
struct State {
    NetClient bob;
    uint64_t tree = 0;
    int msgs0 = -1;
    bool skip = false;
} S;
void Update() {
    RealTime();
    if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob);
}
}

SCENARIO("net/contraption-saw") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-contraption-saw.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 240.0;
    s.realTime = true;
    s.step("bob joins", 100.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (S.bob.state == NetClient::State::Idle && (c.T < 1.0 || !WorldIdle())) return false;
        if (!Host_Listening()) { Scenario_NotListening(c); S.skip = true; return true; }
        if (!c.body->trees) c.body->trees = std::make_unique<TreeSystem>(std::dynamic_pointer_cast<const PlanetField>(c.body->field), 1u);
        if (S.bob.state == NetClient::State::Idle) {
            NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob");
            S.bob.syncAssumeEmpty = true;
        }
        Update();
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        return S.bob.state == NetClient::State::Joined && S.bob.haveOwn && !S.bob.syncing;
    });
    s.step("a saw arm and a planted tree on its circle", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        if (S.tree == 0) {
            uint64_t body = 0; DVec3 local;
            if (!c.check("bob is in the world on the host", Host_PlayerLocal(c.world, S.bob.welcome.session, body, local) && body == c.body->netId)) return true;
            const Vector3 up = Vector3Normalize(local.toFloat());
            const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
            const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(up, Vector3Length(local.toFloat())), Vector3Scale(east, 8.0f)));
            if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
            Plot* p = c.body->plots->plotFor(Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f), 0.0f, true);
            const int bearing = p->place(RotationPlot_PartAt(PartType::Bearing, { 0, 2, 0 }, RotationPlot_OrientFor({ 0, 1, 0 })));
            for (int x = 0; x < 6; ++x) p->place({ x < 3 ? PartType::Cube : PartType::SawHead, { x, 3, 0 }, 0, 1, 3 });
            Vector3 ground{}; // 2 m from the axis, a quarter turn from the arm
            const Vector3 spot = p->toBody({ 0.25f, 1.0f, 0.25f + 2.0f });
            if (!c.check("a tree planted", PlantedLocate(*c.field, *c.body->edits, spot, S.tree, ground)
                             && gTreePlants.Add(c.body->netId, { S.tree, (int)WoodSpecies::Oak * kTreeClasses + 1, WorldTime() - kRegrowTime }))) return true;
            Contraption made;
            const char* why = nullptr;
            if (!c.check("the drive takes the arm", Contraption_Assemble(*p, c.body->netId, bearing, made, &why), why ? why : "")) return true;
        }
        c.waitingFor("the tree in the host's tile");
        Plant plant;
        if (!c.body->trees->findPlant(S.tree, plant) || c.t < 2.0) return false; // (the planting reaches bob first)
        S.msgs0 = S.bob.treePlantMsgs;
        gContraptionSpeed = [](uint64_t, uint32_t, int, int& milli) { milli = 32000; return true; };
        return true;
    });
    s.step("the arm fells it and bob is told", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        c.waitingFor(TextFormat("the felling heard (%d)", S.bob.treePlantMsgs - S.msgs0));
        if (gTreePlants.Find(c.body->netId, S.tree) || S.bob.treePlantMsgs == S.msgs0) return false;
        c.check("the arm is still turning", !Contraption_All().empty() && Contraption_All()[0].state == kContraptionTurning);
        gContraptionSpeed = nullptr;
        NetClient_Disconnect(S.bob);
        Host_Stop();
        return true;
    });
}
