// net/chest-loot (#3480): a joined client far from the host finds a filled chest. The game hosts (--host; needs a
// GameNetworkingSockets build, else one SKIP check passes). bob joins; the host puts him ~600 m from its own player and
// sets a chest with queued mine_cache loot at his feet. The host never walks there: the chest fills from bob's interest
// centre alone (SetInterestCentres runs every host tick), and the host's copy of the chest holds the coal bob rolls.
// The client runs in this process, so it doesn't apply the world (the host's is the real one): the check reads the host's
// plot's chest.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "plots.h"
#include "structures.h"
#include "factory.h"
#include "player.h"
#include "world.h"
#include "worldtypes.h"
#include "raymath.h"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <memory>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time (as net/ruin-cache: a client polled thousands of times a second floods).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27977;
struct State {
    NetClient bob;
    uint64_t body = 0, bodyId = 0;
    uint32_t plot = 0;
    int part = -1;
    Vector3 far{};            // bob's spot on the host, ~600 m from its player (body-local)
    double t0 = 0.0;
    bool skip = false;
    bool aimed = false;
    bool timed = false;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void UpdateAll() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); }
}

SCENARIO("net/chest-loot") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-chest-loot.sav", "--port", std::to_string(kPort) };
    s.timeout = 120.0;
    s.realTime = true; // (#1972) joins over real sockets: headless, sim time runs far ahead of them
    s.step("bob joins; the host puts him far from the spawn with a loot-queued chest", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (the harness has no SKIP verdict: one passing check, said plainly)
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            const std::string addr = TextFormat("127.0.0.1:%d", kPort);
            NetClient_Connect(S.bob, addr.c_str(), "bob");
            S.t0 = c.clock; // (#1972: the join needs wall time; c.t counts the headless sim's fast seconds)
        }
        UpdateAll();
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        DVec3 feet;
        if (!(Joined(S.bob) && Host_PlayerLocal(c.world, S.bob.welcome.session, S.body, feet))) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined 30 s after connecting");
            return false;
        }
        Planetoid* b = Planetoid::findNet(S.body);
        if (!b) { c.check("bob's body on the host", false); return true; }
        // The spot is fixed once: feet follow the teleport, so a spot taken from them each frame runs 600 m ahead of bob.
        if (!S.aimed) {
            S.aimed = true;
            S.t0 = c.clock; // (the wait below runs from the join)
            c.check("bob's body on the host", true);
            if (!b->plots) b->plots = std::make_unique<PlotSet>();
            S.bodyId = b->id;
            // (~600 m east of bob along the surface, so the host's player stays far away and the chest fills only from bob)
            const Vector3 up = Vector3Normalize(feet.toFloat());
            Vector3 east = Vector3CrossProduct({ 0, 1, 0 }, up);
            if (Vector3Length(east) < 0.1f) east = Vector3CrossProduct({ 1, 0, 0 }, up);
            const Vector3 dir = Vector3Normalize(Vector3Add(feet.toFloat(), Vector3Scale(Vector3Normalize(east), 600.0f)));
            S.far = Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
        }
        Host_TeleportPlayer(c.world, S.bob.welcome.session, S.body, DVec3(S.far), false);
        // the host keeps a centre running per player: without one at bob's spot nothing there is simulated
        c.waitingFor("the host's interest centre at bob's feet");
        bool icHere = false;
        for (const InterestCentre& ic : gInterestCentres)
            if (ic.body == b->id && Vector3Distance(ic.local, S.far) < 20.0f) icHere = true;
        if (!icHere) {
            if (c.clock - S.t0 > 20.0) c.fail("no interest centre at bob's spot 20 s after the teleport");
            return false;
        }
        // (the chest placed, and the mine_cache loot queued for it as a save line is: the host fills it when bob stands near)
        Plot* plot = b->plots->plotFor(S.far, 0.0f, true);
        S.plot = plot->id;
        const Int3 cell = plot->cellAt(plot->toPlot(DVec3(S.far)));
        const int i0 = plot->partAt(cell);
        if (i0 >= 0) plot->remove(i0);
        if (!c.check("the chest placed", plot->place({ PartType::Chest, cell, 0, 0 }) >= 0)) return true;
        S.part = plot->partAt(cell);
        FILE* f = tmpfile();
        if (!c.check("tmpfile", f != nullptr)) return true;
        fprintf(f, "structure_loot %s %u %d mine_cache 777\n", b->name.c_str(), S.plot, S.part);
        fflush(f); rewind(f);
        char tok[64] = {};
        const bool queued = fscanf(f, " %63s", tok) == 1 && Structures_LoadLine(tok, f);
        fclose(f);
        c.check("the mine_cache loot line queued", queued);
        const Vector3 hostFeet = c.body->toLocalD(player.position).toFloat();
        c.check("the host's player is over 100 m from the chest", Vector3Distance(hostFeet, S.far) > 100.0f);
        return true;
    });
    s.step("the chest fills for bob while the host stays away", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!S.timed) { S.timed = true; S.t0 = c.clock; } // (the 25 s timer starts once: reset every frame it never fires)
        // (bob sends the host no player states, and left alone his body there drifts out of the loot range: hold it at the spot)
        Host_TeleportPlayer(c.world, S.bob.welcome.session, S.body, DVec3(S.far), false);
        c.waitingFor("coal in the chest at bob's feet");
        int coal = 0;
        for (const auto& kv : Factory::ChestContents(S.bodyId, S.plot, S.part)) if (kv.first == "coal") coal += kv.second;
        if (coal <= 0) {
            if (c.clock - S.t0 > 25.0) c.fail("the chest at bob's spot is still empty 25 s after he stood there");
            return false;
        }
        c.check("coal in the chest at bob's feet (mine_cache rolls coal 3-8 at chance 1)", coal >= 3);
        const Vector3 hostFeet = c.body->toLocalD(player.position).toFloat();
        c.check("the host's player is still over 100 m from the chest", Vector3Distance(hostFeet, S.far) > 100.0f);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
