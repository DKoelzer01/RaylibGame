// net/settlers (#5576): a joined player is sent the host's settlers, asks the survivor to join, and gets the answer and
// the settlement's lines. The joined client is in this process, so the mirror itself is the unit test
// SettlerBody.AClientMirrorsEasesAndExpiresTheList; here the messages it would apply are read off the client.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "plots.h"
#include "settlerarrival.h"
#include "settlerbody.h"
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
constexpr uint16_t kPort = 27974;
struct State {
    NetClient bob;
    double t0 = 0.0;
    bool skip = false;
    uint64_t survivor = 0;
    int results = 0; // RecruitResult messages before the ask
} S;
void UpdateAll() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); }
const NetSettler* Heard(uint64_t netId) {
    for (const NetSettler& s : S.bob.lastSettlers.settlers) if (s.netId == netId) return &s;
    return nullptr;
}
Settler* Survivor() {
    for (Settler& s : Settlers()) if (s.netId == S.survivor) return &s;
    return nullptr;
}
bool Told(const char* line) {
    for (const MsgChat& m : S.bob.chat) if (m.from == 0 && m.text == line) return true;
    return false;
}
void Ask() { S.results = S.bob.recruitResults; NetClient_Recruit(S.bob, S.survivor); }
}

SCENARIO("net/settlers") {
    s.tags = { "multiplayer", "net", "civ" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-settlers.sav", "--port", std::to_string(kPort) };
    s.timeout = 120.0;
    s.realTime = true;
    s.step("bob joins and is sent the waiting survivor", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) {
            Scenario_NotListening(c);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob");
            S.t0 = c.clock;
        }
        UpdateAll();
        c.waitingFor(TextFormat("bob %s, %d settler lists", NetClient_StateName(S.bob.state), S.bob.settlerMsgs));
        for (const Settler& o : Settlers()) if (o.waiting) S.survivor = o.netId;
        const NetSettler* n = S.survivor ? Heard(S.survivor) : nullptr;
        if (!n) {
            if (c.clock - S.t0 > 40.0) c.fail("bob was sent no survivor in 40 s");
            return false;
        }
        c.check("as waiting", n->waiting);
        c.eq("on the host's body", (int)(n->body == c.body->netId), 1);
        Ask(); // about 150 m away: refused without an answer
        return true;
    });
    s.step("an ask from far away is refused; beside them with no base, bob hears why", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        static int stage = 0;
        UpdateAll();
        Settler* sv = Survivor();
        if (!c.check("the survivor is there", sv != nullptr)) return true;
        if (stage == 0) {
            if (c.t < 1.0) return false;
            c.eq("no answer to the far ask", S.bob.recruitResults, S.results);
            c.check("still waiting", sv->waiting);
            uint64_t body = 0; DVec3 at{};
            if (!c.check("bob's place", Host_PlayerLocal(c.world, S.bob.welcome.session, body, at))) return true;
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(Vector3Normalize(at.toFloat()), { 1, 0, 0 }));
            sv->pos = at + DVec3(Vector3Scale(side, 2.0f));
            Ask();
            stage = 1;
            return false;
        }
        if (S.bob.recruitResults == S.results) return false;
        c.eq("no base yet", (int)S.bob.lastRecruit.code, (int)kNetRecruitNoBase);
        c.check("still waiting without a base", sv->waiting);
        stage = 0;
        return true;
    });
    s.step("with a base, the ask recruits them and bob sees them join", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        static bool asked = false;
        UpdateAll();
        if (!asked) {
            const Vector3 d = c.spawnDirLocal();
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(d, { 1, 0, 0 }));
            const Vector3 at = Vector3Normalize(Vector3Add(d, Vector3Scale(side, 20.0f / c.field->radius))); // 20 m off the spawn
            if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
            Plot* plot = c.body->plots->plotFor(Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f), 0.0f, true);
            PlotSet::MarkFounded(*plot); // the player's base
            plot->place(Part{ PartType::Bed, { 0, 0, 0 }, 0, 0 });
            Ask();
            asked = true;
            return false;
        }
        const NetSettler* n = Heard(S.survivor);
        c.waitingFor("the answer and a list with them joined");
        if (S.bob.recruitResults == S.results || !n || n->waiting) return false;
        c.eq("joined", (int)S.bob.lastRecruit.code, (int)kNetRecruitJoined);
        const Settler* sv = Survivor();
        c.check("on the host too", sv && !sv->waiting);
        asked = false;
        return true;
    });
    s.step("an arrival is told to bob", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        static bool due = false;
        UpdateAll();
        if (!due) {
            if (Settlers_Arrival().nextTime < 0.0) return false;
            Settlers_Arrival().nextTime = WorldTime();
            due = true;
            return false;
        }
        c.waitingFor("the arrival line and the new settler");
        if (!Told("A settler has arrived") || S.bob.lastSettlers.settlers.size() < 2) return false;
        due = false;
        return true;
    });
    s.step("no send failures", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
