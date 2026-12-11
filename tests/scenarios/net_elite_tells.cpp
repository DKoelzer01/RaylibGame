// net/elite-tells (#3622): eight elite hornhides (ids 1..8, Animals_TestMakeElite) and one plain hornhide pinned 2 m from bob;
// bob decodes each elite id from the MsgAnimals flags he recorded; no wind-up bit on pinned idle animals.
// Out of scope: only the flag bits replicate (docs/project/design/gear-rarity.md, PR C), so the elites' effects (shield, split
// pieces, venom) and the drawn tint are not checked on the client; there is no tell event to check.
#include "scenario.h"
#include "animals.h"
#include "creatures.h"
#include "fluid.h"
#include "hostserver.h"
#include "netclient.h"
#include "netproto.h"
#include "net.h"
#include "elitefx.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace {
// A frame at most every 1/60 s of wall time (as net/magic-state: a client polled thousands of times a second floods).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27967;
struct State {
    NetClient bob;
    double t0 = 0.0;
    bool skip = false;
    Vector3 at{}, face{};
    std::vector<std::pair<uint64_t, int>> want; // netId + elite id bob must decode (0: plain)
    int before = 0; bool spawned = false; bool checked = false;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void Update() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); }
uint32_t Bob() { return S.bob.welcome.session; }
void Pin() { for (const auto& w : S.want) { const int i = Animals_FindNet(w.first); if (i >= 0) Animals_TestPin(i, S.at, S.face); } }

// bob's eye as the server has him (body-local).
bool BobEye(ScenarioCtx& c, DVec3& eye) {
    uint64_t body = 0; DVec3 feet;
    if (!Host_PlayerLocal(c.world, Bob(), body, feet) || body != c.body->netId) return false;
    eye = feet + Vector3Scale(Vector3Normalize(feet.toFloat()), 1.6f);
    return true;
}
}

SCENARIO("net/elite-tells") {
    s.tags = { "multiplayer", "net", "elites" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-elite-tells.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 120.0;
    s.realTime = true; // joins over real sockets
    s.step("bob joins", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (the harness has no SKIP verdict: one passing check, said plainly)
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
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
    s.step("the host pins eight elites and a plain hornhide 2 m from bob", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        DVec3 eye;
        if (!BobEye(c, eye)) { c.waitingFor("bob's player on the scenario body"); return false; }
        if (!S.spawned) {
            const Vector3 up = Vector3Normalize(eye.toFloat());
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 0, 1 }));
            const Vector3 dir = Vector3Normalize(Vector3Add(up, Vector3Scale(side, 2.0f / c.field->radius)));
            S.at = Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
            S.face = Vector3Normalize(Vector3CrossProduct(side, up)); // side-on to bob
            S.before = Animals_Count();
            for (int id = 1; id <= 8; ++id) {
                Animals_Spawn(c.world, *c.body, "hornhide", S.at, 1, false, 0.01f);
                const int idx = Animals_Count() - 1;
                Animals_TestMakeElite(idx, id);
                S.want.push_back({ Animals_NetId(idx), id });
            }
            Animals_Spawn(c.world, *c.body, "hornhide", S.at, 1, false, 0.01f);
            S.want.push_back({ Animals_NetId(Animals_Count() - 1), 0 });
            if (!c.check("nine hornhides spawned", Animals_Count() - S.before == 9)) { c.fail("no dummies"); return true; }
            S.t0 = c.clock;
            S.spawned = true;
        }
        Pin();
        return true;
    });
    s.step("bob decodes the elite ids", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        Pin();
        if (!S.checked) {
            for (const auto& w : S.want) {
                if (S.bob.animalFlags.find(w.first) == S.bob.animalFlags.end()) {
                    c.waitingFor("bob's animal flags");
                    if (c.clock - S.t0 > 25.0) { c.fail("bob did not hear the animals"); return true; }
                    return false;
                }
            }
            for (const auto& w : S.want) {
                const uint8_t flags = S.bob.animalFlags[w.first];
                c.eq(TextFormat("bob decodes elite id %d", w.second), Elite_FromNetBits(flags), w.second);
                c.eq(TextFormat("no wind-up bit on the pinned idle animal %d", w.second), (int)(flags & 4), 0);
            }
            S.checked = true;
            c.eq("sends the transport refused", Net_SendFailures(), 0);
            NetClient_Disconnect(S.bob);
            return true;
        }
        return false;
    });
}
