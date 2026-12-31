// net/rift-travel (#3859): a joined player repairs both ends of the rift gate and travels through it. The game hosts
// (--host; needs a GameNetworkingSockets build) and one in-process client, "bob", joins and predicts his own player
// from empty inputs, as a game would. He is put beside one end (the host builds its fallen arch round him), repairs it
// (filled by the test, then RiftRequest), breaks a piece of the repaired arch, repairs the other end, and jumps about 6 km back. Checked: the
// relics and blocks are taken once; a repaired arch's piece refunds only itself; after the jump the host's copy and
// bob's predicted player agree, stand on the ground and are not inside it.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "plots.h"
#include "player.h"
#include "structures.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <thread>
#include <vector>

namespace {
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27996;
constexpr const char* kItems[] = { "ancient_relic", "relic_shard", "relic_dust", "quartz", "quartz_block", "amethyst_block" };
constexpr int kKinds = 6;
struct State {
    NetClient bob;
    std::unique_ptr<Player> p;
    long long stepped = 0;
    Vector3 end[2]{}, start{};
    int stage = 0, answers = 0, sent0[kKinds]{};
    double t0 = 0.0, sentAt = -1.0, settledAt = -1.0;
    size_t parts0 = 0;
    bool skip = false, filled = false;
} S;

void Step(ScenarioCtx& c) {
    RealTime();
    NetClient_Update(S.bob);
    if (!S.p || S.bob.state != NetClient::State::Joined) return;
    for (; S.stepped < SimTick(); ++S.stepped) { PlayerInput in; in.enabled = true; NetClient_Step(S.bob, c.world, *S.p, in); }
}
uint32_t Bob() { return S.bob.welcome.session; }
int Count(const char* item) { return Host_ItemCount(Bob(), item); }
void Snapshot() { for (int i = 0; i < kKinds; ++i) S.sent0[i] = Count(kItems[i]); }
std::string Spent() {
    std::string s;
    for (int i = 0; i < kKinds; ++i) if (Count(kItems[i]) != S.sent0[i]) s += TextFormat("%s %+d; ", kItems[i], Count(kItems[i]) - S.sent0[i]);
    return s;
}
int SpentOf(int i) { return S.sent0[i] - Count(kItems[i]); }
Plot* ArchPlot(ScenarioCtx& c, int k) {
    if (c.body->plots)
        for (auto& p : c.body->plots->plots)
            if (p->partCount() > 0 && Vector3Distance(p->origin.toFloat(), S.end[k]) < 8.0f) return p.get();
    return nullptr;
}
void PutBeside(ScenarioCtx& c, int k) {
    const Vector3 up = Vector3Normalize(S.end[k]);
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, { 0, 1, 0 }));
    const Vector3 d = Vector3Normalize(Vector3Add(S.end[k], Vector3Scale(side, 3.0f)));
    const Vector3 at = Vector3Scale(d, c.field->radius + c.field->elevation(d) + 1.5f);
    Host_TeleportPlayer(c.world, Bob(), c.body->netId, DVec3{ at.x, at.y, at.z }, false);
}
// Sends one request (at most one every 0.7 s: the server's rate line); true once its answer is here.
bool Ask(ScenarioCtx& c, NetRiftOp op, int k, NetRiftCode& code) {
    if (S.sentAt < 0.0) {
        Snapshot();
        S.answers = S.bob.riftResultMsgs;
        NetClient_SendRift(S.bob, op, c.body->netId, (uint8_t)k);
        S.sentAt = c.t;
        return false;
    }
    if (S.bob.riftResultMsgs == S.answers || c.t - S.sentAt < 0.7) {
        if (c.t - S.sentAt > 8.0) { c.fail(TextFormat("no answer to a rift request at stage %d", S.stage)); S.skip = true; }
        return false;
    }
    code = S.bob.lastRift.code;
    S.sentAt = -1.0;
    return true;
}
// Bob beside end k, the arch built and known to him, and him at rest.
bool Arrive(ScenarioCtx& c, int k) {
    if (S.settledAt < 0.0) { PutBeside(c, k); S.settledAt = c.t; }
    const auto it = S.bob.riftEnds.find({ c.body->netId, (uint8_t)k });
    c.waitingFor(TextFormat("end %d: plot %s, told %s, %d jobs", k, ArchPlot(c, k) ? "there" : "not there", it != S.bob.riftEnds.end() ? "yes" : "no", Structures_JobsPending()));
    if (!ArchPlot(c, k) || Structures_JobsPending() > 0 || it == S.bob.riftEnds.end() || it->second.plot == 0) { if (c.t - S.settledAt > 5.0) S.settledAt = -1.0; return false; }
    return c.t - S.settledAt > 4.0;
}
// The client's player and the host's copy of it, near end k: together, on the ground, not inside it.
void CheckStanding(ScenarioCtx& c, int k, const char* when) {
    uint64_t body = 0; DVec3 host;
    if (!c.check(TextFormat("%s: the host has bob", when), Host_PlayerLocal(c.world, Bob(), body, host) && body == c.body->netId)) return;
    const DVec3 mine = c.body->toLocalD(S.p->position);
    c.check(TextFormat("%s: client and host agree", when), (mine - host).length() < 0.5, TextFormat("%.3f m apart", (mine - host).length()));
    for (const auto& [who, at] : { std::pair<const char*, DVec3>{ "host", host }, { "client", mine } }) {
        const Vector3 f = at.toFloat(), up = Vector3Normalize(f);
        const float above = Vector3Length(f) - (c.field->radius + c.field->elevation(up));
        c.check(TextFormat("%s: %s is by end %d", when, who, k), Vector3Distance(f, S.end[k]) < 10.0f, TextFormat("%.1f m", Vector3Distance(f, S.end[k])));
        c.check(TextFormat("%s: %s is at ground height", when, who), above > -3.0f && above < 4.0f, TextFormat("%.2f m over the field's surface", above));
        c.check(TextFormat("%s: %s is not inside the ground", when, who), c.body->densityAt(Vector3Add(f, Vector3Scale(up, 0.6f))) < ISO_LEVEL);
    }
    c.check(TextFormat("%s: the client's player is grounded", when), S.p->grounded);
}
}

SCENARIO("net/rift-travel") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day", "--host", "saves/scenario-net-rift-travel.sav", "--port", std::to_string(kPort) };
    s.timeout = 600.0;
    s.realTime = true;

    s.step("bob joins", 180.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (S.bob.state == NetClient::State::Idle) {
            if (c.T < 1.0 || !WorldIdle()) return false;
            if (!Host_Listening()) { Scenario_NotListening(c); S.skip = true; return true; }
            NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob");
        }
        Step(c);
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (S.bob.state != NetClient::State::Joined || S.bob.syncing || !S.bob.haveOwn) return false;
        Planetoid* b = Planetoid::findNet(S.bob.own.body);
        if (!c.check("bob is on the scenario's body", b == c.body) || !c.check("Terra has two rift ends", Structures_TestRiftEnd(*c.body, 0, S.end[0], S.start) && Structures_TestRiftEnd(*c.body, 1, S.end[1], S.start))) { S.skip = true; return true; }
        c.check("the ends are kilometres apart", Vector3Distance(S.end[0], S.end[1]) > 5000.0f, TextFormat("%.0f m", Vector3Distance(S.end[0], S.end[1])));
        S.p = std::make_unique<Player>();
        S.p->spawnOn(c.world, *b, b->dirToWorld(Vector3Normalize(S.bob.own.local.toFloat())));
        S.p->applyNetState(c.world, NetClient_FromMsg(S.bob.own));
        S.stepped = SimTick();
        return true;
    });
    s.step("bob goes to the first end: its fallen arch is built round him", 300.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Step(c);
        if (!Arrive(c, 0)) return false;
        S.parts0 = (size_t)ArchPlot(c, 0)->partCount();
        c.check("the end is told as not repaired", !S.bob.riftEnds[{ c.body->netId, 0 }].repaired);
        return true;
    });
    s.step("repair the first end", 90.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Step(c);
        NetRiftCode code{};
        if (S.stage == 0) { // the arch not filled, then filled and no relics
            if (!Ask(c, NetRiftOp::Complete, 0, code)) return false;
            if (!S.filled) {
                c.check("unfilled: Unfilled", code == NetRiftCode::Unfilled, TextFormat("code %d", (int)code));
                c.check("and nothing is built", (size_t)ArchPlot(c, 0)->partCount() == S.parts0);
                c.eq("pieces filled", Structures_TestFillRift(*c.body, S.start, 0), 9);
                S.filled = true;
                return false;
            }
            c.check("without the relics: NeedPieces", code == NetRiftCode::NeedPieces, TextFormat("code %d", (int)code));
            Host_TestGive(Bob(), "ancient_relic", 1); Host_TestGive(Bob(), "relic_shard", 2); Host_TestGive(Bob(), "relic_dust", 4);
            Host_TestGive(Bob(), "quartz_block", 30);
            S.stage = 1;
            return false;
        }
        if (S.stage == 1) {
            if (!Ask(c, NetRiftOp::Complete, 0, code)) return false;
            c.check("repaired", code == NetRiftCode::Repaired, TextFormat("code %d", (int)code));
            c.check("the relics of the first end are taken", SpentOf(0) == 1 && SpentOf(1) == 1 && SpentOf(2) == 2, Spent());
            c.check("no blocks are taken", SpentOf(4) == 0 && SpentOf(5) == 0, Spent());
            c.check("the arch stands whole", (size_t)ArchPlot(c, 0)->partCount() > S.parts0);
            c.check("bob is told it is repaired", S.bob.riftEnds[{ c.body->netId, 0 }].repaired);
            S.stage = 2;
            return false;
        }
        if (S.stage == 2) {
            if (!Ask(c, NetRiftOp::Complete, 0, code)) return false;
            c.check("a second repair: AlreadyRepaired", code == NetRiftCode::AlreadyRepaired, TextFormat("code %d", (int)code));
            c.check("and nothing more is taken", Spent().empty(), Spent());
            S.stage = 3;
            return false;
        }
        if (!Ask(c, NetRiftOp::Travel, 0, code)) return false;
        c.check("one end repaired: NotRepaired", code == NetRiftCode::NotRepaired, TextFormat("code %d", (int)code));
        c.check("no charge taken", Spent().empty(), Spent());
        S.stage = 4;
        return true;
    });
    s.step("breaking a piece of the repaired arch returns only that piece", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Step(c);
        Plot* plot = ArchPlot(c, 0);
        if (S.stage == 4) {
            int at = -1;
            for (int i = 0; i < (int)plot->parts.size(); ++i) // the highest quartz cube: a lintel cell
                if (plot->parts[i].type == PartType::Cube && (at < 0 || plot->parts[i].origin.y > plot->parts[at].origin.y)) at = i;
            if (!c.check("the arch has a cube", at >= 0)) { S.skip = true; return true; }
            Snapshot();
            S.parts0 = (size_t)plot->partCount();
            NetClient_RequestPart(S.bob, *c.body, plot, {}, plot->parts[at], true, at);
            S.stage = 5; S.t0 = c.t;
            return false;
        }
        if (S.stage == 5) {
            c.waitingFor("the piece to come off");
            if ((size_t)plot->partCount() == S.parts0 || c.t - S.t0 < 0.7) {
                if (c.t - S.t0 > 8.0) { c.fail("the piece did not come off"); S.skip = true; return true; }
                return false;
            }
            c.check("only the block comes back", Count("quartz_block") > S.sent0[4] && SpentOf(0) == 0 && SpentOf(1) == 0 && SpentOf(2) == 0, Spent());
            S.stage = 6;
            return false;
        }
        NetRiftCode code{};
        if (!Ask(c, NetRiftOp::Complete, 0, code)) return false;
        c.check("the gate stays repaired", code == NetRiftCode::AlreadyRepaired, TextFormat("code %d", (int)code));
        c.check("and rebuilding charges nothing", Spent().empty(), Spent());
        S.stage = 7;
        S.settledAt = -1.0;
        return true;
    });
    s.step("bob goes to the other end", 300.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Step(c);
        return Arrive(c, 1);
    });
    s.step("repair the other end", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Step(c);
        NetRiftCode code{};
        if (S.sentAt < 0.0) c.eq("pieces filled at the other end", Structures_TestFillRift(*c.body, S.start, 1), 9);
        if (!Ask(c, NetRiftOp::Complete, 1, code)) return false;
        c.check("repaired", code == NetRiftCode::Repaired, TextFormat("code %d", (int)code));
        c.check("the second end takes no ancient relic", SpentOf(0) == 0 && SpentOf(1) == 1 && SpentOf(2) == 2, Spent());
        c.check("bob is told both are repaired", S.bob.riftEnds[{ c.body->netId, 0 }].repaired && S.bob.riftEnds[{ c.body->netId, 1 }].repaired);
        Host_TestGive(Bob(), "quartz", 1); // the jump's charge
        S.settledAt = -1.0;
        return true;
    });
    s.step("bob jumps back to the first end", 120.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Step(c);
        if (S.settledAt < 0.0) {
            NetRiftCode code{};
            if (!Ask(c, NetRiftOp::Travel, 1, code)) return false;
            if (!c.check("travelled", code == NetRiftCode::Travelled, TextFormat("code %d", (int)code))) { S.skip = true; return true; }
            c.check("one charge taken", SpentOf(3) == 1 && SpentOf(2) == 0, Spent());
            S.settledAt = c.t;
            return false;
        }
        c.waitingFor("bob to land");
        if (c.t - S.settledAt < 6.0) return false;
        CheckStanding(c, 0, "6 s after the jump");
        S.bob.worstError = 0.0;
        S.settledAt = c.t;
        S.stage = 8;
        return true;
    });
    s.step("and stays there", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Step(c);
        c.waitingFor("a few more seconds");
        if (c.t - S.settledAt < 5.0) return false;
        CheckStanding(c, 0, "11 s after the jump");
        c.check("no correction since", S.bob.worstError < 0.5, TextFormat("%.3f m", S.bob.worstError));
        NetClient_Disconnect(S.bob);
        return true;
    });
}
