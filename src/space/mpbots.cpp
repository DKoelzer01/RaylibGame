#include "mpbots.h"
#include "hostserver.h"
#include "net.h"
#include "netclient.h"
#include "player.h"
#include "playerinput.h"
#include "simclock.h"
#include "worldtypes.h"

#include <raylib.h>
#include <raymath.h>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>
#include <unordered_map>

// See mpbots.h (#347).
namespace {
struct Bot {
    NetClient c;
    std::unique_ptr<Player> self;   // the predicted player (as the local player is in a game)
    std::string name;
    uint32_t session = 0;           // from the first join
    double joinMs = -1.0;           // connect -> Joined
    int lastPongs = 0, lastStates = 0, lastCorrections = 0;
    bool gone = false;              // left this churn round
    bool synced = false;
    double serverGap = -1.0;        // predicted vs the server's player at the end of the walk (m)
};
std::vector<Bot> bots;
uint16_t port = 0;
int phase = -1, churnRound = 0;
long long stepped = 0;
double t0 = 0.0, phaseT = 0.0, connectT = 0.0;
bool warm = false;
std::vector<double> joinMs, rtts, rejoinMs;
int sessionsKept = 0, rejoins = 0, onlineChecks = 0, onlineOk = 0;
float watchWorst = 0.0f; std::vector<DVec3> watchLast; std::vector<bool> watchSeen; // bot1 watching the others: speed / scripted speed
long long walkTicks = -1; double walkDropped = 0.0, walkStartDropped = 0.0, walkWall = 0.0, walkStartWall = 0.0; long long walkStartTick = 0;
float ScriptSpeed(size_t k) { return k % 3 == 1 ? 12.0f : 6.0f; } // m/s: walkSpeed 6, sprint x2 (crouching is slower)
FILE* csv = nullptr; int csvBot = 0; // RAYLIBGAME_MP_CSV_BOT=N: trace bot N (1-based) instead of bot1
const int kRounds = 3;
const double kWalkSeconds = 8.0, kWarmSeconds = 1.5;

std::string extAddr;      // #348: a server in another process (--bots N with --join); "" = the --host in this one
double soakSeconds = 0.0; // #348: walk this long, then report (no churn)
const char* Addr() { return extAddr.empty() ? TextFormat("127.0.0.1:%d", port) : extAddr.c_str(); }
double Pct(std::vector<double> v, double p) {
    if (v.empty()) return -1.0;
    std::sort(v.begin(), v.end());
    return v[std::min(v.size() - 1, (size_t)(p * (v.size() - 1) + 0.5))];
}
bool AllJoined() { for (const Bot& b : bots) if (!b.gone && b.c.state != NetClient::State::Joined) return false; return true; }

// The scripted inputs (one per sim step): bot k walks a circle (turning 30 deg/s), sprints in a wider one with a jump every
// second, or crouch-walks a zigzag, by k % 3.
PlayerInput Script(int k, long long step, Player& p) {
    PlayerInput in;
    in.hold(Act::Forward);
    const float turn = k % 3 == 1 ? 15.0f : k % 3 == 2 ? (step / 90 % 2 ? 40.0f : -40.0f) : 30.0f; // deg/s
    if (k % 3 == 1) { in.hold(Act::Sprint); if (step % 60 == 0) in.press(Act::Jump); }
    if (k % 3 == 2) in.hold(Act::Down);
    p.forward = Vector3RotateByAxisAngle(p.forward, p.up, turn * DEG2RAD / 60.0f);
    return in;
}

double GapLimit(size_t k);
// #339: each bot's estimate of the server's world time (pong + half the round trip) against the clock (one clock here).
const double kClockTolerance = 0.1; // s: jitter and the round trip's asymmetry
double ClockWorst() { double w = 0.0; for (const Bot& b : bots) w = std::max(w, b.c.worstClockError); return w; }
struct BotCheck { std::string name; bool synced; int states; double worstError; int corrections; double serverGap; double gapLimit; bool checkGap; };
std::vector<std::string> MovedFailures(const std::vector<BotCheck>& checks, float watchWorst, double clockWorst) {
    std::vector<std::string> failures;
    char buf[256];
    for (const BotCheck& c : checks) {
        if (!c.synced) { std::snprintf(buf, sizeof buf, "bench: mp-bots: FAIL %s: not synced", c.name.c_str()); failures.push_back(buf); }
        if (c.states < 80) { std::snprintf(buf, sizeof buf, "bench: mp-bots: FAIL %s: states %d, limit >= 80", c.name.c_str(), c.states); failures.push_back(buf); }
        if (c.worstError >= 0.5) { std::snprintf(buf, sizeof buf, "bench: mp-bots: FAIL %s: worst error %.3f m, limit < 0.500 m", c.name.c_str(), c.worstError); failures.push_back(buf); }
        if (c.corrections * 10 > c.states) { std::snprintf(buf, sizeof buf, "bench: mp-bots: FAIL %s: corrections %d of %d states, limit at most 1 in 10", c.name.c_str(), c.corrections, c.states); failures.push_back(buf); }
        if (c.checkGap && c.serverGap < 0.0) { std::snprintf(buf, sizeof buf, "bench: mp-bots: FAIL %s: server gap not measured", c.name.c_str()); failures.push_back(buf); }
        if (c.checkGap && c.serverGap > c.gapLimit) { std::snprintf(buf, sizeof buf, "bench: mp-bots: FAIL %s: server gap %.2f m, limit <= %.2f m", c.name.c_str(), c.serverGap, c.gapLimit); failures.push_back(buf); }
    }
    if (watchWorst >= 2.0f) { std::snprintf(buf, sizeof buf, "bench: mp-bots: FAIL watch: worst %.2f x scripted speed, limit < 2.00 x", (double)watchWorst); failures.push_back(buf); }
    if (clockWorst >= kClockTolerance) { std::snprintf(buf, sizeof buf, "bench: mp-bots: FAIL clock: worst %.1f ms, limit < 100.0 ms", clockWorst * 1000.0); failures.push_back(buf); }
    return failures;
}
std::vector<BotCheck> BotChecks() {
    std::vector<BotCheck> checks;
    for (size_t k = 0; k < bots.size(); ++k) {
        const Bot& b = bots[k];
        checks.push_back(BotCheck{b.name, b.synced, b.c.states, b.c.worstError, b.c.corrections, b.serverGap, GapLimit(k), extAddr.empty()});
    }
    return checks;
}
void Finish(const char* why, bool movedOk, bool pass) {
    const NetConditions nc = Net_GetConditions();
    const NetLinkStats ls = Net_GetLinkStats();
    printf("bench: mp-bots: conditions lag %.0f ms, jitter %.0f ms, loss %.1f%%, reorder %.1f%% (seed %u); link: %llu sent, %llu dropped, %llu delayed, %llu reordered, %llu retransmits\n",
           nc.lagMs, nc.jitterMs, nc.lossPct, nc.reorderPct, nc.seed, (unsigned long long)ls.sent, (unsigned long long)ls.dropped,
           (unsigned long long)ls.delayed, (unsigned long long)ls.reordered, (unsigned long long)ls.retransmits);
    printf("bench: mp-bots: timings: join p50 %.0f / max %.0f ms; rtt p50 %.0f / p95 %.0f / max %.0f ms (%zu pongs); rejoin p50 %.0f / max %.0f ms\n",
           Pct(joinMs, 0.5), Pct(joinMs, 1.0), Pct(rtts, 0.5), Pct(rtts, 0.95), Pct(rtts, 1.0), rtts.size(), Pct(rejoinMs, 0.5), Pct(rejoinMs, 1.0));
    for (const Bot& b : bots)
        printf("bench: mp-bots: %s (session %u): %d own states, prediction off by %.3f m at worst (%.3f last), %d corrections; %.2f m from the server at the end (limit %.2f m)\n",
               b.name.c_str(), b.session, b.c.states, b.c.worstError, b.c.lastError, b.c.corrections, b.serverGap, GapLimit(&b - bots.data()));
    for (const std::string& line : MovedFailures(BotChecks(), watchWorst, ClockWorst())) printf("%s\n", line.c_str());
    if (walkTicks >= 0) printf("bench: mp-bots: walk window: %lld sim ticks (%.2f s of sim time, %.2f s wall), %.3f s dropped by the 6-step cap\n", walkTicks, (double)walkTicks / 60.0, walkWall, walkDropped);
    printf("bench: mp-bots: %zu bots joined %zu; moved ok %d (bot1 saw the others move at most %.2f x their scripted speed); world clock estimate off by %.0f ms at worst (#339); churn %d of %d rounds: %d rejoins kept their session %d, "
           "online count right %d of %d; %s after %.1f s -> %s\n",
           bots.size(), joinMs.size(), (int)movedOk, watchWorst, ClockWorst() * 1000.0, churnRound, kRounds, rejoins, sessionsKept, onlineOk, onlineChecks, why, GetTime() - t0, pass ? "PASS" : "FAIL");
    for (Bot& b : bots) if (!b.gone) NetClient_Disconnect(b.c);
    if (csv) { fclose(csv); csv = nullptr; }
    phase = -1;
}
// The predicted player runs ahead of the server's by about its speed x the round trip (its inputs are still on the way).
double GapLimit(size_t k) { const double rtt = std::max(0.0, Pct(rtts, 0.95)) / 1000.0; return ScriptSpeed(k) * rtt + 0.5; }
bool MovedOk() { return MovedFailures(BotChecks(), watchWorst, ClockWorst()).empty(); }
}

// The soak (#348): N bots walked `secs` against a server in another process. Each must still be connected; the client
// side of the numbers (round trips, prediction, what each received per second). The server prints its own side.
void FinishSoak(double secs) {
    int connected = 0, worstCorr = 0; double worstErr = 0.0, recvMax = 0.0, recvSum = 0.0, sentSum = 0.0;
    std::unordered_map<uint32_t, NetTraffic> tr; for (auto& [c, t] : Net_Traffic()) tr[c] = t;
    for (const Bot& b : bots) {
        connected += b.c.state == NetClient::State::Joined ? 1 : 0;
        worstErr = std::max(worstErr, b.c.worstError);
        worstCorr = std::max(worstCorr, b.c.states > 0 ? b.c.corrections * 1000 / b.c.states : 0);
        const NetTraffic t = tr.count(b.c.conn) ? tr[b.c.conn] : NetTraffic{};
        recvSum += t.recvBytes; sentSum += t.sentBytes; recvMax = std::max(recvMax, (double)t.recvBytes);
    }
    const double n = (double)std::max<size_t>(1, bots.size()), s = std::max(1.0, secs);
    const NetConditions nc = Net_GetConditions();
    const bool pass = connected == (int)bots.size() && worstErr < 0.5;
    printf("bench: mp-soak: %zu bots for %.0f s (lag %.0f ms, jitter %.0f, loss %.1f%%): %d still connected; rtt p50 %.0f / p95 %.0f / max %.0f ms; "
           "prediction off by %.3f m at worst, at most %.1f%% of states corrected; each bot received %.1f kB/s (max %.1f), sent %.1f kB/s -> %s\n",
           bots.size(), secs, nc.lagMs, nc.jitterMs, nc.lossPct, connected, Pct(rtts, 0.5), Pct(rtts, 0.95), Pct(rtts, 1.0), worstErr, worstCorr / 10.0,
           recvSum / n / s / 1000.0, recvMax / s / 1000.0, sentSum / n / s / 1000.0, pass ? "PASS" : "FAIL");
    // Per bot: its own state's rate (interest management must never thin it: 30 a second at 30 Hz snapshots, less what is
    // lost), corrections and the worst error - which bot drifts, and whether its own updates were short.
    const double counted = std::max(1.0, secs - kWarmSeconds); // the counters restart once the walk settles
    for (const Bot& b : bots)
        printf("bench: mp-soak:   %s: own states %.1f/s, %.1f%% corrected, worst %.3f m, rtt %.0f ms%s\n", b.name.c_str(), b.c.states / counted,
               b.c.states > 0 ? 100.0 * b.c.corrections / b.c.states : 0.0, b.c.worstError, b.c.rttMs, b.c.state == NetClient::State::Joined ? "" : " (disconnected)");
    for (Bot& b : bots) NetClient_Disconnect(b.c);
    phase = -1;
}

bool MpBots_Active() { return phase >= 0; }

void MpBots_Start(int count, uint16_t p, const std::string& address, double soak) {
    extAddr = address; soakSeconds = soak; walkTicks = -1;
    port = p;
    bots.clear();
    bots.resize((size_t)std::max(1, count));
    for (size_t i = 0; i < bots.size(); ++i) bots[i].name = "bot" + std::to_string(i + 1);
    joinMs.clear(); rtts.clear(); rejoinMs.clear();
    watchWorst = 0.0f; watchLast.assign(bots.size(), DVec3{}); watchSeen.assign(bots.size(), false);
    phase = 0; churnRound = 0; warm = false; sessionsKept = rejoins = onlineChecks = onlineOk = 0;
    t0 = GetTime();
    csvBot = getenv("RAYLIBGAME_MP_CSV_BOT") ? std::max(0, atoi(getenv("RAYLIBGAME_MP_CSV_BOT")) - 1) : 0;
    if (const char* path = getenv("RAYLIBGAME_MP_CSV")) { // per-state trace of bot1 (#347: for #327's prediction work)
        csv = fopen(path, "w");
        if (csv) fprintf(csv, "client_tick,server_tick,ack_input,server_x,server_y,server_z,client_x,client_y,client_z,error_m,corrected\n");
    }
}

bool MpBots_Update(Scene& world) {
    if (phase < 0) return true;
    const double now = GetTime();
    for (Bot& b : bots) {
        if (b.gone) continue;
        NetClient_Update(b.c);
        if (b.c.pongs != b.lastPongs) { if (b.c.rttMs >= 0.0) rtts.push_back(b.c.rttMs); b.lastPongs = b.c.pongs; }
    }
    if (extAddr.empty() && !Host_Listening()) {
        if (!Net_Available()) { printf("bench: mp-bots: built without ENABLE_GNS -> SKIP\n"); phase = -1; return true; }
        Finish("the host is not listening", false, false); return true;
    }
    if (now - t0 > 150.0 + soakSeconds) { Finish("timed out", false, false); return true; }
    switch (phase) {
    case 0: // everyone connects at once
        for (Bot& b : bots) NetClient_Connect(b.c, Addr(), b.name);
        connectT = now; phase = 1;
        break;
    case 1: { // joins; each bot's player starts where the server put it
        bool ready = true;
        for (Bot& b : bots) {
            if (b.joinMs < 0.0 && b.c.state == NetClient::State::Joined) { b.joinMs = (now - connectT) * 1000.0; joinMs.push_back(b.joinMs); b.session = b.c.welcome.session; }
            if (b.c.state == NetClient::State::Rejected || b.c.state == NetClient::State::Closed) { Finish(TextFormat("%s was %s", b.name.c_str(), NetClient_StateName(b.c.state)), false, false); return true; }
            if (!b.synced && b.c.state == NetClient::State::Joined && b.c.haveOwn)
                if (Planetoid* body = Planetoid::findNet(b.c.own.body)) {
                    b.self = std::make_unique<Player>();
                    b.self->spawnOn(world, *body, body->dirToWorld(Vector3Normalize(b.c.own.local.toFloat())));
                    b.self->applyNetState(world, NetClient_FromMsg(b.c.own));
                    b.synced = true;
                }
            ready = ready && b.synced;
        }
        if (ready) { phase = 2; phaseT = now; stepped = SimTick(); walkStartTick = SimTick(); walkStartDropped = gSimDropped; walkStartWall = now; }
        else if (now - connectT > 30.0) { Finish("joins or first states timed out", false, false); return true; }
        break;
    }
    case 2: { // scripted movement, each bot predicting itself
        for (; stepped < SimTick(); ++stepped)
            for (size_t k = 0; k < bots.size(); ++k) {
                Bot& b = bots[k];
                NetClient_Step(b.c, world, *b.self, Script((int)k, stepped, *b.self));
                if ((int)k == csvBot && csv && b.c.states != b.lastStates) {
                    const DVec3 cl = b.self->nearest ? b.self->nearest->toLocalD(b.self->position) : DVec3{};
                    fprintf(csv, "%u,%u,%u,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%d\n", b.c.tick, b.c.own.tick, b.c.own.ackInput, b.c.own.local.x, b.c.own.local.y, b.c.own.local.z,
                            cl.x, cl.y, cl.z, b.c.lastError, b.c.corrections != b.lastCorrections ? 1 : 0);
                }
                b.lastStates = b.c.states; b.lastCorrections = b.c.corrections;
            }
        if (!warm && now - phaseT > kWarmSeconds) { // the start settles first (as --test-net-move)
            warm = true; watchWorst = 0.0f;
            for (Bot& b : bots) { b.c.worstError = 0.0; b.c.corrections = 0; b.c.states = 0; b.lastStates = b.lastCorrections = 0; }
        }
        // bot1 draws the others: none may move faster than twice its scripted speed from frame to frame (as --test-net-move).
        for (size_t k = 1; k < bots.size(); ++k) {
            uint64_t vb = 0; DVec3 v{};
            if (NetClient_OtherView(bots[0].c, bots[k].c.welcome.session, vb, v)) {
                if (watchSeen[k] && warm && GetFrameTime() > 0.0f) watchWorst = std::max(watchWorst, (float)(v - watchLast[k]).length() / GetFrameTime() / ScriptSpeed(k));
                watchLast[k] = v; watchSeen[k] = true;
            }
        }
        if (now - phaseT > (soakSeconds > 0.0 ? soakSeconds : kWalkSeconds)) {
            if (soakSeconds > 0.0) { FinishSoak(now - phaseT); return true; }
            for (Bot& b : bots) {
                uint64_t sb = 0; DVec3 sl{};
                if (extAddr.empty() && Host_PlayerLocal(world, b.c.welcome.session, sb, sl) && b.self->nearest) b.serverGap = (b.self->nearest->toLocalD(b.self->position) - sl).length();
            }
            walkTicks = SimTick() - walkStartTick; walkDropped = gSimDropped - walkStartDropped; walkWall = now - walkStartWall;
            phase = 3; phaseT = now;
        }
        break;
    }
    case 3: // churn: half leave
        for (size_t i = 0; i < bots.size(); ++i) if ((int)(i % 2) == churnRound % 2) { NetClient_Disconnect(bots[i].c); bots[i].gone = true; }
        phase = 4; phaseT = now;
        break;
    case 4: { // the server sees them go
        int gone = 0; for (const Bot& b : bots) gone += b.gone ? 1 : 0;
        if (Host_OnlinePlayers() == (int)bots.size() - gone || now - phaseT > 20.0) {
            ++onlineChecks; onlineOk += Host_OnlinePlayers() == (int)bots.size() - gone ? 1 : 0;
            for (Bot& b : bots) if (b.gone) {
                const int st = b.c.states, co = b.c.corrections; const double we = b.c.worstError, le = b.c.lastError, wc = b.c.worstClockError; const NetClockFilter cf = b.c.clockFilter; // keep the walk's numbers for the report
                b.c = NetClient{}; b.c.states = st; b.c.corrections = co; b.c.worstError = we; b.c.lastError = le; b.c.worstClockError = wc; b.c.clockFilter = cf;
                b.lastPongs = 0; NetClient_Connect(b.c, Addr(), b.name); b.gone = false; b.joinMs = -2.0;
            }
            phase = 5; phaseT = now;
        }
        break;
    }
    case 5: // and come back to their sessions
        for (Bot& b : bots)
            if (b.joinMs == -2.0 && b.c.state == NetClient::State::Joined) {
                b.joinMs = 0.0; ++rejoins; rejoinMs.push_back((now - phaseT) * 1000.0);
                sessionsKept += b.c.welcome.session == b.session && b.c.welcome.reconnected ? 1 : 0;
            }
        if (AllJoined()) {
            ++onlineChecks; onlineOk += Host_OnlinePlayers() == (int)bots.size() ? 1 : 0;
            if (++churnRound >= kRounds) {
                const bool moved = MovedOk();
                const bool pass = moved && (int)joinMs.size() == (int)bots.size() && sessionsKept == rejoins && rejoins > 0 && onlineOk == onlineChecks;
                Finish("done", moved, pass);
                return true;
            }
            phase = 3; phaseT = now;
        } else if (now - phaseT > 30.0) { Finish("a rejoin timed out", MovedOk(), false); return true; }
        break;
    }
    return false;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
namespace {
BotCheck GoodBot() { return BotCheck{"bot1", true, 100, 0.1, 1, 0.2, 2.0, true}; }
bool HasLine(const std::vector<std::string>& lines, const std::string& needle) {
    for (const std::string& line : lines) if (line.find(needle) != std::string::npos) return true;
    return false;
}
} // namespace
TEST(MpBotsMoved, AllPassWhenEveryCheckHolds) {
    EXPECT_TRUE(MovedFailures({GoodBot()}, 1.0f, 0.05).empty());
    BotCheck boundary = GoodBot();
    boundary.states = 80; boundary.worstError = 0.499; boundary.corrections = 8;
    EXPECT_TRUE(MovedFailures({boundary}, 1.0f, 0.05).empty());
}
TEST(MpBotsMoved, PerBotFailuresNamedWithValueAndLimit) {
    BotCheck bad = GoodBot();
    bad.synced = false; bad.states = 79; bad.worstError = 0.5; bad.corrections = 9; bad.serverGap = 9.0; bad.gapLimit = 2.0;
    const std::vector<std::string> lines = MovedFailures({bad}, 1.0f, 0.05);
    ASSERT_EQ(lines.size(), 5u);
    EXPECT_TRUE(HasLine(lines, "not synced"));
    EXPECT_TRUE(HasLine(lines, "states 79, limit >= 80"));
    EXPECT_TRUE(HasLine(lines, "worst error 0.500 m"));
    EXPECT_TRUE(HasLine(lines, "corrections 9 of 79 states"));
    EXPECT_TRUE(HasLine(lines, "server gap 9.00 m, limit <= 2.00 m"));
    BotCheck corr = GoodBot();
    corr.states = 80; corr.corrections = 9;
    EXPECT_TRUE(HasLine(MovedFailures({corr}, 1.0f, 0.05), "corrections 9 of 80 states"));
    BotCheck noGap = GoodBot();
    noGap.checkGap = false; noGap.serverGap = -1.0;
    EXPECT_TRUE(MovedFailures({noGap}, 1.0f, 0.05).empty());
}
TEST(MpBotsMoved, UnmeasuredServerGapNamedNotMeasured) {
    BotCheck unmeasured = GoodBot();
    unmeasured.serverGap = -1.0;
    const std::vector<std::string> lines = MovedFailures({unmeasured}, 1.0f, 0.05);
    ASSERT_EQ(lines.size(), 1u);
    EXPECT_TRUE(HasLine(lines, "server gap not measured"));
    EXPECT_FALSE(HasLine(lines, "-1.00"));
}
TEST(MpBotsMoved, GlobalFailuresNamed) {
    const std::vector<std::string> lines = MovedFailures({GoodBot()}, 2.0f, 0.1);
    ASSERT_EQ(lines.size(), 2u);
    EXPECT_TRUE(HasLine(lines, "watch: worst 2.00 x"));
    EXPECT_TRUE(HasLine(lines, "clock: worst 100.0 ms"));
}
#endif
