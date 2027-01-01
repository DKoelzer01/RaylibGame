// net/public-id (#3134): no message to another client and no log line carries a player's uuid; the roster carries the
// public id the host works out of it. The game hosts (--host) and two raw connections join, so every byte the server
// sends each one is seen: bob first, then alice, who invites bob to her team and bob accepts (the team's member list).
#include "scenario.h"
#include "hostserver.h"
#include "net.h"
#include "netproto.h"
#include "playerrecord.h"
#include "world.h"
#include "utils/logger.h"
#include <chrono>
#include <cstdio>
#include <string>
#include <thread>
#include <vector>

namespace {
constexpr uint16_t kPort = 27999;
struct Raw {
    const char* name; const char* uuid;
    uint32_t conn = 0, session = 0; bool hello = false;
    std::string received; // every message's bytes
    std::vector<MsgRoster> rosters;
    size_t members = 0; bool invited = false;
};
struct State {
    Raw bob{ "bob", "b0b0b0b0-1111-4222-8333-444444444444" };
    Raw alice{ "alice", "a11ce000-5555-4666-8777-888888888888" };
    bool skip = false;
} S;

void Send(const Raw& c, const NetWriter& w) { Net_Send(c.conn, w.bytes.data(), (uint32_t)w.bytes.size(), true); }
void Say(const Raw& c, const char* text) { NetWriter w; NetWrite(w, MsgChat{ 0, text }); Send(c, w); }

void Pump(Raw& c) {
    std::this_thread::sleep_for(std::chrono::milliseconds(5)); // wall-clock: real sockets
    if (!c.conn) c.conn = Net_Connect(TextFormat("127.0.0.1:%d", kPort));
    if (!c.conn) return;
    Host_SetLocalClient(c.conn);
    if (!c.hello && Net_IsConnected(c.conn)) {
        MsgHello h; h.name = c.name; h.uuid = c.uuid; // (an empty build is not compared)
        NetWriter w; NetWrite(w, h); Send(c, w); c.hello = true;
    }
    for (const NetMessage& m : Host_TakeLocalClientMessages(c.conn)) {
        if (m.data.empty()) continue;
        c.received.append((const char*)m.data.data(), m.data.size());
        NetReader r(m.data.data() + 1, m.data.size() - 1);
        if (m.data[0] == (uint8_t)NetMsg::Welcome) { MsgWelcome x; if (NetRead(r, x)) c.session = x.session; }
        else if (m.data[0] == (uint8_t)NetMsg::Roster) { MsgRoster x; if (NetRead(r, x)) c.rosters.push_back(x); }
        else if (m.data[0] == (uint8_t)NetMsg::TeamState) { MsgTeamState x; if (NetRead(r, x)) { c.members = x.members.size(); c.invited = !x.invite.empty(); } }
    }
}
bool LogHas(const char* text) {
    Log_Flush();
    std::string all;
    if (FILE* f = fopen("log.txt", "rb")) {
        char buf[4096];
        for (size_t n; (n = fread(buf, 1, sizeof buf, f)) > 0;) all.append(buf, n);
        fclose(f);
    }
    return all.find(text) != std::string::npos;
}
}

SCENARIO("net/public-id") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-public-id.sav", "--port", std::to_string(kPort) };
    s.timeout = 120.0;
    s.realTime = true; // (#1972) joins over real sockets
    s.step("bob joins, then alice", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { Scenario_NotListening(c); S.skip = true; return true; }
        if (!S.bob.conn) for (const Raw* r : { &S.bob, &S.alice }) Teams_CreateSolo(r->uuid, r->name); // (fresh teams: the save outlives a run)
        c.waitingForWall("both to join");
        Pump(S.bob);
        if (S.bob.session) Pump(S.alice);
        return S.alice.session != 0;
    });
    s.step("alice invites bob to her team", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        static bool said = false;
        if (!said) { Say(S.alice, "/team invite bob"); said = true; }
        c.waitingForWall("the invite");
        Pump(S.bob); Pump(S.alice);
        return S.bob.invited;
    });
    s.step("bob accepts", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        static bool said = false;
        if (!said) { Say(S.bob, "/team accept"); said = true; }
        c.waitingForWall("the team of two");
        Pump(S.bob); Pump(S.alice);
        if (S.bob.members < 2 || S.alice.members < 2) return false;
        c.check("bob never receives alice's uuid", S.bob.received.find(S.alice.uuid) == std::string::npos);
        c.check("alice never receives bob's uuid", S.alice.received.find(S.bob.uuid) == std::string::npos);
        std::string id;
        if (!S.bob.rosters.empty()) for (const auto& e : S.bob.rosters.back().players) if (e.session == S.alice.session) id = e.publicId;
        c.check("bob's roster has alice's public id", id.size() == 32 && id == PlayerPublicId(S.alice.uuid), id);
        c.check("the host's log names alice by public id", LogHas(PlayerPublicId(S.alice.uuid).c_str()));
        c.check("the host's log has no uuid", !LogHas(S.alice.uuid) && !LogHas(S.bob.uuid));
        Net_Close(S.bob.conn); Net_Close(S.alice.conn);
        return true;
    });
}
