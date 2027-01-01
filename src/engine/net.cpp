#include "net.h"
#include "netproto.h"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <map>
#include <unordered_map>

// (#1836) Refused sends, by (message type, reliable, result): shared by both builds (tests call it directly).
namespace {
struct RefusedKey {
    int type; bool reliable; std::string result;
    bool operator<(const RefusedKey& o) const { return type != o.type ? type < o.type : reliable != o.reliable ? reliable < o.reliable : result < o.result; }
};
std::map<RefusedKey, std::pair<int, uint64_t>> refused; // -> sends, bytes
int refusedTotal = 0;
std::string TypeName(int t) { return t >= 1 && t < (int)NetMsg::Count ? NetMsgName((NetMsg)t) : "type " + std::to_string(t); }
}

void Net_NoteSendRefused(uint32_t conn, const void* data, uint32_t size, bool reliable, const char* result) {
    const int type = size > 0 && data ? ((const uint8_t*)data)[0] : -1;
    auto& e = refused[{ type, reliable, result ? result : "?" }];
    if (e.first == 0)
        printf("net: the transport refused a %s %s of %u bytes on connection %u: %s (the first; the rest are counted)\n",
               reliable ? "reliable" : "unreliable", TypeName(type).c_str(), size, conn, result ? result : "?");
    ++e.first;
    e.second += size;
    ++refusedTotal;
}

int Net_SendFailures() { return refusedTotal; }

std::string Net_SendFailureSummary() {
    std::string s;
    for (const auto& kv : refused) {
        char line[192];
        snprintf(line, sizeof line, "%s%s %s %s: %d (%.1f KB)", s.empty() ? "" : ", ", kv.first.reliable ? "reliable" : "unreliable",
                 TypeName(kv.first.type).c_str(), kv.first.result.c_str(), kv.second.first, kv.second.second / 1024.0);
        s += line;
    }
    return s;
}

// Simulated conditions (#347): shared by both builds (the stub build simply never sends).
namespace {
struct Held { double due = 0.0; uint64_t order = 0; uint32_t conn = 0; bool reliable = false; int lane = 0; std::vector<uint8_t> data; };
NetConditions defaultCond;
std::unordered_map<uint32_t, NetConditions> linkCond;
std::unordered_map<uint32_t, double> lastReliableDue;   // keeps reliable messages in order per connection
std::deque<Held> held;                                   // sorted by (due, order)
NetLinkStats linkStats;
std::unordered_map<uint32_t, NetTraffic> traffic; // (#348)
uint64_t heldOrder = 0, rng = 0x9E3779B97F4A7C15ull;
bool envRead = false;

double NowMs() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
double Rand01() { // splitmix64
    uint64_t z = (rng += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; z ^= z >> 31;
    return (double)(z >> 11) * (1.0 / 9007199254740992.0);
}
const NetConditions& CondFor(uint32_t conn) { auto it = linkCond.find(conn); return it == linkCond.end() ? defaultCond : it->second; }
void ReadEnv() {
    if (envRead) return;
    envRead = true;
    auto f = [](const char* n, float& v) { if (const char* s = getenv(n)) v = (float)atof(s); };
    NetConditions c = defaultCond;
    f("RAYLIBGAME_NET_LAG_MS", c.lagMs); f("RAYLIBGAME_NET_JITTER_MS", c.jitterMs);
    f("RAYLIBGAME_NET_LOSS", c.lossPct); f("RAYLIBGAME_NET_REORDER", c.reorderPct);
    if (const char* s = getenv("RAYLIBGAME_NET_SEED")) c.seed = (uint32_t)strtoul(s, nullptr, 10);
    if (c.active()) Net_SetConditions(c);
}
bool SendNow(uint32_t conn, const void* data, uint32_t size, bool reliable, int lane); // the real transport (below)
void FlushHeld() {
    const double now = NowMs();
    while (!held.empty() && held.front().due <= now) {
        Held h = std::move(held.front());
        held.pop_front();
        SendNow(h.conn, h.data.data(), (uint32_t)h.data.size(), h.reliable, h.lane);
    }
}
}

void Net_SetConditions(const NetConditions& c, uint32_t conn) {
    envRead = true; // explicit settings win over the environment
    if (conn == 0) { defaultCond = c; rng = 0x9E3779B97F4A7C15ull ^ ((uint64_t)c.seed * 0xD1B54A32D192ED03ull); }
    else linkCond[conn] = c;
}
NetConditions Net_GetConditions(uint32_t conn) { return conn ? CondFor(conn) : defaultCond; }
NetLinkStats Net_GetLinkStats() { return linkStats; }
int Net_HeldMessages() { return (int)held.size(); }
std::vector<std::pair<uint32_t, NetTraffic>> Net_Traffic() { return { traffic.begin(), traffic.end() }; }
void Net_ResetTraffic() { traffic.clear(); }

std::string Net_FormatConnStats(const char* label, const NetQueueStatus& q) {
    auto rate = [](int bps) { char b[32]; if (bps < 1024) snprintf(b, sizeof b, "%d B", bps); else if (bps < 1024 * 1024) snprintf(b, sizeof b, "%.1f KB", bps / 1024.0); else snprintf(b, sizeof b, "%.1f MB", bps / 1048576.0); return std::string(b); };
    char ping[32], loss[48];
    if (q.pingMs < 0) snprintf(ping, sizeof ping, "--"); else snprintf(ping, sizeof ping, "%d ms", q.pingMs);
    if (q.packetsSent > 0) snprintf(loss, sizeof loss, "%.1f%% (%d/%d)", 100.0 * q.packetsLost / q.packetsSent, q.packetsLost, q.packetsSent);
    else snprintf(loss, sizeof loss, "--");
    char line[256];
    snprintf(line, sizeof line, "%s ping %s, loss %s, up %s/s, down %s/s", label ? label : "conn", ping, loss, rate(q.sentBytesPerSec).c_str(), rate(q.recvBytesPerSec).c_str());
    return line;
}
// #327's test call: the default conditions, through the seeded layer (it was GNS's global fake lag and loss: not seedable).
void Net_SetFakeConditions(int lagMs, float lossPercent) { NetConditions c = defaultCond; c.lagMs = (float)lagMs; c.lossPct = lossPercent; Net_SetConditions(c); }

// (#3702) The one send limit we set: the buffer (#776's value; #1033: it filled during the join sync). The send rates are
// left at the GNS defaults (1.4.1: 128 KiB/s min, 1 MiB/s max; Net.SendRatesAreTheGnsDefaults reads them back).
namespace netlimits {
constexpr int32_t kSendBufferBytes = 8 * 1024 * 1024; // 8 MiB per connection
}
NetSendLimits Net_SendLimits() { return { netlimits::kSendBufferBytes }; }

// Applies the conditions; true when the message was handled (held or dropped) instead of sent now.
[[maybe_unused]] static bool Net_Condition(uint32_t conn, const void* data, uint32_t size, bool reliable, int lane) {
    ReadEnv();
    const NetConditions& c = CondFor(conn);
    if (!c.active()) return false;
    ++linkStats.sent;
    const bool lost = Rand01() * 100.0 < c.lossPct;
    if (lost && !reliable) { ++linkStats.dropped; return true; }
    double delay = c.lagMs + (c.jitterMs > 0.0f ? (Rand01() * 2.0 - 1.0) * c.jitterMs : 0.0);
    if (lost) { delay += 2.0 * c.lagMs + 20.0; ++linkStats.retransmits; }                  // resent after a round trip
    if (Rand01() * 100.0 < c.reorderPct) { delay += c.lagMs * (1.0 + Rand01()) + 5.0; ++linkStats.reordered; }
    double due = NowMs() + std::max(0.0, delay);
    if (reliable) { double& last = lastReliableDue[conn]; due = std::max(due, last); last = due; }
    if (due > NowMs()) ++linkStats.delayed;
    Held h{ due, heldOrder++, conn, reliable, lane, std::vector<uint8_t>((const uint8_t*)data, (const uint8_t*)data + size) };
    auto it = held.end();
    while (it != held.begin() && (it - 1)->due > due) --it;   // most land at the back
    held.insert(it, std::move(h));
    FlushHeld();
    return true;
}

// (#323) "steam:<digits>" names a lobby host: the Steam id to P2P-connect to; 0 for anything else (pure logic).
uint64_t Net_ParseSteamAddress(const char* address) {
    if (!address) return 0;
    const std::string s(address);
    static const std::string prefix = "steam:";
    if (s.compare(0, prefix.size(), prefix) != 0) return 0;
    const std::string digits = s.substr(prefix.size());
    if (digits.empty()) return 0;
    uint64_t id = 0;
    for (char c : digits) {
        if (c < '0' || c > '9') return 0;
        id = id * 10 + (uint64_t)(c - '0');
    }
    return id;
}

// (#4758) The sync/bake bulk streamers go on the low-priority lane; every other message is gameplay. Pure logic.
// SyncDone shares the data's lane: only one lane is ordered, and it must not arrive before the last SyncData.
int Net_LaneForMsg(NetMsg m) {
    switch (m) {
    case NetMsg::SyncIndex: case NetMsg::SyncData: case NetMsg::SyncDone: case NetMsg::BakeData: return 1;
    default: return 0;
    }
}

#ifdef RAYLIBGAME_GNS

#include <steam/steamnetworkingsockets.h>
#include <steam/isteamnetworkingutils.h>
#include <algorithm>
#include <unordered_set>

namespace {
bool initialised = false;
HSteamListenSocket listenSocket = k_HSteamListenSocket_Invalid;
HSteamNetPollGroup pollGroup = k_HSteamNetPollGroup_Invalid;
std::unordered_set<uint32_t> connected;
std::vector<uint32_t> newIncoming; // (#1868) incoming connections that came up since Net_TakeNewIncoming

void OnStatus(SteamNetConnectionStatusChangedCallback_t* info) {
    ISteamNetworkingSockets* s = SteamNetworkingSockets();
    switch (info->m_info.m_eState) {
    case k_ESteamNetworkingConnectionState_Connecting:
        // Incoming (it arrived on our listen socket): accept it into the poll group.
        if (info->m_info.m_hListenSocket != k_HSteamListenSocket_Invalid && s->AcceptConnection(info->m_hConn) == k_EResultOK)
            s->SetConnectionPollGroup(info->m_hConn, pollGroup);
        break;
    case k_ESteamNetworkingConnectionState_Connected:
        connected.insert(info->m_hConn);
        // (#1868) the server learns of it now, not at its first message: a connection that stays silent still counts against
        // the limits and times out
        if (info->m_info.m_hListenSocket != k_HSteamListenSocket_Invalid) newIncoming.push_back(info->m_hConn);
        Net_SetLanes(info->m_hConn);
        break;
    case k_ESteamNetworkingConnectionState_ClosedByPeer:
    case k_ESteamNetworkingConnectionState_ProblemDetectedLocally:
        connected.erase(info->m_hConn);
        s->CloseConnection(info->m_hConn, 0, nullptr, false);
        break;
    default: break;
    }
}

SteamNetworkingConfigValue_t StatusOption() {
    SteamNetworkingConfigValue_t opt;
    opt.SetPtr(k_ESteamNetworkingConfig_Callback_ConnectionStatusChanged, (void*)OnStatus);
    return opt;
}
}

// (#4758) Two lanes: gameplay priority 0, streaming priority 10 (larger = sent later). Strict priority, so weights NULL.
void Net_SetLanes(uint32_t conn) {
    const int prios[2] = { 0, 10 };
    SteamNetworkingSockets()->ConfigureConnectionLanes(conn, 2, prios, nullptr);
}

bool Net_Available() { return true; }

bool Net_Init(std::string& error) {
    if (initialised) return true;
    SteamDatagramErrMsg msg;
    if (!GameNetworkingSockets_Init(nullptr, msg)) { error = msg; return false; }
    ReadEnv(); // simulated conditions from the environment (#347)
    // A bigger send buffer (#776): the default 512 KB refused reliable sends outright when it filled (a join sync streams
    // megabytes), and they were lost. Senders that stream also hold back on Net_PendingBytes.
    SteamNetworkingUtils()->SetGlobalConfigValueInt32(k_ESteamNetworkingConfig_SendBufferSize, Net_SendLimits().sendBufferBytes);
    pollGroup = SteamNetworkingSockets()->CreatePollGroup();
    initialised = true;
    return true;
}

void Net_Shutdown() {
    if (!initialised) return;
    ISteamNetworkingSockets* s = SteamNetworkingSockets();
    for (uint32_t c : connected) s->CloseConnection(c, 0, "shutdown", false);
    connected.clear();
    if (listenSocket != k_HSteamListenSocket_Invalid) s->CloseListenSocket(listenSocket);
    listenSocket = k_HSteamListenSocket_Invalid;
    s->DestroyPollGroup(pollGroup);
    pollGroup = k_HSteamNetPollGroup_Invalid;
    GameNetworkingSockets_Kill();
    initialised = false;
}

bool Net_Host(uint16_t port) {
    if (!initialised || listenSocket != k_HSteamListenSocket_Invalid) return false;
    SteamNetworkingIPAddr addr;
    addr.Clear();
    addr.m_port = port;
    const SteamNetworkingConfigValue_t opt = StatusOption();
    listenSocket = SteamNetworkingSockets()->CreateListenSocketIP(addr, 1, &opt);
    return listenSocket != k_HSteamListenSocket_Invalid;
}

void Net_Poll() { if (initialised) { FlushHeld(); SteamNetworkingSockets()->RunCallbacks(); } }
std::string Net_RemoteAddress(uint32_t conn) {
    SteamNetConnectionInfo_t info;
    if (!initialised || !SteamNetworkingSockets()->GetConnectionInfo(conn, &info)) return "";
    char buf[SteamNetworkingIPAddr::k_cchMaxString]; info.m_addrRemote.ToString(buf, sizeof buf, true);
    return buf;
}
bool Net_IsConnected(uint32_t conn) { return connected.count(conn) > 0; }
void Net_TakeNewIncoming(std::vector<uint32_t>& out) { out.insert(out.end(), newIncoming.begin(), newIncoming.end()); newIncoming.clear(); }
int Net_ConnectionCount() { return (int)connected.size(); }

namespace {
int reliableFailures = 0;
bool SendNow(uint32_t conn, const void* data, uint32_t size, bool reliable, int lane) {
    if (!initialised) return false;
    const int flags = reliable ? k_nSteamNetworkingSend_Reliable : k_nSteamNetworkingSend_Unreliable;
    EResult r;
    if (lane != 0) { // (#4758) SendMessageToConnection cannot carry a lane; a message can (m_idxLane)
        SteamNetworkingMessage_t* msg = SteamNetworkingUtils()->AllocateMessage((int)size);
        if (!msg) { Net_NoteSendRefused(conn, data, size, reliable, "InvalidParam (lane)"); return false; }
        memcpy(msg->m_pData, data, size); msg->m_cbSize = size; msg->m_conn = conn; msg->m_nFlags = flags; msg->m_idxLane = (uint16_t)lane;
        int64 res = 0; // SendMessages returns void and takes ownership of msg: the result is a message number, or a negative EResult
        SteamNetworkingSockets()->SendMessages(1, &msg, &res);
        r = res < 0 ? (EResult)(-res) : k_EResultOK;
    } else {
        r = SteamNetworkingSockets()->SendMessageToConnection(conn, data, size, flags, nullptr);
    }
    if (r == k_EResultOK) return true;
    if (reliable) ++reliableFailures;
    const char* why = r == k_EResultLimitExceeded ? "LimitExceeded (the send queue is full)" : r == k_EResultNoConnection ? "NoConnection"
                    : r == k_EResultInvalidState ? "InvalidState (not connected yet, or closing)" : r == k_EResultInvalidParam ? "InvalidParam"
                    : r == k_EResultIgnored ? "Ignored" : nullptr;
    char other[32];
    if (!why) { snprintf(other, sizeof other, "EResult %d", (int)r); why = other; }
    Net_NoteSendRefused(conn, data, size, reliable, why); // (#1836: every refusal, per message type)
    return false;
}
}

bool Net_QueueStatus(uint32_t conn, NetQueueStatus& out) {
    if (!initialised) return false;
    SteamNetConnectionRealTimeStatus_t st;
    if (SteamNetworkingSockets()->GetConnectionRealTimeStatus(conn, &st, 0, nullptr) != k_EResultOK) return false;
    out.pendingReliable = st.m_cbPendingReliable;
    out.pendingUnreliable = st.m_cbPendingUnreliable;
    out.sentUnacked = st.m_cbSentUnackedReliable;
    out.pingMs = st.m_nPing;
    out.packetsSent = st.m_nPacketsSent;
    out.packetsLost = st.m_nPacketsLost;
    out.sentBytesPerSec = st.m_nSentBytesPerSecond;
    out.recvBytesPerSec = st.m_nReceivedBytesPerSecond;
    return true;
}

int Net_ReliableSendFailures() { return reliableFailures; }
uint32_t Net_PendingBytes(uint32_t conn) {
    uint32_t pending = 0; // (the simulated-conditions queue counts too)
    for (const Held& h : held) if (h.conn == conn) pending += (uint32_t)h.data.size();
    if (!initialised) return pending;
    SteamNetConnectionRealTimeStatus_t st;
    if (SteamNetworkingSockets()->GetConnectionRealTimeStatus(conn, &st, 0, nullptr) != k_EResultOK) return pending;
    return pending + (uint32_t)std::max(0, st.m_cbPendingReliable + st.m_cbPendingUnreliable + st.m_cbSentUnackedReliable);
}

bool Net_Send(uint32_t conn, const void* data, uint32_t size, bool reliable, int lane) {
    if (!initialised) return false;
    { NetTraffic& t = traffic[conn]; t.sentBytes += size; ++t.sentMsgs; } // (#348)
    if (Net_Condition(conn, data, size, reliable, lane)) return true; // held or dropped (#347)
    return SendNow(conn, data, size, reliable, lane);
}

int Net_Receive(std::vector<NetMessage>& out, int max) {
    if (!initialised) return 0;
    std::vector<ISteamNetworkingMessage*> msgs((size_t)std::max(1, max));
    const int n = SteamNetworkingSockets()->ReceiveMessagesOnPollGroup(pollGroup, msgs.data(), (int)msgs.size());
    for (int i = 0; i < n; ++i) {
        NetMessage m;
        m.conn = msgs[i]->m_conn;
        m.age = std::max(0.0, (double)(SteamNetworkingUtils()->GetLocalTimestamp() - msgs[i]->m_usecTimeReceived) * 1e-6); // (#5403)
        { NetTraffic& t = traffic[m.conn]; t.recvBytes += (uint64_t)msgs[i]->m_cbSize; ++t.recvMsgs; } // (#348)
        m.data.assign((const uint8_t*)msgs[i]->m_pData, (const uint8_t*)msgs[i]->m_pData + msgs[i]->m_cbSize);
        out.push_back(std::move(m));
        msgs[i]->Release();
    }
    return std::max(0, n);
}


void Net_Close(uint32_t conn) {
    if (!initialised) return;
    for (auto it = held.begin(); it != held.end();) { // what is still held goes out now, ahead of the close (#347)
        if (it->conn == conn) { SendNow(conn, it->data.data(), (uint32_t)it->data.size(), it->reliable, it->lane); it = held.erase(it); } else ++it;
    }
    linkCond.erase(conn); lastReliableDue.erase(conn);
    connected.erase(conn);
    if (refusedTotal) printf("net: connection %u closed; refused sends so far: %s\n", conn, Net_SendFailureSummary().c_str()); // (#1836)
    SteamNetworkingSockets()->CloseConnection(conn, 0, "bye", true);
}

#else // built without ENABLE_GNS: stubs

namespace { bool SendNow(uint32_t, const void*, uint32_t, bool, int) { return false; } }
bool Net_Available() { return false; }
bool Net_Init(std::string& error) { error = "built without ENABLE_GNS"; return false; }
void Net_Shutdown() {}
bool Net_Host(uint16_t) { return false; }
void Net_Poll() {}
int Net_ReliableSendFailures() { return 0; }
uint32_t Net_PendingBytes(uint32_t) { return 0; }
bool Net_QueueStatus(uint32_t, NetQueueStatus&) { return false; }
bool Net_IsConnected(uint32_t) { return false; }
void Net_TakeNewIncoming(std::vector<uint32_t>&) {}
int Net_ConnectionCount() { return 0; }
bool Net_Send(uint32_t, const void*, uint32_t, bool, int) { return false; }
void Net_SetLanes(uint32_t) {}
int Net_Receive(std::vector<NetMessage>&, int) { return 0; }
void Net_Close(uint32_t) {}
std::string Net_RemoteAddress(uint32_t) { return ""; }

#endif

// (#323 review) One Net_Connect for every build: "steam:<id>" routes to the lobby pair, an ip:port to the transport.
// Outside the RAYLIBGAME_GNS ifdef: the dispatch is pure logic selecting the call; the GNS arm is the old body.
uint32_t Net_Connect(const char* address) {
    const uint64_t steamId = Net_ParseSteamAddress(address);
    if (steamId != 0) return Net_ConnectLobby(steamId); // "steam:123": P2P to the lobby's host, not an IP
#ifdef RAYLIBGAME_GNS
    if (!initialised) return 0;
    SteamNetworkingIPAddr addr;
    addr.Clear();
    if (!addr.ParseString(address)) return 0;
    const SteamNetworkingConfigValue_t opt = StatusOption();
    const HSteamNetConnection c = SteamNetworkingSockets()->ConnectByIPAddress(addr, 1, &opt);
    if (c != k_HSteamNetConnection_Invalid) SteamNetworkingSockets()->SetConnectionPollGroup(c, pollGroup);
    return c;
#else
    return 0; // built without ENABLE_GNS: the transport is stubbed
#endif
}

// (#323 review) The lobby pair is a stub in every build: CMake forbids ENABLE_GNS next to ENABLE_STEAM, so in a
// Steam build the whole Net_* transport above is the stub too - no Hello/Welcome could flow over a P2P socket
// anyway - and the C API's identity, config and handle types cannot be verified without the SDK header. A later
// slice will implement both on ISteamNetworkingSockets together with the transport.
bool Net_HostLobby(uint64_t) { return false; }
uint32_t Net_ConnectLobby(uint64_t) { return 0; }

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
// (#1836) Every refused send is counted per message type, reliable or not, and result; the summary names them.
TEST(Net, RefusedSendsAreCountedPerTypeAndResult) {
    const int before = Net_SendFailures();
    const uint8_t sync[3] = { (uint8_t)NetMsg::Hello, 1, 2 }, junk[1] = { 250 };
    Net_NoteSendRefused(7, sync, sizeof sync, true, "LimitExceeded (unit)");
    Net_NoteSendRefused(7, sync, sizeof sync, true, "LimitExceeded (unit)");
    Net_NoteSendRefused(7, sync, sizeof sync, false, "NoConnection (unit)");
    Net_NoteSendRefused(8, junk, sizeof junk, false, "InvalidParam (unit)");
    EXPECT_EQ(Net_SendFailures() - before, 4);
    const std::string s = Net_SendFailureSummary();
    EXPECT_NE(s.find(std::string("reliable ") + NetMsgName(NetMsg::Hello) + " LimitExceeded (unit): 2"), std::string::npos) << s;
    EXPECT_NE(s.find(std::string("unreliable ") + NetMsgName(NetMsg::Hello) + " NoConnection (unit): 1"), std::string::npos) << s;
    EXPECT_NE(s.find("unreliable type 250 InvalidParam (unit): 1"), std::string::npos) << s;
}
// (#323) "steam:<digits>" gives the id; anything else (including no prefix, bad digits, other text) gives 0.
TEST(Net, ParseSteamAddress) {
    EXPECT_EQ(Net_ParseSteamAddress("steam:48000012345678901"), 48000012345678901ull);
    EXPECT_EQ(Net_ParseSteamAddress("steam:1"), 1ull);
    EXPECT_EQ(Net_ParseSteamAddress("steam:"), 0ull);
    EXPECT_EQ(Net_ParseSteamAddress("steam:12x3"), 0ull);
    EXPECT_EQ(Net_ParseSteamAddress("10.0.0.1:27015"), 0ull);
    EXPECT_EQ(Net_ParseSteamAddress("STEAM:123"), 0ull);
    EXPECT_EQ(Net_ParseSteamAddress(nullptr), 0ull);
}
// (#323 review) "steam:<id>" reaches the lobby pair (stubbed here: 0), not the IP parser; a stubbed ip:port is 0 too.
TEST(Net, SteamAddressConnectReturnsZero) {
    EXPECT_EQ(Net_Connect("steam:123"), 0u);
    EXPECT_EQ(Net_Connect("steam:"), 0u);
    EXPECT_EQ(Net_Connect("10.0.0.1:27015"), 0u);
}
// (#3702) The send buffer is deliberate: #776's 8 MiB.
TEST(Net, SendLimitsAreDeliberate) { EXPECT_EQ(Net_SendLimits().sendBufferBytes, 8 * 1024 * 1024); }
// (#2357) The debug-UI line: ping, loss % from packets lost/sent, byte rates with B/KB scaling; unknown ping or no packets shows "--".
TEST(Net, FormatConnStats) {
    NetQueueStatus q; q.pingMs = 12; q.packetsSent = 1000; q.packetsLost = 13; q.sentBytesPerSec = 2048; q.recvBytesPerSec = 512;
    const std::string s = Net_FormatConnStats("conn 7", q);
    EXPECT_NE(s.find("conn 7"), std::string::npos) << s;
    EXPECT_NE(s.find("ping 12 ms"), std::string::npos) << s;
    EXPECT_NE(s.find("loss 1.3% (13/1000)"), std::string::npos) << s;
    EXPECT_NE(s.find("up 2.0 KB/s"), std::string::npos) << s;
    EXPECT_NE(s.find("down 512 B/s"), std::string::npos) << s;
    const std::string none = Net_FormatConnStats("conn 9", NetQueueStatus{});
    EXPECT_NE(none.find("ping --"), std::string::npos) << none;
    EXPECT_NE(none.find("loss --"), std::string::npos) << none;
}
// (#4758) Only the sync/bake bulk streamers are lane 1; everything else is gameplay (lane 0).
TEST(Net, LaneForMsg) {
    EXPECT_EQ(Net_LaneForMsg(NetMsg::SyncIndex), 1);
    EXPECT_EQ(Net_LaneForMsg(NetMsg::SyncData), 1);
    EXPECT_EQ(Net_LaneForMsg(NetMsg::BakeData), 1);
    EXPECT_EQ(Net_LaneForMsg(NetMsg::Hello), 0);
    EXPECT_EQ(Net_LaneForMsg(NetMsg::Input), 0);
    EXPECT_EQ(Net_LaneForMsg(NetMsg::PlayerState), 0);
    EXPECT_EQ(Net_LaneForMsg(NetMsg::SyncWant), 0);
    EXPECT_EQ(Net_LaneForMsg(NetMsg::SyncDone), 1);
    EXPECT_EQ(Net_LaneForMsg(NetMsg::BakeWant), 0);
}
#ifdef RAYLIBGAME_GNS
#include <thread>
// (#3702) We set no send rates, so these are GNS's own. A failure means a GNS change (or a new override) moved them: the
// 1 MiB/s maximum equals the join sync's default budget (hostserver.cpp SyncRate).
TEST(Net, SendRatesAreTheGnsDefaults) {
    std::string error;
    ASSERT_TRUE(Net_Init(error)) << error;
    const auto read = [](ESteamNetworkingConfigValue name) {
        int32 value = 0;
        size_t size = sizeof value;
        ESteamNetworkingConfigDataType type{};
        EXPECT_GT(SteamNetworkingUtils()->GetConfigValue(name, k_ESteamNetworkingConfig_Global, 0, &type, &value, &size), 0);
        return value;
    };
    EXPECT_EQ(read(k_ESteamNetworkingConfig_SendRateMin), 128 * 1024);
    EXPECT_EQ(read(k_ESteamNetworkingConfig_SendRateMax), 1024 * 1024);
    EXPECT_EQ(read(k_ESteamNetworkingConfig_SendBufferSize), Net_SendLimits().sendBufferBytes);
    Net_Shutdown();
}
// (#4758) Over GNS loopback with 10% packet loss: each lane delivers in its own send order, so SyncDone arrives after
// every SyncData. Nothing is asserted about the order between lanes: there is none.
TEST(Net, EachLaneStaysOrderedUnderLoss) {
    std::string error;
    ASSERT_TRUE(Net_Init(error)) << error;
    ASSERT_TRUE(Net_Host(27987));
    const uint32_t client = Net_Connect("127.0.0.1:27987");
    ASSERT_NE(client, 0u);
    const auto wait = [](const auto& done) {
        const double until = NowMs() + 30000.0;
        while (!done() && NowMs() < until) { Net_Poll(); std::this_thread::sleep_for(std::chrono::milliseconds(5)); }
        return done();
    };
    std::vector<uint32_t> incoming;
    ASSERT_TRUE(wait([&] { Net_TakeNewIncoming(incoming); return !incoming.empty() && Net_IsConnected(client); }));
    const uint32_t server = incoming.front();
    SteamNetworkingUtils()->SetGlobalConfigValueFloat(k_ESteamNetworkingConfig_FakePacketLoss_Send, 10.0f);
    constexpr int kData = 40;
    for (int i = 0; i <= kData; ++i) { // SyncData..., then SyncDone; a gameplay message beside each
        const NetMsg bulk = i < kData ? NetMsg::SyncData : NetMsg::SyncDone;
        std::vector<uint8_t> data(1000, 0);
        data[0] = (uint8_t)bulk; data[1] = (uint8_t)i;
        EXPECT_TRUE(Net_Send(server, data.data(), (uint32_t)data.size(), true, Net_LaneForMsg(bulk)));
        const uint8_t play[2] = { (uint8_t)NetMsg::Chat, (uint8_t)i };
        EXPECT_TRUE(Net_Send(server, play, sizeof play, true, Net_LaneForMsg(NetMsg::Chat)));
    }
    std::vector<int> bulkSeen, playSeen;
    const bool all = wait([&] {
        std::vector<NetMessage> in;
        Net_Receive(in, 256);
        for (const NetMessage& m : in)
            if (m.conn == client && m.data.size() >= 2) (m.data[0] == (uint8_t)NetMsg::Chat ? playSeen : bulkSeen).push_back(m.data[1]);
        return bulkSeen.size() > kData && playSeen.size() > kData;
    });
    SteamNetworkingUtils()->SetGlobalConfigValueFloat(k_ESteamNetworkingConfig_FakePacketLoss_Send, 0.0f);
    Net_Close(client); Net_Close(server);
    Net_Shutdown();
    ASSERT_TRUE(all) << bulkSeen.size() << " bulk, " << playSeen.size() << " gameplay";
    std::vector<int> sent(kData + 1);
    for (int i = 0; i <= kData; ++i) sent[i] = i;
    EXPECT_EQ(bulkSeen, sent);
    EXPECT_EQ(playSeen, sent);
}
// (#5403) A message the receiver is late to take says how long ago it arrived (the guard's clock).
TEST(Net, ALateReceiveReportsTheMessagesAge) {
    std::string error;
    ASSERT_TRUE(Net_Init(error)) << error;
    ASSERT_TRUE(Net_Host(27988));
    const uint32_t client = Net_Connect("127.0.0.1:27988");
    ASSERT_NE(client, 0u);
    std::vector<uint32_t> incoming;
    const double until = NowMs() + 30000.0;
    while ((incoming.empty() || !Net_IsConnected(client)) && NowMs() < until) { Net_Poll(); Net_TakeNewIncoming(incoming); std::this_thread::sleep_for(std::chrono::milliseconds(5)); }
    ASSERT_FALSE(incoming.empty());
    const uint8_t data[2] = { (uint8_t)NetMsg::Chat, 1 };
    ASSERT_TRUE(Net_Send(client, data, sizeof data, true, 0));
    std::this_thread::sleep_for(std::chrono::milliseconds(500)); // (the stall: GNS's own thread receives meanwhile)
    std::vector<NetMessage> in;
    while (in.empty() && NowMs() < until) { Net_Poll(); Net_Receive(in, 16); std::this_thread::sleep_for(std::chrono::milliseconds(5)); }
    Net_Close(client); Net_Close(incoming.front());
    Net_Shutdown();
    ASSERT_EQ(in.size(), 1u);
    EXPECT_GE(in[0].age, 0.3);
    EXPECT_LE(in[0].age, 30.0);
}
#endif
// (#6823) Only a joined client is refused an in-game load; Offline and Host load as before.
TEST(Net, InGameLoadAllowed) {
    EXPECT_FALSE(InGameLoadAllowed(NetRole::Client));
    EXPECT_TRUE(InGameLoadAllowed(NetRole::Offline));
    EXPECT_TRUE(InGameLoadAllowed(NetRole::Host));
}
#endif
