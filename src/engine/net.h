#ifndef NET_H
#define NET_H

// Multiplayer transport (#310): a thin layer over Valve's GameNetworkingSockets (the same ISteamNetworkingSockets API
// the Steamworks SDK exposes, so Steam relay and lobbies can replace connect-by-IP later). Built only with the CMake
// option ENABLE_GNS (GNS_ROOT); otherwise every call is a stub and Net_Available() is false.
// One poll group holds every connection (accepted by a listen socket, or opened by Net_Connect), so a listen server
// and a client read their messages the same way.

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

// This process's part in a game (#316): Offline (single-player) and Host decide world events and roll the gameplay RNG;
// a Client applies what the host sends and rolls only cosmetics.
enum class NetRole { Offline, Host, Client };
inline NetRole gNetRole = NetRole::Offline;
inline bool Net_IsAuthority() { return gNetRole != NetRole::Client; }
// (#6823) A joined client has no local save to load; only Offline and Host may run an in-game (F9) load.
inline bool InGameLoadAllowed(NetRole role) { return role != NetRole::Client; }
enum class NetMsg : uint8_t;

struct NetMessage {
    uint32_t conn = 0;             // the connection it came on
    std::vector<uint8_t> data;
    double age = 0.0;              // (#5403) s it waited in the transport's queue before Net_Receive took it
};

bool Net_Available();                                  // built with ENABLE_GNS
bool Net_Init(std::string& error);                     // once; false (with a reason) if the library won't start
void Net_Shutdown();
bool Net_Host(uint16_t port);                          // listen for connections on every local address
uint32_t Net_Connect(const char* address);             // "ip:port" or "steam:<id>"; a connection handle, 0 on a bad address (#323)
// (#323) The lobby pair (host/listen, client/connect) is stubbed in every build (see net.cpp).
uint64_t Net_ParseSteamAddress(const char* address);   // "steam:<digits>" gives the id, 0 otherwise (pure logic, every build)
bool Net_HostLobby(uint64_t lobbyId);                  // host: listen for P2P connections from lobby members
uint32_t Net_ConnectLobby(uint64_t hostSteamId);       // client: P2P connect; a handle, 0 on failure
void Net_Poll();                                       // run callbacks: accepts, connects, disconnects
bool Net_IsConnected(uint32_t conn);
// (#1868) Incoming connections that came up since the last call (appended): the server admits or refuses each at once.
void Net_TakeNewIncoming(std::vector<uint32_t>& out);
int Net_ConnectionCount();                             // connected now
bool Net_Send(uint32_t conn, const void* data, uint32_t size, bool reliable, int lane = 0); // (#4758) lane: 0 gameplay, 1 streaming
// (#4758) Two send lanes per connection: lane 0 gameplay, lane 1 streaming bulk. Set on GNS Connected
// (chunk a2); a no-op without ENABLE_GNS. Pure helper: the lane a message id goes on.
void Net_SetLanes(uint32_t conn);
int Net_LaneForMsg(NetMsg m);
// Bytes not yet delivered on a connection: queued, sent but not acknowledged, and held by the simulated conditions. A
// sender that streams (the join sync, #776) holds back while this is high instead of overflowing the send buffer.
uint32_t Net_PendingBytes(uint32_t conn);
int Net_ReliableSendFailures();                        // reliable sends the transport refused (should stay 0)
// (#1836, #1421) Every send the transport refused, reliable or not: counted per message type (the payload's first byte, a
// NetMsg id) and result; the first refusal of each (type, reliable, result) is printed. Net_NoteSendRefused is called by the
// send path (and by tests); the summary is "" when nothing was refused, and is printed when a connection closes.
void Net_NoteSendRefused(uint32_t conn, const void* data, uint32_t size, bool reliable, const char* result);
int Net_SendFailures();
std::string Net_SendFailureSummary();
// (#1836) The transport's queue on a connection (bytes) and its ping: false where unknown (no GNS, or not connected).
struct NetQueueStatus { int pendingReliable = 0, pendingUnreliable = 0, sentUnacked = 0, pingMs = -1; float connectionQuality = -1.0f, sentBytesPerSec = 0.0f, recvBytesPerSec = 0.0f; };
bool Net_QueueStatus(uint32_t conn, NetQueueStatus& out);
// (#2357) One debug-UI line for a connection: ping, loss % from connectionQuality, and up/down byte rates. Pure; pingMs < 0 or connectionQuality < 0 shows "--".
std::string Net_FormatConnStats(const char* label, const NetQueueStatus& q);
int Net_Receive(std::vector<NetMessage>& out, int max = 64); // appends; returns how many
void Net_Close(uint32_t conn);
std::string Net_RemoteAddress(uint32_t conn);           // "ip:port" of the other end ("" unknown; #345 IP bans)
// Tests (#327, #347): every message sent from now on is delayed by lagMs and lost with lossPercent (0-100) odds: the
// default NetConditions below (seed kept), so a run replays.
void Net_SetFakeConditions(int lagMs, float lossPercent);

// (#3702) The send limit the GNS arm applies; the send rates stay at the GNS defaults.
struct NetSendLimits {
    int32_t sendBufferBytes = 0;        // send buffer, bytes
};
NetSendLimits Net_SendLimits();


// Simulated network conditions (#347, tests only): latency, jitter, loss and reordering applied to what this process
// sends, per connection or as the default for every one. Deterministic (its own seeded RNG), so a run replays.
// Unreliable messages are dropped at `lossPct`; reliable ones are never dropped but a "lost" one arrives a round trip
// late (a retransmit) and they stay in order. Jitter (+-jitterMs) can reorder unreliable messages; `reorderPct` holds a
// message back by an extra 1-2 x lag. Held messages go out from Net_Poll / Net_Send once due.
// Env defaults (read by Net_Init): RAYLIBGAME_NET_LAG_MS, _JITTER_MS, _LOSS (percent), _REORDER (percent), _SEED.
struct NetConditions {
    float lagMs = 0.0f, jitterMs = 0.0f, lossPct = 0.0f, reorderPct = 0.0f;
    uint32_t seed = 1;
    bool active() const { return lagMs > 0.0f || jitterMs > 0.0f || lossPct > 0.0f || reorderPct > 0.0f; }
};
struct NetLinkStats { uint64_t sent = 0, dropped = 0, delayed = 0, reordered = 0, retransmits = 0; };
void Net_SetConditions(const NetConditions& c, uint32_t conn = 0); // conn 0: the default for every connection
NetConditions Net_GetConditions(uint32_t conn = 0);
NetLinkStats Net_GetLinkStats();                                      // totals over every connection
int Net_HeldMessages();                                               // waiting for their delivery time
// Traffic per connection (#348: bytes per client per second), counted at Net_Send / Net_Receive (payload bytes).
struct NetTraffic { uint64_t sentBytes = 0, sentMsgs = 0, recvBytes = 0, recvMsgs = 0; };
std::vector<std::pair<uint32_t, NetTraffic>> Net_Traffic(); // every connection seen since the start (closed ones too)
void Net_ResetTraffic();

#endif
