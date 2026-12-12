#include "steam.h"

#include <cstdlib> // strtoull
#include <deque>
#include <string>

#ifdef RAYLIBGAME_STEAM

// Windows only: the Steamworks C API (steam_api_c.h). Blind (#323 review): the SDK is not in this build
// environment, so every name below follows the C API's scheme (SteamAPI_ISteamX_Method(accessor, ...),
// SteamAPI_SteamX_vNNN, manual dispatch) and is UNVERIFIED against the real header - the _vNNN suffixes,
// the callback indices, the struct fields and the handle casts included.
#include <steam/steam_api_c.h>

namespace {
bool gSteamInitialised = false;  // Steam_Init succeeded: gates every call in this branch (#323 review)
uint64_t gLobbyId = 0;           // the created lobby; 0 until Steam's LobbyCreated callback delivers it
bool gLobbyCreateIssued = false; // CreateLobby asked once; its result arrives through the callback
bool gLobbyCreateFailed = false; // the callback reported an error
uint64_t gLobbyHostId = 0;       // the hostSteamId to store in the lobby once it exists
}

bool Steam_Available() { return gSteamInitialised; }

bool Steam_Init(std::string& error) {
    if (gSteamInitialised) return true;
    if (!SteamAPI_Init()) { error = "SteamAPI_Init failed (is Steam running?)"; return false; }
    SteamAPI_ManualDispatch_Init(); // callbacks are pumped by Steam_RunCallbacks; none are registered
    gSteamInitialised = true;
    return true;
}

void Steam_RunCallbacks() {
    if (!gSteamInitialised) return;
    SteamAPI_ManualDispatch_RunFrame();
    auto h = SteamAPI_ManualDispatch_GetNextCallback();
    while (h) {
        const int cb = *(const int*)h; // CCallback's int m_iCallback leads every Steam callback struct
        if (cb == k_iSteamFriendsCallbacks + 33) { // GameLobbyJoinRequested (index per #323 review)
            const auto* p = (const GameLobbyJoinRequested_t*)h;
            Steam_PushJoinRequest((uint64_t)p->m_ulSteamIDLobby); // field name unverified
        } else if (cb == k_iSteamMatchmakingCallbacks + 1) { // LobbyCreated: index unverified
            const auto* p = (const LobbyCreated_t*)h;
            if (p->m_ulLobby != 0 && p->m_eError == k_EResultOK) { // fields unverified; EResult::OK is 0
                gLobbyId = (uint64_t)p->m_ulLobby;
                const std::string id = std::to_string(gLobbyHostId);
                SteamAPI_ISteamMatchmaking_SetLobbyData(SteamAPI_SteamMatchmaking_v009(), (SteamIdLobby)gLobbyId, "hostSteamId", id.c_str());
            } else gLobbyCreateFailed = true;
        }
        SteamAPI_ManualDispatch_FreeLastCallback(h);
        h = SteamAPI_ManualDispatch_GetNextCallback();
    }
}

void Steam_Shutdown() { if (gSteamInitialised) SteamAPI_Shutdown(); }

uint64_t Steam_GetSteamId() { return (uint64_t)SteamAPI_ISteamUser_GetSteamID(SteamAPI_SteamUser_v023()); } // CSteamID->uint64 cast unverified

uint64_t Steam_CreateHostLobby(uint64_t hostSteamId) {
    if (!gSteamInitialised) return 0;
    if (gLobbyId != 0) return gLobbyId;                     // created already: the same id
    if (gLobbyCreateIssued || gLobbyCreateFailed) return 0; // one request; the callback delivers the result
    gLobbyHostId = hostSteamId;
    gLobbyCreateIssued = true;
    SteamAPI_ISteamMatchmaking_CreateLobby(SteamAPI_SteamMatchmaking_v009(), k_ELobbyTypeFriends, (int)kSteamMaxLobbyMembers);
    return 0; // asynchronous: the LobbyCreated callback sets gLobbyId; the next call returns it
}

bool Steam_LobbyCreateFailed() { return gLobbyCreateFailed; }

uint64_t Steam_LobbyHostId(uint64_t lobbyId) {
    if (!gSteamInitialised || lobbyId == 0) return 0;
    char value[32] = { 0 };
    const int n = SteamAPI_ISteamMatchmaking_GetLobbyData(SteamAPI_SteamMatchmaking_v009(), (SteamIdLobby)lobbyId, "hostSteamId", value, (int)sizeof value - 1);
    return n <= 0 ? 0 : (uint64_t)strtoull(value, nullptr, 10); // GetLobbyData's return convention unverified
}

void Steam_OpenInviteDialog() {
    if (gSteamInitialised && gLobbyId != 0)
        SteamAPI_ISteamFriends_ActivateGameOverlayInviteDialog(SteamAPI_SteamFriends_v017(), (SteamIdLobby)gLobbyId);
}

#else // built without RAYLIBGAME_STEAM: stubs

bool Steam_Available() { return false; }
bool Steam_Init(std::string& error) { error = "built without ENABLE_STEAM"; return false; }
void Steam_RunCallbacks() {}
void Steam_Shutdown() {}
uint64_t Steam_GetSteamId() { return 0; }
uint64_t Steam_CreateHostLobby(uint64_t) { return 0; }
bool Steam_LobbyCreateFailed() { return false; }
uint64_t Steam_LobbyHostId(uint64_t) { return 0; }
void Steam_OpenInviteDialog() {}

#endif
// The join request queue and the command-line parse: pure logic, shared by both builds (the SDK build's
// GameLobbyJoinRequested callback pushes into the queue; the stub build simply never gets one).
namespace {
std::deque<uint64_t> joinRequests; // lobby ids waiting to be joined, oldest first
}

void Steam_PushJoinRequest(uint64_t lobbyId) { joinRequests.push_back(lobbyId); }

bool Steam_TakeJoinRequest(uint64_t& lobbyId) {
    if (joinRequests.empty()) return false;
    lobbyId = joinRequests.front();
    joinRequests.pop_front();
    return true;
}

uint64_t Steam_ParseConnectLobbyArg(const char* value) {
    if (value == nullptr || value[0] == '\0') return 0;
    uint64_t id = 0;
    for (const char* p = value; *p != '\0'; ++p) {
        if (*p < '0' || *p > '9') return 0; // not all digits: not a lobby id
        id = id * 10 + (uint64_t)(*p - '0');
    }
    return id;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

TEST(Steam, StubsWhenBuiltWithoutSteam) {
    EXPECT_FALSE(Steam_Available());
    std::string err;
    EXPECT_FALSE(Steam_Init(err));
    EXPECT_FALSE(err.empty()) << err;
    EXPECT_EQ(Steam_GetSteamId(), 0u);
    EXPECT_EQ(Steam_CreateHostLobby(1), 0u);
    EXPECT_EQ(Steam_LobbyHostId(1), 0u);
    Steam_RunCallbacks();
    Steam_OpenInviteDialog();
    Steam_Shutdown();
}

TEST(Steam, JoinRequestQueueIsFifo) {
    Steam_PushJoinRequest(111);
    Steam_PushJoinRequest(222);
    Steam_PushJoinRequest(333);
    uint64_t id = 0;
    EXPECT_TRUE(Steam_TakeJoinRequest(id)); EXPECT_EQ(id, 111u);
    EXPECT_TRUE(Steam_TakeJoinRequest(id)); EXPECT_EQ(id, 222u);
    EXPECT_TRUE(Steam_TakeJoinRequest(id)); EXPECT_EQ(id, 333u);
    EXPECT_FALSE(Steam_TakeJoinRequest(id));
}

TEST(Steam, ParseConnectLobbyArg) {
    EXPECT_EQ(Steam_ParseConnectLobbyArg("48000012345678901"), 48000012345678901ull);
    EXPECT_EQ(Steam_ParseConnectLobbyArg("1"), 1u);
    EXPECT_EQ(Steam_ParseConnectLobbyArg("12x3"), 0u);
    EXPECT_EQ(Steam_ParseConnectLobbyArg(""), 0u);
    EXPECT_EQ(Steam_ParseConnectLobbyArg(nullptr), 0u);
}
#endif
