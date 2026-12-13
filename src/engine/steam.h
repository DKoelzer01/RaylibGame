#ifndef STEAM_H
#define STEAM_H

// Steam integration (#323 slice 1): lobbies and the join request queue (Windows only; the Steamworks C API, steam_api_c.h).
// Without ENABLE_STEAM every call is a stub and Steam_Available() is false; the join request queue and
// Steam_ParseConnectLobbyArg are pure logic in both builds.

#include <cstdint>
#include <string>

constexpr uint32_t kSteamMaxLobbyMembers = 8;   // a lobby holds at most this many members (Steam's default limit)

bool Steam_Available();                         // built with ENABLE_STEAM and SteamAPI_Init succeeded: false without the SDK
bool Steam_Init(std::string& error);            // once at start; false (with a reason) without the SDK
void Steam_RunCallbacks();                      // every frame
void Steam_Shutdown();
uint64_t Steam_GetSteamId();                    // the local user's Steam ID; 0 in stub builds
uint64_t Steam_CreateHostLobby(uint64_t hostSteamId); // friends-only lobby, at most kSteamMaxLobbyMembers; "hostSteamId" key
                                                      // holds the id as decimal text; 0 while pending or failed (#323 review)
bool Steam_LobbyCreateFailed();                       // true once a create attempt failed (callers stop retrying)
uint64_t Steam_LobbyHostId(uint64_t lobbyId);   // reads that key; 0 when unknown
void Steam_OpenInviteDialog();                  // the Steam overlay invite dialog
// A FIFO of GameLobbyJoinRequested lobby ids: pure logic, both builds (a real build pushes from its callback).
void Steam_PushJoinRequest(uint64_t lobbyId);
bool Steam_TakeJoinRequest(uint64_t& lobbyId);
// The "+connect_lobby <id>" command-line value: the id, 0 when null, empty or not all digits.
uint64_t Steam_ParseConnectLobbyArg(const char* value);

#endif
