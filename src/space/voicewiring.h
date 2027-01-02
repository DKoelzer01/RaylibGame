#ifndef VOICEWIRING_H
#define VOICEWIRING_H
// (#3134) Joins the voice modules to the game and the net: capture -> NetClient_SendVoice, NetClient::voice ->
// VoiceRuntime. A menu-hosted game's own player is a client of its child server, so this is its path too. Main thread
// only, except the capture callback this installs.
#include <cstdint>
#include <deque>
#include "dvec3.h"
#include "netproto.h"

struct NetClient;

// One frame. joined false: the device is closed and playback freed. micAllowed false (headless, bench, scenario, no
// audio): the capture device is never opened, whatever micOn (the player's setting) says; nor with no push-to-talk key bound (pttKey 0).
void VoiceWiring_Update(NetClient& c, bool joined, float dt, const DVec3& listener, bool micAllowed, bool micOn, int pttKey, bool pttHeld);
void VoiceWiring_Shutdown();
bool VoiceWiring_Transmitting(); // the mic is open and push-to-talk held (the indicator, ruling 2026-12-17)

// Local listening controls; nothing is sent. Turning incoming off or muting a session also stops what is already playing.
// Mutes and volumes last until we leave the server.
void VoiceWiring_SetIncoming(bool on);
void VoiceWiring_SetMuted(uint32_t session, bool muted);
void VoiceWiring_SetBlocked(uint32_t session, bool blocked);
bool VoiceWiring_Muted(uint32_t session);
int VoiceWiring_Volume(uint32_t session);      // percent; 100 until changed
void VoiceWiring_CycleVolume(uint32_t session); // 100 -> 75 -> 50 -> 25 -> 100
bool VoiceWiring_Speaking(uint32_t session); // a frame of theirs was played within the last 0.3 s

// The parts of Update (tests):
void VoiceWiring_SetMic(bool want, bool pttHeld);          // opens / closes the capture device and sets the gate
bool VoiceWiring_PopOutgoing(std::vector<uint8_t>& out);   // the oldest captured Opus frame not yet sent
void VoiceWiring_Receive(std::deque<MsgVoiceChat>& heard, float dt); // empties it into VoiceRuntime
int VoiceWiring_SlotOf(uint32_t session);                  // playback slot 0..7; -1: none
#endif
