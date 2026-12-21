// (#3134 runtime glue) See voiceruntime.h.
// voiceplayback.h carries its own header TEST under RAYLIBGAME_UNIT_TESTS; hide the macro so it is not defined twice.
#pragma push_macro("RAYLIBGAME_UNIT_TESTS")
#undef RAYLIBGAME_UNIT_TESTS
#include "voiceruntime.h"
#pragma pop_macro("RAYLIBGAME_UNIT_TESTS")
#include "audio.h"
#include "voicecodec.h"

namespace {

struct Slot {
    bool talking = false; // a packet arrived within kVoiceIdleSeconds
    float idle = 0.0f;
    int src = -1;
};

Slot g_slots[kVoiceMaxPlayers];
VoicePosFn g_posFn = nullptr;
VoiceRuntimePcmApi g_api{};
bool g_codecOwned = false;

int RealCreate(const DVec3& pos) {
    return Audio_PcmSourceCreate(AudioBus::Voice, AudioPriority::Critical, AudioAttenuation{}, &pos);
}
void RealPush(int src, const float* s, int n) { Audio_PcmSourcePush(src, s, n); }
void RealSetPos(int src, const DVec3& p) { Audio_PcmSourceSetPosition(src, p); }
void RealDestroy(int src) { Audio_PcmSourceDestroy(src); }

// Also drops the player's buffered audio in the shared VoicePlayback source, so it stops delivering for them.
void FreeSlot(int playerId) {
    Slot& s = g_slots[playerId];
    VoicePlayback_ResetPlayer(playerId);
    if (s.src >= 0 && g_api.destroy) g_api.destroy(s.src);
    s = Slot{};
}

// VoicePlayback sink: one 960-sample frame for a player. Frames for a player that stopped talking (the playback
// source keeps delivering silence) are dropped.
void Sink(int playerId, const float* pcm, int n, const DVec3& pos) {
    if (playerId < 0 || playerId >= kVoiceMaxPlayers) return;
    Slot& s = g_slots[playerId];
    if (!s.talking || !g_api.create) return;
    if (s.src < 0) s.src = g_api.create(pos); // -1 (out of earshot): retry on the next delivered frame
    if (s.src >= 0) g_api.push(s.src, pcm, n);
}

void SetApiReal() {
    g_api = { RealCreate, RealPush, RealSetPos, RealDestroy };
}

void ResetState() {
    for (int id = 0; id < kVoiceMaxPlayers; ++id) FreeSlot(id);
}

} // namespace

bool VoiceRuntime_Init() {
    ResetState();
    if (!VoiceCodec_Init()) return false;
    g_codecOwned = true;
    SetApiReal();
    VoicePlayback_SetDecoder(VoiceCodec_Decode);
    VoicePlayback_SetSink(Sink);
    return true;
}

void VoiceRuntime_InitForTest(const VoiceRuntimePcmApi& api, VoiceDecodeFn decode) {
    ResetState();
    g_api = api;
    g_posFn = nullptr;
    VoicePlayback_SetDecoder(decode);
    VoicePlayback_SetSink(Sink);
}

void VoiceRuntime_Shutdown() {
    ResetState();
    VoicePlayback_SetSink(nullptr);
    VoicePlayback_SetDecoder(nullptr);
    if (g_codecOwned) VoiceCodec_Shutdown();
    g_codecOwned = false;
    g_posFn = nullptr;
}

void VoiceRuntime_SetPositionFn(VoicePosFn fn) { g_posFn = fn; }

int VoiceRuntime_SourceOf(int playerId) {
    return (playerId < 0 || playerId >= kVoiceMaxPlayers) ? -1 : g_slots[playerId].src;
}

void VoiceRuntime_OnPacket(int playerId, unsigned int seq, const unsigned char* bytes, int len) {
    if (playerId < 0 || playerId >= kVoiceMaxPlayers) return;
    Slot& s = g_slots[playerId];
    s.talking = true;
    s.idle = 0.0f;
    VoicePlayback_PushPacket(playerId, seq, bytes, len);
}

void VoiceRuntime_Update(float dt, Vector3 listenerPos) {
    VoicePlayback_Update(dt, DVec3(listenerPos), g_posFn);
    for (int id = 0; id < kVoiceMaxPlayers; ++id) {
        Slot& s = g_slots[id];
        if (!s.talking) continue;
        s.idle += dt;
        if (s.idle >= kVoiceIdleSeconds) { FreeSlot(id); continue; }
        DVec3 pos;
        if (s.src >= 0 && g_posFn && g_posFn(id, pos) && g_api.setPosition) g_api.setPosition(s.src, pos);
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <vector>

namespace {
struct Fake {
    int nextId = 5, createCalls = 0, failCreates = 0, pushed = 0, destroyed = 0, aims = 0;
    int lastAimSrc = -1;
    DVec3 lastAim{};
    DVec3 playerPos{3, 0, 0};
};
Fake g_fake;

int FCreate(const DVec3&) {
    ++g_fake.createCalls;
    if (g_fake.failCreates > 0) { --g_fake.failCreates; return -1; }
    return g_fake.nextId++;
}
void FPush(int, const float*, int n) { g_fake.pushed += n; }
void FAim(int src, const DVec3& p) { ++g_fake.aims; g_fake.lastAimSrc = src; g_fake.lastAim = p; }
void FDestroy(int) { ++g_fake.destroyed; }
int FDecode(const unsigned char*, int, float* pcm) {
    for (int i = 0; i < kVoiceCodecFrame; ++i) pcm[i] = 0.1f;
    return kVoiceCodecFrame;
}
bool FPos(int, DVec3& out) { out = g_fake.playerPos; return true; }

void InitFakes() {
    g_fake = Fake{};
    VoiceRuntime_InitForTest({ FCreate, FPush, FAim, FDestroy }, FDecode);
    VoiceRuntime_SetPositionFn(FPos);
}
const unsigned char kPkt[4] = { 1, 2, 3, 4 };
const Vector3 kListener{ 0, 0, 0 };
int g_leftover = 0;
void FLeftover(int, const float*, int, const DVec3&) { ++g_leftover; }
} // namespace

TEST(VoiceRuntime, CreatesSourceOnFirstFrameAndPushes) {
    InitFakes();
    VoiceRuntime_OnPacket(1, 10, kPkt, 4);
    EXPECT_EQ(-1, VoiceRuntime_SourceOf(1)); // nothing delivered yet
    VoiceRuntime_Update(kVoiceFrameSeconds, kListener);
    EXPECT_EQ(5, VoiceRuntime_SourceOf(1));
    EXPECT_EQ(1, g_fake.createCalls);
    EXPECT_EQ(960, g_fake.pushed);
    VoiceRuntime_Shutdown();
}

TEST(VoiceRuntime, ReaimsEachUpdate) {
    InitFakes();
    VoiceRuntime_OnPacket(2, 1, kPkt, 4);
    VoiceRuntime_Update(kVoiceFrameSeconds, kListener);
    g_fake.aims = 0;
    g_fake.playerPos = DVec3(7, 1, 2);
    VoiceRuntime_Update(0.001f, kListener);
    EXPECT_EQ(1, g_fake.aims);
    EXPECT_EQ(VoiceRuntime_SourceOf(2), g_fake.lastAimSrc);
    EXPECT_DOUBLE_EQ(7.0, g_fake.lastAim.x);
    VoiceRuntime_Shutdown();
}

TEST(VoiceRuntime, FreesSourceAfterIdle) {
    InitFakes();
    VoiceRuntime_OnPacket(0, 1, kPkt, 4);
    VoiceRuntime_Update(kVoiceFrameSeconds, kListener);
    ASSERT_GE(VoiceRuntime_SourceOf(0), 0);
    for (int i = 0; i < 49; ++i) VoiceRuntime_Update(0.1f, kListener); // 4.9 s + one frame
    EXPECT_GE(VoiceRuntime_SourceOf(0), 0);
    EXPECT_EQ(0, g_fake.destroyed);
    VoiceRuntime_Update(0.2f, kListener);
    EXPECT_EQ(-1, VoiceRuntime_SourceOf(0));
    EXPECT_EQ(1, g_fake.destroyed);
    int created = g_fake.createCalls;
    VoiceRuntime_Update(1.0f, kListener); // silence frames no longer recreate it
    EXPECT_EQ(created, g_fake.createCalls);
    VoiceRuntime_Shutdown();
}

TEST(VoiceRuntime, RetriesWhenCreateFails) {
    InitFakes();
    g_fake.failCreates = 1;
    VoiceRuntime_OnPacket(3, 1, kPkt, 4);
    VoiceRuntime_Update(kVoiceFrameSeconds, kListener);
    EXPECT_EQ(-1, VoiceRuntime_SourceOf(3));
    EXPECT_EQ(0, g_fake.pushed);
    VoiceRuntime_Update(kVoiceFrameSeconds, kListener);
    EXPECT_GE(VoiceRuntime_SourceOf(3), 0);
    EXPECT_EQ(2, g_fake.createCalls);
    EXPECT_EQ(960, g_fake.pushed);
    VoiceRuntime_Shutdown();
}

TEST(VoiceRuntime, IgnoresPlayersBeyondMax) {
    InitFakes();
    for (int id = 0; id < kVoiceMaxPlayers + 2; ++id) VoiceRuntime_OnPacket(id, 1, kPkt, 4);
    VoiceRuntime_Update(kVoiceFrameSeconds, kListener);
    EXPECT_EQ(kVoiceMaxPlayers, g_fake.createCalls);
    EXPECT_EQ(-1, VoiceRuntime_SourceOf(kVoiceMaxPlayers));
    VoiceRuntime_Shutdown();
    EXPECT_EQ(kVoiceMaxPlayers, g_fake.destroyed);
}

TEST(VoiceRuntime, ShutdownClearsSharedPlayback) {
    InitFakes();
    VoiceRuntime_OnPacket(4, 1, kPkt, 4);
    VoiceRuntime_Shutdown();
    g_leftover = 0;
    VoicePlayback_SetSink(FLeftover);
    VoicePlayback_Update(kVoiceFrameSeconds, DVec3{}, FPos);
    EXPECT_EQ(0, g_leftover);
    VoicePlayback_SetSink(nullptr);
}
#endif // RAYLIBGAME_UNIT_TESTS
