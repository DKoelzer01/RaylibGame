// (#3134 part 2a) Voice capture device seam: Start/Stop around an injectable backend.
#include "voicechat.h"

namespace {

const VoiceDeviceBackend* g_backend = nullptr; // the backend the next Start opens; nullptr = none installed
const VoiceDeviceBackend* g_active = nullptr;  // the backend the current Start opened; nullptr = not started
void* g_state = nullptr;                       // the state open handed out, given back to close

} // namespace

void VoiceDevice_SetBackend(const VoiceDeviceBackend* backend) {
    g_backend = backend;
}

bool VoiceDevice_Start() {
    if (g_active) return true;
    if (!g_backend) return false;
    void* st = nullptr;
    if (!g_backend->open(&st)) return false;
    g_active = g_backend;
    g_state = st;
    return true;
}

void VoiceDevice_Stop() {
    if (!g_active) return;
    g_active->close(g_state);
    g_active = nullptr;
    g_state = nullptr;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3134 part 2a): a fake device backend feeds frames through the seam ----
#include <gtest/gtest.h>

namespace {

int g_closeCount = 0;
int g_sendCount = 0;
bool g_failOpen = false; // set by a test to make FakeOpen fail

// Stands in for a real device: stores the state, and unless told to fail feeds two
// 20 ms frames of 960 samples at 0.5f through the capture core (simulating the device thread).
bool FakeOpen(void** state) {
    *state = nullptr;
    if (g_failOpen) return false;
    float pcm[kVoiceFrameSamples];
    for (int i = 0; i < kVoiceFrameSamples; ++i) pcm[i] = 0.5f;
    VoiceCapture_Feed(pcm, kVoiceFrameSamples);
    VoiceCapture_Feed(pcm, kVoiceFrameSamples);
    return true;
}

void FakeClose(void* state) {
    (void)state;
    ++g_closeCount;
}

const VoiceDeviceBackend kFakeBackend = { FakeOpen, FakeClose };

// Returns 12 fake bytes per frame so the send path sees a positive length.
int FakeEncode(const float* pcm960, unsigned char* out, int cap) {
    (void)pcm960;
    (void)out;
    (void)cap;
    return 12;
}

void FakeSend(const unsigned char* opus, int len) {
    (void)opus;
    (void)len;
    ++g_sendCount;
}

TEST(VoiceDevice, FakeBackendOpensAndFeeds) {
    VoiceCapture_Reset();
    g_closeCount = 0;
    g_sendCount = 0;
    g_failOpen = false;
    VoiceDevice_SetBackend(&kFakeBackend);
    VoiceCapture_SetEncoder(FakeEncode);
    VoiceCapture_SetSendCallback(FakeSend);
    VoiceCapture_SetEnabled(true);
    VoiceCapture_SetPushToTalk(true);

    // Opened: two frames fed, so two packets sent. Start is idempotent: no second open.
    EXPECT_TRUE(VoiceDevice_Start());
    EXPECT_TRUE(VoiceDevice_Start());
    EXPECT_EQ(2, g_sendCount);

    VoiceDevice_Stop();
    EXPECT_EQ(1, g_closeCount);
    VoiceDevice_Stop(); // already stopped: no second close
    EXPECT_EQ(1, g_closeCount);
}

TEST(VoiceDevice, OpenFailurePropagates) {
    VoiceCapture_Reset();
    g_closeCount = 0;
    g_sendCount = 0;
    g_failOpen = true;
    VoiceDevice_SetBackend(&kFakeBackend);
    VoiceCapture_SetEncoder(FakeEncode);
    VoiceCapture_SetSendCallback(FakeSend);

    // Open failed: Start reports false, nothing was fed, and Stop has nothing to close.
    EXPECT_FALSE(VoiceDevice_Start());
    EXPECT_EQ(0, g_sendCount);
    VoiceDevice_Stop();
    EXPECT_EQ(0, g_closeCount);
    g_failOpen = false;
}

TEST(VoiceDevice, GateClosedDropsFrames) {
    VoiceCapture_Reset();
    g_closeCount = 0;
    g_sendCount = 0;
    g_failOpen = false;
    VoiceDevice_SetBackend(&kFakeBackend);
    VoiceCapture_SetEncoder(FakeEncode);
    VoiceCapture_SetSendCallback(FakeSend);

    // Gate at defaults (mic off): the device opens and feeds, but the core drops everything.
    EXPECT_TRUE(VoiceDevice_Start());
    EXPECT_EQ(0, g_sendCount);
    VoiceDevice_Stop();
    EXPECT_EQ(1, g_closeCount);
}

TEST(VoiceDevice, StopWithoutStartIsSafe) {
    VoiceCapture_Reset();
    g_closeCount = 0;
    g_sendCount = 0;
    g_failOpen = false;
    VoiceDevice_SetBackend(&kFakeBackend);
    VoiceCapture_SetEncoder(FakeEncode);
    VoiceCapture_SetSendCallback(FakeSend);

    // Never started: Stop must not close anything.
    VoiceDevice_Stop();
    EXPECT_EQ(0, g_closeCount);
}

} // namespace
#endif
