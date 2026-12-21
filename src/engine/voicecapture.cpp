// (#3134 part B1) Voice capture: see voicechat.h. Pure logic only: no Opus, no raylib, no device.
#include "voicechat.h"

#include <atomic>
#include <cstring>

namespace {

std::atomic<bool> g_enabled{false}, g_ptt{false};
VoiceEncodeFn g_encode = nullptr;
VoiceSendFn g_send = nullptr;
float g_partial[kVoiceFrameSamples]; // partial 20 ms frame being assembled
int g_partialN = 0;                  // samples already copied into g_partial (capture thread)

} // namespace

void VoiceCapture_SetEnabled(bool on) {
    g_enabled.store(on);
}

bool VoiceCapture_Enabled() {
    return g_enabled.load();
}

void VoiceCapture_SetPushToTalk(bool held) {
    g_ptt.store(held);
}

void VoiceCapture_SetEncoder(VoiceEncodeFn fn) {
    g_encode = fn;
}

void VoiceCapture_SetSendCallback(VoiceSendFn fn) {
    g_send = fn;
}

void VoiceCapture_Feed(const float* mono48k, int n) {
    // Gate closed: drop everything and reset the partial frame, so a half frame never leaks across a mute.
    if (!g_enabled.load() || !g_ptt.load()) {
        g_partialN = 0;
        return;
    }
    int consumed = 0;
    while (consumed < n) {
        g_partial[g_partialN++] = mono48k[consumed++];
        if (g_partialN == kVoiceFrameSamples) {
            unsigned char out[kVoiceOutCap];
            int r = g_encode ? g_encode(g_partial, out, kVoiceOutCap) : 0;
            if (g_send && r > 0) g_send(out, r);
            g_partialN = 0;
        }
    }
}

void VoiceCapture_Reset() {
    // Callbacks stay registered: only the gate state and the partial frame reset.
    g_enabled.store(false);
    g_ptt.store(false);
    g_partialN = 0;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3134 part B1): the gate drops audio, frames pace at 20 ms, release resets the partial ----
#include <gtest/gtest.h>

namespace {

int g_encodeCalls = 0;
int g_sendCount = 0;

// Counts calls; writes 12 fake bytes per frame so the send path sees a positive length.
int FakeEncode(const float* pcm960, unsigned char* out, int cap) {
    ++g_encodeCalls;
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

// One 20 ms frame of 960 samples at 0.5 (a quiet constant tone, loud enough to matter but not clip).
void MakePcm(float* pcm) {
    for (int i = 0; i < kVoiceFrameSamples; ++i) pcm[i] = 0.5f;
}

TEST(VoiceCapture, GateClosedNoPackets) {
    VoiceCapture_Reset();
    VoiceCapture_SetEncoder(FakeEncode);
    VoiceCapture_SetSendCallback(FakeSend);
    g_encodeCalls = 0;
    g_sendCount = 0;
    float pcm[kVoiceFrameSamples];
    MakePcm(pcm);

    VoiceCapture_SetEnabled(true);
    // Mic on but PTT not held: the gate is closed, nothing encoded or sent.
    for (int i = 0; i < 10; ++i) VoiceCapture_Feed(pcm, kVoiceFrameSamples);
    EXPECT_EQ(0, g_sendCount);
    EXPECT_EQ(0, g_encodeCalls);

    // PTT held: the same feed now produces one packet per frame.
    VoiceCapture_SetPushToTalk(true);
    VoiceCapture_Feed(pcm, kVoiceFrameSamples);
    EXPECT_EQ(1, g_sendCount);
    EXPECT_EQ(1, g_encodeCalls);
}

TEST(VoiceCapture, FramePace20ms) {
    VoiceCapture_Reset();
    VoiceCapture_SetEncoder(FakeEncode);
    VoiceCapture_SetSendCallback(FakeSend);
    g_encodeCalls = 0;
    g_sendCount = 0;
    VoiceCapture_SetEnabled(true);
    VoiceCapture_SetPushToTalk(true);
    float pcm[kVoiceFrameSamples];
    MakePcm(pcm);

    // Four full 20 ms frames: four packets, one per frame.
    for (int i = 0; i < 4; ++i) VoiceCapture_Feed(pcm, kVoiceFrameSamples);
    EXPECT_EQ(4, g_sendCount);
    EXPECT_EQ(4, g_encodeCalls);

    // A partial frame (500 samples) does not complete a packet: still four.
    VoiceCapture_Feed(pcm, 500);
    EXPECT_EQ(4, g_sendCount);
    EXPECT_EQ(4, g_encodeCalls);
}

TEST(VoiceCapture, ReleaseResetsPartialFrame) {
    VoiceCapture_Reset();
    VoiceCapture_SetEncoder(FakeEncode);
    VoiceCapture_SetSendCallback(FakeSend);
    g_encodeCalls = 0;
    g_sendCount = 0;
    VoiceCapture_SetEnabled(true);
    VoiceCapture_SetPushToTalk(true);
    float pcm[kVoiceFrameSamples];
    MakePcm(pcm);

    // Half a frame while holding: no packet yet.
    VoiceCapture_Feed(pcm, 500);
    EXPECT_EQ(0, g_sendCount);
    EXPECT_EQ(0, g_encodeCalls);

    // Release then press again: the half frame is dropped, so the next full frame is the first packet.
    VoiceCapture_SetPushToTalk(false);
    VoiceCapture_SetPushToTalk(true);
    VoiceCapture_Feed(pcm, kVoiceFrameSamples);
    EXPECT_EQ(1, g_sendCount);
    EXPECT_EQ(1, g_encodeCalls);
}

TEST(VoiceCapture, DisabledByDefault) {
    VoiceCapture_Reset();
    VoiceCapture_SetEncoder(FakeEncode);
    VoiceCapture_SetSendCallback(FakeSend);
    g_encodeCalls = 0;
    g_sendCount = 0;
    float pcm[kVoiceFrameSamples];
    MakePcm(pcm);

    // Mic OFF by default (ruling 2026-12-17): PTT held does nothing until the mic is enabled.
    EXPECT_FALSE(VoiceCapture_Enabled());
    VoiceCapture_SetPushToTalk(true);
    for (int i = 0; i < 10; ++i) VoiceCapture_Feed(pcm, kVoiceFrameSamples);
    EXPECT_EQ(0, g_sendCount);
    EXPECT_EQ(0, g_encodeCalls);
}

} // namespace
#endif
