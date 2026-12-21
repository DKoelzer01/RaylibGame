// (#3134 part 2a) Voice capture device seam: Start/Stop around an injectable backend.
#include "voicechat.h"
#include "voicecodec.h"
#include <external/miniaudio.h> // raylib 5.5 bundles miniaudio (raudio.c compiles it into libraylib.a); declarations only, no MINIAUDIO_IMPLEMENTATION.

namespace {

const VoiceDeviceBackend* g_backend = nullptr; // the backend the next Start opens; nullptr = built-in miniaudio backend
const VoiceDeviceBackend* g_active = nullptr;  // the backend the current Start opened; nullptr = not started
void* g_state = nullptr;                       // the state open handed out, given back to close

void MaDataCallback(ma_device* device, void* output, const void* input, ma_uint32 frameCount) {
    (void)device; (void)output;
    // Runs on miniaudio's device thread: VoiceCapture_Feed is atomics-only, safe here.
    VoiceCapture_Feed(static_cast<const float*>(input), (int)frameCount);
}
ma_device_config MiniaudioConfig() {
    ma_device_config cfg = ma_device_config_init(ma_device_type_capture);
    cfg.sampleRate = (ma_uint32)kVoiceCodecRate; // 48000 Hz
    cfg.capture.format = ma_format_f32;
    cfg.capture.channels = 1; // mono
    cfg.dataCallback = MaDataCallback;
    return cfg;
}
struct MaCapture { ma_device device; };
bool MaOpen(void** state) {
    auto* mc = new MaCapture();
    const ma_device_config cfg = MiniaudioConfig();
    if (ma_device_init(nullptr, &cfg, &mc->device) != MA_SUCCESS) { delete mc; return false; }
    if (ma_device_start(&mc->device) != MA_SUCCESS) { ma_device_uninit(&mc->device); delete mc; return false; }
    *state = mc;
    return true;
}
void MaClose(void* state) {
    auto* mc = static_cast<MaCapture*>(state);
    ma_device_uninit(&mc->device); // stops the device, joins its thread
    delete mc;
}
const VoiceDeviceBackend kMiniaudioBackend = { MaOpen, MaClose };

// The encoder the capture core calls: captured frames go straight to Opus (voicecodec.cpp).
int CodecEncode(const float* pcm960, unsigned char* out, int cap) {
    return VoiceCodec_Encode(pcm960, out, cap);
}

} // namespace

void VoiceDevice_SetBackend(const VoiceDeviceBackend* backend) {
    g_backend = backend;
}

bool VoiceDevice_Start() {
    if (g_active) return true; // already started
    const VoiceDeviceBackend* backend = g_backend ? g_backend : &kMiniaudioBackend; // built-in backend
    if (!VoiceCodec_Init()) return false; // Opus unavailable: do not open the device
    void* st = nullptr;
    if (!backend->open(&st)) { VoiceCodec_Shutdown(); return false; }
    g_active = backend;
    g_state = st;
    VoiceCapture_SetEncoder(&CodecEncode); // captured frames encode through Opus from now on
    return true;
}

void VoiceDevice_Stop() {
    if (!g_active) return;
    g_active->close(g_state);
    g_active = nullptr;
    g_state = nullptr;
    VoiceCodec_Shutdown();
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3134 part 2a): a fake device backend feeds frames through the seam ----
#include <gtest/gtest.h>
#include <cstring>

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

struct PumpState {};
bool PumpOpen(void** state) { *state = new PumpState(); return true; }
void PumpClose(void* state) { delete static_cast<PumpState*>(state); }
const VoiceDeviceBackend kPumpBackend = { PumpOpen, PumpClose }; // no feed at open

unsigned char g_pkts[8][kVoiceOutCap];
int g_lens[8];
int g_nLens = 0;

void RecordSend(const unsigned char* opus, int len) {
    if (g_nLens < 8) {
        memcpy(g_pkts[g_nLens], opus, (size_t)len);
        g_lens[g_nLens] = len;
    }
    ++g_nLens;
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

TEST(VoiceDeviceMiniaudio, ConfigIs48kMonoCapture) {
    ma_device_config cfg = MiniaudioConfig();
    EXPECT_EQ(ma_device_type_capture, cfg.deviceType);
    EXPECT_EQ(48000u, cfg.sampleRate);
    EXPECT_EQ(ma_format_f32, cfg.capture.format);
    EXPECT_EQ(1u, cfg.capture.channels);
    EXPECT_NE(nullptr, cfg.dataCallback);
}

TEST(VoiceDeviceMiniaudio, CallbackFeedsCore) {
    VoiceCapture_Reset();
    g_sendCount = 0;
    VoiceCapture_SetEncoder(FakeEncode);
    VoiceCapture_SetSendCallback(FakeSend);
    VoiceCapture_SetEnabled(true);
    VoiceCapture_SetPushToTalk(true);
    float pcm[kVoiceFrameSamples];
    for (int i = 0; i < kVoiceFrameSamples; ++i) pcm[i] = 0.5f;
    ma_device dummy;
    MaDataCallback(&dummy, nullptr, pcm, kVoiceFrameSamples);
    EXPECT_EQ(1, g_sendCount);
}

TEST(VoiceDeviceCodec, FramesEncodeToOpus) {
    VoiceCapture_Reset();
    g_nLens = 0;
    VoiceDevice_SetBackend(&kPumpBackend);
    VoiceCapture_SetSendCallback(RecordSend);
    VoiceCapture_SetEnabled(true);
    VoiceCapture_SetPushToTalk(true);
    ASSERT_TRUE(VoiceDevice_Start());

    float pcm[kVoiceFrameSamples];
    for (int i = 0; i < kVoiceFrameSamples; ++i) pcm[i] = 0.2f;
    VoiceCapture_Feed(pcm, kVoiceFrameSamples);
    VoiceCapture_Feed(pcm, kVoiceFrameSamples);

    EXPECT_EQ(2, g_nLens);
    for (int i = 0; i < g_nLens; ++i) {
        EXPECT_GT(g_lens[i], 0);
        EXPECT_LE(g_lens[i], kVoiceOutCap);
        float out[kVoiceFrameSamples];
        EXPECT_EQ(kVoiceCodecFrame, VoiceCodec_Decode(g_pkts[i], g_lens[i], out));
    }

    VoiceDevice_Stop();
}

TEST(VoiceDeviceCodec, StopShutsCodecDown) {
    VoiceCapture_Reset();
    g_nLens = 0;
    VoiceDevice_SetBackend(&kPumpBackend);
    VoiceCapture_SetSendCallback(RecordSend);
    VoiceCapture_SetEnabled(true);
    VoiceCapture_SetPushToTalk(true);
    ASSERT_TRUE(VoiceDevice_Start());

    VoiceDevice_Stop();

    unsigned char buf[kVoiceOutCap];
    float pcm[kVoiceFrameSamples];
    for (int i = 0; i < kVoiceFrameSamples; ++i) pcm[i] = 0.2f;
    EXPECT_EQ(-1, VoiceCodec_Encode(pcm, buf, kVoiceOutCap));
}

} // namespace
#endif
