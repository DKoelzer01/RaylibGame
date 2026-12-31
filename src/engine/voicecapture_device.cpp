// (#3134 part 2a) Voice capture device seam: Start/Stop around an injectable backend.
#include "voicechat.h"
#include "voicecodec.h"
#include <external/miniaudio.h> // raylib 5.5 bundles miniaudio (raudio.c compiles it into libraylib.a); declarations only, no MINIAUDIO_IMPLEMENTATION.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstring>
#include <utility>
#include <string>
#include <vector>

namespace {

const VoiceDeviceBackend* g_backend = nullptr; // the backend the next Start opens; nullptr = built-in miniaudio backend
const VoiceDeviceBackend* g_active = nullptr;  // the backend the current Start opened; nullptr = not started
void* g_state = nullptr;                       // the state open handed out, given back to close
int g_selectedDevice = -1;                     // -1 = default device
std::atomic<float> g_peak{0.0f};               // peak raw input level since last read (device thread writes, main thread consumes)

void MaDataCallback(ma_device* device, void* output, const void* input, ma_uint32 frameCount) {
    (void)device; (void)output;
    // Measure raw input regardless of the mic gate, so the meter moves whenever the device delivers samples.
    if (input != nullptr && frameCount > 0) {
        const float* samples = static_cast<const float*>(input);
        float peak = 0.0f;
        for (ma_uint32 i = 0; i < frameCount; ++i) peak = std::max(peak, std::fabs(samples[i]));
        float current = g_peak.load(); // keep only the larger value: a quieter frame must not lower the peak
        while (peak > current && !g_peak.compare_exchange_weak(current, peak)) {}
    }
    // Runs on miniaudio's device thread: VoiceCapture_Feed is atomics-only, safe here.
    VoiceCapture_Feed(static_cast<const float*>(input), (int)frameCount);
}
ma_device_config MiniaudioConfig(const ma_device_id* captureDeviceId) {
    ma_device_config cfg = ma_device_config_init(ma_device_type_capture);
    cfg.sampleRate = (ma_uint32)kVoiceCodecRate; // 48000 Hz
    cfg.capture.format = ma_format_f32;
    cfg.capture.channels = 1; // mono
    cfg.capture.pDeviceID = captureDeviceId; // non-null selects a specific capture device
    cfg.dataCallback = MaDataCallback;
    return cfg;
}
ma_device_config MiniaudioConfig() { return MiniaudioConfig(nullptr); }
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
namespace {
std::vector<ma_device_id> g_cachedIds;
std::vector<std::string> g_cachedNames;
bool g_cachedLoaded = false;
void MaLoadCaptureDevices() {
    if (g_cachedLoaded) return; // enumerate once; ids/names are stable for the process
    g_cachedLoaded = true;
    ma_context context;
    if (ma_context_init(nullptr, 0, nullptr, &context) != MA_SUCCESS) return;
    ma_device_info* infos = nullptr;
    ma_uint32 count = 0;
    // The bundled header names this ma_context_get_devices; capture-only call.
    if (ma_context_get_devices(&context, nullptr, nullptr, &infos, &count) == MA_SUCCESS && infos) {
        for (ma_uint32 i = 0; i < count; ++i) {
            g_cachedIds.push_back(infos[i].id);
            g_cachedNames.emplace_back(infos[i].name);
        }
    }
    ma_context_uninit(&context); // invalidates infos; the copies above survive
}
} // namespace
int MaDeviceCount() {
    MaLoadCaptureDevices();
    return (int)g_cachedIds.size();
}
const char* MaDeviceName(int index) {
    MaLoadCaptureDevices();
    if (index < 0 || index >= (int)g_cachedNames.size()) return nullptr;
    return g_cachedNames[(size_t)index].c_str();
}
bool MaOpenIndex(void** state, int index) {
    if (index < 0) return MaOpen(state); // default device
    MaLoadCaptureDevices();
    if (index >= (int)g_cachedIds.size()) return MaOpen(state); // out of range: default device
    auto* mc = new MaCapture();
    const ma_device_config cfg = MiniaudioConfig(&g_cachedIds[(size_t)index]);
    if (ma_device_init(nullptr, &cfg, &mc->device) != MA_SUCCESS) { delete mc; return false; }
    if (ma_device_start(&mc->device) != MA_SUCCESS) { ma_device_uninit(&mc->device); delete mc; return false; }
    *state = mc;
    return true;
}
const VoiceDeviceBackend kMiniaudioBackend = { MaOpen, MaClose, MaDeviceCount, MaDeviceName, MaOpenIndex };

// The encoder the capture core calls: captured frames go straight to Opus (voicecodec.cpp).
int CodecEncode(const float* pcm960, unsigned char* out, int cap) {
    return VoiceCodec_Encode(pcm960, out, cap);
}

} // namespace

void VoiceDevice_SetBackend(const VoiceDeviceBackend* backend) {
    g_backend = backend;
}

void VoiceDevice_SetSelectedDevice(int index) {
    g_selectedDevice = index;
}

int VoiceDevice_DeviceCount() {
    const VoiceDeviceBackend* backend = g_backend ? g_backend : &kMiniaudioBackend;
    if (!backend->deviceCount) return -1;
    return backend->deviceCount();
}

const char* VoiceDevice_DeviceName(int index) {
    const VoiceDeviceBackend* backend = g_backend ? g_backend : &kMiniaudioBackend;
    if (!backend->deviceName) return nullptr;
    if (backend->deviceCount) {
        int count = backend->deviceCount();
        if (count <= 0 || index < 0 || index >= count) return nullptr;
    } else if (index < 0) {
        return nullptr;
    }
    return backend->deviceName(index);
}

bool VoiceDevice_Start() {
    return VoiceDevice_Start(g_selectedDevice);
}

bool VoiceDevice_Start(int index) {
    if (g_active) return true; // already started: never drop the push-to-talk gate
    const VoiceDeviceBackend* backend = g_backend ? g_backend : &kMiniaudioBackend; // built-in backend
    int resolved = index < 0 ? -1 : index;
    if (resolved >= 0 && backend->deviceCount && resolved >= backend->deviceCount()) resolved = -1; // out of range: default device
    if (!VoiceCodec_Init()) return false; // Opus unavailable: do not open the device
    void* st = nullptr;
    bool opened = backend->openIndex ? backend->openIndex(&st, resolved) : backend->open(&st);
    if (!opened) { VoiceCodec_Shutdown(); return false; }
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

float VoiceDevice_InputLevel() {
    // Reading consumes the peak, so the meter decays to zero between frames.
    return std::clamp(g_peak.exchange(0.0f), 0.0f, 1.0f);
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

int g_lastOpenIndex = 0;
int FakeIndexedCount() { return 2; }
const char* FakeIndexedName(int index) { return index == 0 ? "Fake A" : index == 1 ? "Fake B" : nullptr; }
bool FakeIndexedOpen(void** state, int index) { g_lastOpenIndex = index; *state = nullptr; return true; }
const VoiceDeviceBackend kIndexedBackend = { FakeOpen, FakeClose, FakeIndexedCount, FakeIndexedName, FakeIndexedOpen };

TEST(VoiceDevice, StartIndexSelectsAndOutOfRangeFallsBack) {
    VoiceCapture_Reset();
    g_closeCount = 0;
    g_sendCount = 0;
    g_failOpen = false;
    VoiceDevice_SetBackend(&kIndexedBackend);
    VoiceCapture_SetEncoder(FakeEncode);
    VoiceCapture_SetSendCallback(FakeSend);
    ASSERT_TRUE(VoiceDevice_Start(1));
    EXPECT_EQ(1, g_lastOpenIndex);
    VoiceDevice_Stop();
    ASSERT_TRUE(VoiceDevice_Start(99));
    EXPECT_EQ(-1, g_lastOpenIndex);
    VoiceDevice_Stop();
    ASSERT_TRUE(VoiceDevice_Start(-1));
    EXPECT_EQ(-1, g_lastOpenIndex);
    VoiceDevice_Stop();
    EXPECT_EQ(2, VoiceDevice_DeviceCount());
    EXPECT_STREQ("Fake A", VoiceDevice_DeviceName(0));
    EXPECT_STREQ("Fake B", VoiceDevice_DeviceName(1));
    VoiceDevice_SetSelectedDevice(1);
    ASSERT_TRUE(VoiceDevice_Start());
    EXPECT_EQ(1, g_lastOpenIndex);
    VoiceDevice_Stop();
    VoiceDevice_SetSelectedDevice(-1);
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

TEST(VoiceDevice, InputLevelPeakAndConsume) {
    VoiceCapture_Reset();
    VoiceCapture_SetEnabled(false); // gate closed: the meter measures raw input regardless
    float pcm[kVoiceFrameSamples];
    for (int i = 0; i < kVoiceFrameSamples; ++i) pcm[i] = 0.5f;
    ma_device dummy;
    MaDataCallback(&dummy, nullptr, pcm, kVoiceFrameSamples);
    EXPECT_FLOAT_EQ(0.5f, VoiceDevice_InputLevel());
    EXPECT_FLOAT_EQ(0.0f, VoiceDevice_InputLevel()); // consumed: decays to zero between frames
    for (int i = 0; i < kVoiceFrameSamples; ++i) pcm[i] = 1.5f;
    MaDataCallback(&dummy, nullptr, pcm, kVoiceFrameSamples);
    EXPECT_FLOAT_EQ(1.0f, VoiceDevice_InputLevel()); // clamped to 1
    for (int i = 0; i < kVoiceFrameSamples; ++i) pcm[i] = 0.0f;
    MaDataCallback(&dummy, nullptr, pcm, kVoiceFrameSamples);
    EXPECT_FLOAT_EQ(0.0f, VoiceDevice_InputLevel());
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
