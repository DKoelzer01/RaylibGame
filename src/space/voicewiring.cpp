// (#3134) See voicewiring.h.
#include "voicewiring.h"

#include <map>
#include <mutex>
#include <set>

#include "netclient.h"
#include "worldtypes.h"
#include "voicechat.h"
#include "voicecodec.h"
#include "voiceruntime.h"

namespace {

constexpr size_t kOutgoingMax = 32;                          // ~0.6 s; the oldest is dropped
constexpr double kSlotReuseSeconds = kVoiceIdleSeconds + 0.5; // VoiceRuntime has freed the slot by then
constexpr double kMouthHeightM = 1.6;
constexpr double kSpeakingSeconds = 0.3; // bridges the gaps between 20 ms frames and late packets

std::mutex g_outMutex;
std::deque<std::vector<uint8_t>> g_out; // capture thread -> main thread

struct Speaker { uint32_t session = 0; double heard = 0.0; bool used = false; };
Speaker g_speakers[kVoiceMaxPlayers];
double g_clock = 0.0;

const NetClient* g_client = nullptr; // for the position callback, set by Update
bool g_runtime = false, g_runtimeFailed = false;
bool g_mic = false, g_micFailed = false, g_ptt = false;
int g_openedDevice = -2; // device index the open mic is on; -2 = not open
bool g_meterReopened = false; // the meter-only reopen for this continuous mic-on run has happened
bool g_incoming = true;
std::set<uint32_t> g_muted; // sessions; the host gives a rejoining player the same one
std::map<uint32_t, int> g_volume; // session -> percent; absent: 100

void OnCaptured(const unsigned char* opus, int len) { // capture thread
    std::lock_guard<std::mutex> lock(g_outMutex);
    g_out.emplace_back(opus, opus + len);
    if (g_out.size() > kOutgoingMax) g_out.pop_front();
}

bool SlotPosition(int slot, DVec3& out) {
    if (!g_client || slot < 0 || slot >= kVoiceMaxPlayers || !g_speakers[slot].used) return false;
    uint64_t body = 0; DVec3 local{};
    if (!NetClient_OtherView(*g_client, g_speakers[slot].session, body, local)) return false;
    Planetoid* b = Planetoid::findNet(body);
    if (!b) return false;
    const double r = local.length();
    out = b->toWorldD(r > 1e-6 ? local * (1.0 + kMouthHeightM / r) : local);
    return true;
}

// The slot of a session, taking a free or long-silent one for a new speaker; -1: all eight are talking.
int TakeSlot(uint32_t session) {
    int slot = VoiceWiring_SlotOf(session);
    for (int i = 0; slot < 0 && i < kVoiceMaxPlayers; ++i)
        if (!g_speakers[i].used || g_clock - g_speakers[i].heard > kSlotReuseSeconds) slot = i;
    if (slot >= 0) g_speakers[slot] = { session, g_clock, true };
    return slot;
}

// Stops a speaker's playback now and frees their slot.
void Drop(Speaker& s) {
    if (s.used) VoiceRuntime_DropPlayer((int)(&s - g_speakers));
    s = Speaker{};
}

void Stop() {
    VoiceWiring_SetMic(false, false);
    if (g_runtime) VoiceRuntime_Shutdown();
    g_runtime = g_runtimeFailed = false;
    for (Speaker& s : g_speakers) s = Speaker{};
    g_muted.clear();
    g_volume.clear();
    g_client = nullptr;
}

} // namespace

int VoiceWiring_SlotOf(uint32_t session) {
    for (int i = 0; i < kVoiceMaxPlayers; ++i)
        if (g_speakers[i].used && g_speakers[i].session == session) return i;
    return -1;
}

void VoiceWiring_SetIncoming(bool on) {
    g_incoming = on;
    if (!on) for (Speaker& s : g_speakers) Drop(s);
}

void VoiceWiring_SetMuted(uint32_t session, bool muted) {
    if (!muted) { g_muted.erase(session); return; }
    g_muted.insert(session);
    const int slot = VoiceWiring_SlotOf(session);
    if (slot >= 0) Drop(g_speakers[slot]);
}

bool VoiceWiring_Muted(uint32_t session) { return g_muted.count(session) != 0; }

int VoiceWiring_Volume(uint32_t session) {
    const auto it = g_volume.find(session);
    return it == g_volume.end() ? 100 : it->second;
}

void VoiceWiring_CycleVolume(uint32_t session) {
    const int v = VoiceWiring_Volume(session);
    g_volume[session] = v > 25 ? v - 25 : 100;
}

bool VoiceWiring_Speaking(uint32_t session) {
    const int slot = VoiceWiring_SlotOf(session);
    return slot >= 0 && g_clock - g_speakers[slot].heard < kSpeakingSeconds;
}

void VoiceWiring_SetMic(bool want, bool pttHeld) {
    if (!want) g_micFailed = false; // turning the setting off and on tries the device again
    // No getter exposes the stored device selection, so a mic-on call that is not
    // push-to-talk (meter-only) reopens the device once per run: a changed
    // selection takes effect at the next open, and the open below restarts it.
    if (want && g_mic && !pttHeld && !g_meterReopened) {
        VoiceDevice_Stop();
        g_mic = false;
        g_openedDevice = -2;
        if (g_runtime) VoiceCodec_Init(); // Stop shut the codec down: playback still needs the decoder
        std::lock_guard<std::mutex> lock(g_outMutex);
        g_out.clear();
        g_meterReopened = true;
    }
    if (want && !g_mic && !g_micFailed) {
        VoiceCapture_SetSendCallback(OnCaptured);
        g_mic = VoiceDevice_Start();
        g_micFailed = !g_mic;
        g_openedDevice = g_mic ? -1 : -2; // a successful start is on the selected device
        // A failed open shut the codec down, and playback decodes with it.
        if (g_micFailed && g_runtime) VoiceCodec_Init();
    }
    g_ptt = g_mic && want && pttHeld;
    VoiceCapture_SetEnabled(g_mic && want);
    VoiceCapture_SetPushToTalk(g_ptt);
    if (!want && g_mic) {
        VoiceDevice_Stop(); // (joins the capture thread)
        g_mic = false;
        g_openedDevice = -2;
        g_meterReopened = false;
        if (g_runtime) VoiceCodec_Init(); // Stop shut the codec down: playback still needs the decoder
        std::lock_guard<std::mutex> lock(g_outMutex);
        g_out.clear();
    }
    if (pttHeld) g_meterReopened = false;
}

bool VoiceWiring_Transmitting() { return g_ptt; }

bool VoiceWiring_PopOutgoing(std::vector<uint8_t>& out) {
    std::lock_guard<std::mutex> lock(g_outMutex);
    if (g_out.empty()) return false;
    out = std::move(g_out.front());
    g_out.pop_front();
    return true;
}

void VoiceWiring_Receive(std::deque<MsgVoiceChat>& heard, float dt) {
    for (const MsgVoiceChat& m : heard) {
        if (!g_incoming || VoiceWiring_Muted(m.from)) continue;
        const int slot = TakeSlot(m.from);
        if (slot < 0) continue;
        VoiceRuntime_OnPacket(slot, m.seq, m.opus.data(), (int)m.opus.size());
        VoiceRuntime_SetPlayerGain(slot, VoiceWiring_Volume(m.from) / 100.0f); // every packet: slots are reused
    }
    heard.clear();
    g_clock += dt; // after the packets: VoiceRuntime has not had this frame's dt yet, so a hitch frees no slot early
}

void VoiceWiring_Update(NetClient& c, bool joined, float dt, const DVec3& listener, bool micAllowed, bool micOn, int pttKey, bool pttHeld) {
    if (!joined) {
        Stop();
        c.voice.clear();
        // Meter only: push-to-talk false drops captured frames in the core, but the device still measures the level.
        if (micAllowed && micOn && pttKey > 0) VoiceWiring_SetMic(true, false);
        return;
    }
    g_client = &c;
    if (!g_runtime && !g_runtimeFailed) {
        g_runtime = VoiceRuntime_Init();
        g_runtimeFailed = !g_runtime;
        VoiceRuntime_SetPositionFn(SlotPosition);
    }
    VoiceWiring_SetMic(micAllowed && micOn && pttKey > 0, pttHeld);
    std::vector<uint8_t> frame;
    while (VoiceWiring_PopOutgoing(frame)) NetClient_SendVoice(c, frame.data(), (int)frame.size());
    VoiceWiring_Receive(c.voice, dt);
    VoiceRuntime_Update(dt, listener.toFloat());
}

void VoiceWiring_Shutdown() { Stop(); }

#ifdef RAYLIBGAME_UNIT_TESTS
// Injected frames and a fake device backend: no test here opens a real device.
#include <gtest/gtest.h>

namespace {

int g_opens = 0, g_closes = 0;
bool g_openFails = false;
int g_lastIndex = -1;
bool FakeOpen(void**) { ++g_opens; return !g_openFails; }
void FakeClose(void*) { ++g_closes; }
int FakeIndexedCount() { return 2; }
const char* FakeIndexedName(int index) { return index == 0 ? "Fake A" : index == 1 ? "Fake B" : nullptr; }
bool FakeIndexedOpen(void** state, int index) { ++g_opens; g_lastIndex = index; *state = nullptr; return !g_openFails; }
const VoiceDeviceBackend kFake = { FakeOpen, FakeClose };
const VoiceDeviceBackend kFakeIndexed = { FakeOpen, FakeClose, FakeIndexedCount, FakeIndexedName, FakeIndexedOpen };

void Reset() {
    VoiceWiring_Shutdown();
    VoiceWiring_SetIncoming(true);
    VoiceCapture_Reset();
    VoiceDevice_SetBackend(&kFake);
    g_opens = g_closes = 0;
    g_openFails = false;
}

void Speak() { // one injected 20 ms frame
    float pcm[kVoiceFrameSamples];
    for (float& s : pcm) s = 0.2f;
    VoiceCapture_Feed(pcm, kVoiceFrameSamples);
}

bool EncoderAlive() {
    float pcm[kVoiceCodecFrame] = {};
    unsigned char buf[kVoiceOutCap];
    return VoiceCodec_Encode(pcm, buf, kVoiceOutCap) > 0;
}

} // namespace

TEST(VoiceWiring, DeviceStaysClosedUnlessAllowedAndOn) {
    Reset();
    NetClient c;
    VoiceWiring_Update(c, true, 0.02f, DVec3{}, false, true, 5, true); // headless or a test run
    VoiceWiring_Update(c, true, 0.02f, DVec3{}, true, false, 5, true); // the setting off (the default)
    VoiceWiring_Update(c, false, 0.02f, DVec3{}, true, true, 5, true); // not on a server: meter-only open
    EXPECT_EQ(1, g_opens);
    VoiceWiring_Update(c, false, 0.02f, DVec3{}, true, false, 5, true); // not joined and off: closes the meter
    EXPECT_EQ(1, g_closes);
    VoiceWiring_Update(c, true, 0.02f, DVec3{}, true, true, 0, true);  // no push-to-talk key bound
    EXPECT_EQ(1, g_opens);
    VoiceWiring_Shutdown();
    VoiceDevice_SetBackend(nullptr);
}

TEST(VoiceWiring, DeviceChangeReopensWhileMicOn) {
    Reset();
    VoiceDevice_SetBackend(&kFakeIndexed);
    VoiceDevice_SetSelectedDevice(0);
    g_lastIndex = -1;
    VoiceWiring_SetMic(true, false);
    EXPECT_EQ(1, g_opens);
    EXPECT_EQ(0, g_lastIndex);
    VoiceDevice_SetSelectedDevice(1);
    VoiceWiring_SetMic(true, false);
    EXPECT_EQ(1, g_closes);
    EXPECT_EQ(2, g_opens);
    EXPECT_EQ(1, g_lastIndex);
    VoiceWiring_SetMic(false, false);
    EXPECT_EQ(2, g_closes);
    VoiceDevice_SetSelectedDevice(-1);
    VoiceWiring_Shutdown();
    VoiceDevice_SetBackend(nullptr);
}

TEST(VoiceWiring, CapturedFramesQueueOnlyWhilePushToTalk) {
    Reset();
    std::vector<uint8_t> out;
    VoiceWiring_SetMic(true, false);
    Speak();
    EXPECT_FALSE(VoiceWiring_PopOutgoing(out));
    VoiceWiring_SetMic(true, true);
    EXPECT_TRUE(VoiceWiring_Transmitting());
    Speak();
    EXPECT_TRUE(VoiceWiring_PopOutgoing(out));
    EXPECT_FALSE(out.empty());
    VoiceWiring_SetMic(false, true);
    EXPECT_FALSE(VoiceWiring_Transmitting());
    EXPECT_EQ(1, g_opens);
    EXPECT_EQ(1, g_closes);
    VoiceWiring_Shutdown();
    VoiceDevice_SetBackend(nullptr);
}

TEST(VoiceWiring, CodecOutlivesTheMic) {
    Reset();
    NetClient c;
    VoiceWiring_Update(c, true, 0.02f, DVec3{}, true, true, 5, false);
    VoiceWiring_Update(c, true, 0.02f, DVec3{}, true, false, 5, false);
    EXPECT_TRUE(EncoderAlive()); // Init makes encoder and decoder together
    g_openFails = true;
    VoiceWiring_Update(c, true, 0.02f, DVec3{}, true, true, 5, false);
    VoiceWiring_Update(c, true, 0.02f, DVec3{}, true, true, 5, false);
    EXPECT_EQ(2, g_opens); // a failed open is not retried every frame
    EXPECT_TRUE(EncoderAlive());
    VoiceWiring_Shutdown();
    VoiceDevice_SetBackend(nullptr);
}

TEST(VoiceWiring, SessionsGetSlotsAndSilentOnesAreReused) {
    Reset();
    std::deque<MsgVoiceChat> heard;
    for (uint32_t s = 1; s <= kVoiceMaxPlayers + 1; ++s) heard.push_back({ 100 + s, 1, kNetVoiceContinue, { 1 } });
    VoiceWiring_Receive(heard, 0.02f);
    EXPECT_TRUE(heard.empty());
    EXPECT_EQ(0, VoiceWiring_SlotOf(101));
    EXPECT_EQ(7, VoiceWiring_SlotOf(108));
    EXPECT_EQ(-1, VoiceWiring_SlotOf(109));
    heard.push_back({ 109, 1, kNetVoiceContinue, { 1 } });
    VoiceWiring_Receive(heard, (float)kSlotReuseSeconds + 1.0f); // a hitch: VoiceRuntime has not freed a slot yet
    EXPECT_EQ(-1, VoiceWiring_SlotOf(109));
    heard.push_back({ 109, 2, kNetVoiceContinue, { 1 } });
    VoiceWiring_Receive(heard, 0.02f);
    EXPECT_EQ(0, VoiceWiring_SlotOf(109));
    EXPECT_EQ(-1, VoiceWiring_SlotOf(101));
    VoiceWiring_Shutdown();
    VoiceDevice_SetBackend(nullptr);
}

namespace {
int g_sources = 0, g_destroyed = 0;
int SrcCreate(const DVec3&) { return g_sources++; }
float g_pushed = 0.0f; // the first sample of the last push
int SrcPush(int, const float* s, int n) { g_pushed = s[0]; return n; }
void SrcAim(int, const DVec3&) {}
void SrcDestroy(int) { ++g_destroyed; }
int SrcDecode(const unsigned char*, int, float* pcm) {
    for (int i = 0; i < kVoiceCodecFrame; ++i) pcm[i] = 0.1f;
    return kVoiceCodecFrame;
}
bool SrcPos(int, DVec3& out) { out = DVec3{ 3, 0, 0 }; return true; }

// One frame from session 7, then one playback tick.
void Hear(unsigned int seq) {
    std::deque<MsgVoiceChat> heard;
    heard.push_back({ 7, seq, kNetVoiceContinue, { 1 } });
    VoiceWiring_Receive(heard, kVoiceFrameSeconds);
    VoiceRuntime_Update(kVoiceFrameSeconds, Vector3{ 0, 0, 0 });
}

void InitPlayback() {
    Reset();
    g_sources = g_destroyed = 0;
    VoiceRuntime_InitForTest({ SrcCreate, SrcPush, SrcAim, SrcDestroy }, SrcDecode);
    VoiceRuntime_SetPositionFn(SrcPos);
}

void EndPlayback() {
    VoiceRuntime_Shutdown();
    VoiceWiring_Shutdown();
    VoiceWiring_SetIncoming(true);
    VoiceDevice_SetBackend(nullptr);
}
} // namespace

TEST(VoiceWiring, MuteStopsPlaybackUntilUnmuted) {
    InitPlayback();
    Hear(1);
    EXPECT_EQ(1, g_sources);
    EXPECT_TRUE(VoiceWiring_Speaking(7));
    VoiceWiring_SetMuted(7, true);
    EXPECT_EQ(1, g_destroyed); // at once, not after the idle time
    EXPECT_FALSE(VoiceWiring_Speaking(7));
    Hear(2);
    EXPECT_EQ(1, g_sources);
    EXPECT_EQ(-1, VoiceWiring_SlotOf(7));
    VoiceWiring_SetMuted(7, false);
    Hear(3);
    EXPECT_EQ(2, g_sources);
    EndPlayback();
}

TEST(VoiceWiring, VolumeScalesOnlyThatPlayerAndResetsOnLeave) {
    InitPlayback();
    VoiceWiring_CycleVolume(8); // someone else's
    Hear(1);
    EXPECT_FLOAT_EQ(0.1f, g_pushed);
    for (int percent : { 75, 50, 25, 100 }) {
        VoiceWiring_CycleVolume(7);
        EXPECT_EQ(percent, VoiceWiring_Volume(7));
    }
    VoiceWiring_CycleVolume(7);
    VoiceWiring_CycleVolume(7); // 50
    Hear(2);
    EXPECT_FLOAT_EQ(0.05f, g_pushed);
    VoiceWiring_Shutdown(); // leaving the server
    EXPECT_EQ(100, VoiceWiring_Volume(7));
    EndPlayback();
}

TEST(VoiceWiring, IncomingOffStopsEveryVoice) {
    InitPlayback();
    Hear(1);
    VoiceWiring_SetIncoming(false);
    EXPECT_EQ(1, g_destroyed);
    Hear(2);
    EXPECT_EQ(1, g_sources);
    VoiceWiring_SetIncoming(true);
    Hear(3);
    EXPECT_EQ(2, g_sources);
    EndPlayback();
}

TEST(VoiceWiring, SpeakingEndsShortlyAfterTheLastFrame) {
    InitPlayback();
    Hear(1);
    std::deque<MsgVoiceChat> none;
    VoiceWiring_Receive(none, 0.5f);
    EXPECT_FALSE(VoiceWiring_Speaking(7));
    EndPlayback();
}
#endif
