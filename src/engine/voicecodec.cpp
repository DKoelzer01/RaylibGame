#include "voicecodec.h"

#include <opus.h>

static OpusEncoder* g_enc = nullptr;
static OpusDecoder* g_dec = nullptr;

#ifdef RAYLIBGAME_UNIT_TESTS
static int g_shutdownCalls = 0;
int VoiceCodec_TestShutdownCount() { return g_shutdownCalls; }
#endif

bool VoiceCodec_Init() {
    VoiceCodec_Shutdown(); // a repeated Init must destroy the previous codec, not leak it
    int err = OPUS_OK;
    g_enc = opus_encoder_create(kVoiceCodecRate, 1, OPUS_APPLICATION_AUDIO, &err);
    if (err != OPUS_OK) return false;
    opus_encoder_ctl(g_enc, OPUS_SET_BITRATE(kVoiceCodecBitrate));
    g_dec = opus_decoder_create(kVoiceCodecRate, 1, &err);
    if (err != OPUS_OK) {
        opus_encoder_destroy(g_enc);
        g_enc = nullptr;
        return false;
    }
    return true;
}

void VoiceCodec_Shutdown() {
#ifdef RAYLIBGAME_UNIT_TESTS
    ++g_shutdownCalls;
#endif
    if (g_enc) opus_encoder_destroy(g_enc);
    g_enc = nullptr;
    if (g_dec) opus_decoder_destroy(g_dec);
    g_dec = nullptr;
}

int VoiceCodec_Encode(const float* pcm, unsigned char* out, int outCap) {
    if (!g_enc || !pcm || !out) return -1;
    const int n = opus_encode_float(g_enc, pcm, kVoiceCodecFrame, out, outCap);
    return n < 0 ? -1 : n;
}

int VoiceCodec_Decode(const unsigned char* data, int n, float* pcm) {
    if (!g_dec || !data || !pcm) return -1;
    const int m = opus_decode_float(g_dec, data, n, pcm, kVoiceCodecFrame, 0);
    return m < 0 ? -1 : kVoiceCodecFrame;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3134): the encode/decode roundtrip ----
#include "unit_helpers.h"
#include <cmath>

TEST(VoiceCodec, RoundtripSine) {
    ASSERT_TRUE(VoiceCodec_Init());
    float pcm[kVoiceCodecFrame];
    for (int i = 0; i < kVoiceCodecFrame; ++i)
        pcm[i] = 0.2f * sinf(2.0f * (float)M_PI * 440.0f * (float)i / 48000.0f);
    unsigned char buf[400];
    const int n = VoiceCodec_Encode(pcm, buf, 400);
    ASSERT_GT(n, 0);
    ASSERT_LE(n, 400);
    float out[kVoiceCodecFrame];
    ASSERT_EQ(VoiceCodec_Decode(buf, n, out), kVoiceCodecFrame);
    // Pearson correlation of the roundtrip signal with the input. Opus adds an internal algorithmic delay
    // (its startup transient shifts the output), so compare at the best lag (searched up to 20 ms = 960 samples,
    // the frame length itself) instead of at zero lag.
    double best = -2.0;
    for (int lag = 0; lag <= kVoiceCodecFrame; ++lag) {
        double sx = 0.0, sy = 0.0, sxx = 0.0, syy = 0.0, sxy = 0.0;
        const int cnt = kVoiceCodecFrame - lag;
        for (int i = lag; i < kVoiceCodecFrame; ++i) {
            sx += pcm[i];
            sy += out[i - lag];
            sxx += (double)pcm[i] * pcm[i];
            syy += (double)out[i - lag] * out[i - lag];
            sxy += (double)pcm[i] * out[i - lag];
        }
        const double den = std::sqrt((cnt * sxx - sx * sx) * (cnt * syy - sy * sy));
        if (den > 0.0) best = std::max(best, (cnt * sxy - sx * sy) / den);
    }
    EXPECT_GE(best, 0.8);
    VoiceCodec_Shutdown();
}

TEST(VoiceCodec, SilenceRoundtrip) {
    ASSERT_TRUE(VoiceCodec_Init());
    float pcm[kVoiceCodecFrame] = {};
    unsigned char buf[400];
    const int n = VoiceCodec_Encode(pcm, buf, 400);
    ASSERT_GT(n, 0);
    float out[kVoiceCodecFrame];
    ASSERT_EQ(VoiceCodec_Decode(buf, n, out), kVoiceCodecFrame);
    for (int i = 0; i < kVoiceCodecFrame; ++i)
        EXPECT_LT(std::fabs(out[i]), 0.01f);
    VoiceCodec_Shutdown();
}

TEST(VoiceCodec, RepeatedInitShutdownsFirst) {
    g_shutdownCalls = 0;
    ASSERT_TRUE(VoiceCodec_Init());
    const int afterFirst = VoiceCodec_TestShutdownCount();
    ASSERT_TRUE(VoiceCodec_Init()); // repeated Init must shut the first codec down first
    EXPECT_EQ(afterFirst + 1, VoiceCodec_TestShutdownCount());
    // The codec still works after the repeated Init.
    float pcm[kVoiceCodecFrame];
    for (int i = 0; i < kVoiceCodecFrame; ++i) pcm[i] = 0.1f;
    unsigned char buf[400];
    ASSERT_GT(VoiceCodec_Encode(pcm, buf, 400), 0);
    VoiceCodec_Shutdown();
    EXPECT_EQ(afterFirst + 2, VoiceCodec_TestShutdownCount());
}
#endif
