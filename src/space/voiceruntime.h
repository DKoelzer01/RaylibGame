#ifndef VOICERUNTIME_H
#define VOICERUNTIME_H

// (#3134 runtime glue) Owns one Audio_PcmSource per talking remote player (Voice bus, Critical priority), fed from the
// VoicePlayback sink (jitter buffer + Opus decode). voicewiring.cpp wires it to the game and the net.
#include "voiceplayback.h"

constexpr float kVoiceIdleSeconds = 5.0f; // a source with no packets for this long is freed
// A source that refuses every push for this long is dead (stolen or ended voice) and is recreated. A full ring also
// refuses, but drains within one audio period, so it does not last this long.
constexpr float kVoiceDeadSeconds = 0.1f;

// Linear 48000 -> 44100 Hz (160:147) resampler for one stream (#5164): frames are 48 kHz, Audio_PcmSource 44.1 kHz.
struct VoiceResampler {
    int pos = 0;       // next output position, in 1/147 input samples from the next frame's start; > -147
    float prev = 0.0f; // last sample of the previous frame
};
// Writes at most n samples to out and returns how many (882 for every 960-sample frame).
int VoiceResample(VoiceResampler& r, const float* in, int n, float* out);

// The Audio_PcmSource* calls, injectable so the bookkeeping is testable (Audio v2 is dead in game_tests).
struct VoiceRuntimePcmApi {
    int (*create)(const DVec3& pos);                         // -1: out of earshot / no voice free
    int (*push)(int src, const float* samples, int n);       // samples written; 0: ring full or source dead
    void (*setPosition)(int src, const DVec3& pos);
    void (*destroy)(int src);
};

bool VoiceRuntime_Init(); // VoiceCodec_Init + decoder + sink, real Audio_PcmSource API; false if the codec fails
void VoiceRuntime_Shutdown(); // frees every source, VoiceCodec_Shutdown if Init started it
void VoiceRuntime_SetPositionFn(VoicePosFn fn); // playerId -> world position; false: player gone
// Call each frame: advances playback (frames reach the sinks), re-aims live sources, frees idle ones.
void VoiceRuntime_Update(float dt, Vector3 listenerPos);
void VoiceRuntime_OnPacket(int playerId, unsigned int seq, const unsigned char* bytes, int len);
void VoiceRuntime_DropPlayer(int playerId); // frees the source and the buffered audio now (mute)
void VoiceRuntime_SetPlayerGain(int playerId, float gain); // 0..1; back to 1 when the slot is freed
// Tests: Init without the codec, with a fake PCM API and decoder.
void VoiceRuntime_InitForTest(const VoiceRuntimePcmApi& api, VoiceDecodeFn decode);
int VoiceRuntime_SourceOf(int playerId); // -1: none (tests / debug)

#endif
