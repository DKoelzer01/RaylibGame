#pragma once
// Opus voice codec wrapper (#3134): 48 kHz mono, 20 ms frames, 24 kbit/s, DTX off.

constexpr int kVoiceCodecRate = 48000;
constexpr int kVoiceCodecFrame = 960; // 20 ms at 48 kHz
constexpr int kVoiceCodecBitrate = 24000; // bits/s

bool VoiceCodec_Init();
void VoiceCodec_Shutdown();
int VoiceCodec_Encode(const float* pcm, unsigned char* out, int outCap); // kVoiceCodecFrame samples in; bytes or -1
int VoiceCodec_Decode(const unsigned char* data, int n, float* pcm); // kVoiceCodecFrame or -1
