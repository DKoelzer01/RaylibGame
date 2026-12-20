#ifndef VOICECHAT_H
#define VOICECHAT_H
// (#3134 part B1) Voice capture: no Opus/device. Mic OFF by default (ruling 2026-12-17).
typedef int (*VoiceEncodeFn)(const float* pcm960, unsigned char* out, int cap); // bytes written, or <= 0
typedef void (*VoiceSendFn)(const unsigned char* opus, int len);
constexpr int kVoiceFrameSamples = 960; // 48 kHz mono, 20 ms
constexpr int kVoiceOutCap = 400;       // max encoded bytes per frame
void VoiceCapture_SetEnabled(bool on);
bool VoiceCapture_Enabled();
void VoiceCapture_SetPushToTalk(bool held);
void VoiceCapture_SetEncoder(VoiceEncodeFn fn);
void VoiceCapture_SetSendCallback(VoiceSendFn fn);
void VoiceCapture_Feed(const float* mono48k, int n); // capture thread
void VoiceCapture_Reset();
#endif
