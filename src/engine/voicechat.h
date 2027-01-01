#ifndef VOICECHAT_H
#define VOICECHAT_H
#include <string>
#include <vector>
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
// Device backend (#3134 part 2): delivers captured 48 kHz mono frames to VoiceCapture_Feed
// on the device's own thread. The mic gate stays in the capture core; mic OFF by default.
struct VoiceDeviceBackend {
    bool (*open)(const char* name, void** state); // "" = the default device; *state goes to close; false = unavailable
    void (*close)(void* state);
    void (*list)(std::vector<std::string>& names); // input device names; may be nullptr. Opens no device
};
void VoiceDevice_SetBackend(const VoiceDeviceBackend* backend); // nullptr = use the built-in miniaudio backend
// The chosen input device, by name (settings.txt). SetName only stores it: VoiceWiring reopens when it changes.
void VoiceDevice_SetName(const char* name);
const std::string& VoiceDevice_Name();
std::vector<std::string> VoiceDevice_List(); // enumerates now (never call per frame); no empty or repeated names
// The choice after `current` on the settings button: Default (""), each listed name, Default. A missing name goes to Default.
std::string VoiceDevice_NextName(const std::string& current, const std::vector<std::string>& names);
// Opens the chosen device (installed backend, else miniaudio), or the default one when it is missing or fails;
// idempotent; false when Opus or the open fails.
bool VoiceDevice_Start();
void VoiceDevice_Stop();  // close the device; safe when not started
#endif
