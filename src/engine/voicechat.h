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
// Device backend (#3134 part 2): delivers captured 48 kHz mono frames to VoiceCapture_Feed
// on the device's own thread. The mic gate stays in the capture core; mic OFF by default.
struct VoiceDeviceBackend {
    bool (*open)(void** state); // open the device; *state goes to close; false = unavailable
    void (*close)(void* state);
    int (*deviceCount)(); // optional: number of capture devices, -1 when unavailable
    const char* (*deviceName)(int index); // optional: name for index, nullptr when unavailable
    bool (*openIndex)(void** state, int index); // optional: open device by index; -1 = default device
};
void VoiceDevice_SetBackend(const VoiceDeviceBackend* backend); // nullptr = use the built-in miniaudio backend
void VoiceDevice_SetSelectedDevice(int index); // -1 = default device
void VoiceDevice_SetSelectedName(const char* name); // nullptr/empty = default
int VoiceDevice_IndexForName(const char* name); // device index, or -1 for null/empty/missing name
int VoiceDevice_SelectedDevice(); // effective resolved index: name resolved fresh, else stored index if in range, else -1
int VoiceDevice_DeviceCount();
const char* VoiceDevice_DeviceName(int index);
bool VoiceDevice_Start(); // open the device (installed backend, else miniaudio); idempotent; false when Opus or the open fails
bool VoiceDevice_Start(int index); // open the selected capture device by index; -1 = default
void VoiceDevice_Stop();  // close the device; safe when not started
float VoiceDevice_InputLevel(); // 0..1; holds the peak between capture blocks
#endif
