#ifndef VIDEOCAPTURE_H
#define VIDEOCAPTURE_H

// (#5056) Real-time video capture (--video <name>). This file: the pure helpers (ring slot math, the ffmpeg argv, encoder
// choice, the frames.csv row) and VideoSink, the writer thread that pipes raw RGBA frames to an ffmpeg child. No raylib and no
// GL here; the PBO readback ring lives in recorder.cpp. POSIX only: VideoSink::Open fails with a message on Windows.
#include <condition_variable>
#include <cstdint>
#include <deque>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

namespace VideoCapture {

constexpr int kVideoRingSlots = 3; // PBOs in the ring: frame n is read back into slot n % 3 and mapped 2 frames later
inline int VideoSlotWrite(int n) { return n % kVideoRingSlots; } // the slot frame n (0-based) is read back into
// The slot to map when frame n has just been issued: that of frame n-2, or -1 while fewer than 2 frames are in flight.
inline int VideoSlotReady(int n) { return n >= kVideoRingSlots - 1 ? (n - (kVideoRingSlots - 1)) % kVideoRingSlots : -1; }

// A window resize mid-capture makes frames not fit the encoder, so they are skipped. Count them in a row; Mismatch() returns true
// once the run is long enough (kMax) that the capture should end instead of waiting for a size that may never come back.
struct VideoSizeMismatchGate {
    static constexpr int kMax = 120; // about 2 s at 60 fps
    int run = 0;
    void Match() { run = 0; }
    bool Mismatch() { return ++run >= kMax; }
};

// Encoder: an explicit choice (RAYLIBGAME_VIDEO_ENCODER: h264_nvenc, hevc_nvenc, h264_vaapi, libx264) wins; else NVIDIA
// (/dev/nvidiactl) gets h264_nvenc, Intel/AMD (a DRI render node) h264_vaapi, anything else libx264.
std::string VideoPickEncoder(const std::string& requested, bool hasNvidia, bool hasRenderNode);

// The argv (program name included: "ffmpeg") reading raw RGBA frames from stdin and writing outPath. Frames arrive with the
// wall-clock as their timestamps (the real clock, no fixed dt), come out at a constant fps (frames repeated over a hitch), are
// flipped (GL reads bottom-up) and cropped to even size. Unknown encoders fall back to libx264 -preset ultrafast.
std::vector<std::string> VideoFfmpegArgv(const std::string& encoder, int width, int height, int fps, const std::string& outPath);

// The contact sheet extracted from the finished mp4: ~25 evenly spaced frames, 5 columns, 240 px wide each.
std::vector<std::string> VideoSheetArgv(const std::string& mp4, const std::string& sheetPng, int frames);

std::string VideoCsvHeader();
std::string VideoCsvRow(int frame, double tSeconds, double frameMs);

// Writer thread + ffmpeg child. Push copies nothing: it takes the frame buffer by move; the queue is bounded and Push returns
// false (frame dropped) when the child is behind, so the render thread never waits.
class VideoSink {
public:
    ~VideoSink() { Close(); }
    // argv[0] is the program (looked up in PATH). False with err filled when the child can't start (or on Windows).
    bool Open(const std::vector<std::string>& argv, std::string& err);
    bool Push(std::vector<uint8_t>&& frame); // false: queue full / not open / child gone
    int Close();                              // flush, close the pipe, wait for the child: its exit status (-1: never opened)
    bool Failed() const { return failed; }    // a write to the child failed
private:
    void Loop();
    int fd = -1;
    long pid = -1;
    std::thread th;
    std::mutex m;
    std::condition_variable cv;
    std::deque<std::vector<uint8_t>> q;
    bool ending = false;
    bool failed = false;
    static constexpr size_t kMaxQueued = 8;
};

// Runs argv to completion (no shell), stdout/stderr silenced: its exit status, -1 when it can't start.
int VideoRun(const std::vector<std::string>& argv);

} // namespace VideoCapture

#endif // VIDEOCAPTURE_H
