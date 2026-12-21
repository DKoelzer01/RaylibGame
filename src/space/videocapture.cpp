// (#5056) Video capture helpers and the ffmpeg writer: see videocapture.h.
#include "videocapture.h"

#include <cstdio>

#ifndef _WIN32
#include <csignal>
#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace VideoCapture {

std::string VideoPickEncoder(const std::string& requested, bool hasNvidia, bool hasRenderNode) {
    if (requested == "h264_nvenc" || requested == "hevc_nvenc" || requested == "h264_vaapi" || requested == "libx264") return requested;
    if (hasNvidia) return "h264_nvenc";
    if (hasRenderNode) return "h264_vaapi";
    return "libx264";
}

std::vector<std::string> VideoFfmpegArgv(const std::string& encoder, int width, int height, int fps, const std::string& outPath) {
    std::vector<std::string> a{ "ffmpeg", "-y", "-loglevel", "error", "-use_wallclock_as_timestamps", "1", "-f", "rawvideo",
                                "-pix_fmt", "rgba", "-s", std::to_string(width) + "x" + std::to_string(height), "-i", "pipe:0" };
    const std::string flipCrop = "vflip,crop=trunc(iw/2)*2:trunc(ih/2)*2";
    if (encoder == "h264_vaapi") {
        a.insert(a.end(), { "-vaapi_device", "/dev/dri/renderD128", "-vf", flipCrop + ",format=nv12,hwupload", "-c:v", "h264_vaapi" });
    } else if (encoder == "h264_nvenc" || encoder == "hevc_nvenc") {
        a.insert(a.end(), { "-vf", flipCrop + ",format=yuv420p", "-c:v", encoder, "-preset", "p4" });
    } else {
        a.insert(a.end(), { "-vf", flipCrop + ",format=yuv420p", "-c:v", "libx264", "-preset", "ultrafast" });
    }
    a.insert(a.end(), { "-r", std::to_string(fps), outPath });
    return a;
}

std::vector<std::string> VideoSheetArgv(const std::string& mp4, const std::string& sheetPng, int frames) {
    const int step = frames > 25 ? frames / 25 : 1;
    return { "ffmpeg", "-y", "-loglevel", "error", "-i", mp4, "-vf",
             "select=not(mod(n\\," + std::to_string(step) + ")),scale=240:-1,tile=5x5", "-frames:v", "1", sheetPng };
}

std::string VideoCsvHeader() { return "frame,wall_s,frame_ms"; }

std::string VideoCsvRow(int frame, double tSeconds, double frameMs) {
    char buf[96];
    std::snprintf(buf, sizeof buf, "%d,%.3f,%.3f", frame, tSeconds, frameMs);
    return std::string(buf);
}

#ifdef _WIN32
bool VideoSink::Open(const std::vector<std::string>&, std::string& err) { err = "--video is POSIX only (needs fork and a pipe to ffmpeg); use --record on Windows"; return false; }
bool VideoSink::Push(std::vector<uint8_t>&&) { return false; }
int VideoSink::Close() { return -1; }
void VideoSink::Loop() {}
int VideoRun(const std::vector<std::string>&) { return -1; }
#else
static std::vector<char*> CArgv(const std::vector<std::string>& argv) {
    std::vector<char*> c;
    for (const std::string& s : argv) c.push_back(const_cast<char*>(s.c_str()));
    c.push_back(nullptr);
    return c;
}

bool VideoSink::Open(const std::vector<std::string>& argv, std::string& err) {
    if (fd >= 0 || argv.empty()) { err = "sink already open or empty argv"; return false; }
    int p[2], ex[2]; // ex: a close-on-exec pipe that tells us the exec failed
    if (pipe(p) != 0 || pipe(ex) != 0) { err = "pipe() failed"; return false; }
    fcntl(ex[1], F_SETFD, FD_CLOEXEC);
    std::signal(SIGPIPE, SIG_IGN); // a dead ffmpeg is a failed write, not a dead game
    const std::vector<char*> c = CArgv(argv);
    const pid_t child = fork();
    if (child < 0) { err = "fork() failed"; close(p[0]); close(p[1]); close(ex[0]); close(ex[1]); return false; }
    if (child == 0) {
        dup2(p[0], 0);
        close(p[0]); close(p[1]); close(ex[0]);
        execvp(c[0], c.data());
        const char z = 1; (void)!write(ex[1], &z, 1);
        _exit(127);
    }
    close(p[0]); close(ex[1]);
    char z;
    const bool execFailed = read(ex[0], &z, 1) == 1;
    close(ex[0]);
    if (execFailed) { close(p[1]); waitpid(child, nullptr, 0); err = "can't run " + argv[0] + " (is ffmpeg installed and on PATH?)"; return false; }
    fd = p[1]; pid = child; ending = false; failed = false;
    th = std::thread(&VideoSink::Loop, this);
    return true;
}

bool VideoSink::Push(std::vector<uint8_t>&& frame) {
    if (fd < 0) return false;
    {
        std::lock_guard<std::mutex> lk(m);
        if (failed || q.size() >= kMaxQueued) return false;
        q.push_back(std::move(frame));
    }
    cv.notify_one();
    return true;
}

void VideoSink::Loop() {
    for (;;) {
        std::vector<uint8_t> f;
        {
            std::unique_lock<std::mutex> lk(m);
            cv.wait(lk, [this] { return !q.empty() || ending; });
            if (q.empty()) return;
            f = std::move(q.front());
            q.pop_front();
        }
        size_t off = 0;
        while (off < f.size()) {
            const ssize_t w = write(fd, f.data() + off, f.size() - off);
            if (w <= 0) { std::lock_guard<std::mutex> lk(m); failed = true; q.clear(); break; }
            off += (size_t)w;
        }
    }
}

int VideoSink::Close() {
    if (fd < 0) return -1;
    { std::lock_guard<std::mutex> lk(m); ending = true; }
    cv.notify_all();
    if (th.joinable()) th.join();
    close(fd); fd = -1;
    int st = 0;
    waitpid((pid_t)pid, &st, 0);
    pid = -1;
    return WIFEXITED(st) ? WEXITSTATUS(st) : -1;
}

int VideoRun(const std::vector<std::string>& argv) {
    if (argv.empty()) return -1;
    const std::vector<char*> c = CArgv(argv);
    const pid_t child = fork();
    if (child < 0) return -1;
    if (child == 0) {
        const int nul = open("/dev/null", O_RDWR);
        if (nul >= 0) { dup2(nul, 0); dup2(nul, 1); dup2(nul, 2); }
        execvp(c[0], c.data());
        _exit(127);
    }
    int st = 0;
    waitpid(child, &st, 0);
    return WIFEXITED(st) ? WEXITSTATUS(st) : -1;
}
#endif

} // namespace VideoCapture

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <filesystem>

using namespace VideoCapture;

TEST(VideoCapture, RingSlotMath) {
    EXPECT_EQ(VideoSlotWrite(0), 0);
    EXPECT_EQ(VideoSlotWrite(2), 2);
    EXPECT_EQ(VideoSlotWrite(3), 0);
    EXPECT_EQ(VideoSlotReady(0), -1); // fewer than 2 frames in flight
    EXPECT_EQ(VideoSlotReady(1), -1);
    EXPECT_EQ(VideoSlotReady(2), 0);  // frame 0's slot, now 2 frames old
    EXPECT_EQ(VideoSlotReady(3), 1);
    EXPECT_EQ(VideoSlotReady(4), 2);
    EXPECT_EQ(VideoSlotReady(5), 0);
    for (int n = 2; n < 30; ++n) EXPECT_NE(VideoSlotReady(n), VideoSlotWrite(n)) << "never map the slot being written";
}

TEST(VideoCapture, SizeMismatchGate) {
    VideoSizeMismatchGate g;
    for (int i = 0; i < VideoSizeMismatchGate::kMax - 1; ++i) EXPECT_FALSE(g.Mismatch());
    g.Match(); // the size came back: the run starts over
    for (int i = 0; i < VideoSizeMismatchGate::kMax - 1; ++i) EXPECT_FALSE(g.Mismatch());
    EXPECT_TRUE(g.Mismatch());
}

TEST(VideoCapture, PickEncoder) {
    EXPECT_EQ(VideoPickEncoder("", true, true), "h264_nvenc");
    EXPECT_EQ(VideoPickEncoder("", false, true), "h264_vaapi");
    EXPECT_EQ(VideoPickEncoder("", false, false), "libx264");
    EXPECT_EQ(VideoPickEncoder("hevc_nvenc", false, false), "hevc_nvenc") << "an explicit choice wins";
    EXPECT_EQ(VideoPickEncoder("bogus", true, false), "h264_nvenc") << "an unknown request is ignored";
}

TEST(VideoCapture, FfmpegArgvPerEncoder) {
    auto has = [](const std::vector<std::string>& v, const std::string& s) { for (const auto& x : v) if (x == s) return true; return false; };
    const auto nv = VideoFfmpegArgv("h264_nvenc", 1920, 1080, 60, "/tmp/capture.mp4");
    EXPECT_EQ(nv.front(), "ffmpeg");
    EXPECT_EQ(nv.back(), "/tmp/capture.mp4");
    EXPECT_TRUE(has(nv, "1920x1080"));
    EXPECT_TRUE(has(nv, "pipe:0"));
    EXPECT_TRUE(has(nv, "-use_wallclock_as_timestamps")) << "the real clock, not a fixed rate";
    EXPECT_TRUE(has(nv, "h264_nvenc"));
    EXPECT_FALSE(has(nv, "libx264"));
    EXPECT_TRUE(has(VideoFfmpegArgv("hevc_nvenc", 640, 360, 30, "o.mp4"), "hevc_nvenc"));
    const auto va = VideoFfmpegArgv("h264_vaapi", 1280, 720, 60, "o.mp4");
    EXPECT_TRUE(has(va, "h264_vaapi"));
    EXPECT_TRUE(has(va, "-vaapi_device"));
    const auto x = VideoFfmpegArgv("libx264", 640, 480, 30, "o.mp4");
    EXPECT_TRUE(has(x, "libx264"));
    EXPECT_TRUE(has(x, "ultrafast"));
    EXPECT_EQ(VideoFfmpegArgv("nope", 640, 480, 30, "o.mp4"), x) << "unknown encoder: the libx264 fallback";
    // the output is "-r <fps> <path>" at the end, and no stray "-f <path>" (the output format comes from the extension)
    EXPECT_EQ(x[x.size() - 3], "-r");
    EXPECT_EQ(x[x.size() - 2], "30");
}

TEST(VideoCapture, SheetArgvAndCsv) {
    const auto s = VideoSheetArgv("a.mp4", "sheet.png", 250);
    EXPECT_EQ(s.back(), "sheet.png");
    bool step10 = false;
    for (const auto& t : s) if (t.find("mod(n\\,10)") != std::string::npos) step10 = true;
    EXPECT_TRUE(step10) << "250 frames -> every 10th";
    EXPECT_EQ(VideoCsvHeader(), "frame,wall_s,frame_ms");
    EXPECT_EQ(VideoCsvRow(0, 0.0, 16.0), "0,0.000,16.000");
    EXPECT_EQ(VideoCsvRow(123, 2.0485, 16.6666), "123,2.049,16.667");
}

#ifndef _WIN32
TEST(VideoCapture, SinkPipesFramesToTheChild) {
    namespace fs = std::filesystem;
    std::error_code ec;
    const fs::path base = fs::temp_directory_path() / "rg-videosink-test";
    fs::remove_all(base, ec);
    fs::create_directories(base, ec);
    const std::string out = (base / "out.raw").string();
    VideoSink sink;
    std::string err;
    ASSERT_TRUE(sink.Open({ "sh", "-c", "cat > '" + out + "'" }, err)) << err;
    for (int i = 0; i < 3; ++i) EXPECT_TRUE(sink.Push(std::vector<uint8_t>(1000, (uint8_t)i)));
    EXPECT_EQ(sink.Close(), 0);
    EXPECT_FALSE(sink.Failed());
    EXPECT_EQ(fs::file_size(out), 3000u);
    fs::remove_all(base, ec);
}

TEST(VideoCapture, SinkOpenFailsWithoutTheProgram) {
    VideoSink sink;
    std::string err;
    EXPECT_FALSE(sink.Open({ "rg-no-such-program-5056" }, err));
    EXPECT_NE(err.find("ffmpeg"), std::string::npos);
    EXPECT_FALSE(sink.Push(std::vector<uint8_t>(10)));
    EXPECT_EQ(sink.Close(), -1);
}
#endif
#endif // RAYLIBGAME_UNIT_TESTS
