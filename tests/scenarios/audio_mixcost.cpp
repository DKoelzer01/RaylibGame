// measure/audio-mixcost (NOT for merge): mixer-thread and audio:update cost with 32 voices on miniaudio's null device,
// with Steam Audio HRTF on the nearest N = 0, 8, 12, 16, 32 voices. Prints MIXCOST lines.
#include "perf_budget.h"
#include "audio.h"
#include "steamaudio.h"
#include <raymath.h>
#include <chrono>
#include <cmath>
#include <cstdio>

namespace {
constexpr int kN[] = { 0, 8, 12, 16, 32 };
constexpr double kWarm = 3.0, kMeasure = 15.0;
// Wall clock throughout: the audio device runs in real time whatever the game's frame rate.
double Now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); } // wall-clock: audio runs in real time
struct Mix { double first = -1.0; int e[AudioMixer::kVoices] = {}; int phase = 0; double start = -1.0; bool measuring = false; } M;

void Place() {
    const AudioListener& l = Audio_GetListener();
    const Vector3 right = Vector3Normalize(Vector3CrossProduct(l.forward, l.up));
    for (int i = 0; i < AudioMixer::kVoices; ++i) {
        const float a = i * 2.4f, r = 2.0f + 0.6f * i;
        const Vector3 o = Vector3Add(Vector3Scale(right, std::cos(a) * r), Vector3Scale(l.forward, std::sin(a) * r));
        Audio_EmitterSetPosition(M.e[i], DVec3{ l.pos.x + o.x, l.pos.y + o.y, l.pos.z + o.z });
    }
}
void Line(int n, const char* what, const AudioCost& c) {
    std::printf("MIXCOST N=%d %s mean_us=%.1f p99_us=%.1f max_us=%.1f samples=%d\n", n, what, c.meanUs, c.p99Us, c.maxUs, c.n);
}
}

SCENARIO("audio/mixcost") {
    s.tags = { "perf" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 800.0;
    s.record = false;

    s.step("settle", 2000.0, [](ScenarioCtx& c) {
        if (M.first < 0.0) M.first = Now();
        c.waitingFor("an idle world (60 s at most)");
        const double t = Now() - M.first;
        return t >= 60.0 || (t >= 5.0 && WorldIdle());
    });
    s.step("phases", 2000.0, [](ScenarioCtx& c) {
        if (M.start < 0.0) {
            if (!Audio_Active()) Audio_Init(); // scenarios run as a bench, which skips it in main()
            if (!c.check("audio device open", Audio_Active())) { c.fail("no audio device"); return true; }
            std::printf("MIXCOST backend: %s\n", Audio_SpatialBackend());
            std::fflush(stdout);
            if (!c.check("Steam Audio HRTF active", SteamAudio::Active(), SteamAudio::Status())) { c.fail("Steam Audio is not active"); return true; }
            const char* names[] = { "hum", "wind", "water", "test_noise" };
            for (int i = 0; i < AudioMixer::kVoices; ++i) {
                M.e[i] = Audio_EmitterCreate(Audio_Sound(names[i % 4]), AudioBus::Machines, AudioPriority::High);
                Audio_EmitterSetPlaying(M.e[i], true);
            }
            Audio_MeasureHrtfNearest(kN[0]);
            M.start = Now();
        }
        Place();
        c.waitingFor("the timed phases");
        const int n = kN[M.phase];
        if (!M.measuring) {
            if (Now() - M.start >= kWarm) { Audio_MeasureStart(); M.measuring = true; M.start = Now(); }
            return false;
        }
        const double elapsed = Now() - M.start;
        if (elapsed < kMeasure) return false;
        const AudioMeasureReport r = Audio_MeasureStop();
        const double periodUs = r.frameRate > 0 ? r.periodFrames / r.frameRate * 1e6 : 0.0;
        std::printf("MIXCOST N=%d voices=%d hrtf=%d period_frames=%.0f rate_hz=%.0f period_us=%.0f mixer_core_pct=%.2f\n",
                    n, r.voices, r.hrtfVoices, r.periodFrames, r.frameRate, periodUs, r.mixCorePct);
        Line(n, "mixer_cpu_per_period", r.mix);
        Line(n, "update_wall_per_frame", r.update);
        Line(n, "update_cpu_per_frame", r.updateCpu);
        Line(n, "setworld_wall_per_frame", r.world);
        std::printf("MIXCOST N=%d update_calls_per_s=%.1f update_core_pct=%.3f\n", n, r.update.n / elapsed,
                    r.updateCpu.meanUs * r.updateCpu.n / (elapsed * 1e4));
        const SteamAudio::SimStats sim = SteamAudio::GetSimStats();
        std::printf("MIXCOST N=%d sim_thread last_ms=%.2f max_ms=%.2f sources=%d ticks=%lld\n", n, sim.lastMs, sim.maxMs, sim.sources, sim.ticks);
        std::fflush(stdout);
        c.check("32 voices playing", r.voices == AudioMixer::kVoices, std::to_string(r.voices));
        if (!c.check("HRTF voices as asked", n == 0 ? r.hrtfVoices == 0 : r.hrtfVoices > 0, std::to_string(r.hrtfVoices))) {
            c.fail("HRTF voice count does not match N=" + std::to_string(n));
            return true;
        }
        c.metric("mixer core %, N=" + std::to_string(n), r.mixCorePct, "%", false);
        M.measuring = false;
        M.start = Now();
        if (++M.phase < (int)(sizeof kN / sizeof *kN)) { Audio_MeasureHrtfNearest(kN[M.phase]); return false; }
        for (int e : M.e) Audio_EmitterDestroy(e);
        Audio_Shutdown();
        return true;
    });
}
