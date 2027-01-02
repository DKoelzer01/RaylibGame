// (#1583) Frame pacing: see framepacer.h. No raylib header here (windows.h clashes with it); raylib's SetTargetFPS is
// declared by hand.
#include "framepacer.h"

#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <thread>

#if defined(_WIN32)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#ifndef CREATE_WAITABLE_TIMER_HIGH_RESOLUTION
#define CREATE_WAITABLE_TIMER_HIGH_RESOLUTION 0x00000002
#endif
#endif

extern "C" void SetTargetFPS(int fps); // raylib

namespace {
using Clock = std::chrono::steady_clock;
int gTarget = 0;
Clock::time_point gNext{};
bool gHaveNext = false;

void SleepUntil(Clock::time_point deadline) {
    // Sleep to ~0.5 ms before the deadline, then spin (a sleep can wake late; the spin is exact).
    const auto spinFrom = deadline - std::chrono::microseconds(500);
#if defined(_WIN32)
    static HANDLE timer = CreateWaitableTimerExW(nullptr, nullptr, CREATE_WAITABLE_TIMER_HIGH_RESOLUTION, TIMER_ALL_ACCESS);
    if (!timer) timer = CreateWaitableTimerExW(nullptr, nullptr, 0, TIMER_ALL_ACCESS); // older Windows: the plain timer
    const auto now = Clock::now();
    if (timer && spinFrom > now) {
        LARGE_INTEGER due;
        due.QuadPart = -(LONGLONG)(std::chrono::duration_cast<std::chrono::nanoseconds>(spinFrom - now).count() / 100); // relative, 100 ns
        if (due.QuadPart < 0 && SetWaitableTimer(timer, &due, 0, nullptr, nullptr, FALSE)) WaitForSingleObject(timer, INFINITE);
    }
#else
    if (spinFrom > Clock::now()) std::this_thread::sleep_until(spinFrom);
#endif
    while (Clock::now() < deadline) std::this_thread::yield();
}
} // namespace

void FramePacer_SetTarget(int fps) {
    gHaveNext = false;
    // RAYLIBGAME_RAYLIB_PACING=1: raylib's own cap inside EndDrawing, as before (an A/B, and the way back)
    static const bool raylibPacing = [] { const char* v = std::getenv("RAYLIBGAME_RAYLIB_PACING"); return v && *v && *v != '0'; }();
    if (raylibPacing) { gTarget = 0; SetTargetFPS(fps > 0 ? fps : 0); return; }
    gTarget = fps > 0 ? fps : 0;
    SetTargetFPS(0); // the game paces; raylib doesn't wait
}

int FramePacer_Target() { return gTarget; }

void FramePacer_Wait() {
    if (gTarget <= 0) { gHaveNext = false; return; }
    const auto period = std::chrono::nanoseconds(1000000000LL / gTarget);
    const auto now = Clock::now();
    // A frame that ran over (or the first): start a new rhythm from now, no catching up with short frames.
    if (!gHaveNext || now > gNext + period) { gNext = now + period; gHaveNext = true; return; }
    if (now < gNext) SleepUntil(gNext);
    gNext += period;
}

int FrameFenceRing::EndFrame() {
    if (!create || !wait || !destroy) return 0;
    const int cap = maxInFlight < 1 ? 1 : (maxInFlight > kCap ? kCap : maxInFlight);
    if (count == kCap) { destroy(user, ring[head]); head = (head + 1) % kCap; --count; } // cannot happen below; never overflow
    const Handle h = create(user);
    if (h) { ring[(head + count) % kCap] = h; ++count; }
    int waits = 0;
    while (count >= cap) {
        const Handle old = ring[head];
        head = (head + 1) % kCap; --count;
        if (!wait(user, old)) ++timeouts;
        destroy(user, old);
        ++waits;
    }
    return waits;
}

void FrameFenceRing::Clear() {
    while (count > 0) { destroy(user, ring[head]); head = (head + 1) % kCap; --count; }
}

#if RAYLIBGAME_HEADLESS_PLATFORM
// The EGL backend only (Linux, src/platform/rcore_headless.c). GL entry points are declared by hand, as in scene.cpp.
extern "C" {
    int RaylibHeadless_GLMode(void); // 1 = a real EGL context, 2 = the null GL
    extern void* (*glad_glFenceSync)(unsigned, unsigned);
    extern unsigned (*glad_glClientWaitSync)(void*, unsigned, unsigned long long);
    extern void (*glad_glDeleteSync)(void*);
}
namespace {
FrameFenceRing::Handle GlCreate(void*) { return (FrameFenceRing::Handle)(uintptr_t)glad_glFenceSync(0x9117 /*GL_SYNC_GPU_COMMANDS_COMPLETE*/, 0); }
bool GlWait(void*, FrameFenceRing::Handle h) {
    // GL_SYNC_FLUSH_COMMANDS_BIT: the fence's own commands are flushed; 1 s bound. ALREADY_SIGNALED 0x911A, CONDITION_SATISFIED 0x911C.
    const unsigned r = glad_glClientWaitSync((void*)(uintptr_t)h, 0x1, 1000000000ULL);
    if (r == 0x911A || r == 0x911C) return true;
    static bool warned = false;
    if (!warned) { warned = true; fprintf(stderr, "frame fence: wait %s (result 0x%x); continuing without it\n", r == 0x911B ? "timed out after 1 s" : "failed", r); }
    return false;
}
void GlDestroy(void*, FrameFenceRing::Handle h) { glad_glDeleteSync((void*)(uintptr_t)h); }
} // namespace
#endif

void FrameFence_EndFrame() {
#if RAYLIBGAME_HEADLESS_PLATFORM
    static const bool on = [] {
        const char* v = std::getenv("RAYLIBGAME_FRAME_FENCE");
        if (v && *v == '0') return false;
        return RaylibHeadless_GLMode() == 1 && glad_glFenceSync && glad_glClientWaitSync && glad_glDeleteSync;
    }();
    if (!on) return;
    static FrameFenceRing ring = [] { FrameFenceRing r; r.create = GlCreate; r.wait = GlWait; r.destroy = GlDestroy; return r; }();
    ring.EndFrame();
#endif
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <vector>

namespace {
struct FakeGl {
    std::vector<std::pair<char, unsigned long long>> log; // 'c' create, 'w' wait, 'd' destroy
    unsigned long long next = 1;
    bool timeout = false;
};
FrameFenceRing MakeRing(FakeGl& g, int depth) {
    FrameFenceRing r;
    r.user = &g;
    r.maxInFlight = depth;
    r.create = [](void* u) { auto& f = *static_cast<FakeGl*>(u); f.log.push_back({'c', f.next}); return f.next++; };
    r.wait = [](void* u, FrameFenceRing::Handle h) { auto& f = *static_cast<FakeGl*>(u); f.log.push_back({'w', h}); return !f.timeout; };
    r.destroy = [](void* u, FrameFenceRing::Handle h) { static_cast<FakeGl*>(u)->log.push_back({'d', h}); };
    return r;
}
} // namespace

TEST(FrameFenceRing, WaitsOnFrameNBeforeFrameNPlus2) {
    FakeGl g; FrameFenceRing r = MakeRing(g, 2);
    EXPECT_EQ(r.EndFrame(), 0); // frame 1 submitted: nothing to wait for
    EXPECT_EQ(r.Pending(), 1);
    EXPECT_EQ(r.EndFrame(), 1); // frame 2 submitted: wait on frame 1 before frame 3 starts
    ASSERT_EQ(g.log.size(), 4u);
    EXPECT_EQ(g.log[2], (std::pair<char, unsigned long long>{'w', 1}));
    EXPECT_EQ(g.log[3], (std::pair<char, unsigned long long>{'d', 1}));
    EXPECT_EQ(r.Pending(), 1);
    r.EndFrame(); r.EndFrame();
    EXPECT_EQ(r.Pending(), 1);
    EXPECT_EQ(r.timeouts, 0);
}

TEST(FrameFenceRing, EveryCreatedFenceIsDestroyedOnce) {
    FakeGl g; FrameFenceRing r = MakeRing(g, 2);
    for (int i = 0; i < 20; ++i) r.EndFrame();
    r.Clear();
    int c = 0, d = 0;
    for (auto& e : g.log) { c += e.first == 'c'; d += e.first == 'd'; }
    EXPECT_EQ(c, 20); EXPECT_EQ(d, 20); EXPECT_EQ(r.Pending(), 0);
}

TEST(FrameFenceRing, TimeoutIsCountedAndDropsTheFence) {
    FakeGl g; g.timeout = true; FrameFenceRing r = MakeRing(g, 2);
    for (int i = 0; i < 5; ++i) r.EndFrame();
    EXPECT_EQ(r.timeouts, 4);
    EXPECT_EQ(r.Pending(), 1); // no stale handle kept
}

TEST(FrameFenceRing, DepthIsClampedAndMissingCallsAreSafe) {
    FakeGl g; FrameFenceRing r = MakeRing(g, 0); // < 1 behaves as 1: wait on every frame's own fence
    EXPECT_EQ(r.EndFrame(), 1);
    EXPECT_EQ(r.Pending(), 0);
    FrameFenceRing none;
    EXPECT_EQ(none.EndFrame(), 0);
    FakeGl g3; FrameFenceRing r3 = MakeRing(g3, 3);
    r3.EndFrame(); r3.EndFrame();
    EXPECT_EQ(r3.Pending(), 2);
    EXPECT_EQ(r3.EndFrame(), 1);
    EXPECT_EQ(r3.Pending(), 2);
}

TEST(WaitLoopNothingShown, HeadlessPlatformCounts) {
    EXPECT_TRUE(WaitLoop_NothingShown(true, false, false));
    EXPECT_TRUE(WaitLoop_NothingShown(false, true, false));
    EXPECT_TRUE(WaitLoop_NothingShown(false, false, true));
    EXPECT_FALSE(WaitLoop_NothingShown(false, false, false));
}
#endif
