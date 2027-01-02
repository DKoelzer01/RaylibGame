#ifndef FRAMEPACER_H
#define FRAMEPACER_H

// (#1583) The frame cap, paced by the game after EndDrawing instead of inside raylib's EndDrawing: raylib's wait (Sleep for
// 95% of the time left, 1 ms timer resolution, then a 0.35 ms spin at 144 FPS) overshot by up to ~1 ms (capped frames ran
// long and uneven), and it sat inside the GPU timer's "swap+poll" segment, so profiles showed the cap's padding as GPU
// swap time. Here: a high-resolution waitable timer to 0.5 ms before the deadline, then a spin; main.cpp wraps it in its own
// profiler zone ("frame cap"). raylib's own cap is set to 0 (its frame time still counts this wait: it measures from the
// end of EndDrawing to the next BeginDrawing).

void FramePacer_SetTarget(int fps); // 0: uncapped (also sets raylib's SetTargetFPS(0))
int FramePacer_Target();
void FramePacer_Wait();             // once a frame, after EndDrawing: until this frame's deadline


// Headless fence (task 939): an EGL bench / scenario / CI run has no swap-interval throttle, so the CPU ran several frames
// ahead and then blocked inside glFlush (KickGpu), a bimodal frame histogram (~500 frames over 100 ms next to 455 at 4-8 ms).
// FrameFence_EndFrame() (once a frame, after EndDrawing) puts a GL fence after the frame and waits for the one before it,
// so at most 2 frames are in flight. Only the headless EGL build does anything; RAYLIBGAME_FRAME_FENCE=0 turns it off. The
// wait is bounded (1 s; a timeout is warned about once and the frame goes on).
void FrameFence_EndFrame();

// (#2720) Nothing is shown: a headless-platform build has no window system (off-screen EGL / null GL),
// or the run hides the window (gHeadless) or draws no picture (gNoRender). Waiting loops cap at 10 fps only then.
inline bool WaitLoop_NothingShown(bool headlessPlatform, bool headless, bool noRender) {
    return headlessPlatform || headless || noRender;
}

// The pure part: a ring of fence handles with injectable GL calls (unit-tested without a GL context).
struct FrameFenceRing {
    using Handle = unsigned long long;                 // 0 = no fence
    Handle (*create)(void*) = nullptr;                 // fence after the frame just submitted
    bool (*wait)(void*, Handle) = nullptr;             // true: signalled; false: timed out or failed
    void (*destroy)(void*, Handle) = nullptr;
    void* user = nullptr;
    int maxInFlight = 2;                               // frames the GPU may still hold when the next one starts
    int timeouts = 0;                                  // waits that gave up

    // Call after submitting a frame: fence it, then wait for the oldest frames until fewer than maxInFlight are left.
    // Returns the number of waits done. A timed-out fence is dropped, so the ring never holds a stale handle.
    int EndFrame();
    int Pending() const { return count; }
    void Clear();                                      // destroys the fences still held

private:
    static constexpr int kCap = 8;
    Handle ring[kCap] = {};
    int head = 0, count = 0;
};

#endif
