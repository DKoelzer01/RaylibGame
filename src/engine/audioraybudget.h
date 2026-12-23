#pragma once

#include <algorithm>
#include <functional>
#include <utility>

// (#1020) Which of our own occlusion rays to cast this frame. A frame casts at least one, then stops at kMaxRays or once
// kSeconds have been spent in them (no time limit with SetTimed(false): scenarios, which must not depend on the clock). A
// ray is not interrupted, so one slow ray can overrun kSeconds. Voices with no answer yet (a new sound) go before any
// refresh of an old answer, the longest waiting first in each kind. New sounds that fill every frame hold refreshes off, up to
// a floor the mixer adds: an overdue refresh is cast as a frame starts (audio.cpp).
class AudioRayBudget {
public:
    static constexpr int kMaxRays = 8;
    static constexpr double kSeconds = 0.0005;
    // `since`: when the voice started (no answer yet), else when its last ray was cast.
    struct Request { int voice; bool first; double since; };

    explicit AudioRayBudget(std::function<double()> clock) : clock_(std::move(clock)) {} // seconds, monotonic

    void SetTimed(bool on) { timed_ = on; }
    void BeginFrame() { rays_ = 0; spent_ = 0.0; }
    bool CanCast() const { return rays_ == 0 || (rays_ < kMaxRays && (!timed_ || spent_ < kSeconds)); }

    // Calls cast() if this frame has room, and counts its time.
    template <class Cast> bool TryCast(Cast&& cast) {
        if (!CanCast()) return false;
        const double t0 = clock_();
        cast();
        spent_ += clock_() - t0;
        ++rays_;
        return true;
    }

    // Casts for as many of the requests as the frame has room for: cast(voice). The rest ask again next frame.
    template <class Cast> void Run(Request* begin, Request* end, Cast&& cast) {
        std::sort(begin, end, [](const Request& a, const Request& b) {
            if (a.first != b.first) return a.first;
            if (a.since != b.since) return a.since < b.since;
            return a.voice < b.voice;
        });
        for (Request* r = begin; r != end; ++r)
            if (!TryCast([&] { cast(r->voice); })) break;
    }

private:
    std::function<double()> clock_;
    int rays_ = 0;
    double spent_ = 0.0;
    bool timed_ = true;
};
