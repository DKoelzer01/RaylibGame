#pragma once

#include <algorithm>
#include <functional>
#include <utility>

// (#1020) Which of our own occlusion rays to cast this frame. A frame casts at least one, then stops at kMaxRays or once
// kSeconds have been spent in them. A ray is not interrupted, so one slow ray can overrun kSeconds. The waiting voices are
// taken in turn from those with no answer yet (a new sound) and those with an old one, the longest waiting first in each,
// so neither kind starves the other.
class AudioRayBudget {
public:
    static constexpr int kMaxRays = 8;
    static constexpr double kSeconds = 0.0005;
    // `since`: when the voice started (no answer yet), else when its last ray was cast.
    struct Request { int voice; bool first; double since; };

    explicit AudioRayBudget(std::function<double()> clock) : clock_(std::move(clock)) {} // seconds, monotonic

    void BeginFrame() { rays_ = 0; spent_ = 0.0; }
    bool CanCast() const { return rays_ == 0 || (rays_ < kMaxRays && spent_ < kSeconds); }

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
        Request* const mid = std::find_if(begin, end, [](const Request& r) { return !r.first; });
        Request* fresh = begin;
        Request* old = mid;
        while ((fresh != mid || old != end) && CanCast()) {
            const bool takeFresh = fresh != mid && (freshTurn_ || old == end);
            const int voice = (takeFresh ? fresh++ : old++)->voice;
            TryCast([&] { cast(voice); });
            freshTurn_ = !takeFresh;
        }
    }

private:
    std::function<double()> clock_;
    int rays_ = 0;
    double spent_ = 0.0;
    bool freshTurn_ = true; // carried over frames
};
