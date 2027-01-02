#ifndef AUDIOHRTF_H
#define AUDIOHRTF_H

// HRTF voice selection (#1020): only the nearest kLimit positional voices get spatialisation; the rest stay
// plain stereo. Header-only and allocation-free so it can run every frame over AudioMixer::kVoices voices.

#include <algorithm>
#include <cmath>

class HrtfPick {
public:
    static constexpr int kLimit = 12;
    static constexpr int kMaxVoices = 32;      // AudioMixer::kVoices
    static constexpr float kHysteresisM = 1.0f; // metres a challenger must beat the farthest incumbent by
    static constexpr float kFadePerSecond = 4.0f;

    void Update(const float* dist, const bool* want, int n, float dt) {
        if (n < 0) n = 0;
        if (n > kMaxVoices) n = kMaxVoices;
        // Voices beyond n (and voices that stop being wanted) drop out at once, weight included: a reused
        // voice slot must not inherit the previous occupant's fade.
        for (int v = 0; v < kMaxVoices; ++v) {
            if (v >= n || !want[v]) { m_selected[v] = false; m_weight[v] = 0.0f; }
        }
        // Keep incumbents that are still wanted, then fill free slots with the nearest wanted voices.
        int selected = 0;
        for (int v = 0; v < n; ++v) if (m_selected[v] && want[v]) ++selected;
        if (selected < kLimit) {
            int order[kMaxVoices];
            int count = 0;
            for (int v = 0; v < n; ++v) if (want[v] && !m_selected[v]) order[count++] = v;
            std::sort(order, order + count, [&](int a, int b) {
                return dist[a] != dist[b] ? dist[a] < dist[b] : a < b; // nearest first, ties: lower voice id
            });
            for (int i = 0; i < count && selected < kLimit; ++i) { m_selected[order[i]] = true; ++selected; }
        } else if (selected == kLimit) {
            // Full: a challenger takes the farthest incumbent's slot only when clearly nearer (hysteresis),
            // so voices near the boundary do not flap between HRTF and stereo.
            for (;;) {
                int farthest = -1;
                for (int v = 0; v < n; ++v) if (m_selected[v]) {
                    if (farthest < 0 || dist[v] > dist[farthest] || (dist[v] == dist[farthest] && v > farthest)) farthest = v;
                }
                if (farthest < 0) break;
                int best = -1;
                for (int v = 0; v < n; ++v) if (want[v] && !m_selected[v]) {
                    if (best < 0 || dist[v] < dist[best] || (dist[v] == dist[best] && v < best)) best = v;
                }
                if (best < 0 || !(dist[best] < dist[farthest] - kHysteresisM)) break;
                m_selected[farthest] = false;
                m_selected[best] = true;
            }
        }
        const float step = kFadePerSecond * dt; // max weight change this Update
        for (int v = 0; v < n; ++v) {
            if (!want[v]) continue; // already reset above
            const float target = m_selected[v] ? 1.0f : 0.0f;
            if (target > 0.0f && !m_wasWanted[v]) m_weight[v] = target; // new sound: no fade-in, free slots included
            else if (m_weight[v] < target) m_weight[v] = std::min(target, m_weight[v] + step);
            else if (m_weight[v] > target) m_weight[v] = std::max(target, m_weight[v] - step);
            m_weight[v] = std::min(1.0f, std::max(0.0f, m_weight[v]));
        }
        for (int v = 0; v < kMaxVoices; ++v) m_wasWanted[v] = v < n && want[v];
    }

    bool selected(int v) const { return v >= 0 && v < kMaxVoices && m_selected[v]; }
    float weight(int v) const { return v >= 0 && v < kMaxVoices ? m_weight[v] : 0.0f; }
    // A brand-new voice (audio.cpp PlayOneShot, right after StartVoice reset the pick): take HRTF at once when a
    // slot is free, so its first ApplyVoice does not play panned and then snap. Full: 0; the next Update fades it in.
    float startWeight(int v) {
        if (v < 0 || v >= kMaxVoices || m_selected[v]) return weight(v);
        int selected = 0;
        for (int i = 0; i < kMaxVoices; ++i) if (m_selected[i]) ++selected;
        if (selected >= kLimit) return 0.0f;
        m_selected[v] = true;
        m_weight[v] = 1.0f;
        m_wasWanted[v] = true;
        return 1.0f;
    }
    // A reused voice slot: drop the previous sound's pick and weight (audio.cpp StartVoice/BeginRingVoice).
    void reset(int v) { if (v >= 0 && v < kMaxVoices) { m_selected[v] = false; m_weight[v] = 0.0f; m_wasWanted[v] = false; } }

private:
    bool m_selected[kMaxVoices] = {};
    float m_weight[kMaxVoices] = {};
    bool m_wasWanted[kMaxVoices] = {}; // wanted at the previous Update (a new sound vs a crossing)
};

// Constant-power stereo pan: pan 1 = left, 0 = right, 0.5 = centre.
inline void HrtfPanGains(float pan, float& l, float& r) {
    if (pan >= 1.0f) { l = 1.0f; r = 0.0f; return; } // endpoints exact: cosf(pi/2) is a rounding epsilon
    if (pan <= 0.0f) { l = 0.0f; r = 1.0f; return; }
    const float a = (1.0f - pan) * 3.14159265f / 2.0f;
    l = cosf(a);
    r = sinf(a);
}
// The fx-path panner: same curve scaled by sqrt(2) so centre (pan 0.5) is unity per channel, matching the
// non-positional unity copy and the HRTF path at w=1 (where this term is crossfaded out anyway).
inline void HrtfPanGainsUnity(float pan, float& l, float& r) {
    HrtfPanGains(pan, l, r);
    l *= 1.41421356f;
    r *= 1.41421356f;
}

#endif
