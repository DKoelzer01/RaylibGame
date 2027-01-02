// Combat animation easing (#3240): pure maths on a 0..1 progress, no GL; visual timing only (poses), never the sim.
#pragma once

namespace anim {

// ---- Easing on a 0..1 progress t (each clamps t to [0, 1] first) ----
float Smooth(float t);                                  // t*t*(3-2t): no velocity at either end
float EaseOutCubic(float t);                           // 1-(1-t)^3: fast start, slow settle
float EaseInBack(float t, float k = 1.70158f);         // anticipation: dips below 0 before it runs
float EaseOutBack(float t, float k = 1.70158f);        // overshoot past 1, then settles at 1
// ---- Time-based envelopes (t is seconds since the event; only clamped to >= 0) ----
float Damped(float t, float freq, float decay);        // a decaying sine: freq in Hz, decay in 1/s
float Pulse(float t, float rise, float fall);          // Smooth up over `rise` s, then exponential down with `fall` s

// Stateful damped spring: exact analytic step of the damped harmonic oscillator
// toward a constant target (not Euler), so it is stable and frame-rate independent.
struct Spring {
    float value = 0.0f, velocity = 0.0f;
    float omega; // natural frequency, rad/s
    float zeta;  // damping ratio: <1 underdamped (overshoots), 1 critical, >1 overdamped
    Spring(float omega = 10.0f, float zeta = 1.0f, float value = 0.0f);
    void reset(float v);                 // value = v, velocity = 0
    float step(float target, float dt);  // advance by dt seconds toward target, return value
};

} // namespace anim
