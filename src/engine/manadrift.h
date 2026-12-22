#ifndef MANADRIFT_H
#define MANADRIFT_H

#include <array>
#include <cmath>

// (#4843) A mana field's bands drift up through it (parts.fs, `translucent` 2). Its noise lattice repeats every 289 cells
// (h21), so each octave's scroll is wrapped at 289 cells on its own, from the unwrapped clock in double: no wrap of the
// clock itself is left to jump at, and the floats stay small. Per octave: {inner fbm, outer fbm} x fbm's three scales.
struct ManaDrift { std::array<float, 3> inner, outer; };

inline ManaDrift ManaDriftAt(double t) {
    // cells/s: 0.35 m/s times the fbm input scales 0.5 (inner) and 1.5 (outer), then parts.fs fbm()'s octave scales.
    constexpr double inner = 0.35 * 0.5, outer = 0.35 * 1.5, octave[3] = { 1.0, 2.13, 4.37 };
    ManaDrift d{};
    for (int k = 0; k < 3; ++k) {
        d.inner[k] = (float)std::fmod(t * inner * octave[k], 289.0);
        d.outer[k] = (float)std::fmod(t * outer * octave[k], 289.0);
    }
    return d;
}

#endif
