#ifndef STACK_SOIL_H
#define STACK_SOIL_H

// (#2516, board 13420) Soil depth: made by weathering, less under more cover (Heimsath et al. 1997); taken by wash (RUSLE, forest
// or thinner plant cover by the rain); and taken or laid by every change of the ground that is not uplift: cut, slides, creep,
// the river. Constants, sources and the check on real squares: notes/terrain/2026-12-27-soil-layer.md. A mean rain of 1000
// permille is taken as 1000 mm a year (a guess). Doubles only in here; before any game use they become tables.
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace stack {

struct Soil {
    static constexpr double kDepth = 430.0; // mm
    // years the 10 m pass stands for: its creep setting (1/1024 of the fall to a 10 m neighbour) against 0.005 m2 a year
    static double Years(int creep) { return creep / 1024.0 * 100.0 / 0.005; }
    // (board 13488) creep of covered ground `longer` percent of the pass's (the run stands for that much longer), of bare ground 10
    static int64_t Creep(int64_t creep, int32_t soil, int longer) { return creep * std::llround(longer * 10 - (longer * 10 - 100) * Rock(soil)) / 1000; }
    static double Rock(int32_t mm) { return std::exp(-mm / kDepth); } // 1: bare
    // soil in mm after `years`; change: of the ground without uplift, mm; rain: permille; grad: permille; area: m2 draining through a node `cell` m wide
    static int32_t Step(int32_t soil, int64_t change, int rain, int64_t grad, int64_t area, int cell, double years) {
        const double P = std::max(1, rain), slope = grad / 1000.0, sine = slope / std::sqrt(1 + slope * slope);
        const double make = 1.86 * 0.08 * P / 760.0 * Rock(soil) * years; // mm
        const double R = P < 850 ? 0.0483 * std::pow(P, 1.61) : 587.8 - 1.219 * P + 0.004105 * P * P;
        const double cover = std::clamp((P - 150) / 650.0, 0.0, 1.0);
        static const double at[6] = { 0.45, 0.20, 0.10, 0.042, 0.013, 0.0003 };
        const int k = std::min(4, (int)(cover * 5)); const double C = at[k] * std::pow(at[k + 1] / at[k], cover * 5 - k);
        const double sf = slope < 0.09 ? 10.8 * sine + 0.03 : 16.8 * sine - 0.5;
        const double beta = sine > 0 ? sine / 0.0896 / (3 * std::pow(sine, 0.8) + 0.56) : 0;
        const double length = std::min(120.0, std::max((double)cell, (double)area / cell));
        const double wash = R * 0.04 * std::pow(length / 22.1, beta / (1 + beta)) * sf * C * 0.1 / 1400 * 1000 * years; // mm
        return (int32_t)std::max<int64_t>(0, std::llround(soil + make - wash) + change);
    }
};

} // namespace stack

#endif // STACK_SOIL_H
