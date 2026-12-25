// Water (kind 0) for scenarios: S0 when s0world::Owns(body), else the old water. Body-local Vector3, amounts in m^3.
#pragma once
#include "fluid.h"
#include "s0world.h"
#include "s0spot.h"
#include <cmath>

namespace s0water {

inline float Pour(Planetoid& body, Vector3 local, float m3, uint64_t who = 1) {
    if (s0world::Owns(body)) {
        // S0 may accept less than asked; return what arrived. kNotS0 (-1) is not poured: propagate it as -1.0f.
        int64_t r = s0world::Pour(body, local, llround(m3 * 1e6), who);
        return r < 0 ? -1.0f : (float)r / 1e6f;
    }
    return Fluid::Pour(body, local, m3);
}

inline float Take(Planetoid& body, Vector3 local, float m3, float reachM = 1.5f, uint64_t who = 1) {
    if (s0world::Owns(body)) {
        int64_t r = s0world::Take(body, local, reachM, llround(m3 * 1e6), who);
        return r < 0 ? 0.0f : (float)r / 1e6f;
    }
    return Fluid::Take(body, local, m3, reachM);
}

inline bool Wet(const Planetoid& body, Vector3 local) {
    if (s0world::Owns(body)) {
        s0spot::Sample s;
        return s0world::Query(body, local, s) && s.underwater;
    }
    return Fluid::Wet(body, local);
}

inline float SurfaceAbove(const Planetoid& body, Vector3 local, float reach) {
    if (s0world::Owns(body)) {
        s0spot::Sample s;
        if (s0world::Query(body, local, s) && !std::isnan(s.surfM)) return s.surfM - s.heightM;
        return -1.0f;
    }
    return Fluid::SurfaceAbove(body, local, reach);
}

inline int SourceCount() {
    if (s0world::Only()) return -1; // -1 = unknown under S0: S0 has no public count.
    return Fluid::SourceCount();
}

} // namespace s0water
