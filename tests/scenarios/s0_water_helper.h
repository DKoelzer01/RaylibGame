// Water (kind 0) for scenarios: S0 when s0world::Owns(body), else the old water. Body-local Vector3, amounts in m^3.
#pragma once
#include "worldtypes.h" // complete Planetoid (body.id in VolumeInBox)
#include "fluid.h"
#include "s0world.h"
#include "s0spot.h"
#include "waterfield.h"
#include "voxel.h" // PlanetField::sandbox
#include <raymath.h>
#include <cmath>
#include <cstdio>

namespace s0water {

inline bool WindowReady(const Planetoid& body) {
    return !s0world::Owns(body) || (s0world::Active() && s0world::Active()->view().now);
}

inline bool Answered(const Planetoid& body, Vector3 local) {
    if (!s0world::Owns(body)) return true;
    s0spot::Sample s;
    return s0world::Query(body, local, s);
}

// (#5854) S0 owns no sandbox body (PlanetMaker's rule), so a run that asks for S0 by env would silently pour and take in
// the old water there. Without the env a sandbox is old water, as in the game.
inline bool RefusedSandbox(const Planetoid& body) {
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!(EnvFlag("RAYLIBGAME_WATER_S0_ONLY") || EnvFlag("RAYLIBGAME_WATER_S0")) || !pf || !pf->sandbox) return false;
    std::printf("s0 water helper: S0 doesn't own this body\n");
    return true;
}

inline float Pour(Planetoid& body, Vector3 local, float m3, uint64_t who = 1) {
    // -1: refused/unanswered; 0: answered, no movement; >0: moved (m^3).
    if (RefusedSandbox(body)) return -1.0f;
    if (s0world::Owns(body)) {
        // S0 may accept less than asked; return what arrived. kNotS0 (-1) is not poured: propagate it as -1.0f.
        int64_t r = s0world::Pour(body, local, llround(m3 * 1e6), who);
        return r < 0 ? -1.0f : (float)r / 1e6f;
    }
    return Fluid::Pour(body, local, m3);
}

inline float Take(Planetoid& body, Vector3 local, float m3, float reachM = 1.5f, uint64_t who = 1) {
    // -1: refused/unanswered; 0: answered, no movement (Take deferred); >0: moved (m^3).
    if (RefusedSandbox(body)) return -1.0f;
    if (s0world::Owns(body)) {
        // Deferred: World::Take returns only what is already held (often 0 on the first call) and queues the rest,
        // so 0 is not "nothing there" - call again after the sim runs. kNotS0 (-1) is a refusal, distinct from 0.
        int64_t r = s0world::Take(body, local, reachM, llround(m3 * 1e6), who);
        return r < 0 ? -1.0f : (float)r / 1e6f;
    }
    return Fluid::Take(body, local, m3, reachM);
}

enum class WetAnswer { Unanswered, Dry, Wet };

inline WetAnswer WetState(const Planetoid& body, Vector3 local) {
    if (s0world::Owns(body)) {
        s0spot::Sample s;
        if (!s0world::Query(body, local, s)) return WetAnswer::Unanswered;
        return s.underwater ? WetAnswer::Wet : WetAnswer::Dry;
    }
    return Fluid::Wet(body, local) ? WetAnswer::Wet : WetAnswer::Dry;
}

inline bool Wet(const Planetoid& body, Vector3 local) {
    return WetState(body, local) == WetAnswer::Wet;
}

inline float SurfaceAbove(const Planetoid& body, Vector3 local, float reach) {
    if (s0world::Owns(body)) {
        s0spot::Sample s;
        if (s0world::Query(body, local, s) && !std::isnan(s.surfM)) {
            const float d = s.surfM - s.heightM;
            if (d >= 0.0f && d <= reach) return d; // Fluid::SurfaceAbove contract: < 0 means none within reach
        }
        return -1.0f;
    }
    return Fluid::SurfaceAbove(body, local, reach);
}

inline int SourceCount() {
    if (s0world::Only() && s0world::Active()) return s0world::SourceCount(); // a window: a planet S0 owns
    return Fluid::SourceCount();
}

inline float VolumeInBox(const Planetoid& body, Vector3 centre, Vector3 down, Vector3 side, Vector3 up, float halfDown, float halfSide, float halfUp) {
    if (s0world::Owns(body)) {
        // Query fails more than 0.5 m below the bed, so sample at the box top (at or above the bed) and clip the
        // column's water to the box: top is heightM, bottom is heightM - 2*halfUp.
        float total = 0.0f;
        int answered = 0;
        for (float u = -halfDown; u <= halfDown; u += 0.25f)
            for (float v = -halfSide; v <= halfSide; v += 0.25f) {
                Vector3 p = Vector3Add(Vector3Add(centre, Vector3Scale(down, u)), Vector3Scale(side, v));
                p = Vector3Add(p, Vector3Scale(up, halfUp));
                s0spot::Sample s;
                if (!s0world::Query(body, p, s)) continue;
                if (s.heightM < s.bedM - 0.5f) continue; // 0.5 m bed slack: below it is unanswered, as World::Query refuses
                answered++; // an answered dry column (NaN surfM) is dry, not unanswered
                if (std::isnan(s.surfM)) continue;
                float overlap = std::min(s.surfM, s.heightM) - std::max(s.bedM, s.heightM - 2.0f * halfUp);
                if (overlap > 0.0f) total += overlap * 0.25f * 0.25f; // 0.25 m grid cell footprint
            }
        if (answered == 0) return -1.0f; // unanswered: never report 0 as dry
        return total;
    }
    const auto snap = WaterField::Current();
    if (!snap) return 0.0f;
    float total = 0.0f;
    for (float u = -halfDown; u <= halfDown; u += 0.25f)
        for (float v = -halfSide; v <= halfSide; v += 0.25f)
            for (float w = -halfUp; w <= halfUp; w += 0.25f) {
                Vector3 p = Vector3Add(Vector3Add(centre, Vector3Scale(down, u)), Vector3Scale(side, v));
                p = Vector3Add(p, Vector3Scale(up, w));
                total += WaterField::CellFill(*snap, body.id, p, 0) / 255.0f * WaterField::CellVolume();
            }
    return total;
}

enum class RestAnswer { Unanswered, NotAtRest, AtRest };

inline RestAnswer AtRestState(const Planetoid& body, Vector3 local, float range) {
    if (s0world::Owns(body)) {
        Vector3 up = Vector3Normalize(local);
        Vector3 e = Vector3Normalize(Vector3CrossProduct(up, std::fabs(up.y) < 0.9f ? Vector3{0, 1, 0} : Vector3{1, 0, 0}));
        Vector3 n = Vector3CrossProduct(up, e);
        bool answered = false;
        for (float dx = -range; dx <= range; dx += 0.5f)
            for (float dy = -range; dy <= range; dy += 0.5f) {
                Vector3 p = Vector3Add(local, Vector3Add(Vector3Scale(e, dx), Vector3Scale(n, dy)));
                p = Vector3Scale(Vector3Normalize(p), Vector3Length(local));
                s0spot::Sample s;
                if (!s0world::Query(body, p, s)) continue;
                answered = true;
                if (std::isnan(s.surfM) || s.surfM - s.bedM < 0.0625f) continue;
                // Query reports velocity only underwater; sample mid-depth so flowing water is not read as at rest.
                Vector3 inner = Vector3Subtract(p, Vector3Scale(up, (s.surfM - s.bedM) * 0.5f));
                s0spot::Sample innerSample;
                if (s0world::Query(body, inner, innerSample) && innerSample.underwater && Vector3Length(innerSample.velocity) < 0.01f) return RestAnswer::AtRest;
            }
        return answered ? RestAnswer::NotAtRest : RestAnswer::Unanswered;
    }
    return Fluid::StandingWaterNear(body, local, range) ? RestAnswer::AtRest : RestAnswer::NotAtRest;
}

inline bool AtRest(const Planetoid& body, Vector3 local, float range) {
    return AtRestState(body, local, range) == RestAnswer::AtRest;
}

} // namespace s0water
