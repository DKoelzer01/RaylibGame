// (#5854) What the S0 variants of the sandbox pump scenarios share: S0 owns no sandbox body, so they build their rig on flat
// dry land of a planet world, with "S0 only", and read the water from the window's columns.
#pragma once
#include "scenario.h"
#include "player.h"
#include "s0_water_helper.h"
#include "s0sites.h"
#include "s0terrain.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>

namespace s0rig {

// Ground well over the sea, no inland water within 200 m and level to 0.6 m round the rig, as near the start as there is.
inline bool FlatDry(ScenarioCtx& c, Vector3& out) {
    const PlanetField& f = *c.field;
    const Vector3 home = c.spawnDirLocal();
    const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
    for (float r = 100.0f; r < 6000.0f; r += 50.0f)
        for (int k = 0; k < 32; ++k) {
            const float a = 2.0f * PI * k / 32.0f;
            const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Scale(Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a))), r / f.radius)));
            if (f.radius + f.elevation(d) < f.seaLevelRadius() + 10.0f || f.inlandWaterNear(d, 200.0f)) continue;
            const s0terrain::Frame fr = s0terrain::FrameAt(d);
            float lo = 1e9f, hi = -1e9f;
            for (float x = -6.0f; x <= 6.0f; x += 1.0f)
                for (float y = -6.0f; y <= 6.0f; y += 1.0f) {
                    const float h = f.elevation(Vector3Normalize(Vector3Add(d, Vector3Scale(Vector3Add(Vector3Scale(fr.east, x), Vector3Scale(fr.north, y)), 1.0f / f.radius))));
                    lo = std::min(lo, h); hi = std::max(hi, h);
                }
            if (hi - lo > 0.6f) continue;
            out = d;
            return true;
        }
    return false;
}

inline void Stand(ScenarioCtx& c, Vector3 dir) {
    player.flyMode = true;
    player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(dir, c.field->radius + c.field->elevation(dir) + 3.0f)));
}

inline bool WindowOver(const Planetoid& body, Vector3 local) {
    const s0world::World* w = s0world::Active();
    return w && w->view().now && w->view().now->tick >= 40 && !s0world::NoWindow(body, local);
}

struct Water {
    int64_t pitUm = 0;     // the columns within 5 m of the pit's middle
    int64_t totalUm = 0;   // every site
    int64_t naturalUm = 0; // of it, what rivers, edges and evaporation made or unmade
    int64_t errorUm = 0, heldUm = 0;
    int unread = 0;        // columns of the pit's disc that are outside the region or unanswered: pitUm is not to be trusted
};

inline Water Measure(Vector3 pitDir) {
    s0world::Wait();
    const s0world::World& w = *s0world::Active();
    const s0sites::Site& site = *w.site();
    const s0sites::Ledger l = site.ledger();
    const s0world::View v = w.view();
    Water m;
    m.totalUm = site.totalUm();
    m.naturalUm = l.generated + l.sourced - l.sunk - l.leftEdges - l.evaporated;
    m.errorUm = site.massErrorUm();
    m.heldUm = w.heldUm();
    const float up = Vector3DotProduct(pitDir, v.anchor.up);
    const float x = Vector3DotProduct(pitDir, v.anchor.east) / up * v.anchor.radius + 0.5f * (float)v.regionNx;
    const float y = Vector3DotProduct(pitDir, v.anchor.north) / up * v.anchor.radius + 0.5f * (float)v.regionNy;
    constexpr float kR = 5.0f;
    for (int j = (int)(y - kR) - 1; j <= (int)(y + kR) + 1; ++j)
        for (int i = (int)(x - kR) - 1; i <= (int)(x + kR) + 1; ++i) {
            const float dx = (float)i + 0.5f - x, dy = (float)j + 0.5f - y;
            if (dx * dx + dy * dy > kR * kR) continue;
            const bool inside = i >= 0 && j >= 0 && i < v.regionNx && j < v.regionNy;
            const int64_t um = inside ? site.waterUm(i, j) : -1; // -1: never visited
            if (um < 0) ++m.unread;
            else m.pitUm += um;
        }
    return m;
}

// Every measure that a claim rests on goes through this.
inline bool AllRead(ScenarioCtx& c, const Water& w) {
    return c.check("every column of the pit answers", w.unread == 0, std::to_string(w.unread) + " unread");
}

} // namespace s0rig
