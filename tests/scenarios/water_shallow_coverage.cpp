// water/shallow-coverage (#4186, decisions.md 2026-12-13): the counted gate every water-look PR must pass. In the sandbox, a
// floating 5 x 5 m pad of stone-brick cubes (plot cells, 0.5 m) 1 m over the ground; water poured onto its middle
// (0.5 m^3/s for 3 s) spreads as a thin film over it. On staging today this FAILS two ways: the film is lifted ~5 cm over its
// ground share (WaterField::kFilmLift, waterfield.cpp:21), and the 2 cm skin cull (kSkin, voxel.cpp:4311) deletes the thin
// triangles where the sheet meets the pad, so the drawn mesh neither covers every wet cell nor keeps a shore. It PASSES once
// the cull is dropped and films are draped at true thickness. The scenario sets RAYLIBGAME_WATER_FILM_DRAPE=1 in s.env
// (#4186 step B): the counted gates run with the drape on, films at true thickness - no kFilmLift, no FilmMinFill cut.
// Counted over the settled mesh (measured numbers beside the
// limits): every wet cell (fill >= 5/255, kFilmMin) is covered by a drawn triangle (misses = 0); no water triangle over the
// pad is tilted over 45 degrees from up (steep < 3%: the sheet's tapering rim is the sloped shore); the p98 film-band vertex
// (fill between kFilmMin and 2 cm) stands < 4 cm over the pad's top; over 100 triangles reach the pad.
#include "scenario.h"
#include "fluid.h"
#include "waterfield.h"
#include "plots.h"
#include "player.h"
#include "buildtool.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <memory>
#include <vector>

namespace {
constexpr int kPad = 10; // cells across (5 m)
struct State {
    Plot* plot = nullptr;
    Int3 base{};
    double nextPour = 0.0, nextCheck = 1.0;
    float poured = 0.0f;
    std::vector<Vector3> lastBatch; // the probe accumulates across remeshes; the last non-empty batch is the latest mesh
    Vector3 at(float x, float y, float z) const { return plot->toBody({ x, y, z }); } // plot metres -> body-local
    float floorTop() const { return (base.y + 1) * kCellSize; }
} S;
void PadCamera(ScenarioCtx& c) { // over a corner of the pad, looking at its middle
    const float mid = (S.base.x + kPad * 0.5f) * kCellSize, midz = (S.base.z + kPad * 0.5f) * kCellSize;
    c.world.camera.position = c.body->toWorld(S.at(mid - 3.5f, S.floorTop() + 2.5f, midz - 3.5f));
    c.world.camera.target = c.body->toWorld(S.at(mid, S.floorTop(), midz));
    c.world.camera.up = c.body->dirToWorld(Vector3Normalize(Vector3Subtract(S.at(0, 1, 0), S.at(0, 0, 0))));
}
// The XZ projection of a triangle contains (x, z): the three edge cross products all >= 0 or all <= 0.
bool CoversXZ(const Vector3& a, const Vector3& b, const Vector3& d, float x, float z) {
    const float c1 = (x - a.x) * (b.z - a.z) - (z - a.z) * (b.x - a.x);
    const float c2 = (x - b.x) * (d.z - b.z) - (z - b.z) * (d.x - b.x);
    const float c3 = (x - d.x) * (a.z - d.z) - (z - d.z) * (a.x - d.x);
    return (c1 >= 0 && c2 >= 0 && c3 >= 0) || (c1 <= 0 && c2 <= 0 && c3 <= 0);
}
// The same pour and settle, then a probe of where the drawn film actually stands: for every film-band vertex the site cell
// under it, its ground share, its fill, the kFilmLift the legacy drawing would add (0 with the drape on) and the height that
// reconstructs. drapeOff: report the lifted column the legacy drawing would put there instead of the draped one.
void AddProbeSteps(ScenarioDef& s, bool drapeOff) {
    s.step("build the pad", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle() || !Fluid::Asleep()) return false;
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        S.plot = c.body->plots->plotFor(feet, 0.0f, true);
        S.base = S.plot->cellAt(S.plot->toPlot(feet));
        S.base.x += 4; S.base.y += 2; S.base.z -= kPad / 2; // ahead of the player, 1 m up (clear of the ground)
        const uint8_t mat = (uint8_t)std::max(0, BuildMaterialForItem("stone_brick"));
        int placed = 0;
        // No walls, no steps: a vertical face makes steep triangles that blow the 3% budget; the sheet's tapering rim is the
        // sloped shore and the thin-film band.
        for (int x = 0; x < kPad; ++x)
            for (int z = 0; z < kPad; ++z) placed += S.plot->place(Part{ PartType::Cube, { S.base.x + x, S.base.y, S.base.z + z }, 0, mat }) >= 0;
        c.eq("pad cubes placed", placed, kPad * kPad);
        // The probe: a box (body-local) around the pad, 1 m each way in x/z, from 0.5 m under its top to 1.5 m over it.
        const Vector3 lo = S.at(S.base.x * kCellSize - 1.0f, S.floorTop() - 0.5f, S.base.z * kCellSize - 1.0f);
        const Vector3 hi = S.at((S.base.x + kPad) * kCellSize + 1.0f, S.floorTop() + 1.5f, (S.base.z + kPad) * kCellSize + 1.0f);
        WaterTriangleProbe_Set(c.body->id, Vector3Min(lo, hi), Vector3Max(lo, hi));
        gScenarioCamera = true;
        PadCamera(c);
        return true;
    });
    s.step("pour and settle (12 s)", 40.0, [](ScenarioCtx& c) {
        PadCamera(c);
        const Vector3 pourPos = S.at((S.base.x + 5) * kCellSize, S.floorTop() + 0.3f, (S.base.z + 5) * kCellSize);
        if (c.t >= S.nextPour && c.t < 3.0) { S.nextPour = c.t + 0.1; S.poured += Fluid::Pour(*c.body, pourPos, 0.05f); }
        if (c.t >= 1.0 && c.t >= S.nextCheck) {
            S.nextCheck = c.t + 0.5;
            std::vector<Vector3> tmp;
            WaterTriangleProbe_Take(tmp);
            if (!tmp.empty()) S.lastBatch = tmp; // the probe accumulates across remeshes; the last non-empty batch is the latest mesh
        }
        return c.t >= 12.0;
    });
    s.step("measure and report", 5.0, [drapeOff](ScenarioCtx& c) {
        gScenarioCamera = false;
        std::vector<Vector3> tmp;
        WaterTriangleProbe_Take(tmp);
        if (!tmp.empty()) S.lastBatch = tmp; // the final mesh, if it came in after the last 0.5 s take
        const WaterField::SnapshotPtr snap = WaterField::Current();
        const float cellM = WaterField::CellSize();
        const int filmLo = WaterField::FilmMinFill();
        const int filmHi = (int)(0.02f / cellM * 255.0f); // 2 cm in fill units
        // (a) COVERAGE: a 20 x 20 grid over the pad; every wet cell (fill >= kFilmMin, at or over it a ground cell is a drawn
        // film) must lie under some drawn triangle's XZ projection.
        int wet = 0, misses = 0, noted = 0;
        for (int i = 0; i < 20; ++i)
            for (int k = 0; k < 20; ++k) {
                const float x = S.base.x * kCellSize + 0.25f * (i + 0.5f), z = S.base.z * kCellSize + 0.25f * (k + 0.5f);
                const int fill = WaterField::CellFill(*snap, c.body->id, S.at(x, S.floorTop() + 0.125f, z), 0);
                if (fill < 5) continue;
                ++wet;
                bool covered = false;
                for (size_t t = 0; t + 2 < S.lastBatch.size() && !covered; t += 3) {
                    const Vector3 a = S.plot->toPlot(S.lastBatch[t]), b = S.plot->toPlot(S.lastBatch[t + 1]), d = S.plot->toPlot(S.lastBatch[t + 2]);
                    covered = CoversXZ(a, b, d, x, z);
                }
                if (!covered) {
                    ++misses;
                    if (noted++ < 20) c.note(TextFormat("missed wet cell at %.2f, %.2f m: fill %d/255, bed %.3f m, clearance %.4f m",
                                                        x, z, fill, S.floorTop(), fill / 255.0f * cellM));
                }
            }
        // (b) SHORE: the triangles over the pad (inside its footprint, at or over its top minus 5 cm: drops water falling off
        // the pad edges); the steep ones are the >45-degree-from-up shore the budget forbids.
        int kept = 0, steep = 0;
        std::vector<float> band;
        std::vector<Vector3> bandP; // the band vertices themselves, for the cell-by-cell reconstruction below
        for (size_t t = 0; t + 2 < S.lastBatch.size(); t += 3) {
            const Vector3 a = S.plot->toPlot(S.lastBatch[t]), b = S.plot->toPlot(S.lastBatch[t + 1]), d = S.plot->toPlot(S.lastBatch[t + 2]);
            const Vector3 cen = Vector3Scale(Vector3Add(Vector3Add(a, b), d), 1.0f / 3.0f);
            if (cen.x < S.base.x * kCellSize || cen.x > (S.base.x + kPad) * kCellSize) continue;
            if (cen.z < S.base.z * kCellSize || cen.z > (S.base.z + kPad) * kCellSize) continue;
            if (cen.y < S.floorTop() - 0.05f) continue;
            ++kept;
            const Vector3 n = Vector3CrossProduct(Vector3Subtract(b, a), Vector3Subtract(d, a));
            if (fabsf(n.y) < 0.70710678f * Vector3Length(n)) ++steep; // over 45 degrees from up
            for (int v = 0; v < 3; ++v) {
                const Vector3 p = v == 0 ? a : v == 1 ? b : d;
                const int fill = WaterField::CellFill(*snap, c.body->id, S.at(p.x, S.floorTop() + 0.125f, p.z), 0);
                if (fill >= filmLo && fill <= filmHi) { band.push_back((p.y - S.floorTop()) * 100.0f); bandP.push_back(p); } // cm over the pad's top
            }
        }
        const float steepPct = kept > 0 ? 100.0f * (float)steep / (float)kept : 0.0f;
        const int lift = std::min(128, (int)lroundf(13.0f / cellM)); // kFilmLift, waterfield.cpp:21
        std::vector<float> T[6]; // ck, sh, f, lift, recon, resid (cm over the pad top)
        int nocell = 0;
        for (const Vector3& p : bandP) {
            const Vector3 pl = S.at(p.x, S.floorTop() + 0.125f, p.z);
            const int fill = WaterField::CellFill(*snap, c.body->id, pl, 0);
            bool found = false;
            for (const auto& st : snap->sites) { // Site: waterfield.h:62 (body, origin/e/n/u, frame, cell as declared there)
                if (st.body != c.body->id) continue;
                float fx, fy, fz; st.frame(pl, fx, fy, fz);
                const int ci = (int)floorf(fx), cj = (int)floorf(fy), ck = (int)floorf(fz);
                uint8_t f2 = 0, fl = 0, shut = 0;
                if (!st.cell(ci, cj, ck, f2, fl, shut)) continue;
                found = true;
                const Vector3 o = Vector3Add(st.origin, Vector3Add(Vector3Scale(st.e, ci * cellM), Vector3Add(Vector3Scale(st.n, cj * cellM), Vector3Scale(st.u, ck * cellM))));
                const float ckT = (S.plot->toPlot(o).y - S.floorTop()) * 100.0f;
                const int liftU = drapeOff ? std::max(0, lift - fill) : 0;
                const float m = cellM / 255.0f * 100.0f; // cm per fill unit
                const float rec = ckT + (shut + fill + liftU) * m;
                T[0].push_back(ckT); T[1].push_back(shut * m); T[2].push_back(fill * m); T[3].push_back(liftU * m); T[4].push_back(rec); T[5].push_back((p.y - S.floorTop()) * 100.0f - rec);
                break;
            }
            if (!found) ++nocell;
        }
        for (auto& v : T) std::sort(v.begin(), v.end());
        std::sort(band.begin(), band.end());
        auto q = [](const std::vector<float>& v, float f) { return v.empty() ? 0.0f : v[(int)ceil(f * (int)v.size()) - 1]; };
        std::string msg = TextFormat("PROBE drape=%d: %d tris (%d steep, %.2f%%); %d band verts; p98 %.2f cm; nocell %d", drapeOff ? 0 : 1, kept, steep, steepPct, (int)band.size(), q(band, 0.98f), nocell);
        const char* nm[6] = { "ck", "sh", "f", "lift", "recon", "resid" };
        msg += " | p50/p98/max cm";
        for (int i = 0; i < 6; ++i) msg += TextFormat(" %s %.2f/%.2f/%.2f", nm[i], q(T[i], 0.5f), q(T[i], 0.98f), T[i].empty() ? 0.0f : T[i].back());
        c.note(msg.c_str());
        c.gt("probe ran", 1, 0); // always true: the probe prints numbers, it does not gate
        return true;
    });
}
}

SCENARIO("water/shallow-coverage") {
    s.tags = { "fluid", "water", "build" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" }, { "RAYLIBGAME_WATER_FILM_DRAPE", "1" } };
    s.timeout = 120.0;
    s.step("build the pad", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle() || !Fluid::Asleep()) return false;
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        S.plot = c.body->plots->plotFor(feet, 0.0f, true);
        S.base = S.plot->cellAt(S.plot->toPlot(feet));
        S.base.x += 4; S.base.y += 2; S.base.z -= kPad / 2; // ahead of the player, 1 m up (clear of the ground)
        const uint8_t mat = (uint8_t)std::max(0, BuildMaterialForItem("stone_brick"));
        int placed = 0;
        // No walls, no steps: a vertical face makes steep triangles that blow the 3% budget; the sheet's tapering rim is the
        // sloped shore and the thin-film band.
        for (int x = 0; x < kPad; ++x)
            for (int z = 0; z < kPad; ++z) placed += S.plot->place(Part{ PartType::Cube, { S.base.x + x, S.base.y, S.base.z + z }, 0, mat }) >= 0;
        c.eq("pad cubes placed", placed, kPad * kPad);
        // The probe: a box (body-local) around the pad, 1 m each way in x/z, from 0.5 m under its top to 1.5 m over it.
        const Vector3 lo = S.at(S.base.x * kCellSize - 1.0f, S.floorTop() - 0.5f, S.base.z * kCellSize - 1.0f);
        const Vector3 hi = S.at((S.base.x + kPad) * kCellSize + 1.0f, S.floorTop() + 1.5f, (S.base.z + kPad) * kCellSize + 1.0f);
        WaterTriangleProbe_Set(c.body->id, Vector3Min(lo, hi), Vector3Max(lo, hi));
        gScenarioCamera = true;
        PadCamera(c);
        return true;
    });
    s.step("pour and settle (12 s)", 40.0, [](ScenarioCtx& c) {
        PadCamera(c);
        const Vector3 pourPos = S.at((S.base.x + 5) * kCellSize, S.floorTop() + 0.3f, (S.base.z + 5) * kCellSize);
        if (c.t >= S.nextPour && c.t < 3.0) { S.nextPour = c.t + 0.1; S.poured += Fluid::Pour(*c.body, pourPos, 0.05f); }
        if (c.t >= 1.0 && c.t >= S.nextCheck) {
            S.nextCheck = c.t + 0.5;
            std::vector<Vector3> tmp;
            WaterTriangleProbe_Take(tmp);
            if (!tmp.empty()) S.lastBatch = tmp; // the probe accumulates across remeshes; the last non-empty batch is the latest mesh
        }
        return c.t >= 12.0;
    });
    s.step("measure and report", 5.0, [](ScenarioCtx& c) {
        gScenarioCamera = false;
        std::vector<Vector3> tmp;
        WaterTriangleProbe_Take(tmp);
        if (!tmp.empty()) S.lastBatch = tmp; // the final mesh, if it came in after the last 0.5 s take
        const WaterField::SnapshotPtr snap = WaterField::Current();
        const float cellM = WaterField::CellSize();
        const int filmLo = WaterField::FilmMinFill();
        const int filmHi = (int)(0.02f / cellM * 255.0f); // 2 cm in fill units
        // (a) COVERAGE: a 20 x 20 grid over the pad; every wet cell (fill >= kFilmMin, at or over it a ground cell is a drawn
        // film) must lie under some drawn triangle's XZ projection.
        int wet = 0, misses = 0, noted = 0;
        for (int i = 0; i < 20; ++i)
            for (int k = 0; k < 20; ++k) {
                const float x = S.base.x * kCellSize + 0.25f * (i + 0.5f), z = S.base.z * kCellSize + 0.25f * (k + 0.5f);
                const int fill = WaterField::CellFill(*snap, c.body->id, S.at(x, S.floorTop() + 0.125f, z), 0);
                if (fill < 5) continue;
                ++wet;
                bool covered = false;
                for (size_t t = 0; t + 2 < S.lastBatch.size() && !covered; t += 3) {
                    const Vector3 a = S.plot->toPlot(S.lastBatch[t]), b = S.plot->toPlot(S.lastBatch[t + 1]), d = S.plot->toPlot(S.lastBatch[t + 2]);
                    covered = CoversXZ(a, b, d, x, z);
                }
                if (!covered) {
                    ++misses;
                    if (noted++ < 20) c.note(TextFormat("missed wet cell at %.2f, %.2f m: fill %d/255, bed %.3f m, clearance %.4f m",
                                                        x, z, fill, S.floorTop(), fill / 255.0f * cellM));
                }
            }
        // (b) SHORE: the triangles over the pad (inside its footprint, at or over its top minus 5 cm: drops water falling off
        // the pad edges); the steep ones are the >45-degree-from-up shore the budget forbids.
        int kept = 0, steep = 0;
        std::vector<float> band;
        for (size_t t = 0; t + 2 < S.lastBatch.size(); t += 3) {
            const Vector3 a = S.plot->toPlot(S.lastBatch[t]), b = S.plot->toPlot(S.lastBatch[t + 1]), d = S.plot->toPlot(S.lastBatch[t + 2]);
            const Vector3 cen = Vector3Scale(Vector3Add(Vector3Add(a, b), d), 1.0f / 3.0f);
            if (cen.x < S.base.x * kCellSize || cen.x > (S.base.x + kPad) * kCellSize) continue;
            if (cen.z < S.base.z * kCellSize || cen.z > (S.base.z + kPad) * kCellSize) continue;
            if (cen.y < S.floorTop() - 0.05f) continue;
            ++kept;
            const Vector3 n = Vector3CrossProduct(Vector3Subtract(b, a), Vector3Subtract(d, a));
            if (fabsf(n.y) < 0.70710678f * Vector3Length(n)) ++steep; // over 45 degrees from up
            for (int v = 0; v < 3; ++v) {
                const Vector3 p = v == 0 ? a : v == 1 ? b : d;
                const int fill = WaterField::CellFill(*snap, c.body->id, S.at(p.x, S.floorTop() + 0.125f, p.z), 0);
                if (fill >= filmLo && fill <= filmHi) band.push_back((p.y - S.floorTop()) * 100.0f); // cm over the pad's top
            }
        }
        const float steepPct = kept > 0 ? 100.0f * (float)steep / (float)kept : 0.0f;
        float p98 = 0.0f;
        const int cnt = (int)band.size();
        if (cnt > 0) {
            std::sort(band.begin(), band.end());
            p98 = band[(int)ceil(0.98f * cnt) - 1];
        }
        const int filmVerts = cnt;
        c.note(TextFormat("%.1f m^3 poured; %d triangles over the pad (%d steep, %.2f%%); %d wet cells (fill >= 5), %d missed; "
                          "%d film-band vertices, p98 %.2f cm over the top",
                          S.poured, kept, steep, steepPct, wet, misses, filmVerts, p98));
        c.metric("water triangles over the pad", kept, "triangles");
        c.metric("steep water triangles", steepPct, "%");
        c.metric("film-band p98 height over the drawn terrain", p98, "cm");
        c.metric("wet cells (fill >= 5)", wet, "cells");
        c.metric("missed wet cells", misses, "cells");
        c.metric("poured", S.poured, "m^3");
        c.gt("water triangles over the pad", kept, 100);
        c.eq("wet cells (fill >= 5) the water mesh does not cover", misses, 0);
        c.lt("water triangles tilted more than 45 degrees from up (%)", steepPct, 3.0);
        c.gt("film-band vertices drawn over the pad", filmVerts, 0);
        if (filmVerts > 0) c.lt("p98 film-band vertex height over the drawn terrain (cm)", p98, 4.0);
        return true;
    });
}

// The same pour, with the counted gates stripped: the probe notes where the drawn film stands over the pad cell by cell.
SCENARIO("water/shallow-coverage-probe") {
    s.tags = { "fluid", "water", "build" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" }, { "RAYLIBGAME_WATER_FILM_DRAPE", "1" } };
    s.timeout = 120.0;
    AddProbeSteps(s, false);
}

// Drape off: the comparison variant for #4186, so kFilmLift applies and the drawn film sits at ck + (sh + max(fill, kFilmLift))/255
// (openSurface, waterfield.cpp).
SCENARIO("water/shallow-coverage-probe-drapeoff") {
    s.tags = { "fluid", "water", "build" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" }, { "RAYLIBGAME_WATER_FILM_DRAPE", "0" } };
    s.timeout = 120.0;
    AddProbeSteps(s, true);
}
