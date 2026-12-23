// world/s0-spot (#5655 step 2): the S0 water test spot's terrain side, on the seed 42 home planet with
// RAYLIBGAME_WATER_S0=1: the fall is there, no cave, shaft or roof within the box, the lake at its foot is about 10 m
// deep and closed but for its outlet, a walkable shore leads round it, and swe::Hybrid takes the table and keeps its mass.
// Field queries and the sim only: no chunks needed.
#include "scenario.h"
#include "jobsystem.h"
#include "s0terrain.h"
#include "swe_tier.h"
#include "voxel.h"
#include "worldtypes.h"
#include "bodies.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

SCENARIO("world/s0-spot") {
    s.tags = { "world", "water", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    s.timeout = 600.0;
    s.record = false;
    s.step("the spot", 200.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        s0terrain::Spot sp;
        std::string why;
        const bool built = s0terrain::Build(f, c.body->edits.get(), sp, &why);
        if (!c.check("the spot builds", built, why)) return true;
        const int nx = sp.nx, ny = sp.ny;
        const float R = f.radius;
        auto bedM = [&](int i, int j) { return sp.floorM + (float)((double)sp.bedUm[(size_t)j * nx + i] * 1e-6); };
        char line[1024];
        // Heights (m, bed) every 8 m, north row first: west on the left, as the river flows.
        for (int j = ny - 4; j >= 0; j -= 8) {
            int n = snprintf(line, sizeof line, "bed y=%+4d:", j - ny / 2);
            for (int i = 0; i < nx; i += 6) n += snprintf(line + n, sizeof line - n, " %5.1f", bedM(i, j));
            c.note(line);
        }
        for (int i = 0; i < nx; i += 1) {
            if (i % 4 && !(i >= 76 && i <= 84)) continue;
            snprintf(line, sizeof line, "centre x=%+4d: bed %6.2f", i - nx / 2, bedM(i, ny / 2));
            c.note(line);
        }

        // Caves, shafts: none within the box widened by 16 m. Roofs: no rock above a column's ground.
        Vector3 lo{ 1e9f, 1e9f, 1e9f }, hi{ -1e9f, -1e9f, -1e9f };
        for (int k = 0; k < 8; ++k) {
            const Vector3 d = s0terrain::DirAt((k & 1) ? 80.0f : -80.0f, (k & 2) ? 80.0f : -80.0f, R);
            const Vector3 p = Vector3Scale(d, R + sp.floorM + ((k & 4) ? (float)sp.nz + 16.0f : -16.0f));
            lo = Vector3Min(lo, p); hi = Vector3Max(hi, p);
        }
        std::vector<PlanetField::CaveSpan> spans;
        std::vector<PlanetField::CaveEntrance> ents;
        std::vector<PlanetField::CaveShaft> shafts;
        f.caveSpansNear(lo, hi, spans);
        f.caveEntrancesNear(lo, hi, ents);
        f.shaftsNear(lo, hi, shafts);
        c.check("no cave entrance near", ents.empty(), std::to_string(ents.size()));
        c.check("no shaft near", shafts.empty(), std::to_string(shafts.size()));
        // Where those passages run, in box coordinates (the query's box is axis aligned, so wider than the spot's): x, y,
        // altitude, and the rock left between the passage's top and the ground over it.
        int inBox = 0;
        float leastCover = 1e9f;
        for (const PlanetField::CaveSpan& sn : spans) {
            bool in = false;
            for (int k = 0; k <= 16; ++k) {
                const Vector3 p = Vector3Lerp(sn.a, sn.b, (float)k / 16.0f);
                const float r = sn.ra + (sn.rb - sn.ra) * (float)k / 16.0f, alt = Vector3Length(p) - R;
                const Vector3 d = Vector3Normalize(p), q = Vector3Subtract(Vector3Scale(d, 1.0f / Vector3DotProduct(d, sp.up)), sp.up);
                const float x = Vector3DotProduct(q, sp.east) * R, y = Vector3DotProduct(q, sp.north) * R;
                if (fabsf(x) > 80.0f + r || fabsf(y) > 80.0f + r || alt > sp.floorM + (float)sp.nz + 16.0f + r || alt < sp.floorM - 16.0f - r) continue;
                in = true;
                const float cover = f.elevation(d, 0.0f) - (alt + r);
                leastCover = std::min(leastCover, cover);
                if (k % 8 == 0) { snprintf(line, sizeof line, "cave kind %d: x %+6.1f y %+6.1f alt %6.1f r %4.1f cover %5.1f", sn.kind, x, y, alt, r, cover); c.note(line); }
            }
            inBox += in;
        }
        // (The query's box is axis aligned, so wider than the spot's: the check is the spot's own box + 16 m.)
        c.check("no cave passage near", inBox == 0, std::to_string(inBox));
        c.metric("cave passages in the query's wider box", (float)spans.size());
        c.metric("least rock over one (m)", inBox ? leastCover : 0.0f, "m");
        int shown = 0;
        for (int j = 0; j < ny && shown < 40; ++j)
            for (int i = 0; i < nx && shown < 40; ++i) {
                const int k = sp.rock.lidK(i, j);
                if (k >= sp.nz || (i % 5) || (j % 3)) continue;
                const Vector3 d = sp.columnDir(i, j, R);
                const float elev = f.elevation(d, 0.0f), alt = sp.floorM + (float)k + 0.5f;
                snprintf(line, sizeof line, "roof x %+4d y %+4d: bed %6.2f ground %6.2f solid again at %6.1f density %.3f", i - nx / 2, j - ny / 2, bedM(i, j), elev, alt,
                         f.densityInColumn(Vector3Scale(d, R + alt), R + alt, elev, 0.0f, nullptr));
                c.note(line);
                ++shown;
            }
        int roofs = 0, tall = 0;
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) { roofs += sp.rock.lidK(i, j) < sp.nz; tall += sp.rock.groundK(i, j) >= sp.nz; }
        c.check("no roofed column", roofs == 0, std::to_string(roofs));
        // How far the beds stand from elevation() (the density's noise and rock features).
        int off = 0;
        float most = 0.0f;
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const float d = bedM(i, j) - f.elevation(sp.columnDir(i, j, R), 0.0f);
                off += fabsf(d) > 0.5f;
                most = std::max(most, fabsf(d));
            }
        c.metric("beds over 0.5 m off elevation()", (float)off);
        c.metric("bed furthest from elevation() (m)", most, "m");
        c.metric("columns above the box's top (solid)", (float)tall);

        // The fall: the ground steps down at the lip.
        const int lipI = nx / 2 + 16;
        const float above = bedM(lipI + 4, ny / 2), below = bedM(lipI - 4, ny / 2);
        c.metric("generated fall drop (m)", sp.fallDropM, "m");
        c.metric("ground drop across the lip, 8 m (m)", above - below, "m");
        c.check("the fall is there", sp.fallDropM > 5.0f && above - below > 5.0f);

        // The lake.
        int wet = 0, edgeWet = 0;
        int32_t deepest = 0;
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const int32_t d = sp.lakeUm[(size_t)j * nx + i];
                if (!d) continue;
                ++wet; deepest = std::max(deepest, d);
                // A wet column beside a dry one lower than the level is a way out: only the outlet (west) may be.
                for (int k = 0; k < 4; ++k) {
                    const int a = i + (k == 0) - (k == 1), b = j + (k == 2) - (k == 3);
                    if (!sp.lakeUm[(size_t)b * nx + a] && bedM(a, b) < s0terrain::kLakeLevelM - 0.05f && a > nx / 2 - 14) ++edgeWet;
                }
            }
        c.metric("lake columns", (float)wet);
        c.metric("lake deepest (m)", (float)deepest * 1e-6f, "m");
        c.check("a lake about 10 m deep", deepest > 9000000 && deepest < 11000000 && wet > 500);
        c.check("the lake leaves only by the outlet", edgeWet == 0, std::to_string(edgeWet));

        // Shore: along the ring 1.5 m outside the waterline, from the outlet round to the fall's foot on both sides.
        float worst = 0.0f, prev = 0.0f, lowest = 1e9f;
        bool have = false;
        for (float t = 40.0f; t <= 320.0f; t += 3.0f) { // degrees from east: the lip's side is left out
            const float x = 16.0f - s0terrain::kBasinR + (s0terrain::kBasinR + 1.5f) * cosf(t * DEG2RAD), y = (s0terrain::kBasinR + 1.5f) * sinf(t * DEG2RAD);
            const float g = bedM((int)floorf(x) + nx / 2, (int)floorf(y) + ny / 2);
            if (have) worst = std::max(worst, fabsf(g - prev));
            lowest = std::min(lowest, g);
            prev = g; have = true;
        }
        c.metric("shore ring: largest step per metre (m)", worst, "m");
        c.metric("shore ring: lowest ground over the lake (m)", lowest - s0terrain::kLakeLevelM, "m");
        c.check("the shore is walkable", worst <= 1.0f);

        double q = (double)sp.dischargeMm3s * 1e-9;
        c.metric("discharge (m^3/s)", (float)q);

        // The table into swe::Hybrid for 20 s of sim: exact mass, the lake stays.
        swe::Config c2;
        c2.nx = nx; c2.ny = ny;
        for (int k = 0; k < 4; ++k) { c2.edge[k] = sp.edge[k]; c2.edgeSlopeE6[k] = sp.edgeSlopeE6[k]; }
        swe::Hybrid h(c2, swe::Config3{}, sp.rock, swe::TierConfig{});
        JobSystem js;
        h.setJobs(&js);
        int64_t lakeUm = 0;
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const size_t n = (size_t)j * nx + i;
                if (sp.lakeUm[n]) h.setDepthUm(i, j, sp.lakeUm[n]);
                if (sp.sourceMm3s[n]) h.setSourceMm3s(i, j, sp.sourceMm3s[n]);
                lakeUm += sp.lakeUm[n];
            }
        h.evaluate();
        for (int t = 0; t < 800; ++t) h.tick();
        int64_t after = 0;
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) after += sp.lakeUm[(size_t)j * nx + i] ? h.columnWaterUm(i, j) : 0;
        c.metric("hybrid: 3D boxes after 20 s", (float)h.boxCount());
        c.metric("hybrid: lake water kept (share)", (float)((double)after / (double)lakeUm));
        c.check("exact mass", h.massErrorUm() == 0, std::to_string(h.massErrorUm()));
        return true;
    });
}
