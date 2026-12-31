// world/s0-tunnel (#6066): S0 water fills a roofed tunnel dug from under the lake beside the fall, at the default 3D
// cell limit. Numbers only.
#include "scenario.h"
#include "jobsystem.h"
#include "s0spot.h"
#include "s0terrain.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

namespace {

constexpr int kHalf = 64;            // box columns from the corner to the middle

struct State {
    s0terrain::Spot sp;
};

float GroundM(const State& st, float x, float y) {
    const int i = std::clamp((int)std::floor(x) + kHalf, 0, s0terrain::kNx - 1);
    const int j = std::clamp((int)std::floor(y) + kHalf, 0, s0terrain::kNy - 1);
    return st.sp.floorM + (float)((double)st.sp.bedUm[(size_t)j * s0terrain::kNx + i] * 1e-6);
}

// Water in the columns [i0, i1) x [j0, j1), m^3.
double VolumeM3(const s0spot::Spot& spot, int i0, int i1, int j0, int j1) {
    int64_t um = 0;
    for (int j = j0; j < j1; ++j)
        for (int i = i0; i < i1; ++i) um += spot.water().columnWaterUm(i, j);
    return (double)um * 1e-6;
}

// Water surface of a column, m above sea level; the bed when dry.
float SurfM(const s0spot::Spot& spot, const State& st, int i, int j) {
    const s0snap::Column& col = spot.snapshot().at(i, j);
    return st.sp.floorM + (col.depthM > 0.0f ? col.surfM : col.bedM);
}

// world/s0-tunnel (#5863, #6066), numbers only: a roofed tunnel dug from under the lake's water into the dry north bank. Does it
// fill, stay dry or lose water? Per column: what the terrain has after the dig (ScanColumn) against what the solver took.
// A column whose solver bed stays over the scanned floor is "shut". The tunnel's ceiling is 3 m under the lake, at x +3.5: beside the fall's 3D box.
void TunnelScenario(ScenarioDef& s) {
    constexpr float kX = 3.5f, underLakeM = 4.5f;
    constexpr float kR = 1.5f;                                 // the carve's radius
    const float kAxisM = s0terrain::kLakeLevelM - underLakeM;  // floor and ceiling: kR under and over this
    const int kTi = kHalf + (int)std::floor(kX);               // the tunnel's middle column, box x kX
    struct T {
        State st;
        int yIn = 0, yShore = 0, yOut = 0;                     // columns j - kHalf
        int64_t tick0 = -1;
        double total0 = 0.0, lake0 = 0.0, nextLogS = 0.0;
        std::vector<float> ground0;                            // by y - yIn
    };
    auto t = std::make_shared<T>();
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_WATER_S0_SPOT", "1" } };
    s.timeout = 800.0;
    s.record = false;
    s.step("the spot", 300.0, [t](ScenarioCtx& c) {
        const s0spot::Spot* spot = s0spot::Active();
        if (!spot) { c.waitingFor("the S0 spot"); return false; }
        std::string why;
        if (!c.check("the spot's ground builds", s0terrain::Build(*c.field, c.body->edits.get(), t->st.sp, &why), why)) {
            c.fail(why);
            return true;
        }
        return true;
    });
    s.step("10 s of S0 and an idle world", 300.0, [t](ScenarioCtx& c) {
        for (int k = 0; k < 4; ++k) s0spot::Frame(c.world, 0.05);
        c.waitingFor("an idle world");
        return s0spot::Active()->snapshot().tick >= 400 && c.t >= 3.0 && WorldIdle();
    });
    s.step("dig the tunnel", 30.0, [t, kX, kTi, kAxisM](ScenarioCtx& c) {
        const s0spot::Spot& spot = *s0spot::Active();
        const float R = c.field->radius, L = s0terrain::kLakeLevelM;
        const auto ground = [&](int y) { return GroundM(t->st, kX, (float)y + 0.5f); };
        int y = 0;
        while (y < 40 && ground(y) < kAxisM - 2.0f) ++y; // the mouth: in water deeper than the tunnel
        t->yIn = y;
        while (y < 50 && ground(y) <= L) ++y;
        t->yShore = y;
        t->yOut = std::min(y + 14, kHalf - 4);
        std::vector<TerrainEdit> dig;
        for (int q = t->yIn; q <= t->yOut; ++q) {
            TerrainEdit e{};
            e.center = Vector3Scale(s0terrain::DirAt(kX, (float)q + 0.5f, R), R + kAxisM);
            e.radius = kR;
            e.carve = true;
            dig.push_back(e);
        }
        for (int q = t->yIn; q <= t->yOut; ++q) t->ground0.push_back(ground(q));
        for (int b = 0; b < spot.water().boxCount(); ++b) {
            char l[160];
            snprintf(l, sizeof l, "before the dig: 3D box %d: x %+d..%+d y %+d..%+d", b, spot.water().boxX(b) - kHalf,
                     spot.water().boxX(b) - kHalf + spot.water().cells(b)->nx(), spot.water().boxY(b) - kHalf,
                     spot.water().boxY(b) - kHalf + spot.water().cells(b)->ny());
            c.note(l);
        }
        char l[240];
        snprintf(l, sizeof l, "tunnel: column x %+.1f, y %+d..%+d, shore (first ground over the lake's %.1f) y %+d, floor about %.1f, ceiling about %.1f, 3D cells %lld",
                 kX, t->yIn, t->yOut, L, t->yShore, kAxisM - kR, kAxisM + kR, (long long)spot.water().cells3());
        c.note(l);
        t->tick0 = spot.water().tickNo();
        t->total0 = (double)spot.water().totalUm() * 1e-6;
        t->lake0 = SurfM(spot, t->st, kTi, kHalf);
        ApplyTerrainEdits(*c.body, dig.data(), dig.size());
        return true;
    });
    s.step("90 s of water", 500.0, [t, kTi](ScenarioCtx& c) {
        for (int k = 0; k < 8; ++k) s0spot::Frame(c.world, 0.05);
        const s0spot::Spot& spot = *s0spot::Active();
        const double simS = (double)(spot.water().tickNo() - t->tick0) * 0.025;
        if (simS >= t->nextLogS || simS >= 90.0) {
            t->nextLogS = simS < 5.0 ? t->nextLogS + 1.0 : t->nextLogS + 10.0;
            const double dry = VolumeM3(spot, kTi - 1, kTi + 2, kHalf + t->yShore, kHalf + t->yOut + 1);
            int boxed = 0;
            for (int y = t->yIn; y <= t->yOut; ++y) boxed += spot.water().boxAt(kTi, kHalf + y) >= 0;
            char l[300];
            snprintf(l, sizeof l, "water +%.1f s: under dry ground (x 3 columns, y %+d..%+d) %.2f m3; lake surface %.3f (before %.3f); box total %.1f m3 (before %.1f); tunnel columns in a 3D box %d of %d, 3D cells %lld, edits refused by the cell limit %lld, mass error %lld um",
                     simS, t->yShore, t->yOut, dry, SurfM(spot, t->st, kTi, kHalf), t->lake0, (double)spot.water().totalUm() * 1e-6, t->total0,
                     boxed, t->yOut - t->yIn + 1, (long long)spot.water().cells3(), (long long)spot.water().capRefusedEdits(),
                     (long long)spot.water().massErrorUm());
            c.note(l);
        }
        return simS >= 90.0 && s0spot::WaitingColumns() == 0;
    });
    s.step("the columns", 30.0, [t, kTi](ScenarioCtx& c) {
        const s0spot::Spot& spot = *s0spot::Active();
        const float floorM = t->st.sp.floorM;
        int roofed = 0, opened = 0, shut = 0, shutAll = 0;
        double inRock = 0.0, underLid = 0.0; // water of 2D columns over and under their lid, m3
        double top = -1e9;                   // highest water surface under dry ground, m above sea level
        for (int y = t->yIn; y <= t->yOut; ++y)
            for (int i = kTi - 1; i <= kTi + 1; ++i) {
                const int j = kHalf + y;
                const std::vector<swe::SolidSpan> solid = s0terrain::ScanColumn(*c.field, c.body->edits.get(), spot.ColumnDir(i, j),
                                                                              spot.inputs().floorRadius - spot.inputs().radius, spot.inputs().rock.nz);
                const swe::RockRuns scanned = swe::RunsOf(solid, spot.inputs().rock.nz, 1000000);
                const swe::RockColumns& rock = spot.water().terrain();
                const bool isShut = rock.groundK(i, j) > scanned.groundK();
                shutAll += isShut;
                const int lid = rock.lidK(i, j);
                const double water = (double)spot.water().columnWaterUm(i, j) * 1e-6;
                if (y >= t->yShore && water > 0.01) top = std::max(top, (double)SurfM(spot, t->st, i, j));
                if (y >= t->yShore && water > 0.01 && SurfM(spot, t->st, i, j) > 621.02f) { // name what is over the roof
                    const s0snap::Column& col = spot.snapshot().at(i, j);
                    char l[240];
                    snprintf(l, sizeof l, "over the roof: x %+d y %+d: surface %.3f, snapshot bed %.3f depth %.3f, solver bed %.3f lid %.3f water %.3f m, 3D box %d",
                             i - kTi, y, SurfM(spot, t->st, i, j), floorM + col.bedM, col.depthM, floorM + (double)spot.water().bedUm(i, j) * 1e-6,
                             lid < rock.nz ? (double)floorM + lid : -1.0, water, spot.water().boxAt(i, j));
                    c.note(l);
                }
                if (y >= t->yShore && spot.water().boxAt(i, j) < 0 && lid < rock.nz) {
                    const double room = lid - (double)spot.water().bedUm(i, j) * 1e-6;
                    inRock += std::max(0.0, water - room);
                    underLid += std::min(water, room);
                }
                if (i != kTi) { // the side columns, by the shore: is there a way round the shut ones?
                    if (y > t->yShore + 1 || y < t->yShore - 5) continue;
                    char l[240];
                    snprintf(l, sizeof l, "side column x %+d y %+d: solver bed %.2f, lid %.2f%s, water %.3f m", i - kTi, y,
                             floorM + (double)spot.water().bedUm(i, j) * 1e-6, lid < rock.nz ? (double)floorM + lid : -1.0, isShut ? " SHUT" : "", water);
                    c.note(l);
                    continue;
                }
                const bool roof = solid.size() > 1;
                const bool open = (float)((double)solid[0].z1Um * 1e-6) + floorM < t->ground0[(size_t)(y - t->yIn)] - 0.5f;
                roofed += roof && open;
                opened += open;
                shut += isShut;
                char l[320];
                snprintf(l, sizeof l, "column y %+d: ground before %.2f; terrain now: floor %.2f, roof from %.2f; solver: bed %.2f, lid %.2f%s; 3D box %d, water %.3f m, surface %.2f",
                         y, t->ground0[(size_t)(y - t->yIn)], floorM + (double)solid[0].z1Um * 1e-6,
                         roof ? floorM + (double)solid[1].z0Um * 1e-6 : -1.0, floorM + (double)spot.water().bedUm(i, j) * 1e-6,
                         lid < rock.nz ? (double)floorM + lid : -1.0, isShut ? " SHUT" : "", spot.water().boxAt(i, j),
                         (double)spot.water().columnWaterUm(i, j) * 1e-6, SurfM(spot, t->st, i, j));
                c.note(l);
            }
        c.metric("under dry ground: 2D water below the lid", underLid, "m3");
        c.metric("under dry ground: 2D water above the lid, in rock", inRock, "m3");
        c.metric("middle columns with an opening", opened, "");
        c.metric("middle columns with an opening under a roof", roofed, "");
        c.metric("middle columns shut", shut, "");
        c.metric("columns shut, 3 wide", shutAll, "");
        c.metric("edits refused by the cell limit", (double)spot.water().capRefusedEdits(), "");
        c.check("the dig leaves a roofed opening", roofed > 0, std::to_string(roofed));
        // the control run with a 200000 cell limit (board 8889): full to the roof, 110.5 m3
        const double dry = VolumeM3(spot, kTi - 1, kTi + 2, kHalf + t->yShore, kHalf + t->yOut + 1);
        c.metric("under dry ground: water", dry, "m3");
        c.metric("under dry ground: highest surface", top, "m");
        c.check("no column is shut", shutAll == 0, std::to_string(shutAll));
        c.check("no edit refused by the cell limit", spot.water().capRefusedEdits() == 0, std::to_string(spot.water().capRefusedEdits()));
        c.check("the water stops at the roof", std::abs(top - 621.0) < 0.02, std::to_string(top));
        c.check("the tunnel is full", std::abs(dry - 110.5) < 2.0, std::to_string(dry));
        c.check("exact mass", spot.water().massErrorUm() == 0, std::to_string(spot.water().massErrorUm()));
        return true;
    });
}

} // namespace

SCENARIO("world/s0-tunnel") { TunnelScenario(s); }
