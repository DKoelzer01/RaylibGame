// fluid/pit-s0 (#5854): fluid/pond and fluid/pour-pit on S0, on a planet world, as one pit. A pit 6 x 4 m, 2.5 m deep, is
// carved into flat dry land and 24 m^3 is poured into it. The water must collect there, stand at the level the carved ground
// gives for that volume, and none of it may be lost or lie anywhere else. The expected level does not come from S0: it is
// read from the terrain's density (edits included) as the height under which the pit's open space is the poured volume. The
// volume kept is checked twice, by the window snapshot's cells and by the sites' account. No old-water call: "S0 only".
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
#include <cstdlib>
#include <string>
#include <vector>

namespace {

constexpr float kPour = 24.0f;    // m^3
constexpr float kFloor = -2.5f;   // m against the ground: the pit's floor
constexpr float kHalfX = 3.0f, kHalfY = 2.0f; // the pit's half size, whole metres: S0's columns
constexpr float kLevelOffM = 0.1f;  // the water's level from the ground's level for the poured volume, at most
constexpr float kFlatM = 0.05f;     // highest minus lowest column level, at most
constexpr float kKeptM3 = 0.5f;     // poured water missing from (or added to) the snapshot and the account at most
constexpr float kOutsideM3 = 0.05f; // water the window holds anywhere but in the pit's columns at most

struct State {
    Vector3 site{};                    // body-local direction of the flat ground found
    Vector3 up{}, east{}, north{};     // the S0 region's axes: the pit lies along its columns
    Vector3 ax{}, ay{};                // the same, tangent at the site
    float R = 0.0f, r0 = 0.0f, x0 = 0.0f, y0 = 0.0f; // the pit's middle in the region's frame, whole metres
    bool found = false;
    float poured = 0.0f, expect = NAN, stillLo = 0.0f, stillHi = 0.0f;
    double nextPour = 0.0, nextTrace = 0.0, stillSince = 0.0;
    int k = 0;
    int64_t edits0 = 0, total0 = 0;
    std::string trace;

    Vector3 pt(float x, float y, float h) const {
        const Vector3 p = Vector3Add(Vector3Scale(up, R), Vector3Add(Vector3Scale(east, x0 + x), Vector3Scale(north, y0 + y)));
        return Vector3Scale(Vector3Normalize(p), r0 + h);
    }
    void carve(Planetoid& body, Vector3 centre, Vector3 half) const {
        TerrainEdit e{};
        e.center = pt(centre.x, centre.y, centre.z);
        e.carve = true; e.box = true; e.half = { half.x, half.y, half.z };
        e.ax = ax; e.ay = ay; e.az = Vector3Normalize(e.center);
        e.radius = Vector3Length(e.half);
        ApplyTerrainEdits(body, &e, 1, EditCause::Test);
    }
    void camera(ScenarioCtx& c) const { c.camera(pt(0.0f, -7.0f, 6.0f), pt(0.0f, 0.0f, -1.5f), up); }
} S;

// Ground well over the sea, no inland water within 200 m and level to 0.6 m round the pit, as near the start as there is.
bool Find(ScenarioCtx& c) {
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
            for (float x = -5.0f; x <= 5.0f; x += 1.0f)
                for (float y = -4.0f; y <= 4.0f; y += 1.0f) {
                    const float h = f.elevation(Vector3Normalize(Vector3Add(d, Vector3Scale(Vector3Add(Vector3Scale(fr.east, x), Vector3Scale(fr.north, y)), 1.0f / f.radius))));
                    lo = std::min(lo, h); hi = std::max(hi, h);
                }
            if (hi - lo > 0.6f) continue;
            S.site = d;
            return true;
        }
    return false;
}

// The height (m against the ground) under which the carved pit's open space is m3, from the terrain's density: slices
// 0.05 m high, sampled every 0.125 m over the pit and 0.5 m past its walls. NaN: the pit up to -0.5 m holds less.
float GroundLevelFor(const Planetoid& p, float m3) {
    constexpr float kStep = 0.125f, kSlice = 0.05f;
    float below = 0.0f;
    for (float h = kFloor - 0.5f; h < -0.5f; h += kSlice) {
        int open = 0;
        for (float x = -kHalfX - 0.5f + 0.5f * kStep; x < kHalfX + 0.5f; x += kStep)
            for (float y = -kHalfY - 0.5f + 0.5f * kStep; y < kHalfY + 0.5f; y += kStep)
                open += p.densityAt(S.pt(x, y, h + 0.5f * kSlice)) < ISO_LEVEL;
        const float slice = (float)open * kStep * kStep * kSlice;
        if (below + slice >= m3) return h + kSlice * (m3 - below) / slice;
        below += slice;
    }
    return NAN;
}

struct Levels { float mean = 0, lo = 1e9f, hi = -1e9f; };
// The level over the pit's columns, as S0 answers a point 0.3 m over the floor. A dry column reads its bed; NaN: no answer.
Levels Level(const Planetoid& p) {
    Levels out;
    int n = 0;
    for (float x = -kHalfX + 0.5f; x < kHalfX; x += 1.0f)
        for (float y = -kHalfY + 0.5f; y < kHalfY; y += 1.0f, ++n) {
            s0spot::Sample s;
            const float l = !s0world::Query(p, S.pt(x, y, kFloor + 0.3f), s)
                ? NAN : kFloor + 0.3f + (std::isnan(s.surfM) ? s.bedM : s.surfM) - s.heightM;
            out.mean += l;
            out.lo = std::min(out.lo, l);
            out.hi = std::max(out.hi, l);
        }
    out.mean /= (float)n;
    return out;
}

struct Held { float pit = 0, window = 0, air = 0; }; // m^3
// S0's water from the published snapshot: a 2D column's depth, a 3D box column's cells, what is under the window's floor
// and what is falling.
Held Water() {
    Held out;
    const s0world::View v = s0world::Active()->view();
    if (!v.now) return out;
    const s0snap::Snapshot& s = *v.now;
    for (int j = 0; j < s.ny; ++j)
        for (int i = 0; i < s.nx; ++i) {
            const s0snap::Column& col = s.at(i, j);
            float m = v.counted ? (float)(*v.counted)[(size_t)j * v.window + i] * 1e-6f : 0.0f;
            if (col.box < 0 || s.box[(size_t)col.box].cells.empty()) m += col.depthM;
            else {
                const s0snap::Box3& b = s.box[(size_t)col.box];
                for (int k = 0; k < b.nz; ++k)
                    if (!(b.at(i, j, k).flags & s0snap::kCellSolid)) m += b.at(i, j, k).fillM;
            }
            const float x = (float)(v.originX + i) + 0.5f - 0.5f * (float)v.regionNx - S.x0;
            const float y = (float)(v.originY + j) + 0.5f - 0.5f * (float)v.regionNy - S.y0;
            const float m3 = m * s.cellM * s.cellM;
            out.window += m3;
            if (std::fabs(x) < kHalfX && std::fabs(y) < kHalfY) out.pit += m3;
        }
    for (const s0snap::Air& a : s.air) out.air += a.waterM * s.cellM * s.cellM;
    return out;
}

void Ledger(int64_t& edits, int64_t& evaporated, int64_t& error, int64_t& total) {
    edits = evaporated = error = total = 0;
    s0world::ForSave([&](uint64_t, s0sites::Site& site) {
        edits += site.ledger().edits;
        evaporated += site.ledger().evaporated;
        error += std::abs(site.massErrorUm());
        total += site.totalUm();
    });
}

} // namespace

SCENARIO("fluid/pit-s0") {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.args = { "--day" };
    s.timeout = 1500.0;

    s.step("stand on flat dry land", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        S.found = Find(c);
        if (!c.check("flat dry land found", S.found)) return true;
        S.R = c.field->radius;
        S.r0 = S.R + c.field->elevation(S.site);
        player.flyMode = false;
        player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(S.site, S.r0 + 1.5f)));
        return true;
    });
    s.step("the window is in; dig", 300.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        c.waitingForWall("the S0 window round the player");
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now || s0world::NoWindow(*c.body, Vector3Scale(S.site, S.r0 + 0.5f))) return false;
        const s0world::View v = w->view();
        S.up = v.anchor.up; S.east = v.anchor.east; S.north = v.anchor.north;
        const float along = Vector3DotProduct(S.site, S.up);
        S.x0 = std::round(S.R * Vector3DotProduct(S.site, S.east) / along);
        S.y0 = std::round(S.R * Vector3DotProduct(S.site, S.north) / along);
        S.ax = Vector3Normalize(Vector3Subtract(S.east, Vector3Scale(S.site, Vector3DotProduct(S.east, S.site))));
        S.ay = Vector3Normalize(Vector3Subtract(S.north, Vector3Scale(S.site, Vector3DotProduct(S.north, S.site))));
        S.r0 = S.R + c.field->elevation(Vector3Normalize(S.pt(0.0f, 0.0f, 0.0f)));
        const Vector3 d = Vector3Normalize(S.pt(0.0f, 0.0f, 0.0f));
        S.carve(*c.body, { 0.0f, 0.0f, 0.5f * (kFloor + 1.0f) }, { kHalfX, kHalfY, 0.5f * (1.0f - kFloor) }); // open to the sky
        c.note(TextFormat("dug at direction (%.5f %.5f %.5f), %.1f m over the sea", d.x, d.y, d.z, S.r0 - c.field->seaLevelRadius()));
        S.camera(c);
        return true;
    });
    s.step("the pit reaches S0", 60.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        S.camera(c);
        c.waitingFor("the dug columns in the window");
        if (c.t < 3.0 || !WorldIdle() || s0world::Active()->waitingBlocks() != 0) return false;
        int64_t evaporated = 0, error = 0;
        Ledger(S.edits0, evaporated, error, S.total0);
        const Held h = Water();
        c.check("the pit is dry before the pour", h.pit < 0.01f, TextFormat("%.3f m^3", h.pit));
        S.expect = GroundLevelFor(*c.body, kPour);
        c.check("the carved ground holds the pour under -0.5 m", !std::isnan(S.expect));
        c.note(TextFormat("by the ground's density %.0f m^3 stands at %.3f m (the nominal box: %.3f m)",
                          kPour, S.expect, kFloor + kPour / (4.0f * kHalfX * kHalfY)));
        return true;
    });
    s.step("pour into the pit", 120.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        S.camera(c);
        c.waitingFor("24 m^3 poured");
        // 0.25 m^3 each 0.1 s, near one end of the pit and under its rim.
        if (c.t >= S.nextPour) {
            S.nextPour = c.t + 0.1;
            const float got = s0water::Pour(*c.body, S.pt(-2.5f, (S.k++ % 2) ? 0.5f : -0.5f, -0.5f), 0.25f);
            if (got < 0.0f) { c.fail("the pour was refused"); return true; }
            S.poured += got;
        }
        return S.poured >= kPour - 1e-3f;
    });
    // Must-fail only (not for merge): PIT_FAIL=1 takes 4 m^3 back out; PIT_FAIL=2 opens a hole in the pit's end wall.
    s.step("fail on purpose", 120.0, [](ScenarioCtx& c) {
        const char* mode = std::getenv("PIT_FAIL");
        if (!S.found || !mode) return true;
        S.camera(c);
        static float taken = 0.0f;
        static double next = 0.0;
        if (mode[0] == '2') {
            S.carve(*c.body, { kHalfX + 1.0f, 0.0f, kFloor }, { 1.0f, 1.0f, 1.0f });
            c.note("PIT_FAIL=2: a hole opened under the end wall");
            return true;
        }
        if (c.t >= next) {
            next = c.t + 0.1;
            const float got = s0water::Take(*c.body, S.pt(0.0f, 0.0f, kFloor + 0.3f), std::min(0.5f, 4.0f - taken));
            if (got > 0.0f) taken += got;
        }
        if (taken < 4.0f - 1e-3f) return false;
        c.note(TextFormat("PIT_FAIL=1: took %.3f m^3 back out", taken));
        return true;
    });
    s.step("settle", 660.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        S.camera(c);
        c.waitingFor("the lowest and highest column still for 15 s (or 600 s)");
        const Levels l = Level(*c.body);
        // Not the mean: the volume alone fixes that while the water still sloshes.
        if (c.t >= S.nextTrace) {
            S.nextTrace = c.t + 20.0;
            S.trace += TextFormat("%.0fs %.3f..%.3f; ", c.t, l.lo, l.hi);
        }
        if (std::fabs(l.lo - S.stillLo) > 0.01f || std::fabs(l.hi - S.stillHi) > 0.01f) {
            S.stillLo = l.lo; S.stillHi = l.hi; S.stillSince = c.t;
        }
        if (!(c.t - S.stillSince > 15.0 || c.t > 600.0)) return false;
        c.note("lowest..highest column over time (s, m): " + S.trace);
        const Held h = Water();
        int64_t edits = 0, evaporated = 0, error = 0, total = 0;
        Ledger(edits, evaporated, error, total);
        const double added = (double)(edits - S.edits0) * 1e-6, up = (double)(total - S.total0) * 1e-6;
        c.note(TextFormat("level %.3f m (columns %.3f to %.3f), by the ground %.3f; poured %.3f m^3 (ledger %.3f, evaporated %.4f, "
                          "held %.4f); snapshot: pit %.3f, window %.3f, falling %.4f; the sites' total went up %.3f",
                          l.mean, l.lo, l.hi, S.expect, S.poured, added, (double)evaporated * 1e-6,
                          (double)s0world::Active()->heldUm() * 1e-6, h.pit, h.window, h.air, up));
        c.metric("level", l.mean, "m", false);
        c.metric("level off the ground's level for the volume", l.mean - S.expect, "m", false);
        c.metric("water in the pit", h.pit, "m^3", false);
        c.near("24 m^3 poured", S.poured, kPour, 0.01f);
        c.near("the level is the ground's level for the poured volume (m)", l.mean, S.expect, kLevelOffM);
        c.lt("the surface is flat over the pit (m)", l.hi - l.lo, kFlatM);
        c.near("nothing lost: the snapshot's water in the pit (m^3)", h.pit, S.poured, kKeptM3);
        c.lt("no water outside the pit's columns (m^3)", h.window - h.pit + h.air, kOutsideM3);
        c.near("nothing lost: the sites' water went up by what was poured (m^3)", up, S.poured, kKeptM3);
        c.near("the ledger booked what was poured (m^3)", added, S.poured, 0.01f);
        c.check("S0 mass error 0", error == 0, std::to_string(error) + " um");
        c.keepCapture("the pit on S0 after 24 m^3 (#5854)");
        return true;
    });
}
