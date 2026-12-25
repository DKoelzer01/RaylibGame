// fluid/u-bend-s0 (#5854): fluid/u-bend's communicating vessels on S0, on a planet world. Two shafts open to the sky, 4 m deep
// (4 x 2 columns each), joined by a 16 m tunnel, dug on flat dry land; 80 m^3 is poured into the near shaft. The tunnel is
// asked for as a box 1 m high; S0's cells measured it 2 m wide with 1.46 m of open height (46.36 m^3, not 32).
// The far shaft must rise above -2.75 m, the two levels must end within kLevelDiffM of each other, and the poured water must
// still be there: in S0's own account (the sites' total), seen by the snapshot in the dug columns (to kUnseenM3), and none of
// it outside them. The snapshot reads a little under the account: it cuts a cell's fill at its open volume, and enclosed
// water under head may hold more (swe3d.h's pressure slot; from reading the code, not measured). No old-water call: "S0 only".
#include "scenario.h"
#include "player.h"
#include "s0_water_helper.h"
#include "s0sites.h"
#include "s0terrain.h"
#include "s0world.h"
#include "terraindeltas.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>

namespace {

constexpr float kPour = 80.0f;      // m^3
constexpr float kFloor = -4.0f;     // m against the ground: the shafts' and the tunnel's floor
constexpr float kTunnelTop = -3.0f; // the tunnel's roof underside
constexpr float kLevelDiffM = 0.15f; // the two shafts' levels, apart at most (the old test's gate)
constexpr float kKeptM3 = 0.5f;      // poured water missing from (or added to) S0's account at most (the old test's gate)
constexpr float kOutsideM3 = 0.05f;  // water the window holds anywhere but in the dug columns at most
constexpr float kUnseenM3 = 1.2f;    // poured water not seen in the dug columns by the snapshot at most (0.79 measured)

struct State {
    Vector3 site{};                    // body-local direction of the flat ground found
    Vector3 up{}, east{}, north{};     // the S0 region's axes: the dig lies along its columns
    Vector3 ax{}, ay{};                // the same, tangent at the site
    float R = 0.0f, r0 = 0.0f, x0 = 0.0f, y0 = 0.0f; // the dig's middle in the region's frame, whole metres
    bool found = false;
    float poured = 0.0f;
    double lastPour = 0.0, nextPour = 0.0, nextTrace = 0.0, stillSince = 0.0;
    float stillNear = 0.0f, stillFar = 0.0f;
    int k = 0;
    int64_t edits0 = 0, total0 = 0;
    std::string trace;

    Vector3 pt(float x, float y, float h) const {
        const Vector3 p = Vector3Add(Vector3Scale(up, R), Vector3Add(Vector3Scale(east, x0 + x), Vector3Scale(north, y0 + y)));
        return Vector3Scale(Vector3Normalize(p), r0 + h);
    }
    TerrainEdit box(float a, float b, float h0b, float h1b) const { // x in [a, b], y in [-1, 1]
        TerrainEdit e{};
        e.center = pt(0.5f * (a + b), 0.0f, 0.5f * (h0b + h1b));
        e.carve = true; e.box = true; e.half = { 0.5f * (b - a), 1.0f, 0.5f * (h1b - h0b) };
        e.ax = ax; e.ay = ay; e.az = Vector3Normalize(e.center);
        e.radius = Vector3Length(e.half);
        return e;
    }
    void camera(ScenarioCtx& c) const { c.camera(pt(0.0f, -12.0f, 14.0f), pt(0.0f, 0.0f, -1.0f), up); }
} S;

// Ground well over the sea, no inland water within 200 m and level to 0.6 m over the dig, as near the start as there is.
bool Find(ScenarioCtx& c) {
    const PlanetField& f = *c.field;
    const Vector3 home = c.spawnDirLocal();
    const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
    for (float r = 100.0f; r < 6000.0f; r += 50.0f)
        for (int k = 0; k < 32; ++k) {
            const float a = 2.0f * PI * k / 32.0f;
            const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Scale(Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a))), r / f.radius)));
            if (f.radius + f.elevation(d) < f.seaLevelRadius() + 10.0f || f.inlandWaterNear(d, 200.0f)) continue;
            // The footprint along the region's own axes: the player stands on the site when the region is made.
            const s0terrain::Frame fr = s0terrain::FrameAt(d);
            float lo = 1e9f, hi = -1e9f;
            for (float x = -13.0f; x <= 13.0f; x += 1.0f)
                for (float y = -2.0f; y <= 2.0f; y += 1.0f) {
                    const float h = f.elevation(Vector3Normalize(Vector3Add(d, Vector3Scale(Vector3Add(Vector3Scale(fr.east, x), Vector3Scale(fr.north, y)), 1.0f / f.radius))));
                    lo = std::min(lo, h); hi = std::max(hi, h);
                }
            if (hi - lo > 0.6f) continue;
            S.site = d;
            return true;
        }
    return false;
}

// The level (m against the ground) over one column, as S0 answers a point 0.3 m over the floor. A dry column reads its bed;
// NaN: no answer.
float ColumnLevel(const Planetoid& p, float x, float y) {
    s0spot::Sample s;
    if (!s0world::Query(p, S.pt(x, y, kFloor + 0.3f), s)) return NAN;
    return kFloor + 0.3f + (std::isnan(s.surfM) ? s.bedM : s.surfM) - s.heightM;
}
// The mean over a shaft's 8 columns (side -1: the near one, +1: the far one).
float Level(const Planetoid& p, float side) {
    float sum = 0.0f;
    for (float x = 8.5f; x < 12.0f; x += 1.0f)
        for (float y = -0.5f; y < 1.0f; y += 1.0f) sum += ColumnLevel(p, side * x, y);
    return sum / 8.0f;
}

struct Held { float near = 0, tunnel = 0, far = 0, around = 0, window = 0, air = 0; }; // m^3
// S0's water in and next to the dug columns, from the published snapshot: a 2D column's depth, a 3D box column's cells, the
// water under the window's floor and what is falling.
Held Water() {
    Held out;
    const s0world::View v = s0world::Active()->view();
    if (!v.now) return out;
    const s0snap::Snapshot& s = *v.now;
    auto add = [&](int i, int j, float m3) {
        const float x = (float)(v.originX + i) + 0.5f - 0.5f * (float)v.regionNx - S.x0;
        const float y = (float)(v.originY + j) + 0.5f - 0.5f * (float)v.regionNy - S.y0;
        out.window += m3;
        if (std::fabs(x) > 14.0f || std::fabs(y) > 3.0f) return;
        if (std::fabs(x) > 13.0f || std::fabs(y) > 2.0f) out.around += m3;
        else if (x < -8.0f) out.near += m3;
        else if (x > 8.0f) out.far += m3;
        else out.tunnel += m3;
    };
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
            add(i, j, m * s.cellM * s.cellM);
        }
    for (const s0snap::Air& a : s.air) out.air += a.waterM * s.cellM * s.cellM;
    return out;
}

void Dbg(ScenarioCtx& c, const char* when) {
    const s0world::View v = s0world::Active()->view();
    if (!v.now) return;
    const s0snap::Snapshot& s = *v.now;
    const float fl = v.floorRadius - S.r0; // the window's floor against the ground
    printf("DBG %s floor=%.2f r0-sea=%.2f window %dx%d layers %d n %d %d cell %.2f nz %d\n", when, fl, S.r0 - c.field->seaLevelRadius(), v.window, v.window, v.layers, s.nx, s.ny, s.cellM, s.nz);
    for (float y = -1.5f; y < 2.0f; y += 1.0f)
        for (float x = -12.5f; x < 13.0f; x += 1.0f) {
            const int i = (int)std::floor(x + S.x0 + 0.5f * (float)v.regionNx) - v.originX;
            const int j = (int)std::floor(y + S.y0 + 0.5f * (float)v.regionNy) - v.originY;
            if (i < 0 || j < 0 || i >= s.nx || j >= s.ny) { printf("DBG x %.1f y %.1f outside\n", x, y); continue; }
            const s0snap::Column& col = s.at(i, j);
            const float g = c.field->elevation(Vector3Normalize(S.pt(x, y, 0.0f))) + S.R - S.r0;
            std::string cells;
            if (col.box >= 0 && !s.box[(size_t)col.box].cells.empty()) {
                const s0snap::Box3& b = s.box[(size_t)col.box];
                for (int k = 0; k < b.nz; ++k) {
                    const float z = fl + (float)k * s.cellM;
                    if (z < -6.0f || z > 1.0f) continue;
                    const s0snap::Cell& q = b.at(i, j, k);
                    cells += (q.flags & s0snap::kCellSolid) ? std::string(" #") : std::string(TextFormat(" %.2f", q.fillM));
                    cells += TextFormat("/%.2f", q.shareM);
                }
            }
            printf("DBG x %5.1f y %4.1f ground %5.2f bed %6.2f lid %6.2f depth %.2f surf %6.2f counted %.2f box %d cells:%s\n", x, y, g,
                   fl + col.bedM, fl + col.lidM, col.depthM, fl + col.surfM,
                   v.counted ? (double)(*v.counted)[(size_t)j * v.window + i] * 1e-6 : 0.0, col.box, cells.c_str());
        }
    for (float x : { -11.5f, -9.5f, -6.5f, -2.5f, 0.5f }) {
        const Vector3 d = Vector3Normalize(S.pt(x, 0.5f, 0.0f));
        const float floorM = v.floorRadius - c.field->seaLevelRadius();
        const auto sp = s0terrain::ScanColumn(*c.field, c.body->edits.get(), d, floorM, v.layers);
        std::string spans, prof;
        for (const auto& q : sp) spans += TextFormat(" [%.2f %.2f]", fl + (double)q.z0Um * 1e-6, fl + (double)q.z1Um * 1e-6);
        const float elev = c.field->elevation(d, 0.0f);
        for (float h = -6.0f; h <= 5.0f; h += 0.25f) {
            const Vector3 q = Vector3Scale(d, S.r0 + h);
            prof += c.field->densityInColumn(q, S.r0 + h, elev, 0.0f, nullptr) + c.body->edits->sample(q) >= 0.5f ? '#' : '.';
        }
        printf("DBGD x %.1f scan%s | -6..5 %s\n", x, spans.c_str(), prof.c_str());
    }
    fflush(stdout);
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

SCENARIO("fluid/u-bend-s0") {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.args = { "--day" };
    s.timeout = 600.0;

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
        std::vector<TerrainEdit> cut = {
            S.box(-12.0f, -8.0f, kFloor, 1.0f),       // the near shaft, open to the sky
            S.box(-8.0f, 8.0f, kFloor, kTunnelTop),   // the tunnel
            S.box(8.0f, 12.0f, kFloor, 1.0f),         // the far shaft
        };
        ApplyTerrainEdits(*c.body, cut.data(), cut.size(), EditCause::Test);
        c.note(TextFormat("dug at direction (%.5f %.5f %.5f), %.1f m over the sea", d.x, d.y, d.z, S.r0 - c.field->seaLevelRadius()));
        S.camera(c);
        return true;
    });
    s.step("the dig reaches S0", 60.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        S.camera(c);
        c.waitingFor("the dug columns in the window");
        if (c.t < 3.0 || !WorldIdle() || s0world::Active()->waitingBlocks() != 0) return false;
        int64_t evaporated = 0, error = 0;
        Ledger(S.edits0, evaporated, error, S.total0);
        const Held h = Water();
        Dbg(c, "dug");
        c.check("the dug columns are dry before the pour", h.near + h.tunnel + h.far < 0.01f, TextFormat("%.3f m^3", h.near + h.tunnel + h.far));
        return true;
    });
    s.step("pour into the near shaft", 120.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        S.camera(c);
        c.waitingFor("80 m^3 poured");
        // 0.25 m^3 each 0.1 s, only while the near shaft stands 0.75 m or more under the rim (no spill); 20 s with no room ends it.
        if (c.t >= S.nextPour) {
            S.nextPour = c.t + 0.1;
            const float level = Level(*c.body, -1.0f);
            if (!(level >= -0.75f)) { // no answer yet (NaN) or room
                const float x = -11.5f + 1.0f * (float)(S.k % 4), y = (S.k / 4) % 2 ? 0.5f : -0.5f;
                ++S.k;
                const float got = s0water::Pour(*c.body, S.pt(x, y, -0.5f), 0.25f);
                if (got < 0.0f) { c.fail("the pour was refused"); return true; }
                S.poured += got;
                S.lastPour = c.t;
            } else if (c.t - S.lastPour > 20.0) {
                c.note(TextFormat("the near shaft stayed full for 20 s: the pour ends at %.2f m^3", S.poured));
                return true;
            }
        }
        return S.poured >= kPour - 1e-3f;
    });
    s.step("level out", 180.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        S.camera(c);
        c.waitingFor("levels still for 15 s (or 150 s)");
        const float nearL = Level(*c.body, -1.0f), farL = Level(*c.body, 1.0f);
        if (c.t >= S.nextTrace) {
            S.nextTrace = c.t + 5.0;
            S.trace += TextFormat("%.0fs %.2f/%.2f; ", c.t, nearL, farL);
        }
        if (std::fabs(nearL - S.stillNear) > 0.01f || std::fabs(farL - S.stillFar) > 0.01f) {
            S.stillNear = nearL; S.stillFar = farL; S.stillSince = c.t;
        }
        if (!(c.t - S.stillSince > 15.0 || c.t > 150.0)) return false;
        c.note("levels over time (near/far m): " + S.trace);
        const Held h = Water();
        Dbg(c, "end");
        int64_t edits = 0, evaporated = 0, error = 0, total = 0;
        Ledger(edits, evaporated, error, total);
        c.note(TextFormat("window snapshot holds %.3f m^3, falling %.4f; the sites' total went up %.3f m^3", h.window, h.air, (double)(total - S.total0) * 1e-6));
        const double added = (double)(edits - S.edits0) * 1e-6;
        const float inU = h.near + h.tunnel + h.far;
        c.note(TextFormat("levels near %.3f / far %.3f m against the ground; poured %.3f m^3 (ledger %.3f, evaporated %.4f, held %.4f); "
                          "in the near shaft %.2f, tunnel %.2f, far shaft %.2f, next to them %.2f m^3",
                          nearL, farL, S.poured, added, (double)evaporated * 1e-6, (double)s0world::Active()->heldUm() * 1e-6,
                          h.near, h.tunnel, h.far, h.around));
        c.metric("near shaft level", nearL, "m", false);
        c.metric("far shaft level", farL, "m", false);
        c.metric("level difference", std::fabs(nearL - farL), "m");
        c.metric("water in the dug columns", inU, "m^3", false);
        c.near("80 m^3 poured", S.poured, kPour, 0.01f);
        c.gt("the far shaft rose over the tunnel's top (level, m)", farL, kTunnelTop + 0.25f);
        c.lt("the two shafts stand level (m apart)", std::fabs(nearL - farL), kLevelDiffM);
        c.check("the tunnel's middle is under water", s0water::Wet(*c.body, S.pt(0.0f, 0.5f, kFloor + 0.25f)));
        c.near("volume kept: the sites' water went up by what was poured (m^3)", (double)(total - S.total0) * 1e-6, S.poured, kKeptM3);
        c.gt("the water is seen in the dug columns (m^3)", inU, S.poured - kUnseenM3);
        c.lt("no water outside the dug columns (m^3)", h.window - inU + h.air, kOutsideM3);
        c.metric("snapshot short of the account (pressure slot)", (double)(total - S.total0) * 1e-6 - inU, "m^3", false);
        c.near("the ledger booked what was poured (m^3)", added, S.poured, 0.01f);
        c.check("S0 mass error 0", error == 0, std::to_string(error) + " um");
        c.keepCapture("u-bend on S0: the two shafts after levelling (#5854)");
        return true;
    });
}
