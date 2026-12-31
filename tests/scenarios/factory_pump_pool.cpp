// factory/pump-pool (#5768): on a planet, a hand pump over a natural pond draws, pipes carry, and an outlet pours into a
// dug pool on dry ground beside it. The pool fills, the pond loses the same amount, and no water is made or lost beyond
// what the pipes still hold. A pond, not a river or a large lake: those are endless in the old water, so only a pond can
// lose what a pump takes in both. -s0 runs it with RAYLIBGAME_WATER_S0_ONLY=1: the S0 window must be ready and own both
// the intake and the pool.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "fluid.h"
#include "player.h"
#include "plots.h"
#include "s0terrain.h"
#include "terraindeltas.h"
#include "voxel.h"
#include "s0world.h"
#include "terraintool.h"
#include "waterfield.h"
#include "waterworks.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace {
constexpr float kPipeM = 0.5f;    // a plot cell
constexpr float kPoolPastM = 8.0f; // the pool's middle, past the waterline
constexpr float kPoolDigM = 2.0f;  // the dig's radius
constexpr double kPrimeM3 = 0.2, kPumpM3 = 1.5;
// what one network's tank may keep between passes: under a fill unit (61 ml) and its rests
constexpr double kPipesKeepM3 = 0.1;

struct Sums {
    double poolM3 = 0, sourceM3 = 0; // old water: fill units; S0: columns (sourceM3: the pond's)
    double pumpedM3 = 0;
    // S0
    int64_t totalUm = 0, naturalUm = 0, poolUm = 0, pondUm = 0;
    // old water
    double taken = 0, takenFree = 0, poured = 0, dried = 0, spring = 0;
};

struct State {
    bool s0 = false;
    Plot* plot = nullptr;
    int pump = -1;
    Vector3 pond{}, poolDir{}, intake{}, poolLow{}; // unit dirs: pond, poolDir
    float pondR = 0, level = 0, poolGround = 0;
    float wholeR = 0; // S0: round the pond's middle, all of its water (a smaller measure counts waves over its edge as loss)
    double readyAt = -1;
    Sums base, end;
} S;

Vector3 Along(const PlanetField& f, Vector3 from, Vector3 out, float m) {
    return Vector3Normalize(Vector3Add(Vector3Scale(from, f.radius), Vector3Scale(out, m)));
}

// The nearest pond with a place for the pump over its water and a dry pool beside it: the pump's direction, the way out.
bool Pick(ScenarioCtx& c, Vector3& pumpDir, Vector3& out, float& reachM) {
    const PlanetField& f = *c.field;
    int tried = 0;
    for (const Vector3& bd : f.bakePondsByDistance(c.spawnDirLocal())) {
        const PlanetField::WaterSource ws = f.waterSourceAt(bd);
        if (ws.kind != 3 || ws.pondR < 6.0f) continue;
        const Vector3 mid = ws.pondDir;
        const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(mid, fabsf(mid.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const Vector3 t2 = Vector3CrossProduct(t1, mid);
        float bestTop = 1e9f;
        for (int k = 0; k < 16; ++k) {
            const float a = 2.0f * PI * (float)k / 16.0f;
            const Vector3 o = Vector3Add(Vector3Scale(t1, cosf(a)), Vector3Scale(t2, sinf(a)));
            float shore = -1.0f;
            for (float s = 0.0f; s < ws.pondR + 25.0f && shore < 0.0f; s += 0.5f)
                if (f.elevation(Along(f, mid, o, s)) > ws.level) shore = s;
            if (shore < 4.0f) continue;
            const float pumpAt = shore - 3.0f, poolAt = shore + kPoolPastM;
            const Vector3 p = Along(f, mid, o, pumpAt), q = Along(f, mid, o, poolAt);
            const float g = f.elevation(q);
            if (f.elevation(p) > ws.level - 0.4f || g < ws.level + 0.5f || g > ws.level + 4.0f) continue;
            bool dry = true; // no generated water in the pool or round it
            for (float dx = -3.0f; dx <= 3.0f; dx += 1.5f)
                for (float dy = -3.0f; dy <= 3.0f; dy += 1.5f)
                    dry = dry && !f.waterSourceAt(Along(f, Along(f, q, t1, dx), t2, dy)).kind;
            if (!dry) continue;
            float top = -1e9f;
            for (float s = pumpAt; s <= poolAt; s += 0.5f) top = std::max(top, f.elevation(Along(f, mid, o, s)));
            if (top >= bestTop) continue;
            bestTop = top;
            pumpDir = p;
            out = Vector3Normalize(Vector3Subtract(q, Vector3Scale(p, Vector3DotProduct(q, p))));
            reachM = poolAt - pumpAt;
            S.pond = mid;
            S.pondR = shore;
            S.level = ws.level;
            S.wholeR = 2.0f * ws.pondR;
        }
        if (bestTop < 1e8f) {
            c.note(TextFormat("pond %.0f m from the spawn, %d passed over, waterline %.1f m from its middle, pump ground %.2f m under the level",
                              acosf(std::clamp(Vector3DotProduct(c.spawnDirLocal(), S.pond), -1.0f, 1.0f)) * f.radius, tried, S.pondR,
                              S.level - f.elevation(pumpDir)));
            return true;
        }
        ++tried;
    }
    return false;
}

// The pool and the pond at rest. S0: the water the pump asked for and never collected (one pass's) is back in the pond too,
// which takes 400 window ticks after the last stroke.
bool Rested(ScenarioCtx& c) {
    if (c.t < 15.0) return false;
    c.waitingForWall("the pump's uncollected water to go back");
    return !S.s0 || s0world::Active()->heldUm() == 0;
}

bool Place(ScenarioCtx& c, PartType t, Int3 at) { return BuildTool_Place(*c.body, *S.plot, { t, at, 0, 0 }, false); }

// diag #6256
void Probe(ScenarioCtx& c) {
    static int64_t lastTick = -1000000;
    static int lastStep = -1;
    const s0world::World* w = s0world::Active();
    if (!S.s0 || !w || !w->view().now) return;
    const int64_t tick = (int64_t)w->view().now->tick;
    if (c.stepIndex == lastStep && tick - lastTick < 200) return;
    lastStep = c.stepIndex;
    lastTick = tick;
    s0spot::Sample s;
    const bool q = s0world::Query(*c.body, S.intake, s);
    c.note(TextFormat("PROBE step %d c.t %.1f T %.1f tick %lld idle %d answered %d depth %.3f intakeH %.3f surf %.3f under %d pumpedMl %lld",
                      c.stepIndex, c.t, c.T, (long long)tick, (int)WorldIdle(), (int)q, q ? s.surfM - s.bedM : -1.0f,
                      q ? s.heightM : -1.0f, q ? s.surfM : -1.0f, q ? (int)s.underwater : -1, (long long)Waterworks_Stats().pumpedMl));
}

// diag #6256: the S0 column bed against the ground round the intake. All heights m over the region's floor.
void BedProbe(ScenarioCtx& c) {
    s0world::Wait();
    const s0world::World& w = *s0world::Active();
    const s0world::View v = w.view();
    const s0sites::Site* site = w.site();
    if (!v.now || !site || !site->window()) { c.note("BED no window/site"); return; }
    const PlanetField& f = *c.field;
    const TerrainDeltas* deltas = c.body->edits.get();
    const double fr = v.floorRadius, R = v.anchor.radius;
    const float FR = f.radius;
    const float up = Vector3DotProduct(S.intake, v.anchor.up);
    const double x = Vector3DotProduct(S.intake, v.anchor.east) / up * R + 0.5 * v.regionNx;
    const double y = Vector3DotProduct(S.intake, v.anchor.north) / up * R + 0.5 * v.regionNy;
    const int ci = (int)x, cj = (int)y;
    const double ih = std::sqrt((double)S.intake.x * S.intake.x + (double)S.intake.y * S.intake.y + (double)S.intake.z * S.intake.z) - fr;
    c.note(TextFormat("BED intake column (%d,%d) at frac %.3f %.3f, intake h %.4f (float %.4f), floorRadius %.3f fieldR %.1f", ci, cj,
                      x - ci, y - cj, ih, Vector3Length(S.intake) - v.floorRadius, fr, (double)FR));

    s0terrain::Rect rect;
    rect.frame = s0terrain::FrameAt(v.anchor.up);
    rect.i0 = ci - 1 - v.regionNx / 2;
    rect.j0 = cj - 1 - v.regionNy / 2;
    rect.nx = rect.ny = 4;
    rect.floorM = std::round(v.floorRadius - FR);
    rect.nz = v.layers;
    s0terrain::Table t;
    std::string why;
    const bool sampled = s0terrain::SampleGround(f, deltas, rect, t, &why, nullptr, 1);

    auto point = [&](const std::string name, Vector3 d, double px, double py) {
        const float elev = f.elevation(d, 0.0f);
        const double gen = (double)FR + elev - fr;
        PlanetField::Column3D c3 = f.terrain3DColumn(d, elev);
        c3.river = f.riverChannel(d);
        auto top = [&](auto solid) {
            double hi = gen + 6.0;
            if (solid(hi)) return -999.0;
            double lo = hi;
            while (lo > gen - 12.0 && !solid(lo)) { hi = lo; lo -= 0.05; }
            for (int k = 0; k < 14; ++k) { const double m = 0.5 * (lo + hi); (solid(m) ? lo : hi) = m; }
            return lo;
        };
        auto at = [&](double h) { return Vector3Scale(d, (float)(fr + h)); };
        const double s0d = top([&](double h) { return f.densityNoCaves(at(h), (float)(fr + h), elev, &c3) >= ISO_LEVEL; });
        const double col = top([&](double h) { return c.body->densityAt(at(h)) >= ISO_LEVEL; });
        // the drawn mesh: its 0.25 m lattice of densityOnMesh, trilinear, plus the edits
        const double lat = top([&](double h) {
            const Vector3 p = at(h);
            const double g[3] = { p.x / (double)kVoxelSize, p.y / (double)kVoxelSize, p.z / (double)kVoxelSize };
            double sum = 0;
            for (int n = 0; n < 8; ++n) {
                Vector3 q;
                double wgt = 1;
                float* qc[3] = { &q.x, &q.y, &q.z };
                for (int a = 0; a < 3; ++a) {
                    const double b = std::floor(g[a]), tt = g[a] - b;
                    const int bit = (n >> a) & 1;
                    *qc[a] = (float)((b + bit) * kVoxelSize);
                    wgt *= bit ? tt : 1.0 - tt;
                }
                sum += wgt * f.densityOnMesh(q, Vector3Length(q), true);
            }
            return sum + (deltas ? deltas->sample(p) : 0.0f) >= ISO_LEVEL;
        });
        const int i = (int)std::floor(px), j = (int)std::floor(py);
        const PlanetField::WaterSource ws = f.waterSourceAt(d);
        const float old = Fluid::SurfaceAbove(*c.body, at(ih), 5.0f);
        c.note(TextFormat("BED %s gen %.3f s0density %.3f collision %.3f meshLattice %.3f oldGenWater kind %d surf %.3f oldSimAboveIntakeH %.3f",
                          name.c_str(), gen, s0d, col, lat, (int)ws.kind, ws.kind ? (double)FR + ws.level - fr : -999.0, (double)old));
        (void)i; (void)j;
    };
    for (int dj = -1; dj <= 1; ++dj)
        for (int di = -1; di <= 1; ++di) {
            const int i = ci + di, j = cj + dj, wi = i - v.originX, wj = j - v.originY;
            const s0snap::Column& col = v.now->at(wi, wj);
            const size_t q = (size_t)(dj + 1) * 4 + (di + 1);
            c.note(TextFormat("BED column (%d,%d) d(%d,%d): snapBed %.4f solverBed %.4f siteGround %.4f sourceBed %.4f sourceTopNatural %.4f counted %.4f under %.4f waterDepth %.4f surf %.4f",
                              i, j, di, dj, col.bedM, (double)site->window()->bedUm(wi, wj) * 1e-6, (double)site->groundUm(i, j) * 1e-6,
                              sampled ? (double)t.bedUm[q] * 1e-6 : -999.0, sampled ? (double)t.naturalUm[q] * 1e-6 : -999.0,
                              (double)site->countedUm(i, j) * 1e-6, (double)site->underUm(i, j) * 1e-6, col.depthM, col.surfM));
            const double px = i + 0.5, py = j + 0.5;
            const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(v.anchor.up, (float)R),
                Vector3Add(Vector3Scale(v.anchor.east, (float)(px - 0.5 * v.regionNx)), Vector3Scale(v.anchor.north, (float)(py - 0.5 * v.regionNy)))));
            point(TextFormat("middle d(%d,%d)", di, dj), d, px, py);
        }
    point("INTAKE", Vector3Normalize(S.intake), x, y);
    for (int k = 0; k < 4; ++k) {
        const double px = ci + (k & 1), py = cj + (k >> 1);
        const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(v.anchor.up, (float)R),
            Vector3Add(Vector3Scale(v.anchor.east, (float)(px - 0.5 * v.regionNx)), Vector3Scale(v.anchor.north, (float)(py - 0.5 * v.regionNy)))));
        point(TextFormat("corner (+%d,+%d)", k & 1, k >> 1), d, px, py);
    }
}

bool Build(ScenarioCtx& c) {
    const PlanetField& f = *c.field;
    Vector3 pumpDir{}, out{};
    float reachM = 0;
    if (!c.check("a pond with a dry place beside it", Pick(c, pumpDir, out, reachM))) return false;
    const float base = S.level + 0.4f; // the pump's floor; its intake is 0.7 m under it, under the waterline
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    S.plot = c.body->plots->plotFor(Vector3Scale(pumpDir, f.radius + base), 0.0f, true, out); // plot z runs out from the pond
    if (!c.check("the pump placed", S.plot && Place(c, PartType::HandPump, { 0, 0, 0 }))) return false;
    S.pump = S.plot->partAt({ 0, 0, 0 });
    int maxZ = 0;
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(S.plot->parts[S.pump], fp);
    for (const auto& cell : fp) maxZ = std::max(maxZ, cell.first.z);

    const int z0 = maxZ + 1, zp = (int)std::lround(reachM / kPipeM);
    const Vector3 q = S.plot->toBody({ 0.5f * kPipeM, 0.0f, ((float)zp + 0.5f) * kPipeM });
    S.poolDir = Vector3Normalize(q);
    S.poolGround = f.elevation(S.poolDir);
    float top = base;
    for (int z = z0; z <= zp; ++z) top = std::max(top, f.elevation(Vector3Normalize(S.plot->toBody({ 0.25f, 0.0f, ((float)z + 0.5f) * kPipeM }))));
    const int high = (int)std::ceil((top + 0.6f - base) / kPipeM);
    const int low = (int)std::lround((S.poolGround - 0.8f - base) / kPipeM); // the outlet, in the pool
    ApplyTerrainEdit(*c.body, TerrainEdit{ Vector3Scale(S.poolDir, f.radius + S.poolGround - 0.3f), kPoolDigM, -1.0f, true }, EditCause::Test);
    bool ok = true;
    for (int y = 0; y <= high; ++y) ok = ok && Place(c, PartType::Pipe, { 0, y, z0 });
    for (int z = z0 + 1; z <= zp; ++z) ok = ok && Place(c, PartType::Pipe, { 0, high, z });
    for (int y = high - 1; y > low; --y) ok = ok && Place(c, PartType::Pipe, { 0, y, zp });
    ok = ok && Place(c, PartType::Outlet, { 0, low, zp });
    if (!c.check("the pipes and the outlet placed", ok, TextFormat("to cell z %d, up to %d, down to %d", zp, high, low))) return false;
    S.intake = S.plot->toBody({ 0.5f, -0.7f, 0.5f });
    S.poolLow = Vector3Scale(S.poolDir, f.radius + S.poolGround - 1.8f);
    Factory::Sync(c.world);
    return true;
}

void Look(ScenarioCtx& c) {
    const float R = c.field->radius;
    const Vector3 pool = Vector3Scale(S.poolDir, R + S.poolGround);
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(S.poolDir, S.pond));
    c.camera(Vector3Add(pool, Vector3Add(Vector3Scale(S.poolDir, 9.0f), Vector3Scale(side, 14.0f))),
             Vector3Scale(Vector3Normalize(Vector3Add(S.poolDir, S.intake)), R + S.level), S.poolDir);
}

// S0's water in the columns within radiusM of dir, um
int64_t Columns(const s0world::View& v, const s0sites::Site& site, Vector3 dir, float radiusM) {
    const float up = Vector3DotProduct(dir, v.anchor.up);
    const float x = Vector3DotProduct(dir, v.anchor.east) / up * v.anchor.radius + 0.5f * (float)v.regionNx;
    const float y = Vector3DotProduct(dir, v.anchor.north) / up * v.anchor.radius + 0.5f * (float)v.regionNy;
    int64_t sum = 0;
    for (int j = (int)(y - radiusM) - 1; j <= (int)(y + radiusM) + 1; ++j)
        for (int i = (int)(x - radiusM) - 1; i <= (int)(x + radiusM) + 1; ++i) {
            const float dx = (float)i + 0.5f - x, dy = (float)j + 0.5f - y;
            if (i < 0 || j < 0 || i >= v.regionNx || j >= v.regionNy || dx * dx + dy * dy > radiusM * radiusM) continue;
            sum += std::max<int64_t>(0, site.waterUm(i, j));
        }
    return sum;
}

// The old sim's water on the body, m^3: every published cell, added up as whole fill units. (Fluid::WaterAt adds its
// cube up in a float, which over this pond's 1500 m^3 is off by tens of litres.)
double OldWaterM3(uint64_t body) {
    int64_t units = 0;
    const WaterField::SnapshotPtr snap = WaterField::Current();
    for (const WaterField::Site& site : snap->sites) {
        if (site.body != body) continue;
        for (const auto& [key, brick] : *site.bricks)
            for (int i = 0; i < WaterField::kBrick3; ++i) {
                const uint8_t fl = brick->flags[i];
                if (WaterField::CellKind(fl) == 0 && !(fl & (WaterField::kSolid | WaterField::kSource))) units += brick->fill[i];
            }
    }
    return (double)units / 255.0 * (double)WaterField::CellVolume();
}

Sums Measure(ScenarioCtx& c) {
    Sums m;
    m.pumpedM3 = (double)Waterworks_Stats().pumpedMl * 1e-6;
    if (S.s0) {
        s0world::Wait();
        const s0world::World& w = *s0world::Active();
        const s0sites::Site& site = *w.site();
        const s0sites::Ledger l = site.ledger();
        m.totalUm = site.totalUm();
        m.naturalUm = l.generated + l.sourced - l.sunk - l.leftEdges - l.evaporated;
        m.poolUm = Columns(w.view(), site, S.poolDir, kPoolDigM + 1.5f);
        m.pondUm = Columns(w.view(), site, S.pond, S.wholeR) - m.poolUm;
        m.poolM3 = (double)m.poolUm * 1e-6;
        m.sourceM3 = (double)m.pondUm * 1e-6;
        c.check("S0 mass error 0", site.massErrorUm() == 0, std::to_string(site.massErrorUm()));
        c.check("nothing held outside the window", w.heldUm() == 0, std::to_string(w.heldUm()));
    } else {
        const Fluid::Ledger l = Fluid::GetLedger();
        m.taken = l.taken;
        m.takenFree = l.takenFree;
        m.poured = l.poured;
        m.dried = l.dried;
        m.spring = l.spring;
        const float R = c.field->radius;
        m.poolM3 = Fluid::WaterAt(*c.body, Vector3Scale(S.poolDir, R + S.poolGround - 1.0f), 3.0f);
        m.sourceM3 = OldWaterM3(c.body->id) - m.poolM3; // the pond, and whatever else is simulated (at rest)
    }
    c.note(TextFormat("pool %.6f m^3, source %.6f m^3, pumped %.6f m^3 so far", m.poolM3, m.sourceM3, m.pumpedM3));
    return m;
}

// Pumps until the pipes have taken `m3` since `from`
bool Pumped(ScenarioCtx& c, double from, double m3) {
    const double got = (double)Waterworks_Stats().pumpedMl * 1e-6 - from;
    c.waitingForWall(TextFormat("%.2f of %.2f m^3 pumped", got, m3));
    if (got >= m3) return true;
    Waterworks_HandPump(c.body->id, S.plot->id, S.pump, 1.0f);
    return false;
}

void Run(ScenarioDef& s, bool s0) {
    s.tags = { "factory", "machines", "water", "slow" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 800.0;
    s.record = false;
    if (s0) s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    else s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" } }; // films round the pool would dry between the measures
    s.step("the pump, pipes, outlet and pool by a pond", 120.0, [s0](ScenarioCtx& c) {
        c.waitingForWall("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        S.s0 = s0;
        terrainTool.creative = true;
        c.check("the switch is as the scenario says", s0world::Only() == s0 && s0world::Enabled() == s0);
        if (!Build(c)) { c.fail("no rig"); return true; }
        const Vector3 stand = Along(*c.field, S.poolDir, Vector3Normalize(Vector3CrossProduct(S.poolDir, S.pond)), 5.0f);
        player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(stand, c.field->radius + c.field->elevation(stand) + 2.0f)));
        player.flyMode = true;
        return true;
    });
    s.step(s0 ? "the S0 window holds the pond and the pool" : "the world built round the pond", 300.0, [](ScenarioCtx& c) {
        Look(c);
        Probe(c);
        c.waitingForWall("an idle world and, with S0, a window over both places");
        if (c.t < 3.0 || !WorldIdle()) return false;
        if (!S.s0) return true;
        const s0world::World* w = s0world::Active();
        s0spot::Sample a, b;
        if (!w || !w->view().now || w->view().now->tick < 40 || !s0world::Query(*c.body, S.intake, a) || !s0world::Query(*c.body, S.poolLow, b))
            return false;
        c.note(TextFormat("PROBE window ready: c.t %.2f T %.2f tick %lld depth %.3f intakeH %.3f surf %.3f under %d",
                          c.t, c.T, (long long)w->view().now->tick, a.surfM - a.bedM, a.heightM, a.surfM, (int)a.underwater));
        BedProbe(c);
        c.check("S0 owns this planet", s0world::Owns(*c.body));
        c.check("the intake is in S0's water", a.underwater, TextFormat("surface %.2f m, intake %.2f m over the floor", a.surfM, a.heightM));
        c.check("the pool is in the window, and dry", !b.underwater);
        return true;
    });
    s.step("priming: the first water through", 200.0, [](ScenarioCtx& c) {
        Look(c);
        Probe(c);
        return Pumped(c, 0.0, kPrimeM3);
    });
    s.step("settled: the first measure", 90.0, [](ScenarioCtx& c) {
        Look(c);
        Probe(c);
        if (!Rested(c)) return false;
        S.base = Measure(c);
        return true;
    });
    s.step("pumping into the pool", 300.0, [](ScenarioCtx& c) {
        Look(c);
        Probe(c);
        return Pumped(c, S.base.pumpedM3, kPumpM3);
    });
    s.step("the pool filled, the pond lost as much", 90.0, [](ScenarioCtx& c) {
        Look(c);
        Probe(c);
        if (!Rested(c)) return false;
        S.end = Measure(c);
        const Sums &a = S.base, &b = S.end;
        const double pumped = b.pumpedM3 - a.pumpedM3, filled = b.poolM3 - a.poolM3, lost = a.sourceM3 - b.sourceM3;
        c.note(TextFormat("RESULT pumped %.6f, pool %.6f -> %.6f (+%.6f), source %.6f -> %.6f (-%.6f), kept in the pipes %.6f m^3", pumped,
                          a.poolM3, b.poolM3, filled, a.sourceM3, b.sourceM3, lost, pumped - filled));
        c.gt("the pump took its water (m^3)", pumped, kPumpM3 - 0.001);
        c.gt("the pool filled (m^3)", filled, kPumpM3 - kPipesKeepM3);
        s0spot::Sample smp;
        const Vector3 floor = Vector3Scale(S.poolDir, c.field->radius + S.poolGround - 2.1f);
        if (S.s0) {
            const int64_t total = b.totalUm - a.totalUm, natural = b.naturalUm - a.naturalUm;
            const int64_t pool = b.poolUm - a.poolUm, pond = b.pondUm - a.pondUm;
            const int64_t took = (int64_t)std::llround(pumped * 1e6);
            c.note(TextFormat("RESULT S0 um: window total %+lld (rivers and evaporation %+lld), pool %+lld, pond %+lld, pumped %lld",
                              (long long)total, (long long)natural, (long long)pool, (long long)pond, (long long)took));
            const int64_t kept = took - pool;
            // below zero: the network's tank gave some of what it held at the first measure
            c.check("the pipes keep under 0.1 m^3", std::llabs(kept) <= (int64_t)(kPipesKeepM3 * 1e6), std::to_string(kept));
            c.check("exact: what left the window is what the pipes keep", total - natural == -kept,
                    std::to_string(total - natural + kept));
            c.near("the pond lost what the pump took (m^3)", -(double)pond * 1e-6, pumped, 0.01);
            const bool wet = s0world::Query(*c.body, floor, smp) && smp.surfM - smp.bedM > 0.05f;
            c.check("water in the pool", wet, TextFormat("depth %.3f m", smp.surfM - smp.bedM));
        } else {
            const double taken = b.taken - a.taken, free = b.takenFree - a.takenFree, poured = b.poured - a.poured;
            c.note(TextFormat("RESULT old ledger: taken %.6f, free %.6f, poured %.6f, dried %.6f, spring %.6f m^3", taken, free, poured,
                              b.dried - a.dried, b.spring - a.spring));
            c.check("none of it from an endless source", free == 0.0, std::to_string(free));
            c.check("the pipes keep under 0.1 m^3", taken - poured >= -1e-9 && taken - poured <= kPipesKeepM3, std::to_string(taken - poured));
            c.near("the ledger poured what the pool gained (m^3)", filled, poured, 0.01);
            c.near("the pond lost what the pump took (m^3)", lost, taken, 0.01);
            c.check("water in the pool", Fluid::Wet(*c.body, floor));
        }
        return true;
    });
}

} // namespace

SCENARIO("factory/pump-pool") { Run(s, false); }
SCENARIO("factory/pump-pool-s0") { Run(s, true); }
