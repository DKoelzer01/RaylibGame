// fluid/displaced (#3394): ground added into a pond pushes its water into the cells beside and above; it is not destroyed (user,
// 2026-12-09: "Displaced into neighboring cells"). In the sandbox, the closed 2 x 2 m pen of fluid/mass-ledger holds 1.9 m^3
// (about 0.47 m deep). Once it rests, a 1 x 1 x 0.5 m block of stone-brick cubes is built in the middle of the water (parts are
// ground for water, #391: the cells under it are reclassified and keep their fill). The block's footprint held ~0.47 m^3: the
// pool's volume must stay (the walls are 1 m high, so there is room), and the level must rise by that water over the rest of
// the pen (0.47 m^3 over 3 m^2 = 0.16 m). Before #3394 the 0.47 m^3 was destroyed and the level did not rise.
// Evaporation is off (RAYLIBGAME_FLUID_NOEVAP=1).
#include "scenario.h"
#include "fluid.h"
#include "plots.h"
#include "player.h"
#include "buildtool.h"
#include "voxel.h"
#include "world.h"
#include "s0_water_helper.h"
#include "terraintool.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <memory>

namespace {
constexpr int kFloor = 8; // floor cells across (4 m)
constexpr int kPen = 5;   // the pen's walls at cells 0 and kPen (inside: 1..kPen-1, 2 m)
struct State {
    Plot* plot = nullptr;
    Int3 base{};
    double v0 = 0.0, v1 = 0.0, level0 = 0.0, level1 = 0.0;
    Fluid::Ledger l0{}, l1{};
    bool placed = false;
    int cubes = 0;
    Vector3 at(float x, float y, float z) const { return plot->toBody({ x, y, z }); } // plot metres -> body-local
    float floorTop() const { return (base.y + 1) * kCellSize; }
    float cell(int c, int b) const { return (b + c + 0.5f) * kCellSize; } // a pen cell's centre (plot metres)
    // The fastest current the mesher draws over the pen's four corner cells (#3417), m/s: the solver's own, published by CPU and
    // GPU alike; -1 when a cell has none (the mesher would then estimate it from the slope).
    float drawnCurrent(const Planetoid& body) const {
        float worst = 0.0f;
        for (int a = 0; a < 2; ++a)
            for (int b = 0; b < 2; ++b) {
                const int ca = a ? kPen - 1 : 1, cb = b ? kPen - 1 : 1;
                const float v = Fluid::DrawnCurrentAt(body, at(cell(ca, base.x), floorTop() + 0.1f, cell(cb, base.z)));
                if (v < 0.0f) return -1.0f;
                worst = std::max(worst, v);
            }
        return worst;
    }
    double slosh = 0.0; // the fastest drawn current over the pool while it sloshes after the block (first 3 s)
    // The water surface over the pen's corner cell (1, 1), away from the block: metres over the floor.
    double level(const Planetoid& body) const {
        const float h = Fluid::SurfaceAbove(body, at(cell(1, base.x), floorTop() + 0.1f, cell(1, base.z)), 1.5f);
        return h < 0.0f ? -1.0 : (double)h;
    }
} S;

void Build(ScenarioDef& s) {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 180.0;
    s.step("build the closed pen", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        S.plot = c.body->plots->plotFor(feet, 0.0f, true);
        S.base = S.plot->cellAt(S.plot->toPlot(feet));
        S.base.x += 4; S.base.y += 2; S.base.z -= kFloor / 2 + 3; // ahead of the player, 1 m up (clear of the ground)
        const uint8_t mat = (uint8_t)std::max(0, BuildMaterialForItem("stone_brick"));
        int placed = 0, want = 0;
        auto put = [&](int x, int y, int z) { ++want; placed += S.plot->place(Part{ PartType::Cube, { S.base.x + x, S.base.y + y, S.base.z + z }, 0, mat }) >= 0; };
        for (int x = 0; x < kFloor; ++x)
            for (int z = 0; z < kFloor; ++z) put(x, 0, z);
        for (int y = 1; y <= 2; ++y)
            for (int i = 0; i <= kPen; ++i) {
                put(i, y, 0); put(i, y, kPen);
                if (i > 0 && i < kPen) { put(0, y, i); put(kPen, y, i); }
            }
        c.eq("cubes placed", placed, want);
        const float mid = S.cell(kPen / 2, S.base.x) + 0.25f, midz = S.cell(kPen / 2, S.base.z) + 0.25f;
        c.camera(S.at(mid + 2.5f, S.floorTop() + 3.0f, midz + 2.5f), S.at(mid, S.floorTop(), midz), Vector3Normalize(Vector3Subtract(S.at(0, 1, 0), S.at(0, 0, 0))));
        return true;
    });
    s.step("pour 1.9 m^3 into a corner and let it rest", 60.0, [](ScenarioCtx& c) {
        static double nextPour = 0.0;
        if (c.t < 0.1) nextPour = 0.0;
        // The 1e-6 s: nextPour lands exactly on a frame (6 frames after the last pour) and `>=` on it is decided by rounding,
        // which made the pours come every 6 or 7 frames (#3427).
        if (c.t >= nextPour - 1e-6 && c.t < 4.0) { // gently: 0.05 m^3 every 0.1 s (2 m^3), so the pen is not sloshing when the block goes in
            nextPour = c.t + 0.1;
            Fluid::Pour(*c.body, S.at(S.cell(1, S.base.x), S.floorTop() + 0.6f, S.cell(1, S.base.z)), 0.05f);
        }
        return c.t > 24.0;
    });
    s.step("build the block in the water, let the level settle", 60.0, [](ScenarioCtx& c) {
        if (!S.placed) {
            S.placed = true;
            c.cue(); // --record-start finds the moment the block goes in
            S.v0 = Fluid::GetStats().volume; S.l0 = Fluid::GetLedger(); S.level0 = S.level(*c.body);
            const uint8_t mat = (uint8_t)std::max(0, BuildMaterialForItem("stone_brick"));
            for (int x = 2; x <= 3; ++x)
                for (int z = 2; z <= 3; ++z)
                    S.cubes += S.plot->place(Part{ PartType::Cube, { S.base.x + x, S.base.y + 1, S.base.z + z }, 0, mat }) >= 0;
        }
        if (c.t < 3.0) S.slosh = std::max(S.slosh, (double)S.drawnCurrent(*c.body));
        return c.t > 12.0;
    });
    s.step("report", 1.0, [](ScenarioCtx& c) {
        S.v1 = Fluid::GetStats().volume; S.l1 = Fluid::GetLedger(); S.level1 = S.level(*c.body);
        const double displaced = S.l1.displaced - S.l0.displaced;
        c.note(TextFormat("volume %.4f -> %.4f m^3, ledger displaced %.4f m^3, level %.3f -> %.3f m (%d cubes)", S.v0, S.v1, displaced, S.level0, S.level1, S.cubes));
        c.metric("volume before", S.v0, "m^3", false);
        c.metric("volume after", S.v1, "m^3", false);
        c.metric("level rise", S.level1 - S.level0, "m", false);
        c.eq("block cubes placed", S.cubes, 4);
        c.gt("water in the pen before", S.v0, 1.5);
        c.gt("positive control: the level was measured", S.level0, 0.2);
        c.lt("volume after + displaced equals the volume before (0.01 m^3)", std::fabs(S.v1 + displaced - S.v0), 0.01);
        c.lt("nothing was displaced out of the pen (room above)", displaced, 0.01);
        c.gt("the level rose over the block (m)", S.level1 - S.level0, 0.08);
        // The drawn current (#3417, #3418): the solver's, in CPU and GPU lockstep alike (a slope estimate drew a sloshing
        // pool as a ~2 m/s river with foam). It is real while the water sloshes and ~0 once it rests.
        const float rest = S.drawnCurrent(*c.body);
        c.metric("drawn current while sloshing (first 3 s)", S.slosh, "m/s", false);
        c.metric("drawn current at rest", rest, "m/s", false);
        c.gt("the solver's current is published over the pool (-1: none)", rest, -0.5);
        c.lt("a closed pool draws no river current once it rests (m/s, GUESS bound)", rest, 0.1);
        c.lt("and a sloshing one stays under water.fs's foam threshold (m/s; measured 0.66 GPU, 0.68 CPU)", S.slosh, 1.0);
        return true;
    });
}
}

SCENARIO("fluid/displaced") { s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" } }; Build(s); }

// fluid/displaced-s0 (#5854): the same rule under "S0 only", on a planet: a pool dug into flat dry ground, filled by
// pouring, then a 1 x 1 x 0.5 m block of 4 cubes placed under its surface and taken out again. S0 is columns of 1 m^2, so
// the rise expected is the block's volume above the columns' beds and under the surface (read from S0 before placing) over
// the pool's wet columns. No water may be made or lost: the window's account (totalUm + heldUm, less what rivers, springs
// and evaporation did) changes by what was poured and by nothing else.
namespace {
constexpr float kBowlM = 2.5f, kBowlUpM = -0.5f; // the carve's radius and its centre over the generator's ground
constexpr double kPourM3 = 10.0;
constexpr int64_t kWetUm = 50000;               // a pool column holds over 5 cm (of 1 m^2); thinner is a film
constexpr float kReadM = 4.0f;                  // columns read round the pool's middle
constexpr double kRiseTol = 0.25;               // of the expected rise

struct Read {
    double poolM3 = 0, level = 0, spread = 0; // level: the mean surface over the pool's columns
    int wet = 0;
    float fastest = 0;                        // the fastest current at mid-depth over those columns, m/s
    std::vector<Vector3> mids;                // each pool column's point at mid-depth, body-local
    int64_t accountUm = 0, naturalUm = 0;
};

struct S0State {
    Plot* plot = nullptr;
    Vector3 dir{};
    float ground = 0;
    Int3 lo{};                                  // the block's first cell
    double pouredUm = 0, expectedM3 = 0, slosh = 0, lastLevel = -1, lastAt = 0;
    int cubes = 0, sloshReads = 0, sloshMissed = 0;
    Read dry, full, in, out;
    bool placed = false;
} D;

Vector3 Near(const PlanetField& f, Vector3 from, float eastM, float northM) {
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(from, fabsf(from.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, from);
    return Vector3Normalize(Vector3Add(Vector3Scale(from, f.radius), Vector3Add(Vector3Scale(t1, eastM), Vector3Scale(t2, northM))));
}

bool FlatDry(const PlanetField& f, Vector3 q) {
    float lo = 1e9f, hi = -1e9f;
    for (float x = -5.0f; x <= 5.0f; x += 1.0f)
        for (float y = -5.0f; y <= 5.0f; y += 1.0f) {
            const Vector3 p = Near(f, q, x, y);
            if (f.waterSourceAt(p).kind) return false;
            lo = std::min(lo, f.elevation(p));
            hi = std::max(hi, f.elevation(p));
        }
    return hi - lo < 0.5f;
}

// S0's columns round the pool. A column of the disc that the site has never visited (or that is out of the region) fails,
// dry or wet; with water, so does a wet column that does not answer a query.
Read Measure(ScenarioCtx& c) {
    s0world::Wait();
    Read m;
    const s0world::World* w = s0world::Active();
    const s0sites::Site* site = w ? w->site() : nullptr;
    if (!c.check("S0 has a site to read", site != nullptr)) return m;
    const s0sites::Ledger l = site->ledger();
    m.naturalUm = l.generated + l.sourced - l.sunk - l.leftEdges - l.evaporated;
    m.accountUm = site->totalUm() + w->heldUm() - m.naturalUm;
    c.check("S0 mass error 0", site->massErrorUm() == 0, std::to_string(site->massErrorUm()));
    const s0world::View v = w->view();
    const float R = c.field->radius;
    const float up = Vector3DotProduct(D.dir, v.anchor.up);
    const float x = Vector3DotProduct(D.dir, v.anchor.east) / up * v.anchor.radius + 0.5f * (float)v.regionNx;
    const float y = Vector3DotProduct(D.dir, v.anchor.north) / up * v.anchor.radius + 0.5f * (float)v.regionNy;
    double lo = 1e9, hi = -1e9, sum = 0;
    int unanswered = 0, unread = 0;
    for (int j = (int)(y - kReadM) - 1; j <= (int)(y + kReadM) + 1; ++j)
        for (int i = (int)(x - kReadM) - 1; i <= (int)(x + kReadM) + 1; ++i) {
            const float dx = (float)i + 0.5f - x, dy = (float)j + 0.5f - y;
            if (dx * dx + dy * dy > kReadM * kReadM) continue;
            const int64_t um = i < 0 || j < 0 || i >= v.regionNx || j >= v.regionNy ? -1 : site->waterUm(i, j);
            if (um < 0) { ++unread; continue; } // -1: no answer, not "dry"
            m.poolM3 += (double)um * 1e-6;
            if (um <= kWetUm) continue;
            ++m.wet;
            const Vector3 col = Vector3Normalize(Vector3Add(v.anchor.up, Vector3Add(
                Vector3Scale(v.anchor.east, ((float)i + 0.5f - 0.5f * (float)v.regionNx) / v.anchor.radius),
                Vector3Scale(v.anchor.north, ((float)j + 0.5f - 0.5f * (float)v.regionNy) / v.anchor.radius))));
            const Vector3 at = Vector3Scale(col, R + D.ground);
            s0spot::Sample s;
            if (!s0world::Query(*c.body, at, s) || std::isnan(s.surfM)) { ++unanswered; continue; }
            sum += s.surfM;
            lo = std::min(lo, (double)s.surfM);
            hi = std::max(hi, (double)s.surfM);
            s0spot::Sample mid;
            const Vector3 half = Vector3Scale(col, R + D.ground - (s.heightM - 0.5f * (s.bedM + s.surfM)));
            if (s0world::Query(*c.body, half, mid) && mid.underwater) m.fastest = std::max(m.fastest, Vector3Length(mid.velocity));
            else ++unanswered;
            m.mids.push_back(half);
        }
    c.check("every column of the pool's disc is answered", unread == 0, std::to_string(unread));
    c.check("every pool column read answers", unanswered == 0, std::to_string(unanswered));
    if (m.wet) { m.level = sum / m.wet; m.spread = hi - lo; }
    c.note(TextFormat("columns: %d in the pool, %.6f m^3, level %.4f m (spread %.4f), current %.4f m/s, account %lld um, natural %lld um",
                      m.wet, m.poolM3, m.level, m.spread, m.fastest, (long long)m.accountUm, (long long)m.naturalUm));
    return m;
}

// At rest: nothing held outside the window, the surface flat (5 mm) and its mean still (0.5 mm over 3 s), 15 s or more
// into the step. Restill() before each step that waits: nothing read in an earlier one counts.
void Restill() { D.lastLevel = -1; D.lastAt = 12.0; }

bool Still(ScenarioCtx& c) {
    c.waitingFor("the pool's level to stand still");
    if (c.t < D.lastAt) return false;
    D.lastAt = c.t + 3.0;
    const Read m = Measure(c);
    const bool still = D.lastLevel >= 0 && m.wet > 0 && m.spread < 0.005 && std::fabs(m.level - D.lastLevel) < 0.0005 &&
                       s0world::Active()->heldUm() == 0 && s0world::Active()->waitingBlocks() == 0;
    D.lastLevel = m.level;
    return still;
}

// The block's volume over the columns' beds and under the level `level`, by S0's own beds; and whether it is all under water.
double Submerged(ScenarioCtx& c, double level, double& topOver) {
    constexpr int kN = 20;
    const float y0 = (float)D.lo.y * kCellSize, y1 = y0 + kCellSize;
    double sum = 0;
    topOver = -1e9;
    int unanswered = 0;
    for (int a = 0; a < kN; ++a)
        for (int b = 0; b < kN; ++b) {
            const float px = (float)D.lo.x * kCellSize + ((float)a + 0.5f) / kN, pz = (float)D.lo.z * kCellSize + ((float)b + 0.5f) / kN;
            s0spot::Sample s;
            if (!s0world::Query(*c.body, D.plot->toBody({ px, y1, pz }), s)) { ++unanswered; continue; }
            topOver = std::max(topOver, (double)s.heightM - level);
            const double z0 = s.heightM - kCellSize;
            // (#6092, swe::GroundTopUm) a part less than 0.25 m over the bed stands on it: the gap under it is filled
            const double from = z0 < s.bedM + 0.25 ? (double)s.bedM : z0;
            sum += std::max(0.0, std::min((double)s.heightM, level) - from) / (kN * kN);
        }
    c.check("S0 answers over the block's footprint", unanswered == 0, std::to_string(unanswered));
    return sum;
}

void BuildS0(ScenarioDef& s) {
    s.tags = { "fluid", "water", "slow" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 850.0;
    s.record = false;
    s.step("dig a pool in flat dry ground", 120.0, [](ScenarioCtx& c) {
        c.waitingForWall("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        D = S0State{};
        c.check("S0 only is on", s0world::Only() && s0world::Enabled());
        const PlanetField& f = *c.field;
        bool found = false;
        for (float d = 8.0f; d <= 80.0f && !found; d += 4.0f)
            for (int k = 0; k < 16 && !found; ++k) {
                const float a = 2.0f * PI * (float)k / 16.0f;
                D.dir = Near(f, c.spawnDirLocal(), d * cosf(a), d * sinf(a));
                found = FlatDry(f, D.dir);
            }
        if (!c.check("flat dry ground near the spawn", found)) { c.fail("no site"); return true; }
        D.ground = f.elevation(D.dir);
        ApplyTerrainEdit(*c.body, TerrainEdit{ Vector3Scale(D.dir, f.radius + D.ground + kBowlUpM), kBowlM, -1.0f, true }, EditCause::Test);
        const Vector3 stand = Near(f, D.dir, 7.0f, 0.0f);
        player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(stand, f.radius + f.elevation(stand) + 2.0f)));
        player.flyMode = true;
        return true;
    });
    s.step("the S0 window stands over the pool, dry", 300.0, [](ScenarioCtx& c) {
        c.camera(Vector3Scale(Near(*c.field, D.dir, 6.0f, 0.0f), c.field->radius + D.ground + 5.0f),
                 Vector3Scale(D.dir, c.field->radius + D.ground - 1.0f), D.dir);
        c.waitingForWall("an idle world and a window over the pool");
        if (c.t < 8.0 || !WorldIdle()) return false;
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now || w->view().now->tick < 40) return false;
        c.check("S0 owns this planet", s0world::Owns(*c.body));
        D.dry = Measure(c);
        c.check("the pool is dry before pouring", D.dry.poolM3 < 0.001, std::to_string(D.dry.poolM3));
        return true;
    });
    s.step("pour 10 m^3 into the pool", 120.0, [](ScenarioCtx& c) {
        static double nextPour = 0.0;
        if (c.t < 0.1) nextPour = 0.0;
        if (D.pouredUm < kPourM3 * 1e6 - 0.5 && c.t >= nextPour) {
            nextPour = c.t + 0.1;
            const float m3 = s0water::Pour(*c.body, Vector3Scale(D.dir, c.field->radius + D.ground), 0.2f);
            if (!c.check("the pour is answered", m3 >= 0.0f)) { c.fail("pour refused"); return true; }
            D.pouredUm += std::llround((double)m3 * 1e6);
        }
        c.waitingFor(TextFormat("%.2f of %.0f m^3 poured", D.pouredUm * 1e-6, kPourM3));
        if (D.pouredUm < kPourM3 * 1e6 - 0.5) return false;
        Restill();
        return true;
    });
    s.step("the poured water rests", 240.0, [](ScenarioCtx& c) {
        if (!Still(c)) return false;
        D.full = Measure(c);
        const double gained = (double)(D.full.accountUm - D.dry.accountUm);
        c.check("the account gained exactly what was poured", std::llabs(D.full.accountUm - D.dry.accountUm - std::llround(D.pouredUm)) == 0,
                TextFormat("gained %.0f um, poured %.0f um", gained, D.pouredUm));
        c.near("the pool holds the poured water (m^3)", D.full.poolM3, D.pouredUm * 1e-6, 0.05);
        return true;
    });
    s.step("place 4 cubes under the surface", 60.0, [](ScenarioCtx& c) {
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        // S0's own bed in the pool's middle
        const Vector3 over = Vector3Scale(D.dir, c.field->radius + D.ground);
        s0spot::Sample centre;
        if (!c.check("S0 answers in the pool's middle", s0world::Query(*c.body, over, centre))) { c.fail("no answer"); return true; }
        const float floorR = Vector3Length(over) - (centre.heightM - centre.bedM);
        const Vector3 bottom = Vector3Scale(D.dir, floorR);
        c.note(TextFormat("pool bed %.4f m over the window's floor, water %.4f m deep, the generator's ground %.4f", centre.bedM,
                          D.full.level - centre.bedM, centre.heightM));
        D.plot = c.body->plots->plotFor(bottom, 0.0f, true);
        if (!c.check("a plot at the pool's floor", D.plot != nullptr)) { c.fail("no plot"); return true; }
        const Int3 at = D.plot->cellAt(D.plot->toPlot(Vector3Scale(D.dir, floorR + 0.25f)));
        D.lo = { at.x - 1, at.y, at.z - 1 };
        double topOver = 0;
        D.expectedM3 = Submerged(c, D.full.level, topOver);
        c.check("the block is wholly under the surface", topOver < -0.1, TextFormat("top %.3f m over it", topOver));
        c.gt("positive control: the block takes room from the water (m^3)", D.expectedM3, 0.25);
        const uint8_t mat = (uint8_t)std::max(0, BuildMaterialForItem("stone_brick"));
        for (int x = 0; x < 2; ++x)
            for (int z = 0; z < 2; ++z)
                D.cubes += D.plot->place(Part{ PartType::Cube, { D.lo.x + x, D.lo.y, D.lo.z + z }, 0, mat }) >= 0;
        c.eq("block cubes placed", D.cubes, 4);
        Restill();
        c.cue();
        return true;
    });
    s.step("the level settles over the block", 240.0, [](ScenarioCtx& c) {
        if (c.t < 3.0) { // the current while the water sloshes
            for (const Vector3& p : D.full.mids) {
                s0spot::Sample smp;
                if (s0world::Query(*c.body, p, smp) && smp.underwater) {
                    D.slosh = std::max(D.slosh, (double)Vector3Length(smp.velocity));
                    ++D.sloshReads;
                } else ++D.sloshMissed;
            }
            return false;
        }
        if (!Still(c)) return false;
        D.in = Measure(c);
        const double area = 0.5 * (D.full.wet + D.in.wet); // 1 m^2 a column
        const double rise = D.in.level - D.full.level, want = D.expectedM3 / area;
        c.note(TextFormat("RESULT block: %.4f m^3 under water, %.1f m^2 pool, rise %.4f m, expected %.4f m (+-%.0f%%), slosh %.4f m/s",
                          D.expectedM3, area, rise, want, kRiseTol * 100.0, D.slosh));
        c.metric("level rise", rise, "m", false);
        c.metric("level rise expected", want, "m", false);
        c.near("the level rose by the block's water over the pool (m)", rise, want, kRiseTol * want);
        c.check("placing moved no water in or out of the account", D.in.accountUm == D.full.accountUm,
                std::to_string(D.in.accountUm - D.full.accountUm));
        c.near("the pool's columns still hold it (m^3)", D.in.poolM3, D.full.poolM3, 0.01);
        c.check("the current is read while sloshing", D.sloshReads > 0 && D.sloshMissed == 0,
                TextFormat("%d read, %d unanswered", D.sloshReads, D.sloshMissed));
        c.lt("a closed pool draws no river current once it rests (m/s)", D.in.fastest, 0.1);
        c.lt("and a sloshing one stays under water.fs's foam threshold (m/s)", D.slosh, 1.0);
        return true;
    });
    s.step("take the block out, the level comes back", 240.0, [](ScenarioCtx& c) {
        if (!D.placed) {
            D.placed = true;
            int removed = 0;
            for (int x = 0; x < 2; ++x)
                for (int z = 0; z < 2; ++z) {
                    const int part = D.plot->partAt({ D.lo.x + x, D.lo.y, D.lo.z + z });
                    removed += part >= 0 && D.plot->remove(part);
                }
            c.eq("block cubes removed", removed, 4);
            Restill();
        }
        if (!Still(c)) return false;
        D.out = Measure(c);
        const double want = D.expectedM3 / (0.5 * (D.full.wet + D.in.wet));
        c.note(TextFormat("RESULT removed: level %.4f -> %.4f -> %.4f m", D.full.level, D.in.level, D.out.level));
        c.near("the level is back (m)", D.out.level, D.full.level, kRiseTol * want);
        c.check("removing moved no water in or out of the account", D.out.accountUm == D.full.accountUm,
                std::to_string(D.out.accountUm - D.full.accountUm));
        c.near("the pool's columns still hold it (m^3)", D.out.poolM3, D.full.poolM3, 0.01);
        return true;
    });
}
} // namespace

SCENARIO("fluid/displaced-s0") { s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } }; BuildS0(s); }
