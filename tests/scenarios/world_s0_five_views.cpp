// world/s0-five-views (#5854): five close player's-eye views of S0 water in one planet run: (1) a film on placed floor
// blocks, (2) water held by a diagonal wall seen from the dry side, (4) a film on bare ground from above, (5) a narrow
// running stream from a source on a slope (four shots, 0.3 s apart), (3) a shoreline in a walled pool on a gentle bank,
// the camera on the waterline. Views 1, 4, 5 and 3 have the same picture before the pour, and print the drawn water
// height minus the drawn ground height from s0surface::Build's mesh. After view 1 the same floor gets 5 cm (over the
// 2 cm draw threshold). Water is poured with s0world (Fluid::Pour does nothing where S0 owns the planet, and it runs S0
// only: without that a window with no water refuses a pour). Each view prints the depth S0 has there and checks it; how
// it looks is for a person.
#include "scenario.h"
#include "player.h"
#include "plots.h"
#include "buildtool.h"
#include "fluid.h"
#include "fallstrands.h"
#include "rivers.h"
#include "s0surface.h"
#include "s0spot.h"
#include "s0world.h"
#include "voxel.h"
#include "weather.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <set>
#include <string>
#include <vector>

namespace {

constexpr float kFilmLo = 0.005f, kFilmHi = 0.03f, kFilmAim = 0.008f;

struct Spot { Vector3 local{}; float over = 0; }; // a point to sample or pour at; over: m above the surface it stands on

struct State {
    Vector3 up{}, east{}, north{}; // body-local, at the spawn
    Plot* plot = nullptr;
    std::vector<Spot> pours, open, dry;
    Vector3 eye{}, target{};
    double nextPour = 0.0, ready = -1.0;
    uint64_t who = 100;
    int poured = 0, shots = 0, source = -1;
    double shotAt = 0.0;
    int made = 0; // the view whose scene is set up
    float floorY = 0; // view 1: the floor blocks' top, plot metres
    Vector3 head{};   // view 5: where the source goes
    std::vector<std::pair<int, int>> used; // spots taken, m east and north of the spawn
};

Vector3 DirXY(const State& st, const PlanetField& f, float x, float y) {
    return Vector3Normalize(Vector3Add(st.up, Vector3Add(Vector3Scale(st.east, x / f.radius), Vector3Scale(st.north, y / f.radius))));
}
// Height over sea level of the drawn ground (what S0's beds are sampled from): it lies up to some dm off elevation()
float Surface(const ScenarioCtx& c, Vector3 d, float step = 0.02f) {
    const float e = c.field->elevation(d);
    float h = e + 3.0f;
    while (h > e - 3.0f && !s0world::World::GroundAt(*c.body, Vector3Scale(d, c.field->radius + h))) h -= step;
    return h;
}
Vector3 OnDir(const ScenarioCtx& c, Vector3 d, float over) { return Vector3Scale(d, c.field->radius + Surface(c, d) + over); }
Vector3 Ground(const ScenarioCtx& c, const State& st, float x, float y, float over) { return OnDir(c, DirXY(st, *c.field, x, y), over); }

bool DryLand(const PlanetField& f, Vector3 d) {
    const PlanetField::WaterSource ws = f.waterSourceAt(d);
    return ws.kind == 0 || f.elevation(d) > ws.level + 0.5f;
}

// The spot nearest the spawn (m east, north) on dry land, at least 20 m from those taken, whose ground over a square of
// half `half` rises (max - min) / (2 half) within [lo, hi]; with hi 0 the flattest.
bool FindSpot(State& st, const PlanetField& f, float half, float lo, float hi, int& outX, int& outY) {
    float best = 1e9f;
    for (int ring = 8; ring <= 120; ring += 4) {
        for (int x = -ring; x <= ring; x += 4)
            for (int y = -ring; y <= ring; y += 4) {
                if (std::max(std::abs(x), std::abs(y)) != ring) continue;
                bool taken = false;
                for (const auto& u : st.used) taken = taken || std::hypot((float)(x - u.first), (float)(y - u.second)) < 20.0f;
                if (taken) continue;
                float mn = 1e9f, mx = -1e9f;
                bool dry = true;
                for (float a = -half; a <= half + 0.01f; a += half / 4)
                    for (float b = -half; b <= half + 0.01f; b += half / 4) {
                        const Vector3 d = DirXY(st, f, x + a, y + b);
                        const float h = f.elevation(d);
                        mn = std::min(mn, h);
                        mx = std::max(mx, h);
                        dry = dry && DryLand(f, d);
                    }
                if (!dry) continue;
                const float grade = (mx - mn) / (2 * half);
                if (hi > 0 && grade >= lo && grade <= hi) { outX = x; outY = y; st.used.push_back({ x, y }); return true; }
                if (hi <= 0 && grade < best) { best = grade; outX = x; outY = y; }
            }
        if (hi <= 0 && ring >= 48) break;
    }
    if (hi > 0) return false;
    st.used.push_back({ outX, outY });
    return true;
}

void Look(ScenarioCtx& c, const State& st, Vector3 eye, Vector3 target) {
    gScenarioCamera = true;
    c.camera(eye, target, Vector3Normalize(eye));
}

// S0's depth at a spot; false: no answer, or the spot's ground is not the column's (a wall raised it)
bool DepthAt(ScenarioCtx& c, const Spot& p, float slack, float& depth, float* speed = nullptr) {
    s0spot::Sample s;
    if (!s0world::Query(*c.body, p.local, s) || std::fabs(s.heightM - s.bedM - p.over) > slack) return false;
    depth = std::isnan(s.surfM) ? 0.0f : std::max(0.0f, s.surfM - s.bedM);
    if (speed) {
        *speed = 0.0f;
        if (depth > 0.002f) { // the velocity is told only under the water
            const Vector3 in = Vector3Subtract(p.local, Vector3Scale(Vector3Normalize(p.local), s.heightM - s.bedM - 0.5f * depth));
            s0spot::Sample w;
            if (s0world::Query(*c.body, in, w) && w.underwater) *speed = Vector3Length(w.velocity);
        }
    }
    return true;
}

struct Depths { int n = 0; float lo = 0, mid = 0, hi = 0; };
Depths Measure(ScenarioCtx& c, const std::vector<Spot>& at, float slack) {
    std::vector<float> d;
    for (const Spot& p : at)
        if (float v = 0; DepthAt(c, p, slack, v)) d.push_back(v);
    Depths out;
    out.n = (int)d.size();
    if (d.empty()) return out;
    std::sort(d.begin(), d.end());
    out.lo = d.front();
    out.mid = d[d.size() / 2];
    out.hi = d.back();
    return out;
}

// Where the sample points stand against S0's columns (the first few): what "no answer" means
void Where(ScenarioCtx& c, const State& st, const char* view) {
    for (size_t i = 0; i < st.open.size() && i < 4; ++i) {
        const Spot& p = st.open[i];
        s0spot::Sample s;
        const bool ok = s0world::Query(*c.body, p.local, s);
        const Vector3 at = c.body->toLocalD(player.position).toFloat();
        std::printf("view %s point %zu: answered %d, above bed %.3f m (meant %.2f), surf-bed %.4f, gap %d, poured %d, %.1f m from the player\n",
                    view, i, ok, ok ? s.heightM - s.bedM : 0.0f, p.over, ok ? s.surfM - s.bedM : 0.0f,
                    (int)s0world::GapAt(*c.body, p.local), st.poured, Vector3Distance(at, p.local));
    }
}

void Print(const char* view, const Depths& d, size_t of) {
    std::printf("view %s: depth median %.4f m (min %.4f, max %.4f) over %d of %zu sample points\n", view, d.mid, d.lo, d.hi, d.n, of);
}

// The window's CPU mesh as the pass builds it now, sampled at the middle of each spot's 1 m column: the drawn water height
// minus the ground the mesh is built on (the site's groundUm: no placed parts) and minus the surface seen there (the voxel
// ground; with `floor` the floor blocks' top). A column with no water in the mesh says what the same formula would give:
// under s0surface::kMinDepthM nothing is drawn.
void Drawn(ScenarioCtx& c, const State& st, const char* view, const std::vector<Spot>& at, bool floor = false) {
    const s0world::World* w = s0world::Active();
    const s0world::View v = w ? w->view() : s0world::View{};
    if (!v.now || !v.groundUm || v.groundUm->size() != v.now->col.size()) {
        std::printf("view %s drawn: no window or no drawn ground\n", view);
        return;
    }
    s0snap::Snapshot snap;
    s0surface::FillWindow(v, snap);
    const std::vector<uint8_t> covered = s0surface::Covered(v.loaded, snap.nx, snap.ny);
    fallstrands::Landed landed;
    const auto sheets = fallstrands::Build(snap, *v.groundUm, landed, &covered);
    const s0surface::Mesh m = s0surface::Build(snap, *v.groundUm, &covered, &sheets, v.originX, v.originY);
    s0surface::Source src;
    src.radius = v.anchor.radius;
    src.floorRadius = v.floorRadius;
    src.east = v.anchor.east;
    src.north = v.anchor.north;
    src.up = v.anchor.up;
    src.originX = ((double)v.originX - 0.5 * v.regionNx) * snap.cellM;
    src.originY = ((double)v.originY - 0.5 * v.regionNy) * snap.cellM;
    // the highest top triangle of the mesh over (x, y)
    auto meshAt = [&](float x, float y, float& z) {
        bool hit = false;
        for (const auto& t : m.tiles)
            for (int k = t.first; k + 2 < t.first + t.top; k += 3) {
                const s0surface::Vertex &a = m.verts[k], &b = m.verts[k + 1], &d = m.verts[k + 2];
                const float det = (b.y - d.y) * (a.x - d.x) + (d.x - b.x) * (a.y - d.y);
                if (std::fabs(det) < 1e-9f) continue;
                const float u = ((b.y - d.y) * (x - d.x) + (d.x - b.x) * (y - d.y)) / det;
                const float q = ((d.y - a.y) * (x - d.x) + (a.x - d.x) * (y - d.y)) / det;
                if (u < -1e-4f || q < -1e-4f || u + q > 1.0001f) continue;
                const float h = u * a.z + q * b.z + (1.0f - u - q) * d.z;
                if (!hit || h > z) z = h;
                hit = true;
            }
        return hit;
    };
    std::set<size_t> done;
    std::vector<float> overSeen, overCpu;
    int inMesh = 0, listed = 0;
    for (const Spot& p : at) {
        const float along = Vector3DotProduct(p.local, src.up);
        const float x = (float)(Vector3DotProduct(p.local, src.east) / along * src.radius - src.originX);
        const float y = (float)(Vector3DotProduct(p.local, src.north) / along * src.radius - src.originY);
        const int i = (int)std::floor(x / snap.cellM), j = (int)std::floor(y / snap.cellM);
        if (i < 0 || j < 0 || i >= snap.nx || j >= snap.ny) continue;
        const size_t q = (size_t)j * snap.nx + i;
        if (!done.insert(q).second) continue;
        const float mx = (i + 0.5f) * snap.cellM, my = (j + 0.5f) * snap.cellM, ground = m.ground[q];
        const s0snap::Column& col = snap.col[q];
        const Vector3 g = s0surface::Local(src, mx, my, ground).toFloat();
        float seen = 0;
        if (floor) {
            Vector3 pp = st.plot->toPlot(g);
            pp.y = st.floorY;
            seen = Vector3Length(st.plot->toBody(pp)) - v.floorRadius;
        } else {
            seen = c.field->radius + Surface(c, Vector3Normalize(g), 0.002f) - v.floorRadius;
        }
        float z = 0;
        const bool mesh = col.depthM > 0 && meshAt(mx, my, z);
        if (!mesh && col.depthM > 0) z = col.surfM + fallstrands::DrawnLift(ground, col.bedM, col.depthM);
        const bool water = mesh || col.depthM > 0;
        inMesh += mesh;
        if (water) {
            overSeen.push_back((z - seen) * 1000.0f);
            overCpu.push_back((z - ground) * 1000.0f);
        }
        if (listed++ < 8)
            std::printf("view %s column %d,%d: depth %.1f mm, %s; water - CPU ground %+.1f mm, water - surface seen %+.1f mm, surface seen - CPU ground %+.1f mm, bed - CPU ground %+.1f mm\n",
                        view, i, j, col.depthM * 1000.0f, mesh ? "in the mesh" : water ? "NOT in the mesh (formula only)" : "dry",
                        water ? (z - ground) * 1000.0f : NAN, water ? (z - seen) * 1000.0f : NAN, (seen - ground) * 1000.0f,
                        (col.bedM - ground) * 1000.0f);
    }
    std::sort(overSeen.begin(), overSeen.end());
    std::sort(overCpu.begin(), overCpu.end());
    if (overSeen.empty()) {
        std::printf("view %s drawn: no water in any of %zu columns\n", view, done.size());
        return;
    }
    std::printf("view %s drawn: %d of %zu columns in the mesh; water - surface seen median %+.1f mm (min %+.1f, max %+.1f); water - CPU ground median %+.1f mm (min %+.1f, max %+.1f)\n",
                view, inMesh, done.size(), overSeen[overSeen.size() / 2], overSeen.front(), overSeen.back(),
                overCpu[overCpu.size() / 2], overCpu.front(), overCpu.back());
}

// `um` um of water (mm^3 per column of 1 m^2) at every pour spot, a `who` each
void PourAll(ScenarioCtx& c, State& st, int64_t um) {
    for (const Spot& p : st.pours) {
        const int64_t got = s0world::Pour(*c.body, p.local, um, ++st.who);
        if (got > 0) ++st.poured;
    }
}

// Pours a little every second until the median depth reaches `aim`; true `settle` s after it last poured, or at `limit`.
bool Fill(ScenarioCtx& c, State& st, float aim, int64_t um, float slack, double settle, double limit) {
    if (c.t >= limit) return true;
    if (c.t < st.nextPour) return false;
    st.nextPour = c.t + 0.5;
    const Depths d = Measure(c, st.open, slack);
    if (d.n == 0 || d.mid < aim) {
        PourAll(c, st, um);
        st.ready = -1.0;
        st.nextPour = c.t + 1.0;
        return false;
    }
    if (st.ready < 0) st.ready = c.t;
    return c.t - st.ready >= settle;
}

void NewView(State& st) {
    st.pours.clear();
    st.open.clear();
    st.dry.clear();
    st.nextPour = 0.0;
    st.ready = -1.0;
    st.poured = st.shots = 0;
}

// A new plot at the spot; cells are filled from the ground of their own column up to `top`.
struct Build {
    ScenarioCtx& c;
    Plot& plot;
    Int3 base{};
    float GroundY(int x, int z) const { // plot metres of the ground under cell column (x, z)
        const Vector3 at = plot.toBody({ (base.x + x + 0.5f) * kCellSize, (base.y + 0.5f) * kCellSize, (base.z + z + 0.5f) * kCellSize });
        return plot.toPlot(OnDir(c, Vector3Normalize(at), 0.0f)).y;
    }
    void Column(int x, int z, int topCell, uint8_t mat, int& placed) const {
        for (int y = (int)std::floor((GroundY(x, z) - 0.1f) / kCellSize); y <= topCell; ++y)
            placed += plot.place(Part{ PartType::Cube, { base.x + x, y, base.z + z }, 0, mat }) >= 0;
    }
    // body-local point over cell coordinates (x, z) (cells, fractions allowed) at plot height y
    Vector3 At(float x, float z, float y) const { return plot.toBody({ (base.x + x) * kCellSize, y, (base.z + z) * kCellSize }); }
};

Build NewBuild(ScenarioCtx& c, State& st, int x, int y, int cells) {
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    const Vector3 at = Ground(c, st, (float)x, (float)y, 0.0f);
    st.plot = c.body->plots->plotFor(at, 0.0f, true);
    Build b{ c, *st.plot };
    b.base = st.plot->cellAt(st.plot->toPlot(at));
    b.base.x -= cells / 2;
    b.base.z -= cells / 2;
    return b;
}

uint8_t Brick() { return (uint8_t)std::max(0, BuildMaterialForItem("stone_brick")); }

void Shot(ScenarioCtx& c, const char* name) {
    c.shot(name, 100.0);
    std::printf("shot %s taken at T=%.2f s\n", name, c.T);
}

} // namespace

SCENARIO("world/s0-five-views") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.needsRender = true;
    // no foliage: the meadow's grass hides a film and a shallow stream altogether
    s.args = { "--day", "--record-on-cue", "--no-hud", "--no-foliage" };
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_WATER_S0_ONLY", "1" }, // a dry window takes a pour only under S0 only
              { "RAYLIBGAME_FALLS_DRAW", "1" } };
    s.timeout = 1200.0;
    auto st = std::make_shared<State>();

    s.step("the window", 300.0, [st](ScenarioCtx& c) {
        c.waitingForWall("the ground and S0");
        const s0world::World* w = s0world::Active();
        if (!(c.t > 2.0 && WorldIdle() && w && w->view().now && w->view().now->tick >= 40)) return false;
        Weather_Force((int)WeatherKind::Clear);
        st->up = Vector3Normalize(c.spawnDirLocal());
        st->east = Vector3Normalize(Vector3CrossProduct(st->up, { 0.0f, 0.0f, 1.0f }));
        st->north = Vector3CrossProduct(st->east, st->up);
        return true;
    });

    // ---- 1: a film on placed floor blocks, a low rim round them ----
    constexpr int kTray = 14, kRim = 2;
    s.step("view 1 build", 60.0, [st](ScenarioCtx& c) {
        if (st->made != 1) {
            NewView(*st);
            int x = 0, y = 0;
            FindSpot(*st, *c.field, 4.0f, 0, 0, x, y);
            const Build b = NewBuild(c, *st, x, y, kTray);
            float high = -1e9f;
            for (int i = 0; i < kTray; ++i)
                for (int k = 0; k < kTray; ++k) high = std::max(high, b.GroundY(i, k));
            const int top = (int)std::floor(high / kCellSize);
            int placed = 0;
            for (int i = 0; i < kTray; ++i)
                for (int k = 0; k < kTray; ++k)
                    b.Column(i, k, top + (i < kRim || k < kRim || i >= kTray - kRim || k >= kTray - kRim ? 1 : 0), Brick(), placed);
            const float floorY = (float)(top + 1) * kCellSize;
            st->floorY = floorY;
            for (float i = kRim + 1; i <= kTray - kRim - 1; i += 2)
                for (float k = kRim + 1; k <= kTray - kRim - 1; k += 2) {
                    st->pours.push_back({ b.At(i, k, floorY + 0.2f), 0.2f });
                    st->open.push_back({ b.At(i, k, floorY + 0.05f), 0.05f });
                }
            // eye height, just outside the rim, looking down onto the floor
            st->target = b.At(kTray * 0.5f, kTray * 0.45f, floorY);
            st->eye = b.At(kTray * 0.5f, -1.5f, floorY + 1.6f);
            std::printf("view 1: %d cubes placed\n", placed);
            st->made = 1;
        }
        Look(c, *st, st->eye, st->target);
        if (!(c.t > 4.0 && WorldIdle())) return false;
        Shot(c, "1_film_floor_before");
        return true;
    });
    s.step("view 1 film on placed floor", 60.0, [st](ScenarioCtx& c) {
        Look(c, *st, st->eye, st->target);
        if (!Fill(c, *st, kFilmAim, 3000, 0.15f, 2.0, 40.0)) return false;
        const Depths d = Measure(c, st->open, 0.15f);
        Where(c, *st, "1");
        Print("1 film on placed floor", d, st->open.size());
        c.check("view 1: a film of 0.005-0.03 m on the floor", d.n > 0 && d.mid >= kFilmLo && d.mid <= kFilmHi, std::to_string(d.mid));
        Drawn(c, *st, "1", st->open, true);
        Shot(c, "1_film_floor");
        st->nextPour = 0.0;
        st->ready = -1.0;
        return true;
    });
    // the same floor over the draw threshold
    s.step("view 1 five cm on placed floor", 90.0, [st](ScenarioCtx& c) {
        Look(c, *st, st->eye, st->target);
        if (!Fill(c, *st, 0.05f, 10000, 0.15f, 2.0, 60.0)) return false;
        Print("1x 5 cm on placed floor", Measure(c, st->open, 0.15f), st->open.size());
        Drawn(c, *st, "1x", st->open, true);
        Shot(c, "1x_floor_5cm");
        return true;
    });

    // ---- 2: a diagonal wall (the long side of a right triangle of walls), from the dry side ----
    constexpr int kLeg = 10;
    s.step("view 2 build", 60.0, [st](ScenarioCtx& c) {
        if (st->made != 2) {
            NewView(*st);
            int x = 0, y = 0;
            FindSpot(*st, *c.field, 4.0f, 0, 0, x, y);
            const Build b = NewBuild(c, *st, x, y, kLeg);
            float high = -1e9f;
            for (int i = 0; i <= kLeg; ++i)
                for (int k = 0; i + k <= kLeg; ++k) high = std::max(high, b.GroundY(i, k));
            const int top = (int)std::floor((high + 0.5f) / kCellSize);
            int placed = 0;
            for (int i = 0; i <= kLeg; ++i) {
                b.Column(0, i, top, Brick(), placed);
                if (i > 0) b.Column(i, 0, top, Brick(), placed);
                if (i > 0 && i < kLeg) b.Column(i, kLeg - i, top, Brick(), placed);
            }
            auto on = [&](float i, float k, float over) { return OnDir(c, Vector3Normalize(b.At(i, k, (b.base.y + 0.5f) * kCellSize)), over); };
            for (float i = 2.5f; i <= kLeg - 3; i += 1.0f)
                for (float k = 2.5f; i + k <= kLeg - 1; k += 1.0f) st->open.push_back({ on(i, k, 0.05f), 0.05f });
            for (float i = 3.0f; i <= kLeg - 4; i += 2.0f)
                for (float k = 3.0f; i + k <= kLeg - 1; k += 2.0f) st->pours.push_back({ on(i, k, 0.3f), 0.3f });
            // outside the long side: m along its normal from its middle
            const float mid = kLeg * 0.5f + 0.5f, step = 0.70711f / kCellSize;
            for (float out : { 0.8f, 1.3f, 2.0f })
                for (float along : { -1.0f, 0.0f, 1.0f })
                    st->dry.push_back({ on(mid + (out + along) * step, mid + (out - along) * step, 0.05f), 0.05f });
            { // above the wall by 1.1 m, 2 m out from its middle
                const Vector3 foot = on(mid + 2.0f * step, mid + 2.0f * step, 0.0f);
                const float wall = (float)(top + 1) * kCellSize - b.plot.toPlot(foot).y;
                st->eye = on(mid + 2.0f * step, mid + 2.0f * step, std::max(1.6f, wall + 1.1f));
            }
            st->target = on(mid - 0.6f * step, mid - 0.6f * step, 0.3f);
            std::printf("view 2: %d cubes placed, %zu pour points\n", placed, st->pours.size());
            st->made = 2;
        }
        Look(c, *st, st->eye, st->target);
        return c.t > 4.0 && WorldIdle();
    });
    s.step("view 2 diagonal wall from the dry side", 90.0, [st](ScenarioCtx& c) {
        Look(c, *st, st->eye, st->target);
        if (!Fill(c, *st, 0.35f, 250000, 0.3f, 6.0, 70.0)) return false;
        const Depths in = Measure(c, st->open, 0.3f), out = Measure(c, st->dry, 0.3f);
        Where(c, *st, "2");
        Print("2 diagonal wall, inside", in, st->open.size());
        Print("2 diagonal wall, dry side", out, st->dry.size());
        c.check("view 2: water held behind the wall", in.n > 0 && in.mid >= 0.15f, std::to_string(in.mid));
        c.check("view 2: the dry side is dry", out.n > 0 && out.hi < kFilmLo, std::to_string(out.hi));
        Shot(c, "2_diagonal_wall_dry_side");
        return true;
    });

    // ---- 4: a film on bare ground, from above ----
    s.step("view 4 film on bare ground", 60.0, [st](ScenarioCtx& c) {
        if (st->made != 4) {
            NewView(*st);
            int x = 0, y = 0;
            FindSpot(*st, *c.field, 3.0f, 0, 0, x, y);
            for (int i = -2; i <= 2; ++i)
                for (int k = -2; k <= 2; ++k) st->pours.push_back({ Ground(c, *st, x + i, y + k, 0.2f), 0.2f });
            for (int i = -2; i <= 2; ++i)
                for (int k = -2; k <= 2; ++k) st->open.push_back({ Ground(c, *st, x + 0.5f * i, y + 0.5f * k, 0.05f), 0.05f });
            st->eye = Ground(c, *st, (float)x, y - 1.2f, 3.0f);
            st->target = Ground(c, *st, (float)x, (float)y, 0.0f);
            st->made = 4;
        }
        Look(c, *st, st->eye, st->target);
        if (c.t < 4.0 || !WorldIdle()) return false;
        if (st->shots == 0) {
            Shot(c, "4_film_bare_ground_before");
            st->shots = 1;
            return false;
        }
        if (!Fill(c, *st, kFilmAim, 4000, 0.3f, 1.0, 40.0)) return false;
        const Depths d = Measure(c, st->open, 0.3f);
        Where(c, *st, "4");
        Print("4 film on bare ground", d, st->open.size());
        c.check("view 4: a film of 0.005-0.03 m on bare ground", d.n > 0 && d.mid >= kFilmLo && d.mid <= kFilmHi, std::to_string(d.mid));
        Drawn(c, *st, "4", st->open);
        Shot(c, "4_film_bare_ground");
        return true;
    });

    // ---- 5: a narrow running stream: a source on a slope ----
    s.step("view 5 running stream", 90.0, [st](ScenarioCtx& c) {
        if (st->made != 5) {
            NewView(*st);
            int x = 0, y = 0;
            if (!FindSpot(*st, *c.field, 6.0f, 0.1f, 0.35f, x, y)) { c.check("view 5: a slope found", false); return true; }
            // the steepest way down from the spot, 1 m at a time
            float px = (float)x, py = (float)y;
            const Vector3 head = Ground(c, *st, px, py, 0.1f);
            std::vector<std::pair<float, float>> way;
            for (int m = 0; m < 10; ++m) {
                float bx = px, by = py, low = 1e9f;
                for (int a = 0; a < 16; ++a) {
                    const float nx = px + std::cos(a * PI / 8), ny = py + std::sin(a * PI / 8);
                    const float h = c.field->elevation(DirXY(*st, *c.field, nx, ny));
                    if (h < low) { low = h; bx = nx; by = ny; }
                }
                px = bx;
                py = by;
                way.push_back({ px, py });
            }
            for (int m = 1; m < 8; ++m) st->open.push_back({ Ground(c, *st, way[m].first, way[m].second, 0.05f), 0.05f });
            const float dx = way[6].first - way[2].first, dy = way[6].second - way[2].second, len = std::max(0.1f, std::hypot(dx, dy));
            st->eye = Ground(c, *st, way[2].first - 2.2f * dy / len, way[2].second + 2.2f * dx / len, 1.6f);
            st->target = Ground(c, *st, way[4].first, way[4].second, 0.0f);
            st->head = head;
            st->source = -1;
            std::printf("view 5: the slope spot %d m east %d m north of the spawn\n", x, y);
            st->made = 5;
            st->shotAt = -1.0;
        }
        Look(c, *st, st->eye, st->target);
        if (st->shotAt < 0) {
            if (c.t < 4.0 || !WorldIdle()) return false;
            Shot(c, "5_stream_before");
            st->source = s0world::AddSource(*c.body, st->head, 0.02f, 7);
            std::printf("view 5: source %d, 0.02 m^3/s\n", st->source);
            st->shotAt = c.t + 30.0;
            return false;
        }
        if (c.t < st->shotAt) return false;
        Shot(c, ("5_stream_" + std::to_string(st->shots)).c_str());
        st->shotAt = c.t + 0.3;
        if (++st->shots < 4) return false;
        float fastest = 0.0f;
        for (const Spot& p : st->open) {
            float d = 0, v = 0;
            if (DepthAt(c, p, 0.3f, d, &v)) {
                std::printf("view 5 path point: depth %.4f m, speed %.3f m/s\n", d, v);
                fastest = std::max(fastest, v);
            }
        }
        const Depths d = Measure(c, st->open, 0.3f);
        Where(c, *st, "5");
        Print("5 running stream", d, st->open.size());
        Drawn(c, *st, "5", st->open);
        c.check("view 5: water along the way down", d.n > 0 && d.hi >= kFilmLo, std::to_string(d.hi));
        c.check("view 5: the water runs", fastest > 0.05f, std::to_string(fastest));
        if (st->source >= 0) s0world::RemoveSource(st->source);
        return true;
    });

    // ---- 3: a shoreline: a walled square on a gentle bank, filled to 25 cm in its middle, so the uphill half stays dry ----
    constexpr int kPool = 14;
    constexpr float kPoolDepth = 0.25f;
    s.step("view 3 build", 60.0, [st](ScenarioCtx& c) {
        if (st->made != 3) {
            NewView(*st);
            st->made = 3;
            int x = 0, y = 0;
            if (!FindSpot(*st, *c.field, 4.0f, 0.08f, 0.16f, x, y)) { c.check("view 3: a gentle bank found", false); return true; }
            const Build b = NewBuild(c, *st, x, y, kPool);
            const float midY = b.GroundY(kPool / 2, kPool / 2);
            const int top = (int)std::floor((midY + kPoolDepth + 0.35f) / kCellSize);
            int placed = 0;
            for (int i = 0; i < kPool; ++i) {
                b.Column(i, 0, top, Brick(), placed);
                b.Column(i, kPool - 1, top, Brick(), placed);
                if (i == 0 || i == kPool - 1) continue;
                b.Column(0, i, top, Brick(), placed);
                b.Column(kPool - 1, i, top, Brick(), placed);
            }
            auto on = [&](float i, float k, float over) { return OnDir(c, Vector3Normalize(b.At(i, k, (b.base.y + 0.5f) * kCellSize)), over); };
            constexpr float mid = kPool * 0.5f;
            for (float i : { -2.0f, 2.0f })
                for (float k : { -2.0f, 2.0f }) st->pours.push_back({ on(mid + i, mid + k, 0.3f), 0.3f });
            for (float i : { -0.5f, 0.5f })
                for (float k : { -0.5f, 0.5f }) st->open.push_back({ on(mid + i, mid + k, 0.05f), 0.05f });
            // uphill from the middle, by the drawn ground
            const Vector3 centre = on(mid, mid, 0.0f);
            auto ground = [&](Vector3 p) { return Surface(c, Vector3Normalize(p)); };
            const float gx = ground(Vector3Add(centre, Vector3Scale(st->east, 1.5f))) - ground(Vector3Subtract(centre, Vector3Scale(st->east, 1.5f)));
            const float gy = ground(Vector3Add(centre, Vector3Scale(st->north, 1.5f))) - ground(Vector3Subtract(centre, Vector3Scale(st->north, 1.5f)));
            const Vector3 uphill = Vector3Normalize(Vector3Add(Vector3Scale(st->east, gx), Vector3Scale(st->north, gy)));
            const Vector3 along = Vector3Normalize(Vector3CrossProduct(st->up, uphill));
            auto off = [&](float u, float a) { return Vector3Add(centre, Vector3Add(Vector3Scale(uphill, u), Vector3Scale(along, a))); };
            const float level = ground(centre) + kPoolDepth;
            float shore = 0.0f;
            while (shore < 3.0f && ground(off(shore, 0.0f)) < level) shore += 0.1f;
            for (float u = 0.0f; u <= 3.01f; u += 0.5f) st->dry.push_back({ OnDir(c, Vector3Normalize(off(u, 0.0f)), 0.05f), 0.05f });
            st->eye = OnDir(c, Vector3Normalize(off(std::min(2.6f, shore + 0.4f), 1.6f)), 1.6f);
            st->target = OnDir(c, Vector3Normalize(off(shore - 0.6f, -0.4f)), 0.0f);
            std::printf("view 3: %d cubes placed, the waterline expected %.1f m uphill of the middle (grade %.3f)\n", placed, shore,
                        std::hypot(gx, gy) / 3.0f);
        }
        if (st->pours.empty()) return true; // no bank
        Look(c, *st, st->eye, st->target);
        if (!(c.t > 4.0 && WorldIdle())) return false;
        Shot(c, "3_shore_before");
        return true;
    });
    s.step("view 3 still shore", 90.0, [st](ScenarioCtx& c) {
        if (st->pours.empty()) return true;
        Look(c, *st, st->eye, st->target);
        if (!Fill(c, *st, kPoolDepth, 150000, 0.3f, 10.0, 70.0)) return false;
        const Depths d = Measure(c, st->open, 0.3f);
        Where(c, *st, "3");
        Print("3 still shore, middle", d, st->open.size());
        for (size_t i = 0; i < st->dry.size(); ++i)
            if (float v = 0; DepthAt(c, st->dry[i], 0.3f, v))
                std::printf("view 3 bank: %.1f m uphill of the middle, depth %.3f m\n", 0.5 * (double)i, v);
        c.check("view 3: at least 0.2 m in the middle", d.n > 0 && d.mid >= 0.2f, std::to_string(d.mid));
        Drawn(c, *st, "3 middle", st->open);
        Drawn(c, *st, "3 bank", st->dry);
        Shot(c, "3_still_shore");
        return true;
    });

    // The recording is only the last view: a capture run ends when its frames are in, so it must not start earlier
    s.step("done", 10.0, [](ScenarioCtx& c) {
        c.cue();
        return true;
    });
}

// (#6340 capture, not for merge) A fall off a block platform, its lip water under 20 mm.
SCENARIO("world/s0-thin-fall") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.needsRender = true;
    s.args = { "--day", "--record-on-cue", "--no-hud", "--no-foliage" };
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_WATER_S0_ONLY", "1" }, { "RAYLIBGAME_FALLS_DRAW", "1" } };
    s.timeout = 600.0;
    auto st = std::make_shared<State>();
    s.step("the window", 300.0, [st](ScenarioCtx& c) {
        c.waitingForWall("the ground and S0");
        const s0world::World* w = s0world::Active();
        if (!(c.t > 2.0 && WorldIdle() && w && w->view().now && w->view().now->tick >= 40)) return false;
        Weather_Force((int)WeatherKind::Clear);
        st->up = Vector3Normalize(c.spawnDirLocal());
        st->east = Vector3Normalize(Vector3CrossProduct(st->up, { 0.0f, 0.0f, 1.0f }));
        st->north = Vector3CrossProduct(st->east, st->up);
        return true;
    });
    s.step("thin fall", 150.0, [st](ScenarioCtx& c) {
        if (st->made != 6) {
            NewView(*st);
            int x = 0, y = 0;
            if (!FindSpot(*st, *c.field, 6.0f, 0.1f, 0.35f, x, y)) { c.check("thin fall: a slope found", false); c.cue(); return true; }
            // view 5's stream: the steepest way down, then a pit dug across it 5 m from the source
            float px = (float)x, py = (float)y;
            std::vector<std::pair<float, float>> way;
            for (int m = 0; m < 6; ++m) {
                float bx = px, by = py, low = 1e9f;
                for (int a = 0; a < 16; ++a) {
                    const float nx = px + std::cos(a * PI / 8), ny = py + std::sin(a * PI / 8);
                    const float h = c.field->elevation(DirXY(*st, *c.field, nx, ny));
                    if (h < low) { low = h; bx = nx; by = ny; }
                }
                px = bx;
                py = by;
                way.push_back({ px, py });
            }
            st->head = Ground(c, *st, (float)x, (float)y, 0.1f);
            float ux = way[5].first - way[2].first, uy = way[5].second - way[2].second;
            const float len = std::max(0.1f, std::hypot(ux, uy));
            ux /= len;
            uy /= len;
            const float mx = way[4].first, my = way[4].second;
            st->target = Ground(c, *st, mx - 1.5f * ux, my - 1.5f * uy, -0.8f);
            st->eye = Ground(c, *st, mx + 3.0f * ux - 1.5f * uy, my + 3.0f * uy + 1.5f * ux, 2.0f);
            st->open.push_back({ Ground(c, *st, mx - 1.0f * ux, my - 1.0f * uy, 0.0f), 0.0f });
            const TerrainEdit pit{ Ground(c, *st, mx + 0.7f * ux, my + 0.7f * uy, 0.0f), 2.4f, -1.0f, true };
            ApplyTerrainEdits(*c.body, &pit, 1, EditCause::Test);
            st->made = 6;
            st->shotAt = -1.0;
        }
        Look(c, *st, st->eye, st->target);
        if (st->shotAt < 0) {
            if (c.t < 6.0 || !WorldIdle()) return false;
            st->source = s0world::AddSource(*c.body, st->head, 0.02f, 8);
            std::printf("thin fall: source %d\n", st->source);
            st->shotAt = c.t + 45.0;
            return false;
        }
        if (c.t < st->shotAt) return false;
        const s0world::World* w = s0world::Active();
        const s0world::View v = w->view();
        s0snap::Snapshot snap;
        s0surface::FillWindow(v, snap);
        const double ox = ((double)v.originX - 0.5 * v.regionNx) * snap.cellM, oy = ((double)v.originY - 0.5 * v.regionNy) * snap.cellM;
        const Vector3 at = st->open[0].local;
        const float along = Vector3DotProduct(at, v.anchor.up);
        const int hi = (int)std::floor((Vector3DotProduct(at, v.anchor.east) / along * v.anchor.radius - ox) / snap.cellM);
        const int hj = (int)std::floor((Vector3DotProduct(at, v.anchor.north) / along * v.anchor.radius - oy) / snap.cellM);
        int thin = 0, deep = 0;
        for (int j = hj - 5; j <= hj + 5; ++j)
            for (int i = hi - 5; i <= hi + 5; ++i) {
                const s0snap::Column& a = snap.col[(size_t)j * snap.nx + i];
                if (a.depthM < 0.005f) continue;
                for (const size_t n : { (size_t)j * snap.nx + i - 1, (size_t)j * snap.nx + i + 1, (size_t)(j - 1) * snap.nx + i, (size_t)(j + 1) * snap.nx + i }) {
                    const s0snap::Column& b = snap.col[n];
                    if (a.bedM - (b.depthM > 0 ? b.surfM : b.bedM) <= 1.0f) continue;
                    ++(a.depthM < 0.02f ? thin : deep);
                    std::printf("thin fall lip: column %d,%d depth %.1f mm, drop %.2f m\n", i, j, a.depthM * 1000.0f, a.bedM - (b.depthM > 0 ? b.surfM : b.bedM));
                }
            }
        c.check("thin fall: a lip under 20 mm over a drop of over 1 m", thin > 0, std::to_string(thin) + " thin, " + std::to_string(deep) + " deeper");
        Shot(c, "6_thin_fall");
        if (st->source >= 0) s0world::RemoveSource(st->source);
        c.cue();
        return true;
    });
}

// (#6340 capture, not for merge) Old water (no S0), for the before/after pixel difference.
SCENARIO("water/old-water-6340") {
    s.tags = { "water" };
    s.world = ScenarioWorld::Planet;
    s.needsRender = true;
    s.args = { "--day", "--record-on-cue", "--no-hud", "--no-foliage" };
    s.env = { { "RAYLIBGAME_WATER_S0", "0" }, { "RAYLIBGAME_FLUID_NOEVAP", "1" } };
    s.timeout = 400.0;
    auto pos = std::make_shared<std::pair<Vector3, bool>>();
    auto poured = std::make_shared<std::pair<double, int>>(-1.0, 0);
    s.step("old water", 300.0, [pos, poured](ScenarioCtx& c) {
        if (!pos->second) {
            if (c.T < 2.0 || !WorldIdle()) return false;
            const Vector3 d = c.spawnDirLocal(); // the ground, not the bench player 40 m over it
            pos->first = Vector3Scale(d, c.field->radius + c.field->elevation(d));
            pos->second = true;
        }
        const Vector3 up = Vector3Normalize(pos->first);
        const Vector3 ahead = Vector3Normalize(Vector3CrossProduct(up, { 0.0f, 0.0f, 1.0f }));
        const Vector3 d6 = Vector3Normalize(Vector3Add(pos->first, Vector3Scale(ahead, 6.0f)));
        const Vector3 at = Vector3Scale(d6, c.field->radius + c.field->elevation(d6));
        gScenarioCamera = true;
        c.camera(Vector3Add(pos->first, Vector3Scale(up, 5.0f)), at, up);
        if (poured->first < 0) {
            if (c.t < 5.0 || !WorldIdle()) return false;
            poured->first = c.t;
        }
        if (poured->second < 30) { ++poured->second; Fluid::Pour(*c.body, Vector3Add(at, Vector3Scale(up, 0.5f)), 0.1f); return false; }
        if (c.t < poured->first + 15.0 || !WorldIdle()) return false;
        std::printf("old water: %.2f m^3 near\n", Fluid::WaterAt(*c.body, at, 8.0f));
        Shot(c, "7_old_water");
        c.cue();
        return true;
    });
}
