// world/s0-five-views (#5854): five close player's-eye views of S0 water in one planet run, one screenshot each (the
// stream four, 0.3 s apart): (1) a film on placed floor blocks, (2) water held by a diagonal wall seen from the dry
// side, (4) a film on bare ground from above, (5) a narrow running stream from a source on a slope, (3) a still shore of
// a natural lake (last: the player goes there). Water is poured with s0world (Fluid::Pour does nothing where S0 owns the
// planet, and it runs S0 only: without that a window with no water refuses a pour). Each view prints the depth S0 has there and checks it; how it looks is for a person.
#include "scenario.h"
#include "player.h"
#include "plots.h"
#include "buildtool.h"
#include "rivers.h"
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
    bool found = false;
    std::vector<std::pair<int, int>> used; // spots taken, m east and north of the spawn
};

Vector3 DirXY(const State& st, const PlanetField& f, float x, float y) {
    return Vector3Normalize(Vector3Add(st.up, Vector3Add(Vector3Scale(st.east, x / f.radius), Vector3Scale(st.north, y / f.radius))));
}
// Height over sea level of the drawn ground (what S0's beds are sampled from): it lies up to some dm off elevation()
float Surface(const ScenarioCtx& c, Vector3 d) {
    const float e = c.field->elevation(d);
    float h = e + 3.0f;
    while (h > e - 3.0f && !s0world::World::GroundAt(*c.body, Vector3Scale(d, c.field->radius + h))) h -= 0.02f;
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
    st.found = false;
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
    s.timeout = 900.0;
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
        return c.t > 4.0 && WorldIdle();
    });
    s.step("view 1 film on placed floor", 60.0, [st](ScenarioCtx& c) {
        Look(c, *st, st->eye, st->target);
        if (!Fill(c, *st, kFilmAim, 3000, 0.15f, 2.0, 40.0)) return false;
        const Depths d = Measure(c, st->open, 0.15f);
        Where(c, *st, "1");
        Print("1 film on placed floor", d, st->open.size());
        c.check("view 1: a film of 0.005-0.03 m on the floor", d.n > 0 && d.mid >= kFilmLo && d.mid <= kFilmHi, std::to_string(d.mid));
        Shot(c, "1_film_floor");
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
        if (c.t < 2.0 || !Fill(c, *st, kFilmAim, 4000, 0.3f, 1.0, 40.0)) return false;
        const Depths d = Measure(c, st->open, 0.3f);
        Where(c, *st, "4");
        Print("4 film on bare ground", d, st->open.size());
        c.check("view 4: a film of 0.005-0.03 m on bare ground", d.n > 0 && d.mid >= kFilmLo && d.mid <= kFilmHi, std::to_string(d.mid));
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
            st->source = s0world::AddSource(*c.body, head, 0.02f, 7);
            std::printf("view 5: source %d, 0.02 m^3/s, the slope spot %d m east %d m north of the spawn\n", st->source, x, y);
            st->made = 5;
            st->shotAt = 30.0;
        }
        Look(c, *st, st->eye, st->target);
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
        c.check("view 5: water along the way down", d.n > 0 && d.hi >= kFilmLo, std::to_string(d.hi));
        c.check("view 5: the water runs", fastest > 0.05f, std::to_string(fastest));
        if (st->source >= 0) s0world::RemoveSource(st->source);
        return true;
    });

    // ---- 3: a still shore of a natural lake, gentle and close ----
    s.step("view 3 still shore", 400.0, [st](ScenarioCtx& c) {
        c.waitingForWall("the ground and S0 at the lake");
        if (st->made != 3) {
            NewView(*st);
            const PlanetField& f = *c.field;
            for (float r = 100.0f; r <= 12000.0f && !st->found; r += 50.0f)
                for (int a = 0; a < 72 && !st->found; ++a) {
                    const float ca = std::cos(a * PI / 36), sa = std::sin(a * PI / 36);
                    const Vector3 d = DirXY(*st, f, r * ca, r * sa);
                    const PlanetField::WaterSource ws = f.waterSourceAt(d);
                    if (ws.kind != 2 || f.elevation(d) > ws.level - 0.5f) continue;
                    // to the shore, 8 ways, and the ground's grade across it
                    for (int w = 0; w < 8 && !st->found; ++w) {
                        const float ux = std::cos(w * PI / 4), uy = std::sin(w * PI / 4);
                        auto h = [&](float m) { return Surface(c, DirXY(*st, f, r * ca + ux * m, r * sa + uy * m)); };
                        float m = 0.0f;
                        while (m < 80.0f && h(m) < ws.level) m += 1.0f;
                        const float grade = (h(m + 3.0f) - h(m - 3.0f)) / 6.0f;
                        if (m < 4.0f || m >= 80.0f || grade < 0.03f || grade > 0.2f || h(m - 3.0f) > ws.level - 0.05f) continue;
                        auto at = [&](float back, float side, float over) {
                            return Ground(c, *st, r * ca + ux * (m + back) - uy * side, r * sa + uy * (m + back) + ux * side, over);
                        };
                        // 30 m into the lake to 5 m up the bank, 0.5 m at a time: S0's own shore is found once it answers
                        for (float back = -30.0f; back <= 5.0f; back += 0.5f) st->dry.push_back({ at(back, 0.0f, 0.05f), 0.05f });
                        st->eye = at(2.5f, 0.0f, 1.6f);
                        st->target = at(-2.0f, 0.0f, 0.0f);
                        std::printf("view 3: lake shore %.0f m from the spawn, level %.2f m, grade %.3f\n", r, ws.level, grade);
                        st->found = true;
                    }
                }
            st->made = 3;
            if (!st->found) { c.check("view 3: a gentle lake shore found", false); return true; }
            st->shotAt = -1.0;
        }
        Look(c, *st, st->eye, st->target);
        float any = 0;
        bool answered = false;
        for (const Spot& p : st->dry) answered = answered || DepthAt(c, p, 1.0f, any);
        if (st->shotAt < 0 && answered && WorldIdle()) st->shotAt = c.t + 8.0;
        if (st->shotAt > 0 && c.t >= st->shotAt && st->open.empty()) {
            int shore = -1; // the last point from the lake side with 2 cm of water before the first without
            for (int i = 0; i < (int)st->dry.size(); ++i) {
                float d = 0;
                if (DepthAt(c, st->dry[i], 1.0f, d) && d >= 0.02f) shore = i;
                else if (shore >= 0) break;
            }
            if (shore >= 8 && shore + 6 < (int)st->dry.size()) {
                for (int i = shore - 6; i <= shore; ++i) st->open.push_back(st->dry[i]);
                const Vector3 edge = st->dry[shore].local, out = Vector3Normalize(Vector3Subtract(st->dry[shore + 6].local, edge));
                const Vector3 up = Vector3Normalize(edge);
                st->eye = OnDir(c, Vector3Normalize(Vector3Add(edge, Vector3Scale(out, 2.0f))), 1.6f);
                st->target = Vector3Add(edge, Vector3Scale(out, -1.5f));
                st->target = Vector3Subtract(st->target, Vector3Scale(up, 0.05f));
                std::printf("view 3: S0's shore %.1f m along the ray from the first guess\n", -30.0f + 0.5f * shore);
                st->shotAt = c.t + 4.0; // the camera moved
            } else {
                st->open = st->dry; // no shore on the ray: say what is there
            }
            return false;
        }
        if (!(st->shotAt > 0 && c.t >= st->shotAt) && c.wall < 300.0) return false;
        const Depths d = Measure(c, st->open, 1.0f);
        Where(c, *st, "3");
        Print("3 still shore", d, st->open.size());
        c.check("view 3: a shore with water standing at it", d.n > 0 && d.hi >= 0.02f, std::to_string(d.hi));
        Shot(c, "3_still_shore");
        return true;
    });

    // The recording is only the last view: a capture run ends when its frames are in, so it must not start earlier
    s.step("done", 10.0, [](ScenarioCtx& c) {
        c.cue();
        return true;
    });
}
