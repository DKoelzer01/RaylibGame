// (tmp, scratch only) S0 window mesh update rate in ordinary scenes (Planner 11748, board 11747): a walled room, a pool, a river.
#include "scenario.h"
#include "plots.h"
#include "rivers.h"
#include "s0surface.h"
#include "s0terrain.h"
#include "s0world.h"
#include "voxel.h"
#include "fluid.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <type_traits>
#include <vector>

namespace {

constexpr int kRegion = 1024;

struct State {
    Vector3 c0{}, east{}, north{}, side{}, facing{}; // the made-up scenes' middle (a direction) and axes
    float radius = 0, floor = 0;
    Vector3 wet{}, eye{}, up{};                      // the river
    int scene = 0;                                   // 0 room, 1 pool
    double from = -1, cut = -1, pour = 0;
    long uploads0 = 0, lastUploads = 0, frames = 0;
    long long tick0 = 0;
    std::vector<double> ms, frameMs;
    double last = 0;
    double mb = 0, changed = 0, kept = 0;
} S;

constexpr float kPoolX = 40.0f; // the pool's middle, m along `side` from the room's

// Flat dry ground 5 m over the floor; a room's 6 x 6 m of water, or a 12 x 8 m basin 1 m deep.
struct Made : s0sites::ColumnSource {
    s0world::Anchor a;
    Vector3 c0, side, facing;
    float radius;
    int scene;
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const float x = (float)(cx * s0sites::kChunk + i) + 0.5f - 0.5f * kRegion, y = (float)(cy * s0sites::kChunk + j) + 0.5f - 0.5f * kRegion;
                const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(a.up, a.radius), Vector3Add(Vector3Scale(a.east, x), Vector3Scale(a.north, y))));
                const Vector3 off = Vector3Scale(Vector3Subtract(d, c0), radius);
                const float u = Vector3DotProduct(off, side), v = Vector3DotProduct(off, facing);
                s0sites::Column c;
                c.bedUm = 5000000;
                c.depthUm = 0;
                if (scene == 0) {
                    if (std::fabs(u) < 3.0f && std::fabs(v) < 3.0f) c.depthUm = 400000;
                } else if (std::fabs(u - kPoolX) < 6.0f && std::fabs(v) < 4.0f) {
                    c.bedUm = 4000000;
                    c.depthUm = 900000;
                }
                out[j * s0sites::kChunk + i] = c;
            }
    }
};

void SetMade(int scene) {
    S.scene = scene;
    s0world::SetMaker([scene](const Planetoid&, const s0world::Anchor& a) -> s0world::Job {
        auto src = std::make_shared<Made>();
        src->a = a;
        src->c0 = S.c0;
        src->side = S.side;
        src->facing = S.facing;
        src->radius = S.radius;
        src->scene = scene;
        const float floor = S.floor;
        return [src, floor](s0world::Region& r, std::string&) {
            r.source = src;
            r.cfg.regionNx = r.cfg.regionNy = kRegion;
            r.cfg.layers = 16;
            r.floorRadius = floor;
            return true;
        };
    });
}

// body-local, u m along side and v m along facing from the room's middle, z m over the ground there
Vector3 At(ScenarioCtx& c, float u, float v, float z) {
    const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(S.c0, S.radius), Vector3Add(Vector3Scale(S.side, u), Vector3Scale(S.facing, v))));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + z);
}

void Look(ScenarioCtx& c, int scene) {
    if (scene == 0) c.camera(At(c, -6.0f, -9.0f, 6.0f), At(c, 0.0f, 0.0f, 0.0f), S.c0);
    else if (scene == 1) c.camera(At(c, kPoolX - 9.0f, -12.0f, 8.0f), At(c, kPoolX, 0.0f, 0.0f), S.c0);
    else c.camera(S.eye, S.wet, S.up);
}

double CutShare(size_t* n = nullptr) {
    const s0world::World* w = s0world::Active();
    if (!w || !w->view().now) return 0;
    const s0snap::Snapshot& s = *w->view().now;
    if (n) *n = s.cut.size();
    return s.nx ? (double)s.cut.size() / ((double)s.nx * s.ny) : 0.0;
}

// L/s poured into the scene, so its surface moves
void Stir(ScenarioCtx& c, int scene) {
    if (scene > 1 || !s0world::Active()) return;
    S.pour += 10000.0 * GetFrameTime(); // um (mL): 10 L/s
    const int64_t um = (int64_t)S.pour;
    if (um <= 0) return;
    S.pour -= (double)um;
    s0world::Pour(*c.body, At(c, scene == 0 ? 1.0f : kPoolX + 2.0f, 1.0f, 1.0f), um, 7);
}

// wall time between two frames of the measure
void Frame() {
    const double now = GetTime();
    S.frameMs.push_back((now - S.last) * 1e3);
    S.last = now;
}

void FrameNote(ScenarioCtx& c, const std::string& n0) {
    std::sort(S.frameMs.begin(), S.frameMs.end());
    const size_t n = S.frameMs.size();
    double sum = 0;
    for (const double v : S.frameMs) sum += v;
    c.note(TextFormat("RESULT %s frame ms avg %.2f p99 %.2f max %.2f over %zu frames", n0.c_str(), n ? sum / (double)n : 0.0,
                      n ? S.frameMs[(n - 1) * 99 / 100] : 0.0, n ? S.frameMs.back() : 0.0, n));
}

// main thread; the submit's own cost only where the build has it
template <class T, class = void> struct HasSubmit : std::false_type {};
template <class T> struct HasSubmit<T, std::void_t<decltype(std::declval<T>().maxSubmitMs)>> : std::true_type {};
template <class T> void MainNote(ScenarioCtx& c, const std::string& n0, const T& st) {
    c.note(TextFormat("RESULT %s main thread per working frame: mean %.3f ms, max %.3f ms (since the start)", n0.c_str(),
                      st.workFrames ? st.totalMs / (double)st.workFrames : 0.0, st.maxMs));
    if constexpr (HasSubmit<T>::value)
        c.note(TextFormat("RESULT %s copy and submit: mean %.3f ms, max %.3f ms over %ld (since the start)", n0.c_str(),
                          st.submits ? st.totalSubmitMs / (double)st.submits : 0.0, st.maxSubmitMs, (long)st.submits));
}

void Measure(ScenarioDef& s, const std::string& n0, int scene) {
    s.step("settle " + n0, 300.0, [scene](ScenarioCtx& c) {
        Look(c, scene);
        Stir(c, scene);
        const double cut = CutShare();
        if (S.from < 0 || std::fabs(cut - S.cut) > 1e-4 || s0surface::Window().uploads == 0) {
            S.from = GetTime();
            S.cut = cut;
        }
        if (GetTime() - S.from <= 20.0) return false;
        S.from = -1;
        S.frames = 0;
        return true;
    });
    s.step("measure " + n0, 300.0, [n0, scene](ScenarioCtx& c) {
        Look(c, scene);
        Stir(c, scene);
        const s0surface::WindowStats& st = s0surface::Window();
        const s0world::World* w = s0world::Active();
        if (S.frames == 0) {
            S.from = GetTime();
            S.uploads0 = S.lastUploads = st.uploads;
            S.tick0 = w->view().now->tick;
            S.frames = 1;
            S.ms.clear();
            S.frameMs.clear();
            S.last = S.from;
            S.mb = S.changed = S.kept = 0;
            return false;
        }
        ++S.frames;
        Frame();
        if (st.uploads != S.lastUploads) {
            S.ms.push_back(st.buildMs);
            S.mb += st.lastMB;
            S.changed += (double)st.changed;
            S.kept += (double)st.kept;
        }
        S.lastUploads = st.uploads;
        const double sec = GetTime() - S.from;
        if (sec < 30.0) return false;
        std::sort(S.ms.begin(), S.ms.end());
        const size_t n = S.ms.size(), d = std::max<size_t>(n, 1);
        size_t cuts = 0;
        const double cut = CutShare(&cuts);
        const s0snap::Snapshot& now = *w->view().now;
        const long frames = S.frames;
        S.from = -1;
        S.frames = 0;
        c.check("builds went on screen " + n0, n > 0);
        if (scene == 0) c.check("the room's walls cut columns", cuts > 0, std::to_string(cuts));
        c.note(TextFormat("RESULT %s cut columns %zu (%.2f%%) of %d x %d, wet columns %zu, vertices %zu", n0.c_str(), cuts, 100.0 * cut, now.nx, now.ny,
                          st.columns, st.vertices));
        c.note(TextFormat("RESULT %s build ms median %.1f p90 %.1f max %.1f over %zu builds", n0.c_str(), n ? S.ms[n / 2] : 0.0,
                          n ? S.ms[n * 9 / 10] : 0.0, n ? S.ms.back() : 0.0, n));
        c.note(TextFormat("RESULT %s updates/s %.2f, frames/s %.1f, frames per update %.2f, sim ticks/s %.1f, over %.1f s", n0.c_str(),
                          (double)(st.uploads - S.uploads0) / sec, (double)frames / sec, (double)frames / (double)d,
                          (double)(now.tick - S.tick0) / sec, sec));
        c.note(TextFormat("RESULT %s per update: %.2f MB sent, %.0f tiles changed, %.0f kept", n0.c_str(), S.mb / (double)d, S.changed / (double)d,
                          S.kept / (double)d));
        FrameNote(c, n0);
        MainNote(c, n0, st);
        return true;
    });
}

// The river at census link 331417 (world_s0_handover's), seed 42.
bool FindRiver(ScenarioCtx& c) {
    const PlanetField& f = *c.field;
    const Vector3 d = s0terrain::DirAt(0.0f, 0.0f, f.radius);
    const RiverNetwork* net = f.rivers();
    if (!net) return false;
    const RiverNetwork::Hit hit = net->nearest(d, 60.0f);
    if (!hit.found) return false;
    const float bed = f.radius + f.elevation(d);
    S.wet = Vector3Scale(d, bed + 0.5f);
    S.up = d;
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(d, hit.down));
    const Vector3 bank = Vector3Normalize(Vector3Add(d, Vector3Scale(side, (hit.halfWidth + 8.0f) / f.radius)));
    S.eye = Vector3Scale(bank, f.radius + f.elevation(bank) + 6.0f);
    return true;
}

} // namespace

SCENARIO("world/s0-ordinary-cost") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_FALLS_DRAW", "1" } };
    s.timeout = 1500.0;
    s.needsRender = true;
    s.record = false;
    s.step("a source", 120.0, [](ScenarioCtx& c) {
        S = State{};
        const Vector3 d = c.spawnDirLocal();
        S.c0 = d;
        S.north = Vector3Normalize(Vector3CrossProduct(d, { 0.0f, 0.0f, 1.0f }));
        S.east = Vector3CrossProduct(S.north, d);
        // walls 30 degrees off the column grid
        S.facing = Vector3Add(Vector3Scale(S.north, 0.8660254f), Vector3Scale(S.east, 0.5f));
        S.side = Vector3Add(Vector3Scale(S.east, 0.8660254f), Vector3Scale(S.north, -0.5f));
        S.radius = c.field->radius + c.field->elevation(d);
        S.floor = S.radius - 5.0f;
        Look(c, 0);
        SetMade(0);
        return true;
    });
    s.step("drawn", 300.0, [](ScenarioCtx& c) {
        Look(c, 0);
        return s0world::Active() && s0world::Active()->view().now && s0surface::Window().frames >= 20;
    });
    s.step("walls", 120.0, [](ScenarioCtx& c) {
        Look(c, 0);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* pl = c.body->plots->createAt(4242, Vector3Scale(S.c0, S.radius - 0.25f), S.facing);
        if (!c.check("a plot", pl != nullptr)) return true;
        long placed = 0;
        for (int x = -7; x <= 6; ++x)
            for (int z = -7; z <= 6; ++z)
                if (x == -7 || x == 6 || z == -7 || z == 6)
                    for (int y = 0; y < 4; ++y) placed += pl->place(Part{ PartType::Cube, Int3{ x, y, z }, 0, 0 }) >= 0;
        c.note(TextFormat("placed %ld cubes: a room 6 x 6 m inside, walls 30 degrees off the grid", placed));
        s0world::SetMaker(nullptr);
        return true;
    });
    s.step("a new window", 60.0, [](ScenarioCtx& c) {
        Look(c, 0);
        if (c.t < 2.0) return false;
        SetMade(0);
        return true;
    });
    s.step("the walls are in", 300.0, [](ScenarioCtx& c) {
        Look(c, 0);
        return CutShare() > 0.0;
    });
    Measure(s, "room", 0);
    s.step("the pool", 60.0, [](ScenarioCtx& c) {
        Look(c, 1);
        s0world::SetMaker(nullptr);
        return true;
    });
    s.step("a pool window", 60.0, [](ScenarioCtx& c) {
        Look(c, 1);
        if (c.t < 2.0) return false;
        SetMade(1);
        return true;
    });
    s.step("the pool is drawn", 300.0, [](ScenarioCtx& c) {
        Look(c, 1);
        const s0world::World* w = s0world::Active();
        return c.t > 3.0 && w && w->view().now && s0surface::Window().columns > 50;
    });
    Measure(s, "pool", 1);
    s.step("to the river", 60.0, [](ScenarioCtx& c) {
        if (!c.check("a river", FindRiver(c))) { c.fail("no river"); return true; }
        Look(c, 2);
        s0world::SetMaker(nullptr);
        return true;
    });
    s.step("a river window", 60.0, [](ScenarioCtx& c) {
        Look(c, 2);
        if (c.t < 2.0) return false;
        s0world::SetMaker(s0world::PlanetMaker());
        return true;
    });
    s.step("the river window is in", 700.0, [](ScenarioCtx& c) {
        Look(c, 2);
        c.waitingForWall("the S0 window round the river");
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now) return false;
        const s0world::View v = w->view();
        const float x = (float)v.originX + 0.5f * v.window - 0.5f * v.regionNx, y = (float)v.originY + 0.5f * v.window - 0.5f * v.regionNy;
        const Vector3 mid = Vector3Normalize(Vector3Add(Vector3Scale(v.anchor.up, v.anchor.radius),
                                                        Vector3Add(Vector3Scale(v.anchor.east, x), Vector3Scale(v.anchor.north, y))));
        return Vector3Distance(mid, S.up) * c.field->radius < 100.0f && s0surface::Window().columns > 300;
    });
    Measure(s, "river", 2);
    s.step("done", 10.0, [](ScenarioCtx&) { s0world::SetMaker(s0world::PlanetMaker()); return true; });
}

// The room with the OLD water (S0 off): the same walls, the same 6 x 6 m of 0.4 m water poured, the same 10 L/s after.
SCENARIO("world/s0-ordinary-oldwater") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0", "0" }, { "RAYLIBGAME_FALLS_DRAW", "1" } };
    s.timeout = 600.0;
    s.needsRender = true;
    s.record = false;
    s.step("the room", 120.0, [](ScenarioCtx& c) {
        S = State{};
        const Vector3 d = c.spawnDirLocal();
        S.c0 = d;
        S.north = Vector3Normalize(Vector3CrossProduct(d, { 0.0f, 0.0f, 1.0f }));
        S.east = Vector3CrossProduct(S.north, d);
        S.facing = Vector3Add(Vector3Scale(S.north, 0.8660254f), Vector3Scale(S.east, 0.5f));
        S.side = Vector3Add(Vector3Scale(S.east, 0.8660254f), Vector3Scale(S.north, -0.5f));
        S.radius = c.field->radius + c.field->elevation(d);
        S.floor = S.radius - 5.0f;
        Look(c, 0);
        if (c.t < 3.0) return false;
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* pl = c.body->plots->createAt(4242, Vector3Scale(S.c0, S.radius - 0.25f), S.facing);
        if (!c.check("a plot", pl != nullptr)) return true;
        // The same inside; walls two cubes thick and a floor, or the old sim's water leaks out
        for (int x = -8; x <= 7; ++x)
            for (int z = -8; z <= 7; ++z) {
                pl->place(Part{ PartType::Cube, Int3{ x, 0, z }, 0, 0 });
                if (x <= -7 || x >= 6 || z <= -7 || z >= 6)
                    for (int y = 1; y < 5; ++y) pl->place(Part{ PartType::Cube, Int3{ x, y, z }, 0, 0 });
            }
        return true;
    });
    s.step("the walls are meshed", 200.0, [](ScenarioCtx& c) { Look(c, 0); return c.t > 3.0 && WorldIdle(); });
    s.step("pour", 30.0, [](ScenarioCtx& c) {
        Look(c, 0);
        Fluid::Reset();
        for (int i = -1; i <= 1; ++i)
            for (int j = -1; j <= 1; ++j) Fluid::Pour(*c.body, At(c, 1.8f * i, 1.8f * j, 1.0f), 14.4f / 9.0f);
        return true;
    });
    s.step("measure room-oldwater", 300.0, [](ScenarioCtx& c) {
        Look(c, 0);
        Fluid::Pour(*c.body, At(c, 1.0f, 1.0f, 1.0f), 0.01f * GetFrameTime());
        if (c.t < 20.0) return false;
        if (S.frames == 0) {
            S.frames = 1;
            S.from = S.last = GetTime();
            S.frameMs.clear();
            return false;
        }
        ++S.frames;
        Frame();
        const double sec = GetTime() - S.from;
        if (sec < 30.0) return false;
        const double held = Fluid::WaterAt(*c.body, At(c, 0.0f, 0.0f, 0.5f), 6.0f);
        c.check("the old water is in the room", held > 5.0, std::to_string(held));
        c.check("no S0", !s0world::Active() || s0surface::Window().uploads == 0);
        c.note(TextFormat("RESULT room-oldwater frames/s %.1f over %.1f s, water within 6 m %.1f m^3", (double)S.frames / sec, sec, held));
        FrameNote(c, "room-oldwater");
        return true;
    });
}
