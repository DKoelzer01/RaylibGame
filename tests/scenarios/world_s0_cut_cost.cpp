// (tmp, scratch only) S0 window mesh build cost with diagonal walls of placed parts (Planner 11616, refs #5854).
#include "scenario.h"
#include "plots.h"
#include "s0surface.h"
#include "s0world.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

namespace {

constexpr int kRegion = 1024;

struct Flood : s0sites::ColumnSource {
    void chunk(int, int, s0sites::Column* out) const override {
        for (int k = 0; k < s0sites::kChunk * s0sites::kChunk; ++k) {
            s0sites::Column c;
            c.bedUm = 5000000; // the ground at the start
            c.depthUm = 300000;
            out[k] = c;
        }
    }
};

struct State {
    s0world::Anchor anchor;
    bool haveAnchor = false;
    double from = -1, cut = -1, trace = 0;
    long uploads0 = 0, lastUploads = 0, frames = 0;
    long long tick0 = 0;
    std::vector<double> ms;
} S;

Vector3 OnGround(ScenarioCtx& c, float x, float y, float z) {
    const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(S.anchor.up, S.anchor.radius),
                                                  Vector3Add(Vector3Scale(S.anchor.east, x), Vector3Scale(S.anchor.north, y))));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + z);
}

void Look(ScenarioCtx& c) { c.camera(OnGround(c, -14.0f, -10.0f, 14.0f), OnGround(c, 4.0f, 0.0f, 0.0f), S.anchor.up); }

double CutShare() {
    const s0world::World* w = s0world::Active();
    if (!w || !w->view().now) return 0;
    const s0snap::Snapshot& n = *w->view().now;
    return n.nx ? (double)n.cut.size() / ((double)n.nx * n.ny) : 0.0;
}

void Measure(ScenarioDef& s, const std::string& n0) {
    s.step("settle " + n0, 300.0, [](ScenarioCtx& c) {
        Look(c);
        const double cut = CutShare();
        if (S.from < 0 || cut != S.cut) {
            S.from = GetTime();
            S.cut = cut;
        }
        if (std::getenv("CUT_TRACE") && GetTime() - S.trace > 5.0) {
            S.trace = GetTime();
            const s0snap::Snapshot& n = *s0world::Active()->view().now;
            size_t raised = 0, dry = 0;
            for (const s0snap::Column& col : n.col) { raised += col.bedM > 5.05f; dry += !(col.depthM > 0.005f); }
            c.note(TextFormat("TRACE cut %zu raised %zu dry %zu tick %lld", n.cut.size(), raised, dry, (long long)n.tick));
        }
        if (GetTime() - S.from <= 15.0) return false;
        S.from = -1;
        S.frames = 0;
        return true;
    });
    s.step("measure " + n0, 300.0, [n0](ScenarioCtx& c) {
        Look(c);
        const s0surface::WindowStats& st = s0surface::Window();
        const s0world::World* w = s0world::Active();
        if (S.frames == 0) {
            S.from = GetTime();
            S.uploads0 = S.lastUploads = st.uploads;
            S.tick0 = w->view().now->tick;
            S.frames = 1;
            S.ms.clear();
            return false;
        }
        ++S.frames;
        if (st.uploads != S.lastUploads) S.ms.push_back(st.buildMs);
        S.lastUploads = st.uploads;
        const double sec = GetTime() - S.from;
        if (sec < 30.0) return false;
        std::sort(S.ms.begin(), S.ms.end());
        double sum = 0;
        for (double m : S.ms) sum += m;
        const size_t n = S.ms.size();
        const s0snap::Snapshot& now = *w->view().now;
        const long frames = S.frames;
        S.from = -1;
        S.frames = 0;
        c.check("builds went on screen", n > 0);
        c.note(TextFormat("RESULT %s cut share %.1f%% (%zu of %d x %d), wet columns %zu, vertices %zu", n0.c_str(), 100.0 * CutShare(), now.cut.size(),
                          now.nx, now.ny, st.columns, st.vertices));
        c.note(TextFormat("RESULT %s build ms median %.1f mean %.1f p90 %.1f min %.1f max %.1f over %zu builds", n0.c_str(), n ? S.ms[n / 2] : 0.0,
                          n ? sum / (double)n : 0.0, n ? S.ms[n * 9 / 10] : 0.0, n ? S.ms.front() : 0.0, n ? S.ms.back() : 0.0, n));
        c.note(TextFormat("RESULT %s updates/s %.2f, frames/s %.1f, sim ticks/s %.1f, over %.1f s",
                          n0.c_str(), (double)(st.uploads - S.uploads0) / sec, (double)frames / sec, (double)(now.tick - S.tick0) / sec, sec));
        return true;
    });
}

} // namespace

SCENARIO("world/s0-cut-cost") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_FALLS_DRAW", "1" } };
    s.timeout = 800.0;
    s.needsRender = true;
    s.record = false;
    s.step("a source", 60.0, [](ScenarioCtx& c) {
        S = State{};
        const Vector3 d = c.spawnDirLocal();
        const Vector3 up = Vector3Normalize(Vector3CrossProduct(d, { 0.0f, 0.0f, 1.0f }));
        const float ground = c.field->radius + c.field->elevation(d);
        c.camera(Vector3Scale(d, ground + 20.0f), Vector3Scale(d, ground), up);
        s0world::SetMaker([](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
            const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
            const float floor = a.radius + pf->elevation(a.up) - 5.0f;
            if (!S.haveAnchor) S.anchor = a;
            S.haveAnchor = true;
            return [floor](s0world::Region& r, std::string&) {
                r.source = std::make_shared<Flood>();
                r.cfg.regionNx = r.cfg.regionNy = kRegion;
                r.cfg.layers = 16;
                r.floorRadius = floor;
                return true;
            };
        });
        return true;
    });
    s.step("drawn", 300.0, [](ScenarioCtx& c) {
        if (!S.haveAnchor) return false;
        Look(c);
        return s0world::Active() && s0world::Active()->view().now && s0surface::Window().frames >= 20;
    });
    Measure(s, "open");
    s.step("walls", 300.0, [](ScenarioCtx& c) {
        if (!S.haveAnchor) return false;
        Look(c);
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now) return false;
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        const char* env = std::getenv("CUT_SPACING");
        const int spacing = env ? std::atoi(env) : 25; // cubes between walls
        // one plot per 32 m square, each on the flat sim bed: one plot over the window would leave the sphere at its ends
        const float bedR = S.anchor.radius + c.field->elevation(S.anchor.up) - 0.25f; // sunk: a cube a little over the bed is a roof
        c.note(TextFormat("planet radius %.0f m", S.anchor.radius));
        const Vector3 facing = Vector3Add(Vector3Scale(S.anchor.north, 0.8660254f), Vector3Scale(S.anchor.east, 0.5f));
        const Vector3 side = Vector3Add(Vector3Scale(S.anchor.east, 0.8660254f), Vector3Scale(S.anchor.north, -0.5f));
        long placed = 0;
        uint32_t id = 4242;
        for (int a = -5; a <= 5; ++a)
            for (int b = -5; b <= 5; ++b) {
                const Vector3 off = Vector3Add(Vector3Scale(side, 32.0f * (float)a), Vector3Scale(facing, 32.0f * (float)b));
                if (std::fabs(Vector3DotProduct(off, S.anchor.east)) > 150.0f || std::fabs(Vector3DotProduct(off, S.anchor.north)) > 150.0f) continue;
                const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(S.anchor.up, S.anchor.radius), off));
                Plot* pl = c.body->plots->createAt(id++, Vector3Scale(d, bedR), facing);
                if (!c.check("a plot", pl != nullptr)) return true;
                for (int x = -32; x < 32; ++x)
                    for (int z = -32; z < 32; ++z) {
                        // diagonal walls, one every `spacing` cubes
                        if ((((z + 64 * b) % spacing) + spacing) % spacing != 0) continue;
                        for (int y = 0; y < 2; ++y) placed += pl->place(Part{ PartType::Cube, Int3{ x, y, z }, 0, 0 }) >= 0;
                    }
            }
        c.note(TextFormat("placed %ld cubes, walls every %d cubes", placed, spacing));
        return true;
    });
    Measure(s, "walls");
    s.step("done", 10.0, [](ScenarioCtx&) { s0world::SetMaker(nullptr); return true; });
}
