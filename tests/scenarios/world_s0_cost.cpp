// world/s0-cost-{off,window} (#5655, #4176), diagnostic branch only: GPU job 1649's walk re-run with the window off the main
// thread (#5946). The same path along the natural river of census link 331417 (seed 42), the same s0source (copied from
// perf/s0-mainthread-cost). Load, then 200 m along the bank at 5 m/s of sim (1600 S0 ticks). Each phase goes to stdout and
// s0cost_<mode>.txt: the frame line, every s0 zone, "s0 behind", ticks run, sim ms per tick and the window-build pauses.
// Run both: --scenario tag:s0cost.
#include "scenario.h"
#include "player.h"
#include "profiler.h"
#include "rivers.h"
#include "s0source.h"
#include "s0terrain.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

namespace {

constexpr float kBackM = 60.0f, kWalkM = 200.0f, kWalkMs = 5.0f; // the path starts kBackM upstream of the fall
constexpr float kBankM = 3.0f;                                   // the walker's distance from the river's edge

// S0COST_WALK_M=20: a short walk, to get to the dig quickly on a slow build.
float WalkM() {
    const char* e = std::getenv("S0COST_WALK_M");
    return e && *e ? std::clamp((float)std::atof(e), 1.0f, kWalkM) : kWalkM;
}

struct Point { Vector3 dir{}, side{}; float half = 0, level = 0; };
struct State {
    std::vector<Point> path; // every metre, downstream
    int samples = 0, wet = 0;
    uint64_t tick0 = 0, behind0 = 0; // at the last report
    bool placed = false;
};

// s0source's frame has east the other way round from s0world's anchor at this river: mirror the columns east to west.
struct Mirrored : s0sites::ColumnSource {
    std::shared_ptr<const s0source::Source> src;
    int chunksX = 0;
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        constexpr int K = s0sites::kChunk;
        std::vector<s0sites::Column> in((size_t)K * K);
        src->chunk(chunksX - 1 - cx, cy, in.data());
        auto turn = [](s0sites::Flow f) {
            return f == s0sites::Flow::West ? s0sites::Flow::East : f == s0sites::Flow::East ? s0sites::Flow::West : f;
        };
        for (int j = 0; j < K; ++j)
            for (int i = 0; i < K; ++i) {
                s0sites::Column c = in[(size_t)j * K + (K - 1 - i)];
                c.flow = turn(c.flow);
                c.cross = turn(c.cross);
                out[j * K + i] = c;
            }
    }
};

s0world::Maker PlanetMaker() {
    return [](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
        const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
        return [pf, edits = body.edits, a](s0world::Region& out, std::string& why) {
            const s0source::Region reg = s0source::FitRegion(*pf, a.up, 1024, 1024);
            const auto src = s0source::Make(pf, edits, reg, &why);
            if (!src) return false;
            const float ee = Vector3DotProduct(reg.frame.east, a.east);
            std::printf("S0COST anchor east . source east = %.3f, region layers %d\n", ee, reg.layers);
            if (ee < -0.99f) {
                auto m = std::make_shared<Mirrored>();
                m->src = src;
                m->chunksX = reg.nx / s0sites::kChunk;
                out.source = m;
            } else if (ee > 0.99f) out.source = src;
            else { why = "the source's frame is turned from the anchor's"; return false; }
            out.cfg = reg.config();
            out.floorRadius = pf->radius + reg.floorM;
            return true;
        };
    };
}

// body-local point `off` m out from the river's middle at path metre s, up m over the ground there
Vector3 Beside(const ScenarioCtx& c, const Point& p, float off, float up) {
    const float R = c.field->radius;
    const Vector3 d = Vector3Normalize(Vector3Add(p.dir, Vector3Scale(p.side, off / R)));
    return Vector3Scale(d, R + c.field->elevation(d) + up);
}
const Point& At(const State& st, float s) { return st.path[(size_t)std::clamp((int)s, 0, (int)st.path.size() - 1)]; }

void MakePath(const ScenarioCtx& c, State& st) {
    const PlanetField& f = *c.field;
    const RiverNetwork* net = f.rivers();
    Vector3 at = s0terrain::DirAt(0.0f, 0.0f, f.radius);
    auto step = [&](float m) {
        const RiverNetwork::Hit h = net->nearest(at, 60.0f);
        if (h.found) at = Vector3Normalize(Vector3Add(at, Vector3Scale(h.down, m / f.radius)));
        return h;
    };
    for (int m = 0; m < (int)kBackM; ++m) step(-1.0f);
    for (int m = 0; m <= (int)kWalkM; ++m) {
        const RiverNetwork::Hit h = net->nearest(at, 60.0f);
        Point p;
        p.dir = at;
        p.side = Vector3Normalize(Vector3CrossProduct(at, h.down));
        p.half = h.halfWidth;
        p.level = h.level;
        st.path.push_back(p);
        step(1.0f);
    }
}

// The walker stands on the bank at path metre s, the camera behind and above it.
void Stand(ScenarioCtx& c, const State& st, float s) {
    const Point& p = At(st, s);
    const Vector3 feet = Beside(c, p, p.half + kBankM, 0.5f);
    player.flyMode = true;
    player.position = c.body->toWorldD(DVec3(feet));
    player.velocity = c.body->surfaceVelocity(c.body->toWorld(feet));
    const Vector3 up = Vector3Normalize(feet);
    const Vector3 ahead = Beside(c, At(st, s + 6.0f), At(st, s + 6.0f).half, 0.0f);
    const Vector3 eye = Vector3Add(Beside(c, At(st, s - 4.0f), p.half + kBankM, 0.0f), Vector3Scale(up, 4.0f));
    c.world.camera.position = c.body->toWorld(eye);
    c.world.camera.target = c.body->toWorld(ahead);
    c.world.camera.up = c.body->dirToWorld(up);
}

// Does S0 answer "water" at path metre s: just over the river bed (the spot's basin too) or just under its natural level?
void Sample(ScenarioCtx& c, State& st, float s) {
    const Point& p = At(st, s);
    const float R = c.field->radius;
    ++st.samples;
    for (const float h : { c.field->elevation(p.dir) + 0.1f, p.level - 0.2f }) {
        s0spot::Sample smp;
        if (s0world::Query(*c.body, Vector3Scale(p.dir, R + h), smp) && smp.underwater) { ++st.wet; return; }
    }
}

// "count" and "mean_ms" of a zone line, added into n and total ms
void AddZone(const std::string& line, const char* zone, double& n, double& ms) {
    if (line.find(std::string("\"name\": \"") + zone + "\"") == std::string::npos) return;
    const size_t c = line.find("\"count\": "), m = line.find("\"mean_ms\": ");
    if (c == std::string::npos || m == std::string::npos) return;
    n = std::atof(line.c_str() + c + 9);
    ms = n * std::atof(line.c_str() + m + 11);
}

// The profile since the last report: the frame line and every s0 zone. Then start again.
void Report(ScenarioCtx& c, State& st, const std::string& mode, const std::string& phase) {
    s0world::Wait(); // site() is null while a step is in flight
    const std::string j = Profiler_SummaryJson();
    FILE* f = std::fopen(("s0cost_" + mode + ".txt").c_str(), "a");
    auto out = [&](const std::string& line) {
        const std::string l = "S0COST " + mode + " " + phase + " " + line;
        std::printf("%s\n", l.c_str());
        if (f) std::fprintf(f, "%s\n", l.c_str());
    };
    double tickN = 0, tickMs = 0, snapN = 0, snapMs = 0;
    for (size_t a = 0; a < j.size();) {
        size_t b = j.find('\n', a);
        if (b == std::string::npos) b = j.size();
        const std::string line = j.substr(a, b - a);
        AddZone(line, "s0: tick", tickN, tickMs);
        AddZone(line, "s0: snapshot", snapN, snapMs);
        if (line.find("\"frame\": {") != std::string::npos || line.find("s0") != std::string::npos)
            out(line.substr(line.find_first_not_of(' ')));
        a = b + 1;
    }
    std::string facts = "river points S0 calls wet " + std::to_string(st.wet) + " of " + std::to_string(st.samples);
    uint64_t ran = 0;
    if (const s0world::World* w = s0world::Active(); w && w->view().now && w->site()) {
        ran = w->view().now->tick - st.tick0;
        facts += ", ticks run " + std::to_string(ran) + ", s0 behind " + std::to_string(w->behind() - st.behind0)
                 + ", window moves " + std::to_string(w->site()->moves()) + ", last build " + std::to_string(w->site()->lastBuildMs()) + " ms, last swap "
                 + std::to_string(w->site()->lastSwapMs()) + " ms, mass error " + std::to_string(w->site()->massErrorUm());
        st.tick0 = w->view().now->tick;
        st.behind0 = w->behind();
    }
    out(facts);
    c.note(phase + ": " + facts);
    if (f) std::fprintf(f, "%s PROFILE %s %s\n", mode.c_str(), phase.c_str(), j.c_str()); // every zone, for off/on diffs
    if (ran) { // tick zones include the stalled calls of a build, which run no tick: divide by ticks run
        const std::string sim = "sim (tick+snapshot) " + std::to_string((tickMs + snapMs) / (double)ran) + " ms per 25 ms tick (limit 25)";
        out(sim);
        c.note(phase + ": " + sim);
    }
    if (mode != "off") {
        std::vector<double> pauses = s0world::DiagTakePauses();
        std::string p = "window-build pauses " + std::to_string(pauses.size()) + ", ms:";
        for (double ms : pauses) p += " " + std::to_string((int)ms);
        out(p);
        c.note(phase + ": " + p);
    }
    if (mode != "off" && mode != "nostep" && phase == "walk") {
        c.check("S0 water beside the walk", st.wet > 0, facts);
        c.check("more than 1000 ticks walked", ran > 1000, std::to_string(ran));
    }
    if (f) std::fclose(f);
    st.samples = st.wet = 0;
    Profiler_Reset();
}

bool Ready(const std::string& mode) {
    if (mode != "off") return s0world::Active() && s0world::Active()->view().now && s0world::Active()->view().now->tick >= 200;
    return true;
}

void Cost(ScenarioDef& s, const std::string& mode) {
    s.tags = { "world", "water", "s0cost" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 900.0;
    s.record = false;
    s.needsRender = true;
    auto st = std::make_shared<State>();
    s.step("at the river", 300.0, [st, mode](ScenarioCtx& c) {
        if (!st->placed) {
            std::remove(("s0cost_" + mode + ".txt").c_str());
            if (mode != "off") s0world::SetMaker(PlanetMaker());
            MakePath(c, *st);
            const Point& p = At(*st, 0.0f);
            player.placeAt(c.world, *c.body, c.body->toWorld(Beside(c, p, p.half + kBankM, 0.5f)));
            gScenarioCamera = true;
            st->placed = true;
        }
        Stand(c, *st, 0.0f);
        c.waitingForWall("the ground and S0");
        if (!(c.t > 2.0 && WorldIdle() && Ready(mode))) return false;
        c.check("a path along the river", st->path.size() > (size_t)kWalkM, std::to_string(st->path.size()));
        for (float m = 0.0f; m <= kWalkM; m += 5.0f) Sample(c, *st, m); // is there S0 water along the path at all?
        if (mode != "off") c.check("S0 water along the path", st->wet > 0, std::to_string(st->wet) + " of " + std::to_string(st->samples));
        Report(c, *st, mode, "load");
        return true;
    });
    s.step("walk the bank", 120.0, [st, mode](ScenarioCtx& c) {
        const float m = (float)c.t * kWalkMs;
        Stand(c, *st, m);
        if (c.frame % 30 == 0) Sample(c, *st, m);
        if (m < WalkM()) return false;
        Report(c, *st, mode, "walk");
        gScenarioCamera = false;
        s0world::SetMaker(nullptr);
        return true;
    });
}

} // namespace

SCENARIO("world/s0-cost-off") { Cost(s, "off"); }
SCENARIO("world/s0-cost-window") {
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    Cost(s, "window");
}
// The walk split (#5655): the water frozen (nostep), and stepped on one worker (serial).
SCENARIO("world/s0-cost-nostep") {
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_DIAG_S0", "nostep" } };
    Cost(s, "nostep");
}
SCENARIO("world/s0-cost-serial") {
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_DIAG_S0", "serial" } };
    Cost(s, "serial");
}
