// world/s0-cost-{off,window} (#5655, #4176), diagnostic branch only: GPU job 1715's walk with the merged window move
// (#5997: the old window runs while the new one builds). The same path along the natural river of census link 331417
// (seed 42). Load, then 200 m along the bank at 5 m/s of sim (1600 S0 ticks). Each phase goes to stdout and
// s0cost_<mode>.txt: the frame line, every s0 zone ("s0: main" is the main thread's cost), tick ms during builds, holds at
// a late swap, the longest catch-up and "s0 behind". Then a sprint: kSprintM further downstream at 12 m/s of sim, at least 6
// window moves. (diag/s0-walk-swapwait-5655) The walks run in REAL time: each frame advances the sim by the frame's own wall
// time (the game's cap, 0.1 s), and the walker moves by wall time. The water is judged against wall clock x 40 ticks. Run both:
// --scenario tag:s0cost.
#include "scenario.h"
#include "player.h"
#include "profiler.h"
#include "rivers.h"
#include "s0source.h"
#include "s0terrain.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "simclock.h"
#include "swe.h"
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
constexpr float kSprintM = 360.0f, kSprintMs = 12.0f;         // on past the walk's end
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
    int moves0 = 0;                                  // window moves at the last report
    uint64_t lastBehind = 0;                         // behind() a frame ago
    int behindRun = 0, behindMax = 0;                // frames in a row the water did not get its tick
    // real time (this walk)
    bool walking = false;
    double simAt = 0.0, droppedAt = 0.0;             // SimTime() and gSimDropped at its start
    double frameOver = 0.0, gapAt = 0.0, gapMax = 0.0; // s over the 0.1 s frame cap; wall s of the last water tick
    int gaps = 0;                                    // waits for a water tick longer than 2 ticks
    uint64_t lastTick = 0;
};

s0world::Maker PlanetMaker() {
    return [](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
        const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
        return [pf, edits = body.edits, a](s0world::Region& out, std::string& why) {
            const s0source::Region reg = s0source::FitRegion(*pf, a.up, 1024, 1024);
            const auto src = s0source::Make(pf, edits, reg, &why);
            if (!src) return false;
            out.source = src; // the anchor's axes are the source's (s0terrain::FrameAt)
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
    for (int m = 0; m <= (int)(kWalkM + kSprintM); ++m) {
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
void Stand(ScenarioCtx& c, const State& st, float s, float end = kWalkM) {
    const Point& p = At(st, s);
    const Vector3 feet = Beside(c, p, p.half + kBankM, 0.5f);
    player.flyMode = true;
    player.position = c.body->toWorldD(DVec3(feet));
    player.velocity = c.body->surfaceVelocity(c.body->toWorld(feet));
    const Vector3 up = Vector3Normalize(feet);
    const Point& on = At(st, std::min(s + 6.0f, end));
    const Vector3 ahead = Beside(c, on, on.half, 0.0f);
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

// Each walk frame: the sim advances by real frame time from here on, and what it could not keep up with is counted
void RealFrame(ScenarioCtx& c, State& st, const std::string& mode, const char* phase) {
    Profiler_SlowFrames(25.0, mode + " " + phase, "s0cost_" + mode + ".txt"); // diag #5655
    gFixedFrameTime = 0.0f; // GameFrameTime() = the real frame time; main.cpp caps it at 0.1 s
    const s0world::World* w = s0world::Active();
    const uint64_t tick = w && w->view().now ? w->view().now->tick : 0;
    if (!st.walking) {
        st.walking = true;
        st.simAt = SimTime();
        st.droppedAt = gSimDropped;
        st.frameOver = st.gapMax = 0.0;
        st.gaps = 0;
        st.gapAt = c.wall;
        st.lastTick = tick;
        return;
    }
    st.frameOver += std::max(0.0, (double)GetFrameTime() - 0.1);
    if (tick == st.lastTick) return;
    const double gap = c.wall - st.gapAt;
    st.gapMax = std::max(st.gapMax, gap);
    st.gaps += gap > 0.075;
    st.gapAt = c.wall;
    st.lastTick = tick;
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
    // UpdateLod zone (missing = 0.00 values) and frame histogram, for the lod line below.
    struct Split { bool hasP50 = false, hasP99 = false; double p50 = 0, p99 = 0; };
    Split lodSplit; double lodMean = 0, lodMax = 0, lodPerFrame = 0;
    uint64_t frameCount = 0, framesGe25 = 0;
    // Frame-split: p50/p99 (ms) for the frame and each named zone, from the same JSON; missing = n/a.
    std::vector<std::pair<std::string, Split>> splits;
    bool frameFound = false;
    double jobWaitPerFrame = 0.0; // ms of job-wait per frame, summed over threads
    Split frameSplit;
    auto pctOf = [](const std::string& line, const char* key, double& v) {
        const std::string pat = std::string("\"") + key + "\": ";
        const size_t p = line.find(pat);
        if (p == std::string::npos) return false;
        v = std::atof(line.c_str() + p + pat.size());
        return true;
    };
    for (size_t a = 0; a < j.size();) {
        size_t b = j.find('\n', a);
        if (b == std::string::npos) b = j.size();
        const std::string line = j.substr(a, b - a);
        AddZone(line, "s0: tick", tickN, tickMs);
        AddZone(line, "s0: snapshot", snapN, snapMs);
        if (line.find("\"frame\": {") != std::string::npos) {
            frameFound = true;
            frameSplit.hasP50 = pctOf(line, "p50_ms", frameSplit.p50);
            frameSplit.hasP99 = pctOf(line, "p99_ms", frameSplit.p99);
            double fcD = 0;
            if (pctOf(line, "count", fcD)) frameCount = (uint64_t)fcD;
        } else if (line.find("\"frame_histogram\": [") != std::string::npos) {
            // Sum "frames": for buckets with "lo_ms" >= 25 ms.
            size_t pos = 0;
            while (true) {
                const size_t lo = line.find("\"lo_ms\": ", pos);
                if (lo == std::string::npos) break;
                const double loMs = std::atof(line.c_str() + lo + 9);
                const size_t fr = line.find("\"frames\": ", lo);
                if (fr == std::string::npos) break;
                if (loMs >= 25.0) framesGe25 += (uint64_t)std::atof(line.c_str() + fr + 10);
                pos = fr + 10;
            }
        } else if (const size_t n = line.find("\"name\": \""); n != std::string::npos) {
            const size_t e = line.find('"', n + 9);
            if (e != std::string::npos) {
                Split s;
                s.hasP50 = pctOf(line, "p50_ms", s.p50);
                s.hasP99 = pctOf(line, "p99_ms", s.p99);
                if (line.compare(n + 9, e - n - 9, "job-wait") == 0) pctOf(line, "per_frame_ms", jobWaitPerFrame);
                if (line.compare(n + 9, e - n - 9, "UpdateLod") == 0) {
                    lodSplit.hasP50 = s.hasP50; lodSplit.hasP99 = s.hasP99;
                    lodSplit.p50 = s.p50; lodSplit.p99 = s.p99;
                    pctOf(line, "mean_ms", lodMean);
                    pctOf(line, "max_ms", lodMax);
                    pctOf(line, "per_frame_ms", lodPerFrame);
                }
                splits.push_back({ line.substr(n + 9, e - n - 9), s });
            }
        }
        if (line.find("\"frame\": {") != std::string::npos || line.find("s0") != std::string::npos)
            out(line.substr(line.find_first_not_of(' ')));
        a = b + 1;
    }
    auto one = [&](const char* label, const Split& s) {
        char buf[128];
        if (s.hasP50 && s.hasP99) std::snprintf(buf, sizeof(buf), "%s p50 %.2f p99 %.2f", label, s.p50, s.p99);
        else if (s.hasP50) std::snprintf(buf, sizeof(buf), "%s p50 %.2f p99 n/a", label, s.p50);
        else if (s.hasP99) std::snprintf(buf, sizeof(buf), "%s p50 n/a p99 %.2f", label, s.p99);
        else std::snprintf(buf, sizeof(buf), "%s p50 n/a p99 n/a", label);
        return std::string(buf);
    };
    auto zoneSplit = [&](const char* zone) {
        for (const auto& kv : splits) if (kv.first == zone) return kv.second;
        return Split{};
    };
    out("frame-split " + one("frame", frameSplit) + " | " + one("update", zoneSplit("cpu:update-all")) + " | " +
        one("render", zoneSplit("cpu:draw-submit")) + " | " + one("gpu", zoneSplit("gpu:frame")) + " | " +
        one("job-wait (per call, all threads)", zoneSplit("job-wait")) + " per_frame " + std::to_string(jobWaitPerFrame));
    {
        char buf[256];
        std::snprintf(buf, sizeof(buf),
            "lod: UpdateLod mean %.2f p50 %.2f p99 %.2f max %.2f per_frame %.2f ms | job-wait per_frame %.2f ms | frames >=25ms %.1f%% (%llu of %llu)",
            lodMean, lodSplit.hasP50 ? lodSplit.p50 : 0.0, lodSplit.hasP99 ? lodSplit.p99 : 0.0, lodMax, lodPerFrame,
            jobWaitPerFrame, frameCount ? 100.0 * (double)framesGe25 / (double)frameCount : 0.0,
            (unsigned long long)framesGe25, (unsigned long long)frameCount);
        out(buf);
    }
    c.check("frame-split reported", frameFound, "no frame object in profile");
    int moved = 0;
    std::string facts = "river points S0 calls wet " + std::to_string(st.wet) + " of " + std::to_string(st.samples);
    uint64_t ran = 0;
    if (const s0world::World* w = s0world::Active(); w && w->view().now && w->site()) {
        ran = w->view().now->tick - st.tick0;
        moved = w->site()->moves() - st.moves0;
        st.moves0 = w->site()->moves();
        facts += ", ticks run " + std::to_string(ran) + ", s0 behind " + std::to_string(w->behind() - st.behind0)
                 + ", window moves " + std::to_string(moved) + " this phase" + ", last build " + std::to_string(w->site()->lastBuildMs()) + " ms, last swap "
                 + std::to_string(w->site()->lastSwapMs()) + " ms, mass error " + std::to_string(w->site()->massErrorUm());
        st.tick0 = w->view().now->tick;
        st.behind0 = w->behind();
    }
    out(facts);
    c.note(phase + ": " + facts);
    if (st.walking) {
        const double due = c.wall * 40.0, simS = SimTime() - st.simAt, lost = st.frameOver + gSimDropped - st.droppedAt;
        char buf[400];
        std::snprintf(buf, sizeof(buf), "real time: wall %.1f s, sim %.1f s; water ticks due %.0f, run %llu, dropped %.0f (%.1f%%), "
                      "of them lost to the sim's frame cap %.0f; longest wait for a water tick %.0f ms, waits over 75 ms %d",
                      c.wall, simS, due, (unsigned long long)ran, std::max(0.0, due - (double)ran),
                      due > 0 ? 100.0 * std::max(0.0, due - (double)ran) / due : 0.0, lost * 40.0, st.gapMax * 1000.0, st.gaps);
        out(buf);
        c.note(phase + ": " + buf);
        st.walking = false;
    }
    if (ran) { // tick zones include the stalled calls of a build, which run no tick: divide by ticks run
        const std::string sim = "sim (tick+snapshot) " + std::to_string((tickMs + snapMs) / (double)ran) + " ms per 25 ms tick (limit 25)";
        out(sim);
        c.note(phase + ": " + sim);
    }
    if (mode != "off") {
        s0world::Diag d = s0world::DiagTake();
        for (const std::string& line : d.lines) out(line);
        auto stats = [&](const std::string& what, std::vector<double> v) {
            std::sort(v.begin(), v.end());
            auto pct = [&](double p) { return v.empty() ? 0.0 : v[(size_t)(p * (double)(v.size() - 1) + 0.5)]; };
            char buf[160];
            std::snprintf(buf, sizeof(buf), "%s: n %zu, p50 %.2f, p95 %.2f, p99 %.2f, max %.2f ms", what.c_str(), v.size(),
                          pct(0.5), pct(0.95), pct(0.99), v.empty() ? 0.0 : v.back());
            out(buf);
            c.note(phase + ": " + buf);
        };
        stats("tick during builds", d.buildTickMs);
        stats("tick with no build", d.otherTickMs);
        stats("real holds (old window stopped)", d.holdMs);
        double held = 0;
        for (const double h : d.holdMs) held += h;
        const std::string hl = "real holds " + std::to_string(d.holdMs.size()) + ", hold ms total " + std::to_string(held);
        out(hl);
        c.note(phase + ": " + hl);
        const std::string cu = "longest catch-up: " + std::to_string(d.maxStepTicks) + " ticks in one step, longest step "
                               + std::to_string(d.maxStepMs) + " ms, longest run of frames without the water's tick "
                               + std::to_string(st.behindMax);
        out(cu);
        c.note(phase + ": " + cu);
        st.behindRun = st.behindMax = 0;
    }
    if (mode != "off" && phase == "walk") {
        c.check("S0 water beside the walk", st.wet > 0, facts);
        c.check("the window moved during the walk", moved > 0, std::to_string(moved));
        c.check("more than 200 ticks walked", ran > 200, std::to_string(ran));
    }
    if (mode != "off" && phase == "sprint") c.check("6 window moves or more in the sprint", moved >= 6, std::to_string(moved));
    if (f) std::fclose(f);
    Profiler_SlowFrames(0.0, "", "");
    st.samples = st.wet = 0;
    Profiler_Reset();
}

// Wall and sim time of the step
void Times(ScenarioCtx& c, const std::string& mode, const std::string& phase) {
    const std::string l = "S0COST " + mode + " " + phase + " wall " + std::to_string(c.wall) + " s for sim " + std::to_string(c.t) + " s";
    std::printf("%s\n", l.c_str());
    if (FILE* f = std::fopen(("s0cost_" + mode + ".txt").c_str(), "a")) {
        std::fprintf(f, "%s\n", l.c_str());
        std::fclose(f);
    }
    c.note(l);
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
            // diag (#5655): A = the build grid's settle helpers behind the live tick's (priority 1.0 for 0.0), B = 4 threads a pass
            const bool a = mode == "window-a" || mode == "window-ab", b = mode == "window-b" || mode == "window-ab";
            swe::gSettlePriority = a ? 1.0f : 0.0f;
            swe::gSettleCap = b ? 4 : 0;
            std::printf("S0COST %s settle helpers: priority %.1f, cap %d (0 = all)\n", mode.c_str(), a ? 1.0 : 0.0, b ? 4 : 0);
            gS0WorkerCap = 0;
            if (mode == "window-capped") {
                const unsigned threads = WorldJobs().threadCount();
                gS0WorkerCap = std::max(1, ((int)threads + 1) / 2);
                std::printf("S0COST window-capped pool %u workers, cap %d threads (was %d)\n", threads, (int)gS0WorkerCap.load(), (int)threads + 1);
            }
        }
        Stand(c, *st, 0.0f);
        c.waitingForWall("the ground and S0");
        if (!(c.t > 2.0 && WorldIdle() && Ready(mode))) return false;
        c.check("a path along the river", st->path.size() > (size_t)kWalkM, std::to_string(st->path.size()));
        for (float m = 0.0f; m <= kWalkM; m += 5.0f) Sample(c, *st, m); // is there S0 water along the path at all?
        if (mode != "off") c.check("S0 water along the path", st->wet > 0, std::to_string(st->wet) + " of " + std::to_string(st->samples));
        Report(c, *st, mode, "load");
        if (const s0world::World* w = s0world::Active()) st->lastBehind = w->behind();
        return true;
    });
    s.step("walk the bank", 120.0, [st, mode](ScenarioCtx& c) {
        RealFrame(c, *st, mode, "walk");
        const float m = (float)c.wall * kWalkMs;
        Stand(c, *st, m);
        if (const s0world::World* w = s0world::Active()) {
            st->behindRun = w->behind() > st->lastBehind ? st->behindRun + 1 : 0;
            st->behindMax = std::max(st->behindMax, st->behindRun);
            st->lastBehind = w->behind();
        }
        if (c.frame % 30 == 0) Sample(c, *st, m);
        if (m < WalkM()) return false;
        Times(c, mode, "walk");
        Report(c, *st, mode, "walk");
        if (const s0world::World* w = s0world::Active()) st->lastBehind = w->behind();
        return true;
    });
    s.step("sprint on", 120.0, [st, mode](ScenarioCtx& c) {
        RealFrame(c, *st, mode, "sprint");
        const float m = kWalkM + (float)c.wall * kSprintMs;
        Stand(c, *st, m, kWalkM + kSprintM);
        if (const s0world::World* w = s0world::Active()) {
            st->behindRun = w->behind() > st->lastBehind ? st->behindRun + 1 : 0;
            st->behindMax = std::max(st->behindMax, st->behindRun);
            st->lastBehind = w->behind();
        }
        if (c.frame % 30 == 0) Sample(c, *st, m);
        if (m < kWalkM + kSprintM) return false;
        Times(c, mode, "sprint");
        Report(c, *st, mode, "sprint");
        gScenarioCamera = false;
        gFixedFrameTime = 1.0f / 60.0f;
        gS0WorkerCap = 0; // cap off for other modes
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
SCENARIO("world/s0-cost-window-capped") {
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    Cost(s, "window-capped");
}
SCENARIO("world/s0-cost-window-a") {
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    Cost(s, "window-a");
}
SCENARIO("world/s0-cost-window-b") {
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    Cost(s, "window-b");
}
SCENARIO("world/s0-cost-window-ab") {
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    Cost(s, "window-ab");
}
