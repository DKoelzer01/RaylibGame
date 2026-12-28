// preview/perf (#2516): frame times along the preview's walked route, and fixed viewpoints.
//   game --scenario preview/perf --baked-preview <file>   the route's points and the passage of the file, then the views
//   RAYLIBGAME_PERF_BASE=1 game --scenario preview/perf   the same turns and length on the normal world, from its spawn
// RAYLIBGAME_PERF_FROM=N starts the route walk at its point N (tells a place's long frame from a time's).
// Real clock (--fixed-dt 0): the player walks at game speed, so the streaming load per second is the player's.
// In the run folder: frames.csv (one row per walked frame), memory.txt, shots/<view>.png.
#include "scenario.h"
#include "bakedpreview.h"
#include "player.h"
#include "playerinput.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <string>
#include <vector>

namespace {
constexpr uint64_t kWalk = 1ull << (int)Act::Forward, kHop = 1ull << (int)Act::Jump;
struct At { double x, y, z; }; // z: the floor; unused on the normal world (its surface is asked)
struct Run {
    bool base = false;
    Vector3 u{}, e{}, n{}; // normal world: the spawn's direction and its tangent frame
    std::vector<At> route, passage;
    size_t from = 0; // RAYLIBGAME_PERF_FROM
    size_t at = 0; double best = 1e18, bestT = 0, start = 0, last = 0; int stuck = 0, frames = 0, hold = 0;
    std::vector<double> ms; // frames of the current leg, without those just after a teleport
    FILE* csv = nullptr;
} run;

// x, y: the file's stack metres; on the normal world, metres east and north of the route's first point.
Vector3 Dir(const PlanetField& f, double x, double y) {
    if (!run.base) return f.preview->toDir(x, y, f.radius);
    const double dx = x - run.route[0].x, dy = y - run.route[0].y;
    return Vector3Normalize(Vector3Add(Vector3Scale(run.u, f.radius), Vector3Add(Vector3Scale(run.e, (float)dx), Vector3Scale(run.n, (float)dy))));
}
Vector3 Local(const PlanetField& f, double x, double y, double z) { return Vector3Scale(Dir(f, x, y), f.radius + (float)z); }
void Feet(ScenarioCtx& c, double& x, double& y, double& z) {
    const Vector3 p = c.body->toLocalD(player.position).toFloat();
    const Vector3 d = Vector3Normalize(p);
    z = Vector3Length(p) - c.field->radius;
    if (!run.base) { c.field->preview->toStack(d, c.field->radius, x, y); return; }
    const double k = c.field->radius / Vector3DotProduct(d, run.u);
    x = run.route[0].x + k * Vector3DotProduct(d, run.e);
    y = run.route[0].y + k * Vector3DotProduct(d, run.n);
}
void Stand(ScenarioCtx& c, const At& a, double up) {
    const double z = run.base ? c.field->elevation(Dir(*c.field, a.x, a.y)) : a.z;
    player.flyMode = false;
    player.placeAt(c.world, *c.body, c.body->toWorld(Local(*c.field, a.x, a.y, z + up)));
}
double Load1() {
    double v = -1;
    if (FILE* f = fopen("/proc/loadavg", "r")) { if (fscanf(f, "%lf", &v) != 1) v = -1; fclose(f); }
    return v;
}
void Memory(ScenarioCtx& c, const char* when) {
    FILE* out = fopen((Scenario_RunDir() + "/memory.txt").c_str(), "a");
    if (!out) return;
    fprintf(out, "[%s] load1 %.2f\n", when, Load1());
    char line[256];
    if (FILE* f = fopen("/proc/self/status", "r")) {
        while (fgets(line, sizeof line, f)) {
            if (strncmp(line, "VmRSS:", 6) && strncmp(line, "VmHWM:", 6)) continue;
            fputs(line, out);
            c.metric(std::string(when) + (line[2] == 'R' ? ": resident memory (MB)" : ": peak resident memory (MB)"), atof(line + 6) / 1024.0, "MB");
        }
        fclose(f);
    }
    std::error_code ec; // the driver's own count of the GPU buffers, where it gives one (i915, amdgpu)
    for (const auto& entry : std::filesystem::directory_iterator("/proc/self/fdinfo", ec))
        if (FILE* f = fopen(entry.path().string().c_str(), "r")) {
            while (fgets(line, sizeof line, f))
                if (!strncmp(line, "drm-", 4)) fprintf(out, "%s %s", entry.path().filename().string().c_str(), line);
            fclose(f);
        }
    if (FILE* p = popen("nvidia-smi --query-gpu=name,memory.used,utilization.gpu --format=csv,noheader 2>&1", "r")) {
        while (fgets(line, sizeof line, p)) fprintf(out, "nvidia-smi: %s", line);
        pclose(p);
    }
    fclose(out);
}

// One frame of a leg: its time, then the walk. True when the leg is over.
bool Walk(ScenarioCtx& c, const char* leg, const std::vector<At>& pts, double reach) {
    double x, y, z; Feet(c, x, y, z);
    const double now = GetTime(); // wall-clock: a frame time is what the machine takes, not sim time
    if (run.last > 0) {
        const double ms = (now - run.last) * 1000.0;
        if (run.csv) fprintf(run.csv, "%s,%d,%.3f,%zu,%.1f,%.1f,%.1f,%d,%.2f\n", leg, run.frames, ms, run.at, x, y, z, run.hold > 0, Load1());
        if (run.hold == 0) run.ms.push_back(ms);
    }
    run.last = now; ++run.frames;
    if (run.hold > 0) --run.hold;
    if (run.at < pts.size()) {
        const At& n = pts[run.at];
        const double d = std::hypot(n.x - x, n.y - y);
        if (d < reach) { ++run.at; run.best = 1e18; run.bestT = c.t; gFakeHeld &= ~kHop; return false; }
        const Vector3 p = c.body->toLocalD(player.position).toFloat();
        const Vector3 eye = Vector3Scale(Vector3Normalize(p), Vector3Length(p) + player.eyeHeight);
        player.forward = c.body->dirToWorld(Vector3Normalize(Vector3Subtract(Local(*c.field, n.x, n.y, z + player.eyeHeight), eye)));
        gFakeHeld |= kWalk;
        if (d < run.best - 0.3) { run.best = d; run.bestT = c.t; gFakeHeld &= ~kHop; }
        else if (c.t - run.bestT > 6.0) {
            ++run.stuck;
            char t[96]; snprintf(t, sizeof t, "%s: could not pass before point %zu at %.0f %.0f", leg, run.at, x, y);
            c.note(t);
            Stand(c, n, 0.8);
            ++run.at; run.best = 1e18; run.bestT = c.t; run.hold = 60; gFakeHeld &= ~kHop;
        } else if (c.t - run.bestT > 1.0) {
            if (fmod(c.t, 1.0) < 0.3) gFakeHeld |= kHop; else gFakeHeld &= ~kHop;
        }
        return false;
    }
    gFakeHeld = 0; gScenarioInput = false;
    std::vector<double> s = run.ms;
    if (s.empty()) return true;
    std::sort(s.begin(), s.end());
    double sum = 0; for (double v : s) sum += v;
    const std::string l = leg;
    c.metric(l + ": frames", (double)s.size());
    c.metric(l + ": frame time mean (ms)", sum / s.size(), "ms");
    c.metric(l + ": frame time p95 (ms)", s[(size_t)(0.95 * (s.size() - 1))], "ms");
    c.metric(l + ": frame time p99 (ms)", s[(size_t)(0.99 * (s.size() - 1))], "ms");
    c.metric(l + ": frame time worst (ms)", s.back(), "ms");
    c.metric(l + ": places not passed", run.stuck);
    c.metric(l + ": walk time (s)", c.T - run.start, "s");
    return true;
}
void Begin(ScenarioCtx& c, size_t first) {
    run.at = first; run.best = 1e18; run.bestT = 0; run.start = c.T; run.last = 0; run.stuck = 0; run.hold = 30; run.ms.clear();
    gScenarioInput = true;
}
// True on a step's first frame. (c.t is already one frame long then: under the real clock it can be over any small bound.)
bool Fresh(const ScenarioCtx& c) {
    static int step = -1;
    if (c.stepIndex == step) return false;
    step = c.stepIndex;
    return true;
}
// Stand at a leg's first point and wait for the world round it.
bool StandAndSettle(ScenarioCtx& c, const At& a) {
    static int frames = 0;
    if (Fresh(c)) { Stand(c, a, 0.8); frames = 0; }
    c.waitingFor("the terrain round the start");
    return ++frames >= 90 && player.grounded && WorldIdle();
}
} // namespace

SCENARIO("preview/perf") {
    s.tags = { "preview", "local" }; // needs an export file, or RAYLIBGAME_PERF_BASE=1
    s.world = ScenarioWorld::Planet;
    s.args = { "--day", "--no-hud", "--window", "1920", "1080", "--fixed-dt", "0" };
    s.env = { { "RAYLIBGAME_FLUID_LOCKSTEP", "0" } }; // as in play: no CPU wait on the GPU's fluid step
    s.record = false;
    s.needsRender = true;
    s.timeout = 2400.0;

    s.step("settle", 600.0, [](ScenarioCtx& c) {
        const char* base = getenv("RAYLIBGAME_PERF_BASE");
        run.base = !c.field->preview && base && *base == '1';
        if (!c.field->preview && !run.base) { c.skip("no --baked-preview file and no RAYLIBGAME_PERF_BASE: nothing was measured"); return true; }
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        if (run.base) {
            if (FILE* f = fopen("tests/scenarios/preview_route.txt", "r")) {
                char line[128]; double x, y;
                while (fgets(line, sizeof line, f)) if (sscanf(line, "%lf %lf", &x, &y) == 2) run.route.push_back({ x, y, 0 });
                fclose(f);
            }
            run.u = Vector3Normalize(c.body->toLocalD(player.position).toFloat());
            run.e = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, run.u));
            run.n = Vector3CrossProduct(run.u, run.e);
        } else {
            char name[16];
            for (int k = 0;; ++k) {
                snprintf(name, sizeof name, "w%03d", k);
                const bakedfile::Point* p = c.field->preview->point(name);
                if (!p) break;
                run.route.push_back({ p->x, p->y, p->z });
            }
            for (const bakedfile::Segment& g : c.field->preview->passage()) run.passage.push_back({ g.bx, g.by, g.bz });
        }
        if (!c.check("a route to walk", run.route.size() > 1)) { c.fail("no route"); return true; }
        if (const char* from = getenv("RAYLIBGAME_PERF_FROM")) run.from = std::min((size_t)std::max(0, atoi(from)), run.route.size() - 1);
        double length = 0;
        for (size_t i = 1; i < run.route.size(); ++i) length += std::hypot(run.route[i].x - run.route[i - 1].x, run.route[i].y - run.route[i - 1].y);
        c.metric("route length (m)", length, "m");
        c.note(run.base ? "the normal world, from its spawn" : "the preview world");
        run.csv = fopen((Scenario_RunDir() + "/frames.csv").c_str(), "w");
        if (run.csv) fprintf(run.csv, "leg,frame,ms,point,x,y,z,after_teleport,load1\n");
        Memory(c, "at start");
        return true;
    });
    s.step("stand at the start", 600.0, [](ScenarioCtx& c) {
        if (run.route.empty() || !StandAndSettle(c, run.route[run.from])) return run.route.empty();
        Begin(c, run.from);
        return true;
    });
    s.step("walk the route", 1500.0, [](ScenarioCtx& c) {
        if (run.route.empty() || !Walk(c, "route", run.route, 2.0)) return run.route.empty();
        Memory(c, "after the route");
        return true;
    });
    s.step("stand before the passage", 600.0, [](ScenarioCtx& c) {
        if (run.passage.empty()) return true;
        const bakedfile::Point* p = c.field->preview->point("mouth");
        if (!p || !StandAndSettle(c, { p->x, p->y, p->z })) return !p;
        double x, y, z; Feet(c, x, y, z);
        size_t first = 0; double nearest = 1e18;
        for (size_t i = 0; i < run.passage.size(); ++i) {
            const double d = std::hypot(run.passage[i].x - x, run.passage[i].y - y);
            if (d < nearest) { nearest = d; first = i; }
        }
        Begin(c, first);
        return true;
    });
    s.step("walk the passage", 600.0, [](ScenarioCtx& c) {
        if (run.passage.empty() || !Walk(c, "passage", run.passage, 1.6)) return run.passage.empty();
        Memory(c, "after the passage");
        return true;
    });
    s.step("close the log", 5.0, [](ScenarioCtx&) {
        if (run.csv) { fclose(run.csv); run.csv = nullptr; }
        return true;
    });
    for (int k = 0; k < 8; ++k) { // the views of tests/scenarios/preview_views.txt, after the timed walks
        s.step("view " + std::to_string(k), 600.0, [k](ScenarioCtx& c) {
            if (!c.field->preview) return true;
            static char name[32]; static double v[6]; static int frames = 0; static bool have = false;
            if (Fresh(c)) {
                have = false; frames = 0;
                if (FILE* f = fopen("tests/scenarios/preview_views.txt", "r")) {
                    char line[160]; int i = 0;
                    while (!have && fgets(line, sizeof line, f)) {
                        if (line[0] == '#' || sscanf(line, "%31s %lf %lf %lf %lf %lf %lf", name, &v[0], &v[1], &v[2], &v[3], &v[4], &v[5]) != 7) continue;
                        have = i++ == k;
                    }
                    fclose(f);
                }
            }
            if (!have) { c.check("view " + std::to_string(k) + " is in preview_views.txt", false); return true; }
            const Vector3 eye = Local(*c.field, v[0], v[1], v[2]);
            c.camera(eye, Local(*c.field, v[3], v[4], v[5]), Vector3Normalize(eye));
            player.forward = c.body->dirToWorld(Vector3Normalize(Vector3Subtract(Local(*c.field, v[3], v[4], v[5]), eye)));
            c.waitingFor("the terrain round the view");
            if (++frames < 180 || c.t < 5.0 || !WorldIdle()) return false;
            c.shot(name, 100.0);
            return true;
        });
    }
    s.step("done", 5.0, [](ScenarioCtx& c) {
        if (c.field->preview) c.eq("terrain generator calls on the preview world", (double)c.field->preview->generatorCallCount(), 0.0);
        return true;
    });
}
