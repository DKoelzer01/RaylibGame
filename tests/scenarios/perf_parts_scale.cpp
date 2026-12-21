// perf/parts-scale (#3564): N parts as a town of 500-part buildings on a 24 m grid (one plot each) or as one mega plot.
// Env: RAYLIBGAME_PARTS_SCALE_N (default 10000), RAYLIBGAME_PARTS_SCALE_LAYOUT (town | mega), RAYLIBGAME_PARTS_SCALE_SEED (42).
#include "scenario.h"
#include "gpumem.h"
#include "plots.h"
#include "factory.h"
#include "fluid.h"
#include "profiler.h"
#include "waterworks.h"
#include "scene.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace {
using Clock = std::chrono::steady_clock;
double MsSince(Clock::time_point t0) { return std::chrono::duration<double, std::milli>(Clock::now() - t0).count(); } // wall-clock: a timing metric
constexpr int kPerBuilding = 500, kPitchCells = 48; // a building every 24 m
struct St {
    int n = 10000; bool mega = false; unsigned seed = 42;
    Vector3 dir{}, east{}, north{}; float ground = 0.0f, half = 0.0f; // half: half the build's width (m)
    int buildings = 0, side = 0, mid = 0;
    std::vector<Plot*> plots; // per building (mega: the same plot for all)
    int next = 0, placed = 0, skipped = 0, frames = 0, stable = 0;
    long lastBuilds = 0;
    bool placing = true;
    Clock::time_point t0, last;
    double placeMs = 0.0, worstMs = 0.0, rss0 = 0.0, commit0 = 0.0;
} S;
// Cell i (0..499) of a hollow 10x10x10-cell shell: floor, 8 wall rings, roof, then 12 cells inside on the floor.
Int3 ShellCell(int i) {
    if (i < 100) return { i % 10, 0, i / 10 };
    if (i < 388) {
        const int k = i - 100, y = 1 + k / 36, j = k % 36;
        if (j < 10) return { j, y, 0 };
        if (j < 18) return { 9, y, j - 9 };
        if (j < 28) return { 27 - j, y, 9 };
        return { 0, y, 36 - j };
    }
    if (i < 488) return { (i - 388) % 10, 9, (i - 388) / 10 };
    return { 2 + (i - 488) % 6, 1, 2 + ((i - 488) / 6) * 3 };
}
Int3 BuildingBase(int b) { return S.mega ? Int3{ (b % S.side) * kPitchCells, 0, (b / S.side) * kPitchCells } : Int3{ 0, 0, 0 }; }
Vector3 BuildingPos(const ScenarioCtx& c, int b) { // body-local ground point of building b's origin corner
    const float x = ((b % S.side) - S.side / 2) * 24.0f, z = ((b / S.side) - S.side / 2) * 24.0f;
    const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(S.dir, S.ground), Vector3Add(Vector3Scale(S.east, x), Vector3Scale(S.north, z))));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + 0.05f);
}
Vector3 Centre() { return Vector3Scale(S.dir, S.ground); }
void Overview(ScenarioCtx& c) {
    c.camera(Vector3Add(Centre(), Vector3Add(Vector3Scale(S.east, -(S.half + 30.0f)), Vector3Scale(S.dir, 20.0f))), Vector3Add(Centre(), Vector3Scale(S.dir, 3.0f)), S.dir);
}
struct Edit { Int3 cell{}; int part = -1, frames = 0; bool timed = false; double callMs = 0.0, frameMs = 0.0, visibleMs = -1.0; Clock::time_point t0; };
void EditCamera(ScenarioCtx& c) { // above the middle building, its roof in view
    const Vector3 at = BuildingPos(c, S.mid);
    c.camera(Vector3Add(at, Vector3Add(Vector3Scale(S.east, -12.0f), Vector3Scale(S.dir, 12.0f))), Vector3Add(at, Vector3Add(Vector3Scale(S.east, 2.5f), Vector3Scale(S.dir, 5.0f))), S.dir);
}
double Pct(std::vector<double> v, double q) { if (v.empty()) return 0.0; std::sort(v.begin(), v.end()); return v[std::min(v.size() - 1, (size_t)(q * v.size()))]; }
const char* kViews[4] = { "inside", "near", "away", "far" };
void ViewCamera(ScenarioCtx& c, int v) { // 0 in a street between buildings, 1 from 30 m outside, 2 the same spot turned away, 3 from 1 km
    const Vector3 ctr = Centre();
    const Vector3 out = Vector3Add(ctr, Vector3Add(Vector3Scale(S.east, -(S.half + 30.0f)), Vector3Scale(S.dir, 10.0f)));
    if (v == 0) {
        const Vector3 eye = Vector3Add(BuildingPos(c, S.mid), Vector3Add(Vector3Add(Vector3Scale(S.east, -6.0f), Vector3Scale(S.north, -6.0f)), Vector3Scale(S.dir, 2.0f)));
        c.camera(eye, Vector3Add(eye, Vector3Scale(S.north, 50.0f)), S.dir);
    } else if (v == 1) c.camera(out, Vector3Add(ctr, Vector3Scale(S.dir, 3.0f)), S.dir);
    else if (v == 2) c.camera(out, Vector3Add(out, Vector3Scale(S.east, -100.0f)), S.dir);
    else c.camera(Vector3Add(ctr, Vector3Add(Vector3Scale(S.east, -(S.half + 1000.0f)), Vector3Scale(S.dir, 150.0f))), ctr, S.dir);
}
void ResetScaleCounters() {
    GrassBlocker_Stats() = GrassBlockerStats{}; Fluid_SnapStats() = FluidSnapStats{}; Factory_LayoutStats() = FactoryLayoutStats{};
    Waterworks_ScanStats() = WaterworksScanStats{}; Plot_Stats() = PlotStats{};
}
// The #3564 counters and zones, divided by `per` (frames, or edits); the zone means are per call, so also their sum a frame is not formed here.
void ReportScaleCounters(ScenarioCtx& c, const std::string& tag, double per) {
    const std::string p = tag + ": ";
    const GrassBlockerStats g = GrassBlocker_Stats(); const FluidSnapStats f = Fluid_SnapStats();
    const PlotStats ps = Plot_Stats();
    c.metric(p + "grassBlockerRebuilds /", g.grassBlockerRebuilds / per);
    c.metric(p + "grassBlockerCells /", g.grassBlockerCells / per);
    c.metric(p + "grassBlockerRemeshes /", g.grassBlockerRemeshes / per);
    c.metric(p + "snapCopies /", f.snapCopies / per);
    c.metric(p + "snapCopiedCells /", f.snapCopiedCells / per);
    c.metric(p + "snapFullRebuilds /", f.snapFullRebuilds / per);
    c.metric(p + "layoutPartsScanned /", Factory_LayoutStats().layoutPartsScanned / per);
    c.metric(p + "waterworksPartsScanned /", Waterworks_ScanStats().waterworksPartsScanned / per);
    c.metric(p + "byIdCalls /", ps.byIdCalls / per);
    c.metric(p + "farDraws /", ps.farDraws / per);
    c.metric(p + "farTileDraws /", ps.farTileDraws / per);
    c.metric(p + "sectionBuilds /", ps.sectionBuilds / per);
    for (const char* z : { "grass blockers", "fluid part snaps", "factory layout", "waterworks scan", "plot remesh", "plot section build" }) {
        c.metric(p + "zone " + z + " mean", std::max(0.0, Profiler_ZoneMeanMs(z)), "ms");
        c.metric(p + "zone " + z + " max", std::max(0.0, Profiler_ZoneMaxMs(z)), "ms");
    }
}
}

SCENARIO("perf/parts-scale") {
    s.tags = { "perf", "build" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 840.0;
    s.record = false;
    s.args = { "--vram" };
    s.step("the plots", 60.0, [](ScenarioCtx& c) {
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (const char* e = getenv("RAYLIBGAME_PARTS_SCALE_N")) S.n = std::max(100, atoi(e));
        if (const char* e = getenv("RAYLIBGAME_PARTS_SCALE_LAYOUT")) S.mega = std::string(e) == "mega";
        if (const char* e = getenv("RAYLIBGAME_PARTS_SCALE_SEED")) S.seed = (unsigned)atoi(e);
        S.buildings = (S.n + kPerBuilding - 1) / kPerBuilding;
        S.side = (int)ceil(sqrt((double)S.buildings));
        S.mid = std::min(S.buildings - 1, (S.side / 2) * S.side + S.side / 2);
        S.half = S.side * 12.0f;
        S.dir = c.spawnDirLocal();
        S.east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, S.dir));
        S.north = Vector3CrossProduct(S.dir, S.east);
        S.ground = c.field->radius + c.field->elevation(S.dir);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* one = nullptr;
        for (int b = 0; b < S.buildings; ++b) {
            if (!S.mega || !one) one = c.body->plots->plotFor(BuildingPos(c, b), 0.0f, true);
            S.plots.push_back(one);
        }
        c.eq("plots made", (double)c.body->plots->plots.size(), S.mega ? 1.0 : (double)S.buildings);
        c.note(TextFormat("parts-scale: N %d, layout %s, %d buildings", S.n, S.mega ? "mega" : "town", S.buildings));
        Overview(c);
        S.rss0 = Profiler_RssMB(); S.commit0 = Profiler_CommitMB();
        Plot_Stats() = PlotStats{};
        S.t0 = S.last = Clock::now(); // wall-clock: a timing metric
        return true;
    });

    s.step("fill", 1000.0, [](ScenarioCtx& c) {
        Overview(c);
        ++S.frames;
        if (S.placing) {
            const double frameMs = MsSince(S.last);
            S.last = Clock::now(); // wall-clock: a timing metric
            if (S.frames > 1) S.worstMs = std::max(S.worstMs, frameMs); // the first frame is the world's, not the fill's
            Clock::time_point loop0 = Clock::now(); // wall-clock: a timing metric
            while (S.next < S.n) {
                const int b = S.next / kPerBuilding, i = S.next % kPerBuilding;
                const Int3 q = ShellCell(i), base = BuildingBase(b);
                const Part part{ PartType::Cube, { base.x + q.x, base.y + q.y, base.z + q.z }, 0, 0 };
                if (S.plots[b]->place(part) >= 0) ++S.placed; else ++S.skipped;
                ++S.next;
                if (S.next % 16 == 0 && MsSince(loop0) > 8.0) break; // 8 ms of wall-clock a frame, like a real edit batch
                if (MsSince(S.t0) > 300000.0) { // 300 s: stop rather than hit the step timeout
                    c.note(TextFormat("parts-scale: fill stopped at %d of %d after 300 s", S.next, S.n));
                    S.n = S.next;
                    break;
                }
            }
            if (S.next >= S.n) { S.placing = false; S.placeMs = MsSince(S.t0); S.stable = 0; }
            return false;
        }
        int dirty = 0, sections = 0; // the same plot repeats in the mega layout: count it once
        Plot* prev = nullptr;
        for (Plot* p : S.plots) { if (p == prev) continue; prev = p; dirty += p->dirtySectionCount(); sections += p->sectionCount(); }
        if (dirty == 0 || ++S.stable > 900) {
            c.eq("parts placed", S.placed, S.n - S.skipped);
            c.metric("fill: parts", S.placed);
            c.metric("fill: skipped", S.skipped);
            c.metric("fill: place wall", S.placeMs, "ms");
            c.metric("fill: place per part", 1000.0 * S.placeMs / std::max(1, S.placed), "us");
            c.metric("fill: worst frame", S.worstMs, "ms");
            c.metric("fill: frames to settle", S.stable, "frames");
            c.metric("fill: sections", sections);
            c.metric("fill: section builds", Plot_Stats().sectionBuilds);
            c.metric("fill: section build ms", Plot_Stats().buildMs, "ms");
            c.metric("fill: RSS", Profiler_RssMB() - S.rss0, "MB");
            c.metric("fill: commit", Profiler_CommitMB() - S.commit0, "MB");
            return true;
        }
        return false;
    });

    s.step("no-edit baseline", 100000.0, [](ScenarioCtx& c) { // (#3564) the same camera and frames as the edit step, no edits: what a frame costs at this size
        static int n = 0;
        static std::vector<double> ms;
        static Clock::time_point last;
        EditCamera(c);
        if (n == 0) { if (c.T < 1.0 || !WorldIdle()) return false; }
        if (n == 30) { Profiler_Reset(); ResetScaleCounters(); last = Clock::now(); } // wall-clock: a timing metric
        else if (n > 30) { ms.push_back(MsSince(last)); last = Clock::now(); } // wall-clock: a timing metric
        if (++n < 30 + 241) return false;
        c.metric("baseline: frame p50", Pct(ms, 0.5), "ms");
        c.metric("baseline: frame p99", Pct(ms, 0.99), "ms");
        c.metric("baseline: frame max", Pct(ms, 1.0), "ms");
        double sum = 0.0; for (double x : ms) sum += x;
        c.metric("baseline: frame mean", sum / ms.size(), "ms");
        c.metric("baseline: fps", 1000.0 * ms.size() / sum, "fps");
        ReportScaleCounters(c, "baseline", (double)ms.size());
        if (getenv("RAYLIBGAME_PARTS_SCALE_PROFILE")) { printf("parts-scale: profile of the no-edit baseline\n"); Profiler_PrintSummary(); fflush(stdout); }
        return true;
    });

    s.step("single edits", 100000.0, [](ScenarioCtx& c) { // 20 cubes onto the middle roof (every other one on a section face), then removed; one edit every 10 frames
        static std::vector<Edit> ed;
        static int f = 0;
        static Clock::time_point last;
        Plot* pl = S.plots[S.mid];
        const Int3 base = BuildingBase(S.mid);
        EditCamera(c);
        const double frameMs = MsSince(last);
        last = Clock::now(); // wall-clock: a timing metric
        static std::vector<double> allMs;
        if (f == 0) { Profiler_Reset(); ResetScaleCounters(); } else allMs.push_back(frameMs);
        if (!ed.empty() && !ed.back().timed) { ed.back().frameMs = frameMs; ed.back().timed = true; } // the frame the edit was made in
        for (Edit& e : ed) if (e.visibleMs < 0.0) { ++e.frames; if (!pl->sectionDirtyAt(e.cell) || e.frames > 600) e.visibleMs = MsSince(e.t0); }
        if (f++ % 10 == 5 && ed.size() < 40) {
            const int k = (int)ed.size(), j = k % 20;
            Edit e;
            e.cell = { base.x + ((j % 2) ? 0 : 5), 10, base.z + j / 2 };
            e.t0 = Clock::now(); // wall-clock: a timing metric
            if (k < 20) e.part = pl->place({ PartType::Cube, e.cell, 0, 0 }); else e.part = pl->remove(ed[k - 20].part) ? 0 : -1;
            e.callMs = MsSince(e.t0);
            ed.push_back(e);
        }
        if (ed.size() < 40 || !ed.back().timed || ed.back().visibleMs < 0.0) return false;
        for (int g = 0; g < 2; ++g) {
            std::vector<double> call, frame, vis, frames; int ok = 0;
            for (int k = g * 20; k < g * 20 + 20; ++k) { call.push_back(ed[k].callMs); frame.push_back(ed[k].frameMs); vis.push_back(ed[k].visibleMs); frames.push_back(ed[k].frames); ok += ed[k].part >= 0; }
            const std::string p = g == 0 ? "edit place: " : "edit remove: ";
            c.eq(p + "edits made", ok, 20);
            c.metric(p + "call p50", Pct(call, 0.5), "ms");
            c.metric(p + "call max", Pct(call, 1.0), "ms");
            c.metric(p + "edit frame p50", Pct(frame, 0.5), "ms");
            c.metric(p + "edit frame p99", Pct(frame, 0.99), "ms");
            c.metric(p + "edit frame max", Pct(frame, 1.0), "ms");
            c.metric(p + "to visible p50", Pct(vis, 0.5), "ms");
            c.metric(p + "to visible max", Pct(vis, 1.0), "ms");
            c.metric(p + "frames to visible max", Pct(frames, 1.0), "frames");
        }
        c.metric("edits: all frames p50", Pct(allMs, 0.5), "ms");
        c.metric("edits: all frames p99", Pct(allMs, 0.99), "ms");
        c.metric("edits: all frames max", Pct(allMs, 1.0), "ms");
        ReportScaleCounters(c, "edits (per edit)", 40.0);
        if (getenv("RAYLIBGAME_PARTS_SCALE_PROFILE")) { printf("parts-scale: profile of the edit window\n"); Profiler_PrintSummary(); fflush(stdout); }
        return true;
    });

    for (int v = 0; v < 4; ++v) s.step(std::string("view ") + kViews[v], 100000.0, [v](ScenarioCtx& c) {
        static int warm[4] = {}, n[4] = {};
        static std::vector<double> ms;
        static Clock::time_point last;
        static double calls = 0.0;
        ViewCamera(c, v);
        if (n[v] == 0) { // warm: 30 frames and an idle world (the far view streams new ground), at most 900 frames
            if (++warm[v] < 30 || (!WorldIdle() && warm[v] < 900)) return false;
            Profiler_Reset(); Plot_Stats() = PlotStats{}; ms.clear(); calls = 0.0;
            last = Clock::now(); // wall-clock: a timing metric
            n[v] = 1;
            return false;
        }
        ms.push_back(MsSince(last));
        last = Clock::now(); // wall-clock: a timing metric
        calls += c.world.lastDrawCalls;
        static const int window = getenv("RAYLIBGAME_PARTS_SCALE_FRAMES") ? std::max(30, atoi(getenv("RAYLIBGAME_PARTS_SCALE_FRAMES"))) : 120; // longer: a sampler can attach
        if (++n[v] <= window) return false;
        std::vector<double> sorted = ms;
        std::sort(sorted.begin(), sorted.end());
        double sum = 0.0; for (double x : sorted) sum += x;
        const std::string p = std::string(kViews[v]) + ": ";
        c.metric(p + "frame mean", sum / sorted.size(), "ms");
        c.metric(p + "frame p95", sorted[(size_t)(0.95 * sorted.size())], "ms");
        c.metric(p + "frame max", sorted.back(), "ms");
        for (const char* z : { "Shadow pass", "Main pass", "cpu:parts", "gpu:parts", "gpu:shadow", "gpu:shadow:far", "gpu:shadow:near", "gpu:shadow:wide", "plot remesh" }) c.metric(p + z, std::max(0.0, Profiler_ZoneMeanMs(z)), "ms");
        const PlotStats st = Plot_Stats();
        c.metric(p + "lit part draws a frame", st.litDraws / (double)sorted.size());
        c.metric(p + "far: section draws a frame", st.farDraws / (double)sorted.size());
        c.metric(p + "shadow part draws a frame", st.depthDraws / (double)sorted.size());
        c.metric(p + "draw calls a frame", calls / (double)sorted.size());
        if (getenv("RAYLIBGAME_PARTS_SCALE_PROFILE")) { printf("parts-scale: profile of view %s\n", kViews[v]); Profiler_PrintSummary(); fflush(stdout); } // the zones of this view's 120-frame window
        return true;
    });

    s.step("save and load", 100000.0, [](ScenarioCtx& c) { // write the whole set out and read it back: round-trip cost at scale
        PlotSet& ps = *c.body->plots;
        const int before = ps.partCount();
        // tmpfile() fails on Windows (it writes to the drive root), so a file in the temp dir, removed below.
        const char* tmpDir = getenv("TEMP") ? getenv("TEMP") : getenv("TMPDIR") ? getenv("TMPDIR") : ".";
        const std::string path = std::string(tmpDir) + "/raylibgame-parts-scale-save.tmp";
        FILE* f = fopen(path.c_str(), "w+b");
        if (!f) { c.note(TextFormat("parts-scale: could not open %s", path.c_str())); return true; }
        double saveMs = 0.0, loadMs = 0.0;
        Clock::time_point t = Clock::now(); // wall-clock: a timing metric
        ps.save(f);
        saveMs = MsSince(t);
        long bytes = ftell(f);
        rewind(f);
        PlotSet loaded;
        t = Clock::now(); // wall-clock: a timing metric
        bool ok = loaded.load(f);
        loadMs = MsSince(t);
        fclose(f);
        remove(path.c_str());
        c.eq("save/load ok", ok ? 1 : 0, 1);
        c.eq("save/load parts", loaded.partCount(), before);
        c.metric("save: wall", saveMs, "ms");
        c.metric("load: wall", loadMs, "ms");
        c.metric("save: bytes", bytes / 1048576.0, "MB");
        c.metric("save: per part", 1000.0 * saveMs / std::max(1, before), "us");
        c.metric("load: per part", 1000.0 * loadMs / std::max(1, before), "us");
        return true;
    });
}
