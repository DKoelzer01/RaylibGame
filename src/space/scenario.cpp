// Tier 2 scenario runner (#870); see scenario.h.
#include "scenario.h"
#include "audio.h"
#include "cliptelemetry.h"
#include "envflag.h"
#include "factory.h"
#include "erosion.h"
#include "survival.h"
#include "waterfield.h"
#include "s0sites.h"
#include "s0world.h"
#include "fluid.h"
#include "player.h"
#include "playersession.h"
#include "recorder.h"
#include "scene.h"
#include "simclock.h"
#include "voxel.h"
#include "world.h"
#include "profiler.h"
#include "mainbudget.h"
#include "gputimer.h"
#include "envflag.h"
#include "headless.h"
#include "glcaps.h"
#include "startphases.h"
#include "picturemetrics.h"
#include "plots.h"
#include "scenetarget.h"
#include "net.h"

#include <raymath.h>
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <map>
#include <memory>
#include <atomic>
#include <mutex>
#include <set>
#include <thread>

extern const char* kGameVersion;
int ScenarioProc_Run(const std::string& cmdline, double timeoutSec);
// (#1054) A scenario's timeout is sim time (fixed dt): a loaded machine ran fluid/flow-meter at a third of real time and it
// timed out on the wall clock while simulating fine. Wall time is only a backstop for a run that stops advancing: this
// many times the timeout (RAYLIBGAME_SCENARIO_WALL_X).
static double WallFactor() { static const double f = getenv("RAYLIBGAME_SCENARIO_WALL_X") ? std::max(1.0, atof(getenv("RAYLIBGAME_SCENARIO_WALL_X"))) : 4.0; return f; }
std::string ScenarioProc_Exe();
int ScenarioProc_Pid();
double ScenarioProc_HostLoad();
int ScenarioReport_Main(int argc, char** argv); // scenarioreport.cpp
int ScenarioAB_Main(int argc, char** argv);     // scenarioab.cpp (#871)

namespace fs = std::filesystem;
void Scenario_LegacySetup();  // (below: the legacyDrives mode)
void Scenario_LegacyFinish();

// (#4997) Shots that only became their baseline: they pass, but nothing was compared.
static int NotCompared(const std::vector<ScenarioCheck>& checks) {
    int n = 0;
    for (const auto& k : checks) n += k.recorded ? 1 : 0;
    return n;
}
std::string FailedChecksReason(const std::vector<ScenarioCheck>& checks) {
    constexpr int kNamed = 3; // more names would push the timing tail of the verdict line out of the logs' grep width
    int failed = 0;
    std::string names;
    for (const auto& k : checks) {
        if (k.pass) continue;
        if (failed++ < kNamed) names += (names.empty() ? "" : "; ") + k.name;
    }
    std::string r = std::to_string(failed) + " of " + std::to_string(checks.size()) + " checks failed";
    if (failed > 0) r += ": " + names;
    if (failed > kNamed) r += " and " + std::to_string(failed - kNamed) + " more";
    return r;
}

const char* Scenario_NotListeningFailure(bool netAvailable) {
    return netAvailable ? "the host is not listening on a build with GameNetworkingSockets (network init failed, or its port is taken)" : nullptr;
}
void Scenario_NotListening(ScenarioCtx& c) {
    if (const char* why = Scenario_NotListeningFailure(Net_Available())) c.fail(why);
    else c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
}

// (#2130) A scenario that looks at the screen: it must draw even in a no-render tier. visual/ and light/ judge pictures;
// perf/ measures frame and pass times, and the draw is most of what they time.
static bool NeedsPictures(const ScenarioDef& d) {
    if (d.needsRender || d.legacyDrives || d.hasTag("visual")) return true;
    for (const char* area : { "visual/", "light/", "perf/" }) if (d.name.rfind(area, 0) == 0) return true;
    return false;
}

// (#3408) RAYLIBGAME_SCENARIO_PICTURES=skip on a runner that can't draw (the PC runner, WSL D3D12); =only in the server
// GPU job, which runs those. Unset or any other value: every match runs.
static bool PictureFilterKeeps(const char* mode, bool needsPictures) {
    if (!mode) return true;
    if (strcmp(mode, "skip") == 0) return !needsPictures;
    if (strcmp(mode, "only") == 0) return needsPictures;
    return true;
}

// (#3537) RAYLIBGAME_SCENARIO_GPU_FLUID=skip in the runner's cpu job, where fluid may run on the CPU path:
// tag:/all selections leave out scenarios needing the GPU fluid step; unset or other: every match runs.
static bool GpuFluidFilterKeeps(const char* mode, bool needsGpuFluid) {
    if (!mode) return true;
    if (strcmp(mode, "skip") == 0) return !needsGpuFluid;
    return true;
}

// (#4964) GL_RENDERER naming a software rasterizer: a perf/ or gpu-only scenario's numbers are
// meaningless there, so the run reports SKIP ("software renderer") instead of FAIL.
static bool SoftwareRendererSkips(const std::string& renderer, const ScenarioDef& d) {
    std::string r = renderer;
    for (char& c : r) c = (char)tolower((unsigned char)c); // GL_RENDERER casing varies (LLVMPIPE, SwiftShader)
    if (r.find("llvmpipe") == std::string::npos && r.find("softpipe") == std::string::npos &&
        r.find("swiftshader") == std::string::npos && r.find("software rasterizer") == std::string::npos) return false;
    return d.name.rfind("perf/", 0) == 0 || d.hasTag("gpu-only");
}

namespace {

struct Entry { std::string name, file; ScenarioBuild build; };
std::vector<Entry>& Registry() { static std::vector<Entry> r; return r; }

ScenarioDef Built(const Entry& e) {
    ScenarioDef d;
    d.name = e.name; d.file = e.file;
    e.build(d);
    return d;
}
std::vector<ScenarioDef> AllDefs() {
    std::vector<ScenarioDef> out;
    for (const Entry& e : Registry()) out.push_back(Built(e));
    std::sort(out.begin(), out.end(), [](const ScenarioDef& a, const ScenarioDef& b) { return a.name < b.name; });
    return out;
}
// (#2121) RAYLIBGAME_SCENARIO_SKIP_FILE: a file of scenario names (one a line, # comments; tools/ci/nightly_scenarios.txt)
// that a tag:TAG or all selection leaves out. A scenario named outright still runs (a PR's own scenarios, the nightly's list).
static std::set<std::string> SkipList() {
    std::set<std::string> out;
    const char* path = getenv("RAYLIBGAME_SCENARIO_SKIP_FILE");
    if (!path || !*path) return out;
    FILE* f = fopen(path, "r");
    if (!f) { printf("scenario: skip list %s not found: nothing is skipped\n", path); return out; }
    char line[512];
    while (fgets(line, sizeof line, f)) {
        std::string s(line);
        if (const size_t h = s.find('#'); h != std::string::npos) s.resize(h);
        const size_t a = s.find_first_not_of(" \t\r\n"), b = s.find_last_not_of(" \t\r\n");
        if (a != std::string::npos) out.insert(s.substr(a, b - a + 1));
    }
    fclose(f);
    return out;
}
// sel: a name, tag:TAG, all, or several of those separated by commas.
std::vector<ScenarioDef> Matching(const std::string& sel) {
    std::vector<std::string> parts;
    for (size_t a = 0; a <= sel.size();) { const size_t b = std::min(sel.find(',', a), sel.size()); if (b > a) parts.push_back(sel.substr(a, b - a)); a = b + 1; }
    const std::set<std::string> skip = SkipList();
    const char* pic = getenv("RAYLIBGAME_SCENARIO_PICTURES");
    const char* gpu = getenv("RAYLIBGAME_SCENARIO_GPU_FLUID");
    std::vector<ScenarioDef> out;
    std::string skipped, leftPic, leftGpu;
    for (ScenarioDef& d : AllDefs()) {
        bool named = false, byTag = false;
        for (const std::string& p : parts) {
            if (p == d.name) named = true;
            else if (p == "all" || (p.rfind("tag:", 0) == 0 && d.hasTag(p.substr(4)))) byTag = true;
        }
        if (!named && byTag && skip.count(d.name)) { skipped += (skipped.empty() ? "" : ", ") + d.name; continue; }
        if ((named || byTag) && !PictureFilterKeeps(pic, NeedsPictures(d))) { leftPic += (leftPic.empty() ? "" : ", ") + d.name; continue; }
        if (!named && byTag && !GpuFluidFilterKeeps(gpu, d.needsGpuFluid)) { leftGpu += (leftGpu.empty() ? "" : ", ") + d.name; continue; }
        if (named || byTag) out.push_back(std::move(d));
    }
    if (!skipped.empty()) printf("scenario: left out by the skip list (#2121, nightly only): %s\n", skipped.c_str());
    if (!leftPic.empty()) printf("scenario: left out by RAYLIBGAME_SCENARIO_PICTURES=%s (#3408): %s\n", pic, leftPic.c_str());
    if (!leftGpu.empty()) printf("scenario: left out by RAYLIBGAME_SCENARIO_GPU_FLUID=%s (#3537): %s\n", gpu, leftGpu.c_str());
    return out;
}

std::string JsonEsc(const std::string& s) {
    std::string o;
    for (unsigned char c : s) {
        if (c == '"' || c == '\\') { o += '\\'; o += (char)c; }
        else if (c == '\n') o += "\\n";
        else if (c == '\r') o += "\\r";
        else if (c == '\t') o += "\\t";
        else if (c < 0x20) { char b[8]; snprintf(b, sizeof b, "\\u%04x", c); o += b; }
        else o += (char)c;
    }
    return o;
}
std::string Num(double v) {
    if (!std::isfinite(v)) return "null";
    char b[64]; snprintf(b, sizeof b, "%.9g", v); return b;
}
std::string NowIso() {
    const std::time_t t = std::time(nullptr);
    char b[32]; std::strftime(b, sizeof b, "%Y-%m-%dT%H:%M:%S", std::localtime(&t)); return b;
}
std::string Stamp() {
    const std::time_t t = std::time(nullptr);
    char b[32]; std::strftime(b, sizeof b, "%Y%m%d-%H%M%S", std::localtime(&t)); return b;
}
std::string Quote(const std::string& s) { return s.find_first_of(" \t\"") == std::string::npos ? s : "\"" + s + "\""; }

// The active run (one scenario per process).
struct Run {
    bool active = false, finished = false, keep = false, record = true;
    bool keepAll = false; // (#2838) --scenario-keep: every frame of a passing run stays (keep alone: only its contact sheet)
    bool noRender = false; // (#2130) this run draws nothing (RAYLIBGAME_SCENARIO_NO_RENDER and a scenario without pictures)
    ScenarioDef def;
    std::string outDir, runDir, scratch, capture, verdict = "RUNNING", reason, keepReason, waiting, args;
    std::vector<ScenarioCheck> checks;
    std::vector<ScenarioMetric> metrics;
    std::vector<std::string> notes;
    struct StepTime { std::string name; double sim = 0.0, wall = 0.0; bool done = false; };
    std::vector<StepTime> stepTimes;
    int step = 0;
    long long simStartTick = 0, stepTick = 0; // the sim ticks of simStart and stepSim: c.T and c.t are exact multiples of 1/kSimHz (#3427)
    double simStart = -1.0, stepSim = 0.0, wallStart = 0.0, stepWall = 0.0, lastBeat = 0.0, startedAt = 0.0;
    // (#2119, #2335) Sim seconds of the current step spent held by wall-clock work: a step while the world streams or
    // builds, a loading screen, or the sim running ahead of the wall in a named wall wait (c.waitingForWall, realTime).
    // The step's deadline doesn't count them (the scenario's wall backstop still does).
    double stepHeld = 0.0, runHeld = 0.0, lastSim = -1.0, lastWall = 0.0;
    bool loadingSinceFrame = false;
    bool wallWait = false; // (#2335) the step said c.waitingForWall: its deadline counts the lesser of sim and wall
    long frames = 0;
    std::string started;
    std::string profile; // (#871) the profiler's summary, taken when the scenario finished
    std::string budgets; // (#2437) the main-thread budget scopes (MainBudget_SummaryJson), taken when it finished
    std::string gpu; // (#2433) the renderer string, read on the main thread when the world is ready (results are written from the watchdog too)
    std::string spawn; // results.json "spawn": the start's body-local direction and world seed; "" without a planet
    int width = 0, height = 0;
    double hostLoad = -1.0; // (#2433) busy cores on the machine as the run started; -1: unknown
    int loadTimeouts = 0; // (#2436) loading screens that ended on their timeout, not on readiness
    bool loadTimeoutsJudged = false;
    bool coldBakeJudged = false; // (#2434)
} R;

namespace {
long gDrawFramesSeen = 0, gDrawnFrames = 0, gForcedLeft = 0, gDrawnSinceRequest = 0;
double gDrawSeconds = 0.0;
}

double Wall() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

void Finish(const std::string& verdict, const std::string& reason);

std::string ResultsJson() {
    std::string j = "{\n";
    j += "  \"schema\": 1,\n";
    j += "  \"scenario\": \"" + JsonEsc(R.def.name) + "\",\n";
    j += "  \"file\": \"" + JsonEsc(R.def.file) + "\",\n";
    j += "  \"tags\": [";
    for (size_t i = 0; i < R.def.tags.size(); ++i) j += (i ? ", \"" : "\"") + JsonEsc(R.def.tags[i]) + "\"";
    j += "],\n";
    j += "  \"legacy_flag\": \"" + JsonEsc(R.def.legacyFlag) + "\",\n";
    j += "  \"verdict\": \"" + R.verdict + "\",\n";
    j += "  \"reason\": \"" + JsonEsc(R.reason) + "\",\n";
    j += "  \"build\": \"" + JsonEsc(kGameVersion) + "\",\n";
    j += "  \"started\": \"" + R.started + "\",\n";
    j += "  \"seed\": " + std::to_string(R.def.seed) + ",\n";
    j += "  \"world\": \"" + std::string(R.def.world == ScenarioWorld::Sandbox ? "sandbox" : "planet") + "\",\n";
    j += "  \"args\": \"" + JsonEsc(R.args) + "\",\n";
    if (!R.spawn.empty()) j += "  \"spawn\": " + R.spawn + ",\n";
    j += "  \"wall_seconds\": " + Num(R.wallStart > 0.0 ? Wall() - R.wallStart : 0.0) + ",\n";
    j += "  \"sim_seconds\": " + Num(R.simStart >= 0.0 ? SimTime() - R.simStart : 0.0) + ",\n";
    j += "  \"load_seconds\": " + Num(R.wallStart > 0.0 ? R.wallStart - R.startedAt : 0.0) + ",\n";
    // (#2433, perf review #2412 A2) Where the world start went, and (A7) what this run's timing was measured on.
    j += "  \"load\": {\"phases\": " + StartPhases::Json() + ", \"held_seconds\": " + Num(R.runHeld) + ", \"world_ready_seconds\": " +
         Num(R.wallStart > 0.0 ? R.wallStart - R.startedAt : 0.0) + "},\n";
    {
        const char* host = getenv("COMPUTERNAME"); if (!host) host = getenv("HOSTNAME");
#ifdef RAYLIBGAME_O1_BUILD
        const bool o1 = true;
#else
        const bool o1 = false;
#endif
        const char* quiet = getenv("RAYLIBGAME_QUIET_SLOT"); // set by tools/perf_check.sh under its own quiet slot; unset = not known to be quiet
        j += "  \"stamp\": {\"opt\": \"" + std::string(o1 ? "-O1" : "-O3") + "\", \"timing_valid\": " + (o1 ? "false" : "true") +
             ", \"host\": \"" + JsonEsc(host ? host : "") + "\", \"gpu\": \"" + JsonEsc(R.gpu) + "\", \"resolution\": \"" +
             std::to_string(R.width) + "x" + std::to_string(R.height) + "\", \"quiet_slot\": " + (quiet && quiet[0] == '1' ? "true" : "false") +
             ", \"host_load\": " + (R.hostLoad < 0.0 ? std::string("null") : Num(R.hostLoad)) +
             ", \"cores\": " + std::to_string(std::thread::hardware_concurrency()) + ", \"commit\": \"" + JsonEsc(kGameVersion) + "\"},\n";
    }
    j += "  \"steps\": [";
    for (size_t i = 0; i < R.stepTimes.size(); ++i)
        j += std::string(i ? ",\n    " : "\n    ") + "{\"name\": \"" + JsonEsc(R.stepTimes[i].name) + "\", \"sim_seconds\": " + Num(R.stepTimes[i].sim) +
             ", \"wall_seconds\": " + Num(R.stepTimes[i].wall) + ", \"done\": " + (R.stepTimes[i].done ? "true" : "false") + "}";
    j += R.stepTimes.empty() ? "],\n" : "\n  ],\n";
    j += "  \"shots_not_compared\": " + std::to_string(NotCompared(R.checks)) + ",\n"; // (#4997)
    j += "  \"checks\": [";
    for (size_t i = 0; i < R.checks.size(); ++i) {
        const ScenarioCheck& c = R.checks[i];
        j += std::string(i ? ",\n    " : "\n    ") + "{\"name\": \"" + JsonEsc(c.name) + "\", \"value\": " + Num(c.value) + ", \"op\": \"" + JsonEsc(c.op) +
             "\", \"expected\": \"" + JsonEsc(c.expected) + "\", \"pass\": " + (c.pass ? "true" : "false") + (c.recorded ? ", \"recorded_not_compared\": true" : "") + ", \"detail\": \"" + JsonEsc(c.detail) + "\"}";
    }
    j += R.checks.empty() ? "],\n" : "\n  ],\n";
    j += "  \"metrics\": [";
    for (size_t i = 0; i < R.metrics.size(); ++i) {
        const ScenarioMetric& m = R.metrics[i];
        j += std::string(i ? ",\n    " : "\n    ") + "{\"name\": \"" + JsonEsc(m.name) + "\", \"value\": " + Num(m.value) + ", \"unit\": \"" + JsonEsc(m.unit) +
             "\", \"lower_is_better\": " + (m.lowerIsBetter ? "true" : "false") + "}";
    }
    j += R.metrics.empty() ? "],\n" : "\n  ],\n";
    j += "  \"notes\": [";
    for (size_t i = 0; i < R.notes.size(); ++i) j += std::string(i ? ",\n    " : "\n    ") + "\"" + JsonEsc(R.notes[i]) + "\"";
    j += R.notes.empty() ? "],\n" : "\n  ],\n";
    const bool kept = R.record && (R.verdict != "PASS" || R.keep);
    j += "  \"capture\": {\"recorded\": " + std::string(R.record ? "true" : "false") + ", \"kept\": " + (kept ? "true" : "false") +
         ", \"dir\": \"" + JsonEsc(kept ? R.capture : "") + "\", \"sheet\": \"" + JsonEsc(kept && fs::exists(R.capture + "/sheet.png") ? R.capture + "/sheet.png" : "") +
         "\", \"reason\": \"" + JsonEsc(R.keepReason) + "\"}";
    const std::string prof = R.finished ? R.profile : Profiler_SummaryJson(); // (#871) the run summary; "" when off
    if (!prof.empty()) j += ",\n  \"profile\": " + prof;
    // (#2437) Each budget scope: runs, overruns and the worst one in play. The scenario gate (Tools and CI) reads these.
    j += ",\n  \"budgets\": " + (R.finished ? R.budgets : MainBudget_SummaryJson());
    j += "\n}\n";
    return j;
}
void WriteResults() {
    if (R.runDir.empty()) return;
    std::error_code ec;
    fs::create_directories(R.runDir, ec);
    const std::string path = R.runDir + "/results.json", tmp = path + ".tmp";
    if (FILE* f = fopen(tmp.c_str(), "wb")) { const std::string j = ResultsJson(); fwrite(j.data(), 1, j.size(), f); fclose(f); fs::rename(tmp, path, ec); }
}

void Finish(const std::string& verdict, const std::string& reason) {
    if (R.finished) return;
    if (R.step < (int)R.stepTimes.size()) { R.stepTimes[R.step].sim = SimTime() - R.stepSim; R.stepTimes[R.step].wall = Wall() - R.stepWall; }
    {   // (#1442) frames whose view was not normal gameplay: the camera or the player inside solid
        const ClipStats& k = ClipTelemetry_Stats();
        R.metrics.push_back({ "camera_inside_solid_frames", "frames", (double)k.cameraFrames, true });
        R.metrics.push_back({ "player_inside_solid_frames", "frames", (double)k.playerFrames, true });
        if (k.cameraFrames) R.notes.push_back(TextFormat("the camera was inside solid for %ld frames (%.2f s, t=%.2f-%.2f s, %.1f m deep at most)",
                                                         k.cameraFrames, k.cameraSeconds, k.cameraFirst, k.cameraLast, k.cameraDepthMax));
        if (k.playerFrames) R.notes.push_back(TextFormat("the player was inside solid for %ld frames (%.2f s, t=%.2f-%.2f s, %.1f m deep at most)",
                                                         k.playerFrames, k.playerSeconds, k.playerFirst, k.playerLast, k.playerDepthMax));
        if (R.def.expectNoClip && k.cameraFrames + k.playerFrames > 0 && verdict == "PASS") {
            R.checks.push_back({ "no frame with the camera or the player inside solid", "==", "0", std::to_string(k.cameraFrames) + " camera, " + std::to_string(k.playerFrames) + " player frames",
                                 (double)(k.cameraFrames + k.playerFrames), false });
            R.finished = false; Finish("FAIL", "the camera or the player was inside solid (expectNoClip)"); return;
        }
    }
    if (!R.loadTimeoutsJudged) { // (#2436) A perf or soak number taken on a world still building is no number: a timed-out
        R.loadTimeoutsJudged = true; // loading screen fails them. (Once: the FAIL below calls Finish again.)
        R.metrics.push_back({ "loading_timeouts", "screens", (double)R.loadTimeouts, true });
        const bool timed = R.def.name.rfind("perf/", 0) == 0 || R.def.name.rfind("soak/", 0) == 0;
        if (timed && R.loadTimeouts > 0 && verdict == "PASS") {
            R.checks.push_back({ "every loading screen ended on readiness, not its timeout", "==", "0", std::to_string(R.loadTimeouts), (double)R.loadTimeouts, false });
            R.finished = false; Finish("FAIL", "a loading screen ended on its timeout (the world was not ready)"); return;
        }
    }
    if (!R.coldBakeJudged) { // (#2434) After the CI warm-up step every scenario starts from a warm erosion bake: a miss is a
        R.coldBakeJudged = true; // cache that no longer matches (the 8 "second start bakes again" issues), 25+ min lost per part.
        static const bool mustHit = EnvFlag("RAYLIBGAME_BAKE_MUST_HIT"); // (the warm-up step sets it to 0)
        std::string miss;
        for (const auto& p : StartPhases::Snapshot()) if (p.name == "bake" && p.detail.rfind("MISS", 0) == 0) miss = p.detail;
        if (mustHit && !miss.empty() && !R.def.hasTag("bakes") && verdict == "PASS") { // tag "bakes": it changes world-gen on purpose
            R.checks.push_back({ "the erosion bake came from the cache", "==", "hit", miss, 1.0, false });
            R.finished = false; Finish("FAIL", "unexpected cold bake: " + miss); return;
        }
    }
    R.metrics.push_back({ "drawn_frames", "frames", (double)Scenario_DrawnFrames(), true });
    R.metrics.push_back({ "frames_seen", "frames", (double)Scenario_FramesSeen(), true });
    R.metrics.push_back({ "seconds_per_drawn_frame", "s", Scenario_DrawnFrames() ? gDrawSeconds / Scenario_DrawnFrames() : 0.0, true });
    R.notes.push_back(TextFormat("drawn %ld of %ld frames (%.3f s per drawn frame)", Scenario_DrawnFrames(), Scenario_FramesSeen(),
                                 Scenario_DrawnFrames() ? gDrawSeconds / Scenario_DrawnFrames() : 0.0));
    R.finished = true;
    R.verdict = verdict; R.reason = reason;
    int failed = 0; for (const auto& c : R.checks) failed += c.pass ? 0 : 1;
    printf("scenario: %s -> %s%s%s (%zu checks, %d failed, %d shots recorded, not compared; %.1f s sim, %.1f s wall)\n", R.def.name.c_str(), verdict.c_str(), reason.empty() ? "" : ": ", reason.c_str(),
           R.checks.size(), failed, NotCompared(R.checks), SimTime() - R.simStart, Wall() - R.wallStart);
    // (#871) The profile covers the scenario, not the bench frames after it.
    R.profile = Profiler_SummaryJson();
    R.budgets = MainBudget_SummaryJson();
    for (const MainBudgetStat& b : MainBudget_Stats()) // (#2437) only the scopes that overran
        if (b.overruns > 0)
            printf("scenario: budget %s: %ld of %ld runs over %.1f ms, worst %.1f ms\n", b.name, b.overruns, b.runs, b.budgetMs, b.worstMs);
    Profiler_PrintSummary();
    Profiler_Enable(false);
    WriteResults();
}

// (#1422) A hang the frame-driven backstops can't see: the main loop blocked inside a step, or the run held in a loading
// screen (Scenario_Frame runs only out of it). The main thread touches this clock each frame (Scenario_Frame,
// Scenario_Loading); a watchdog thread ends the run with a clear TIMEOUT when it stops for the scenario's wall backstop (at
// least 120 s), naming the step and the last note, instead of leaving the parent to kill a silent process.
std::atomic<double> gLastTouch{ 0.0 };
std::mutex gWatchMx; // the watchdog's message vs the main thread's notes
void StartWatchdog() {
    static bool started = false;
    if (started) return;
    started = true;
    gLastTouch = Wall();
    std::thread([] {
        const double limit = std::max(120.0, R.def.timeout * WallFactor());
        for (;;) {
            std::this_thread::sleep_for(std::chrono::seconds(1));
            if (R.finished) return;
            const double idle = Wall() - gLastTouch.load();
            if (idle < limit) continue;
            std::lock_guard<std::mutex> lock(gWatchMx);
            const std::string step = R.step < (int)R.def.steps.size() ? R.def.steps[R.step].name : std::string("?");
            const std::string last = R.notes.empty() ? std::string("none") : R.notes.back();
            Finish("TIMEOUT", "the main loop stopped in step '" + step + "' (no frame for " + Num(idle) + " s; last note: " + last + ")");
            fflush(stdout);
            std::_Exit(3);
        }
    }).detach();
}

void SetEnv(const std::string& k, const std::string& v) {
#ifdef _WIN32
    _putenv_s(k.c_str(), v.c_str());
#else
    setenv(k.c_str(), v.c_str(), 1);
#endif
}

// argv storage for the rewritten command line (lives for the process).
std::vector<std::string> gArgStore;
std::vector<char*> gArgPtrs;

// (#3186) The record RunMany keeps for a child. No results.json: TIMEOUT or ERROR. A cap-killed child (rc -2) leaves its
// start-time RUNNING record behind: that one becomes TIMEOUT too. Any other record passes through.
std::string ChildRecord(const std::string& resultsJson, int rc, double secs, const std::string& name) {
    const bool running = resultsJson.find("\"verdict\": \"RUNNING\"") != std::string::npos;
    if (!resultsJson.empty() && !(rc == -2 && running)) return resultsJson;
    return "{\"schema\": 1, \"scenario\": \"" + JsonEsc(name) + "\", \"verdict\": \"" + (rc == -2 ? "TIMEOUT" : "ERROR") + "\", \"reason\": \"" +
        (rc == -2 ? "the process was ended after " + Num(secs) + " s" : "no results.json (exit code " + std::to_string(rc) + ")") +
        "\", \"tags\": [], \"checks\": [], \"metrics\": [], \"notes\": [], \"capture\": {\"kept\": false}}";
}

int RunMany(const std::vector<ScenarioDef>& defs, const std::string& outDir, const std::vector<std::string>& pass) {
    const std::string exe = ScenarioProc_Exe();
    std::error_code ec;
    fs::create_directories(outDir, ec);
    int passed = 0, failed = 0, notCompared = 0;
    std::string combined = "{\n  \"schema\": 1,\n  \"started\": \"" + NowIso() + "\",\n  \"build\": \"" + JsonEsc(kGameVersion) + "\",\n  \"runs\": [";
    bool first = true;
    for (const ScenarioDef& d : defs) {
        std::string cmd = Quote(exe) + " --scenario " + Quote(d.name) + " --scenario-out " + Quote(outDir);
        for (const std::string& a : pass) cmd += " " + Quote(a);
        printf("scenario: === %s\n", d.name.c_str());
        fflush(stdout);
        const auto t0 = std::chrono::steady_clock::now();
        // The scenario's own wall backstop covers its run (WallFactor x its sim timeout, #1054); loading (a planet's first bake
        // ~80 s) and the exit get 240 s more.
        const int rc = ScenarioProc_Run(cmd, d.timeout * WallFactor() + 240.0);
        const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::string safe = d.name;
        for (char& c : safe) if (c == ':') c = '_'; // (the name only: the out dir has a drive letter)
        const std::string dir = outDir + "/" + safe;
        std::string j;
        if (FILE* f = fopen((dir + "/results.json").c_str(), "rb")) { char b[4096]; size_t n; while ((n = fread(b, 1, sizeof b, f)) > 0) j.append(b, n); fclose(f); }
        const bool ok = j.find("\"verdict\": \"PASS\"") != std::string::npos;
        const bool skipped = j.find("\"verdict\": \"SKIP\"") != std::string::npos;
        // No results, or still RUNNING after the cap: the process died or was ended before the scenario finished.
        if (const std::string rec = ChildRecord(j, rc, secs, d.name); rec != j) {
            j = rec;
            fs::create_directories(dir, ec);
            if (FILE* f = fopen((dir + "/results.json").c_str(), "wb")) { fwrite(j.data(), 1, j.size(), f); fclose(f); }
        }
        while (!j.empty() && (j.back() == '\n' || j.back() == ' ')) j.pop_back();
        combined += (first ? "\n" : ",\n") + j;
        first = false;
        if (ok) passed++; else if (!skipped) failed++;
        if (const size_t at = j.find("\"shots_not_compared\": "); at != std::string::npos) notCompared += atoi(j.c_str() + at + 22);
        printf("scenario: === %s %s in %.0f s\n", d.name.c_str(), ok ? "PASS" : (skipped ? "SKIP" : "FAIL"), secs);
    }
    combined += "\n  ],\n  \"passed\": " + std::to_string(passed) + ",\n  \"failed\": " + std::to_string(failed) + ",\n  \"shots_not_compared\": " + std::to_string(notCompared) + "\n}\n";
    const std::string path = outDir + "/results.json";
    if (FILE* f = fopen(path.c_str(), "wb")) { fwrite(combined.data(), 1, combined.size(), f); fclose(f); }
    printf("scenario: %d passed, %d failed, %d shots recorded, not compared; results %s\n", passed, failed, notCompared, path.c_str());
    return failed ? 1 : 0;
}

} // namespace

ScenarioRegistrar::ScenarioRegistrar(const char* name, const char* file, ScenarioBuild build) {
    std::string f = file ? file : "";
    const size_t at = f.find("tests/scenarios/") != std::string::npos ? f.find("tests/scenarios/") : f.find("tests\\scenarios\\");
    if (at != std::string::npos) f = f.substr(at);
    Registry().push_back({ name, f, build });
}

bool Scenario_Active() { return R.active; }

void Scenario_PrepareArgs(int& argc, char**& argv) {
    std::string sel, outDir;
    bool list = false;
    std::vector<std::string> rest; // everything else, passed on
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--scenario-report") { std::exit(ScenarioReport_Main(argc - i - 1, argv + i + 1)); }
        else if (a == "--tier-report" && i + 1 < argc) { std::exit(QuestBook_TierReport(argv[i + 1])); } // (#1199)
        else if (a == "--scenario-ab") { std::exit(ScenarioAB_Main(argc - i - 1, argv + i + 1)); } // (#871) scenarioab.cpp
        else if (a == "--scenario" && i + 1 < argc) sel = argv[++i];
        else if (a == "--scenario-out" && i + 1 < argc) outDir = argv[++i];
        else if (a == "--scenario-list") { list = true; if (i + 1 < argc && argv[i + 1][0] != '-') sel = argv[++i]; }
        else if (a == "--scenario-keep") { R.keep = true; R.keepAll = true; R.keepReason = "--scenario-keep"; rest.push_back(a); }
        else if (a == "--scenario-no-record") { R.record = false; rest.push_back(a); }
        else rest.push_back(a);
    }
    if (list) {
        for (const ScenarioDef& d : sel.empty() ? AllDefs() : Matching(sel)) {
            std::string tags;
            for (const auto& t : d.tags) tags += (tags.empty() ? "" : ",") + t;
            printf("%-28s %-8s seed %-3u timeout %4.0f s  tags %-22s %s%s\n", d.name.c_str(), d.world == ScenarioWorld::Sandbox ? "sandbox" : "planet", d.seed, d.timeout,
                   tags.c_str(), d.file.c_str(), d.legacyFlag.empty() ? "" : ("  (was " + d.legacyFlag + ")").c_str());
        }
        std::exit(0);
    }
    if (sel.empty()) return;
    if (outDir.empty()) {
        std::error_code ec;
        outDir = (fs::temp_directory_path(ec) / "raylibgame_scenarios" / Stamp()).generic_string();
    }
    {
        std::error_code ec;
        outDir = fs::absolute(outDir, ec).generic_string(); // the recorder takes an absolute path as is (a relative one goes under the share)
    }
    setvbuf(stdout, nullptr, _IONBF, 0); // a run ended by a timeout still shows every line
    const std::vector<ScenarioDef> defs = Matching(sel);
    if (defs.empty()) { printf("scenario: no scenario matches '%s' (--scenario-list lists them)\n", sel.c_str()); std::exit(2); }
    if (sel.rfind("tag:", 0) == 0 || sel == "all" || defs.size() > 1) std::exit(RunMany(defs, outDir, rest));

    // One scenario, in this process.
    R.def = defs[0];
    if (!R.def.record) R.record = false; // (#871) perf scenarios: no recording
    R.active = true;
    if (R.def.name.rfind("perf/", 0) != 0) gPlotMeshBudgetMs = kPlotMeshNoBudget; // (#5690) only perf/ measures the budget
    Audio_SetRayTimeBudget(false); // (#1020) a fixed ray count: a scenario must not depend on the clock
    R.outDir = outDir;
    std::string safe = R.def.name;
    for (char& c : safe) if (c == ':') c = '_';
    R.runDir = outDir + "/" + safe;
    R.scratch = R.runDir + "/scratch";
    R.capture = R.runDir + "/capture";
    R.started = NowIso();
    R.startedAt = Wall();
    for (const ScenarioStep& st : R.def.steps) R.stepTimes.push_back({ st.name, 0.0, 0.0, false });
    std::error_code ec;
    fs::remove_all(R.runDir, ec);
    fs::create_directories(R.scratch, ec);
    // Deterministic by default: lockstep fluids (#680/#782: the GPU's dispatches are read back as they end), no bench warmup.
    SetEnv("RAYLIBGAME_FLUID_LOCKSTEP", "1");
    SetEnv("RAYLIBGAME_BENCH_WARMUP", "0");
    for (const auto& kv : R.def.env) SetEnv(kv.first, kv.second);
    // (#2130) RAYLIBGAME_SCENARIO_NO_RENDER=1 (the PR tiers): a scenario that takes no picture and keeps no recording skips
    // the drawing (headless.h: NoRender), about a quarter of its frame time. Pictures: the visual/, light/ and perf/ areas,
    // a legacy bench's shots, or s.needsRender.
    R.noRender = EnvFlag("RAYLIBGAME_SCENARIO_NO_RENDER") && !R.record && !NeedsPictures(R.def);
    SetEnv("RAYLIBGAME_NO_RENDER", R.noRender ? "1" : "0");

    // RAYLIBGAME_SCENARIO_SEED: another world (a place a playtest saw, its save's seed); results then aren't comparable.
    const char* seedEnv = getenv("RAYLIBGAME_SCENARIO_SEED");
    const std::string seed = seedEnv && *seedEnv ? std::string(seedEnv) : std::to_string(R.def.seed);
    // (#3133, by design) every scenario inherits --bench 0.1: bench mode flies the camera 40 m above the spawn feet and puts the
    // player in fly mode at the camera eye (main.cpp:3029), so the first update after the loading hold pins the player +38.4 m
    // radially up (grounded=0). A scenario that needs a grounded player can opt in later (--bench-walk / --test-walk S).
    std::vector<std::string> a = { argv[0], "--bench", "0.1", "--seed", seed, "--preload", "0", "--cache-verts", "1", "--window", "960", "540" };
    if (R.def.world == ScenarioWorld::Sandbox) a.push_back("--sandbox");
    if (R.record) {
        // Low-res and every 4th frame, to the run's own folder (local temp): deleted on PASS (scenario.h). Implies a fixed
        // 1/60 s frame time; the contact sheet is what the report shows.
        const int frames = std::max(30, (int)(R.def.timeout * 60.0 / 4.0));
        for (const char* x : { "--record", R.capture.c_str(), "--record-every", "4", "--record-continue", "--sheet", "--record-hud", "0" }) a.push_back(x);
        a.push_back("--frames"); a.push_back(std::to_string(frames));
    } else { a.push_back("--fixed-dt"); a.push_back("0.0166666667"); }
    if (R.def.lod > 0.0) { a.push_back("--lod"); a.push_back(Num(R.def.lod)); } // (#2126) before args and rest: a later --lod wins
    for (const std::string& x : R.def.args) a.push_back(x);
    for (const std::string& x : rest) a.push_back(x);
    for (size_t i = 1; i < a.size(); ++i) R.args += (i > 1 ? " " : "") + a[i];
    gArgStore = a;
    gArgPtrs.clear();
    for (std::string& s : gArgStore) gArgPtrs.push_back(s.data());
    gArgPtrs.push_back(nullptr);
    argc = (int)gArgStore.size();
    argv = gArgPtrs.data();
    printf("scenario: %s (%s) -> %s\n", R.def.name.c_str(), R.def.file.c_str(), R.runDir.c_str());
    printf("scenario: args %s%s\n", R.args.c_str(), R.noRender ? " (no-render, #2130)" : "");
    // (#871) The profiler records every scenario (RAYLIBGAME_PROFILE=0: off, the A/B overhead check's other side).
    if (const char* e = getenv("RAYLIBGAME_PROFILE"); !(e && e[0] == '0')) Profiler_Enable(true);
    WriteResults(); // RUNNING: a crash leaves this behind
}

// (#5165) A scenario that sets a bake parameter in its environment bakes a cache for itself only: giving it back would
// make the next default scenario bake from cold.
static bool OwnBakeEnv(const std::vector<std::pair<std::string, std::string>>& vars) {
    for (const auto& kv : vars)
        if (kv.first == "RAYLIBGAME_WIND" || kv.first.rfind("RAYLIBGAME_EROSION_", 0) == 0) return true;
    return false;
}

// (#4546) A --host run must be hermetic: main.cpp's --host block probes the save it was given and loads or keeps it
// as is, so a stale save from an earlier run decides the verdicts. Delete the five paths derived from the argument
// after --host in args (the save, its .erosion sidecar, .regions/, .backups/, .players/): the exact path
// re-derived, no globbing. Then put the shared erosion bake back beside it (the cache Scenario_Setup picks for the
// scratch save), or each --host run rebakes erosion from scratch; the cache is keyed on its parameters.
static void ClearHostSave(const std::vector<std::string>& args) {
    for (size_t i = 0; i + 1 < args.size(); ++i) {
        if (args[i] != "--host") continue;
        const std::string save = args[i + 1];
        std::error_code ec;
        fs::remove(save, ec);
        fs::remove(save + ".erosion", ec);
        fs::remove_all(save + ".regions", ec);
        fs::remove_all(save + ".backups", ec);
        fs::remove_all(save + ".players", ec);
        const char* shared = R.def.world == ScenarioWorld::Sandbox ? "saves/sandbox.sav.erosion" : "saves/bench.sav.erosion";
        if (fs::exists(shared, ec)) fs::copy_file(shared, save + ".erosion", fs::copy_options::overwrite_existing, ec);
        return;
    }
}

void Scenario_Setup() {
    if (!R.active) return;
    R.hostLoad = ScenarioProc_HostLoad(); // (#2433) before the world start loads the machine itself
    ClearHostSave(R.def.args);
    // The save in the run's scratch dir (a sandbox or bench save shared between processes made parallel runs flaky). A
    // planet's erosion bake is cached beside its save: the bench save's cache is borrowed when there is one (a stale one
    // is rebaked: the cache is keyed on its parameters).
    const std::string save = R.scratch + "/world.sav";
    std::error_code ec;
    const char* shared = R.def.world == ScenarioWorld::Sandbox ? "saves/sandbox.sav.erosion" : "saves/bench.sav.erosion";
    if (fs::exists(shared, ec)) fs::copy_file(shared, save + ".erosion", fs::copy_options::overwrite_existing, ec);
    SetWorldSavePath(save.c_str());
    Scenario_LegacySetup(); // (legacyDrives: which bench*.png exist before the run)
}

bool TakePendingShot(); // defined after CompareShot below
void PendingShot_Clear();
bool Scenario_Frame(Scene& world) {
    if (!R.active || R.finished) return false;
    const double now = Wall();
    gLastTouch = now; // (#1422) the watchdog's clock
    if (R.simStart < 0.0) {
        Fluid::LockstepAnchor(); // (#3427)
        R.simStartTick = R.stepTick = SimTick();
        R.simStart = SimTime(); R.stepSim = SimTime(); R.wallStart = now; R.stepWall = now; R.lastBeat = now;
        printf("scenario: %s: world ready after %.1f s; %zu steps\n", R.def.name.c_str(), now - R.startedAt, R.def.steps.size());
        R.gpu = GL_Caps().renderer; R.width = GetScreenWidth(); R.height = GetScreenHeight(); // (#2433)
        if (SoftwareRendererSkips(R.gpu, R.def)) { Finish("SKIP", "software renderer"); return false; }
        StartPhases::Add("first-frame", (now - R.startedAt) * 1000.0, "world ready"); // the whole start, process to first playable frame
        printf("[Load] phases: %s\n", StartPhases::Line().c_str());
#ifdef RAYLIBGAME_O1_BUILD
        printf("[Load] (timings not valid: -O1 build)\n");
#endif
        ClipTelemetry_Reset(); // (#1442) the scenario's own frames, not the loading screen's
        MainBudget_Reset();    // (#2437) and its own budget overruns
        StartWatchdog(); // (#1422)
        if (Profiler_On()) { GpuTimer_KeepOn(true); Profiler_Reset(); } // (#871) the passes as cpu:/gpu: zones; the summary from here on (not the loading)
        PendingShot_Clear(); // (#4058) a fresh run takes no pending shot from the previous one
    }
    // (#2119, #2335) The sim seconds since the last frame were held by wall-clock work when a loading screen ran in between,
    // or while the world streams or builds (chunk and tree jobs run in wall time, the headless sim up to 40x faster: on a
    // loaded machine a sim deadline ran out before the world did). Any step, whether or not it said c.waitingFor: a step
    // that forgot to say so failed the same way (caves/cavern-view, build/tile-ledges-planet). In a named wall wait
    // (c.waitingForWall, or the scenario's realTime) the frame counts the lesser of its sim and wall time.
    const double simNow = SimTime();
    if (R.lastSim >= 0.0) {
        const double dSim = simNow - R.lastSim, dWall = now - R.lastWall;
        const double held = R.loadingSinceFrame || !WorldIdle() ? dSim : R.def.realTime || R.wallWait ? std::max(0.0, dSim - dWall) : 0.0;
        R.stepHeld += held;
        R.runHeld += held;
    }
    R.lastSim = simNow;
    R.lastWall = now;
    R.loadingSinceFrame = false;
    ScenarioCtx c{ world };
    c.body = world.objects.empty() ? nullptr : dynamic_cast<Planetoid*>(world.objects[0].get());
    c.field = c.body ? dynamic_cast<const PlanetField*>(c.body->field.get()) : nullptr;
    // From the tick counts, not SimTime() differences: a step's `c.t >= 0.1` (a pour every 0.1 s) came out one frame apart in
    // two runs whose steps began at different absolute times, as the subtraction rounds differently there (#3427).
    c.T = (double)(SimTick() - R.simStartTick) / (double)kSimHz;
    c.t = (double)(SimTick() - R.stepTick) / (double)kSimHz;
    c.wall = now - R.stepWall;
    // (#5508) stepHeld sums SimTime() differences, so a step held from its start can leave -5e-14 here; scenarios store
    // c.clock as "sent at" with -1 (tested by < 0) for not yet, and sent their request again each such frame.
    c.clock = std::max(0.0, c.t - R.stepHeld);
    c.frame = R.frames++;
    c.stepIndex = R.step;
    if (R.spawn.empty() && c.field) { // a moved start changes what a perf run measures: the report compares it
        const Vector3 d = c.spawnDirLocal();
        R.spawn = "{\"world_seed\": " + std::to_string(c.body->seed) + ", \"dir\": [" + Num(d.x) + ", " + Num(d.y) + ", " + Num(d.z) + "]}";
        printf("scenario: %s: spawn %s\n", R.def.name.c_str(), R.spawn.c_str());
    }
    if (R.def.needsWorld && (!c.body || (!c.field && R.def.needsPlanetField))) { Finish("ERROR", c.body ? "no planet field (body 0)" : "no body 0"); return false; }
    if (R.def.legacyDrives) { // a legacy bench drives: never hold it; its shots are compared when the game ends
        if (now - R.wallStart > R.def.timeout) Finish("TIMEOUT", "the legacy bench (" + R.args + ") ran past the scenario's " + Num(R.def.timeout) + " s");
        return false;
    }
    const double runClock = c.T - R.runHeld; // as c.clock
    if (runClock > R.def.timeout || now - R.wallStart > R.def.timeout * WallFactor()) { // sim time; wall time a backstop (#1054)
        const bool wall = runClock <= R.def.timeout;
        Finish("TIMEOUT", "step '" + R.def.steps[R.step].name + "' still running after the scenario's " + Num(R.def.timeout) + " s" +
                              (wall ? " x " + Num(WallFactor()) + " of wall time (sim only " + Num(c.T) + " s: the run stopped advancing)" : " of sim time") +
                              (R.waiting.empty() ? "" : " (waiting for " + R.waiting + ")"));
        return false;
    }
    if (now - R.lastBeat >= 5.0) {
        R.lastBeat = now;
        printf("scenario: %s heartbeat: step %d/%zu '%s' t=%.1f s (sim %.1f s, %.1f s of it held by world work, wall %.0f s)%s\n", R.def.name.c_str(),
               R.step + 1, R.def.steps.size(), R.def.steps[R.step].name.c_str(), c.t, c.T, R.stepHeld, now - R.wallStart,
               R.waiting.empty() ? "" : (", waiting for " + R.waiting).c_str());
    }
    if (Profiler_On()) { // (#871) named counters, once a frame
        const Fluid::Stats fs = Fluid::GetStats();
        Profiler_Counter("fluid bricks awake", fs.activeBricks);
        Profiler_Counter("fluid volume m^3", fs.volume);
        Profiler_Counter("fluid step ms", fs.stepMs);
        const WorldStats& ws = GetWorldStats();
        Profiler_Counter("chunks alive", ws.nodes);
        Profiler_Counter("chunk jobs queued", ws.queuedJobs);
    }
    if (TakePendingShot()) {} // (#4058) the forced draws are done: read the pending shot now, on a drawn frame
    const ScenarioStep& st = R.def.steps[R.step];
    const bool done = st.run(c);
    if (R.finished) return false; // c.fail()
    if (done) {
        R.stepTimes[R.step] = { st.name, SimTime() - R.stepSim, now - R.stepWall, true };
        printf("scenario: %s: step '%s' done after %.1f s sim\n", R.def.name.c_str(), st.name.c_str(), SimTime() - R.stepSim);
        R.waiting.clear();
        R.wallWait = false;
        R.stepSim = SimTime(); R.stepTick = SimTick(); R.stepWall = now; R.stepHeld = 0.0;
        Fluid::LockstepAnchor(); // (#3427) the water's ticks at fixed offsets from this step's start, whichever frame that was
        if (++R.step >= (int)R.def.steps.size()) {
            int failed = 0; for (const auto& k : R.checks) failed += k.pass ? 0 : 1;
            Finish(failed || R.checks.empty() ? "FAIL" : "PASS", failed ? FailedChecksReason(R.checks) : R.checks.empty() ? "no checks" : "");
            return false;
        }
    } else if (c.clock > st.deadline) {
        Finish("FAIL", "step '" + st.name + "' passed its deadline of " + Num(st.deadline) + (R.def.realTime || R.wallWait ? " s of both sim and wall time" : " s sim") +
                           (R.stepHeld > 0.05 ? " (not counting " + Num(R.stepHeld) + " s held by world work)" : "") +
                           (R.waiting.empty() ? "" : " (waiting for " + R.waiting + ")"));
        return false;
    }
    return true;
}

void Scenario_LoadTimedOut(double seconds, const std::string& why) {
    if (!R.active || R.finished) return;
    ++R.loadTimeouts;
    R.notes.push_back("a loading screen ended on its timeout after " + Num(seconds) + " s: " + why);
}
int Scenario_LoadTimeouts() { return R.loadTimeouts; }

bool ScenarioDrawShouldDraw(long frame, int drawEveryN, bool software, long forcedLeft) {
    return ScenarioDrawShouldDraw(frame, drawEveryN, software, forcedLeft, false);
}
bool ScenarioDrawShouldDraw(long frame, int drawEveryN, bool software, long forcedLeft, bool recording) {
    if (recording) return true; // (#4058) a recording captures every frame; a skipped frame would be cleared and captured black
    return software && drawEveryN > 1 ? (forcedLeft > 0 || frame % drawEveryN == 0) : true;
}
long ScenarioDrawConsecutive(bool draw, long consecutive) { return draw ? consecutive + 1 : 0; }
bool Scenario_RequestForcedDrawsResets(long forcedLeft) { return forcedLeft == 0; }
bool Scenario_SoftwareRenderer() {
    std::string r = R.gpu;
    for (char& c : r) c = (char)tolower((unsigned char)c);
    return r.find("llvmpipe") != std::string::npos || r.find("softpipe") != std::string::npos ||
           r.find("swiftshader") != std::string::npos || r.find("software rasterizer") != std::string::npos;
}
bool Scenario_DrawGate() {
    ++gDrawFramesSeen;
    const bool draw = ScenarioDrawShouldDraw(gDrawFramesSeen, R.active && !R.finished ? R.def.drawEveryN : 1, Scenario_SoftwareRenderer(), gForcedLeft, Recorder_Active());
    gDrawnSinceRequest = ScenarioDrawConsecutive(draw, gDrawnSinceRequest);
    if (draw) { ++gDrawnFrames; if (gForcedLeft > 0) --gForcedLeft; }
    return draw;
}
void Scenario_NoteDrawn(double seconds) { gDrawSeconds += seconds; }
long Scenario_DrawnFrames() { return gDrawnFrames; }
long Scenario_FramesSeen() { return gDrawFramesSeen; }
void Scenario_RequestForcedDraws(int n) { if (Scenario_RequestForcedDrawsResets(gForcedLeft)) gDrawnSinceRequest = 0; gForcedLeft = std::max(gForcedLeft, (long)n); } // a retry while forced draws are pending must not restart the consecutive count
bool Scenario_ForcedDrawsDone() { return gDrawnSinceRequest >= 4; }
namespace {
// A throttled run draws only every drawEveryN frames, so a picture read on an undrawn frame would see a stale frame:
// picture reads first force four drawn frames (#4058).
bool DrawThrottled() { return R.active && R.def.drawEveryN > 1 && Scenario_SoftwareRenderer(); }
}
bool TakePendingShot(); // declared here, defined after CompareShot below
void PendingShot_Clear();
namespace { // pending shot: a throttled shot() defers its read until the forced draws complete
struct PendingShot { std::string pendingShotName; double pendingShotTol = 0.0; bool pendingShotReady = false; bool pending = false; } gPendingShot;
}
void PendingShot_Clear() { gPendingShot = PendingShot{}; }

// (#1422) Each frame of a loading screen once the world was ready: a heartbeat, and the wall backstop (Scenario_Frame doesn't
// run then, so a run held in a loading screen ended only when the parent killed it, with nothing said).
void Scenario_Loading() {
    if (!R.active || R.finished || R.simStart < 0.0) return;
    R.loadingSinceFrame = true; // (#2119) the sim time across this screen doesn't count toward the step's deadline
    const double now = Wall();
    gLastTouch = now;
    if (R.def.loading) R.def.loading();
    // A legacy scenario (a bench drives it) has no steps: don't index past the list.
    const std::string stepName = R.step >= 0 && R.step < (int)R.def.steps.size() ? R.def.steps[R.step].name : std::string("(legacy bench)");
    if (now - R.lastBeat >= 5.0) {
        R.lastBeat = now;
        printf("scenario: %s heartbeat: a loading screen during step %d/%zu '%s' (wall %.0f s)\n", R.def.name.c_str(), R.step + 1, R.def.steps.size(),
               stepName.c_str(), now - R.wallStart);
    }
    if (now - R.wallStart > R.def.timeout * WallFactor()) {
        Finish("TIMEOUT", "a loading screen held step '" + stepName + "' past the scenario's wall backstop (" + Num(R.def.timeout * WallFactor()) + " s)");
        fflush(stdout);
        std::_Exit(3);
    }
}

int Scenario_Shutdown() {
    if (!R.active) return 0;
    Scenario_LegacyFinish(); // (legacyDrives: the shots against their baselines)
    if (!R.finished) Finish("ERROR", "the game ended before the scenario finished");
    std::error_code ec;
    // Give the planet's erosion bake back to the bench save, so the next run doesn't bake again. (#2300) Also over a stale
    // one: when this run baked, the shared cache it borrowed didn't match (another bake version, or another branch's key on
    // the runner). Kept only when missing, a stale cache stayed, and every planet scenario after it baked from cold (25+ min
    // each on the runner: a part ran out of its hour). Through a temp name per process, renamed whole: other scenarios copy
    // the shared file while this one replaces it.
    const std::string bake = R.scratch + "/world.sav.erosion";
    const char* shared = R.def.world == ScenarioWorld::Sandbox ? "saves/sandbox.sav.erosion" : "saves/bench.sav.erosion";
    // (#4787) Give a cold-baked cache back only when its seed matches: a foreign-seed scenario (world/rivers-diag2875,
    // seed 2554) must not evict the warm seed-42 cache. #2300's stale-version case is same-seed, so it stays.
    bool stale = ErosionBakeCount() > 0;
    if (stale) {
        uint64_t bk = 0, sk = 0; unsigned bs = 0, ss = 0;
        if (PlanetErosion::PeekKey(bake, bk, bs) && PlanetErosion::PeekKey(shared, sk, ss)) stale = bs == ss;
    }
    if (!OwnBakeEnv(R.def.env) && fs::exists(bake, ec) && (!fs::exists(shared, ec) || stale)) {
        fs::create_directories("saves", ec);
        const std::string tmp = std::string(shared) + ".give" + std::to_string(ScenarioProc_Pid());
        if (fs::copy_file(bake, tmp, fs::copy_options::overwrite_existing, ec)) {
            fs::rename(tmp, shared, ec);
            if (ec) fs::remove(tmp, ec);
            else printf("scenario: gave this run's erosion bake back to %s\n", shared);
        }
    }
    fs::remove_all(R.scratch, ec);
    const bool keep = R.record && (R.verdict != "PASS" || R.keep);
    if (R.record && !keep) fs::remove_all(R.capture, ec);
    // (#2838) A passing run whose scenario asked to keep its capture (36 of them: "a look change for the user") keeps only the
    // contact sheet: world/surface-views left 2-3 GB of frames per run in %TEMP%, 8 GB/h with the regression runs, and filled
    // C:. A failure, or --scenario-keep, keeps every frame.
    if (keep && R.verdict == "PASS" && !R.keepAll) {
        const std::string sheet = R.capture + "/sheet.png";
        for (const auto& e : fs::directory_iterator(R.capture, ec)) if (e.path().generic_string() != sheet) fs::remove_all(e.path(), ec);
    }
    WriteResults();
    printf("scenario: results %s/results.json%s\n", R.runDir.c_str(), keep ? (", capture kept: " + R.capture).c_str() : "");
    // (#2137) A single-name run checked by hand reads its exit code; RunMany's children are judged by results.json.
    return (R.verdict == "PASS" || R.verdict == "SKIP") ? 0 : 1;
}

// ---- ScenarioCtx ----
namespace {
bool Record(const std::string& name, double v, const std::string& op, const std::string& expected, bool pass, const std::string& detail = "", bool recorded = false) {
    R.checks.push_back({ name, op, expected, detail, v, pass, recorded });
    printf("scenario: check %s = %s (want %s %s) %s%s%s\n", name.c_str(), Num(v).c_str(), op.c_str(), expected.c_str(), recorded ? "recorded, not compared" : pass ? "ok" : "FAIL",
           detail.empty() ? "" : ": ", detail.c_str());
    return pass;
}
}
bool ScenarioCtx::check(const std::string& name, bool ok, const std::string& detail) { return Record(name, ok ? 1.0 : 0.0, "is", "true", ok, detail); }
bool ScenarioCtx::eq(const std::string& name, double v, double want, double tol) {
    return Record(name, v, "==", tol > 0.0 ? Num(want) + " +- " + Num(tol) : Num(want), std::fabs(v - want) <= tol);
}
bool ScenarioCtx::near(const std::string& name, double v, double want, double tol) { return Record(name, v, "~", Num(want) + " +- " + Num(tol), std::fabs(v - want) <= tol); }
bool ScenarioCtx::lt(const std::string& name, double v, double bound) { return Record(name, v, "<", Num(bound), v < bound); }
bool ScenarioCtx::timingLt(const std::string& name, double v, double bound) {
    // (#1034) Timing is judged on the quiet PC only: where RAYLIBGAME_TIMING_GATES=0 (the shared GPU runner) the value is
    // reported, with the bound in the note, and never fails the scenario.
    static const bool gates = !(getenv("RAYLIBGAME_TIMING_GATES") && atoi(getenv("RAYLIBGAME_TIMING_GATES")) == 0);
    if (gates) return lt(name, v, bound);
    metric(name, v, "", true);
    note(name + ": " + Num(v) + " (gate < " + Num(bound) + " not judged here: RAYLIBGAME_TIMING_GATES=0)");
    return true;
}
bool ScenarioCtx::gt(const std::string& name, double v, double bound) { return Record(name, v, ">", Num(bound), v > bound); }
bool ScenarioCtx::between(const std::string& name, double v, double lo, double hi) { return Record(name, v, "in", "[" + Num(lo) + ", " + Num(hi) + "]", v >= lo && v <= hi); }
void ScenarioCtx::metric(const std::string& name, double v, const std::string& unit, bool lowerIsBetter) {
    R.metrics.push_back({ name, unit, v, lowerIsBetter });
    printf("scenario: metric %s = %s %s\n", name.c_str(), Num(v).c_str(), unit.c_str());
}
void ScenarioCtx::note(const std::string& text) { { std::lock_guard<std::mutex> lock(gWatchMx); R.notes.push_back(text); } printf("scenario: %s\n", text.c_str()); }
void ScenarioCtx::fail(const std::string& reason) { Finish("FAIL", reason); }
void ScenarioCtx::waitingFor(const std::string& what) { R.waiting = what; R.wallWait = false; }
void ScenarioCtx::waitingForWall(const std::string& what) { R.waiting = what + " (wall time)"; R.wallWait = true; }
void ScenarioCtx::keepCapture(const std::string& reason) { R.keep = true; R.keepReason = reason; }
void ScenarioCtx::cue() { Recorder_Cue(); }

Vector3 ScenarioCtx::spawnDirLocal() const {
    Vector3 d{};
    if (const char* e = getenv("RAYLIBGAME_SPAWN_DIR"); e && sscanf(e, "%f,%f,%f", &d.x, &d.y, &d.z) == 3 && Vector3Length(d) > 1e-6f) return Vector3Normalize(d);
    return field && body ? field->findSpawnDir(body->seed) : Vector3{ 0, 1, 0 };
}
Vector3 ScenarioCtx::spawnDirWorld() const { return body ? body->dirToWorld(spawnDirLocal()) : Vector3{ 0, 1, 0 }; }
void ScenarioCtx::camera(Vector3 eyeLocal, Vector3 targetLocal, Vector3 upLocal) {
    if (!body) return;
    world.camera.position = body->toWorld(eyeLocal);
    world.camera.target = body->toWorld(targetLocal);
    world.camera.up = body->dirToWorld(upLocal);
    player.flyMode = true;
    player.position = world.renderOrigin + world.camera.position;
}

// ---- State hashes against goldens (#1015) ----
namespace {
constexpr uint64_t kFnvBasis = 1469598103934665603ull;
uint64_t Fnv(uint64_t h, const void* p, size_t n) {
    const uint8_t* b = (const uint8_t*)p;
    for (size_t i = 0; i < n; ++i) h = (h ^ b[i]) * 1099511628211ull;
    return h;
}
// The body's edits as the save writes them (RGN5, regions and chunks in key order): equal edits, equal bytes.
uint64_t EditsHash(const Planetoid* body) {
    uint64_t h = kFnvBasis;
    if (!body || !body->edits) return h;
    for (const TerrainDeltas::Key r : Regions_List(*body->edits)) {
        const std::vector<uint8_t> bytes = Region_Encode(*body->edits, r);
        h = Fnv(h, &r, sizeof r);
        h = Fnv(h, bytes.data(), bytes.size());
    }
    return h;
}
// (#3699) The terrain half of the region table: one hash per edited region (Region_Hash of its RGN5 bytes),
// sorted by region key (Regions_List sorts).
std::vector<std::pair<TerrainDeltas::Key, uint64_t>> TerrainRegionHashes(const TerrainDeltas& d) {
    std::vector<std::pair<TerrainDeltas::Key, uint64_t>> out;
    for (const TerrainDeltas::Key r : Regions_List(d)) out.push_back({ r, Region_Hash(Region_Encode(d, r)) });
    return out;
}
// Every site's bricks in key order: the simulated fill and the flags (not the drawn water, which eases on the main thread).
uint64_t WaterHash() {
    const WaterField::SnapshotPtr snap = WaterField::Current();
    uint64_t h = kFnvBasis;
    for (const WaterField::Site& site : snap->sites) {
        h = Fnv(h, &site.body, sizeof site.body);
        std::vector<int64_t> keys;
        for (const auto& kv : *site.bricks) keys.push_back(kv.first);
        std::sort(keys.begin(), keys.end());
        for (const int64_t k : keys) {
            const WaterField::Brick& b = *site.bricks->at(k);
            h = Fnv(h, &k, sizeof k);
            h = Fnv(h, b.fill.data(), b.fill.size());
            h = Fnv(h, b.flags.data(), b.flags.size());
        }
    }
    return h;
}
// (#5854) S0's water: per region every visited column and the ledger (savedHash), the window's 2D, 3D and box state
// (stateHash), its place and tick, and the water outside the sites. ForSave waits for the step in flight first. `um`: the
// water covered, so a hash of nothing shows.
uint64_t S0WaterHash(int64_t& um) {
    uint64_t h = kFnvBasis;
    um = 0;
    s0world::ForSave([&](uint64_t, s0sites::Site& site) {
        const swe::Hybrid* w = site.window();
        if (!w) return;
        const uint64_t part[] = { site.savedHash(), w->stateHash(), (uint64_t)site.originX(), (uint64_t)site.originY(),
                                  (uint64_t)w->tickNo(), (uint64_t)site.totalUm() };
        h = Fnv(h, part, sizeof part);
        um += site.totalUm();
    });
    if (const s0world::World* world = s0world::Active()) {
        const int64_t held = world->heldUm();
        h = Fnv(h, &held, sizeof held);
    }
    return h;
}
const char* kGoldenFile = "tests/scenarios/golden_hashes.txt";
// The runner's run folder links only resources/ and assets/ from the checkout (as saves/golden-load, #1940): there the
// goldens are beside the real resources/.
std::string GoldenFilePath() {
    namespace fs = std::filesystem;
    std::error_code ec;
    if (fs::is_regular_file(kGoldenFile, ec)) return kGoldenFile;
    const fs::path beside = fs::canonical("resources", ec).parent_path() / kGoldenFile;
    return !ec && fs::is_regular_file(beside, ec) ? beside.string() : kGoldenFile;
}
}

bool ScenarioCtx::hashState(const std::string& label, const std::vector<std::string>& subsystems) {
    const bool update = EnvFlag("RAYLIBGAME_GOLDEN_UPDATE");
    std::vector<std::string> lines;
    const std::string goldenPath = GoldenFilePath();
    bool haveFile = false;
    if (FILE* f = fopen(goldenPath.c_str(), "rb")) {
        haveFile = true;
        char b[512];
        while (fgets(b, sizeof b, f)) { std::string s = b; while (!s.empty() && (s.back() == '\n' || s.back() == '\r')) s.pop_back(); lines.push_back(s); }
        fclose(f);
    }
    bool all = true, changed = false;
    for (const std::string& sub : subsystems) {
        const std::string name = "hash " + label + " " + sub;
        uint64_t h = 0;
        if (sub == "factory") h = Factory::StateHash();
        else if (sub == "edits") h = EditsHash(body);
        else if (sub == "water") h = WaterHash();
        else if (sub == "s0water") {
            int64_t um = 0;
            h = S0WaterHash(um);
            note(TextFormat("%s: covers %.3f m^3 of S0 water", name.c_str(), (double)um * 1e-6));
            if (um <= 0) { all = Record(name, 0.0, "is", "S0 water", false, "no S0 window holds water: nothing to hash") && all; continue; }
        }
        else { all = Record(name, 0.0, "is", "a subsystem", false, "unknown subsystem (factory, edits, water, s0water)") && all; continue; }
        char hex[24]; snprintf(hex, sizeof hex, "%016llx", (unsigned long long)h);
        const std::string key = (R.def.goldenName.empty() ? R.def.name : R.def.goldenName) + " " + label + " " + sub + " ";
        auto it = std::find_if(lines.begin(), lines.end(), [&](const std::string& l) { return l.rfind(key, 0) == 0; });
        const std::string want = it == lines.end() ? std::string() : it->substr(key.size());
        if (want == hex) { Record(name, 1.0, "==", want, true); continue; }
        if (update) {
            if (it == lines.end()) lines.push_back(key + hex); else *it = key + hex;
            changed = true;
            note(name + ": golden " + (want.empty() ? "added" : "updated from " + want) + ": " + hex + " (RAYLIBGAME_GOLDEN_UPDATE)");
            Record(name, 1.0, "==", hex, true);
            continue;
        }
        all = Record(name, 0.0, "==", want.empty() ? "a golden" : want, false,
                     !haveFile ? "got " + std::string(hex) + "; the goldens file wasn't found (" + goldenPath + ", nor beside resources/)"
                     : want.empty() ? "got " + std::string(hex) + "; no golden: add the line '" + key + hex + "' to " + kGoldenFile
                                  : "got " + std::string(hex) + " (a deliberate change: RAYLIBGAME_GOLDEN_UPDATE=1 and say why in the PR; else the run doesn't repeat)") && all;
    }
    if (changed) {
        // Into the run's folder, never the checkout: a shared work tree (the sandbox, the runner) with a changed tracked file
        // refuses the next branch's checkout (#1908). Copy it over tests/scenarios/golden_hashes.txt by hand.
        const std::string out = R.runDir + "/golden_hashes.txt";
        if (FILE* f = fopen(out.c_str(), "wb")) { for (const std::string& l : lines) fprintf(f, "%s\n", l.c_str()); fclose(f); note("updated goldens written to " + out + ": copy it over " + kGoldenFile); }
        else note("could not write " + out);
    }
    return all;
}

std::vector<std::string> ScenarioCtx::regionChecksumLines() {
    std::vector<std::string> lines;
    char hex[24];
    for (const auto& e : Factory::RegionHashes()) {
        snprintf(hex, sizeof hex, "%016llx", (unsigned long long)e.second);
        lines.push_back("region factory " + std::to_string(e.first.first) + " " + std::to_string(e.first.second) + " " + hex);
    }
    if (body && body->edits) {
        for (const auto& e : TerrainRegionHashes(*body->edits)) {
            int cx = 0, cy = 0, cz = 0;
            TerrainDeltas::Unpack(e.first, cx, cy, cz);
            snprintf(hex, sizeof hex, "%016llx", (unsigned long long)e.second);
            lines.push_back("region terrain " + std::to_string(cx) + " " + std::to_string(cy) + " " + std::to_string(cz) + " " + hex);
        }
    }
    return lines;
}
void ScenarioCtx::dumpRegionChecksums(const std::string& when) {
    const std::string path = R.runDir + "/region_checksums.txt"; // R.runDir, as hashState's golden write
    if (FILE* f = fopen(path.c_str(), "ab")) {
        for (const std::string& l : regionChecksumLines()) fprintf(f, "%s %s\n", when.c_str(), l.c_str());
        fclose(f);
        note("region checksums (" + when + ") appended to " + path);
    } else note("could not write region checksums (" + when + ") to " + path);
}

// ---- Visual checks against baselines (#870 visual tier) ----
std::string Scenario_RunDir() { return R.runDir; }
namespace {
// (#4997) RAYLIBGAME_BASELINES if set; else the share's folder when the share's media store is there; else baselines/ in
// the results folder (a Linux box has no //DEWEYSERVER, and every shot failed with "could not write the baseline").
std::string PickBaselineDir(const char* env, const std::string& share, const std::string& outDir) {
    if (env && *env) return env;
    std::error_code ec;
    if (fs::is_directory(fs::path(share).parent_path(), ec)) return share;
    return outDir + "/baselines";
}
}
std::string Scenario_BaselineDir() {
    static const std::string dir = [] {
        const std::string share = "//DEWEYSERVER/files/claude-media/raylib-baselines";
        const char* env = getenv("RAYLIBGAME_BASELINES");
        const std::string picked = PickBaselineDir(env, share, R.outDir);
        if (!(env && *env) && picked != share) printf("scenario: %s is unreachable; shot baselines in %s\n", share.c_str(), picked.c_str());
        return picked;
    }();
    return dir;
}
namespace {
// (#2461) Copy `from` over `to`: MinGW's libstdc++ copy_file(overwrite_existing) fails with "File exists" on Windows, so the
// old file goes first.
void ReplaceFile(const std::string& from, const std::string& to, std::error_code& ec) {
    fs::remove(to, ec); // (no file: not an error)
    ec.clear();
    fs::copy_file(from, to, ec);
}
// (#4997) The shot becomes the baseline `base` in `dir`. Nothing was compared, so the check is marked recorded; when the
// file can't be written the check fails and no note says it was recorded.
bool RecordBaseline(const std::string& name, const std::string& shotPath, const std::string& dir, const std::string& base, const std::string& why, double tolPct) {
    std::error_code ec;
    fs::create_directories(dir, ec);
    ReplaceFile(shotPath, base, ec);
    const std::string want = Num(tolPct) + " % differing";
    if (ec) return Record("shot " + name, 0.0, "<=", want, false, "could not write the baseline: " + ec.message());
    R.notes.push_back("baseline " + name + " " + why + ": " + base);
    printf("scenario: baseline %s %s: %s\n", name.c_str(), why.c_str(), base.c_str());
    return Record("shot " + name, 0.0, "<=", want, true, "baseline " + why, true);
}
// Compares the image file `shotPath` with the scenario's baseline NAME.png (both shrunk to 320x180): records a check (the %
// of pixels that differ by more than 24 in a channel, under `tolPct`) and a metric (the mean difference). No baseline (or
// RAYLIBGAME_BASELINE_UPDATE=1): the shot becomes it. On a failure a difference image goes next to the shot.
bool CompareShot(const std::string& name, const std::string& shotPath, double tolPct) {
    std::error_code ec;
    std::string scen = R.def.name;
    for (char& ch : scen) if (ch == '/' || ch == ':' || ch == '\\') ch = '_';
    const std::string dir = Scenario_BaselineDir() + "/" + scen, base = dir + "/" + name;
    const bool update = getenv("RAYLIBGAME_BASELINE_UPDATE") && atoi(getenv("RAYLIBGAME_BASELINE_UPDATE")) != 0;
    if (!fs::exists(shotPath, ec)) return Record("shot " + name, 0.0, "is", "taken", false, "no image at " + shotPath);
    if (update || !fs::exists(base, ec)) {
        const std::string why = update ? "updated (RAYLIBGAME_BASELINE_UPDATE)" : "recorded (there was none)";
        return RecordBaseline(name, shotPath, dir, base, why, tolPct);
    }
    Image a = LoadImage(shotPath.c_str()), b = LoadImage(base.c_str());
    if (!a.data || !b.data) { if (a.data) UnloadImage(a); if (b.data) UnloadImage(b); return Record("shot " + name, 100.0, "<=", Num(tolPct) + " % differing", false, "could not read the shot or its baseline"); }
    constexpr int W = 320, H = 180;
    ImageFormat(&a, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8); ImageFormat(&b, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    ImageResize(&a, W, H); ImageResize(&b, W, H);
    const Color* pa = (const Color*)a.data; const Color* pb = (const Color*)b.data;
    int differ = 0; double sum = 0.0;
    Image d = GenImageColor(W, H, BLACK);
    Color* pd = (Color*)d.data;
    for (int i = 0; i < W * H; ++i) {
        const int dr = abs(pa[i].r - pb[i].r), dg = abs(pa[i].g - pb[i].g), db = abs(pa[i].b - pb[i].b);
        const int m = std::max(dr, std::max(dg, db));
        sum += (dr + dg + db) / 3.0;
        if (m > 24) ++differ;
        pd[i] = Color{ (unsigned char)std::min(255, dr * 4), (unsigned char)std::min(255, dg * 4), (unsigned char)std::min(255, db * 4), 255 };
    }
    const double pct = 100.0 * differ / (W * H);
    R.metrics.push_back({ "shot " + name + " mean difference", "/255", sum / (W * H), true });
    const bool ok = Record("shot " + name, pct, "<=", Num(tolPct) + " % differing", pct <= tolPct, "against " + base);
    if (!ok) {
        const std::string diffPath = shotPath.substr(0, shotPath.size() - 4) + "_diff.png";
        ExportImage(d, diffPath.c_str());
        R.keep = true; R.keepReason = "shot " + name + " differs from its baseline (" + diffPath + ")";
    }
    UnloadImage(a); UnloadImage(b); UnloadImage(d);
    return ok;
}
// (legacyDrives) the bench_*.png files in the working directory and their write times when the run began
std::map<std::string, fs::file_time_type> pngsBefore;
void SnapshotPngs() {
    std::error_code ec;
    for (const auto& e : fs::directory_iterator(fs::current_path(ec), ec)) {
        const std::string n = e.path().filename().string();
        if (n.rfind("bench", 0) == 0 && e.path().extension() == ".png") pngsBefore[n] = fs::last_write_time(e.path(), ec);
    }
}
void CompareLegacyShots() {
    std::error_code ec;
    std::vector<std::string> names = R.def.shots;
    if (names.empty())
        for (const auto& e : fs::directory_iterator(fs::current_path(ec), ec)) {
            const std::string n = e.path().filename().string();
            if (n.rfind("bench", 0) != 0 || e.path().extension() != ".png") continue;
            auto it = pngsBefore.find(n);
            if (it == pngsBefore.end() || fs::last_write_time(e.path(), ec) > it->second) names.push_back(n);
        }
    std::sort(names.begin(), names.end());
    fs::create_directories(R.runDir + "/shots", ec);
    for (const std::string& n : names) {
        const std::string kept = R.runDir + "/shots/" + n;
        fs::copy_file(n, kept, fs::copy_options::overwrite_existing, ec);
        CompareShot(n, ec ? n : kept, R.def.shotTolerance);
    }
    if (names.empty()) Record("screenshots written", 0.0, ">", "0", false, "the legacy bench wrote no bench*.png");
}
}
bool TakePendingShot() {
    if (!gPendingShot.pending || !Scenario_ForcedDrawsDone()) return false;
    std::error_code ec;
    fs::create_directories(R.runDir + "/shots", ec);
    const std::string name = gPendingShot.pendingShotName;
    const std::string file = name.size() > 4 && name.substr(name.size() - 4) == ".png" ? name : name + ".png";
    const std::string path = R.runDir + "/shots/" + file;
    Image im = LoadImageFromScreen();
    ExportImage(im, path.c_str());
    UnloadImage(im);
    CompareShot(file, path, gPendingShot.pendingShotTol);
    gPendingShot.pending = false;
    gPendingShot.pendingShotReady = true; // a later shot() with the same name returns true without re-reading
    return true;
}
bool ScenarioCtx::shot(const std::string& name, double tolerancePct) {
    if (NoRender()) { fail("c.shot('" + name + "') in a no-render run (#2130): set s.needsRender = true"); return false; }
    if (DrawThrottled() && !Scenario_ForcedDrawsDone()) {
        if (gPendingShot.pendingShotReady && gPendingShot.pendingShotName == name) return true; // taken once the forced draws completed
        gPendingShot.pendingShotName = name; gPendingShot.pendingShotTol = tolerancePct;
        gPendingShot.pending = true; gPendingShot.pendingShotReady = false;
        Scenario_RequestForcedDraws(4);
        return false; // step retries next frame, once the forced draws are done
    }
    if (DrawThrottled() && gPendingShot.pendingShotReady && gPendingShot.pendingShotName == name) return true; // already taken on a drawn frame
    std::error_code ec;
    fs::create_directories(R.runDir + "/shots", ec);
    const std::string file = name.size() > 4 && name.substr(name.size() - 4) == ".png" ? name : name + ".png";
    const std::string path = R.runDir + "/shots/" + file;
    Image im = LoadImageFromScreen();
    ExportImage(im, path.c_str());
    UnloadImage(im);
    return CompareShot(file, path, tolerancePct);
}
bool ScenarioCtx::shotImage(const std::string& name, const Image& image, double tolerancePct) {
    std::error_code ec;
    fs::create_directories(R.runDir + "/shots", ec);
    const std::string file = name.size() > 4 && name.substr(name.size() - 4) == ".png" ? name : name + ".png";
    const std::string path = R.runDir + "/shots/" + file;
    if (!ExportImage(image, path.c_str())) return Record("shot " + file, 0.0, "is", "taken", false, "could not write " + path);
    return CompareShot(file, path, tolerancePct);
}
void ScenarioCtx::grab(const std::string& name) {
    if (DrawThrottled() && !Scenario_ForcedDrawsDone()) { Scenario_RequestForcedDraws(4); return; } // (#4058) read only a drawn frame; don't mark taken yet
    const char* dir = getenv("RAYLIBGAME_SLIDE_SHOTS");
    if (!dir || !*dir || NoRender()) return; // (#2130: nothing drawn, nothing to grab)
    static std::set<std::string> taken; // once per name: steps call it every frame
    if (!taken.insert(name).second) return;
    std::string base = R.def.name;
    for (char& ch : base) if (ch == '/' || ch == ':') ch = '_';
    std::error_code ec;
    fs::create_directories(dir, ec);
    const std::string path = std::string(dir) + "/" + base + "-" + name + ".png";
    Image im = LoadImageFromScreen();
    const bool ok = ExportImage(im, path.c_str());
    UnloadImage(im);
    note("slide shot " + path + (ok ? "" : " FAILED"));
}
namespace {
struct PictureAcc { std::string view; int n = 0, w = 0, h = 0; std::vector<unsigned char> img[3]; long nonFinite = 0, over = 0, speckles = 0; } gPic;
}
bool ScenarioCtx::pictureCheck(const std::string& view, const PictureLimits& lim) {
    static bool noted = false;
    if (DrawThrottled() && !Scenario_ForcedDrawsDone()) { Scenario_RequestForcedDraws(4); return false; } // (#4058) sample only drawn frames; the "return false until 3 samples" pattern then collects three consecutive drawn frames
    if (NoRender() || !SceneTarget_Available()) {
        if (!noted) { noted = true; note("pictureCheck: skipped (no render, or no HDR scene target)"); }
        return true;
    }
    if (gPic.view != view) { gPic = PictureAcc(); gPic.view = view; }
    std::vector<float> hdr; int hw = 0, hh = 0;
    if (SceneTarget_ReadHdr(hdr, hw, hh)) gPic.nonFinite += Picture_NonFinite(hdr.data(), hw, hh);
    Image im = LoadImageFromScreen();
    if (im.data && im.format != PIXELFORMAT_UNCOMPRESSED_R8G8B8A8) ImageFormat(&im, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    if (!im.data || im.width <= 0 || im.height <= 0) { UnloadImage(im); return false; }
    gPic.w = im.width; gPic.h = im.height;
    const unsigned char* px = (const unsigned char*)im.data;
    gPic.img[gPic.n].assign(px, px + (size_t)im.width * (size_t)im.height * 4);
    UnloadImage(im);
    gPic.over = std::max(gPic.over, Picture_OverBright8(gPic.img[gPic.n].data(), gPic.w, gPic.h, 250));
    gPic.speckles = std::max(gPic.speckles, Picture_Speckles(gPic.img[gPic.n].data(), gPic.w, gPic.h, 100));
    if (++gPic.n < 3) return false;
    const double flicker = Picture_FlickerShare(gPic.img[0].data(), gPic.img[1].data(), gPic.img[2].data(), gPic.w, gPic.h, 24);
    metric(view + ": non-finite pixels", (double)gPic.nonFinite, "px");
    metric(view + ": over-bright pixels", (double)gPic.over, "px");
    metric(view + ": speckle pixels", (double)gPic.speckles, "px");
    metric(view + ": flicker share", flicker, "");
    eq(view + ": no non-finite pixels in the HDR frame", (double)gPic.nonFinite, 0.0);
    if (lim.overBright >= 0) between(view + ": over-bright pixels within the limit", (double)gPic.over, 0.0, (double)lim.overBright);
    if (lim.speckles >= 0) between(view + ": speckle pixels within the limit", (double)gPic.speckles, 0.0, (double)lim.speckles);
    if (lim.flicker >= 0.0) between(view + ": flicker share within the limit", flicker, 0.0, lim.flicker);
    gPic = PictureAcc();
    return true;
}
void Scenario_LegacySetup() { if (R.active && R.def.legacyDrives) SnapshotPngs(); }
void Scenario_LegacyFinish() {
    if (!R.active || !R.def.legacyDrives || R.finished) return;
    CompareLegacyShots();
    int failed = 0; for (const auto& k : R.checks) failed += k.pass ? 0 : 1;
    Finish(failed || R.checks.empty() ? "FAIL" : "PASS", failed ? std::to_string(failed) + " of " + std::to_string(R.checks.size()) + " shots differ from their baselines" : "");
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2187) ----
#include <gtest/gtest.h>

TEST(ScenarioVerdict, FailedChecksAreNamed) {
    auto check = [](const char* name, bool pass) { ScenarioCheck k; k.name = name; k.pass = pass; return k; };
    // the prefix stays "<n> of <m> checks failed", so the known lines written before the names keep matching
    EXPECT_EQ(FailedChecksReason({ check("hash cranked edits", true), check("hash flowing water", false) }),
              "1 of 2 checks failed: hash flowing water");
    EXPECT_EQ(FailedChecksReason({ check("a", false), check("b", true), check("c", false) }), "2 of 3 checks failed: a; c");
    EXPECT_EQ(FailedChecksReason({ check("a", false), check("b", false), check("c", false), check("d", false), check("e", false) }),
              "5 of 5 checks failed: a; b; c and 2 more");
    EXPECT_EQ(FailedChecksReason({ check("a", true) }), "0 of 1 checks failed");
}
TEST(ScenarioVerdict, AHostNotListeningIsASkipOnlyWithoutGns) {
    EXPECT_EQ(Scenario_NotListeningFailure(false), nullptr) << "no GameNetworkingSockets: a skip";
    ASSERT_NE(Scenario_NotListeningFailure(true), nullptr) << "with it: the host failed to start";
    EXPECT_NE(std::string(Scenario_NotListeningFailure(true)).find("not listening"), std::string::npos);
}
// (#2461) A baseline update replaces the old file (copy_file's overwrite_existing failed with "File exists" on MinGW).
TEST(Scenario, ReplaceFileOverwrites) {
    std::error_code ec;
    const fs::path dir = fs::temp_directory_path(ec) / "raylibgame_replacefile_test";
    fs::create_directories(dir, ec);
    const std::string a = (dir / "a.txt").string(), b = (dir / "b.txt").string();
    auto write = [](const std::string& p, const char* s) { FILE* f = fopen(p.c_str(), "wb"); ASSERT_TRUE(f); fputs(s, f); fclose(f); };
    write(a, "new");
    write(b, "old");
    ReplaceFile(a, b, ec);
    EXPECT_FALSE(ec) << ec.message();
    char buf[8] = {};
    FILE* f = fopen(b.c_str(), "rb");
    ASSERT_TRUE(f);
    fread(buf, 1, sizeof(buf) - 1, f);
    fclose(f);
    EXPECT_STREQ(buf, "new");
    fs::remove_all(dir, ec);
}
TEST(ScenarioChild, RecordReplacesRunningAfterCapKill) { // (#3186)
    const std::string running = "{\n  \"verdict\": \"RUNNING\"\n}\n";
    const std::string pass = "{\n  \"verdict\": \"PASS\"\n}\n";
    const std::string cap = ChildRecord(running, -2, 123.0, "magic/burden-shade");
    EXPECT_NE(cap.find("\"verdict\": \"TIMEOUT\""), std::string::npos);
    EXPECT_NE(cap.find("ended after 123 s"), std::string::npos);
    EXPECT_EQ(ChildRecord(pass, -2, 123.0, "caves/sinkhole"), pass);
    EXPECT_EQ(ChildRecord(running, 3, 5.0, "magic/burden-shade"), running);
    const std::string err = ChildRecord("", 1, 5.0, "caves/sinkhole");
    EXPECT_NE(err.find("\"verdict\": \"ERROR\""), std::string::npos);
    EXPECT_NE(err.find("no results.json (exit code 1)"), std::string::npos);
}
// (#4997) An unreachable share falls back to the results folder; the env var and a reachable share are kept.
TEST(Scenario, BaselineDirFallback) {
    std::error_code ec;
    const std::string there = (fs::temp_directory_path(ec) / "raylib-baselines").string(); // its parent exists
    const std::string gone = (fs::temp_directory_path(ec) / "raylibgame_no_share" / "raylib-baselines").string();
    EXPECT_EQ(PickBaselineDir("mine", gone, "out"), "mine");
    EXPECT_EQ(PickBaselineDir(nullptr, there, "out"), there);
    EXPECT_EQ(PickBaselineDir(nullptr, gone, "out"), "out/baselines");
    EXPECT_EQ(PickBaselineDir("", gone, "out"), "out/baselines");
}
// (#4997) A recorded baseline is marked as not compared; a failed write fails the check and leaves no "recorded" note.
TEST(Scenario, RecordedBaselineIsNotCompared) {
    std::error_code ec;
    const std::string dir = (fs::temp_directory_path(ec) / "raylibgame_record_test").string();
    fs::remove_all(dir, ec);
    fs::create_directories(dir, ec);
    const std::string shot = dir + "/shot.png";
    FILE* f = fopen(shot.c_str(), "wb");
    ASSERT_NE(f, nullptr);
    fputs("png", f);
    fclose(f);
    const size_t checks = R.checks.size(), notes = R.notes.size();
    EXPECT_TRUE(RecordBaseline("a", shot, dir + "/base", dir + "/base/a.png", "recorded (there was none)", 3.0));
    EXPECT_EQ(NotCompared(R.checks), 1);
    EXPECT_EQ(R.notes.size(), notes + 1);
    // The baseline folder is a file here, so nothing can be written into it.
    EXPECT_FALSE(RecordBaseline("b", shot, shot, shot + "/b.png", "recorded (there was none)", 3.0));
    EXPECT_EQ(NotCompared(R.checks), 1);
    EXPECT_EQ(R.notes.size(), notes + 1);
    R.checks.resize(checks);
    R.notes.resize(notes);
    fs::remove_all(dir, ec);
}
// (#3408) The PC runner skips scenarios that look at the screen; the server GPU job runs only those.
TEST(ScenarioPictures, FilterModes) {
    EXPECT_TRUE(PictureFilterKeeps(nullptr, true));
    EXPECT_TRUE(PictureFilterKeeps("", false));
    EXPECT_FALSE(PictureFilterKeeps("skip", true));
    EXPECT_TRUE(PictureFilterKeeps("skip", false));
    EXPECT_TRUE(PictureFilterKeeps("only", true));
    EXPECT_FALSE(PictureFilterKeeps("only", false));
}

TEST(ScenarioGpuFluid, FilterModes) {
    EXPECT_TRUE(GpuFluidFilterKeeps(nullptr, true));
    EXPECT_TRUE(GpuFluidFilterKeeps("", false));
    EXPECT_FALSE(GpuFluidFilterKeeps("skip", true));
    EXPECT_TRUE(GpuFluidFilterKeeps("skip", false));
    EXPECT_TRUE(GpuFluidFilterKeeps("only", true));
    EXPECT_TRUE(GpuFluidFilterKeeps("only", false));
}

// (#4964) A software renderer skips perf/ and gpu-only scenarios; hardware or empty skips nothing.
TEST(ScenarioGpuSkip, Predicate) {
    ScenarioDef perf, tagged, plain;
    perf.name = "perf/views";
    tagged.name = "visual/mana-field"; tagged.tags = { "visual", "gpu-only" };
    plain.name = "visual/ores"; plain.tags = { "visual" };
    EXPECT_TRUE(SoftwareRendererSkips("llvmpipe", perf));
    EXPECT_TRUE(SoftwareRendererSkips("llvmpipe", tagged));
    EXPECT_FALSE(SoftwareRendererSkips("llvmpipe", plain));
    EXPECT_FALSE(SoftwareRendererSkips("NVIDIA GeForce RTX 3070/PCIe/SSE2", perf));
    EXPECT_FALSE(SoftwareRendererSkips("NVIDIA GeForce RTX 3070/PCIe/SSE2", tagged));
    EXPECT_FALSE(SoftwareRendererSkips("", perf));
    EXPECT_TRUE(SoftwareRendererSkips("LLVMPIPE (LLVM 15.0.7, 256 bits)", perf));
    EXPECT_FALSE(SoftwareRendererSkips("Mesa Intel(R) UHD Graphics 630", perf));
}

// (#3699) The terrain half of the region table: sorted by region key, and the same edits in either
// insertion order give the same table (the chunk map's order must not leak into the dump).
TEST(ScenarioRegionHashes, TerrainTableIsSortedByRegionAndEqualForEqualEdits) {
    TerrainDeltas d;
    const TerrainDeltas::Key nearK = TerrainDeltas::KeyOf(0, 0, 1);
    const TerrainDeltas::Key farK = TerrainDeltas::KeyOf(16, 0, 0); // kRegionChunks 16: two regions
    d.chunks[farK] = std::make_shared<DeltaChunk>(); // the far region first: the table must sort it
    d.chunks[nearK] = std::make_shared<DeltaChunk>();
    const std::vector<std::pair<TerrainDeltas::Key, uint64_t>> table = TerrainRegionHashes(d);
    ASSERT_EQ(table.size(), 2u);
    EXPECT_LT(table[0].first, table[1].first) << "sorted by region key";
    TerrainDeltas e; // the same edits, the other insertion order
    e.chunks[nearK] = std::make_shared<DeltaChunk>();
    e.chunks[farK] = std::make_shared<DeltaChunk>();
    EXPECT_EQ(TerrainRegionHashes(e), table) << "equal edits, equal table";
}

// (#4546) ClearHostSave deletes the five paths derived from the argument after --host and may replace .erosion
// with the shared bake; the planted marker must be gone either way.
TEST(Scenario, ClearHostSaveRemovesStalePaths) {
    std::error_code ec;
    const fs::path dir = fs::temp_directory_path(ec) / "raylibgame_clearhostsave_test";
    fs::remove_all(dir, ec);
    fs::create_directories(dir, ec);
    const std::string save = (dir / "x.sav").string();
    auto plant = [&](const std::string& p) {
        fs::create_directories(fs::path(p).parent_path(), ec);
        FILE* f = fopen(p.c_str(), "wb"); ASSERT_TRUE(f); fputs("stale", f); fclose(f);
    };
    plant(save); plant(save + ".erosion");
    plant(save + ".regions/r.rgn"); plant(save + ".backups/b.bak"); plant(save + ".players/p.player");
    ClearHostSave({ "--host", save });
    EXPECT_FALSE(fs::exists(save, ec)) << ec.message();
    EXPECT_FALSE(fs::exists(save + ".regions", ec)) << ec.message();
    EXPECT_FALSE(fs::exists(save + ".backups", ec)) << ec.message();
    EXPECT_FALSE(fs::exists(save + ".players", ec)) << ec.message();
    // .erosion may exist again: the shared bake copied over it. What must be gone is the planted marker.
    if (fs::exists(save + ".erosion", ec)) {
        FILE* f = fopen((save + ".erosion").c_str(), "rb"); ASSERT_TRUE(f);
        char buf[16] = {}; fread(buf, 1, sizeof(buf) - 1, f); fclose(f);
        EXPECT_STRNE(buf, "stale") << save + ".erosion";
    }
    fs::remove_all(dir, ec);
}

TEST(ScenarioDrawEveryN, NonOptedDrawsEveryFrame) {
    for (long f = 1; f <= 8; ++f) EXPECT_TRUE(ScenarioDrawShouldDraw(f, 1, true, 0)) << "frame " << f;
}
TEST(ScenarioDrawEveryN, RealGpuDrawsEveryFrame) {
    for (long f = 1; f <= 8; ++f) EXPECT_TRUE(ScenarioDrawShouldDraw(f, 4, false, 0)) << "frame " << f;
}
TEST(ScenarioDrawEveryN, OptedDrawsEveryFourth) {
    for (long f = 1; f <= 8; ++f) EXPECT_EQ(ScenarioDrawShouldDraw(f, 4, true, 0), f == 4 || f == 8) << "frame " << f;
}
TEST(ScenarioDrawEveryN, ForcedDrawsOverride) {
    EXPECT_TRUE(ScenarioDrawShouldDraw(1, 4, true, 2));
    EXPECT_TRUE(ScenarioDrawShouldDraw(2, 4, true, 1));
    EXPECT_FALSE(ScenarioDrawShouldDraw(3, 4, true, 0));
}
TEST(ScenarioDrawEveryN, ForcedDrawsNeedFourDrawnFrames) {
    EXPECT_TRUE(ScenarioDrawShouldDraw(1, 4, true, 4));
    EXPECT_TRUE(ScenarioDrawShouldDraw(2, 4, true, 3));
    EXPECT_FALSE(ScenarioDrawShouldDraw(3, 4, true, 0));
}
TEST(ScenarioDrawEveryN, RequestAfterOrdinaryDrawsNeedsFourConsecutive) {
    long consecutive = 0, forcedLeft = 0;
    for (long f = 1; f <= 8; ++f) { // ordinary every-4th draws: a skip resets the run, so it never reaches 4
        const bool draw = ScenarioDrawShouldDraw(f, 4, true, forcedLeft);
        consecutive = ScenarioDrawConsecutive(draw, consecutive);
        EXPECT_LT(consecutive, 4) << "frame " << f;
    }
    if (Scenario_RequestForcedDrawsResets(forcedLeft)) consecutive = 0; // first request resets the count
    forcedLeft = 4; // a request forces drawing until four consecutive drawn frames
    for (long f = 9; f <= 12; ++f) {
        const bool draw = ScenarioDrawShouldDraw(f, 4, true, forcedLeft);
        EXPECT_TRUE(draw) << "frame " << f;
        consecutive = ScenarioDrawConsecutive(draw, consecutive);
        if (forcedLeft > 0) --forcedLeft;
    }
    EXPECT_EQ(consecutive, 4);
}
TEST(ScenarioDrawEveryN, RepeatedRequestDoesNotRestart) {
    EXPECT_TRUE(Scenario_RequestForcedDrawsResets(0)); // first request resets the count
    EXPECT_FALSE(Scenario_RequestForcedDrawsResets(4)); // a retry while forced draws are pending keeps it
    EXPECT_FALSE(Scenario_RequestForcedDrawsResets(1));
    long consecutive = ScenarioDrawConsecutive(true, 0);
    consecutive = ScenarioDrawConsecutive(true, consecutive);
    EXPECT_EQ(consecutive, 2); // two forced draws so far; a retry must not drop this back to 0
}
TEST(ScenarioDrawEveryN, RecordingDrawsEveryFrame) {
    for (long f = 1; f <= 8; ++f) EXPECT_TRUE(ScenarioDrawShouldDraw(f, 4, true, 0, true)) << "frame " << f;
}
TEST(Scenario, OwnBakeEnvKeepsItsBakeToItself) { // (#5165)
    EXPECT_TRUE(OwnBakeEnv({ { "RAYLIBGAME_ANIMALS", "0" }, { "RAYLIBGAME_WIND", "0" } }));
    EXPECT_TRUE(OwnBakeEnv({ { "RAYLIBGAME_EROSION_K", "2" } }));
    EXPECT_FALSE(OwnBakeEnv({ { "RAYLIBGAME_WEATHER_FORCE", "0" }, { "RAYLIBGAME_EROSION", "1" } }));
    EXPECT_FALSE(OwnBakeEnv({}));
}
#endif
