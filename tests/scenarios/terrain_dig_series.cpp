#include "scenario.h"
#include "glcaps.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cctype>
#include <string>
#include <unordered_set>
#include <vector>
namespace {
using Clock = std::chrono::steady_clock;
struct State {
    bool started = false, skipped = false;
    Vector3 up{}, side{}, ground{};
    std::unordered_set<NodeKey> before;
    std::unordered_set<NodeKey> everReady; // ready at any poll: evicted nodes stay counted, they completed
    std::vector<NodeKey> ordinary;
    int digs = 0, duringReady = 0;
    double lastDigStartMs = -1.0; // World_ArrivalNowMs() just before the last dig
    Clock::time_point start{}, lastFrame{}, lastDig{};
    std::vector<double> frameMs;
} S;
bool NoHardwareRenderer() {
    std::string r = GL_Caps().renderer;
    for (char& ch : r) ch = (char)std::tolower((unsigned char)ch);
    return r.empty() || r.find("llvmpipe") != std::string::npos || r.find("softpipe") != std::string::npos ||
           r.find("swiftshader") != std::string::npos || r.find("software rasterizer") != std::string::npos ||
           r.find("null gl") != std::string::npos;
}
int ReadyCount(ScenarioCtx& c, const std::vector<NodeKey>& keys) { int n = 0; for (const NodeKey& k : keys) { auto it = c.body->nodes.find(k); if (it != c.body->nodes.end() && it->second->ready) ++n; } return n; }
void PollEverReady(ScenarioCtx& c) { for (const NodeKey& k : S.ordinary) { auto it = c.body->nodes.find(k); if (it != c.body->nodes.end() && it->second->ready) S.everReady.insert(k); } }
bool AllReady(ScenarioCtx& c, const std::vector<NodeKey>& keys) { PollEverReady(c); for (const NodeKey& k : keys) { auto it = c.body->nodes.find(k); if (it != c.body->nodes.end() && !it->second->ready) return false; } return true; } // evicted nodes are done with: only present-and-unready blocks completion
} // namespace
SCENARIO("terrain/dig-series") {
    s.tags = { "world", "Sandbox", "gpu-only" };
    s.world = ScenarioWorld::Sandbox; s.args = { "--day" }; s.timeout = 180.0;
    s.needsRender = true; s.realTime = true;
    s.step("dig every 0.25 s for 10 s while moving 800 m", 30.0, [](ScenarioCtx& c) {
        if (S.skipped) return true;
        if (!S.started) {
            if (NoHardwareRenderer() || GetScreenWidth() <= 0 || GetScreenHeight() <= 0) {
                c.note("skip: no hardware renderer (null/software): frame and arrival timing need a real GPU");
                c.skip("no hardware renderer: dig-series timing needs a real GPU");
                S.skipped = true; return true;
            }
            c.waitingFor("an idle world");
            if (c.T < 1.0 || !WorldIdle()) return false;
            S.up = Vector3Normalize(c.spawnDirLocal());
            S.side = Vector3Normalize(Vector3CrossProduct(S.up, { 0, 1, 0 }));
            S.ground = Vector3Scale(S.up, c.field->radius + c.field->elevation(S.up));
            for (const auto& n : c.body->nodes) S.before.insert(n.first);
            S.start = S.lastFrame = S.lastDig = Clock::now(); S.started = true; return false; // wall-clock: digs are paced in real time
        }
        const auto now = Clock::now(); // wall-clock: pacing and frame-time metrics
        S.frameMs.push_back(std::chrono::duration<double, std::milli>(now - S.lastFrame).count());
        S.lastFrame = now;
        const double elapsed = std::chrono::duration<double>(now - S.start).count();
        if (elapsed >= 10.0 && S.digs >= 40) {
            for (const auto& n : c.body->nodes) if (!S.before.count(n.first)) S.ordinary.push_back(n.first);
            S.duringReady = ReadyCount(c, S.ordinary);
            c.check("ordinary blocks were requested during the series", !S.ordinary.empty(), std::to_string(S.ordinary.size()));
            c.check("some ordinary blocks completed during the series", S.duringReady > 0, std::to_string(S.duringReady));
            const size_t over33 = (size_t)std::count_if(S.frameMs.begin(), S.frameMs.end(), [](double v) { return v > 33.0; });
            c.metric("dig-series: frames over 33 ms", (double)over33, "");
            c.metric("dig-series: worst frame", S.frameMs.empty() ? 0.0 : *std::max_element(S.frameMs.begin(), S.frameMs.end()), "ms");
            c.metric("dig-series: ordinary blocks requested", (double)S.ordinary.size(), "");
            c.metric("dig-series: ordinary blocks ready at series end", (double)S.duringReady, "");
            return true;
        }
        if (now - S.lastDig >= std::chrono::milliseconds(250)) {
            S.lastDig = now;
            const float along = 20.0f * (float)S.digs;
            // On a sphere a tangent step leaves the ground: re-project onto the surface along the radial direction.
            const Vector3 d = Vector3Normalize(Vector3Add(S.ground, Vector3Scale(S.side, along)));
            const Vector3 at = Vector3Scale(d, c.field->radius + c.field->elevation(d));
            c.camera(Vector3Add(at, Vector3Scale(d, 30.0f)), at, d);
            S.lastDigStartMs = World_ArrivalNowMs();
            ApplyTerrainEdit(*c.body, { at, 1.5f, -1.0f, true }, EditCause::Player);
            if (++S.digs == 40) World_WatchLastEdit();
        }
        return false;
    });
    s.step("ordinary blocks finish within 30 s after the series; last edit arrives", 35.0, [](ScenarioCtx& c) {
        if (S.skipped) return true;
        c.waitingForWall("ordinary blocks finishing after the series"); // wall-clock: the 30 s give-up is real time
        if (!AllReady(c, S.ordinary)) {
            if (c.wall < 30.0) return false; // wall-clock: 30 s give-up, real time
            int presentUnready = 0; for (const NodeKey& k : S.ordinary) { auto it = c.body->nodes.find(k); if (it != c.body->nodes.end() && !it->second->ready) ++presentUnready; }
            c.check("all ordinary blocks ready within 30 s", false, std::to_string(S.everReady.size()) + "/" + std::to_string(S.ordinary.size()) + " present-unready=" + std::to_string(presentUnready)); // reached when a present block is still unready after 30 s
            return true;
        }
        c.waitingForWall("last edited node arriving"); // wall-clock: arrival polling, not sim time
        const EditArrivalStats a = World_EditArrivalStats();
        if (!a.complete && c.wall < 30.0) return false; // wall-clock: arrival can lag AllReady by a frame; keep waiting
        c.check("last edited node arrived", a.complete && a.members > 0, std::to_string(a.arrived) + "/" + std::to_string(a.members));
        c.metric("dig-series: ms until last edited node arrived", EditArrivalElapsedMs(a.lastMs, S.lastDigStartMs), "ms");
        return true;
    });
}
