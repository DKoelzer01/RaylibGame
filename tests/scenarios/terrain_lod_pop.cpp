// tests/scenarios/terrain_lod_pop.cpp — terrain/lod-pop (#4834): fly a fixed path;
// at each stop compare frames of the current chunk set vs the previous stop's.
#include "scenario.h"
#include "world.h"
#include "scenetarget.h"
#include <algorithm>
#include <cmath>
#include <unordered_set>
#include <vector>

namespace {
constexpr int kStops = 8;
constexpr float kGap = 250.0f, kHeight = 250.0f;
Planetoid* kBody = nullptr;
std::vector<Chunk*> kSaved, kKept;
std::vector<float> kCur, kPrev;
int kCurW = 0, kCurH = 0, kPrevW = 0, kPrevH = 0;
int kStop = 0, kPhase = 0, kWait = 0, kMode = 0;
bool kArmed = false;
double kMaxPop = 0.0;
bool kAllFinite = true;

// live chunk pointers of the body: compare by pointer only, never dereference a possibly freed prevList entry
std::unordered_set<Chunk*> LiveSet() {
    std::unordered_set<Chunk*> s;
    if (kBody) for (auto& kv : kBody->nodes) if (kv.second) s.insert(kv.second.get());
    return s;
}

void ClearHook() { gScenarioDrawTerrain = nullptr; gScenarioCamera = false; }
struct HookGuard { ~HookGuard() { ClearHook(); } }; // process-exit backstop: timeout/fail paths never return from a step
HookGuard kHookGuard;

// NOTE: water and particles are not frozen or masked; the pop numbers include their per-frame changes and are uncalibrated.
const std::vector<Chunk*>* PopHook(const std::vector<Chunk*>& prevList, const RenderContext&) {
    if (!kBody) return nullptr;
    const auto live = LiveSet();
    bool mine = false;
    for (Chunk* c : prevList) if (c && live.count(c)) { mine = true; break; }
    if (!mine) return nullptr;   // not this body's list: draw as usual
    if (kMode == 0) { if (kArmed) { kSaved = prevList; kArmed = false; } return nullptr; }
    kKept.clear();               // filter freed chunks (eviction) out
    for (Chunk* c : kSaved) if (c && live.count(c)) kKept.push_back(c);
    return kKept.empty() ? nullptr : &kKept;
}

bool Grab(std::vector<float>& out, int& w, int& h) {
    out.clear(); w = h = 0;
    return SceneTarget_Available() && SceneTarget_ReadHdr(out, w, h);
}

double Pop999(const std::vector<float>& a, int wa, int ha,
              const std::vector<float>& b, int wb, int hb) {
    if (a.empty() || b.empty() || wa != wb || ha != hb) return NAN;
    if (a.size() != (size_t)wa * ha * 4u || b.size() != (size_t)wb * hb * 4u) return NAN;
    std::vector<double> v;
    auto byte = [](float f) { int q = (int)lrintf(f * 255.0f); return q < 0 ? 0 : (q > 255 ? 255 : q); };
    for (int py = 0; py + 3 < ha; py += 4)
        for (int px = 0; px + 3 < wa; px += 4) {
            double sum = 0.0;
            for (int y = 0; y < 4; ++y) for (int x = 0; x < 4; ++x) {
                const size_t i = ((size_t)(py + y) * wa + (px + x)) * 4;
                double d = 0.0;
                for (int ch = 0; ch < 3; ++ch)
                    d = std::max(d, fabs((double)byte(a[i + ch]) - byte(b[i + ch])));
                sum += d;
            }
            v.push_back(sum / 16.0 / 255.0);
        }
    if (v.empty()) return NAN;
    std::sort(v.begin(), v.end());
    return v[(size_t)(0.999 * (v.size() - 1))];
}

void View(ScenarioCtx& c, float along) {
    const Vector3 up = Vector3Normalize(c.spawnDirLocal());
    const Vector3 ref = fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
    const Vector3 tan = Vector3Normalize(Vector3CrossProduct(up, ref));
    const float R = c.body->radius;
    const Vector3 eye = Vector3Add(Vector3Scale(up, R + kHeight), Vector3Scale(tan, along));
    const Vector3 target = Vector3Add(Vector3Scale(up, R), Vector3Scale(tan, along + 400.0f));
    gScenarioCamera = true;
    c.camera(eye, target, up);
}
} // namespace

SCENARIO("terrain/lod-pop") {
    s.tags = { "terrain", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.seed = 42;
    s.needsRender = true;
    s.args = { "--day", "--window", "1280", "720" };   // fixed sun, fixed resolution
    s.env = { { "RAYLIBGAME_WEATHER_FORCE", "0" } };   // clear sky: no rain in the diff
    s.timeout = 480.0;

    s.step("an idle world", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (!(c.T > 1.0 && WorldIdle())) return false;
        gScenarioDrawTerrain = PopHook;
        kArmed = true;
        return true;
    });

    // A read during a step sees the LAST DRAWN frame. prevDrawList stays stale
    // after a teleport (UpdateLod early-outs while the camera is still): save it
    // once per stop, filter for live nodes, draw it in phase 2.
    s.step("measure the pop along the path", 300.0, [](ScenarioCtx& c) {
        kBody = c.body;
        View(c, kStop * kGap);
        gScenarioDrawTerrain = PopHook;
        auto bail = [&](const char* why) {
            ClearHook();
            c.fail(why); return true;
        };
        switch (kPhase) {
        case 0: // settle; the teleport frame saved the outgoing set
            c.waitingFor("an idle world at this stop");
            if (!(WorldIdle() && c.t > 1.0)) return false;
            kPhase = 1; kWait = 0; return false;
        case 1: // current set; read back on frame 2
            if (++kWait < 2) return false;
            if (!Grab(kCur, kCurW, kCurH)) return bail("SceneTarget_ReadHdr failed: no HDR scene target");
            kMode = 1; kPhase = 2; kWait = 0; return false;
        default: // saved outgoing set; read back, compare
            if (++kWait < 2) return false;
            if (!Grab(kPrev, kPrevW, kPrevH)) return bail("SceneTarget_ReadHdr failed: no HDR scene target");
            gScenarioDrawTerrain = nullptr;
            const double pop = Pop999(kCur, kCurW, kCurH, kPrev, kPrevW, kPrevH);
            kAllFinite = kAllFinite && std::isfinite(pop);
            kMaxPop = std::max(kMaxPop, std::isfinite(pop) ? pop : 0.0);
            c.note(TextFormat("lod-pop stop %d: p99.9 = %.4f (4x4 patch mean /255, %zu live prev nodes)",
                              kStop, pop, kKept.size()));
            if (++kStop >= kStops) {
                gScenarioCamera = false;
                c.note("lod-pop: water and particles not masked; limits uncalibrated");
                c.metric("max LOD pop p99.9 (4x4 patch mean /255)", kMaxPop, "");
                c.check("all LOD pop numbers finite", kAllFinite);
                return true;
            }
            kMode = 0; kArmed = true; kPhase = 0; kWait = 0; return false;
        }
    });
}
