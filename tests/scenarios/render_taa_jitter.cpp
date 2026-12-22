// render/taa-jitter and render/taa-off (#3410, #1924 B1): the TAA groundwork inside the real frame, with nothing resolved yet.
// render/taa-jitter runs with RAYLIBGAME_TAA_JITTER=1 and, on a still camera over the start's grass, checks:
//   - every frame's jitter is the Halton offset of its frame index (taa.h), inside +-0.5 render pixels, with all phases seen
//     (8 at 100 %; 18 at 67 %: the phase count follows the render size, not the window's);
//   - the Hi-Z view-projection is identical every frame: the jitter did not reach it;
//   - the history is valid on a still camera, and is not after SceneTarget_ResetHistory(), a 300 m cut, or a render-scale change
//     (the target is re-created), and recovers within a few frames each time; a reset or re-create restarts the index.
// render/taa-off (no switch) checks that none of it runs: zero jitter, no history, index 0.
// Headless there is no scene target: both note it and pass (the PC and the runner's GPU tier check them).
#include "scenario.h"
#include "scenetarget.h"
#include "taa.h"
#include "world.h"
#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <cstring>
#include <cmath>
#include <cstdio>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace {
struct Obs { long frame; int idx; float jx, jy; bool valid; bool hiz; Matrix vp; };
std::vector<Obs> obs;
long lastFrame = -1;
int phase = 0;
long phaseStart = 0;
int idxBeforeReset = 0;
bool headless = false;

void Look(ScenarioCtx& c, float lift = 1.7f, float slide = 0.0f) {
    if (slide != 0.0f) lift = 80.0f; // 300 m aside the terrain may be higher: stay above it (a camera in the ground is not what is tested)
    const Vector3 up = c.spawnDirLocal();
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const float ground = c.field->radius + c.field->elevation(up);
    const Vector3 eye = Vector3Add(Vector3Scale(up, ground + lift), Vector3Scale(t1, slide));
    const Vector3 at = Vector3Add(Vector3Scale(up, ground), Vector3Scale(t1, 3.0f + slide));
    c.camera(eye, at, up);
}

void Observe(ScenarioCtx& c) {
    if (c.frame == lastFrame) return;
    lastFrame = c.frame;
    Obs o{ c.frame, 0, 0, 0, SceneTarget_TaaHistoryValid(), false, Matrix{} };
    o.idx = SceneTarget_TaaJitter(o.jx, o.jy);
    unsigned tex; int w, h, l;
    o.hiz = SceneTarget_HiZ(tex, w, h, l, o.vp);
    obs.push_back(o);
}

int Phases() {
    int rw = 0, rh = 0, ow = 0, oh = 0;
    SceneTarget_RenderSize(rw, rh); SceneTarget_OutputSize(ow, oh);
    return Taa::PhaseCount(rw, rh, ow, oh);
}

// A window of frames: each one's jitter is the sequence's value for its index; all phases show up; Hi-Z matrices equal.
void CheckSequence(ScenarioCtx& c, const std::string& n, size_t from, int phases) {
    std::set<std::pair<float, float>> seen;
    int bad = 0, outside = 0, hizDiffer = 0, hizCount = 0;
    for (size_t i = from; i < obs.size(); ++i) {
        const Obs& o = obs[i];
        float jx, jy;
        Taa::Jitter(o.idx, phases, jx, jy);
        if (o.idx < 0 || o.jx != jx || o.jy != jy) ++bad;
        if (fabsf(o.jx) > 0.5f || fabsf(o.jy) > 0.5f) ++outside;
        seen.insert({ o.jx, o.jy });
        if (o.hiz) {
            ++hizCount;
            // vp = P * V (column vectors) and a plain reversed P has m8 = m9 = 0: row 0 is m0 * (view row 0), row 1 is m5 * (view
            // row 1) and row 3 is -(view row 2), so rows 0 and 1 stay perpendicular to row 3 (right, up against back). A jitter
            // adds m8 (m9) times row 3 to row 0 (1): a dot of -m8 (-m9), up to 2 * 0.5 / 640. The planet's spin moves the camera,
            // so the matrices themselves cannot be compared from frame to frame.
            for (int r = 0; r < 2; ++r) {
                double d = 0.0;
                for (int k = 0; k < 3; ++k) d += (double)Taa::MatAt(o.vp, r, k) * Taa::MatAt(o.vp, 3, k);
                if (fabs(d) > 2e-6) { ++hizDiffer; break; }
            }
        }
    }
    c.eq(n + ": frames whose jitter is not the sequence's value for their index", bad, 0);
    c.eq(n + ": frames with a jitter outside +-0.5 px", outside, 0);
    c.eq(n + ": distinct offsets seen (" + std::to_string(phases) + " phases)", (double)seen.size(), (double)phases);
    if (hizCount > 1) c.eq(n + ": Hi-Z view-projections carrying a jitter (must be none)", hizDiffer, 0);
    else c.note(n + ": no Hi-Z pyramid to compare (RAYLIBGAME_HIZ=0)");
}

// Within `n` observations from `from`: at least one frame without history, then valid again at the end.
void CheckInvalidThenRecovers(ScenarioCtx& c, const std::string& n, size_t from, size_t n_) {
    int invalid = 0;
    for (size_t i = from; i < obs.size() && i < from + n_; ++i) if (!obs[i].valid) ++invalid;
    c.gt(n + ": frames without history right after", invalid, 0);
    c.check(n + ": the history is valid again after a few frames", !obs.empty() && obs.back().valid);
}
}

SCENARIO("render/taa-jitter") {
    s.tags = { "render", "world", "planet" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 120.0;
    s.needsRender = true;
    s.env = { { "RAYLIBGAME_TAA_JITTER", "1" } };
    s.step("look down at the grass at the start", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        Look(c);
        if (!(c.T > 2.0 && WorldIdle())) return false;
        int rw = 0, rh = 0;
        SceneTarget_RenderSize(rw, rh);
        headless = rw == 0 && rh == 0;
        if (headless) c.note("no scene target (headless, nothing drawn): checks skipped");
        else c.check("the TAA switch reached the scene target", SceneTarget_TaaJitterOn());
        obs.clear(); lastFrame = -1; phase = 0; phaseStart = 0;
        return true;
    });
    s.step("a still camera: the sequence, the Hi-Z matrix, a valid history", 30.0, [](ScenarioCtx& c) {
        Look(c);
        if (headless) return true;
        Observe(c);
        if (obs.size() < 64) return false;
        CheckSequence(c, "still, 100 pct", 2, Phases());
        int valid = 0;
        for (size_t i = 2; i < obs.size(); ++i) valid += obs[i].valid ? 1 : 0;
        c.gt("still, 100 pct: frames with a valid history (of " + std::to_string(obs.size() - 2) + ")", valid, (double)(obs.size() - 2) * 0.95);
        return true;
    });
    s.step("SceneTarget_ResetHistory: no history, the index restarts", 20.0, [](ScenarioCtx& c) {
        Look(c);
        if (headless) return true;
        if (phaseStart == 0) { idxBeforeReset = obs.empty() ? 0 : obs.back().idx; SceneTarget_ResetHistory(); phaseStart = c.frame; obs.clear(); lastFrame = -1; return false; }
        Observe(c);
        if (obs.size() < 8) return false;
        CheckInvalidThenRecovers(c, "reset", 0, 4);
        c.check("reset: the frame index restarted (was " + std::to_string(idxBeforeReset) + ")", obs.front().idx <= 2 && obs.front().idx < idxBeforeReset);
        phaseStart = 0; obs.clear(); lastFrame = -1;
        return true;
    });
    s.step("a 300 m cut: no history for a frame, then it recovers", 20.0, [](ScenarioCtx& c) {
        if (headless) return true;
        if (phaseStart == 0) { phaseStart = c.frame; obs.clear(); lastFrame = -1; }
        Look(c, 1.7f, c.frame - phaseStart < 6 ? 0.0f : 300.0f); // 6 frames in place, then 300 m to the side
        Observe(c);
        if (obs.size() < 40) return false;
        CheckInvalidThenRecovers(c, "300 m cut", 6, 10);
        phaseStart = 0; obs.clear(); lastFrame = -1;
        return true;
    });
    s.step("render scale 67 pct: the target is re-created, the phase count follows the render size", 40.0, [](ScenarioCtx& c) {
        Look(c, 1.7f, 300.0f);
        if (headless) return true;
        if (phaseStart == 0) { phaseStart = c.frame; SceneTarget_SetRenderScale(0.67f); obs.clear(); lastFrame = -1; return false; }
        if (c.frame - phaseStart < 12) { Observe(c); return false; } // the re-create and the Hi-Z build settle
        if (c.frame - phaseStart == 12) { CheckInvalidThenRecovers(c, "scale 67", 0, 10); obs.clear(); lastFrame = -1; return false; }
        Observe(c);
        if (obs.size() < 40) return false;
        const int ph = Phases();
        c.eq("scale 67: phase count (8 x 1.5^2 = 18)", ph, 18);
        CheckSequence(c, "still, 67 pct", 0, ph);
        SceneTarget_SetRenderScale(1.0f);
        phaseStart = 0; obs.clear(); lastFrame = -1;
        return true;
    });
}

SCENARIO("render/taa-off") {
    s.tags = { "render", "world", "planet" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("look down at the grass at the start", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        Look(c);
        obs.clear(); lastFrame = -1;
        return c.T > 2.0 && WorldIdle();
    });
    s.step("the switch is off: no jitter, no history, no index", 30.0, [](ScenarioCtx& c) {
        Look(c);
        int rw = 0, rh = 0;
        SceneTarget_RenderSize(rw, rh);
        if (rw == 0 && rh == 0) { c.note("no scene target (headless, nothing drawn): checks skipped"); return true; }
        Observe(c);
        if (obs.size() < 30) return false;
        c.check("RAYLIBGAME_TAA_JITTER unset: the switch is off", !SceneTarget_TaaJitterOn());
        int jittered = 0, valid = 0, indexed = 0;
        for (const Obs& o : obs) { jittered += (o.jx != 0.0f || o.jy != 0.0f); valid += o.valid; indexed += o.idx != -1; }
        c.eq("frames with a jitter", jittered, 0);
        c.eq("frames with a TAA history", valid, 0);
        c.eq("frames with a jitter index", indexed, 0);
        c.eq("SceneTarget_TaaFrameIndex", SceneTarget_TaaFrameIndex(), 0);
        const Matrix p = SceneTarget_PlainProjection(), r = rlGetMatrixProjection();
        c.check("SceneTarget_PlainProjection is the projection itself", memcmp(&p, &r, sizeof p) == 0);
        return true;
    });
}
