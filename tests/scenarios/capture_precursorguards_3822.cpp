// Capture only (#3822), not for merging: a naturally built precursor ruin site and its sentinels (seed 42, the site
// count forced on). The player is set down 60 m off so the world placement builds it, then six close views of the
// sentinels (in turn), one recorded frame each, each checked for a clear line of sight: a view without one fails the run.
// "before" branch: each view is recorded twice from one camera: even frames with the sentinels drawn ("after"), odd
// frames with them not drawn ("before", animals.cpp ViewOf). One run for both, as a second run picks other bearings
// (job 1716 against 1710: the nearest sentinel rests a little elsewhere, so another bearing is the first clear one).
// Run with --record NAME --record-on-cue --record-continue --record-every 30 --frames 12 (without --record-continue the
// recorder ends the game at its last frame, before the last step is done). After the cue the recorder waits for an
// idle world, so the views only advance with the frames it really takes (job 1375 moved them on a frame count: 0 frames).
#include "scenario.h"
#include "animals.h"
#include "player.h"
#include "plots.h"
#include "recorder.h"
#include "structures.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <vector>
#include <string>

extern bool gCaptureHideSentinel; // animals.cpp

namespace {
constexpr int kViews = 6;
Vector3 site{};
std::string siteSet;
double setAt = -1.0, readyAt = -1.0;
int view = -1, shot = 0; // shot: recorded frames so far
bool cued = false;
Vector3 eye{}, target{};

// The sentinels (body-local feet), nearest the site first.
std::vector<Vector3> SentinelPos() {
    std::vector<Vector3> out;
    for (int i = 0; i < Animals_Count(); ++i)
        if (Animals_SpeciesOf(i).first == "ruin_sentinel") out.push_back(Animals_Position(i));
    std::sort(out.begin(), out.end(), [](Vector3 a, Vector3 b) { return Vector3Distance(a, site) < Vector3Distance(b, site); });
    return out;
}

int Sentinels() { return (int)SentinelPos().size(); }

bool Solid(const Planetoid& body, Vector3 local) { // rock or any built part
    if (body.field->density(local, body.edits.get()) >= ISO_LEVEL) return true;
    Plot* pl = body.plots ? body.plots->plotFor(local, 0.0f, false) : nullptr;
    if (!pl) return false;
    const int id = pl->partAt(pl->cellAt(pl->toPlot(local)));
    return id >= 0 && id < (int)pl->parts.size();
}

bool Sees(const Planetoid& body, Vector3 eye, Vector3 at) {
    const float len = Vector3Distance(eye, at);
    for (float d = 0.0f; d < len - 0.3f; d += 0.1f)
        if (Solid(body, Vector3Lerp(eye, at, d / len))) return false;
    return true;
}

// Room round the eye, so the near plane is in no wall (job 1562: the eye passed the line test but sat against one).
bool Clear(const Planetoid& body, Vector3 eye) {
    for (int x = -1; x <= 1; ++x)
        for (int y = -1; y <= 1; ++y)
            for (int z = -1; z <= 1; ++z)
                if (Solid(body, Vector3Add(eye, Vector3{ 0.4f * x, 0.4f * y, 0.4f * z }))) return false;
    return true;
}

// View i looks at sentinel i % n from close up: the first of 16 bearings with a clear line to its head.
bool PickView(ScenarioCtx& c, int i, Vector3& eye, Vector3& at) {
    const std::vector<Vector3> all = SentinelPos();
    if (all.empty()) return false;
    const Vector3 feet = all[i % (int)all.size()];
    const Vector3 up = Vector3Normalize(feet);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 1, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, up);
    at = Vector3Add(feet, Vector3Scale(up, 0.9f));
    const int k = (i / (int)all.size()) % 3;
    const float out[3] = { 3.5f, 5.0f, 7.0f }, high[3] = { 1.5f, 3.0f, 4.5f };
    for (float lift : { 0.0f, 3.0f, 7.0f }) // (a sentinel in the dug yard: look down over the wall)
        for (int b = 0; b < 16; ++b) {
            const float a = (float)(b + 5 * k) * 2.0f * PI / 16.0f;
            const Vector3 side = Vector3Add(Vector3Scale(t1, cosf(a)), Vector3Scale(t2, sinf(a)));
            eye = Vector3Add(at, Vector3Add(Vector3Scale(side, out[k]), Vector3Scale(up, high[k] + lift)));
            if (Clear(*c.body, eye) && Sees(*c.body, eye, at) && Sees(*c.body, eye, Vector3Add(at, Vector3Scale(up, 0.5f)))) return true;
        }
    return false;
}
}

SCENARIO("capture/precursorguards") {
    s.tags = { "capture" };
    s.world = ScenarioWorld::Planet;
    // --record-hud 0 here, not left to the job: the last step counts Recorder_WantsFrame(false), which is never true with
    // the HUD recorded (job 1562: 6 frames taken, the step saw none and ran out of time)
    s.args = { "--day", "--no-hud", "--record-hud", "0" };
    s.timeout = 900.0;
    s.record = false; // (the capture job's own --record)
    s.needsRender = true;
    s.step("pick the nearest precursor site", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0 || !player.nearest) return false;
        const Vector3 me = c.body->toLocalD(player.position).toFloat();
        if (!Structures_CapturePrecursor(*c.body, me, site, siteSet)) { c.fail("no precursor site"); return true; }
        c.note(TextFormat("%s %.0f m off", siteSet.c_str(), Vector3Distance(site, me)));
        return true;
    });
    s.step("walk up to it and let it build", 400.0, [](ScenarioCtx& c) {
        if (setAt < 0.0) {
            const Vector3 p = Vector3Normalize(site);
            const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(p, Vector3{ 0, 1, 0 }));
            const Vector3 d = Vector3Normalize(Vector3Add(p, Vector3Scale(t1, 60.0f / c.field->radius)));
            player.flyMode = false;
            player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(d, c.field->radius + c.field->elevation(d) + 1.0f)));
            setAt = c.T;
            return false;
        }
        c.waitingFor(TextFormat("the site built (%d jobs pending; last skip: %s)", Structures_JobsPending(), Structures_LastSkip()));
        if (!(c.body->plots && c.body->plots->plotFor(site, 25.0f, false)) || Structures_JobsPending() > 0) return false;
        c.note(TextFormat("built; %d ruin sentinels", Sentinels()));
        c.check("the site has its sentinels", Sentinels() >= 2, TextFormat("%d", Sentinels()));
        for (const Vector3 p : SentinelPos()) {
            const Vector3 d = Vector3Normalize(p);
            c.note(TextFormat("sentinel %.1f m from the site, %+.1f m from the field's ground, chest in solid: %d", Vector3Distance(p, site),
                              Vector3Length(p) - c.field->radius - c.field->elevation(d), (int)Solid(*c.body, Vector3Add(p, Vector3Scale(d, 0.9f)))));
        }
        return true;
    });
    s.step("six close views of the sentinels, each with and without them", 400.0, [](ScenarioCtx& c) {
        if (shot >= 2 * kViews) {
            c.check("six views taken", true);
            return true;
        }
        if (view != shot / 2) { // moved the frame after a recorded pair: the other 29 frames of --record-every to stream in
            view = shot / 2;
            if (!PickView(c, view, eye, target)) { c.fail(TextFormat("view %d: no sentinel in clear sight", view)); return true; }
        }
        c.camera(eye, target, Vector3Normalize(target));
        // set on the tick before the recorder's test, never after it: the recorded frame is drawn after this step
        gCaptureHideSentinel = shot % 2 == 1;
        float off = 1e9f;
        for (const Vector3 p : SentinelPos()) off = fminf(off, Vector3Distance(Vector3Add(p, Vector3Scale(Vector3Normalize(p), 0.9f)), target));
        if (!cued) {
            if (readyAt < 0.0 || !WorldIdle()) { readyAt = c.T; c.waitingFor("the view to settle"); return false; }
            if (c.T - readyAt < 3.0) return false;
            // (they settle after spawning: aim again, and let the world settle at the new view before the cue)
            if (off >= 0.5f) { view = -1; readyAt = -1.0; return false; }
            cued = true;
            c.cue();
            return false;
        }
        if (!Recorder_WantsFrame(false)) { // true on exactly the frames the recorder takes
            c.waitingFor(TextFormat("recorded frame %d (the recorder starts on an idle world)", shot));
            return false;
        }
        c.check(TextFormat("frame %d (view %d%s) aims at a sentinel in sight", shot, view, shot % 2 ? ", hidden" : ""), off < 1.0f && Sees(*c.body, eye, target),
                TextFormat("%.1f m away, %.1f m off the aim", Vector3Distance(eye, target), off));
        ++shot;
        return false;
    });
}
