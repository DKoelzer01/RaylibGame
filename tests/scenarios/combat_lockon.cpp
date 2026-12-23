// combat/lockon-jitter (#1712): the soft lock-on's view while the player strafes round the target, and while the target runs
// across the view, on steady and on uneven frame times. Measured on each rendered frame: where the drawn target sits against
// the view's centre (yaw and pitch, degrees). "jitter" is the frame-to-frame change of that offset (RMS and worst), "off" its
// mean size. A locked view that keeps up holds the offset still; one that trails by a frame shakes with the frame time.
#include "scenario.h"
#include "animals.h"
#include "player.h"
#include "playerinput.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
struct LockSt {
    uint64_t net = 0; Vector3 at{}, face{}, fleeFrom{}, runStart{};
    bool have = false; double px = 0, py = 0;            // the offset last frame
    int n = 0, nd = 0; double sumOff = 0, sumD2 = 0, maxD = 0;
    int k = 0;                                           // uneven frame time index
    Vector3 feet{}; double walked = 0.0;                 // the player's path this phase (m)
} L;

constexpr float kUneven[] = { 1.0f / 144, 1.0f / 45, 1.0f / 90, 1.0f / 30, 1.0f / 120, 1.0f / 60 };
constexpr float kSteady = 1.0f / 60;

int Dummy() { return L.net ? Animals_FindNet(L.net) : -1; }
void Hold() { if (Dummy() >= 0) Animals_TestPin(Dummy(), L.at, L.face); }
void Reset() { L.have = false; L.n = L.nd = 0; L.sumOff = L.sumD2 = L.maxD = L.walked = 0; L.k = 0; }

// The frame just drawn (a step runs before the next frame's input and sim steps).
void Sample(ScenarioCtx& c) {
    Vector3 target;
    if (!Animals_TestDrawnCentre(c.world, Dummy(), target)) return;
    const Camera3D& cam = c.world.camera;
    const Vector3 f = Vector3Normalize(Vector3Subtract(cam.target, cam.position));
    const Vector3 r = Vector3Normalize(Vector3CrossProduct(f, cam.up)), u = Vector3CrossProduct(r, f);
    const Vector3 d = Vector3Subtract(target, cam.position);
    const double x = atan2((double)Vector3DotProduct(d, r), (double)Vector3DotProduct(d, f)) * RAD2DEG;
    const double y = atan2((double)Vector3DotProduct(d, u), (double)Vector3DotProduct(d, f)) * RAD2DEG;
    L.sumOff += std::hypot(x, y); ++L.n;
    const Vector3 feet = c.body->toLocal((player.position - c.world.renderOrigin).toFloat());
    if (L.have) L.walked += Vector3Distance(feet, L.feet);
    L.feet = feet;
    if (L.have) { const double dd = std::hypot(x - L.px, y - L.py); L.sumD2 += dd * dd; L.maxD = std::max(L.maxD, dd); ++L.nd; }
    L.have = true; L.px = x; L.py = y;
}

// The phase's numbers, and the guard: a view that keeps up.
void Report(ScenarioCtx& c, const std::string& name) {
    const double rms = L.nd ? std::sqrt(L.sumD2 / L.nd) : 0.0, off = L.n ? L.sumOff / L.n : 0.0;
    c.metric(name + ": frames", L.n);
    c.metric(name + ": mean off (deg)", off, "deg");
    c.metric(name + ": jitter rms (deg/frame)", rms, "deg");
    c.metric(name + ": jitter max (deg/frame)", L.maxD, "deg");
    c.check(name + ": sampled", L.nd > 30);
    c.lt(name + ": jitter rms (deg)", rms, 0.15);
    c.lt(name + ": jitter max (deg)", L.maxD, 0.5);
}

// One phase of `seconds`; the first half second settles.
bool Phase(ScenarioCtx& c, const char* name, bool uneven, double seconds) {
    if (c.t > 0.5) Sample(c); else Reset();
    if (c.t < seconds) { gFixedFrameTime = uneven ? kUneven[L.k++ % 6] : kSteady; return false; }
    Report(c, name);
    gFixedFrameTime = kSteady;
    return true;
}
} // namespace

SCENARIO("combat/lockon-jitter") {
    s.tags = { "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 90.0;
    s.args = { "--day" };

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false; player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("a dummy 3 m ahead", 5.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        const Vector3 eye = c.body->toLocal(c.world.camera.position), up = Vector3Normalize(eye);
        const Vector3 f = c.body->dirToLocal(player.forward);
        const Vector3 flat = Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
        const Vector3 p = Vector3Normalize(Vector3Add(eye, Vector3Scale(flat, 3.0f)));
        L.at = Vector3Scale(p, c.field->radius + c.field->elevation(p));
        L.face = Vector3Normalize(Vector3CrossProduct(flat, up));
        const int before = Animals_Count();
        Animals_Spawn(c.world, *c.body, "hornhide", L.at, 1, false, 0.01f);
        if (!c.check("a hornhide for the dummy", Animals_Count() > before)) { c.fail("no dummy"); return true; }
        L.net = Animals_NetId(Animals_Count() - 1);
        Hold();
        player.forward = Vector3Normalize(Vector3Subtract(c.body->toWorld(L.at), c.world.camera.position));
        gScenarioInput = true;
        return true;
    });
    s.step("lock on", 5.0, [](ScenarioCtx& c) {
        Hold();
        if (c.t < 0.3) return false;
        if (c.t < 0.35) { gFakeHeld |= 1ull << (int)Act::LockOn; return false; }
        gFakeHeld = 0;
        if (c.t < 1.0) return false;
        c.check("locked on", Animals_LockOn() != 0);
        c.cue();
        return true;
    });
    s.step("strafe, steady 60 Hz", 8.0, [](ScenarioCtx& c) {
        Hold();
        gFakeHeld = 1ull << (int)Act::Right;
        if (!Phase(c, "strafe steady", false, 3.0)) return false;
        c.gt("strafe steady: player moved (m)", L.walked, 3.0); // still input would hold the view still too
        return true;
    });
    s.step("strafe, uneven frames", 8.0, [](ScenarioCtx& c) {
        Hold();
        gFakeHeld = 1ull << (int)Act::Right;
        if (!Phase(c, "strafe uneven", true, 3.0)) return false;
        c.gt("strafe uneven: player moved (m)", L.walked, 3.0); // still input would hold the view still too
        return true;
    });
    s.step("stand", 5.0, [](ScenarioCtx& c) {
        Hold();
        gFakeHeld = 0;
        if (c.t < 1.0) return false;
        // It flees a point to the view's left, so it runs across the view.
        const Vector3 eye = c.body->toLocal(c.world.camera.position), up = Vector3Normalize(eye);
        const Vector3 right = Vector3Normalize(Vector3CrossProduct(c.body->dirToLocal(player.forward), up));
        L.fleeFrom = Vector3Subtract(L.at, Vector3Scale(right, 2.0f));
        L.runStart = L.at;
        Animals_TestFlee(Dummy(), L.fleeFrom, 3.0f);
        return true;
    });
    s.step("target runs, uneven frames", 8.0, [](ScenarioCtx& c) {
        if (!Phase(c, "target runs", true, 2.0)) return false;
        Vector3 now{};
        c.check("still locked on", Animals_LockOn() != 0);
        const double moved = Animals_TestDrawnCentre(c.world, Dummy(), now) ? Vector3Distance(c.body->toLocal(now), L.runStart) : 0.0;
        c.gt("target runs: moved (m)", moved, 3.0); // a target that never fled would hold the view still too
        gFakeHeld = 0; gScenarioInput = false;
        return true;
    });
}
