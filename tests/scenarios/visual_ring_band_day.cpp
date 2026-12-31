// visual/ring-band-day (#6614): the far band edge-on from dry ground, where by day it draws as a hard grey line.
// A scenario sets eye, target and sun every frame, so the belt's point on the eye's own meridian lands in the middle
// of the picture (fovy 45) at noon, dusk and night, plus from space and inside the belt. A picture is taken only
// when RAYLIBGAME_RING_BAND_SHOT names a file (run with --no-hud for clean pictures). Each view checks the
// projection of its target lands within 5 px of the middle and checks the BandAirVeil for the view:
// ground-noon over 0.9, ground-night 0, space 0.
#include "scenario.h"
#include "player.h"
#include "ring.h"
#include "weather.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>
#include <cstdlib>

namespace {
struct View { const char* name; double sunElevDeg; int kind; }; // kind: 0 ground, 1 space, 2 inside the belt
const View kViews[] = {
    { "ground-noon", 50.0, 0 }, { "ground-dusk", 2.0, 0 }, { "ground-night", -30.0, 0 },
    { "space-noon", 50.0, 1 }, { "inside-noon", 50.0, 2 },
};
struct St {
    bool set = false;
    RingSystem* ring = nullptr;
    Planetoid* parent = nullptr;
    DVec3 C{}, up{}, flat{}, ground{};
    int view = 0;
    double t0 = 0.0;
    bool checked = false;
} S;

DVec3 Norm(DVec3 v) { return v * (1.0 / v.length()); }

// Pixels of a render-space point, from the camera's view and a 45-degree fovy (worldHandler sets fovy 45).
void Project(ScenarioCtx& c, Vector3 p, float& px, float& py) {
    const Matrix view = MatrixLookAt(c.world.camera.position, c.world.camera.target, c.world.camera.up);
    const Matrix proj = MatrixPerspective(45.0f * DEG2RAD, (float)GetScreenWidth() / std::max(1, GetScreenHeight()), 1.0f, 1.0e9f);
    const Matrix vp = MatrixMultiply(view, proj); // raylib's MatrixMultiply(a, b) is b * a
    const Vector4 clip{ vp.m0 * p.x + vp.m4 * p.y + vp.m8 * p.z + vp.m12,
                        vp.m1 * p.x + vp.m5 * p.y + vp.m9 * p.z + vp.m13,
                        vp.m2 * p.x + vp.m6 * p.y + vp.m10 * p.z + vp.m14,
                        vp.m3 * p.x + vp.m7 * p.y + vp.m11 * p.z + vp.m15 };
    px = (clip.x / clip.w * 0.5f + 0.5f) * (float)GetScreenWidth();
    py = (1.0f - (clip.y / clip.w * 0.5f + 0.5f)) * (float)GetScreenHeight();
}

void Aim(ScenarioCtx& c, DVec3 eye, DVec3 target, DVec3 up) {
    gScenarioCamera = true;
    c.world.setCameraWorld(eye, target);
    c.world.camera.up = up.toFloat();
    player.flyMode = true;
    player.position = c.world.renderOrigin + c.world.camera.position;
}
} // namespace

SCENARIO("visual/ring-band-day") {
    s.tags = { "visual", "ring" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 180.0;
    s.step("an idle world", 120.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("dry ground at 35 degrees", 30.0, [](ScenarioCtx& c) {
        if (S.set) return true;
        if (Rings().empty() || !c.body || !c.field) { c.fail("no ring, body or field"); return true; }
        S.ring = Rings()[0].get();
        S.parent = const_cast<Planetoid*>(S.ring->parentBody());
        if (!S.parent) { c.fail("ring has no parent"); return true; }
        S.C = S.parent->worldPos;
        const DVec3 axis{ 0, 1, 0 }; // the ring's plane is the xz plane through C (drawBand)
        for (int az = 0; az < 24; ++az) {
            const double a = az * 15.0 * 3.14159265 / 180.0;
            const DVec3 up{ std::cos(35.0 * 3.14159265 / 180.0) * std::cos(a), std::sin(35.0 * 3.14159265 / 180.0), std::cos(35.0 * 3.14159265 / 180.0) * std::sin(a) };
            const float e = c.field->elevation(S.parent->toLocalD(up).toFloat());
            if (e <= 0.0f) continue; // dry ground, above the sea
            S.up = Norm(up);
            S.flat = Norm(S.up - axis * (S.up.y * axis.y)); // up without its part along the axis
            S.ground = S.C + S.up * (S.parent->radius + e);
            S.set = true;
            break;
        }
        if (!S.set) c.fail("no dry ground at 35 degrees in 24 azimuths");
        return true;
    });
    s.step("the views", 60.0, [](ScenarioCtx& c) {
        if (!S.set) return true;
        const View& v = kViews[S.view];
        const double R = (S.ring->innerRadius + S.ring->outerRadius) * 0.5;
        const DVec3 target = S.C + S.flat * R;
        DVec3 eye;
        if (v.kind == 0) eye = S.ground + S.up * 2.0;
        else if (v.kind == 1) eye = S.C + S.up * (S.parent->radius + 3.0 * c.world.atmosphere.height);
        else eye = S.C + S.flat * R + DVec3{ 0, 1, 0 } * 200.0;
        DVec3 lookTarget = target;
        if (v.kind == 2) lookTarget = eye + Norm(DVec3{ -S.flat.z, 0, S.flat.x }) * 1000.0; // along the ring
        // Sun turned to the side of the belt, at the view's elevation over the eye's horizon.
        const DVec3 side = Norm(DVec3{ -S.flat.z, 0, S.flat.x });
        const double el = v.sunElevDeg * 3.14159265 / 180.0;
        c.world.sunDirection = Norm(side * std::cos(el) + S.up * std::sin(el)).toFloat();
        Weather_Force((int)WeatherKind::Clear);
        Aim(c, eye, lookTarget, S.up);
        if (!S.checked) {
            S.checked = true;
            float px = 0, py = 0;
            Project(c, (lookTarget - c.world.renderOrigin).toFloat(), px, py);
            c.check(std::string(v.name) + ": target in the middle", std::fabs(px - GetScreenWidth() / 2.0f) <= 5.0f && std::fabs(py - GetScreenHeight() / 2.0f) <= 5.0f,
                    TextFormat("projected %.0f %.0f on %d x %d; cam pos %.1f %.1f %.1f tgt %.1f %.1f %.1f up %.2f %.2f %.2f", px, py, GetScreenWidth(), GetScreenHeight(),
                               c.world.camera.position.x, c.world.camera.position.y, c.world.camera.position.z,
                               c.world.camera.target.x, c.world.camera.target.y, c.world.camera.target.z,
                               c.world.camera.up.x, c.world.camera.up.y, c.world.camera.up.z));
            const DVec3 rel = eye - S.C;
            const Vector3 sd = c.world.sunDirection;
            const float sunUp = (float)((rel.x * sd.x + rel.y * sd.y + rel.z * sd.z) / rel.length());
            const float veil = BandAirVeil(rel.length() - S.parent->radius, c.world.atmosphere.height, sunUp);
            c.note(TextFormat("%s: airVeil %.3f (sunUp %.3f)", v.name, veil, sunUp));
            if (std::string(v.name) == "ground-noon")
                c.check("ground-noon airVeil over 0.9", veil > 0.9f, TextFormat("airVeil %.3f", veil));
            if (std::string(v.name) == "ground-night")
                c.check("ground-night airVeil 0", veil == 0.0f, TextFormat("airVeil %.3f", veil));
            if (std::string(v.name) == "space-noon")
                c.check("space airVeil 0", veil == 0.0f, TextFormat("airVeil %.3f", veil));
            S.t0 = c.T;
        }
        if (c.T - S.t0 < 2.0) return false;
        if (const char* shot = getenv("RAYLIBGAME_RING_BAND_SHOT")) TakeScreenshot(TextFormat("%s-%s.png", shot, v.name));
        S.checked = false;
        return ++S.view >= 5;
    });
}
