// world/far-smoke (#4844, capture only): three smoke columns 400, 900 and 1400 m from a camera in clear air, left to
// right, for an on/off capture of distance fog on lit particles. The pictures are for a person.
#include "scenario.h"
#include "particles.h"
#include "scene.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
struct State { Vector3 eye, target, up, at[3]; double next; } S;
}

SCENARIO("world/far-smoke") {
    s.tags = { "world" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 600.0;

    s.step("settle", 120.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("place", 10.0, [](ScenarioCtx& c) {
        const double R = c.field->radius;
        const Vector3 home = c.spawnDirLocal();
        const Vector3 e1 = Vector3Normalize(Vector3CrossProduct(home, fabsf(home.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const Vector3 e2 = Vector3CrossProduct(home, e1);
        const float dist[3] = { 400.0f, 900.0f, 1400.0f }, angle[3] = { -0.3f, 0.0f, 0.3f };
        Vector3 dir[3];
        float top = c.field->elevation(home, 0.0f);
        for (int i = 0; i < 3; ++i) { // one height over all the ground between the eye and the columns
            const Vector3 along = Vector3Add(Vector3Scale(e1, cosf(angle[i])), Vector3Scale(e2, sinf(angle[i])));
            for (float d = 0.0f; d <= dist[i]; d += 20.0f) {
                dir[i] = Vector3Normalize(Vector3Add(home, Vector3Scale(along, (float)(d / R))));
                top = std::max(top, c.field->elevation(dir[i], 0.0f));
            }
        }
        const float h = std::max(top, 0.0f) + 40.0f;
        for (int i = 0; i < 3; ++i) S.at[i] = Vector3Scale(dir[i], (float)R + h);
        S.eye = Vector3Scale(home, (float)R + h + 60.0f);
        S.target = S.at[1];
        S.up = home;
        S.next = 0.0;
        return true;
    });
    s.step("smoke", 120.0, [](ScenarioCtx& c) {
        c.camera(S.eye, S.target, S.up);
        if (c.T >= S.next) {
            S.next = c.T + 0.1;
            ParticleBurst b;
            b.kind = ParticleKind::Smoke; b.color = { 70, 66, 62, 255 };
            b.count = 2; b.size = 14.0f; b.life = 6.0f; b.speed = 8.0f; b.spread = 0.2f;
            for (const Vector3& p : S.at) Particles_Emit(*c.body, p, b);
        }
        c.waitingFor("the smoke columns and an idle world");
        if (c.t < 8.0 || !WorldIdle()) return false;
        c.cue();
        if (c.t < 28.0) return false;
        c.note(TextFormat("fog density %g", c.world.frameFogDensity));
        c.grab("columns");
        c.check("smoke columns in the air", Particles_DrawnCount() > 0);
        c.keepCapture("distance fog on far smoke (#4844): for a person to judge");
        return true;
    });
}
