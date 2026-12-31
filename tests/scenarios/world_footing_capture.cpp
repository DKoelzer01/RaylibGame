// scratch (#3979 capture), not for merge.
#include "scenario.h"
#include "foliage.h"
#include "trees.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cstdio>

float Structures_TestFootingSite(Scene& world, Planetoid& body, Vector3 nearLocal, const char* culture, const char* building, const char* size, int slot, Vector3& eye, Vector3& target);

static Vector3 gEye[2], gTarget[2];
static int gAt = 0;
static double gT = -1.0;

SCENARIO("world/footing-capture") {
    s.tags = { "gallery" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 900.0;
    s.step("build on two slopes", 200.0, [](ScenarioCtx& c) {
        if (c.T < 1.0 || !WorldIdle()) return false;
        const Vector3 home = c.spawnDirLocal();
        const Vector3 here = Vector3Scale(home, c.field->radius + c.field->elevation(home));
        const float a = Structures_TestFootingSite(c.world, *c.body, here, "medieval", "cottage", "medium", 0, gEye[0], gTarget[0]);
        const float b = Structures_TestFootingSite(c.world, *c.body, here, "medieval", "hall", "medium", 1, gEye[1], gTarget[1]);
        c.note(TextFormat("dips %.2f %.2f", a, b));
        if (c.body->trees) for (int i = 0; i < 2; ++i) c.body->trees->addClearing(gTarget[i], 28.0f);
        return true;
    });
    s.step("a frame at each", 500.0, [](ScenarioCtx& c) {
        if (gAt >= 2) return true;
        foliageEnabled = false;
        if (gT < 0.0) { c.camera(gEye[gAt], gTarget[gAt], Vector3Normalize(gTarget[gAt])); gT = c.wall; return false; }
        // fixed wall wait: the world may never report idle here (fluids)
        if (c.wall - gT < 90.0) { c.waitingForWall("meshes at the camera"); return false; }
        c.grab(TextFormat("footing-%d", gAt));
        if (++gAt == 2) c.check("two frames", true);
        gT = -1.0;
        return false;
    });
}
