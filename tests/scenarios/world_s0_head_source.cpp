// world/s0-head-source (#6008): seed 7, the wheel probe's normal river. A stream rises inside the S0 window there, at
// (-41, -48) m east, north of the wheel, with 0.70 m^3/s: the window has a source of that discharge at its head. The
// scenario sets that seed itself.
#include "scenario.h"
#include "buildtool.h"
#include "rivers.h"
#include "s0sites.h"
#include "s0source.h"
#include "s0world.h"
#include "terraintool.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <cstdio>

SCENARIO("world/s0-head-source") {
    // #4787: seed 7 is the point of this run; it cold-bakes on purpose (tag bakes exempts it from the #2434 unexpected-cold-bake check).
    s.tags = { "world", "water", "slow", "bakes" };
    s.world = ScenarioWorld::Planet;
    s.seed = 7;
    s.timeout = 890.0;
    s.args = { "--day" };
    s.record = false;
    s.step("the window's sources", 850.0, [](ScenarioCtx& c) {
        static const Vector3 dir = Vector3Normalize({ -0.666357f, -0.476451f, 0.573552f });
        if (c.T < 1.0 || !WorldIdle()) return false;
        const PlanetField& f = *c.field;
        const float level = f.waterElevation(dir);
        if (!c.check("a river at the spot (seed 7)", level != PlanetField::kNoWater)) return true;
        const Vector3 at = Vector3Scale(dir, f.radius + level);
        terrainTool.creative = true;
        s0world::SetWorldSetting(true);
        // the wheel probe's view (world/wheel-real-river), so that the window is the same
        const Vector3 cross = Vector3Normalize(Vector3CrossProduct(dir, Vector3Normalize(f.rivers()->nearest(dir, 250.0f).down)));
        c.camera(Vector3Add(at, Vector3Add(Vector3Scale(dir, 6.0f), Vector3Scale(cross, 8.0f))), at, dir);
        c.waitingForWall("S0's window here");
        const s0world::World* w = s0world::Active();
        s0world::Cover cov;
        if (!w || !w->Covering(*c.body, cov) || !w->site()) return false;
        const s0world::View view = w->view();
        const Vector3 head = Vector3Add(at, Vector3Add(Vector3Scale(view.anchor.east, -41.0f), Vector3Scale(view.anchor.north, -48.0f)));
        const float hx = (float)(view.regionNx / 2) + Vector3DotProduct(head, view.anchor.east);
        const float hy = (float)(view.regionNy / 2) + Vector3DotProduct(head, view.anchor.north);
        for (const Vector3& d : f.rivers()->headDirs()) { // the streams' starts round the spot, east and north of it
            const Vector3 rel = Vector3Subtract(Vector3Scale(d, f.radius), Vector3Scale(dir, f.radius));
            if (Vector3Length(rel) < 250.0f)
                printf("HEAD a stream starts at %.0f, %.0f m\n", Vector3DotProduct(rel, view.anchor.east), Vector3DotProduct(rel, view.anchor.north));
        }
        double near = 0.0, total = 0.0;
        for (const s0sites::Site::SourceAt& q : w->site()->sources()) {
            const float d = hypotf((float)q.i + 0.5f - hx, (float)q.j + 0.5f - hy);
            total += q.rate * 1e-9;
            if (d < 10.0f) near += q.rate * 1e-9;
            if (q.rate >= 20000000) // the gains' columns have a few litres each
                printf("HEAD source %+.0f, %+.0f m from the head: %.3f m3/s\n", (float)q.i + 0.5f - hx, (float)q.j + 0.5f - hy, q.rate * 1e-9);
        }
        printf("HEAD window %d, %d: total %.3f m3/s, within 10 m of the head %.3f m3/s\n", view.originX, view.originY, total, near);
        fflush(stdout);
        c.check("the head has a source of about 0.70 m3/s", near > 0.6 && near < 0.8);
        c.check("the window's inflow stays 2.272 m3/s", fabs(total - 2.272) < 0.01);
        return true;
    });
}
