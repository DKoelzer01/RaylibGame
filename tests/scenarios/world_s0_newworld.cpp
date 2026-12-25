// world/s0-newworld-window (#5854), diagnostic branch only: how long a new world takes to get its first S0 water window,
// at GPU job 2079's site (60 m upstream of the fall of census link 331417, seed 42). At world ready S0 is switched on and
// the player put on the river bank; printed (stdout, "S0NEW"): the wall time until the window is in, its build time and
// settle ticks. A measurement; "local".
#include "scenario.h"
#include "player.h"
#include "rivers.h"
#include "s0source.h"
#include "s0terrain.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cstdio>
#include <string>

SCENARIO("world/s0-newworld-window") {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.timeout = 900.0;
    s.record = false;
    s.needsRender = true;
    struct State { double ready = -1.0, in = -1.0; };
    auto st = std::make_shared<State>();
    s.step("the first window", 600.0, [st](ScenarioCtx& c) {
        if (st->ready < 0.0) {
            const RiverNetwork* net = c.field->rivers();
            const float R = c.field->radius;
            Vector3 at = s0terrain::DirAt(0.0f, 0.0f, R);
            for (int m = 0; m < 60; ++m) {
                const RiverNetwork::Hit h = net->nearest(at, 60.0f);
                if (h.found) at = Vector3Normalize(Vector3Add(at, Vector3Scale(h.down, -1.0f / R)));
            }
            const RiverNetwork::Hit h = net->nearest(at, 60.0f);
            if (!c.check("a river at the site", h.found)) return true;
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(at, h.down));
            const Vector3 d = Vector3Normalize(Vector3Add(at, Vector3Scale(side, (h.halfWidth + 3.0f) / R)));
            const Vector3 feet = Vector3Scale(d, R + c.field->elevation(d) + 0.5f);
            s0world::SetWorldSetting(true);
            player.flyMode = true;
            player.position = c.body->toWorldD(DVec3(feet));
            player.velocity = c.body->surfaceVelocity(c.body->toWorld(feet));
            st->ready = GetTime(); // wall-clock: the measurement
            std::printf("S0NEW world ready at %.2f s after start, river half width %.1f m\n", st->ready, h.halfWidth);
        }
        c.waitingForWall("the first S0 window");
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now) return false;
        if (st->in < 0.0) {
            st->in = GetTime(); // wall-clock: the measurement
            std::printf("S0NEW window in %.2f s after world ready (%.2f s after start)\n", st->in - st->ready, st->in);
            c.metric("first window after world ready", (float)(st->in - st->ready), "s");
        }
        const s0sites::Site* site = w->site(); // null while a step is in flight
        if (!site) return false;
        std::printf("S0NEW window build %.0f ms, settle ticks %d\n", site->lastBuildMs(), site->lastSettleTicks());
        c.metric("first window build", (float)(site->lastBuildMs() / 1000.0), "s");
        return true;
    });
}
