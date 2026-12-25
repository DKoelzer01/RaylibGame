// world/s0-newworld-window (#5854), diagnostic branch only: how long a new world takes to get its first S0 water window,
// at GPU job 2079's site (60 m upstream of the fall of census link 331417, seed 42). At world ready S0 is switched on and
// the player put on the river bank, which raises a second loading screen; printed (stdout, "S0NEW"): the wall time from the
// end of the last loading screen until the window is in, beside the window's build time (the screen is not in the first;
// the build's settle ticks are on the game's own "s0: window ... live after" line). A measurement; "local".
#include "scenario.h"
#include "player.h"
#include "rivers.h"
#include "s0sites.h"
#include "s0source.h"
#include "s0terrain.h"
#include "s0spot.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cstdio>
#include <string>

SCENARIO("world/s0-newworld-window") {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.timeout = 900.0;
    s.record = false;
    s.needsRender = true;
    struct State { double ready = -1.0, screen = -1.0, in = -1.0; Vector3 feet{}, at{}; float level = 0; };
    auto st = std::make_shared<State>();
    // wall-clock: the measurement. Every frame of a loading screen; steps don't run then, so the last one ends it
    s.loading = [st] { st->screen = GetTime(); };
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
            st->feet = Vector3Scale(d, R + c.field->elevation(d) + 0.5f);
            st->at = at;
            st->level = h.level;
            s0world::SetWorldSetting(true);
            // as job 2079's walk places its player (world_s0_cost.cpp): placeAt once, then held there every frame
            player.placeAt(c.world, *c.body, c.body->toWorld(st->feet));
            gScenarioCamera = true;
            st->ready = GetTime(); // wall-clock: the measurement
            std::printf("S0NEW world ready at %.2f s after start, river half width %.1f m\n", st->ready, h.halfWidth);
        }
        player.flyMode = true;
        player.position = c.body->toWorldD(DVec3(st->feet));
        player.velocity = c.body->surfaceVelocity(c.body->toWorld(st->feet));
        const Vector3 up = Vector3Normalize(st->feet);
        c.world.camera.position = c.body->toWorld(Vector3Add(st->feet, Vector3Scale(up, 4.0f)));
        c.world.camera.target = c.body->toWorld(Vector3Scale(st->at, Vector3Length(st->feet)));
        c.world.camera.up = c.body->dirToWorld(up);
        c.waitingForWall("the first S0 window");
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now) return false;
        if (st->in < 0.0) {
            st->in = GetTime(); // wall-clock: the measurement
            // the teleport's screen ends after `ready`; without one, the window is timed from `ready`
            const double from = std::max(st->ready, st->screen);
            s0world::Wait(); // site() is null while a step is in flight
            const s0sites::Site* site = w->site();
            const double build = site ? site->lastBuildMs() * 1e-3 : -1.0;
            std::printf("S0NEW window in %.2f s after the last loading screen, built in %.2f s (screen closed %.2f s after world ready, window in at %.2f s after start)\n",
                        st->in - from, build, from - st->ready, st->in);
            c.metric("first window after the loading screen", (float)(st->in - from), "s");
            c.metric("window build", (float)build, "s");
        }
        // the river at the site has S0 water: without it the window was built somewhere else, and the time says nothing
        const float R = c.field->radius;
        bool wet = false;
        for (const float h : { c.field->elevation(st->at) + 0.1f, st->level - 0.2f }) {
            s0spot::Sample smp;
            wet = wet || (s0world::Query(*c.body, Vector3Scale(st->at, R + h), smp) && smp.underwater);
        }
        std::printf("S0NEW water at the site %d\n", (int)wet);
        c.check("water at the site", wet, std::to_string((int)wet));
        gScenarioCamera = false;
        return true;
    });
}
