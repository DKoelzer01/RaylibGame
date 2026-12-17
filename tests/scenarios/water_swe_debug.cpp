// water/swe-debug-2d (#4339 slice 1): the S0 prototype (swe.h) run as a dam break and read back through the rendered
// debug view's read-only adapter (swedbg.h). The scenario owns the grid and steps it; swedbg only rebuilds its quads
// (RAYLIBGAME_SWE_DEBUG=1). Reported: wet columns, the front's column, mass error, and the adapter's quad count against
// the grid's own wet columns.
#include "scenario.h"
#include "player.h"
#include "world.h"
#include "swe.h"
#include "swedbg.h"
#include <raymath.h>
#include <cmath>
#include <cstdio>

namespace {
struct State { Vector3 feet{}, up{ 0, 1, 0 }, out{ 0, 0, 1 }, side{ 1, 0, 0 }; Matrix place{}; } S;
swe::Grid* gGrid = nullptr;
}

SCENARIO("water/swe-debug-2d") {
    s.tags = { "water", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day", "--no-hud", "--record-on-cue", "--record-every", "3", "--frames", "400" };
    s.timeout = 120.0;
    s.needsRender = true;
    s.env = { { "RAYLIBGAME_SWE_DEBUG", "1" } };
    s.step("place the S0 grid", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        S.feet = c.body->toLocalD(player.position).toFloat();
        S.up = Vector3Normalize(S.feet);
        S.out = Vector3Normalize(Vector3CrossProduct(S.up, fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        S.side = Vector3CrossProduct(S.up, S.out);
        if (!gGrid) {
            swe::Config cfg; cfg.nx = 64; cfg.ny = 64; cfg.cellMm = 1000; gGrid = new swe::Grid(cfg);
            for (int i = 0; i < 16; ++i) for (int j = 0; j < 64; ++j) gGrid->setDepthUm(i, j, 2000000); // 2 m dam in columns 0..15, walls on all sides
        }
        swedbg::Load(gGrid);
        swedbg::Place(Vector3Add(S.feet, Vector3Scale(S.up, 3.0f)), S.up, &S.place); // grid plane 3 m over the ground at the player's feet
        c.cue();
        return true;
    });
    s.step("run the dam break 10 s", 90.0, [](ScenarioCtx& c) {
        const Vector3 center = Vector3Transform(Vector3{ 32, 32, 0 }, S.place);
        c.camera(Vector3Add(Vector3Add(center, Vector3Scale(S.up, 30.0f)), Vector3Scale(S.out, -25.0f)), center, S.up);
        c.waitingFor("10 s of S0 sim");
        gGrid->step(50000); swedbg::Step(50000);
        return gGrid->timeUs() >= 10000000;
    });
    s.step("report", 10.0, [](ScenarioCtx& c) {
        int wet = 0, front = 0;
        for (int i = 0; i < gGrid->nx(); ++i) for (int j = 0; j < gGrid->ny(); ++j)
            if (gGrid->depthUm(i, j) > 0) { ++wet; if (i > front) front = i; }
        c.note(TextFormat("S0 dam break 10 s: %d wet columns, front at column %d, t = %lld ms", wet, front, (long long)gGrid->timeUs()));
        c.check("RAYLIBGAME_SWE_DEBUG is on", swedbg::Active());
        c.eq("the adapter's quads equal the grid's wet columns", (double)swedbg::WetCount(), (double)wet);
        c.gt("wet columns after 10 s", (double)wet, 500.0);
        c.gt("the dam front's column (started at 15)", (double)front, 20.0);
        c.eq("mass error (um)", (double)gGrid->massErrorUm(), 0.0);
        return true;
    });
}
