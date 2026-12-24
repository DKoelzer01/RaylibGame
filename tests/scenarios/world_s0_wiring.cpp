// world/s0-wiring (#5655 step 3): with RAYLIBGAME_WATER_S0_SPOT=1 the game loop builds the S0 spot, steps it, and the game's
// own queries (IsUnderwater: swimming, breath; RiverCurrent) answer from it, one water level. Field queries and the sim
// only: the player is not moved there and no chunks are needed.
#include "scenario.h"
#include "s0spot.h"
#include "s0terrain.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cstdio>
#include <string>

SCENARIO("world/s0-wiring") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0_SPOT", "1" } };
    s.timeout = 600.0;
    s.record = false;
    s.step("5 s of S0", 200.0, [](ScenarioCtx& c) {
        const s0spot::Spot* spot = s0spot::Active();
        return spot && spot->snapshot().tick >= 200;
    });
    s.step("the game's water", 60.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        s0terrain::Spot sp;
        std::string why;
        if (!c.check("the spot builds", s0terrain::Build(f, c.body->edits.get(), sp, &why), why)) return true;
        const s0spot::Spot& spot = *s0spot::Active();
        const s0snap::Snapshot& snap = spot.snapshot();
        auto render = [&](Vector3 local) { return c.body->toWorld(local); };
        auto raised = [](Vector3 p, float m) { return Vector3Add(p, Vector3Scale(Vector3Normalize(p), m)); };
        c.check("under the lake's surface is underwater", IsUnderwater(c.world, render(raised(sp.lakeCentre, -1.0f))));
        c.check("over it is not", !IsUnderwater(c.world, render(raised(sp.lakeCentre, 1.0f))));
        c.check("on the shore is not", !IsUnderwater(c.world, render(raised(sp.bank, 0.9f))));

        int off = 0; // columns whose bed is not the terrain's true height
        for (int j = 0; j < snap.ny; ++j)
            for (int i = 0; i < snap.nx; ++i)
                off += spot.water().bedUm(i, j) != sp.bedUm[(size_t)j * snap.nx + i];
        c.check("every bed is the terrain's", off == 0, std::to_string(off));

        // the fastest water at least 0.1 m deep: the game's current there is the snapshot's
        int bi = -1, bj = -1;
        float best = 0.0f;
        for (int j = 0; j < snap.ny; ++j)
            for (int i = 0; i < snap.nx; ++i) {
                const s0snap::Column& col = snap.at(i, j);
                const float v = col.velX * col.velX + col.velY * col.velY;
                if (col.depthM >= 0.1f && v > best) { best = v; bi = i; bj = j; }
            }
        if (!c.check("the water moves somewhere", bi >= 0)) return true;
        const s0snap::Column& col = snap.at(bi, bj);
        const Vector3 p = Vector3Scale(sp.columnDir(bi, bj, f.radius), f.radius + sp.floorM + col.surfM - 0.5f * col.depthM);
        c.check("underwater there", IsUnderwater(c.world, render(p)));
        c.near("current speed (m/s)", Vector3Length(RiverCurrent(c.body, render(p))), sqrtf(best), 0.01);
        c.metric("lake surface above the floor (m)", snap.at(62, 64).surfM, "m");

        // a pump at the lake's middle and a bucket emptied back: exact, and the old water's outside the box
        const Vector3 intake = raised(sp.lakeCentre, 0.5f);
        const int64_t had = spot.water().totalUm();
        const int64_t got = s0spot::Take(*c.body, intake, 2.5f, 3 * s0spot::kUmPerM3);
        c.check("the pump takes 3 m^3", got == 3 * s0spot::kUmPerM3, std::to_string(got));
        c.check("they are gone from the lake", spot.water().totalUm() == had - got);
        const int64_t put = s0spot::Pour(*c.body, intake, got);
        c.check("they go back", put == got && spot.water().totalUm() == had, std::to_string(put));
        const Vector3 away = Vector3Negate(sp.lakeCentre);
        c.check("elsewhere the old water decides", s0spot::Take(*c.body, away, 2.5f, 1) == s0spot::kNotS0 &&
                                                       s0spot::Pour(*c.body, away, 1) == s0spot::kNotS0);
        c.check("exact mass", spot.water().massErrorUm() == 0, std::to_string(spot.water().massErrorUm()));
        return true;
    });
}
