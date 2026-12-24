// TEMPORARY: the spot's drop records and sheets. Removed again.
#include "scenario.h"
#include "fallstrands.h"
#include "s0spot.h"
#include "s0surface.h"
#include "voxel.h"
#include "rivers.h"
#include "worldtypes.h"
#include "world.h"
#include <raymath.h>
#include <cstdio>

SCENARIO("world/s0-zz-probe") {
    s.tags = { "probe" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0_SPOT", "1" }, { "RAYLIBGAME_FALLS_DRAW", "1" } };
    s.timeout = 800.0;
    s.record = false;
    s.needsRender = true;
    s.step("dump", 700.0, [](ScenarioCtx& c) {
        const s0spot::Spot* spot = s0spot::Active();
        if (!spot) return false;
        static RiverNetwork::Fall fall{};
        const Vector3 mid = spot->inputs().up;
        float best = -2.0f;
        for (const RiverNetwork::Fall& f : c.field->rivers()->waterfalls())
            if (const float d = Vector3DotProduct(f.lip, mid); d > best) { best = d; fall = f; }
        const Vector3 up = fall.lip, lip = Vector3Scale(up, c.field->radius + fall.top);
        const Vector3 down = Vector3Normalize(Vector3Subtract(fall.down, Vector3Scale(up, Vector3DotProduct(fall.down, up))));
        c.camera(Vector3Add(lip, Vector3Add(Vector3Scale(down, 30.0f), Vector3Scale(up, 8.0f))), lip, up);
        const s0surface::Source src = s0surface::SpotSource();
        static int shown = 0;
        if (!src.snap || c.t < 60.0 * (shown + 1)) return false;
        const s0snap::Snapshot& s = *src.snap;
        printf("PROBE t %.0f tick %lld drops %zu\n", (double)c.t, (long long)s.tick, s.drop.size());
        for (const s0snap::Drop& d : s.drop) {
            const s0snap::Column &a = s.at(d.i, d.j), &b = s.at(d.li, d.lj);
            printf("PROBE drop (%d,%d) face %d q %.3f lip bed %.2f depth %.3f surf %.2f landM %.2f land(%d,%d) bed %.2f depth %.3f\n",
                   d.i, d.j, (int)d.face, d.q, d.lipBedM, d.lipDepthM, a.surfM, d.landM, d.li, d.lj, b.bedM, b.depthM);
        }
        fallstrands::Landed landed;
        const auto sheets = fallstrands::Build(s, src.groundUm ? *src.groundUm : std::vector<int64_t>{}, landed);
        for (const fallstrands::Sheet& sh : sheets) {
            printf("PROBE sheet face %d faces %d lips %zu top z %.2f foot %.2f %.2f %.2f drop %.2f columns", (int)sh.face, sh.faces,
                   sh.lips.size(), sh.v[(size_t)sh.faces + 1].z, sh.foot.x, sh.foot.y, sh.foot.z, sh.dropM);
            for (const auto& [i, j] : sh.lipColumn) printf(" (%d,%d)", i, j);
            printf("\n");
        }
        fflush(stdout);
        return ++shown >= 5;
    });
}
