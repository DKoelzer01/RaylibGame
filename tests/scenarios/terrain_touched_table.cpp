 // terrain/touched-table (#6170 step 1a): measurement only. Per edit kind, how many existing nodes
// AfterTerrainEdits requests a rebuild of (World_LastEditTouchedNodes). No assertion on a value: the
// table is the metrics; only that every kind touches at least one node and the world had nodes.
#include "explosives.h"
#include "scenario.h"
#include "world.h"
#include <raymath.h>
#include <string>
#include <vector>

SCENARIO("terrain/touched-table") {
    s.tags = { "world", "local" }; // local: measurement run by hand, not a CI tier
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.step("measure touched nodes per edit kind", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Planetoid& p = *c.body;
        if (!c.check("the world has existing nodes", !p.nodes.empty())) return true;
        c.metric("world seed (body->seed)", (double)p.seed, "");
        const Vector3 d = Vector3Normalize(c.spawnDirLocal());
        const Vector3 ground = Vector3Scale(d, c.field->radius + c.field->elevation(d));
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(d, { 0, 1, 0 }));
        auto at = [&](float s, float up = 0.0f) { return Vector3Add(Vector3Add(ground, Vector3Scale(side, s)), Vector3Scale(d, up)); };
        auto dig = [&](const Vector3& ctr, float r) { TerrainEdit e{}; e.center = ctr; e.radius = r; e.carve = true; return e; };
        auto fill = [&](const Vector3& ctr, float r) { TerrainEdit e{}; e.center = ctr; e.radius = r; e.fill = true; return e; };
        auto measure = [&](const char* name, const std::vector<TerrainEdit>& edits) {
            ApplyTerrainEdits(p, edits.data(), edits.size(), EditCause::Player);
            const double n = (double)World_LastEditTouchedNodes();
            c.metric(std::string(name) + ": touched nodes", n, "nodes");
            c.metric(std::string(name) + ": nodes alive", (double)p.nodes.size(), "nodes");
            c.check(std::string(name) + " touches at least one node", n >= 1.0);
        };
        // One dig stroke, then a short run of five dig strokes in one batch.
        measure("dig stroke (r=1.5)", { dig(at(0.0f), 1.5f) });
        std::vector<TerrainEdit> run;
        for (int i = 0; i < 5; ++i) run.push_back(dig(at(6.0f + 1.0f * i), 1.5f));
        measure("dig run x5 (r=1.5, one batch)", run);
        // A block placed (fill), then the same spot removed (carve).
        measure("block placed (fill r=1.5)", { fill(at(14.0f), 1.5f) });
        measure("block removed (carve r=1.5)", { dig(at(14.0f), 1.5f) });
        // An explosion: the crater edit, radius 3.5.
        { TerrainEdit crater = Explosives_CraterEdit(at(22.0f), 3.5f);
          ApplyTerrainEdit(p, crater, EditCause::Crater);
          const double n = (double)World_LastEditTouchedNodes();
          c.metric("explosion (crater r=3.5): touched nodes", n, "nodes");
          c.metric("explosion (crater r=3.5): nodes alive", (double)p.nodes.size(), "nodes");
          c.check("explosion touches at least one node", n >= 1.0); }
        // A big gap cut in a placed wall (probe's case): a tall wall of 81 fills r=2.5 on a 9x9 grid,
        // then 81 carves r=3 on the same centres cut the gap through it.
        std::vector<TerrainEdit> wall;
        for (float s = -12.0f; s <= 12.0f; s += 3.0f)
            for (float up = 1.5f; up <= 25.5f; up += 3.0f) wall.push_back(fill(at(s, up), 2.5f));
        measure("placed wall (fill x81, r=2.5)", wall);
        std::vector<TerrainEdit> gap;
        for (float s = -12.0f; s <= 12.0f; s += 3.0f)
            for (float up = 1.5f; up <= 25.5f; up += 3.0f) gap.push_back(dig(at(s, up), 3.0f));
        measure("big gap in placed wall (carve x81, r=3)", gap);
        return true;
    });
}
