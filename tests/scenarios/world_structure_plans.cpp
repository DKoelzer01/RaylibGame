// world/structure-plans (#3159 phase A): up to 8 pool-set plans (the planned_ruin and planned_camp sets, .sp texts under
// resources/structures/plans/) built forced 40 m apart round the start (seed 42, as world/structure-interiors). Every
// plan: parts placed, its interior clear of solid ground, no validator issues. At least half have a chest with loot.
#include "scenario.h"
#include "player.h"
#include "structures.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>

SCENARIO("world/structure-plans") {
    s.tags = { "world" };
    s.world = ScenarioWorld::Planet; // (the sandbox's plane is at sea level: no site is built there)
    s.args = { "--day" };
    s.timeout = 300.0;
    s.step("pool plans built round the start: parts, clear interiors, loot", 200.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        const Vector3 home = c.spawnDirLocal(); // (round the start: the player may not be placed yet on a slow machine, #1555)
        const Vector3 here = Vector3Scale(home, c.field->radius + c.field->elevation(home));
        const std::vector<StructurePlanResult> rs = Structures_TestPlans(c.world, *c.body, here, 8);
        c.gt("plans built (of 8 attempted)", (double)rs.size(), 5.0);
        int withLoot = 0;
        for (const StructurePlanResult& r : rs) {
            c.note(TextFormat("plan %s #%d parts %d ground %d chests %d issues %d", r.set.c_str(), r.plan, r.parts, r.groundInside, r.chestsFilled, (int)r.issues.size()));
            for (const std::string& q : r.issues) c.note("  issue " + q);
            c.check(TextFormat("%s #%d: parts placed", r.set.c_str(), r.plan), r.parts > 0, TextFormat("%d parts", r.parts));
            c.eq(TextFormat("%s #%d: interior cells that are solid ground", r.set.c_str(), r.plan), r.groundInside, 0);
            c.check(TextFormat("%s #%d: no validator issues", r.set.c_str(), r.plan), r.issues.empty(), TextFormat("%d issues", (int)r.issues.size()));
            if (r.chestsFilled >= 1) ++withLoot;
        }
        c.check("at least half the plans have a chest with loot", (int)rs.size() > 0 && withLoot * 2 >= (int)rs.size(), TextFormat("%d of %d", withLoot, (int)rs.size()));
        c.grab("structures");
        return true;
    });
}
