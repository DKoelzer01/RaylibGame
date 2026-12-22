// world/structure-plans (#3159 phase A): up to 8 pool-set plans (the planned_ruin and planned_camp sets, .sp texts under
// resources/structures/plans/) built forced 40 m apart round the start (seed 42, as world/structure-interiors). Every
// plan: parts placed, its interior clear of solid ground, no validator issues. Once the factory has ticked on, at least
// half have a chest with loot.
#include "scenario.h"
#include "player.h"
#include "structures.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <vector>

static std::vector<StructurePlanResult> gPlans;
static double gPlansDoneT = 0.0; // (step 1's end: step 2 waits 2.0 s of sim past it for the factory thread)

SCENARIO("world/structure-plans") {
    s.tags = { "world" };
    s.world = ScenarioWorld::Planet; // (the sandbox's plane is at sea level: no site is built there)
    s.args = { "--day" };
    s.timeout = 300.0;
    s.step("pool plans built round the start: parts, clear interiors", 200.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        const Vector3 home = c.spawnDirLocal(); // (round the start: the player may not be placed yet on a slow machine, #1555)
        const Vector3 here = Vector3Scale(home, c.field->radius + c.field->elevation(home));
        gPlans = Structures_TestPlans(c.world, *c.body, here, 8);
        c.gt("plans built (of 8 attempted)", (double)gPlans.size(), 5.0);
        for (const StructurePlanResult& r : gPlans) {
            c.note(TextFormat("plan %s #%d parts %d ground %d chests %d issues %d", r.set.c_str(), r.plan, r.parts, r.groundInside, (int)r.chests.size(), (int)r.issues.size()));
            for (const std::string& q : r.issues) c.note("  issue " + q);
            c.check(TextFormat("%s #%d: parts placed", r.set.c_str(), r.plan), r.parts > 0, TextFormat("%d parts", r.parts));
            c.gt(TextFormat("%s #%d: ground-floor cells (#3979)", r.set.c_str(), r.plan), (double)r.floorCells, 0.0);
            c.eq(TextFormat("%s #%d: interior cells that are solid ground", r.set.c_str(), r.plan), r.groundInside, 0);
            c.check(TextFormat("%s #%d: no validator issues", r.set.c_str(), r.plan), r.issues.empty(), TextFormat("%d issues", (int)r.issues.size()));
        }
        if (!gPlans.empty()) { // (the first plan, from 10 m out along its up and 12 m to one side)
            const Vector3 up = Vector3Normalize(gPlans[0].centerLocal);
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 1, 0 }));
            c.camera(Vector3Add(gPlans[0].centerLocal, Vector3Add(Vector3Scale(up, 10.0f), Vector3Scale(side, 12.0f))), gPlans[0].centerLocal, up);
        }
        gPlansDoneT = c.T;
        return true;
    });
    s.step("chests hold loot after the factory ticks", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("2.0 s of sim past the plans, for the factory thread to put the loot in");
        if (c.T - gPlansDoneT < 2.0) return false;
        int withLoot = 0;
        for (const StructurePlanResult& r : gPlans) {
            const int n = Structures_TestPlanChests(*c.body, r);
            c.note(TextFormat("plan %s #%d chests %d holding loot", r.set.c_str(), r.plan, n));
            if (n >= 1) ++withLoot;
        }
        c.check("at least half the plans have a chest with loot", !gPlans.empty() && withLoot * 2 >= (int)gPlans.size(), TextFormat("%d of %d", withLoot, (int)gPlans.size()));
        c.grab("structures");
        return true;
    });
}
