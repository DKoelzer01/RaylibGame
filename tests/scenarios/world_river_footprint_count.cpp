// world/river-footprint-count (#6764): count only. How many generated buildings within 3000 m of the start on
// the seed-42 planet have river or lake water on an edge of their footprint (never sea or ponds). No assertion
// on the count value: only that the network is present, sites exist, and touching stays within total.
#include "scenario.h"
#include "structures.h"
#include "world.h"
#include <raymath.h>

SCENARIO("world/river-footprint-count") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.timeout = 300.0;
    s.step("river footprint count", 200.0, [](ScenarioCtx& c) {
        if (c.T < 1.0 || !WorldIdle()) return false;
        c.check("river network present", c.field->rivers() != nullptr);
        const RiverFootprintCount r = Structures_RiverFootprintCount(*c.body, 3000.0f);
        c.note(TextFormat("river-footprint-count: %d of %d", r.touching, r.total));
        c.check("sites within 3000 m", r.total >= 10);
        c.check("touching within total", r.touching >= 0 && r.touching <= r.total);
        return true;
    });
}
