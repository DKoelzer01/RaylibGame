// world/structure-loot-interest (#3480): the chests round a point get their loot wherever it is, not only round the local
// on-foot player. On the planet (seed 42) at the start: sets are built there, the player flies (so Structures_Update's
// on-foot pass cannot fill anything), and one interest centre at the start is all the placement has to work round.
// Checks: the sets are built, and then the interest-centre pass fills the chests near it with their loot. No teleport:
// a set built far from loaded ground crashes.
#include "scenario.h"
#include "player.h"
#include "structures.h"
#include "world.h"
#include <raymath.h>

SCENARIO("world/structure-loot-interest") {
    s.tags = { "world" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 240.0;
    s.step("sets built beside the start, the player flying, an interest centre at the start", 150.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle() || !player.nearest) return false;
        const Vector3 here = c.body->toLocalD(player.position).toFloat();
        c.check("sets built", Structures_Test(c.world, *c.body, here));
        player.flyMode = true; // Structures_Update fills chests round the player only while on foot, so only the interest-centre pass can fill them now
        gInterestCentres.push_back({ c.body->id, here, 0 });
        return true;
    });
    s.step("the chests round the interest centre get their loot", 40.0, [](ScenarioCtx& c) {
        static double since = -1.0;
        if (since < 0.0) since = c.t;
        int items = 0;
        const int full = Structures_TestCheck(*c.body, items);
        c.waitingFor(TextFormat("%d chests filled", full));
        if (full == 0 && c.t - since < 15.0) return false;
        gInterestCentres.clear();
        player.flyMode = false;
        c.gt("chests filled round the interest centre", full, 0.5);
        c.gt("items in them", items, 0.5);
        return true;
    });
}
