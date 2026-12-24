// world/s0-planet (#4176): with RAYLIBGAME_WATER_S0=1 and nothing else set up, the game itself gives S0 the planet as its
// ground (s0world::PlanetMaker) and a window of water appears round the player. It does not call SetMaker.
#include "scenario.h"
#include "s0world.h"
#include "world.h"
#include "worldtypes.h"
#include <string>

SCENARIO("world/s0-planet") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    s.timeout = 900.0;
    s.record = false;
    s.step("the window round the player", 600.0, [](ScenarioCtx& c) {
        const s0world::World* w = s0world::Active();
        return w && w->view().now && w->view().now->tick >= 40;
    });
    s.step("it is the planet's, and survives a save and load", 60.0, [](ScenarioCtx& c) {
        const s0world::View v = s0world::Active()->view();
        c.check("a planet region", v.regionNx == s0world::kPlanetRegion && v.regionNy == s0world::kPlanetRegion, std::to_string(v.regionNx));
        c.metric("window (columns a side)", (float)v.now->nx, "columns");
        c.check("the save", SaveWorld(c.world));
        c.check("the load", LoadWorldSave(c.world), LastLoadError());
        return true;
    });
    s.step("the window of the loaded world", 600.0, [](ScenarioCtx& c) {
        const s0world::World* w = s0world::Active();
        return w && w->view().now && w->view().now->tick >= 40;
    });
}
