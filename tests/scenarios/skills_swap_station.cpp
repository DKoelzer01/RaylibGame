// skills/swap-station (#3376): swapping keystones needs a camp, bed or bench within 4 m. With no station the distance is
// -1 and the swap is refused. A campfire 2.5 m east of the player's body-local feet gives a distance around 3 m and allows
// the swap; removing it restores the refusal. Moving it 6.5 m east gives a distance around 7 m and refuses again.
#include "scenario.h"
#include "skills.h"
#include "skillplay.h"
#include "plots.h"
#include "world.h"
#include "player.h"
#include <raymath.h>
#include <memory>

namespace {
Plot* gPlot = nullptr;
int gIdx = -1;

void PlaceCampfire(ScenarioCtx& c, float metresEast) {
    Player::NetState feet;
    if (!player.netState(c.world, feet)) {
        c.fail("the player has no body");
        return;
    }
    const Vector3 me = feet.local.toFloat();
    const Vector3 e = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, Vector3Normalize(me)));
    const Vector3 g = Vector3Add(me, Vector3Scale(e, metresEast));
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    gPlot = c.body->plots->plotFor(g, 0.0f, true);
    gIdx = gPlot->place(Part{ PartType::Campfire, { 0, 0, 0 }, 0, 0 });
    c.check("campfire placed", gIdx >= 0);
}
}

SCENARIO("skills/swap-station") {
    s.tags = { "skills" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;

    s.step("no station", 10.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        c.eq("no station: distance -1", SkillPlay_StationDistance(c.world), -1.0);
        c.check("swap refused", Skills_SwapBlocked() == "Swap keystones at a camp, bed or bench");
        return true;
    });
    s.step("place at 2.5 m", 10.0, [](ScenarioCtx& c) {
        PlaceCampfire(c, 2.5f);
        return true;
    });
    s.step("check near", 10.0, [](ScenarioCtx& c) {
        if (c.t < 0.6) return false;
        c.between("distance ~3 m", SkillPlay_StationDistance(c.world), 1.5, 4.0);
        c.check("swap allowed within 4 m", Skills_SwapBlocked().empty());
        return true;
    });
    s.step("remove", 10.0, [](ScenarioCtx& c) {
        gPlot->remove(gIdx);
        return true;
    });
    s.step("place at 6.5 m", 10.0, [](ScenarioCtx& c) {
        PlaceCampfire(c, 6.5f);
        return true;
    });
    s.step("check far", 10.0, [](ScenarioCtx& c) {
        if (c.t < 0.6) return false;
        c.between("distance ~7 m", SkillPlay_StationDistance(c.world), 5.0, 9.0);
        c.check("swap refused beyond 4 m", Skills_SwapBlocked() == "Swap keystones at a camp, bed or bench");
        return true;
    });
    s.step("restore", 10.0, [](ScenarioCtx& c) {
        gPlot->remove(gIdx);
        return true;
    });
}
