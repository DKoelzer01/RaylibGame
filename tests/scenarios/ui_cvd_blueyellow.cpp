// ui/cvd-blueyellow-hud (#1017): the HUD with Settings > Gameplay > Colour vision = Blue-yellow, for GPU captures: all
// four vitals bars, and a minimap with a tame (woolback), a wild (plains runner) and a hostile (thornback) dot.
// Shot: cvd_blueyellow_hud. The mode is set for this run only and put back at the end.
#include "scenario.h"
#include "animals.h"
#include "inventory.h"
#include "menus.h"
#include "navigation.h"
#include "player.h"
#include "suit.h"
#include "survival.h"
#include "uipalette.h"
#include "world.h"
#include <raymath.h>

namespace { int gVisionBefore = 0; }

SCENARIO("ui/cvd-blueyellow-hud") {
    s.tags = { "ui", "visual" };
    s.world = ScenarioWorld::Sandbox; // (the flat plane: no planet to stream)
    s.args = { "--day", "--record-hud", "1" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("Blue-yellow, a map and three kinds of creature", 40.0, [](ScenarioCtx& c) {
        player.flyMode = false;
        c.waitingFor("grounded and an idle world");
        if (c.T < 1.0 || !player.grounded || !WorldIdle()) return false;
        gVisionBefore = settings.colorVision;
        settings.colorVision = (int)ColorVision::BlueYellow;
        UiPalette_Set(ColorVision::BlueYellow);
        inventory.add("map", 1);
        inventory.add("battery_pack", 1); // suit power: no PWR bar without it (#217)
        c.check("a battery pack fitted", Suit_Fit("battery_pack"));
        Animals_SetNaturalSpawns(false);
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        const Vector3 up = Vector3Normalize(feet);
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.z) < 0.9f ? Vector3{ 0, 0, 1 } : Vector3{ 1, 0, 0 }));
        const Vector3 ahead = Vector3CrossProduct(up, side);
        const char* const species[] = { "woolback", "plains_runner", "thornback" };
        const Vector3 offset[] = { Vector3Scale(side, 45.0f), Vector3Scale(side, -45.0f), Vector3Scale(ahead, 60.0f) }; // (1.5 m a minimap pixel)
        for (int k = 0; k < 3; ++k) {
            const Vector3 dir = Vector3Normalize(Vector3Add(feet, offset[k]));
            Animals_Spawn(c.world, *c.body, species[k], Vector3Scale(dir, c.field->radius + c.field->elevation(dir)), 1, false, 0.01f);
        }
        return true;
    });
    s.step("the minimap draws", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("Nav_MinimapShown()");
        return c.t >= 1.0 && Nav_MinimapShown();
    });
    s.step("shot", 5.0, [](ScenarioCtx& c) {
        // Part-filled bars, set every frame so they have not refilled by the shot.
        survival.oxygen = 70.0f; survival.power = 60.0f; survival.health = 80.0f; survival.food = 50.0f;
        c.waitingFor("0.5 s with part-filled bars");
        if (c.t < 0.5) return false;
        c.check("the colour vision mode is Blue-yellow", UiPalette_Mode() == ColorVision::BlueYellow);
        c.shot("cvd_blueyellow_hud", 100.0);
        settings.colorVision = gVisionBefore;
        UiPalette_Set((ColorVision)gVisionBefore);
        return true;
    });
}
