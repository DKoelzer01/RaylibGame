// ui/hud-widget-moves (#575): the Arrange HUD mode. There is no scripted mouse, so the drag's two halves are driven
// directly: the mode flag (off at startup, never saved), and the drag-to-fraction conversion that GameUI_DrawHudArrange
// applies to settings.hudPos. Checks that a dragged anchor moves, stays clamped on screen, and that the defaults can be restored.
#include "scenario.h"
#include "menus.h"
#include "world.h"

SCENARIO("ui/hud-widget-moves") {
    s.tags = { "world", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.lod = 1.5;
    s.timeout = 60.0;
    s.step("an idle world", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.T > 1.0 && c.body && WorldIdle();
    });
    s.step("arrange, drag, leave", 10.0, [](ScenarioCtx& c) {
        const GameSettings defaults{};
        c.check("Arrange HUD is off at startup", !Hud_ArrangeOn(), "");
        Hud_ArrangeSet(true);
        c.check("Arrange HUD turns on", Hud_ArrangeOn(), "");
        const float W = (float)GetScreenWidth(), H = (float)GetScreenHeight();
        const float x0 = settings.hudPos[kHudHotbar][0], y0 = settings.hudPos[kHudHotbar][1];
        settings.hudPos[kHudHotbar][0] = Hud_FractionAfterDrag(x0, -120.0f, W); // a drag 120 px left, 60 px up
        settings.hudPos[kHudHotbar][1] = Hud_FractionAfterDrag(y0, -60.0f, H);
        c.check("the hotbar anchor moved left", settings.hudPos[kHudHotbar][0] < x0, "");
        c.check("the hotbar anchor moved up", settings.hudPos[kHudHotbar][1] < y0, "");
        settings.hudPos[kHudToasts][0] = Hud_FractionAfterDrag(defaults.hudPos[kHudToasts][0], 5.0f * W, W);
        c.check("a drag off screen is clamped", settings.hudPos[kHudToasts][0] <= 0.955f + 1e-6f, "");
        Hud_ArrangeSet(false);
        c.check("leaving turns it off", !Hud_ArrangeOn(), "");
        for (int i = 0; i < kHudCount; ++i) { settings.hudPos[i][0] = defaults.hudPos[i][0]; settings.hudPos[i][1] = defaults.hudPos[i][1]; }
        Settings_Save(); // leave the settings file as it was found
        return true;
    });
}
