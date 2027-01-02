 // visual/viewmodel-bob (#3684): before/after capture of the first-person bob fade and the
 // inventory hand lower (PR #6964 moves both onto a spring). Walk, then stop, printing
 // Viewmodel_BobOffset at fixed sim times after start and after stop; open the inventory and
 // take stills at fixed times while the hand lowers. Picture-only plus printed numbers: every
 // check holds on staging and on apply/spring-lib-3684; whether the window covers the hand is
 // judged from the stills (no accessor for the lowered value exists).
 #include "scenario.h"
 #include "composed.h"
 #include "gameui.h"
 #include "hotbar.h"
 #include "inventory.h"
 #include "player.h"
 #include "playerinput.h"
 #include "terraintool.h"
 #include "viewmodel.h"
 #include "world.h"
 #include <cmath>
 #include <string>

 namespace {
 float gWalkMax = 0.0f, gStopMax = 0.0f;

 void PrintBob(ScenarioCtx& c, const std::string& label) {
     const Vector3 b = Viewmodel_BobOffset();
     c.note(label + " bob x=" + std::to_string(b.x) + " y=" + std::to_string(b.y));
     c.metric(label + " bob |x|", std::fabs(b.x), "m");
     c.metric(label + " bob |y|", std::fabs(b.y), "m");
 }
 // Record one capture per threshold in `at` (sim seconds since the step began); shot at idx >= 2.
 void Captures(ScenarioCtx& c, int& next, const double* at, int n, const std::string& prefix, bool shots) {
     while (next < n && c.t >= at[next]) {
         PrintBob(c, prefix + " +" + std::to_string(at[next]) + "s");
         if (shots && next >= 2) c.shot(prefix + "-" + std::to_string((int)(at[next] * 100.0)), 100.0);
         ++next;
     }
 }
 }

 SCENARIO("visual/viewmodel-bob") {
     s.tags = { "visual" };
     s.world = ScenarioWorld::Sandbox;
     s.timeout = 60.0;
     s.args = { "--day" };
     s.step("stand", 15.0, [](ScenarioCtx& c) {
         if (c.t < 0.05) { player.flyMode = false; player.spawnOn(c.world, *c.body, c.spawnDirWorld()); terrainTool.creative = false; }
         c.waitingFor("an idle world");
         return c.t > 1.0 && WorldIdle() && player.grounded;
     });
     s.step("give and bind", 1.0, [](ScenarioCtx& c) {
         inventory.addInstance("tool_pickaxe", Composed_MakeData("bronze"));
         Hotbar_Bind(2, "tool_pickaxe");
         gScenarioInput = true;
         gFakeSlot = 2;
         return true;
     });
     s.step("walk", 6.0, [](ScenarioCtx& c) {
         static int next = 0;
         static const double at[] = { 0.25, 0.75, 1.5, 2.5 };
         if (c.t < 0.05) { next = 0; gWalkMax = 0.0f; gScenarioInput = false; player.autoWalk = true; } // scripted input would override autoWalk
         const Vector3 b = Viewmodel_BobOffset();
         gWalkMax = std::max(gWalkMax, std::max(std::fabs(b.x), std::fabs(b.y)));
         Captures(c, next, at, 4, "walk", true);
         if (c.t < 2.75) return false;
         player.autoWalk = false;
         c.check("bob moved while walking", gWalkMax > 0.003f, std::to_string(gWalkMax));
         c.check("bob within the set amplitude", gWalkMax <= 0.0151f, std::to_string(gWalkMax));
         return true;
     });
     s.step("stop", 6.0, [](ScenarioCtx& c) {
         static int next = 0;
         static const double at[] = { 0.25, 0.75, 1.5, 2.5 };
         if (c.t < 0.05) { next = 0; gStopMax = 0.0f; player.autoWalk = false; }
         const Vector3 b = Viewmodel_BobOffset();
         gStopMax = std::max(gStopMax, std::max(std::fabs(b.x), std::fabs(b.y)));
         Captures(c, next, at, 4, "stop", true);
         if (c.t < 2.75) return false;
         const float last = std::max(std::fabs(b.x), std::fabs(b.y));
         c.check("bob faded below the walk peak", gStopMax < gWalkMax, std::to_string(gStopMax) + " vs " + std::to_string(gWalkMax));
         c.check("bob at rest after 2.5 s", last < 0.002f, std::to_string(last));
         return true;
     });
     s.step("inventory lowers the hand", 6.0, [](ScenarioCtx& c) {
         static int next = 0;
         static bool opened = false;
         static const double at[] = { 0.25, 0.75, 1.5, 2.5 };
         if (!opened) { opened = true; GameUI_ToggleInventory(); c.check("the inventory window is open", GameUI_InventoryOpen()); }
         Captures(c, next, at, 4, "inventory", true);
         if (c.t < 2.75) return false;
         if (GameUI_InventoryOpen()) GameUI_ToggleInventory();
         return true;
     });
     s.step("done", 1.0, [](ScenarioCtx& c) {
         gScenarioInput = false;
         c.keepCapture("viewmodel bob fade and inventory hand lower (#3684): before/after stills for a person to judge");
         return true;
     });
 }
