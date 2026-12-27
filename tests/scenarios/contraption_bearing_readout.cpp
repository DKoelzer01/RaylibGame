 // contraption/bearing-readout: the bearing readout on the machine HUD, at 32 RPM and slowed on a big arm
 // through two 2:1 stages. The aim is pinned on the bearing so the readout is what the grab captures.
 #include "scenario.h"
 #include "buildtool.h"
 #include "contraption.h"
 #include "factory.h"
 #include "player.h"
 #include "playerinput.h"
 #include "plots.h"
 #include "rotationplot.h"
 #include "world.h"
 #include <raymath.h>
 #include <cmath>
 namespace {
 struct State { uint32_t plotId = 0; Int3 base{}; int bearing = -1, bearing2 = -1, kiln = -1, chest = -1, crank = -1, crank2 = -1; bool seen = false; int seenProgress = 0; bool engaged = false; } R;
 Plot* PlotOf(ScenarioCtx& c) { return c.body->plots ? c.body->plots->byId(R.plotId) : nullptr; }
 Vector3 At(const Plot& p, float x, float y, float z) { return p.toBody({ x * kCellSize, y * kCellSize, z * kCellSize }); }
 void LookFrom(ScenarioCtx& c, float x, float y, float z) {
     const Plot* p = PlotOf(c);
     if (!p) return;
     const Vector3 up = Vector3Normalize(Vector3Subtract(At(*p, 0, 1, 0), At(*p, 0, 0, 0)));
     c.camera(At(*p, R.base.x + x, R.base.y + y, R.base.z + z), At(*p, R.base.x + 0.5f, R.base.y + 0.5f, R.base.z + 0.5f), up);
 }
 void LookAtCell(ScenarioCtx& c, Int3 cell, float x, float y, float z) {
     const Plot* p = PlotOf(c);
     if (!p) return;
     const Vector3 up = Vector3Normalize(Vector3Subtract(At(*p, 0, 1, 0), At(*p, 0, 0, 0)));
     c.camera(At(*p, cell.x + x, cell.y + y, cell.z + z), At(*p, cell.x + 0.5f, cell.y + 0.5f, cell.z + 0.5f), up);
 }
 int Put(ScenarioCtx& c, PartType t, int x, int y, int z, Int3 axis) { return PlotOf(c)->place(RotationPlot_PartAt(t, { R.base.x + x, R.base.y + y, R.base.z + z }, RotationPlot_OrientFor(axis))); }
 void Engage(ScenarioCtx& c) {
     PlayerInput in; in.press(Act::Use);
     player.flyMode = false;
     Machine_Update(c.world, in);
     player.flyMode = true;
 }
 void Crank(ScenarioCtx& c) { if (R.crank >= 0) Factory::Crank(c.body->id, R.plotId, R.crank); if (R.crank2 >= 0) Factory::Crank(c.body->id, R.plotId, R.crank2); }
 bool BearingLinesFit(ScenarioCtx& c) { // (#5711) each drawn bearing line fits the 420 px panel at 16 px
     const std::string rpm = BuildTool_TestBearingLine();
     const std::string slowed = BuildTool_TestBearingSlowedLine();
     const bool ok = MeasureText(rpm.c_str(), 16) <= 420 && (slowed.empty() || MeasureText(slowed.c_str(), 16) <= 420);
     c.check("each bearing line fits the panel", ok, TextFormat("rpm %d px, slowed %d px", MeasureText(rpm.c_str(), 16), MeasureText(slowed.c_str(), 16)));
     return ok;
 }
 }
 SCENARIO("contraption/bearing-readout") {
     s.tags = { "world", "build" };
     s.world = ScenarioWorld::Sandbox;
     s.args = { "--day" };
     s.timeout = 180.0;
     s.step("bearing, kiln and chest", 30.0, [](ScenarioCtx& c) {
         c.waitingFor("an idle world");
         if (c.T < 1.0 || !WorldIdle()) return false;
         R = State{};
         const Vector3 feet = c.body->toLocalD(player.position).toFloat();
         if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
         Plot* p = c.body->plots->plotFor(feet, 0.0f, true);
         R.plotId = p->id;
         R.base = p->cellAt(p->toPlot(feet));
         R.base.x += 6; R.base.y += 5;
         R.bearing = Put(c, PartType::Bearing, 0, 0, 0, { 0, 1, 0 });
         R.kiln = Put(c, PartType::Kiln, 0, 1, 0, { 0, 1, 0 });
         R.chest = Put(c, PartType::Chest, 2, 1, 0, { 0, 1, 0 });
         if (!c.check("bearing, kiln and chest placed", R.bearing >= 0 && R.kiln >= 0 && R.chest >= 0)) return true;
         return true;
     });
     s.step("engage and pin the aim", 30.0, [](ScenarioCtx& c) {
         LookFrom(c, -5.5f, 0.5f, 0.5f);
         Engage(c);
         if (!c.check("a drive after engaging", !Contraption_All().empty())) return true;
         Put(c, PartType::Shaft, 0, -1, 0, { 0, 1, 0 });
         R.crank = Put(c, PartType::HandCrank, 0, -2, 0, { 0, 1, 0 });
         BuildTool_TestAim(c.body->id, R.plotId, R.bearing, PartType::Bearing);
         c.check("the aim is the bearing", BuildTool_AimedType() == PartType::Bearing, TextFormat("aimed type %d", (int)BuildTool_AimedType()));
         return true;
     });
     s.step("32 RPM, readout grabbed", 30.0, [](ScenarioCtx& c) {
         gScenarioDraw2D = Machine_DrawHUD; // draw the panel into the run so the accessor sees it
         Crank(c);
         if (Contraption_All().empty()) return false;
         if (!R.seen) { R.seen = true; R.seenProgress = Contraption_All()[0].progress; return false; }
         if (Contraption_All()[0].state != kContraptionTurning || Contraption_All()[0].progress == R.seenProgress) return false;
         c.check("turning at 32 RPM", Contraption_All()[0].state == kContraptionTurning);
         c.check("progress changed", Contraption_All()[0].progress != R.seenProgress);
         c.check("the aim is still the bearing", BuildTool_AimedType() == PartType::Bearing, TextFormat("aimed type %d", (int)BuildTool_AimedType()));
         if (BuildTool_TestBearingLine().empty()) return false; // (the panel draws after the step: wait for its line)
         c.check("the bearing line drew", !BuildTool_TestBearingLine().empty(), BuildTool_TestBearingLine());
         c.check("no item line for a bearing", !BuildTool_TestDrewItemLines(), "bearing drew in:/out: lines");
         BearingLinesFit(c);
         gScenarioDraw2D = nullptr;
         BuildTool_TestAimClear();
         c.grab("bearing-readout");
         return true;
     });
     s.step("big arm, two 2:1 stages, slowed readout", 60.0, [](ScenarioCtx& c) {
         if (R.bearing2 < 0) {
             R.bearing2 = Put(c, PartType::Bearing, 3, 4, 3, { 0, 1, 0 });
             bool ok = R.bearing2 >= 0;
             int cubes = 0;
             for (int x = 1; x <= 15; ++x)
                 for (int z = 1; z <= 15; ++z)
                     if (Put(c, PartType::Cube, x, 5, z, { 0, 1, 0 }) >= 0) ++cubes;
             ok = ok && cubes == 225;
             R.crank = Put(c, PartType::HandCrank, 1, 1, 1, { 0, 1, 0 });
             ok = ok && R.crank >= 0;
             // The bearing at 128 RPM draws 512 SU, twice one crank's 256: a second crank on the cog's free face doubles the supply.
             R.crank2 = Put(c, PartType::HandCrank, 1, 0, 1, { 0, 1, 0 });
             ok = ok && R.crank2 >= 0;
             ok = ok && Put(c, PartType::LargeCogwheel, 1, 2, 1, { 0, 1, 0 }) >= 0;
             ok = ok && Put(c, PartType::Cogwheel, 2, 2, 2, { 0, 1, 0 }) >= 0;
             ok = ok && Put(c, PartType::LargeCogwheel, 2, 3, 2, { 0, 1, 0 }) >= 0;
             ok = ok && Put(c, PartType::Cogwheel, 3, 3, 3, { 0, 1, 0 }) >= 0;
             if (!c.check("big arm and two 2:1 stages placed", ok)) return true;
             return false;
         }
         if (!R.engaged) {
             Crank(c);
             LookAtCell(c, { R.base.x + 3, R.base.y + 4, R.base.z + 3 }, -5.5f, 0.5f, 0.5f);
             Engage(c);
             if (!Contraption_Find(c.body->netId, R.plotId, R.bearing2)) return false;
             R.engaged = true;
             BuildTool_TestAim(c.body->id, R.plotId, R.bearing2, PartType::Bearing);
             gScenarioDraw2D = Machine_DrawHUD; // draw the panel into the run so the accessor sees it
             return false;
         }
         Crank(c);
         const Contraption* record = Contraption_Find(c.body->netId, R.plotId, R.bearing2);
         if (!record) return false;
         const RotationView bv = Factory::RotationAt(c.body->id, R.plotId, R.bearing2);
         const RotationView cv = Factory::RotationAt(c.body->id, R.plotId, R.crank);
         c.note(TextFormat("bearing2 poll: state=%d budgetHeld=%d rpm=%.1f jam=%s status=%s crankRpm=%.1f", record->state, record->budgetHeld, bv.rpm, bv.jam, bv.status, cv.rpm));
         if (!(record->state == kContraptionTurning && record->budgetHeld != 0 && fabsf(bv.rpm) > 100.0f)) return false;
         c.check("turning, slowed on budget", record->state == kContraptionTurning);
         c.check("budget held", record->budgetHeld != 0);
         const std::string line = BuildTool_TestBearingSlowedLine();
         if (line.empty()) return false; // (the panel draws after the step: wait for its line)
         c.check("the slowed line drew", line == "slowed: too big to turn this fast", line);
         BearingLinesFit(c);
         gScenarioDraw2D = nullptr;
         c.grab("bearing-readout-slowed");
         return true;
     });
 }
