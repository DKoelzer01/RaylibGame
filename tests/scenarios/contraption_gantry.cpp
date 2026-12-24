// contraption/gantry (#3839 C1d): a kiln mid-smelt and a chest with items on a gantry carriage ride an 8 m rail turned by a
// hand crank at its end. E on the carriage engages it. A block on the way holds the load, with a save and load there; the block
// gone, it rides on and is placed at the rail's end, with a save and load after. The crank the other way round brings it back
// part of the way; let go, it is placed on a whole cell. The same items and the kiln's progress after every step.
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
namespace {
constexpr int kRail = 16; // cells the carriage travels: 8 m
struct State { uint32_t plotId = 0; Int3 base{}; int carriage = -1, kiln = -1, chest = -1, crank = -1, wall = -1; int progress = 0, held = 0; bool loaded = false; } R;

Plot* PlotOf(ScenarioCtx& c) { return c.body->plots ? c.body->plots->byId(R.plotId) : nullptr; }
Vector3 At(const Plot& p, float x, float y, float z) { return p.toBody({ x * kCellSize, y * kCellSize, z * kCellSize }); }
void LookFrom(ScenarioCtx& c, float x, float y, float z, float atX) {
    const Plot* p = PlotOf(c);
    if (!p) return;
    const Vector3 up = Vector3Normalize(Vector3Subtract(At(*p, 0, 1, 0), At(*p, 0, 0, 0)));
    c.camera(At(*p, R.base.x + x, R.base.y + y, R.base.z + z), At(*p, R.base.x + atX, R.base.y + 1.5f, R.base.z + 0.5f), up);
}
void Aim(ScenarioCtx& c) { LookFrom(c, 0.5f, 1.5f, 6.0f, 0.5f); }
void Look(ScenarioCtx& c) { LookFrom(c, 8.0f, 7.0f, 18.0f, 8.0f); }
bool NoDrive() { return Contraption_All().empty(); }
const Contraption& Ride() { return Contraption_All()[0]; }
void Crank(ScenarioCtx& c) { if (R.crank >= 0) Factory::Crank(c.body->id, R.plotId, R.crank); }
int Put(ScenarioCtx& c, PartType t, int x, int y, int z, Int3 axis) { return PlotOf(c)->place(RotationPlot_PartAt(t, { R.base.x + x, R.base.y + y, R.base.z + z }, RotationPlot_OrientFor(axis))); }
int Count(const std::vector<std::pair<std::string, int>>& slots, const std::string& item) {
    int n = 0;
    for (const auto& [name, k] : slots) if (name == item) n += k;
    return n;
}
// The machines are on the moving body while it rides, else on the plot.
void Contents(ScenarioCtx& c, const std::string& when) {
    if (!c.check(when + ": a drive", !NoDrive())) return;
    uint64_t body = c.body->id; uint32_t plot = R.plotId;
    if (Ride().state != kContraptionIdle) {
        Planetoid* v = Planetoid::findNet(Ride().vehicleNetId);
        if (!c.check(when + ": the moving body is there", v && v->plots && !v->plots->plots.empty())) return;
        body = v->id; plot = v->plots->plots[0]->id;
    }
    Factory::Sync(c.world);
    Factory::WaitTicks(3);
    c.eq(when + ": iron ingots in the chest", Count(Factory::ChestContents(body, plot, R.chest), "iron_ingot"), 40);
    Factory::View(body, plot, R.kiln);
    Factory::WaitTicks(2);
    const MachineView v = Factory::View(body, plot, R.kiln);
    c.between(when + ": clay plus bricks/2 in the kiln", Count(v.inSlots, "clay") + Count(v.outSlots, "brick") / 2, 39, 40);
    const int done = Count(v.outSlots, "brick") * 1000 + v.progress;
    c.check(when + ": the kiln's work never went back", done > 0 && done >= R.progress, TextFormat("%d < %d", done, R.progress));
    R.progress = done;
}
// Idle, with the carriage `cells` along the rail and the machines back under their indices.
void Placed(ScenarioCtx& c, const std::string& when, int cells) {
    const Plot* p = PlotOf(c);
    c.eq(when + ": idle", Ride().state, kContraptionIdle);
    c.eq(when + ": the carriage's place", p->partAt({ R.base.x + cells, R.base.y + 1, R.base.z }), R.carriage);
    c.eq(when + ": the kiln is under its index", (int)p->parts[R.kiln].type, (int)PartType::Kiln);
    c.eq(when + ": and the chest", (int)p->parts[R.chest].type, (int)PartType::Chest);
}
bool SaveAndLoad(ScenarioCtx& c) { return c.check("the save", SaveWorld(c.world)) && c.check("the load", LoadWorldSave(c.world), LastLoadError()); }
}
SCENARIO("contraption/gantry") {
    s.tags = { "world", "build" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 240.0;
    s.step("rail, carriage, kiln and chest", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        R = State{};
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* p = c.body->plots->plotFor(feet, 0.0f, true);
        R.plotId = p->id;
        R.base = p->cellAt(p->toPlot(feet));
        R.base.x += 4; R.base.y += 3; R.base.z += 3; // (clear of the player and the ground)
        int rails = 0;
        for (int x = 0; x <= kRail; ++x) rails += Put(c, PartType::GantryShaft, x, 0, 0, { 1, 0, 0 }) >= 0;
        c.eq("the rail laid", rails, kRail + 1);
        R.carriage = Put(c, PartType::GantryCarriage, 0, 1, 0, { 0, 1, 0 });
        R.kiln = p->place(RotationPlot_PartAt(PartType::Kiln, { R.base.x, R.base.y + 2, R.base.z }, 0));
        R.chest = p->place(RotationPlot_PartAt(PartType::Chest, { R.base.x + 2, R.base.y + 2, R.base.z }, 0));
        if (!c.check("carriage, kiln and chest placed", R.carriage >= 0 && R.kiln >= 0 && R.chest >= 0)) return true;
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::Insert(c.body->id, R.plotId, R.chest, "iron_ingot", 40);
        Factory::Insert(c.body->id, R.plotId, R.kiln, "clay", 40);
        Factory::InsertFuel(c.body->id, R.plotId, R.kiln, "coal", 20);
        Factory::WaitTicks(40);
        return true;
    });
    s.step("E engages the carriage; no power, no ride", 30.0, [](ScenarioCtx& c) {
        if (NoDrive()) Aim(c); else Look(c);
        if (c.t < 1.0) return false;
        if (NoDrive()) {
            PlayerInput in; in.press(Act::Use);
            player.flyMode = false; // (Machine_Update aims only on foot)
            Machine_Update(c.world, in);
            player.flyMode = true;
            if (!c.check("E registers the carriage", !NoDrive())) return true;
            Contents(c, "before the lift");
            R.wall = PlotOf(c)->place({ PartType::Cube, { R.base.x + 10, R.base.y + 2, R.base.z }, 0, 0 });
            c.check("a block in the way and a crank at the rail's end", R.wall >= 0 && (R.crank = Put(c, PartType::HandCrank, -1, 0, 0, { 1, 0, 0 })) >= 0);
            return false;
        }
        return true;
    });
    s.step("rides and holds at the block", 30.0, [](ScenarioCtx& c) {
        Crank(c);
        Look(c);
        if (NoDrive() || c.t < 5.0) return NoDrive();
        c.eq("sliding", Ride().state, kContraptionSliding);
        c.eq("the body carries carriage, kiln and chest", (double)Ride().parts.size(), 3);
        // The chest (3 cells long with the kiln) meets the block at cell 10.
        c.between("held short of the block, cells", (double)Ride().progress / kContraptionUnit, 4.0, 8.0);
        R.held = Ride().progress;
        Contents(c, "held");
        c.keepCapture("a kiln and chest on a gantry, held at a block");
        return true;
    });
    s.step("save and load mid-rail", 90.0, [](ScenarioCtx& c) {
        if (NoDrive()) return true;
        Crank(c);
        if (!R.loaded) {
            if (!SaveAndLoad(c)) return true;
            if (!c.check("one drive after the load", Contraption_All().size() == 1)) return true;
            c.eq("still sliding", Ride().state, kContraptionSliding);
            c.eq("at the same place", Ride().progress, R.held);
            R.loaded = true;
            return false;
        }
        c.waitingFor("an idle world after the load");
        if (c.t < 1.0 || !WorldIdle()) return false;
        Contents(c, "after the load");
        PlotOf(c)->remove(R.wall);
        R.loaded = false;
        return true;
    });
    s.step("on to the rail's end", 40.0, [](ScenarioCtx& c) {
        Crank(c);
        Look(c);
        if (NoDrive()) return true;
        if (Ride().state != kContraptionIdle || c.t < 2.0) return false;
        Placed(c, "at the end", kRail);
        Contents(c, "at the end");
        c.keepCapture("the load placed at the rail's end, 8 m on");
        return true;
    });
    s.step("save and load at the end", 90.0, [](ScenarioCtx& c) {
        if (!R.loaded) {
            if (!SaveAndLoad(c)) return true;
            R.loaded = true;
            return false;
        }
        c.waitingFor("an idle world after the load");
        if (c.t < 1.0 || !WorldIdle()) return false;
        if (!c.check("the drive after the load", Contraption_All().size() == 1)) return true;
        Placed(c, "loaded", kRail);
        Contents(c, "loaded");
        PlotOf(c)->remove(R.crank);
        c.check("a reversed crank", (R.crank = Put(c, PartType::HandCrank, -1, 0, 0, { -1, 0, 0 })) >= 0);
        return true;
    });
    s.step("back part of the way", 30.0, [](ScenarioCtx& c) {
        Crank(c);
        Look(c);
        if (NoDrive()) return true;
        if (c.t < 2.0) return false;
        c.eq("sliding back", Ride().state, kContraptionSliding);
        c.between("cells back", -(double)Ride().progress / kContraptionUnit, 2.0, 9.0);
        return true;
    });
    s.step("the crank let go: placed on a cell", 30.0, [](ScenarioCtx& c) {
        Look(c);
        if (NoDrive()) return true;
        if (Ride().state != kContraptionIdle || c.t < 1.0) return false;
        int at = -1;
        for (int x = 0; x < kRail; ++x) if (PlotOf(c)->partAt({ R.base.x + x, R.base.y + 1, R.base.z }) == R.carriage) at = x;
        c.between("the carriage is placed part way back, cell", at, 1, kRail - 2);
        Placed(c, "stopped", at);
        Contents(c, "stopped");
        return true;
    });
}
