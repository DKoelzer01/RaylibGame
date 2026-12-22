// contraption/bearing (#3839 C1b): a kiln mid-smelt and a chest with items on an arm turn on a powered bearing. E engages
// the drive, power turns the arm, a save and load happen mid-turn, the power is cut and it runs on to the quarter turn, then
// another save and load. The same items and the kiln's progress after every step, under the same part indices.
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
struct State { uint32_t plotId = 0; Int3 base{}; int bearing = -1, kiln = -1, chest = -1, shaft = -1; int progress = 0; bool loaded = false; } R;

Plot* PlotOf(ScenarioCtx& c) { return c.body->plots ? c.body->plots->byId(R.plotId) : nullptr; }
Vector3 At(const Plot& p, float x, float y, float z) { return p.toBody({ x * kCellSize, y * kCellSize, z * kCellSize }); }
// Both viewpoints are past the arm's 1.9 m sweep. From the side, under the arm, to aim at the bearing; from above to see it.
void LookFrom(ScenarioCtx& c, float x, float y, float z) {
    const Plot* p = PlotOf(c);
    if (!p) return;
    const Vector3 up = Vector3Normalize(Vector3Subtract(At(*p, 0, 1, 0), At(*p, 0, 0, 0)));
    c.camera(At(*p, R.base.x + x, R.base.y + y, R.base.z + z), At(*p, R.base.x + 0.5f, R.base.y + 0.5f, R.base.z + 0.5f), up);
}
void Aim(ScenarioCtx& c) { LookFrom(c, -5.5f, 0.5f, 0.5f); }
void Look(ScenarioCtx& c) { LookFrom(c, 0.5f, 7.0f, 7.0f); }
bool NoDrive() { return Contraption_All().size() != 1; } // (a failed step before: nothing to index)
int Count(const std::vector<std::pair<std::string, int>>& slots, const std::string& item) {
    int n = 0;
    for (const auto& [name, k] : slots) if (name == item) n += k;
    return n;
}
// The machines are on the moving body while it turns, else on the plot.
void Contents(ScenarioCtx& c, const std::string& when) {
    if (!c.check(when + ": one drive", Contraption_All().size() == 1)) return;
    const Contraption& r = Contraption_All()[0];
    uint64_t body = c.body->id; uint32_t plot = R.plotId;
    if (r.state != kContraptionIdle) {
        Planetoid* v = Planetoid::findNet(r.vehicleNetId);
        if (!c.check(when + ": the turning body is there", v && v->plots && !v->plots->plots.empty())) return;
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
    c.check(when + ": the kiln's work never went back", done >= R.progress, TextFormat("%d < %d", done, R.progress));
    R.progress = done;
}
// A quarter turn about the bearing's column takes (x, z) to (z, -x): the kiln's and chest's 2x2 cells.
void Landed(ScenarioCtx& c, const std::string& when) {
    const Plot* p = PlotOf(c);
    c.eq(when + ": idle", Contraption_All()[0].state, kContraptionIdle);
    c.eq(when + ": the kiln is turned, same index", p->partAt({ R.base.x + 1, R.base.y + 1, R.base.z - 1 }), R.kiln);
    c.eq(when + ": the chest is turned, same index", p->partAt({ R.base.x + 1, R.base.y + 1, R.base.z - 3 }), R.chest);
    c.eq(when + ": nothing where the chest was", p->partAt({ R.base.x + 3, R.base.y + 1, R.base.z }), -1);
}
bool SaveAndLoad(ScenarioCtx& c) { return c.check("the save", SaveWorld(c.world)) && c.check("the load", LoadWorldSave(c.world), LastLoadError()); }
}
SCENARIO("contraption/bearing") {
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
        R.base.x += 6; R.base.y += 2; // (clear of the ground and of the player)
        const Int3 b = R.base;
        R.bearing = p->place(RotationPlot_PartAt(PartType::Bearing, b, RotationPlot_OrientFor({ 0, 1, 0 })));
        R.kiln = p->place(RotationPlot_PartAt(PartType::Kiln, { b.x, b.y + 1, b.z }, 0));
        R.chest = p->place(RotationPlot_PartAt(PartType::Chest, { b.x + 2, b.y + 1, b.z }, 0));
        if (!c.check("bearing, kiln and chest placed", R.bearing >= 0 && R.kiln >= 0 && R.chest >= 0)) return true;
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::Insert(c.body->id, R.plotId, R.chest, "iron_ingot", 40);
        Factory::Insert(c.body->id, R.plotId, R.kiln, "clay", 40);
        Factory::InsertFuel(c.body->id, R.plotId, R.kiln, "coal", 20);
        Factory::WaitTicks(40);
        Look(c);
        return true;
    });
    s.step("E engages the drive, then power", 30.0, [](ScenarioCtx& c) {
        if (Contraption_All().empty()) Aim(c); else Look(c);
        if (c.t < 1.0) return false;
        if (Contraption_All().empty()) {
            PlayerInput in; in.press(Act::Use);
            player.flyMode = false; // (Machine_Update aims only on foot)
            Machine_Update(c.world, in);
            player.flyMode = true;
            if (!c.check("E registers the drive", Contraption_All().size() == 1)) return true;
            c.eq("unpowered: it stays put", Contraption_All()[0].state, kContraptionIdle);
            Contents(c, "before the lift");
            R.shaft = PlotOf(c)->place({ PartType::Shaft, { R.base.x - 1, R.base.y, R.base.z }, 0, 0 });
            c.check("the shaft powers the bearing", R.shaft >= 0);
            return false;
        }
        if (Contraption_All()[0].state == kContraptionIdle || Contraption_All()[0].progress < kQuarterTurn / 2) return false;
        c.eq("turning", Contraption_All()[0].state, kContraptionTurning);
        c.eq("the body carries kiln and chest", (double)Contraption_All()[0].parts.size(), 2);
        c.eq("the kiln's slot on the plot is dead while lifted", (int)PlotOf(c)->parts[R.kiln].type, (int)PartType::Count);
        Contents(c, "turning");
        c.keepCapture("a kiln and chest part way round on a bearing");
        return true;
    });
    s.step("save and load mid-turn", 90.0, [](ScenarioCtx& c) {
        if (NoDrive()) return true;
        if (!R.loaded) {
            const int held = Contraption_All()[0].progress;
            if (!SaveAndLoad(c)) return true;
            if (!c.check("one drive after the load", Contraption_All().size() == 1)) return true;
            c.eq("still turning", Contraption_All()[0].state, kContraptionTurning);
            c.eq("at the same angle", Contraption_All()[0].progress, held);
            R.loaded = true;
            return false;
        }
        // Power off on the first frame after the load (the load destroyed this frame's c.body): a slow world can simulate
        // past the quarter turn, and a powered bearing starts the next.
        if (R.shaft >= 0) {
            c.check("power off", PlotOf(c)->remove(R.shaft));
            R.shaft = -1;
        }
        c.waitingFor("an idle world after the load");
        if (c.t < 1.0 || !WorldIdle()) return false;
        Contents(c, "after the load");
        Look(c);
        return true;
    });
    s.step("stops at the quarter turn", 30.0, [](ScenarioCtx& c) {
        Look(c);
        if (NoDrive()) return true;
        if (Contraption_All()[0].state != kContraptionIdle || c.t < 1.0) return false;
        Landed(c, "stopped");
        Contents(c, "stopped");
        c.keepCapture("the arm set down a quarter turn on");
        return true;
    });
    s.step("save and load after", 90.0, [](ScenarioCtx& c) {
        if (R.loaded) {
            if (!SaveAndLoad(c)) return true;
            R.loaded = false;
            return false;
        }
        c.waitingFor("an idle world after the load");
        if (c.t < 1.0 || !WorldIdle()) return false;
        if (!c.check("one drive after the load", Contraption_All().size() == 1)) return true;
        Landed(c, "loaded");
        Contents(c, "loaded");
        return true;
    });
}
