// contraption/piston (#3839 C1a, #5665): a kiln mid-smelt and a chest with items ride a piston 1 m, driven through the
// rotation network by a hand crank on a shaft at its side. E engages the drive; a still shaft moves nothing; the crank pushes
// the load out, a cube in the path stops it, a save and load happen while it is held, then it finishes and stays out when the
// crank is let go. The crank the other way round draws it back: let go part way it sets down on the nearest cell, cranked
// again it goes home. The same items and the kiln's progress after every step, under the same part indices.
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
struct State { uint32_t plotId = 0; Int3 base{}, side{}; int piston = -1, kiln = -1, chest = -1, shaft = -1, crank = -1, wall = -1; int held = 0, progress = 0; bool loaded = false; } R;

Plot* PlotOf(ScenarioCtx& c) { return c.body->plots ? c.body->plots->byId(R.plotId) : nullptr; }
Vector3 At(const Plot& p, float x, float y, float z) { return p.toBody({ x * kCellSize, y * kCellSize, z * kCellSize }); }
void Crank(ScenarioCtx& c) { if (R.crank >= 0) Factory::Crank(c.body->id, R.plotId, R.crank); }
// A hand crank two cells out on the piston's side, facing so that it extends (1) or retracts (-1).
int PutCrank(ScenarioCtx& c, int way) {
    const Int3 at{ R.base.x + 2 * std::abs(R.side.x), R.base.y + 2 * std::abs(R.side.y), R.base.z + 2 * std::abs(R.side.z) };
    return PlotOf(c)->place(RotationPlot_PartAt(PartType::HandCrank, at, RotationPlot_OrientFor({ way * R.side.x, way * R.side.y, way * R.side.z })));
}
void Look(ScenarioCtx& c) {
    const Plot* p = PlotOf(c);
    if (!p) return;
    const Vector3 up = Vector3Normalize(Vector3Subtract(At(*p, 0, 1, 0), At(*p, 0, 0, 0)));
    c.camera(At(*p, R.base.x + 0.5f, R.base.y + 3.0f, R.base.z + 7.0f), At(*p, R.base.x + 0.5f, R.base.y + 0.5f, R.base.z + 0.5f), up); // (aimed at the piston: clear of the load's path)
}
// The whole stroke in view, once the E press no longer needs the aim.
void Wide(ScenarioCtx& c) {
    const Plot* p = PlotOf(c);
    if (!p) return;
    const Vector3 up = Vector3Normalize(Vector3Subtract(At(*p, 0, 1, 0), At(*p, 0, 0, 0)));
    c.camera(At(*p, R.base.x + 3.0f, R.base.y + 4.0f, R.base.z + 11.0f), At(*p, R.base.x + 3.0f, R.base.y + 0.5f, R.base.z + 0.5f), up);
}
// The body and plot the machines are on now: the moving one while lifted.
bool Where(ScenarioCtx& c, uint64_t& body, uint32_t& plot) {
    if (Contraption_All().size() != 1) return false;
    const Contraption& r = Contraption_All()[0];
    if (r.state == kContraptionIdle) { body = c.body->id; plot = R.plotId; return true; }
    Planetoid* v = Planetoid::findNet(r.vehicleNetId);
    if (!v || !v->plots || v->plots->plots.empty()) return false;
    body = v->id; plot = v->plots->plots[0]->id;
    return true;
}
int Count(const std::vector<std::pair<std::string, int>>& slots, const std::string& item) {
    int n = 0;
    for (const auto& [name, k] : slots) if (name == item) n += k;
    return n;
}
// The chest holds its ingots; the kiln's clay plus what became brick is what went in (one unit may be in the fire).
void Contents(ScenarioCtx& c, const std::string& when) {
    uint64_t body = 0; uint32_t plot = 0;
    if (!c.check(when + ": the machines are somewhere", Where(c, body, plot))) return;
    c.eq(when + ": iron ingots in the chest", Count(Factory::ChestContents(body, plot, R.chest), "iron_ingot"), 40);
    Factory::View(body, plot, R.kiln);
    Factory::WaitTicks(2);
    const MachineView v = Factory::View(body, plot, R.kiln);
    const int clay = Count(v.inSlots, "clay") + Count(v.outSlots, "brick") / 2;
    c.between(when + ": clay plus bricks/2 in the kiln", clay, 39, 40);
    const int done = Count(v.outSlots, "brick") * 1000 + v.progress;
    c.check(when + ": the kiln's work never went back", done >= R.progress, TextFormat("%d < %d", done, R.progress));
    R.progress = done;
}
// The load set down `on` cells from where it was built, with what it held.
void Landed(ScenarioCtx& c, const std::string& when, int on) {
    const Plot* p = PlotOf(c);
    c.eq(when + ": idle", Contraption_All()[0].state, kContraptionIdle);
    c.eq(when + ": the drive's progress", Contraption_All()[0].progress, on * kContraptionUnit);
    c.eq(when + ": the kiln, same index", p->partAt({ R.base.x + 1 + on, R.base.y, R.base.z }), R.kiln);
    c.eq(when + ": the chest, same index", p->partAt({ R.base.x + 3 + on, R.base.y, R.base.z }), R.chest);
    Factory::Sync(c.world);
    Factory::WaitTicks(3);
    Contents(c, when);
}
}
SCENARIO("contraption/piston") {
    s.tags = { "world", "build" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 180.0;
    s.step("piston, kiln and chest", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        R = State{};
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* p = c.body->plots->plotFor(feet, 0.0f, true);
        R.plotId = p->id;
        R.base = p->cellAt(p->toPlot(feet));
        R.base.x += 3; R.base.y += 2; // (clear of the ground)
        const Int3 b = R.base;
        R.piston = p->place({ PartType::Piston, b, (uint8_t)RotationPlot_OrientFor({ 1, 0, 0 }), 0 });
        R.kiln = p->place(RotationPlot_PartAt(PartType::Kiln, { b.x + 1, b.y, b.z }, 0));
        R.chest = p->place(RotationPlot_PartAt(PartType::Chest, { b.x + 3, b.y, b.z }, 0));
        if (!c.check("piston, kiln and chest placed", R.piston >= 0 && R.kiln >= 0 && R.chest >= 0)) return true;
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::Insert(c.body->id, R.plotId, R.chest, "iron_ingot", 40);
        Factory::Insert(c.body->id, R.plotId, R.kiln, "clay", 40);
        Factory::InsertFuel(c.body->id, R.plotId, R.kiln, "coal", 20);
        Factory::WaitTicks(40);
        Look(c);
        return true;
    });
    s.step("E engages the drive; a still shaft is no power", 30.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 1.0) return false;
        if (Contraption_All().empty()) {
            PlayerInput in; in.press(Act::Use);
            player.flyMode = false; // (Machine_Update aims only on foot)
            Machine_Update(c.world, in);
            player.flyMode = true;
            if (!c.check("E registers the drive", Contraption_All().size() == 1)) return true;
            Contents(c, "before the lift");
            // The shaft goes in at the piston's side: the image of its local +x.
            const int* M = Orientation(PlotOf(c)->parts[R.piston].orient);
            R.side = { M[0], M[3], M[6] };
            const Int3 at{ R.base.x + std::abs(R.side.x), R.base.y + std::abs(R.side.y), R.base.z + std::abs(R.side.z) };
            R.shaft = PlotOf(c)->place(RotationPlot_PartAt(PartType::Shaft, at, RotationPlot_OrientFor(R.side)));
            R.crank = PutCrank(c, 1);
            c.check("a shaft and a crank at its side", R.shaft >= 0 && R.crank >= 0);
            return false;
        }
        if (c.t < 2.5) return false;
        c.eq("a shaft that stands still: it stays put", Contraption_All()[0].state, kContraptionIdle);
        return true;
    });
    s.step("the crank pushes", 30.0, [](ScenarioCtx& c) {
        Look(c);
        Crank(c);
        if (Contraption_All().empty()) return true;
        if (Contraption_All()[0].state == kContraptionIdle) return false;
        R.wall = PlotOf(c)->place({ PartType::Cube, { R.base.x + 6, R.base.y, R.base.z }, 0, 0 }); // one cell short of the stroke
        c.check("a cube in the path", R.wall >= 0);
        c.eq("the kiln's slot on the plot is dead while lifted", (int)PlotOf(c)->parts[R.kiln].type, (int)PartType::Count);
        return true;
    });
    s.step("held by the cube", 30.0, [](ScenarioCtx& c) {
        Wide(c);
        Crank(c);
        if (c.t < 4.0) return false;
        const Contraption& r = Contraption_All()[0];
        c.eq("still moving, held", r.state, kContraptionExtending);
        c.between("held one cell out", r.progress, 1, kContraptionUnit);
        c.eq("the body carries kiln and chest", (double)r.parts.size(), 2);
        const RotationView v = Factory::RotationAt(c.body->id, R.plotId, R.piston);
        c.near("the shaft turns at the crank's 32 RPM", std::fabs(v.rpm), 32.0, 0.01);
        c.eq("4 SU per RPM", v.demand, 128);
        R.held = r.progress;
        Contents(c, "held");
        c.keepCapture("a moving kiln and chest, held by a cube");
        return true;
    });
    s.step("save and load while held", 90.0, [](ScenarioCtx& c) {
        if (!R.loaded) {
            Crank(c);
            if (!c.check("the save", SaveWorld(c.world))) return true;
            if (!c.check("the load", LoadWorldSave(c.world), LastLoadError())) return true;
            R.loaded = true;
            return false;
        }
        Crank(c); // (the load destroyed the frame's c.body before this one)
        c.waitingFor("an idle world after the load");
        if (c.t < 1.0 || !WorldIdle()) return false;
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        if (!c.check("one drive after the load", Contraption_All().size() == 1)) return true;
        c.eq("still extending", Contraption_All()[0].state, kContraptionExtending);
        c.eq("at the same progress", Contraption_All()[0].progress, R.held);
        Contents(c, "after the load");
        c.check("the cube goes", PlotOf(c)->remove(R.wall));
        Wide(c);
        return true;
    });
    s.step("finishes the stroke", 30.0, [](ScenarioCtx& c) {
        Wide(c);
        Crank(c);
        if (Contraption_All()[0].state != kContraptionIdle || c.t < 1.0) return false;
        Landed(c, "out", 2);
        return true;
    });
    s.step("the crank let go: it stays out", 30.0, [](ScenarioCtx& c) {
        Wide(c);
        if (c.t < 2.0) return false;
        c.eq("still idle", Contraption_All()[0].state, kContraptionIdle);
        c.eq("still out", Contraption_All()[0].progress, kPistonStroke);
        PlotOf(c)->remove(R.crank);
        c.check("a reversed crank", (R.crank = PutCrank(c, -1)) >= 0);
        return true;
    });
    s.step("drawn back, let go part way", 30.0, [](ScenarioCtx& c) {
        Wide(c);
        const Contraption& r = Contraption_All()[0];
        if (R.held != 0) { // cranking until past a quarter of the way back
            if (r.state == kContraptionIdle || r.progress > 1500) { Crank(c); return false; }
            c.eq("retracting", r.state, kContraptionRetracting);
            R.held = 0;
            return false;
        }
        if (r.state != kContraptionIdle) return false;
        Landed(c, "let go part way", 1);
        return true;
    });
    s.step("drawn home", 30.0, [](ScenarioCtx& c) {
        Wide(c);
        Crank(c);
        if (Contraption_All()[0].state != kContraptionIdle || Contraption_All()[0].progress != 0) return false;
        Landed(c, "home", 0);
        return true;
    });
}
