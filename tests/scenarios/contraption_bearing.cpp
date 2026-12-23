// contraption/bearing (#3839 C1b): a kiln mid-smelt and a chest with items on an arm turn on a bearing driven through the
// rotation network by a hand crank. E engages the drive; a crank on a shaft behind it turns the arm at 32 RPM, the crank the
// other way round turns it back, a large cog driving a small one turns it at 64 RPM, with a save and load mid-turn. A second
// bearing on the same crank overloads the network and slows both. Let go of the crank: they settle to the nearest quarter
// turn. The same items and the kiln's progress after every step, under the same part indices.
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
#include <cstring>
namespace {
struct State { uint32_t plotId = 0; Int3 base{}; int bearing = -1, second = -1, kiln = -1, chest = -1, crank = -1; int progress = 0, p0 = 0; double t0 = -1.0; bool loaded = false; } R;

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
void Look(ScenarioCtx& c) { LookFrom(c, 0.5f, 7.0f, 9.0f); }
bool NoDrive() { return Contraption_All().empty(); } // (a failed step before: nothing to index)
const Contraption& Arm() { return Contraption_All()[0]; } // the first bearing: the lower part index
void Crank(ScenarioCtx& c) { if (R.crank >= 0) Factory::Crank(c.body->id, R.plotId, R.crank); }
int Put(ScenarioCtx& c, PartType t, int x, int y, int z, Int3 axis) { return PlotOf(c)->place(RotationPlot_PartAt(t, { R.base.x + x, R.base.y + y, R.base.z + z }, RotationPlot_OrientFor(axis))); }
int Count(const std::vector<std::pair<std::string, int>>& slots, const std::string& item) {
    int n = 0;
    for (const auto& [name, k] : slots) if (name == item) n += k;
    return n;
}
// The machines are on the moving body while it turns, else on the plot.
void Contents(ScenarioCtx& c, const std::string& when) {
    if (!c.check(when + ": a drive", !NoDrive())) return;
    const Contraption& r = Arm();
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
// The bearing's rate over half a second of sim time, once the shaft has had a second to get there. True when measured.
bool Rate(ScenarioCtx& c, const std::string& what, double rpm) { // rpm signed, about the bearing's axis
    Crank(c);
    Look(c);
    if (NoDrive() || c.t < 1.0) { R.t0 = -1.0; return NoDrive(); }
    if (R.t0 < 0.0) { R.t0 = c.t; R.p0 = Arm().progress; return false; }
    const double dt = c.t - R.t0;
    if (dt < 0.5) return false;
    int made = (Arm().progress - R.p0 + kFullTurn) % kFullTurn;
    if (rpm < 0.0) made -= kFullTurn;
    const double deg = made / (kQuarterTurn / 90.0) / dt;
    c.between(what + ": degrees a second", deg, rpm * 6.0 - std::fabs(rpm) * 0.6, rpm * 6.0 + std::fabs(rpm) * 0.6);
    R.t0 = -1.0;
    return true;
}
void Landed(ScenarioCtx& c, const std::string& when) {
    const Plot* p = PlotOf(c);
    c.eq(when + ": idle", Arm().state, kContraptionIdle);
    c.eq(when + ": the kiln is back under its index", (int)p->parts[R.kiln].type, (int)PartType::Kiln);
    c.eq(when + ": and the chest", (int)p->parts[R.chest].type, (int)PartType::Chest);
}
bool SaveAndLoad(ScenarioCtx& c) { return c.check("the save", SaveWorld(c.world)) && c.check("the load", LoadWorldSave(c.world), LastLoadError()); }
}
SCENARIO("contraption/bearing") {
    s.tags = { "world", "build" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 240.0;
    s.step("bearing, kiln and chest", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        R = State{};
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* p = c.body->plots->plotFor(feet, 0.0f, true);
        R.plotId = p->id;
        R.base = p->cellAt(p->toPlot(feet));
        R.base.x += 6; R.base.y += 5; // (clear of the player, with room under it for the drive line)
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
    s.step("E engages the drive; no power, no turn", 30.0, [](ScenarioCtx& c) {
        if (NoDrive()) Aim(c); else Look(c);
        if (c.t < 1.0) return false;
        if (NoDrive()) {
            PlayerInput in; in.press(Act::Use);
            player.flyMode = false; // (Machine_Update aims only on foot)
            Machine_Update(c.world, in);
            player.flyMode = true;
            if (!c.check("E registers the drive", !NoDrive())) return true;
            Contents(c, "before the lift");
            c.check("a shaft and a crank behind it", Put(c, PartType::Shaft, 0, -1, 0, { 0, 1, 0 }) >= 0 && (R.crank = Put(c, PartType::HandCrank, 0, -2, 0, { 0, 1, 0 })) >= 0);
            return false;
        }
        if (c.t < 2.5) return false;
        c.eq("a shaft that stands still is no power", Arm().state, kContraptionIdle);
        return true;
    });
    s.step("32 RPM", 30.0, [](ScenarioCtx& c) {
        if (!Rate(c, "a crank at 32 RPM", 32.0)) return false;
        if (NoDrive()) return true;
        c.eq("turning", Arm().state, kContraptionTurning);
        c.eq("the body carries kiln and chest", (double)Arm().parts.size(), 2);
        c.eq("the kiln's slot on the plot is dead while lifted", (int)PlotOf(c)->parts[R.kiln].type, (int)PartType::Count);
        Contents(c, "turning");
        c.keepCapture("a kiln and chest turning on a bearing at 32 RPM");
        // The crank the other way round.
        PlotOf(c)->remove(R.crank);
        c.check("a reversed crank", (R.crank = Put(c, PartType::HandCrank, 0, -2, 0, { 0, -1, 0 })) >= 0);
        return true;
    });
    s.step("reversed", 30.0, [](ScenarioCtx& c) {
        if (!Rate(c, "reversed", -32.0)) return false;
        if (NoDrive()) return true;
        // A large cog on the crank's shaft drives a small one behind the bearing: twice as fast, the other way again.
        PlotOf(c)->remove(R.crank);
        PlotOf(c)->remove(PlotOf(c)->partAt({ R.base.x, R.base.y - 1, R.base.z }));
        const bool ok = Put(c, PartType::Cogwheel, 0, -1, 0, { 0, 1, 0 }) >= 0 && Put(c, PartType::LargeCogwheel, 1, -1, 1, { 0, 1, 0 }) >= 0;
        c.check("geared up 2:1", ok && (R.crank = Put(c, PartType::HandCrank, 1, -2, 1, { 0, 1, 0 })) >= 0);
        return true;
    });
    s.step("64 RPM", 30.0, [](ScenarioCtx& c) {
        if (!Rate(c, "geared up to 64 RPM", -64.0)) return false;
        c.keepCapture("the same arm at 64 RPM");
        return true;
    });
    s.step("save and load mid-turn", 90.0, [](ScenarioCtx& c) {
        if (NoDrive()) return true;
        if (!R.loaded) {
            Crank(c);
            const int held = Arm().progress;
            if (!SaveAndLoad(c)) return true;
            if (!c.check("one drive after the load", Contraption_All().size() == 1)) return true;
            c.eq("still turning", Arm().state, kContraptionTurning);
            c.eq("at the same angle", Arm().progress, held);
            R.loaded = true;
            return false;
        }
        Crank(c); // (the load destroyed the frame's c.body before this one)
        c.waitingFor("an idle world after the load");
        if (c.t < 1.0 || !WorldIdle()) return false;
        Contents(c, "after the load");
        R.loaded = false;
        return true;
    });
    s.step("still 64 RPM after the load", 30.0, [](ScenarioCtx& c) {
        if (!Rate(c, "after the load", -64.0)) return false;
        if (NoDrive()) return true;
        // A second bearing under the crank, with a block to turn: 384 SU wanted of 256.
        Plot* p = PlotOf(c);
        R.second = Put(c, PartType::Bearing, 1, -3, 1, { 0, -1, 0 });
        c.check("a second bearing with a block", R.second >= 0 && p->place({ PartType::Cube, { R.base.x + 1, R.base.y - 4, R.base.z + 1 }, 0, 0 }) >= 0);
        Contraption two;
        const char* why = nullptr;
        c.check("it assembles", Contraption_Assemble(*p, c.body->netId, R.second, two, &why), why ? why : "");
        return true;
    });
    s.step("overstressed: slower, not stopped", 30.0, [](ScenarioCtx& c) {
        if (!Rate(c, "at two thirds of 64 RPM", -64.0 * 0.666)) return false;
        const RotationView v = Factory::RotationAt(c.body->id, R.plotId, R.bearing);
        c.eq("the network is at 66%", v.speedPercent, 66);
        c.check("and says so", std::strcmp(v.status, "Slowed") == 0, v.status);
        Contents(c, "slowed");
        return true;
    });
    s.step("the crank let go: down on a quarter turn", 30.0, [](ScenarioCtx& c) {
        Look(c);
        if (NoDrive()) return true;
        for (const Contraption& r : Contraption_All()) if (r.state != kContraptionIdle) return false;
        if (c.t < 1.0) return false;
        Landed(c, "stopped");
        Contents(c, "stopped");
        c.keepCapture("the arm set down on a quarter turn");
        return true;
    });
    s.step("save and load after", 90.0, [](ScenarioCtx& c) {
        if (!R.loaded) {
            if (!SaveAndLoad(c)) return true;
            R.loaded = true;
            return false;
        }
        c.waitingFor("an idle world after the load");
        if (c.t < 1.0 || !WorldIdle()) return false;
        if (!c.check("both drives after the load", Contraption_All().size() == 2)) return true;
        Landed(c, "loaded");
        Contents(c, "loaded");
        return true;
    });
}
