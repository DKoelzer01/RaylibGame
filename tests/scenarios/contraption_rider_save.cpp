// contraption/rider-save: a player standing on a gantry carriage rides an 8 m rail turned by a hand crank.
// E on the carriage engages it. The player is teleported onto the carriage top, then the crank is turned;
// the player must stay grounded and on top while sliding, through a save and load mid-ride, and when it comes to rest.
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
struct State { uint32_t plotId = 0; Int3 base{}; int carriage = -1, crank = -1; int progress = 0, held = 0; bool loaded = false, placed = false; } R;

Plot* PlotOf(ScenarioCtx& c) { return c.body->plots ? c.body->plots->byId(R.plotId) : nullptr; }
Vector3 At(const Plot& p, float x, float y, float z) { return p.toBody({ x * kCellSize, y * kCellSize, z * kCellSize }); }
void LookFrom(ScenarioCtx& c, float x, float y, float z, float atX) {
    const Plot* p = PlotOf(c);
    if (!p) return;
    const Vector3 up = Vector3Normalize(Vector3Subtract(At(*p, 0, 1, 0), At(*p, 0, 0, 0)));
    c.camera(At(*p, R.base.x + x, R.base.y + y, R.base.z + z), At(*p, R.base.x + atX, R.base.y + 1.5f, R.base.z + 0.5f), up);
}
void Aim(ScenarioCtx& c) { LookFrom(c, 0.5f, 1.5f, 6.0f, 0.5f); }
bool NoDrive() { return Contraption_All().empty(); }
const Contraption& Ride() { return Contraption_All()[0]; }
void Crank(ScenarioCtx& c) { if (R.crank >= 0) Factory::Crank(c.body->id, R.plotId, R.crank); }
int Put(ScenarioCtx& c, PartType t, int x, int y, int z, Int3 axis) { return PlotOf(c)->place(RotationPlot_PartAt(t, { R.base.x + x, R.base.y + y, R.base.z + z }, RotationPlot_OrientFor(axis))); }
bool SaveAndLoad(ScenarioCtx& c) { return c.check("the save", SaveWorld(c.world)) && c.check("the load", LoadWorldSave(c.world), LastLoadError()); }
// Feet in home-plot coordinates. While Sliding the parts keep their home origins on the moving body
// and Pose() offsets the body, so the moving plot's coordinates are already home-plot coordinates.
Vector3 FeetHome(ScenarioCtx& c) {
    if (!NoDrive() && Ride().state == kContraptionSliding) {
        Planetoid* v = Planetoid::findNet(Ride().vehicleNetId);
        if (v && v->plots && !v->plots->plots.empty()) return v->plots->plots[0]->toPlot(v->toLocalD(player.position));
    }
    const Plot* p = PlotOf(c);
    return p ? p->toPlot(c.body->toLocalD(player.position)) : Vector3{};
}
bool OnTop(ScenarioCtx& c, const std::string& when) {
    const Vector3 feet = FeetHome(c);
    // While Sliding the feet are in home-plot coordinates (the carriage's home cell); at rest the
    // carriage is placed along the rail, so centre on the cell it now occupies.
    int cx = R.base.x;
    if (NoDrive() || Ride().state != kContraptionSliding) {
        if (const Plot* p = PlotOf(c))
            for (int x = 0; x <= kRail; ++x) if (p->partAt({ R.base.x + x, R.base.y + 1, R.base.z }) == R.carriage) cx = R.base.x + x;
    }
    bool ok = true;
    ok = c.between(when + ": feet y on the carriage top", feet.y, (R.base.y + 2) * kCellSize - 0.05, (R.base.y + 2) * kCellSize + 0.15) && ok;
    ok = c.between(when + ": feet x over the carriage", feet.x, (cx + 0.5f) * kCellSize - 0.6f, (cx + 0.5f) * kCellSize + 0.6f) && ok;
    ok = c.between(when + ": feet z over the carriage", feet.z, (R.base.z + 0.5f) * kCellSize - 0.6f, (R.base.z + 0.5f) * kCellSize + 0.6f) && ok;
    return ok;
}
}
SCENARIO("contraption/rider-save") {
    s.tags = { "world", "build" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 180.0;
    s.step("rail, carriage and crank", 30.0, [](ScenarioCtx& c) {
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
        R.crank = Put(c, PartType::HandCrank, -1, 0, 0, { 1, 0, 0 });
        return c.check("carriage and crank placed", R.carriage >= 0 && R.crank >= 0);
    });
    s.step("E engages the carriage; idle before crank", 30.0, [](ScenarioCtx& c) {
        if (NoDrive()) Aim(c);
        if (c.t < 1.0) return false;
        if (NoDrive()) {
            PlayerInput in; in.press(Act::Use);
            player.flyMode = false; // (Machine_Update aims only on foot)
            Machine_Update(c.world, in);
            player.flyMode = true;
            if (!c.check("E registers the carriage", !NoDrive())) return true;
            c.eq("idle before crank", Ride().state, kContraptionIdle);
            return true;
        }
        c.eq("idle before crank", Ride().state, kContraptionIdle);
        return true;
    });
    s.step("player teleported onto the carriage top", 30.0, [](ScenarioCtx& c) {
        if (NoDrive()) return true;
        if (!R.placed) {
            const Plot* p = PlotOf(c);
            if (!p) return true;
            const Vector3 local = p->toBody({ (R.base.x + 0.5f) * kCellSize, (R.base.y + 2.0f) * kCellSize, (R.base.z + 0.5f) * kCellSize });
            player.placeAt(c.world, *c.body, c.body->toWorld(local));
            player.velocity = { 0, 0, 0 };
            player.flyMode = false;
            R.placed = true;
            return false;
        }
        if (c.t < 1.0) return false;
        OnTop(c, "standing on the carriage");
        return true;
    });
    s.step("crank: the player rides on top", 30.0, [](ScenarioCtx& c) {
        Crank(c);
        if (NoDrive() || c.t < 3.0) return NoDrive();
        if (Ride().state != kContraptionSliding) return false;
        c.check("grounded while sliding", player.grounded);
        OnTop(c, "riding");
        // In the home body's plot frame (not the moving plot's), the feet advance with the carriage.
        c.check("the player has moved along the rail", PlotOf(c)->toPlot(c.body->toLocalD(player.position)).x > (R.base.x + 1) * kCellSize);
        return true;
    });
    s.step("save and load mid-ride", 60.0, [](ScenarioCtx& c) {
        if (NoDrive()) return true;
        Crank(c);
        if (!R.loaded) {
            if (Ride().state != kContraptionSliding) return false;
            R.held = Ride().progress;
            if (!SaveAndLoad(c)) return true;
            if (!c.check("one drive after the load", Contraption_All().size() == 1)) return true;
            c.eq("still sliding", Ride().state, kContraptionSliding);
            c.eq("at the same progress", Ride().progress, R.held);
            R.loaded = true;
            return false;
        }
        if (c.t < 1.0) return false;
        c.check("grounded after the load", player.grounded);
        OnTop(c, "after the load");
        return true;
    });
    s.step("crank to idle", 60.0, [](ScenarioCtx& c) {
        Crank(c);
        if (NoDrive()) return true;
        if (Ride().state != kContraptionIdle || c.t < 1.0) return false;
        c.check("grounded at rest", player.grounded);
        OnTop(c, "at rest");
        return true;
    });
}
