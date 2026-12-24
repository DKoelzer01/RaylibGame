// contraption/saw-arm (#6060): an arm with saw heads on a bearing turned by a hand crank cuts a circle. Three grown planted
// trees in the circle fall as the heads reach them and their logs and saplings lie in piles; a tree outside the circle and a
// still growing one in it stay. A save and load mid-turn (the felled stay felled, the arm goes on and cuts the rest) and
// after the arm has landed.
#include "scenario.h"
#include "combat.h"
#include "contraption.h"
#include "factory.h"
#include "player.h"
#include "plots.h"
#include "rotationplot.h"
#include "treeplants.h"
#include "trees.h"
#include "world.h"
#include <raymath.h>
namespace {
struct Tree { float angle, radius, growth; uint64_t id = 0; };
struct State {
    uint32_t plotId = 0; Int3 base{}; int bearing = -1, crank = -1, piles0 = 0, felledAtSave = 0; bool loaded = false;
    Tree trees[5] = { { 90, 2.0f, 1.0f }, { 180, 2.0f, 1.0f }, { 270, 2.0f, 1.0f }, { 45, 2.0f, 0.7f }, { 90, 5.0f, 1.0f } };
} R;
constexpr int kCut = 3; // trees[0..2]; [3] is still growing, [4] is outside the circle

Plot* PlotOf(ScenarioCtx& c) { return c.body->plots ? c.body->plots->byId(R.plotId) : nullptr; }
Vector3 At(const Plot& p, float x, float y, float z) { return p.toBody({ x * kCellSize, y * kCellSize, z * kCellSize }); }
void Look(ScenarioCtx& c) {
    const Plot* p = PlotOf(c);
    if (!p) return;
    const Vector3 up = Vector3Normalize(Vector3Subtract(At(*p, 0, 1, 0), At(*p, 0, 0, 0)));
    c.camera(At(*p, R.base.x + 0.5f, R.base.y + 16.0f, R.base.z + 18.0f), At(*p, R.base.x + 0.5f, R.base.y + 1.0f, R.base.z + 0.5f), up);
}
void Trees(ScenarioCtx& c) { // the sandbox has no foliage: the tree system by hand, again after a load
    if (!c.body->trees) c.body->trees = std::make_unique<TreeSystem>(std::dynamic_pointer_cast<const PlanetField>(c.body->field), 1u);
}
bool Felled(ScenarioCtx& c, int i) { return gTreePlants.Find(c.body->netId, R.trees[i].id) == nullptr; }
int Cut(ScenarioCtx& c) { int n = 0; for (int i = 0; i < kCut; ++i) n += Felled(c, i) ? 1 : 0; return n; }
void Spared(ScenarioCtx& c, const char* when) {
    c.check(TextFormat("%s: the growing tree stands", when), !Felled(c, 3));
    c.check(TextFormat("%s: the tree outside the circle stands", when), !Felled(c, 4));
}
bool NoDrive() { return Contraption_All().empty(); }
void Crank(ScenarioCtx& c) { if (R.crank >= 0) Factory::Crank(c.body->id, R.plotId, R.crank); }
bool SaveAndLoad(ScenarioCtx& c) { return c.check("the save", SaveWorld(c.world)) && c.check("the load", LoadWorldSave(c.world), LastLoadError()); }
}
SCENARIO("contraption/saw-arm") {
    s.tags = { "world", "build" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 240.0;
    s.step("bearing, arm, saw heads and trees", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        R = State{};
        Trees(c);
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* p = c.body->plots->plotFor(feet, 0.0f, true);
        R.plotId = p->id;
        R.base = p->cellAt(p->toPlot(feet));
        R.base.x += 14; R.base.y += 3; // (the player is clear of the sweep and of the piles)
        const Int3 b = R.base;
        R.bearing = p->place(RotationPlot_PartAt(PartType::Bearing, b, RotationPlot_OrientFor({ 0, 1, 0 })));
        bool ok = R.bearing >= 0;
        for (int x = 0; x < 6; ++x)
            ok = p->place({ x < 3 ? PartType::Cube : PartType::SawHead, { b.x + x, b.y + 1, b.z }, 0, 1, 3 }) >= 0 && ok;
        if (!c.check("bearing and arm placed", ok)) return true;
        for (int i = 0; i < 5; ++i) {
            Tree& t = R.trees[i];
            const Vector3 at = At(*p, b.x + 0.5f + 2.0f * t.radius * cosf(t.angle * DEG2RAD), (float)b.y, b.z + 0.5f + 2.0f * t.radius * sinf(t.angle * DEG2RAD));
            Vector3 ground{};
            const bool planted = PlantedLocate(*c.field, *c.body->edits, at, t.id, ground)
                && gTreePlants.Add(c.body->netId, { t.id, (int)WoodSpecies::Oak * kTreeClasses + 1, WorldTime() - t.growth * kRegrowTime });
            if (!c.check(TextFormat("tree %d planted", i), planted)) return true;
        }
        Contraption made;
        const char* why = nullptr;
        if (!c.check("the drive takes the arm", Contraption_Assemble(*p, c.body->netId, R.bearing, made, &why), why ? why : "")) return true;
        Look(c);
        return true;
    });
    s.step("the trees stand; no power, nothing falls", 40.0, [](ScenarioCtx& c) {
        Look(c);
        c.waitingFor("the planted trees in their tiles");
        Plant p;
        for (const Tree& t : R.trees) if (!c.body->trees->findPlant(t.id, p)) return false;
        if (c.t < 1.0) return false;
        c.eq("nothing felled at rest", Cut(c), 0);
        R.piles0 = Combat_DroppedPiles();
        Plot* plot = PlotOf(c);
        const Int3 b = R.base;
        c.check("a shaft and a crank behind it",
                plot->place(RotationPlot_PartAt(PartType::Shaft, { b.x, b.y - 1, b.z }, RotationPlot_OrientFor({ 0, 1, 0 }))) >= 0
                    && (R.crank = plot->place(RotationPlot_PartAt(PartType::HandCrank, { b.x, b.y - 2, b.z }, RotationPlot_OrientFor({ 0, 1, 0 })))) >= 0);
        return true;
    });
    s.step("the arm turns and the first tree falls; save and load mid-turn", 90.0, [](ScenarioCtx& c) {
        if (NoDrive()) return true;
        Look(c);
        if (!R.loaded) {
            Crank(c);
            c.waitingFor("the first tree to fall");
            if (Cut(c) == 0) return false;
            R.felledAtSave = Cut(c);
            c.check("mid-turn with trees still to cut", Contraption_All()[0].state == kContraptionTurning && R.felledAtSave < kCut);
            c.keepCapture("a saw arm felling a circle of trees");
            if (!SaveAndLoad(c)) return true;
            R.loaded = true;
            return false;
        }
        Trees(c); // (the load destroyed the frame's c.body before this one)
        Crank(c);
        c.waitingFor("an idle world after the load");
        if (c.t < 1.0 || !WorldIdle()) return false;
        c.check("the felled stay felled", Cut(c) >= R.felledAtSave);
        R.loaded = false;
        return true;
    });
    s.step("the whole circle is cut", 30.0, [](ScenarioCtx& c) {
        Trees(c);
        Look(c);
        Crank(c);
        c.waitingFor(TextFormat("all three (%d)", Cut(c)));
        if (Cut(c) < kCut) return false;
        Spared(c, "turned");
        c.check("logs and saplings lie at the stumps", Combat_DroppedPiles() - R.piles0 >= kCut, TextFormat("%d piles", Combat_DroppedPiles() - R.piles0));
        return true;
    });
    s.step("the crank let go: the arm lands", 30.0, [](ScenarioCtx& c) {
        Look(c);
        if (NoDrive()) return true;
        if (Contraption_All()[0].state != kContraptionIdle || c.t < 1.0) return false;
        c.keepCapture("the arm set down, the stumps and piles around it");
        return true;
    });
    s.step("save and load after", 90.0, [](ScenarioCtx& c) {
        if (!R.loaded) {
            if (!SaveAndLoad(c)) return true;
            R.loaded = true;
            return false;
        }
        Trees(c);
        c.waitingFor("an idle world after the load");
        if (c.t < 1.0 || !WorldIdle()) return false;
        c.eq("still cut", Cut(c), kCut);
        Spared(c, "loaded");
        c.eq("the drive", (double)Contraption_All().size(), 1);
        return true;
    });
}
