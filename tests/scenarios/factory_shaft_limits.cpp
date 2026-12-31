// factory/shaft-limits (#5636, #5966): gear trains from a hand crank (32 RPM) up x2 stages: wood and iron three stages to
// 256 RPM, steel five to 1024. Wood stops at 128, so its whole net runs at half speed and the gauge line names the part;
// iron runs at 256 and steel at 1024. A wooden shaft on the end of the iron train holds that one back, an iron shaft the
// steel one. An iron or steel part is paid for with its own item.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "inventory.h"
#include "plots.h"
#include "rotationplot.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <string>

namespace {
Plot* plot = nullptr;
uint64_t bodyId = 0;
struct Train { int x = 0, stages = 3, crank = -1, fast = -1; };
Train wood{ 0 }, iron{ 8 }, steel{ 16, 5 };

bool Place(ScenarioCtx& c, PartType t, Int3 at, uint8_t material, bool charge = false) {
    Part p = RotationPlot_PartAt(t, at, 0); // every part on the z axis
    p.material = material;
    return BuildTool_Place(*c.body, *plot, p, charge);
}
// The crank, then per stage a large cog on the line and a small one diagonal to it (twice as fast), the next large cog on
// the small one's shaft.
bool Build(ScenarioCtx& c, Train& t, uint8_t material) {
    bool ok = Place(c, PartType::HandCrank, { t.x, 0, 0 }, 0);
    for (int k = 0; k < t.stages; ++k)
        ok = ok && Place(c, PartType::LargeCogwheel, { t.x + k, k, k + 1 }, material) && Place(c, PartType::Cogwheel, { t.x + k + 1, k + 1, k + 1 }, material);
    t.crank = plot->partAt({ t.x, 0, 0 });
    t.fast = plot->partAt({ t.x + t.stages, t.stages, t.stages });
    return ok;
}
void Crank() { for (const Train* t : { &wood, &iron, &steel }) Factory::Crank(bodyId, plot->id, t->crank); }
RotationView View(int part) { return Factory::RotationAt(bodyId, plot->id, part); }
}

SCENARIO("factory/shaft-limits") {
    s.tags = { "factory", "machines" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_FACTORY_LOCKSTEP", "1" } };
    s.timeout = 90.0;
    s.step("wooden and iron gear trains to 256 RPM, a steel one to 1024", 10.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        terrainTool.creative = true;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 6.0f)));
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        bodyId = c.body->id;
        if (!c.check("all trains placed", Build(c, wood, 0) && Build(c, iron, 1) && Build(c, steel, 2))) return true;
        Factory::Sync(c.world);
        return true;
    });
    s.step("cranked: wood holds at 128, iron reaches 256", 20.0, [](ScenarioCtx& c) {
        Crank(); Factory::Sync(c.world);
        const RotationView w = View(wood.fast), i = View(iron.fast);
        c.waitingFor(TextFormat("wood %.1f RPM, iron %.1f RPM", w.rpm, i.rpm));
        if (c.t < 1.0 || !w.valid || !i.valid || fabsf(w.rpm) < 1.0f || fabsf(i.rpm) < 1.0f) return false;
        const RotationView wc = View(wood.crank), ic = View(iron.crank);
        if (fabsf(wc.rpm) < 1.0f || fabsf(ic.rpm) < 1.0f) return false; // (a crank that lapsed between two reads)
        c.near("the wooden train's last cog turns at its limit", fabsf(w.rpm), 128.0, 0.01);
        c.near("so its crank turns at half speed", fabsf(wc.rpm), 16.0, 0.01);
        c.check("the wooden cogwheel is named", std::string(w.limit) == "wooden cogwheel", w.limit);
        c.eq("running at 50%", w.speedPercent, 50);
        c.near("the iron train's last cog turns at 256", fabsf(i.rpm), 256.0, 0.01);
        c.near("its crank at 32", fabsf(ic.rpm), 32.0, 0.01);
        c.check("nothing holds the iron train", std::string(i.limit).empty(), i.limit);
        if (!c.check("a wooden shaft on the iron train's end", Place(c, PartType::Shaft, { iron.x + 3, 3, 4 }, 0))) return true;
        Factory::Sync(c.world);
        return true;
    });
    s.step("one wooden shaft holds the iron train to 128", 20.0, [](ScenarioCtx& c) {
        Crank(); Factory::Sync(c.world);
        const RotationView i = View(iron.fast);
        c.waitingFor(TextFormat("iron %.1f RPM, limit %s", i.rpm, i.limit));
        if (c.t < 1.0 || !i.valid || fabsf(i.rpm) < 1.0f || !i.limit[0]) return false;
        c.near("held to 128", fabsf(i.rpm), 128.0, 0.01);
        c.check("the wooden shaft is named", std::string(i.limit) == "wooden shaft", i.limit);
        return true;
    });
    s.step("steel reaches 1024, then an iron shaft holds it", 20.0, [](ScenarioCtx& c) {
        Crank(); Factory::Sync(c.world);
        const RotationView i = View(steel.fast), ic = View(steel.crank);
        c.waitingFor(TextFormat("steel %.1f RPM", i.rpm));
        if (c.t < 1.0 || !i.valid || fabsf(i.rpm) < 1.0f || fabsf(ic.rpm) < 1.0f) return false;
        c.near("the steel train's last cog turns at 1024", fabsf(i.rpm), 1024.0, 0.01);
        c.near("its crank at 32", fabsf(ic.rpm), 32.0, 0.01);
        c.check("nothing holds the steel train", std::string(i.limit).empty(), i.limit);
        if (!c.check("an iron shaft on the steel train's end", Place(c, PartType::Shaft, { steel.x + 5, 5, 6 }, 1))) return true;
        Factory::Sync(c.world);
        return true;
    });
    s.step("one iron shaft holds the steel train to 256", 20.0, [](ScenarioCtx& c) {
        Crank(); Factory::Sync(c.world);
        const RotationView i = View(steel.fast);
        c.waitingFor(TextFormat("steel %.1f RPM, limit %s", i.rpm, i.limit));
        if (c.t < 1.0 || !i.valid || fabsf(i.rpm) < 1.0f || !i.limit[0]) return false;
        c.near("held to 256", fabsf(i.rpm), 256.0, 0.01);
        c.check("the iron shaft is named", std::string(i.limit) == "iron shaft", i.limit);
        return true;
    });
    s.step("iron and steel shafts are paid for with their own items", 5.0, [](ScenarioCtx& c) {
        terrainTool.creative = false;
        inventory.add("iron_shaft", 2);
        inventory.add("steel_shaft", 2);
        inventory.add("shaft", 2);
        const int ironBefore = inventory.count("iron_shaft"), steelBefore = inventory.count("steel_shaft"), woodBefore = inventory.count("shaft");
        const bool placed = Place(c, PartType::Shaft, { 28, 0, 0 }, 1, true) && Place(c, PartType::Shaft, { 30, 0, 0 }, 2, true);
        terrainTool.creative = true;
        c.check("placed", placed);
        c.eq("one iron shaft spent", inventory.count("iron_shaft"), ironBefore - 1);
        c.eq("one steel shaft spent", inventory.count("steel_shaft"), steelBefore - 1);
        c.eq("no wooden one", inventory.count("shaft"), woodBefore);
        const int ironPart = plot->partAt({ 28, 0, 0 }), steelPart = plot->partAt({ 30, 0, 0 });
        c.check("it stays iron on the plot", ironPart >= 0 && IsIronPart(plot->parts[ironPart]));
        c.check("it stays steel on the plot", steelPart >= 0 && IsSteelPart(plot->parts[steelPart]));
        return true;
    });
}
