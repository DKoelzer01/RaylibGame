// factory/steam-turbine (#5966): a boiler, two water pipes, a steam turbine, a steel shaft and an alternator cabled to an MV
// electrolyzer. The turbine takes its steam through the pipes and turns the steel shaft at 1024 RPM; the alternator makes MV
// for the electrolyzer. An iron shaft in the steel one's place holds the net to 256 RPM, under the alternator's 512: no power.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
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
int boiler = -1, turbine = -1, shaft = -1, alternator = -1, electrolyzer = -1;

int Put(ScenarioCtx& c, PartType t, Int3 at, uint8_t material = 0, int orient = 0) {
    Part p = RotationPlot_PartAt(t, at, orient);
    p.material = material;
    return BuildTool_Place(*c.body, *plot, p, false) ? plot->partAt(at) : -1;
}
void Water() { Factory::AddWater(bodyId, plot->id, boiler, 1000); } // (what doesn't fit is lost)
RotationView View(int part) { return Factory::RotationAt(bodyId, plot->id, part); }
}

SCENARIO("factory/steam-turbine") {
    s.tags = { "factory", "machines" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 120.0;
    s.step("boiler, pipes, turbine, steel shaft, alternator, electrolyzer", 10.0, [](ScenarioCtx& c) {
        if (c.T < 1.0 || !WorldIdle()) return false;
        terrainTool.creative = true;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 6.0f)));
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        bodyId = c.body->id;
        boiler = Put(c, PartType::Boiler, { 0, 0, 0 });
        const bool pipes = Put(c, PartType::Pipe, { 2, 0, 0 }) >= 0 && Put(c, PartType::Pipe, { 3, 0, 0 }) >= 0;
        turbine = Put(c, PartType::SteamTurbine, { 4, 0, 0 });
        shaft = Put(c, PartType::Shaft, { 6, 0, 0 }, 2, RotationPlot_OrientFor({ 1, 0, 0 }));
        alternator = Put(c, PartType::Alternator, { 7, 0, 0 });
        const bool cables = Put(c, PartType::Cable, { 9, 0, 0 }) >= 0 && Put(c, PartType::Cable, { 10, 0, 0 }) >= 0;
        electrolyzer = Put(c, PartType::Electrolyzer, { 11, 0, 0 });
        if (!c.check("all placed", boiler >= 0 && pipes && turbine >= 0 && shaft >= 0 && alternator >= 0 && cables && electrolyzer >= 0)) return true;
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::Insert(bodyId, plot->id, boiler, "coal", 64);
        Factory::Insert(bodyId, plot->id, electrolyzer, "bauxite_dust", 64);
        Water();
        Factory::SetSpeed(10);
        return true;
    });
    s.step("the boiler heats: the turbine reaches 1024 RPM on the steel shaft", 40.0, [](ScenarioCtx& c) {
        Water(); Factory::Sync(c.world);
        const RotationView a = View(alternator);
        static int k = 0;
        static std::string diag;
        const int who[3] = { boiler, turbine, electrolyzer };
        const MachineView v = Factory::View(bodyId, plot->id, who[(k / 20) % 3]);
        if (++k % 20 == 0) diag = TextFormat("%s | part %d: status %d heat %d water %d in %s", diag.substr(diag.size() > 200 ? diag.size() - 200 : 0).c_str(), who[((k - 1) / 20) % 3], (int)v.status, v.heat, v.water, v.input.c_str());
        c.waitingFor(TextFormat("alternator %.1f RPM, limit %s; %s", a.rpm, a.limit, diag.c_str()));
        if (!a.valid || fabsf(a.rpm) < 1023.0f) return false;
        c.near("the alternator turns at 1024", fabsf(a.rpm), 1024.0, 1.0);
        c.check("nothing holds it", std::string(a.limit).empty(), a.limit);
        return true;
    });
    s.step("the electrolyzer makes aluminium from the alternator's MV", 40.0, [](ScenarioCtx& c) {
        Water(); Factory::Sync(c.world);
        Factory::View(bodyId, plot->id, electrolyzer); Factory::WaitTicks(2);
        const MachineView v = Factory::View(bodyId, plot->id, electrolyzer);
        int ingots = 0;
        for (const auto& [item, n] : v.outSlots) if (item == "aluminium_ingot") ingots += n;
        c.waitingFor(TextFormat("aluminium ingots %d", ingots));
        if (ingots == 0) return false;
        c.gt("aluminium ingots", ingots, 0);
        Factory::SetSpeed(1);
        plot->remove(shaft);
        shaft = Put(c, PartType::Shaft, { 6, 0, 0 }, 1, RotationPlot_OrientFor({ 1, 0, 0 }));
        c.check("an iron shaft in its place", shaft >= 0);
        Factory::Sync(c.world);
        return true;
    });
    s.step("an iron shaft holds the net to 256 RPM and the alternator stalls", 20.0, [](ScenarioCtx& c) {
        Water(); Factory::Sync(c.world);
        const RotationView i = View(shaft);
        c.waitingFor(TextFormat("shaft %.1f RPM, limit %s", i.rpm, i.limit));
        if (c.t < 1.0 || !i.valid || !i.limit[0] || fabsf(i.rpm) < 1.0f) return false;
        c.near("held to 256", fabsf(i.rpm), 256.0, 0.01);
        c.check("the iron shaft is named", std::string(i.limit) == "iron shaft", i.limit);
        return true;
    });
}
