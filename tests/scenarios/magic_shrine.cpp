// magic/shrine (#2402): with RAYLIBGAME_MAGIC on, in the sandbox: a shrine is placed on the ground through the build tool
// (its 2 x 3 x 2 cell pillar fits), its ward covers 16 m round it and not 20 m, and a night spent in the ward removes 10
// burden (a synthetic night: the sandbox runs by day).
#include "scenario.h"
#include "buildtool.h"
#include "inventory.h"
#include "magicsight.h"
#include "playersession.h"
#include "plots.h"
#include "shrine.h"
#include "terraintool.h"
#include "world.h"
#include "burden.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
Vector3 ground{}, up{}, east{};
}

SCENARIO("magic/shrine") {
    s.tags = { "magic", "shrine", "build", "factory" }; // "factory": the runner's scenario part that carries the magic ones
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 60.0;
    s.step("a shrine placed on the ground", 15.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        up = c.spawnDirLocal();
        ground = Vector3Scale(up, c.field->radius + c.field->elevation(up) + 0.05f);
        east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
        terrainTool.creative = true;
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        const bool placed = BuildTool_Place(*c.body, *plot, { PartType::Shrine, { 0, 0, 0 }, 0 }, false);
        c.check("the shrine is placed", placed);
        c.check("it is not a machine and costs its own item", !IsMachine(PartType::Shrine) && std::string(PartItem(Part{ PartType::Shrine, { 0, 0, 0 }, 0, 0 })) == "shrine");
        return true;
    });
    s.step("the ward reaches 16 m and no further", 5.0, [](ScenarioCtx& c) {
        const PlotSet& set = *c.body->plots;
        const Vector3 mid = plot->toBody({ 1.0f * kCellSize, 1.5f * kCellSize, 1.0f * kCellSize });
        c.check("in the ward beside it", Shrine_InWard(set, DVec3(mid)));
        c.check("in the ward 14 m off", Shrine_InWard(set, DVec3(plot->toBody({ 14.5f, 0.75f, 0.5f }))));
        c.check("out of the ward 20 m off", !Shrine_InWard(set, DVec3(plot->toBody({ 20.5f, 0.75f, 0.5f }))));
        return true;
    });
    s.step("a night in the ward lifts 10 burden", 5.0, [](ScenarioCtx& c) {
        MagicPlayerState& m = LocalSession().magic;
        m.burden = 50.0f;
        ShrineNight n;
        float cure = 0.0f;
        for (int t = 0; t < 600; ++t) cure += ShrineNight_Step(n, 1.0f, true, true);
        cure += ShrineNight_Step(n, 1.0f, false, true); // dawn
        Burden_Cure(m, cure);
        c.check("10 burden lifted", fabsf(m.burden - 40.0f) < 0.01f, TextFormat("%.1f", m.burden));
        return true;
    });
}
