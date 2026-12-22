// visual/parts-range (#4857): one wall of the parts shader's patterns, tiled and procedural, seen from 6, 20, 60 and
// 150 m: patterns full, fading, and gone (parts.fs skips them there; farSolid starts at 200 m). Specular and lamp glow
// must hold at every distance. Checks: each material exists and its block is placed.
// Shots: parts_range_6, parts_range_20, parts_range_60, parts_range_150.
#include "scenario.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <string>

namespace {
Plot* plot = nullptr;
const char* const kItems[] = { "stone_brick", "iron_plate", "oak_planks", "brick", "oak_log", "marble_brick", "granite_brick",
                               "glass", "lamp", "white_plaster", "composite_panel", "ice", "coal", "ruby_block" };
constexpr int kCount = (int)(sizeof(kItems) / sizeof(kItems[0]));
constexpr float kMidX = ((kCount - 1) * 1.5f + 1.0f) / 2.0f; // the wall's middle (1 m blocks, 1.5 m apart)

void View(ScenarioCtx& c, float d) { c.camera(plot->toBody({ kMidX, 1.0f + 0.25f * d, d }), plot->toBody({ kMidX, 1.0f, 0.5f }), plot->up); }
}

SCENARIO("visual/parts-range") {
    s.tags = { "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("a wall of patterns", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        for (int k = 0; k < kCount; ++k) {
            const int m = BuildMaterialForItem(kItems[k]);
            c.check(std::string(kItems[k]) + " is a build material", m >= 0);
            if (m < 0) continue;
            for (int y = 0; y < 2; ++y) // 1 m blocks (2 cells)
                c.check(std::string(kItems[k]) + " block placed", plot->place(Part{ PartType::Block, { 3 * k, 2 * y, 0 }, 0, (uint8_t)m }) >= 0);
        }
        View(c, 6.0f);
        return true;
    });
    s.step("6 m", 10.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s for the meshes");
        if (c.t < 1.0) return false;
        c.shot("parts_range_6", 100.0);
        View(c, 20.0f);
        return true;
    });
    s.step("20 m", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("0.5 s at 20 m");
        if (c.t < 0.5) return false;
        c.shot("parts_range_20", 100.0);
        View(c, 60.0f);
        return true;
    });
    s.step("60 m", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("0.5 s at 60 m");
        if (c.t < 0.5) return false;
        c.shot("parts_range_60", 100.0);
        View(c, 150.0f);
        return true;
    });
    s.step("150 m", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("0.5 s at 150 m");
        if (c.t < 0.5) return false;
        c.shot("parts_range_150", 100.0);
        return true;
    });
}
