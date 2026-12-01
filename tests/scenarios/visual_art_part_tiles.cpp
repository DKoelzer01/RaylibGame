// visual/art-part-tiles (#2672 batch H): building shapes on the art models' pixel tiles (resources/textures/parts_tiles.png,
// parts.fs tileSlot): cut stone, iron plate, oak and birch planks (one tile, each in its material's colour), brick and logs,
// with marble last (no tile yet: still procedural). Blocks two high in a row along plot x, in the sandbox by day, seen from
// +z at 4 m and again at 12 m (the mips and the late fade). Checks: each material exists; the shapes are meshed.
// Shots: art_part_tiles (near), art_part_tiles_far.
#include "scenario.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
const char* const kItems[] = { "stone_brick", "iron_plate", "oak_planks", "birch_planks", "brick", "oak_log", "marble_brick" };
constexpr int kCount = 7;
}

SCENARIO("visual/art-part-tiles") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("a wall of seven materials", 15.0, [](ScenarioCtx& c) {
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
            for (int y = 0; y < 2; ++y) // 1 m blocks (2 cells), 1.5 m apart
                c.check(std::string(kItems[k]) + " block placed", plot->place(Part{ PartType::Block, { 3 * k, 2 * y, 0 }, 0, (uint8_t)m }) >= 0);
        }
        c.camera(plot->toBody({ 4.75f, 1.3f, 5.0f }), plot->toBody({ 4.75f, 1.0f, 0.5f }), plot->up);
        return true;
    });
    s.step("near", 10.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s for the meshes");
        if (c.t < 1.0) return false;
        c.shot("art_part_tiles", 100.0);
        c.camera(plot->toBody({ 4.75f, 2.0f, 13.0f }), plot->toBody({ 4.75f, 1.0f, 0.5f }), plot->up);
        return true;
    });
    s.step("far", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("0.5 s far");
        if (c.t < 0.5) return false;
        c.shot("art_part_tiles_far", 100.0);
        return true;
    });
}
