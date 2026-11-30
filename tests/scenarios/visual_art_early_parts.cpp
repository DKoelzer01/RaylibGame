// visual/art-early-parts (#2672 batch B): early-game parts drawn by their .glb models (models.txt "part:<item>") in place of
// their code boxes: the campfire, electric furnace, kiln, chest, cauldron, distillery, bed, fence, ladder, snare, millstone,
// torch and the four claim banners (three placed: a team holds three claims; the titanium one is only loaded).
// In the sandbox by day, in a row 1.5 m apart (cells 0, 3, ... 45 along x: 0 to 22.5 m), seen from the front (+z), above.
// Checks: each model loads, the plot mesh leaves their cells out, the art pass draws each view's (culled: 4, 3, 4, 4).
// Shots: art_early_parts (the first four), art_early_parts2 (the cauldron, distillery, bed), art_early_parts3 (fence, ladder, snare, millstone),
// art_early_parts4 (torch, banners), art_early_torch (the torch close: its code-drawn core on the model's head).
#include "scenario.h"
#include "artdraw.h"
#include "artregistry.h"
#include "buildtool.h"
#include "machinemodels.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
struct Piece { PartType type; const char* id; };
const Piece kPieces[] = { { PartType::Campfire, "part:campfire" }, { PartType::Furnace, "part:electric_furnace" },
                          { PartType::Kiln, "part:kiln" }, { PartType::Chest, "part:chest" }, { PartType::Cauldron, "part:cauldron" },
                          { PartType::Distillery, "part:distillery" }, { PartType::Bed, "part:bed" }, { PartType::Fence, "part:fence" },
                          { PartType::Ladder, "part:ladder" }, { PartType::Snare, "part:snare" }, { PartType::Millstone, "part:millstone" },
                          { PartType::Torch, "part:torch" }, { PartType::ClaimBanner, "part:claim_banner" },
                          { PartType::ClaimBanner2, "part:bronze_claim_banner" }, { PartType::ClaimBanner3, "part:steel_claim_banner" },
                          { PartType::ClaimBanner4, "part:titanium_claim_banner" } };
}

SCENARIO("visual/art-early-parts") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("a campfire, a furnace, a kiln and a chest", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        int x = 0;
        for (const Piece& pc : kPieces) {
            if (pc.type == PartType::ClaimBanner4) continue; // a team holds 3 claims here: its model is only checked to load
            c.check(std::string(pc.id) + " placed", BuildTool_Place(*c.body, *plot, { pc.type, { x, 0, 0 }, 0, 0 }, false));
            x += 3;
        }
        // (#2685) a second kiln turned 90 degrees: its smoke must come out of its model's chimney
        c.check("a turned kiln placed", BuildTool_Place(*c.body, *plot, { PartType::Kiln, { 51, 0, 0 }, (uint8_t)RotateOrientation(0, 1), 0 }, false));
        c.camera(plot->toBody({ 2.0f, 2.4f, 6.0f }), plot->toBody({ 2.0f, 0.5f, 0.5f }), plot->up); // (the row runs right to left from here: the campfire at the right)
        return true;
    });
    s.step("the models load and swap in", 20.0, [](ScenarioCtx& c) {
        for (const Piece& pc : kPieces)
            if (!art::ArtModelFor(pc.id)) { c.waitingFor(std::string(pc.id) + " to load"); return false; }
        c.waitingFor("the first four drawn (art instances in view " + std::to_string(ArtDraw_LastCount()) + ")");
        if (ArtDraw_LastCount() < 4 || c.t < 1.0) return false;
        for (const Piece& pc : kPieces)
            c.check(std::string("the plot mesh skips ") + pc.id, gPartArtModel && gPartArtModel(pc.type));
        c.gt("art instances in the first view", ArtDraw_LastCount(), 3.5);
        c.shot("art_early_parts", 100.0);
        c.camera(plot->toBody({ 8.0f, 2.6f, 6.5f }), plot->toBody({ 8.0f, 0.5f, 1.0f }), plot->up);
        return true;
    });
    s.step("the cauldron, distillery and bed", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("the cauldron, distillery and bed drawn (art instances in view " + std::to_string(ArtDraw_LastCount()) + ")");
        if (ArtDraw_LastCount() < 3 || c.t < 0.5) return false;
        c.shot("art_early_parts2", 100.0);
        c.camera(plot->toBody({ 11.5f, 2.3f, 6.0f }), plot->toBody({ 12.6f, 0.4f, 0.5f }), plot->up);
        return true;
    });
    s.step("the fence, ladder, snare and millstone", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("the fence, ladder, snare and millstone drawn (art instances in view " + std::to_string(ArtDraw_LastCount()) + ")");
        if (ArtDraw_LastCount() < 4 || c.t < 0.5) return false;
        c.shot("art_early_parts3", 100.0);
        c.camera(plot->toBody({ 19.5f, 2.8f, 7.0f }), plot->toBody({ 19.5f, 1.0f, 0.5f }), plot->up);
        return true;
    });
    s.step("the torch and the four claim banners", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("the torch and banners drawn (art instances in view " + std::to_string(ArtDraw_LastCount()) + ")");
        if (ArtDraw_LastCount() < 4 || c.t < 0.5) return false;
        c.shot("art_early_parts4", 100.0);
        c.camera(plot->toBody({ 16.9f, 0.95f, 1.2f }), plot->toBody({ 16.55f, 0.45f, 0.05f }), plot->up); // the torch, close: its core glows on the head
        return true;
    });
    s.step("the torch close up", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("0.5 s at the torch");
        if (c.t < 0.5) return false;
        c.shot("art_early_torch", 100.0);
        c.camera(plot->toBody({ 27.5f, 3.2f, 3.5f }), plot->toBody({ 26.0f, 0.6f, 0.5f }), plot->up);
        return true;
    });
    // (#2685) The turned kiln's smoke point: behind the model's front and to its left, as the chimney the model carries
    // (0.3 m back, 0.3 m left of the floor centre, along the part's own front F and right R = (F.z, 0, -F.x)).
    s.step("a turned kiln smokes from its chimney", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("0.5 s at the turned kiln");
        if (c.t < 0.5) return false;
        int i = -1;
        for (size_t k = 0; k < plot->parts.size(); ++k)
            if (plot->parts[k].type == PartType::Kiln && plot->parts[k].orient != 0) i = (int)k;
        c.check("the turned kiln is found", i >= 0);
        if (i < 0) return true;        const int* m = Orientation(plot->parts[i].orient);
        const Vector3 F = Vector3Normalize({ (float)m[2], 0.0f, (float)m[8] }), R = { F.z, 0.0f, -F.x };
        c.check("the kiln is turned off +z", fabsf(F.z) < 0.5f);
        Vector3 smoke[4];
        const int n = Machine_SmokePoints(*plot, (size_t)i, smoke, 4);
        c.check("one smoke point", n == 1);
        if (n != 1) return true;
        int x0 = 1 << 20, x1 = -(1 << 20), z0 = 1 << 20, z1 = -(1 << 20); // its footprint's cells, wherever the turn put them
        for (int x = 45; x <= 57; ++x)
            for (int z = -6; z <= 6; ++z)
                if (plot->partAt({ x, 0, z }) == i) { x0 = std::min(x0, x); x1 = std::max(x1, x); z0 = std::min(z0, z); z1 = std::max(z1, z); }
        const Vector3 at = plot->toPlot(smoke[0]), centre = { (x0 + x1 + 1) * 0.25f, 0.0f, (z0 + z1 + 1) * 0.25f }; // its floor centre (0.5 m cells)
        const Vector3 off = { at.x - centre.x, 0.0f, at.z - centre.z };
        c.near("smoke along the front (m)", Vector3DotProduct(off, F), -0.3, 0.02);
        c.near("smoke along the right (m)", Vector3DotProduct(off, R), -0.3, 0.02);
        c.shot("art_early_kiln_turned", 100.0);
        return true;
    });
}
