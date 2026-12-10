// world/micro-gallery (#3405 microblocks): a wall of cubes (x 0..7, y 0..3) and the stamps of micro_stamps.txt on its
// +z front face (bits 16..31 are z cell 1, the plane in front of the wall), plus a stair of single-material steps
// floating beyond the wall's end. Checks: every part and every stamp box applies, the micro meshes upload with nothing
// left dirty. Shots: micro_gallery, micro_gallery_close, micro_gallery_30m, micro_gallery_60m, micro_gallery_110m,
// micro_gallery_150m.
#include "scenario.h"
#include "plots.h"
#include "terraintool.h"
#include "microstamp.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;

// The eye D metres from the wall's middle (plot-local (2, 1, 0.5) m), out along +z and lifted so the ground stays below the view.
void PullBack(ScenarioCtx& c, float D) {
    c.camera(plot->toBody({ 2.0f, 1.0f + 0.4f * D, 0.5f + 0.92f * D }), plot->toBody({ 2.0f, 1.0f, 0.5f }), plot->up);
}
}

SCENARIO("world/micro-gallery") {
    s.tags = { "visual", "micro" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 150.0;
    s.needsRender = true;
    s.step("place the wall and the stamps", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        // The wall: 8 x 4 cubes, material 1, in the plot's x-y plane at z = 0.
        for (int y = 0; y <= 3; ++y)
            for (int x = 0; x <= 7; ++x)
                c.check("placed", plot->place(Part{ PartType::Cube, { x, y, 0 }, 0, 1 }) >= 0);
        // Cell (cx,cy,cz) holds bits cx*16 .. cx*16+15; the wall's front face is the plane z = 1 cell = bit 16.
        MicroStamps_Load();
        auto stamp = [&](const std::string& name, Int3 o, uint8_t material) {
            const MicroStamp* s = MicroStamps_Find(name);
            c.check("stamp found", s != nullptr, name);
            if (!s) return;
            for (const MicroStampBox& b : s->boxes)
                c.check("stamp box applied",
                        plot->microApply(MicroEdit{ { o.x + b.lo[0], o.y + b.lo[1], o.z + b.lo[2] },
                                                   { o.x + b.hi[0], o.y + b.hi[1], o.z + b.hi[2] }, material }).ok,
                        name);
        };
        stamp("shutter", { 16, 16 + 16, 16 }, 3);
        stamp("shutter", { 80, 32, 16 }, 3);
        stamp("sill", { 16, 14, 16 }, 5);
        stamp("sill", { 80, 14, 16 }, 5);
        stamp("corbel", { 48, 48, 16 }, 2);
        stamp("corbel", { 112, 48, 16 }, 2);
        stamp("board", { 112, 16, 16 }, 4);
        // The stair: 8 single-material steps, each 2 x 2 x 4 bits, past x bit 128 (beyond the wall's cells 0..7).
        for (int i = 0; i < 8; ++i)
            c.check("stair step applied",
                    plot->microApply(MicroEdit{ { 128 + i * 2, 16 + i * 2, 16 }, { 130 + i * 2, 18 + i * 2, 20 }, 6 }).ok);
        c.check("some bits in the plot", !plot->micro.empty());
        c.camera(plot->toBody({ 2.0f, 1.0f, 3.4f }), plot->toBody({ 2.0f, 1.0f, 0.5f }), plot->up);
        return true;
    });
    s.step("the micro meshes upload", 25.0, [](ScenarioCtx& c) {
        c.waitingFor("the micro meshes built and drawn");
        const int tri = plot->microTriangles();
        if (tri <= 0 || c.t < 1.0) return false;
        c.check("microTriangles in range", tri >= 100 && tri < 20000, std::to_string(tri));
        c.check("nothing dirty", plot->microDirty.empty());
        c.shot("micro_gallery", 100.0);
        c.camera(plot->toBody({ 1.2f, 1.1f, 1.6f }), plot->toBody({ 1.0f, 1.0f, 0.5f }), plot->up);
        return true;
    });
    s.step("close up", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("0.5 s for the camera");
        if (c.t < 0.5) return false;
        c.shot("micro_gallery_close", 100.0);
        PullBack(c, 30.0f);
        return true;
    });
    s.step("pull back 30 m", 10.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s at the new distance");
        if (c.t < 1.0) return false;
        c.check("near LOD at 30 m", Plot::MicroLodFor(30.0f) == 0);
        c.check("near mesh built", plot->microTriangles() > 0, std::to_string(plot->microTriangles()));
        c.shot("micro_gallery_30m", 100.0);
        PullBack(c, 60.0f);
        return true;
    });
    s.step("pull back 60 m", 10.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s at the new distance");
        if (c.t < 1.0) return false;
        c.check("far LOD at 60 m", Plot::MicroLodFor(60.0f) == 1);
        c.check("far mesh built", plot->microFarTriangles() > 0, std::to_string(plot->microFarTriangles()));
        c.check("far mesh is smaller", plot->microFarTriangles() < plot->microTriangles());
        c.shot("micro_gallery_60m", 100.0);
        PullBack(c, 110.0f);
        return true;
    });
    s.step("pull back 110 m", 10.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s at the new distance");
        if (c.t < 1.0) return false;
        c.check("far LOD at 110 m", Plot::MicroLodFor(110.0f) == 1);
        c.shot("micro_gallery_110m", 100.0);
        PullBack(c, 150.0f);
        return true;
    });
    s.step("pull back 150 m", 10.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s at the new distance");
        if (c.t < 1.0) return false;
        c.check("no micro mesh at 150 m", Plot::MicroLodFor(150.0f) == 2);
        c.shot("micro_gallery_150m", 100.0);
        return true;
    });
}
