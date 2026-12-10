// visual/art-pixel (#2550): pixel-art tiles stay crisp. A .glb texture whose sampler asks magFilter NEAREST (Blender's
// "Closest") is magnified nearest by ArtDraw, so its texels keep hard edges up close; the same texture without a sampler
// is linear and blends from texel to texel. The scenario writes a 1 m cube with an 8 x 8 one-pixel red-and-blue checker
// (12.5 cm texels) twice, with and without NEAREST, and looks at one face from 0.6 m by day (a texel ~100 px on screen).
// Check: the share of blended pixels (neither red nor blue: red / (red + blue) between 0.35 and 0.65) in a box on the
// face is small with NEAREST and large without it, the second half proving the check can see a blur.
#include "artdraw.h"
#include "artmodel.h"
#include "art_test_glb.h"
#include "scenario.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <string>

namespace {
std::shared_ptr<const art::ArtModel> model;
Vector3 up{}, east{}, north{}, centre{}; // body-local: the cube's centre and its axes

// Share of blended pixels in a (2r+1)-pixel box: red / (red + blue) between 0.35 and 0.65.
double BlendedShare(Vector2 at, int r) {
    Image im = LoadImageFromScreen();
    const Color* px = (const Color*)im.data;
    int n = 0, mixed = 0;
    for (int y = (int)at.y - r; y <= (int)at.y + r; ++y)
        for (int x = (int)at.x - r; x <= (int)at.x + r; ++x) {
            if (x < 0 || y < 0 || x >= im.width || y >= im.height) continue;
            const Color c = px[y * im.width + x];
            const double q = (c.r + c.b) > 0 ? (double)c.r / (c.r + c.b) : 0.5;
            ++n;
            mixed += q > 0.35 && q < 0.65;
        }
    UnloadImage(im);
    return n ? (double)mixed / n : 1.0;
}

void Look(ScenarioCtx& c) {
    // Straight at the cube's north face (model +Z) from 0.6 m off it.
    c.camera(Vector3Add(centre, Vector3Scale(north, 1.1f)), centre, up);
}

void Place(ScenarioCtx& c, const char* sampler, const char* name) {
    std::string err;
    model = art::LoadArtModel(WriteCubeGlb(Scenario_RunDir() + "/" + name, sampler, 1), &err);
    if (!model) { c.fail(std::string("the cube did not load: ") + err); return; }
    c.world.onSubmitModels = [&w = c.world, b = c.body] {
        const Matrix basis = { east.x, up.x, north.x, 0, east.y, up.y, north.y, 0, east.z, up.z, north.z, 0, 0, 0, 0, 1 };
        ArtDraw_Submit(model, MatrixMultiply(basis, b->localModel(DVec3{ centre.x, centre.y, centre.z }, w.renderOrigin)));
    };
}
}

SCENARIO("visual/art-pixel") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("a pixel-art cube (sampler NEAREST)", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 e0 = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(e0, 6.0f)));
        up = at;
        east = e0;
        north = Vector3CrossProduct(east, up);
        centre = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 1.5f);
        Place(c, "{\"magFilter\":9728,\"minFilter\":9987}", "pixel_nearest.glb");
        Look(c);
        return true;
    });
    s.step("nearest: texel edges stay hard", 10.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 1.0) return false;
        c.gt("art instances drawn", ArtDraw_LastCount(), 0.5);
        c.check("the loader marked the image nearest", model && !model->images.empty() && model->images[0].nearest);
        const double share = BlendedShare(GetWorldToScreen(c.body->toWorld(centre), c.world.camera), 60);
        c.lt("blended pixels on the face, NEAREST", share, 0.12);
        c.shot("art_pixel_nearest", 100.0);
        Place(c, "{}", "pixel_linear.glb");
        return true;
    });
    s.step("linear (no sampler): the texels blend", 10.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 1.0) return false;
        const double share = BlendedShare(GetWorldToScreen(c.body->toWorld(centre), c.world.camera), 60);
        c.gt("blended pixels on the face, linear", share, 0.25);
        c.shot("art_pixel_linear", 100.0);
        c.world.onSubmitModels = nullptr;
        model.reset();
        return true;
    });
}
