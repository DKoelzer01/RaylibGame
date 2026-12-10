// visual/art-viewmodel (#2511): ArtDraw_DrawNow, the immediate draw the first-person viewmodel uses (it draws under its
// own camera after the main pass, out of the ArtDraw_Submit queue's reach). The scenario draws the checker cube
// (art_test_glb.h) at once under the current camera, 1.5 m ahead, from the end of the main pass (onDraw3D). Beside it, a
// reference square in the checker's red, coloured the way the viewmodel's code-drawn boxes are (viewmodel.cpp Box: colour
// x light x (0.55 + 0.45 n.L)). Checks: it drew; both checker colours show (textured); the cube's red matches the
// reference's at two light levels (the art model lit as the hand's boxes); the caller's culling state survives the call.
#include "artdraw.h"
#include "artmodel.h"
#include "art_test_glb.h"
#include "scenario.h"
#include "world.h"
#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <string>
#include <vector>

extern "C" { typedef unsigned char (*PfnIsEnabledVm)(unsigned int); extern PfnIsEnabledVm glad_glIsEnabled; }

namespace {
std::shared_ptr<const art::ArtModel> model;
float light = 0.8f;
int drawn = 0;
bool cullStayedOff = true;
Vector3 artAt{}, refAt{};          // render space, this frame: the cube's and the reference's centres
std::function<void()> gameDraw3D; // the game's own onDraw3D, still called first
const Color kRed = { 220, 30, 30, 255 }; // the checker's red texel (visual_art_model.cpp)

// The colour of the red-dominant pixels in a (2r+1)-pixel box (r, g, b: the 90th percentile of each), and the red and
// blue shares. A percentile, not the mean: the 8-pixel checker is magnified with bilinear filtering, so part of each red
// square is a blend toward blue that a mean would count.
void Sample(const Image& im, Vector2 at, int r, double rgb[3], double& red, double& blue) {
    const Color* px = (const Color*)im.data;
    std::vector<int> ch[3];
    int n = 0, nb = 0;
    for (int y = (int)at.y - r; y <= (int)at.y + r; ++y)
        for (int x = (int)at.x - r; x <= (int)at.x + r; ++x) {
            if (x < 0 || y < 0 || x >= im.width || y >= im.height) continue;
            const Color c = px[y * im.width + x];
            ++n;
            if (c.b > c.r + 15 && c.b > c.g) ++nb;
            if (!(c.r > c.b + 15 && c.r > c.g + 15)) continue;
            ch[0].push_back(c.r); ch[1].push_back(c.g); ch[2].push_back(c.b);
        }
    for (int k = 0; k < 3; ++k) {
        if (ch[k].empty()) { rgb[k] = 0.0; continue; }
        const size_t i = ch[k].size() * 9 / 10;
        std::nth_element(ch[k].begin(), ch[k].begin() + i, ch[k].end());
        rgb[k] = ch[k][i];
    }
    red = n ? (double)ch[0].size() / n : 0.0; blue = n ? (double)nb / n : 0.0;
}

void Look(ScenarioCtx& c) {
    // Over open ground, looking down at it a little: the two cubes in the screen's middle.
    const Vector3 up = c.spawnDirLocal(), at = Vector3Scale(up, c.field->radius + c.field->elevation(up) + 1.7f);
    const Vector3 side = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
    c.camera(at, Vector3Add(Vector3Add(at, Vector3Scale(Vector3CrossProduct(up, side), 5.0f)), Vector3Scale(up, -1.0f)), up);
}

// Both colour checks at the current light: the cube's red against the reference's.
void Compare(ScenarioCtx& c, const char* tag) {
    Image im = LoadImageFromScreen();
    const Camera3D& cam = c.world.camera;
    double art[3], ref[3], red, blue, r2, b2;
    Sample(im, GetWorldToScreen(artAt, cam), 20, art, red, blue);
    Sample(im, GetWorldToScreen(refAt, cam), 20, ref, r2, b2);
    UnloadImage(im);
    c.metric(TextFormat("%s: red share on the cube", tag), red, "", false);
    c.metric(TextFormat("%s: blue share on the cube", tag), blue, "", false);
    c.gt(TextFormat("%s: the checker's red shows", tag), red, 0.1);
    c.gt(TextFormat("%s: the checker's blue shows", tag), blue, 0.1);
    c.gt(TextFormat("%s: the reference shows", tag), r2, 0.8);
    c.note(TextFormat("%s: cube red %.0f,%.0f,%.0f reference %.0f,%.0f,%.0f", tag, art[0], art[1], art[2], ref[0], ref[1], ref[2]));
    c.near(TextFormat("%s: cube red = reference red (r)", tag), art[0], ref[0], 10.0);
    c.near(TextFormat("%s: cube red = reference red (g)", tag), art[1], ref[1], 8.0);
}
}

SCENARIO("visual/art-viewmodel") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("load the checker cube and draw it at once each frame", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        std::string err;
        model = art::LoadArtModel(WriteCubeGlb(Scenario_RunDir() + "/cube.glb"), &err);
        if (!model) { c.fail("the cube did not load: " + err); return true; }
        gameDraw3D = c.world.onDraw3D;
        c.world.onDraw3D = [&w = c.world] {
            if (gameDraw3D) gameDraw3D();
            // 0.5 m cubes 1.5 m ahead of the camera, 0.4 m left and right of the view's centre, their +Z face toward it.
            const Camera3D& cam = w.camera;
            const Vector3 fwd = Vector3Normalize(Vector3Subtract(cam.target, cam.position));
            const Vector3 right = Vector3Normalize(Vector3CrossProduct(fwd, cam.up)), up = Vector3CrossProduct(right, fwd);
            const Vector3 back = Vector3Negate(fwd), mid = Vector3Add(cam.position, Vector3Scale(fwd, 1.5f));
            artAt = Vector3Subtract(mid, Vector3Scale(right, 0.4f));
            refAt = Vector3Add(mid, Vector3Scale(right, 0.4f));
            const Matrix basis = { right.x, up.x, back.x, 0, right.y, up.y, back.y, 0, right.z, up.z, back.z, 0, 0, 0, 0, 1 };
            const Matrix toView = MatrixMultiply(MatrixMultiply(MatrixScale(0.5f, 0.5f, 0.5f), basis), MatrixTranslate(artAt.x, artAt.y, artAt.z));
            rlDrawRenderBatchActive();
            rlDisableBackfaceCulling(); // as Viewmodel_Draw has it
            drawn = ArtDraw_DrawNow(model, toView, light);
            if (glad_glIsEnabled && glad_glIsEnabled(0x0B44 /* GL_CULL_FACE */)) cullStayedOff = false;
            // The reference: the square facing the camera, coloured as Box colours a face with this normal.
            const float k = light * (0.55f + 0.45f * std::max(0.0f, Vector3DotProduct(back, Vector3Normalize({ -0.45f, 0.8f, 0.4f }))));
            const Vector3 r = Vector3Scale(right, 0.25f), u = Vector3Scale(up, 0.25f), f = Vector3Scale(back, 0.25f);
            const Vector3 q[4] = { Vector3Add(Vector3Subtract(Vector3Subtract(refAt, r), u), f), Vector3Add(Vector3Subtract(Vector3Add(refAt, r), u), f),
                                   Vector3Add(Vector3Add(Vector3Add(refAt, r), u), f), Vector3Add(Vector3Add(Vector3Subtract(refAt, r), u), f) };
            rlBegin(RL_QUADS);
            rlColor4ub((unsigned char)std::min(255.0f, kRed.r * k), (unsigned char)std::min(255.0f, kRed.g * k), (unsigned char)std::min(255.0f, kRed.b * k), 255);
            for (const Vector3& v : q) rlVertex3f(v.x, v.y, v.z);
            rlEnd();
            rlDrawRenderBatchActive();
            rlEnableBackfaceCulling();
        };
        Look(c);
        return true;
    });
    s.step("light 0.8: drawn, textured, lit as the boxes", 10.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 1.0) return false;
        c.gt("drawn at once", drawn, 0.5);
        c.check("the caller's culling stays off", cullStayedOff);
        Compare(c, "light 0.8");
        c.shot("art_viewmodel", 100.0);
        light = 0.3f;
        return true;
    });
    s.step("light 0.3: still lit as the boxes", 10.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 0.5) return false;
        Compare(c, "light 0.3");
        c.world.onDraw3D = gameDraw3D;
        gameDraw3D = nullptr;
        model.reset();
        light = 0.8f;
        return true;
    });
}
