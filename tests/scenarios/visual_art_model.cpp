// visual/art-model (#2454): an art model (.glb) drawn through the GPU side (artdraw.h): textured, lit and shadowed. The
// scenario writes a 1 m cube with a red-and-blue checker texture as a .glb into its run folder, loads it with the art
// loader (artmodel.h) and floats it 1.5 m over the sandbox ground by day, seen from the side. Checks: the model drew; both
// checker colours show in its box on screen (the texture is sampled, with its UVs); the ground where its shadow falls is
// darker than open ground beside it (it is in the shadow cascades).
#include "artdraw.h"
#include "artmodel.h"
#include "art_test_glb.h"
#include "scenario.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

// A .glb: one 1 m cube centred on the origin (24 vertices: flat normals, each face's UVs 0..1) with a 2x2 checker
// texture, red and blue (8 x 8 pixels). Shared with visual/art-viewmodel and visual/art-pixel (art_test_glb.h).
std::string WriteCubeGlb(const std::string& path, const char* sampler, int cell) {
    std::vector<float> pos, nrm, uv;
    std::vector<uint16_t> idx;
    const float n[6][3] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    for (int f = 0; f < 6; ++f) {
        const Vector3 N{ n[f][0], n[f][1], n[f][2] };
        const Vector3 U = fabsf(N.y) > 0.5f ? Vector3{ 1, 0, 0 } : Vector3{ 0, 1, 0 };
        const Vector3 R = Vector3CrossProduct(U, N);
        const uint16_t base = (uint16_t)(pos.size() / 3);
        for (int k = 0; k < 4; ++k) {
            const float a = (k == 1 || k == 2) ? 0.5f : -0.5f, b = k >= 2 ? 0.5f : -0.5f;
            const Vector3 p = Vector3Add(Vector3Scale(N, 0.5f), Vector3Add(Vector3Scale(R, a), Vector3Scale(U, b)));
            pos.insert(pos.end(), { p.x, p.y, p.z });
            nrm.insert(nrm.end(), { N.x, N.y, N.z });
            uv.insert(uv.end(), { a + 0.5f, 0.5f - b });
        }
        idx.insert(idx.end(), { base, (uint16_t)(base + 1), (uint16_t)(base + 2), base, (uint16_t)(base + 2), (uint16_t)(base + 3) });
    }
    Image img = GenImageChecked(8, 8, cell, cell, Color{ 220, 30, 30, 255 }, Color{ 30, 60, 220, 255 });
    int pngSize = 0;
    unsigned char* png = ExportImageToMemory(img, ".png", &pngSize);
    UnloadImage(img);
    std::vector<uint8_t> bin;
    std::string views;
    int viewCount = 0;
    auto add = [&](const void* p, size_t bytes) {
        while (bin.size() % 4) bin.push_back(0);
        views += std::string(viewCount ? "," : "") + "{\"buffer\":0,\"byteOffset\":" + std::to_string(bin.size()) + ",\"byteLength\":" + std::to_string(bytes) + "}";
        bin.insert(bin.end(), (const uint8_t*)p, (const uint8_t*)p + bytes);
        return viewCount++;
    };
    const int vP = add(pos.data(), pos.size() * 4), vN = add(nrm.data(), nrm.size() * 4), vU = add(uv.data(), uv.size() * 4);
    const int vI = add(idx.data(), idx.size() * 2), vImg = add(png, (size_t)pngSize);
    MemFree(png);
    while (bin.size() % 4) bin.push_back(0);
    char body[2304];
    snprintf(body, sizeof body,
        "{\"asset\":{\"version\":\"2.0\"},\"buffers\":[{\"byteLength\":%d}],\"bufferViews\":[%s],"
        "\"accessors\":[{\"bufferView\":%d,\"componentType\":5126,\"count\":24,\"type\":\"VEC3\",\"min\":[-0.5,-0.5,-0.5],\"max\":[0.5,0.5,0.5]},"
        "{\"bufferView\":%d,\"componentType\":5126,\"count\":24,\"type\":\"VEC3\"},"
        "{\"bufferView\":%d,\"componentType\":5126,\"count\":24,\"type\":\"VEC2\"},"
        "{\"bufferView\":%d,\"componentType\":5123,\"count\":36,\"type\":\"SCALAR\"}],"
        "\"images\":[{\"bufferView\":%d,\"mimeType\":\"image/png\"}],\"samplers\":[%s],\"textures\":[{\"source\":0,\"sampler\":0}],"
        "\"materials\":[{\"pbrMetallicRoughness\":{\"baseColorTexture\":{\"index\":0},\"metallicFactor\":0,\"roughnessFactor\":0.8}}],"
        "\"meshes\":[{\"primitives\":[{\"attributes\":{\"POSITION\":0,\"NORMAL\":1,\"TEXCOORD_0\":2},\"indices\":3,\"material\":0}]}],"
        "\"nodes\":[{\"name\":\"cube\",\"mesh\":0}],\"scenes\":[{\"nodes\":[0]}],\"scene\":0}",
        (int)bin.size(), views.c_str(), vP, vN, vU, vI, vImg, sampler);
    std::string json = body;
    while (json.size() % 4) json += ' ';
    std::vector<uint8_t> out;
    auto u32 = [&](uint32_t v) { for (int i = 0; i < 4; ++i) out.push_back((uint8_t)(v >> (8 * i))); };
    u32(0x46546C67); u32(2); u32((uint32_t)(12 + 8 + json.size() + 8 + bin.size()));
    u32((uint32_t)json.size()); u32(0x4E4F534A); out.insert(out.end(), json.begin(), json.end());
    u32((uint32_t)bin.size()); u32(0x004E4942); out.insert(out.end(), bin.begin(), bin.end());
    if (FILE* f = fopen(path.c_str(), "wb")) { fwrite(out.data(), 1, out.size(), f); fclose(f); }
    return path;
}

namespace {
std::shared_ptr<const art::ArtModel> model;
Vector3 up{}, east{}, north{}, groundAt{};  // body-local: the spot under the cube and its axes
Vector3 shadowAt{}, openAt{};               // body-local ground points: in the cube's shadow, and open ground beside it
ArtTint tint;                               // the last step: material 0 times yellow (blue x 0)

Vector2 Screen(ScenarioCtx& c, Vector3 local) { return GetWorldToScreen(c.body->toWorld(local), c.world.camera); }

// Mean luminance of a (2r+1)-pixel box, and the share of red-dominant and blue-dominant pixels in it.
void Box(Vector2 at, int r, double& lum, double& red, double& blue) {
    Image im = LoadImageFromScreen();
    const Color* px = (const Color*)im.data;
    double sum = 0.0; int n = 0, nr = 0, nb = 0;
    for (int y = (int)at.y - r; y <= (int)at.y + r; ++y)
        for (int x = (int)at.x - r; x <= (int)at.x + r; ++x) {
            if (x < 0 || y < 0 || x >= im.width || y >= im.height) continue;
            const Color c = px[y * im.width + x];
            sum += 0.2126 * c.r + 0.7152 * c.g + 0.0722 * c.b; ++n;
            // The face toward the camera gets no sun (it looks across it): dim colours, so a dominance margin of 15.
            nr += c.r > c.b + 15 && c.r > c.g + 15;
            nb += c.b > c.r + 15 && c.b > c.g;
        }
    UnloadImage(im);
    lum = n ? sum / n : 0.0; red = n ? (double)nr / n : 0.0; blue = n ? (double)nb / n : 0.0;
}

// The cube's centre (body-local), 2 m over the ground: its bottom 1.5 m up.
Vector3 CubeCentre() { return Vector3Add(groundAt, Vector3Scale(up, 2.0f)); }

void Look(ScenarioCtx& c) {
    // From the side, across the sun: 5 m out and 1 m up, aimed between the cube and its shadow.
    const Vector3 centre = CubeCentre();
    const Vector3 aim = Vector3Lerp(centre, shadowAt, 0.5f);
    c.camera(Vector3Add(Vector3Add(aim, Vector3Scale(north, 5.0f)), Vector3Scale(up, 0.5f)), aim, up);
}
}

SCENARIO("visual/art-model") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("load a textured cube .glb and place it", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        std::string err;
        model = art::LoadArtModel(WriteCubeGlb(Scenario_RunDir() + "/cube.glb"), &err);
        if (!model) { c.fail("the cube did not load: " + err); return true; }
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 e0 = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(e0, 6.0f)));
        groundAt = Vector3Scale(at, c.field->radius + c.field->elevation(at));
        up = at;
        // The sun's direction across the ground: east toward it, north across it (so the camera looks across the sun).
        const Vector3 sunL = Vector3Normalize(c.body->dirToLocal(c.world.frameSun));
        Vector3 toSun = Vector3Subtract(sunL, Vector3Scale(up, Vector3DotProduct(sunL, up)));
        if (Vector3Length(toSun) < 1e-3f) toSun = e0; // the sun overhead: any horizontal
        east = Vector3Normalize(toSun);
        north = Vector3CrossProduct(east, up);
        // Where the ray from the cube's centre away from the sun meets the ground; open ground 2.5 m beyond it, away from
        // the camera (beside the ~1 m wide shadow; nearer the camera falls below the screen's bottom edge).
        const float h = 2.0f, sUp = std::max(Vector3DotProduct(sunL, up), 0.2f);
        shadowAt = Vector3Subtract(Vector3Add(groundAt, Vector3Scale(up, h)), Vector3Scale(sunL, h / sUp));
        openAt = Vector3Subtract(shadowAt, Vector3Scale(north, 2.5f));
        c.world.onSubmitModels = [&w = c.world, b = c.body] {
            // Model space (glTF +Y up) to body-local axes (east, up, north), then the body's localModel at the cube's centre.
            const Vector3 centre = CubeCentre();
            const Matrix basis = { east.x, up.x, north.x, 0, east.y, up.y, north.y, 0, east.z, up.z, north.z, 0, 0, 0, 0, 1 };
            ArtDraw_Submit(model, MatrixMultiply(basis, b->localModel(DVec3{ centre.x, centre.y, centre.z }, w.renderOrigin)), tint);
        };
        Look(c);
        return true;
    });
    s.step("look at it", 10.0, [](ScenarioCtx& c) { Look(c); return c.t > 1.5; });
    s.step("textured, drawn and shadowed", 10.0, [](ScenarioCtx& c) {
        Look(c);
        c.gt("art instances drawn", ArtDraw_LastCount(), 0.5);
        double lum, red, blue, shadowLum, openLum, r2, b2;
        Box(Screen(c, CubeCentre()), 25, lum, red, blue);
        c.metric("red share in the cube's box", red, "", false);
        c.metric("blue share in the cube's box", blue, "", false);
        c.gt("the checker's red shows", red, 0.1);
        c.gt("the checker's blue shows", blue, 0.1);
        const Vector2 sp = Screen(c, shadowAt), op = Screen(c, openAt);
        c.note(TextFormat("screen: cube %.0f,%.0f shadow %.0f,%.0f open %.0f,%.0f", Screen(c, CubeCentre()).x, Screen(c, CubeCentre()).y, sp.x, sp.y, op.x, op.y));
        Box(sp, 4, shadowLum, r2, b2);
        Box(op, 4, openLum, r2, b2);
        c.metric("ground luminance in the shadow", shadowLum, "/255", false);
        c.metric("open ground luminance", openLum, "/255", false);
        c.lt("its shadow darkens the ground (shadow / open)", openLum > 1.0 ? shadowLum / openLum : 1.0, 0.8);
        c.shot("art_model", 100.0); // a picture to judge by eye
        tint.material = 0;
        tint.rgb[0] = 1.0f; tint.rgb[1] = 1.0f; tint.rgb[2] = 0.0f;
        return true;
    });
    s.step("a material tint (yellow: the checker's blue goes, its red stays)", 10.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 0.5) return false; // a few frames with the tint
        double lum, red, blue;
        Box(Screen(c, CubeCentre()), 25, lum, red, blue);
        c.gt("tinted: red still shows", red, 0.1);
        c.lt("tinted: blue is gone", blue, 0.02);
        c.world.onSubmitModels = nullptr;
        model.reset();
        tint = {};
        return true;
    });
}
