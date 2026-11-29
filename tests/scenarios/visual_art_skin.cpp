// visual/art-skin (#2454): a skinned art model posed from a clip and skinned on the GPU (artdraw.h, art.vs). The scenario
// writes a 2 m column as a .glb: two joints (the root, and a child at 1 m that carries the upper ring of vertices) and a
// clip "bend" that turns the child 90 degrees about +Z. The column glows magenta (emissive) so it reads the same in any
// light. Rest pose: the column stands straight up (magenta at its top, nothing to its side). The clip's end: the top half
// lies over to the -X side (magenta there, nothing where the top was).
#include "artdraw.h"
#include "artmodel.h"
#include "scenario.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {
std::shared_ptr<const art::ArtModel> model;
art::Pose pose;
bool posed = false;             // false: submit without a pose (the rest pose)
Vector3 up{}, east{}, north{}, base{};  // body-local: the column's foot and the model's axes (+X east, +Y up)

std::string WriteColumnGlb(const std::string& path) {
    // Three rings of four corners at y = 0, 1, 2 (0.3 m square); the top ring follows joint 1.
    std::vector<float> pos;
    std::vector<uint8_t> joints, weights;
    const float c[4][2] = { { -0.15f, -0.15f }, { 0.15f, -0.15f }, { 0.15f, 0.15f }, { -0.15f, 0.15f } };
    for (int r = 0; r < 3; ++r)
        for (int k = 0; k < 4; ++k) {
            pos.insert(pos.end(), { c[k][0], (float)r, c[k][1] });
            joints.insert(joints.end(), { (uint8_t)(r == 2 ? 1 : 0), 0, 0, 0 });
            weights.insert(weights.end(), { 255, 0, 0, 0 });
        }
    std::vector<uint16_t> idx;
    for (int r = 0; r < 2; ++r)
        for (int k = 0; k < 4; ++k) {
            const uint16_t a = (uint16_t)(r * 4 + k), b = (uint16_t)(r * 4 + (k + 1) % 4);
            idx.insert(idx.end(), { a, b, (uint16_t)(b + 4), a, (uint16_t)(b + 4), (uint16_t)(a + 4) });
        }
    idx.insert(idx.end(), { 8, 9, 10, 8, 10, 11, 0, 2, 1, 0, 3, 2 }); // the caps
    const float inv[32] = { 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, -1, 0, 1 };
    const float times[2] = { 0, 1 };
    const float h = sqrtf(0.5f);
    const float rvals[8] = { 0, 0, 0, 1, 0, 0, h, h }; // x, y, z, w: identity, then 90 degrees about +Z
    std::vector<uint8_t> bin;
    std::string views;
    int viewCount = 0;
    auto add = [&](const void* p, size_t bytes) {
        while (bin.size() % 4) bin.push_back(0);
        views += std::string(viewCount ? "," : "") + "{\"buffer\":0,\"byteOffset\":" + std::to_string(bin.size()) + ",\"byteLength\":" + std::to_string(bytes) + "}";
        bin.insert(bin.end(), (const uint8_t*)p, (const uint8_t*)p + bytes);
        return viewCount++;
    };
    const int vP = add(pos.data(), pos.size() * 4), vJ = add(joints.data(), joints.size()), vW = add(weights.data(), weights.size());
    const int vI = add(idx.data(), idx.size() * 2), vInv = add(inv, sizeof inv), vT = add(times, sizeof times), vR = add(rvals, sizeof rvals);
    while (bin.size() % 4) bin.push_back(0);
    char body[3072];
    snprintf(body, sizeof body,
        "{\"asset\":{\"version\":\"2.0\"},\"buffers\":[{\"byteLength\":%d}],\"bufferViews\":[%s],"
        "\"accessors\":[{\"bufferView\":%d,\"componentType\":5126,\"count\":12,\"type\":\"VEC3\",\"min\":[-0.15,0,-0.15],\"max\":[0.15,2,0.15]},"
        "{\"bufferView\":%d,\"componentType\":5121,\"count\":12,\"type\":\"VEC4\"},"
        "{\"bufferView\":%d,\"componentType\":5121,\"normalized\":true,\"count\":12,\"type\":\"VEC4\"},"
        "{\"bufferView\":%d,\"componentType\":5123,\"count\":%d,\"type\":\"SCALAR\"},"
        "{\"bufferView\":%d,\"componentType\":5126,\"count\":2,\"type\":\"MAT4\"},"
        "{\"bufferView\":%d,\"componentType\":5126,\"count\":2,\"type\":\"SCALAR\",\"min\":[0],\"max\":[1]},"
        "{\"bufferView\":%d,\"componentType\":5126,\"count\":2,\"type\":\"VEC4\"}],"
        "\"materials\":[{\"pbrMetallicRoughness\":{\"baseColorFactor\":[0.1,0.1,0.1,1],\"metallicFactor\":0},"
        "\"emissiveFactor\":[1,0,1],\"doubleSided\":true}],"
        "\"meshes\":[{\"primitives\":[{\"attributes\":{\"POSITION\":0,\"JOINTS_0\":1,\"WEIGHTS_0\":2},\"indices\":3,\"material\":0}]}],"
        "\"skins\":[{\"joints\":[1,2],\"inverseBindMatrices\":4}],"
        "\"nodes\":[{\"name\":\"column\",\"mesh\":0,\"skin\":0},{\"name\":\"root\",\"children\":[2]},{\"name\":\"top\",\"translation\":[0,1,0]}],"
        "\"animations\":[{\"name\":\"bend\",\"samplers\":[{\"input\":5,\"output\":6}],\"channels\":[{\"sampler\":0,\"target\":{\"node\":2,\"path\":\"rotation\"}}]}],"
        "\"scenes\":[{\"nodes\":[0,1]}],\"scene\":0}",
        (int)bin.size(), views.c_str(), vP, vJ, vW, vI, (int)idx.size(), vInv, vT, vR);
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

// A model-space point (x right, y up) on the screen.
Vector2 Screen(ScenarioCtx& c, float x, float y) {
    const Vector3 local = Vector3Add(base, Vector3Add(Vector3Scale(east, x), Vector3Scale(up, y)));
    return GetWorldToScreen(c.body->toWorld(local), c.world.camera);
}

// The share of magenta pixels (red and blue both well over green) in a (2r+1)-pixel box.
double Magenta(ScenarioCtx& c, float x, float y, int r = 6) {
    const Vector2 at = Screen(c, x, y);
    Image im = LoadImageFromScreen();
    const Color* px = (const Color*)im.data;
    int n = 0, hit = 0;
    for (int py = (int)at.y - r; py <= (int)at.y + r; ++py)
        for (int qx = (int)at.x - r; qx <= (int)at.x + r; ++qx) {
            if (qx < 0 || py < 0 || qx >= im.width || py >= im.height) continue;
            const Color p = px[py * im.width + qx];
            ++n;
            hit += p.r > p.g + 80 && p.b > p.g + 80;
        }
    UnloadImage(im);
    return n ? (double)hit / n : 0.0;
}

void Look(ScenarioCtx& c) {
    const Vector3 aim = Vector3Add(Vector3Add(base, Vector3Scale(up, 1.0f)), Vector3Scale(east, -0.4f));
    c.camera(Vector3Add(aim, Vector3Scale(north, 4.5f)), aim, up);
}
}

SCENARIO("visual/art-skin") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("load a skinned column .glb and stand it up", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        std::string err;
        model = art::LoadArtModel(WriteColumnGlb(Scenario_RunDir() + "/column.glb"), &err);
        if (!model) { c.fail("the column did not load: " + err); return true; }
        c.eq("skins", (double)model->skins.size(), 1);
        c.check("clip bend", model->clipIndex("bend") >= 0);
        const Vector3 dir = c.spawnDirLocal();
        east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 6.0f)));
        up = at;
        east = Vector3Normalize(Vector3Subtract(east, Vector3Scale(up, Vector3DotProduct(east, up))));
        north = Vector3CrossProduct(east, up);
        base = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.3f); // 0.3 m up: clear of the grass
        c.world.onSubmitModels = [&w = c.world, b = c.body] {
            const Matrix basis = { east.x, up.x, north.x, 0, east.y, up.y, north.y, 0, east.z, up.z, north.z, 0, 0, 0, 0, 1 };
            ArtDraw_Submit(model, MatrixMultiply(basis, b->localModel(DVec3{ base.x, base.y, base.z }, w.renderOrigin)), {},
                           posed ? &pose : nullptr);
        };
        Look(c);
        return true;
    });
    s.step("rest pose: straight up", 10.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 1.0) return false;
        c.gt("drawn", ArtDraw_LastCount(), 0.5);
        c.gt("rest: magenta at the top (0, 1.8)", Magenta(c, 0.0f, 1.8f), 0.5);
        c.lt("rest: nothing to the side (-0.8, 1.0)", Magenta(c, -0.8f, 1.0f), 0.05);
        c.shot("skin_rest", 100.0);
        art::RestPose(*model, pose);
        art::SampleClip(*model, model->clipIndex("bend"), 1.0f, false, pose);
        posed = true;
        return true;
    });
    s.step("the clip's end: the top half lies over to -X", 10.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 0.5) return false;
        c.lt("bent: nothing at the top (0, 1.8)", Magenta(c, 0.0f, 1.8f), 0.05);
        c.gt("bent: magenta to the side (-0.8, 1.0)", Magenta(c, -0.8f, 1.0f), 0.5);
        c.gt("bent: the lower half stays (0, 0.5)", Magenta(c, 0.0f, 0.5f), 0.5);
        c.shot("skin_bent", 100.0);
        c.world.onSubmitModels = nullptr;
        model.reset();
        posed = false;
        return true;
    });
}
