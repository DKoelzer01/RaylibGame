// Art models on the GPU (#2454). See artdraw.h.
#include "artdraw.h"
#include "artmodel.h"
#include "frustum.h"
#include "gpumem.h"
#include "instancebatch.h"
#include "scene.h"

#include "external/glad.h"
#include <rlgl.h>
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <vector>

namespace {
struct GpuPrim { unsigned vao = 0, vbo = 0, ibo = 0; int indexCount = 0; int material = -1; };
struct GpuModel {
    std::weak_ptr<const art::ArtModel> src;
    uint64_t generation = 0;
    std::vector<std::vector<GpuPrim>> meshes;   // as ArtModel::meshes
    std::vector<unsigned> textures;             // per image
    std::vector<Matrix> restGlobals;            // per node, the rest pose
    Vector3 centre{ 0, 0, 0 };                  // animBounds' centre and radius, model space: culling
    float radius = 0.0f;
};
std::unordered_map<const art::ArtModel*, GpuModel> cache;
struct Inst { std::shared_ptr<const art::ArtModel> model; Matrix toRender; ArtTint tint; };
std::vector<Inst> insts;
HotShader lit{ "resources/art.vs", "resources/art.fs" };
HotShader depth{ "resources/art.vs", "resources/art_depth.fs" };
bool shadersLoaded = false;
int lastCount = 0;
// Texture units for the material's images: past the ones the world lighting uses (13-15 local lights and the haze LUT,
// 16-17 the water's reflections).
constexpr int kUnitBase = 20, kUnitNormal = 21, kUnitMetalRough = 22, kUnitEmissive = 23;

void Release(GpuModel& g) {
    for (auto& mesh : g.meshes)
        for (GpuPrim& p : mesh) {
            if (p.vao) rlUnloadVertexArray(p.vao);
            if (p.vbo) rlUnloadVertexBuffer(p.vbo);
            if (p.ibo) rlUnloadVertexBuffer(p.ibo);
        }
    for (unsigned t : g.textures) if (t) rlUnloadTexture(t);
    g.meshes.clear(); g.textures.clear();
}

void Upload(GpuModel& g, const art::ArtModel& m) {
    Release(g);
    g.generation = m.generation;
    GpuMemTag tag("art models"); // VRAM accounting (#302)
    for (const art::Image& img : m.images) {
        // The top row first, as glTF's UVs (origin top-left) expect: no flip.
        const unsigned id = rlLoadTexture(img.rgba8.data(), img.width, img.height, RL_PIXELFORMAT_UNCOMPRESSED_R8G8B8A8, 1);
        int mips = 1;
        if (id) {
            rlGenTextureMipmaps(id, img.width, img.height, RL_PIXELFORMAT_UNCOMPRESSED_R8G8B8A8, &mips);
            rlTextureParameters(id, RL_TEXTURE_MIN_FILTER, RL_TEXTURE_FILTER_MIP_LINEAR);
            rlTextureParameters(id, RL_TEXTURE_MAG_FILTER, RL_TEXTURE_FILTER_LINEAR);
            rlTextureParameters(id, RL_TEXTURE_WRAP_S, RL_TEXTURE_WRAP_REPEAT);
            rlTextureParameters(id, RL_TEXTURE_WRAP_T, RL_TEXTURE_WRAP_REPEAT);
        }
        g.textures.push_back(id);
    }
    g.meshes.resize(m.meshes.size());
    for (size_t i = 0; i < m.meshes.size(); ++i)
        for (const art::Primitive& src : m.meshes[i]) {
            GpuPrim p;
            p.vao = rlLoadVertexArray();
            rlEnableVertexArray(p.vao);
            p.vbo = rlLoadVertexBuffer(src.vertices.data(), (int)(src.vertices.size() * sizeof(art::Vertex)), false);
            const int stride = (int)sizeof(art::Vertex);
            rlSetVertexAttribute(0, 3, RL_FLOAT, false, stride, (int)offsetof(art::Vertex, pos));
            rlEnableVertexAttribute(0);
            rlSetVertexAttribute(1, 2, RL_FLOAT, false, stride, (int)offsetof(art::Vertex, uv));
            rlEnableVertexAttribute(1);
            rlSetVertexAttribute(2, 3, RL_FLOAT, false, stride, (int)offsetof(art::Vertex, normal));
            rlEnableVertexAttribute(2);
            p.ibo = rlLoadVertexBufferElement(src.indices.data(), (int)(src.indices.size() * sizeof(uint32_t)), false);
            rlDisableVertexArray();
            p.indexCount = (int)src.indices.size();
            p.material = src.material;
            g.meshes[i].push_back(p);
        }
    art::Pose rest;
    art::RestPose(m, rest);
    g.restGlobals.resize(m.nodes.size());
    art::NodeGlobals(m, rest, g.restGlobals.data());
    const BoundingBox& b = m.animBounds;
    g.centre = Vector3Scale(Vector3Add(b.min, b.max), 0.5f);
    g.radius = 0.5f * Vector3Distance(b.min, b.max);
}

GpuModel* Gpu(const std::shared_ptr<const art::ArtModel>& m) {
    GpuModel& g = cache[m.get()];
    if (g.src.expired() || g.generation != m->generation) { g.src = m; Upload(g, *m); }
    return &g;
}

void LoadShaders() {
    if (shadersLoaded) { lit.reloadIfChanged(); depth.reloadIfChanged(); return; }
    shadersLoaded = true;
    lit.reloadIfChanged(true);
    depth.reloadIfChanged(true);
}

// A sphere test of the instance's animated bounds (the largest axis scale covers a scaled model).
bool Visible(const Frustum& f, const GpuModel& g, const Matrix& toRender) {
    const Vector3 c = Vector3Transform(g.centre, toRender);
    const float s = std::max({ Vector3Length({ toRender.m0, toRender.m1, toRender.m2 }), Vector3Length({ toRender.m4, toRender.m5, toRender.m6 }),
                               Vector3Length({ toRender.m8, toRender.m9, toRender.m10 }) });
    return f.sphereVisible(c, g.radius * s);
}

float Det3(const Matrix& m) {
    return m.m0 * (m.m5 * m.m10 - m.m9 * m.m6) - m.m4 * (m.m1 * m.m10 - m.m9 * m.m2) + m.m8 * (m.m1 * m.m6 - m.m5 * m.m2);
}

void BindTexture(int unit, unsigned id) {
    glActiveTexture(GL_TEXTURE0 + unit);
    glBindTexture(GL_TEXTURE_2D, id);
}

// Every submitted instance's meshes with `sh` (lit or depth). withMaterial: the material's uniforms and textures.
int DrawAll(Shader& sh, const Matrix& viewProj, bool withMaterial) {
    const Frustum f = Frustum::fromViewProj(viewProj);
    const int locModel = GetShaderLocation(sh, "matModel");
    rlSetUniformMatrix(GetShaderLocation(sh, "matViewProj"), viewProj);
    const int locBase = GetShaderLocation(sh, "baseColor"), locEmissive = GetShaderLocation(sh, "emissive");
    const int locMR = GetShaderLocation(sh, "metalRough"), locMaps = GetShaderLocation(sh, "maps");
    const int locCutoff = GetShaderLocation(sh, "alphaCutoff");
    {
        const int units[4] = { kUnitBase, kUnitNormal, kUnitMetalRough, kUnitEmissive };
        const char* names[4] = { "texBase", "texNormal", "texMetalRough", "texEmissive" };
        for (int k = 0; k < 4; ++k) { const int loc = GetShaderLocation(sh, names[k]); if (loc >= 0) glUniform1i(loc, units[k]); }
    }
    const art::Material plain;
    int drawn = 0;
    for (const Inst& in : insts) {
        GpuModel& g = *Gpu(in.model);
        if (!Visible(f, g, in.toRender)) continue;
        ++drawn;
        const art::ArtModel& m = *in.model;
        for (size_t ni = 0; ni < m.nodes.size(); ++ni) {
            const art::Node& node = m.nodes[ni];
            if (node.mesh < 0) continue;
            // A skinned mesh ignores its node's transform (glTF); drawn in its bind pose until skinning lands (#2454).
            const Matrix model = node.skin >= 0 ? in.toRender : MatrixMultiply(g.restGlobals[ni], in.toRender);
            rlSetUniformMatrix(locModel, model);
            const bool mirrored = Det3(model) < 0.0f;
            for (const GpuPrim& p : g.meshes[node.mesh]) {
                const art::Material& mat = p.material >= 0 && p.material < (int)m.materials.size() ? m.materials[p.material] : plain;
                auto tex = [&](int image) { return image >= 0 && image < (int)g.textures.size() ? g.textures[image] : 0u; };
                const unsigned tb = tex(mat.baseColorImage), tn = tex(mat.normalImage), tm = tex(mat.metalRoughImage), te = tex(mat.emissiveImage);
                const float cutoff = mat.alpha == art::Material::Alpha::Opaque ? -1.0f : mat.alphaCutoff; // Blend draws as Mask for now
                glUniform1f(locCutoff, cutoff);
                if (p.material >= 0 && p.material == in.tint.material)
                    glUniform4f(locBase, mat.baseColor[0] * in.tint.rgb[0], mat.baseColor[1] * in.tint.rgb[1], mat.baseColor[2] * in.tint.rgb[2], mat.baseColor[3]);
                else
                    glUniform4fv(locBase, 1, mat.baseColor);
                if (tb) BindTexture(kUnitBase, tb);
                if (withMaterial) {
                    const float em[3] = { mat.emissive[0] * mat.emissiveStrength, mat.emissive[1] * mat.emissiveStrength, mat.emissive[2] * mat.emissiveStrength };
                    glUniform3fv(locEmissive, 1, em);
                    glUniform2f(locMR, mat.metallic, mat.roughness);
                    glUniform4f(locMaps, tb ? 1.0f : 0.0f, tn ? 1.0f : 0.0f, tm ? 1.0f : 0.0f, te ? 1.0f : 0.0f);
                    if (tn) BindTexture(kUnitNormal, tn);
                    if (tm) BindTexture(kUnitMetalRough, tm);
                    if (te) BindTexture(kUnitEmissive, te);
                } else {
                    glUniform4f(locMaps, tb ? 1.0f : 0.0f, 0.0f, 0.0f, 0.0f);
                }
                if (mat.doubleSided) glDisable(GL_CULL_FACE);
                else { glEnable(GL_CULL_FACE); glFrontFace(mirrored ? GL_CW : GL_CCW); }
                glBindVertexArray(p.vao);
                glDrawElements(GL_TRIANGLES, p.indexCount, GL_UNSIGNED_INT, nullptr);
            }
        }
    }
    glBindVertexArray(0);
    glFrontFace(GL_CCW);
    glEnable(GL_CULL_FACE);
    glActiveTexture(GL_TEXTURE0);
    return drawn;
}
}

void ArtDraw_Submit(const std::shared_ptr<const art::ArtModel>& model, const Matrix& toRender, const ArtTint& tint) {
    if (model) insts.push_back({ model, toRender, tint });
}

void ArtDraw_DrawDepth(const Matrix& viewProj) {
    if (insts.empty()) return;
    LoadShaders();
    if (depth.shader.id == 0) return;
    rlDrawRenderBatchActive();
    rlEnableShader(depth.shader.id);
    DrawAll(depth.shader, viewProj, false);
    rlDisableShader();
}

void ArtDraw_Flush(Scene& world) {
    lastCount = 0;
    for (auto it = cache.begin(); it != cache.end();) { // models no longer held (unloaded, or replaced by a reload)
        if (it->second.src.expired()) { Release(it->second); it = cache.erase(it); } else ++it;
    }
    if (insts.empty()) return;
    LoadShaders();
    if (lit.shader.id == 0) { insts.clear(); return; }
    rlDrawRenderBatchActive();
    const Matrix viewProj = MatrixMultiply(rlGetMatrixModelview(), rlGetMatrixProjection());
    InstanceBatch_BindLighting(world, lit.shader);
    lastCount = DrawAll(lit.shader, viewProj, true);
    rlDisableShader();
    insts.clear();
}

void ArtDraw_BeginFrame() { insts.clear(); }

int ArtDraw_LastCount() { return lastCount; }
int ArtDraw_CachedModels() { return (int)cache.size(); }

void ArtDraw_Unload() {
    for (auto& kv : cache) Release(kv.second);
    cache.clear();
    insts.clear();
    lit.unload(); depth.unload();
    shadersLoaded = false;
}
