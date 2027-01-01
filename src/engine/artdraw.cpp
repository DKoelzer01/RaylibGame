// Art models on the GPU (#2454). See artdraw.h.
#include "artdraw.h"
#include "artmodel.h"
#include "frustum.h"
#include "glcaps.h"
#include "gpumem.h"
#include "instancebatch.h"
#include "profiler.h"
#include "scene.h"

#include "external/glad.h"
#include <rlgl.h>
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstring>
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
struct Inst {
    std::shared_ptr<const art::ArtModel> model;
    Matrix toRender;
    ArtTint tint;
    float sunShut = 0.0f;          // (#4881) Scene_SunShutAt, lit pass
    int globalBase = -1;           // posed: its node globals in globalPool; -1: the rest pose's (GpuModel::restGlobals)
    std::vector<int> skinBase;     // per skin, its first joint matrix in jointPool
};
// Instances with their posed matrices. The joint matrices go to the GPU once, as one SSBO that every skinned draw indexes
// from its jointBase. Two of them: the frame's queue (ArtDraw_Submit) and the one-off immediate draw (ArtDraw_DrawNow), so
// a viewmodel drawn after the frame's upload never rewrites the queue's buffer.
struct Batch {
    std::vector<Inst> insts;
    std::vector<Matrix> globalPool, jointPool;
    unsigned jointSsbo = 0;
    GLsizeiptr jointCapacity = 0; // allocated bytes in jointSsbo; survives clear(), reset by release()
    bool jointsUploaded = false;
    void clear() { insts.clear(); globalPool.clear(); jointPool.clear(); jointsUploaded = false; }
    void release() { clear(); if (jointSsbo) { glDeleteBuffers(1, &jointSsbo); jointSsbo = 0; } jointCapacity = 0; }
};
Batch queued, now;
// (#4846) Instanced drawing. Instances of one model with one tint share a draw per node primitive (the depth pass reads no
// tint: one model, one draw). What differs between them goes in art.vs's Instances block, read at instBase + gl_InstanceID.
struct DrawRec { Matrix model; int jointBase; float sunShut; int pad[2]; };
static_assert(sizeof(DrawRec) == 80, "art.vs Instances: std430 stride");
static_assert(sizeof(ArtTint) == 84, "ArtTint is compared by memcmp: no padding");
struct Group { const Inst* first; GpuModel* g; std::vector<const Inst*> members; };
struct Run { int group, mesh, base, count; bool mirrored; };
std::vector<Group> groups; // scratch, kept for their capacity
std::vector<Run> runs;
std::vector<DrawRec> records;
unsigned recordSsbo = 0;
GLsizeiptr recordCapacity = 0; // allocated bytes in recordSsbo; reset by ArtDraw_Unload with the buffer
constexpr int kInstanceBinding = 25; // art.vs's Instances block (splat_fx's Sparks share 25: both bind before each use)
constexpr int kJointBinding = 20; // art.vs's Joints block (bindings 0-15 are the compute passes')
// art.vs: layout(std430, binding = 20, row_major) buffer Joints { mat4 joints[]; }: jointPool (a vector of raylib Matrix) is uploaded whole, so one Matrix must be one mat4 (16 floats, 64 B, no padding).
static_assert(sizeof(Matrix) == 64 && sizeof(Matrix) == 16 * sizeof(float), "art.vs Joints: Matrix is the mat4 stride");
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
            // Pixel-art tiles (#2550) magnify nearest so texels stay square; minification keeps trilinear mips.
            rlTextureParameters(id, RL_TEXTURE_MAG_FILTER, img.nearest ? RL_TEXTURE_FILTER_NEAREST : RL_TEXTURE_FILTER_LINEAR);
            // The sampler's wrap modes (#2550): glTF uses the GL enums; anything else repeats.
            auto wrap = [](int w) { return w == RL_TEXTURE_WRAP_CLAMP || w == RL_TEXTURE_WRAP_MIRROR_REPEAT ? w : RL_TEXTURE_WRAP_REPEAT; };
            rlTextureParameters(id, RL_TEXTURE_WRAP_S, wrap(img.wrapS));
            rlTextureParameters(id, RL_TEXTURE_WRAP_T, wrap(img.wrapT));
            // Anisotropic where supported, as the terrain's layers (#286): small pixel tiles seen at a grazing angle
            // otherwise blur to their smallest mip.
            if (GL_Caps().anisotropic) rlTextureParameters(id, RL_TEXTURE_FILTER_ANISOTROPIC, (int)std::min(8.0f, GL_Caps().maxAnisotropy));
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
            // Skinning: joint indices as integers (uvec4), weights as unorm8 (static meshes: joint 0, weight 1, unused).
            glVertexAttribIPointer(6, 4, GL_UNSIGNED_BYTE, stride, (const void*)offsetof(art::Vertex, joints));
            glEnableVertexAttribArray(6);
            glVertexAttribPointer(7, 4, GL_UNSIGNED_BYTE, GL_TRUE, stride, (const void*)offsetof(art::Vertex, weights));
            glEnableVertexAttribArray(7);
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

// The culled instances of `b` into `groups`, and each group's node transforms into `records` with one `runs` entry per
// draw (mirrored transforms apart: they flip the front face). Returns the instances drawn.
int BuildRuns(Batch& b, const Frustum& f, bool withMaterial) {
    size_t used = 0;
    int drawn = 0;
    for (const Inst& in : b.insts) {
        GpuModel* g = Gpu(in.model);
        if (!Visible(f, *g, in.toRender)) continue;
        ++drawn;
        size_t k = 0;
        while (k < used && !(groups[k].g == g && (!withMaterial || std::memcmp(&groups[k].first->tint, &in.tint, sizeof(ArtTint)) == 0))) ++k;
        if (k == used) {
            if (used == groups.size()) groups.emplace_back();
            groups[used].first = &in; groups[used].g = g; groups[used].members.clear();
            ++used;
        }
        groups[k].members.push_back(&in);
    }
    runs.clear(); records.clear();
    for (size_t k = 0; k < used; ++k) {
        const Group& gr = groups[k];
        const art::ArtModel& m = *gr.first->model;
        for (size_t ni = 0; ni < m.nodes.size(); ++ni) {
            const art::Node& node = m.nodes[ni];
            if (node.mesh < 0) continue;
            for (const bool mirrored : { false, true }) {
                const int base = (int)records.size();
                for (const Inst* in : gr.members) {
                    // A skinned mesh ignores its node's transform (glTF): its joints place it. Other meshes follow their
                    // node, posed when the instance is (a sword on a hand bone).
                    const bool skinned = node.skin >= 0 && node.skin < (int)in->skinBase.size();
                    const Matrix* globals = in->globalBase >= 0 ? &b.globalPool[in->globalBase] : gr.g->restGlobals.data();
                    const Matrix model = node.skin >= 0 ? in->toRender : MatrixMultiply(globals[ni], in->toRender);
                    if ((Det3(model) < 0.0f) != mirrored) continue;
                    records.push_back({ model, skinned ? in->skinBase[node.skin] : -1, in->sunShut, {} });
                }
                if ((int)records.size() > base) runs.push_back({ (int)k, node.mesh, base, (int)records.size() - base, mirrored });
            }
        }
    }
    return drawn;
}

// Every instance of `b` with `sh` (lit or depth). withMaterial: the material's uniforms and textures. flatLight >= 0: the
// viewmodel's flat light factor instead of the world lighting (art.fs).
int DrawAll(Batch& b, Shader& sh, const Matrix& viewProj, bool withMaterial, float flatLight = -1.0f) {
    const Frustum f = Frustum::fromViewProj(viewProj);
    const int locInstBase = GetShaderLocation(sh, "instBase");
    rlSetUniformMatrix(GetShaderLocation(sh, "matViewProj"), viewProj);
    const int locBase = GetShaderLocation(sh, "baseColor"), locEmissive = GetShaderLocation(sh, "emissive");
    const int locMR = GetShaderLocation(sh, "metalRough"), locMaps = GetShaderLocation(sh, "maps");
    const int locCutoff = GetShaderLocation(sh, "alphaCutoff");
    { const int loc = GetShaderLocation(sh, "flatLight"); if (loc >= 0) glUniform1f(loc, flatLight); } // uniforms persist: set every call
    if (!b.jointsUploaded && !b.jointPool.empty()) {
        if (!b.jointSsbo) glGenBuffers(1, &b.jointSsbo);
        const GLsizeiptr needed = (GLsizeiptr)(b.jointPool.size() * sizeof(Matrix));
        glBindBuffer(GL_SHADER_STORAGE_BUFFER, b.jointSsbo);
        if (needed > b.jointCapacity) { // grow: re-specify storage; otherwise rewrite in place
            glBufferData(GL_SHADER_STORAGE_BUFFER, needed, b.jointPool.data(), GL_STREAM_DRAW);
            b.jointCapacity = needed;
        } else {
            glBufferSubData(GL_SHADER_STORAGE_BUFFER, 0, needed, b.jointPool.data());
        }
        glBindBuffer(GL_SHADER_STORAGE_BUFFER, 0);
        b.jointsUploaded = true;
    }
    if (b.jointSsbo) glBindBufferBase(GL_SHADER_STORAGE_BUFFER, kJointBinding, b.jointSsbo);
    {
        const int units[4] = { kUnitBase, kUnitNormal, kUnitMetalRough, kUnitEmissive };
        const char* names[4] = { "texBase", "texNormal", "texMetalRough", "texEmissive" };
        for (int k = 0; k < 4; ++k) { const int loc = GetShaderLocation(sh, names[k]); if (loc >= 0) glUniform1i(loc, units[k]); }
    }
    const art::Material plain;
    const int drawn = BuildRuns(b, f, withMaterial);
    int primDraws = 0;
    if (!records.empty()) {
        if (!recordSsbo) glGenBuffers(1, &recordSsbo);
        const GLsizeiptr needed = (GLsizeiptr)(records.size() * sizeof(DrawRec));
        glBindBuffer(GL_SHADER_STORAGE_BUFFER, recordSsbo);
        if (needed > recordCapacity) { // grow: re-specify storage; otherwise rewrite in place
            glBufferData(GL_SHADER_STORAGE_BUFFER, needed, records.data(), GL_STREAM_DRAW);
            recordCapacity = needed;
        } else {
            glBufferSubData(GL_SHADER_STORAGE_BUFFER, 0, needed, records.data());
        }
        glBindBuffer(GL_SHADER_STORAGE_BUFFER, 0);
        glBindBufferBase(GL_SHADER_STORAGE_BUFFER, kInstanceBinding, recordSsbo);
    }
    for (const Run& run : runs) {
        const GpuModel& g = *groups[run.group].g;
        const Inst& in = *groups[run.group].first; // the group's model and tint
        const art::ArtModel& m = *in.model;
        glUniform1i(locInstBase, run.base);
        for (const GpuPrim& p : g.meshes[run.mesh]) {
            const art::Material& mat = p.material >= 0 && p.material < (int)m.materials.size() ? m.materials[p.material] : plain;
            auto tex = [&](int image) { return image >= 0 && image < (int)g.textures.size() ? g.textures[image] : 0u; };
            const unsigned tb = tex(mat.baseColorImage), tn = tex(mat.normalImage), tm = tex(mat.metalRoughImage), te = tex(mat.emissiveImage);
            const float cutoff = mat.alpha == art::Material::Alpha::Opaque ? -1.0f : mat.alphaCutoff; // Blend draws as Mask for now
            glUniform1f(locCutoff, cutoff);
            if (const float* t = in.tint.rgbFor(p.material))
                glUniform4f(locBase, mat.baseColor[0] * t[0], mat.baseColor[1] * t[1], mat.baseColor[2] * t[2], mat.baseColor[3]);
            else
                glUniform4fv(locBase, 1, mat.baseColor);
            if (tb) BindTexture(kUnitBase, tb);
            if (withMaterial) {
                const float* ec = p.material >= 0 && p.material == in.tint.glowMaterial ? in.tint.glowRgb : mat.emissive; // (#2773)
                const float es = mat.emissiveStrength * in.tint.emissive;
                const float em[3] = { ec[0] * es, ec[1] * es, ec[2] * es };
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
            else { glEnable(GL_CULL_FACE); glFrontFace(run.mirrored ? GL_CW : GL_CCW); }
            glBindVertexArray(p.vao);
            glDrawElementsInstanced(GL_TRIANGLES, p.indexCount, GL_UNSIGNED_INT, nullptr, run.count);
            ++primDraws;
        }
    }
    glBindVertexArray(0);
    glFrontFace(GL_CCW);
    glEnable(GL_CULL_FACE);
    glActiveTexture(GL_TEXTURE0);
    // (#4846) per call: the lit flush, each depth cascade, or the viewmodel
    Profiler_Counter(withMaterial ? "art lit instances" : "art depth instances", drawn);
    Profiler_Counter(withMaterial ? "art lit prim draws" : "art depth prim draws", primDraws);
    return drawn;
}

void Add(Batch& b, const std::shared_ptr<const art::ArtModel>& model, const Matrix& toRender, const ArtTint& tint, const art::Pose* pose) {
    Inst in{ model, toRender, tint };
    in.sunShut = Scene_SunShutAt({ toRender.m12, toRender.m13, toRender.m14 }); // (#4881)
    const art::ArtModel& m = *model;
    if (pose && pose->local.size() != m.nodes.size()) pose = nullptr; // a pose from before a reload: the rest pose
    if (pose || !m.skins.empty()) {
        art::Pose rest;
        if (!pose) { art::RestPose(m, rest); pose = &rest; }
        in.globalBase = (int)b.globalPool.size();
        b.globalPool.resize(b.globalPool.size() + m.nodes.size());
        art::NodeGlobals(m, *pose, &b.globalPool[in.globalBase]);
        for (size_t s = 0; s < m.skins.size(); ++s) {
            const int base = (int)b.jointPool.size();
            b.jointPool.resize(b.jointPool.size() + m.skins[s].joints.size());
            art::JointMatrices(m, (int)s, *pose, &b.jointPool[base], &b.globalPool[in.globalBase]);
            in.skinBase.push_back(base);
        }
    }
    b.insts.push_back(std::move(in));
}
}

void ArtDraw_Submit(const std::shared_ptr<const art::ArtModel>& model, const Matrix& toRender, const ArtTint& tint, const art::Pose* pose) {
    if (model) Add(queued, model, toRender, tint, pose);
}

void ArtDraw_DrawDepth(const Matrix& viewProj) {
    if (queued.insts.empty()) return;
    LoadShaders();
    if (depth.shader.id == 0) return;
    PROFILE_SCOPE("artdraw:depth"); // (#4846)
    rlDrawRenderBatchActive();
    rlEnableShader(depth.shader.id);
    DrawAll(queued, depth.shader, viewProj, false);
    rlDisableShader();
}

void ArtDraw_Flush(Scene& world) {
    lastCount = 0;
    for (auto it = cache.begin(); it != cache.end();) { // models no longer held (unloaded, or replaced by a reload)
        if (it->second.src.expired()) { Release(it->second); it = cache.erase(it); } else ++it;
    }
    if (queued.insts.empty()) return;
    LoadShaders();
    if (lit.shader.id == 0) { queued.insts.clear(); return; }
    PROFILE_SCOPE("artdraw:lit"); // (#4846)
    rlDrawRenderBatchActive();
    const Matrix viewProj = MatrixMultiply(rlGetMatrixModelview(), rlGetMatrixProjection());
    InstanceBatch_BindLighting(world, lit.shader);
    lastCount = DrawAll(queued, lit.shader, viewProj, true);
    rlDisableShader();
    queued.insts.clear();
}

int ArtDraw_DrawNow(const std::shared_ptr<const art::ArtModel>& model, const Matrix& toView, float light, const ArtTint& tint, const art::Pose* pose) {
    if (!model) return 0;
    LoadShaders();
    if (lit.shader.id == 0) return 0;
    now.clear();
    Add(now, model, toView, tint, pose);
    rlDrawRenderBatchActive();
    const bool cullWasOn = glIsEnabled(GL_CULL_FACE); // the viewmodel draws its boxes without culling: keep the caller's state
    rlEnableShader(lit.shader.id);
    const Matrix viewProj = MatrixMultiply(rlGetMatrixModelview(), rlGetMatrixProjection());
    const int drawn = DrawAll(now, lit.shader, viewProj, true, std::max(0.0f, std::isfinite(light) ? light : 0.0f));
    rlDisableShader();
    if (!cullWasOn) glDisable(GL_CULL_FACE);
    now.insts.clear();
    return drawn;
}

void ArtDraw_BeginFrame() { queued.clear(); }

int ArtDraw_LastCount() { return lastCount; }
int ArtDraw_CachedModels() { return (int)cache.size(); }

void ArtDraw_Unload() {
    for (auto& kv : cache) Release(kv.second);
    cache.clear();
    queued.release(); now.release();
    if (recordSsbo) { glDeleteBuffers(1, &recordSsbo); recordSsbo = 0; }
    recordCapacity = 0;
    groups.clear(); runs.clear(); records.clear();
    lit.unload(); depth.unload();
    shadersLoaded = false;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2454): several tinted materials an instance (the avatar's suit and accent) ----
#include "unit_helpers.h"

TEST(ArtTint, FourMaterialsAndTheRestUntinted) {
    ArtTint t;
    EXPECT_EQ(t.rgbFor(0), nullptr); // a default tint tints nothing
    EXPECT_TRUE(t.add(2, 0.5f, 0.25f, 1.0f));
    EXPECT_TRUE(t.add(5, 0.1f, 0.2f, 0.3f));
    EXPECT_TRUE(t.add(0, 1.0f, 0.0f, 0.0f));
    EXPECT_TRUE(t.add(7, 0.0f, 1.0f, 0.0f));
    EXPECT_FALSE(t.add(9, 1.0f, 1.0f, 1.0f)); // a fifth: full
    EXPECT_FALSE(t.add(-1, 1.0f, 1.0f, 1.0f));
    ASSERT_NE(t.rgbFor(2), nullptr);
    EXPECT_FLOAT_EQ(t.rgbFor(2)[1], 0.25f);
    ASSERT_NE(t.rgbFor(5), nullptr);
    EXPECT_FLOAT_EQ(t.rgbFor(5)[2], 0.3f);
    ASSERT_NE(t.rgbFor(7), nullptr);
    EXPECT_FLOAT_EQ(t.rgbFor(7)[1], 1.0f);
    EXPECT_EQ(t.rgbFor(9), nullptr);
    EXPECT_EQ(t.rgbFor(-1), nullptr);
}

TEST(ArtTint, TheFirstFieldsStillWorkAlone) {
    ArtTint t; // as callers before add() set it
    t.material = 1; t.rgb[0] = 0.2f;
    ASSERT_NE(t.rgbFor(1), nullptr);
    EXPECT_FLOAT_EQ(t.rgbFor(1)[0], 0.2f);
    EXPECT_TRUE(t.add(3, 0.0f, 0.0f, 1.0f)); // goes to the next slot, the first stays
    EXPECT_FLOAT_EQ(t.rgbFor(1)[0], 0.2f);
    EXPECT_FLOAT_EQ(t.rgbFor(3)[2], 1.0f);
}
#endif
