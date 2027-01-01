// Gaussian splat upload, GPU depth sort and draw (#3834 steps 2-3). See splatrender.h.
#include "splatrender.h"
#include "scene.h"
#include "envflag.h"
#include "glcaps.h"
#include "gpumem.h"
#include "gpucompute.h"
#include "gputimer.h"

#include "external/glad.h"
#include <rlgl.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <random>
#include <string>

namespace {
    GLuint g_vbo = 0, g_vao = 0;
    bool g_ready = false;
    int g_count = 0;       // splats uploaded now
    int g_lastCount = 0;   // splats drawn in the last Draw call
    HotShader g_shader{};
    constexpr int kSplatBinding = 21; // splat.vs's SSBO (bindings 0-15 compute, 20 art joints)
    ComputeProgram g_keysProg, g_sortProg;
    ComputeBuffer g_keys, g_idx, g_scratch; // keys: n uints; idx: 2n (ping-pong regions); scratch: 256 x 256 digit counters
    bool g_sortOk = false;                  // both compute programs loaded: the draw reads the sorted index, else identity
    int g_sortedCount = 0;
    constexpr int kSortBinding = 22, kIdxBinding = 23, kScratchBinding = 24; // splat_keys.comp / splat_sort.comp / splat.vs
    constexpr unsigned kScratchBytes = 256u * 256u * 4u;
    constexpr int kQuadVerts = 4;     // glDrawArraysInstanced's per-instance vertex count (the quad)
}

bool SplatRender_Enabled() { return EnvFlagOr("RAYLIBGAME_SPLATS", false); }

bool SplatRender_SortEnabled() { return EnvFlagOr("RAYLIBGAME_SPLAT_SORT", true); }

int SplatRender_TestCount() {
    const char* e = std::getenv("RAYLIBGAME_SPLAT_COUNT");
    const int n = e ? std::atoi(e) : 0;
    return n > 0 ? n : 3000;
}

bool SplatRender_Init() {
    if (!SplatRender_Enabled()) return false;
    if (g_ready) return true;
    // The SSBO path needs 4.3; below that there is no cloud to draw.
    const GLCaps& caps = GL_Caps(); // GL_Caps() returns the cached struct by const reference
    if (caps.major < 4 || (caps.major == 4 && caps.minor < 3)) return false;
    {
        GpuMemTag tag("splats"); // VRAM accounting (#302)
        glGenBuffers(1, &g_vbo);
        glGenVertexArrays(1, &g_vao);
    }
    g_shader.vsPath = "resources/splat.vs";
    g_shader.fsPath = "resources/splat.fs";
    g_shader.reloadIfChanged(true);
    // The sort programs load once (compute programs have no hot reload); without them the index buffer stays identity.
    g_sortOk = Compute_Available() && g_keysProg.load("resources/compute/splat_keys.comp") && g_sortProg.load("resources/compute/splat_sort.comp");
    g_ready = true;
    return true;
}

void SplatRender_Shutdown() {
    if (!g_ready) return;
    {
        GpuMemTag tag("splats");
        if (g_vbo) { glDeleteBuffers(1, &g_vbo); g_vbo = 0; }
        if (g_vao) { glDeleteVertexArrays(1, &g_vao); g_vao = 0; }
        g_keys.destroy(); g_idx.destroy(); g_scratch.destroy();
    }
    if (g_keysProg.id) g_keysProg.unload();
    if (g_sortProg.id) g_sortProg.unload();
    g_sortOk = false;
    g_sortedCount = 0;
    g_shader.unload();
    g_ready = false;
    g_count = 0;
    g_lastCount = 0;
}

void SplatRender_Upload(const std::vector<Splat>& splats) {
    if (!g_ready) return;
    g_count = (int)splats.size();
    if (g_count <= 0) return;
    GpuMemTag tag("splats");
    glBindBuffer(GL_SHADER_STORAGE_BUFFER, g_vbo);
    glBufferData(GL_SHADER_STORAGE_BUFFER, (GLsizeiptr)g_count * sizeof(Splat), splats.data(), GL_STATIC_DRAW);
    glBindBuffer(GL_SHADER_STORAGE_BUFFER, 0);
    // The index buffer the vertex shader always reads: 2n entries (the sort ping-pongs), the first n an identity ordering.
    std::vector<uint32_t> identity((size_t)g_count);
    for (int i = 0; i < g_count; ++i) identity[(size_t)i] = (uint32_t)i;
    g_idx.destroy();
    g_idx.create((unsigned)g_count * 2u * 4u, nullptr);
    g_idx.upload(identity.data(), (unsigned)g_count * 4u);
    if (g_sortOk) {
        g_keys.destroy(); g_scratch.destroy();
        g_keys.create((unsigned)g_count * 4u, nullptr);
        g_scratch.create(kScratchBytes, nullptr);
    }
}

// The per-frame sort: keys, then 4 digits x (histogram, scan, scatter). ComputeProgram::dispatch ends each with a
// glMemoryBarrier(GL_SHADER_STORAGE_BARRIER_BIT | ...), so the next pass and the draw see the writes. Even pass count:
// the result ends back in region 0 of the index buffer.
static void SortOnGpu(Matrix view, Vector3 renderOrigin) {
    glBindBufferBase(GL_SHADER_STORAGE_BUFFER, kSplatBinding, g_vbo); g_keys.bind(kSortBinding); g_idx.bind(kIdxBinding); g_scratch.bind(kScratchBinding);
    g_keysProg.use();
    rlSetUniformMatrix(g_keysProg.uniform("uView"), view);
    g_keysProg.setVec3("uRenderOrigin", renderOrigin.x, renderOrigin.y, renderOrigin.z);
    g_keysProg.dispatch(((unsigned)g_count + 255u) / 256u);
    g_sortProg.use();
    g_sortProg.setUint("uCount", (unsigned)g_count);
    for (int digit = 0; digit < 4; ++digit) {
        g_sortProg.setInt("uDigit", digit);
        g_sortProg.setUint("uSrcBase", (digit & 1) ? (unsigned)g_count : 0u);
        g_sortProg.setUint("uDstBase", (digit & 1) ? 0u : (unsigned)g_count);
        for (int pass = 0; pass < 3; ++pass) { g_sortProg.setInt("uPass", pass); g_sortProg.dispatch(1); }
    }
    rlDisableShader();
    g_sortedCount = g_count;
}

void SplatRender_Draw(Matrix view, Matrix projection, Vector3 renderOrigin) {
    if (!g_ready || g_count <= 0) return;
    g_shader.reloadIfChanged();
    if (!g_shader.shader.id) return;
    rlDrawRenderBatchActive();
    g_sortedCount = 0;
    // Skipped, the draw reads whatever region 0 holds: Upload's identity, or the last sort's result if the flag was flipped
    // mid-run. Either is a permutation of the splats, which is all the additive blend needs.
    if (g_sortOk && SplatRender_SortEnabled()) SortOnGpu(view, renderOrigin);
    GpuTimer_Mark("splat:srt");
    rlEnableShader(g_shader.shader.id);
    // Uniforms do not survive a reload: look them up and set them every call.
    const int locView = GetShaderLocation(g_shader.shader, "uView");
    const int locProj = GetShaderLocation(g_shader.shader, "uProj");
    const int locOrigin = GetShaderLocation(g_shader.shader, "uRenderOrigin");
    rlSetUniformMatrix(locView, view);
    rlSetUniformMatrix(locProj, projection);
    if (locOrigin >= 0) glUniform3f(locOrigin, renderOrigin.x, renderOrigin.y, renderOrigin.z);
    glBindBufferBase(GL_SHADER_STORAGE_BUFFER, kSplatBinding, g_vbo);
    g_idx.bind(kIdxBinding);
    GLint prevVao = 0;
    glGetIntegerv(GL_VERTEX_ARRAY_BINDING, &prevVao);
    glBindVertexArray(g_vao);
    // Additive for now (GL_ONE, GL_ONE) so the picture is order independent; the back-to-front order is what a later
    // alpha-over step needs. Nothing is culled and none write depth.
    const GLboolean cull = glIsEnabled(GL_CULL_FACE);
    glDisable(GL_CULL_FACE);
    glEnable(GL_BLEND);
    glBlendFunc(GL_ONE, GL_ONE);
    rlDisableDepthMask(); // the depth test stays on
    glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, kQuadVerts, g_count);
    if (cull) glEnable(GL_CULL_FACE);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA); // rlSetBlendMode is a no-op here: rlgl still records ALPHA
    rlEnableDepthMask();
    glBindVertexArray((GLuint)prevVao);
    rlDisableShader();
    GpuTimer_Mark("splat:draw");
    g_lastCount = g_count;
}

int SplatRender_LastCount() { return g_lastCount; }
int SplatRender_SortedCount() { return g_sortedCount; }

uint32_t SplatDepthKey(float viewZ) {
    uint32_t bits;
    std::memcpy(&bits, &viewZ, sizeof bits);
    return (bits & 0x80000000u) ? ~bits : (bits | 0x80000000u);
}

std::vector<uint32_t> SplatSortOrder(const std::vector<Splat>& splats, Matrix view, Vector3 renderOrigin) {
    std::vector<uint32_t> keys(splats.size()), order(splats.size());
    for (size_t i = 0; i < splats.size(); ++i) {
        const Splat& s = splats[i];
        const float x = s.px - renderOrigin.x, y = s.py - renderOrigin.y, z = s.pz - renderOrigin.z;
        keys[i] = SplatDepthKey(view.m2 * x + view.m6 * y + view.m10 * z + view.m14); // view z, as splat_keys.comp
        order[i] = (uint32_t)i;
    }
    std::stable_sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) { return keys[a] < keys[b]; });
    return order;
}

std::vector<Splat> SplatTestCloud(int count, uint32_t seed, Vector3 center) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<float> u(0.f, 1.f);
    std::vector<Splat> out;
    if (count < 0) count = 0;
    out.reserve((size_t)count);
    auto encode = [](float c) -> int8_t {
        int v = (int)std::lround(c * 127.0f);
        if (v > 127) v = 127;
        if (v < -127) v = -127;
        return (int8_t)v;
    };
    for (int i = 0; i < count; ++i) {
        Splat s{};
        // Uniform in the unit ball: cbrt of the radius, cos of the polar angle.
        const float z = u(rng) * 2.0f - 1.0f;
        const float ang = u(rng) * 6.2831853f;
        const float rad = 2.0f * std::cbrt(u(rng));
        const float ring = std::sqrt(std::max(0.0f, 1.0f - z * z));
        s.px = center.x + rad * ring * std::cos(ang);
        s.py = center.y + rad * ring * std::sin(ang);
        s.pz = center.z + rad * z;
        s.sx = s.sy = s.sz = 0.05f + 0.25f * u(rng);
        // Shoemake's random unit quaternion.
        const float u1 = u(rng), u2 = u(rng), u3 = u(rng);
        float qw = std::sqrt(1.0f - u1) * std::sin(6.2831853f * u2);
        float qx = std::sqrt(1.0f - u1) * std::cos(6.2831853f * u2);
        float qy = std::sqrt(u1) * std::sin(6.2831853f * u3);
        float qz = std::sqrt(u1) * std::cos(6.2831853f * u3);
        const float ql = std::sqrt(qw * qw + qx * qx + qy * qy + qz * qz);
        if (ql > 0.0f) { qw /= ql; qx /= ql; qy /= ql; qz /= ql; }
        s.qw = encode(qw); s.qx = encode(qx); s.qy = encode(qy); s.qz = encode(qz);
        s.r = (uint8_t)(100 + 155 * u(rng));
        s.g = (uint8_t)(100 + 155 * u(rng));
        s.b = (uint8_t)(100 + 155 * u(rng));
        s.opacity = (uint8_t)(150 + 105 * u(rng));
        out.push_back(s);
    }
    return out;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(SplatRender, TestCloudIsDeterministicAndSane) {
    const std::vector<Splat> a = SplatTestCloud(500, 3834, Vector3{ 0, 0, 0 });
    const std::vector<Splat> b = SplatTestCloud(500, 3834, Vector3{ 0, 0, 0 });
    ASSERT_EQ(a.size(), (size_t)500);
    ASSERT_EQ(b.size(), (size_t)500);
    EXPECT_EQ(std::memcmp(a.data(), b.data(), a.size() * sizeof(Splat)), 0);
    for (const Splat& s : a) {
        const float len = std::sqrt(s.px * s.px + s.py * s.py + s.pz * s.pz);
        EXPECT_TRUE(std::isfinite(s.px) && std::isfinite(s.py) && std::isfinite(s.pz)) << "position";
        EXPECT_LE(len, 2.5f) << "splat at " << len << " m from the centre";
        EXPECT_GE(s.sx, 0.05f); EXPECT_LE(s.sx, 0.3f);
        EXPECT_EQ(s.sx, s.sy); EXPECT_EQ(s.sy, s.sz);
        const double q = std::sqrt((double)s.qw * s.qw + (double)s.qx * s.qx + (double)s.qy * s.qy + (double)s.qz * s.qz);
        EXPECT_NEAR(q, 127, 3) << "decoded quaternion length";
        EXPECT_GE((int)s.opacity, 150); EXPECT_LE((int)s.opacity, 255);
    }
}

TEST(SplatRender, TestCloudCentresOnTheGivenPoint) {
    const Vector3 center{ 1000, -500, 250 };
    const std::vector<Splat> a = SplatTestCloud(500, 7, center);
    ASSERT_EQ(a.size(), (size_t)500);
    double mx = 0, my = 0, mz = 0;
    for (const Splat& s : a) {
        mx += s.px; my += s.py; mz += s.pz;
        const Vector3 d{ s.px - center.x, s.py - center.y, s.pz - center.z };
        EXPECT_LE(std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z), 2.5f) << "splat outside the 2 m ball";
    }
    mx /= (double)a.size(); my /= (double)a.size(); mz /= (double)a.size();
    EXPECT_NEAR(mx, center.x, 0.5); EXPECT_NEAR(my, center.y, 0.5); EXPECT_NEAR(mz, center.z, 0.5);
}

TEST(SplatRender, DepthKeyIsMonotonicOverFloats) {
    const float v[] = { -1e30f, -1000.0f, -2.5f, -1e-20f, -0.0f, 0.0f, 1e-20f, 0.5f, 3.0f, 1e6f, 1e30f };
    for (size_t i = 0; i + 1 < sizeof v / sizeof v[0]; ++i) {
        if (v[i] == v[i + 1]) continue; // -0 and +0 compare equal; their keys are checked below
        EXPECT_LT(SplatDepthKey(v[i]), SplatDepthKey(v[i + 1])) << v[i] << " < " << v[i + 1];
    }
    EXPECT_LT(SplatDepthKey(-0.0f), SplatDepthKey(0.0f)) << "-0 and +0 may tie in value but must not invert";
}

TEST(SplatRender, SortOrderIsBackToFrontAndStable) {
    const std::vector<Splat> cloud = SplatTestCloud(300, 3834, Vector3{ 0, 0, -6 });
    Matrix view{}; // identity: the camera at the origin looking down -z
    view.m0 = view.m5 = view.m10 = view.m15 = 1.0f;
    const std::vector<uint32_t> order = SplatSortOrder(cloud, view, Vector3{});
    ASSERT_EQ(order.size(), cloud.size());
    std::vector<bool> seen(cloud.size(), false);
    for (uint32_t i : order) { ASSERT_LT(i, cloud.size()); EXPECT_FALSE(seen[i]) << "index twice"; seen[i] = true; }
    for (size_t k = 0; k + 1 < order.size(); ++k)
        EXPECT_LE(cloud[order[k]].pz, cloud[order[k + 1]].pz) << "z ascending = far (-z) first";
    EXPECT_EQ(order, SplatSortOrder(cloud, view, Vector3{})) << "deterministic";
    std::vector<Splat> twins(4, cloud[0]); // equal depths keep index order
    EXPECT_EQ(SplatSortOrder(twins, view, Vector3{}), (std::vector<uint32_t>{ 0, 1, 2, 3 }));
}

TEST(SplatRender, EnabledFollowsTheEnvFlag) {
    const char* name = "RAYLIBGAME_SPLATS";
    const char* saved = getenv(name);
    auto setV = [name](const char* v) {
#ifdef _WIN32
        _putenv_s(name, v);
#else
        setenv(name, v, 1);
#endif
    };
#ifndef _WIN32
    unsetenv(name);
    EXPECT_FALSE(SplatRender_Enabled()) << "unset: the default";
#endif
    setV("1"); EXPECT_TRUE(SplatRender_Enabled());
    setV("0"); EXPECT_FALSE(SplatRender_Enabled());
    setV("false"); EXPECT_FALSE(SplatRender_Enabled());
    setV("off"); EXPECT_FALSE(SplatRender_Enabled());
#ifdef _WIN32
    setV(saved ? saved : "");
#endif
}

TEST(SplatRender, SortSkipFollowsTheEnvFlag) {
    const char* name = "RAYLIBGAME_SPLAT_SORT";
    const char* e = getenv(name);
    const std::string saved = e ? e : "";
    auto setV = [name](const char* v) {
#ifdef _WIN32
        _putenv_s(name, v);
#else
        if (*v) setenv(name, v, 1); else unsetenv(name);
#endif
    };
    setV(""); EXPECT_TRUE(SplatRender_SortEnabled()) << "unset: sorts";
    setV("0"); EXPECT_FALSE(SplatRender_SortEnabled());
    setV("1"); EXPECT_TRUE(SplatRender_SortEnabled());
    setV(saved.c_str());
}

TEST(SplatRender, DisabledInitAndDrawTouchNoGL) {
#ifndef _WIN32
    unsetenv("RAYLIBGAME_SPLATS");
#else
    _putenv_s("RAYLIBGAME_SPLATS", "0");
#endif
    EXPECT_FALSE(SplatRender_Init()); // no GL context in unit tests: none of these may call GL
    SplatRender_Upload({ Splat{} });
    SplatRender_Draw(Matrix{}, Matrix{}, Vector3{});
    EXPECT_EQ(SplatRender_LastCount(), 0);
    EXPECT_EQ(SplatRender_SortedCount(), 0);
    SplatRender_Shutdown();
#ifndef _WIN32
    unsetenv("RAYLIBGAME_SPLATS");
#else
    _putenv_s("RAYLIBGAME_SPLATS", "");
#endif
}
#endif // RAYLIBGAME_UNIT_TESTS
