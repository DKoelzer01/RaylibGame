// Gaussian splat upload and unsorted draw (#3834 step 2). See splatrender.h.
#include "splatrender.h"
#include "scene.h"
#include "envflag.h"
#include "glcaps.h"
#include "gpumem.h"

#include "external/glad.h"
#include <rlgl.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <random>

namespace {
    GLuint g_vbo = 0, g_vao = 0;
    bool g_ready = false;
    int g_count = 0;       // splats uploaded now
    int g_lastCount = 0;   // splats drawn in the last Draw call
    HotShader g_shader{};
    constexpr int kSplatBinding = 21; // splat.vs's SSBO (bindings 0-15 compute, 20 art joints)
    constexpr int kQuadVerts = 4;     // glDrawArraysInstanced's per-instance vertex count (the quad)
}

bool SplatRender_Enabled() { return EnvFlagOr("RAYLIBGAME_SPLATS", false); }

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
    g_ready = true;
    return true;
}

void SplatRender_Shutdown() {
    if (!g_ready) return;
    {
        GpuMemTag tag("splats");
        if (g_vbo) { glDeleteBuffers(1, &g_vbo); g_vbo = 0; }
        if (g_vao) { glDeleteVertexArrays(1, &g_vao); g_vao = 0; }
    }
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
}

void SplatRender_Draw(Matrix view, Matrix projection, Vector3 renderOrigin) {
    if (!g_ready || g_count <= 0) return;
    g_shader.reloadIfChanged();
    if (!g_shader.shader.id) return;
    rlDrawRenderBatchActive();
    rlEnableShader(g_shader.shader.id);
    // Uniforms do not survive a reload: look them up and set them every call.
    const int locView = GetShaderLocation(g_shader.shader, "uView");
    const int locProj = GetShaderLocation(g_shader.shader, "uProj");
    const int locOrigin = GetShaderLocation(g_shader.shader, "uRenderOrigin");
    rlSetUniformMatrix(locView, view);
    rlSetUniformMatrix(locProj, projection);
    if (locOrigin >= 0) glUniform3f(locOrigin, renderOrigin.x, renderOrigin.y, renderOrigin.z);
    glBindBufferBase(GL_SHADER_STORAGE_BUFFER, kSplatBinding, g_vbo);
    GLint prevVao = 0;
    glGetIntegerv(GL_VERTEX_ARRAY_BINDING, &prevVao);
    glBindVertexArray(g_vao);
    // Additive: splats blend over each other in whatever order they arrive, so none are culled and none write depth.
    const GLboolean cull = glIsEnabled(GL_CULL_FACE);
    glDisable(GL_CULL_FACE);
    glEnable(GL_BLEND);
    glBlendFunc(GL_ONE, GL_ONE);
    rlDisableDepthMask(); // the depth test stays on
    glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, kQuadVerts, g_count);
    if (cull) glEnable(GL_CULL_FACE);
    rlSetBlendMode(RL_BLEND_ALPHA);
    rlEnableDepthMask();
    glBindVertexArray((GLuint)prevVao);
    rlDisableShader();
    g_lastCount = g_count;
}

int SplatRender_LastCount() { return g_lastCount; }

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
    SplatRender_Shutdown();
#ifndef _WIN32
    unsetenv("RAYLIBGAME_SPLATS");
#else
    _putenv_s("RAYLIBGAME_SPLATS", "");
#endif
}
#endif // RAYLIBGAME_UNIT_TESTS
