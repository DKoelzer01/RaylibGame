// (#5000) GPU spark splats. See splatfx.h.
#include "splatfx.h"
#include "envflag.h"
#include "glcaps.h"
#include "gpucompute.h"
#include "gpumem.h"
#include "gputimer.h"
#include "scene.h"
#include "worldtypes.h"

#include "external/glad.h"
#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <cstddef>
#include <vector>

static_assert(sizeof(SplatSpark) == 48, "std430 layout of splat_fx.comp / splat_fx.vs");

namespace {
    constexpr int kSparkBinding = 25; // 21-24 are the splat renderer's
    std::vector<SplatSpark> pending;  // ring once full: pendingNext is the oldest
    size_t pendingNext = 0;
    uint64_t slotBody[kSplatFxBodies] = {};
    int slots = 0;
    float remaining = 0.0f; // s until the longest-lived spark is gone
    float ageDue = 0.0f;    // s not yet applied on the GPU
    bool stale = true;      // the buffer may hold sparks of an earlier run: zero it before the next upload
    int cursor = 0, lastDrawn = 0;
    bool failed = false, ready = false;
    ComputeProgram program;
    ComputeBuffer sparks;
    GLuint vao = 0;
    HotShader shader{};

    void Forget() {
        pending.clear();
        pendingNext = 0;
        slots = 0;
        remaining = ageDue = 0.0f;
        cursor = 0;
        stale = true;
    }
}

bool SplatFx_Enabled() { return EnvFlagOr("RAYLIBGAME_SPLAT_FX", false); }

int SplatFx_BodySlot(uint64_t bodyId) {
    if (failed || !SplatFx_Enabled()) return -1;
    for (int i = 0; i < slots; ++i)
        if (slotBody[i] == bodyId) return i;
    if (slots >= kSplatFxBodies) return -1;
    slotBody[slots] = bodyId;
    return slots++;
}

void SplatFx_Push(const SplatSpark& s) {
    if (pending.size() < (size_t)kSplatFxCapacity) pending.push_back(s);
    else { pending[pendingNext] = s; pendingNext = (pendingNext + 1) % pending.size(); }
    remaining = std::max(remaining, s.life - s.age);
}

void SplatFx_Update(float dt) {
    if (dt <= 0.0f || remaining <= 0.0f) return;
    dt = std::min(dt, 0.1f); // as Particles_Update
    remaining -= dt;
    ageDue += dt;
    if (remaining <= 0.0f) Forget(); // all dead: no GL work until the next spark
}

int SplatFx_Pending() { return (int)pending.size(); }
bool SplatFx_Active() { return remaining > 0.0f; }
int SplatFx_LastDrawn() { return lastDrawn; }
void SplatFx_Clear() { Forget(); lastDrawn = 0; }

bool SplatFx_Init() {
    if (failed || !SplatFx_Enabled()) return false;
    if (ready) return true;
    const GLCaps& caps = GL_Caps();
    shader.vsPath = "resources/splat_fx.vs";
    shader.fsPath = "resources/splat.fs";
    bool ok = (caps.major > 4 || (caps.major == 4 && caps.minor >= 3)) && Compute_Available() && program.load("resources/compute/splat_fx.comp");
    if (ok) { shader.reloadIfChanged(true); ok = shader.shader.id > 0; }
    if (!ok) { // the CPU pool takes the sparks from here on
        TraceLog(LOG_WARNING, "splat fx: unavailable, sparks stay on the CPU");
        if (program.id) program.unload();
        shader.unload();
        failed = true;
        Forget();
        return false;
    }
    GpuMemTag tag("splats");
    sparks.create(kSplatFxCapacity * sizeof(SplatSpark), nullptr);
    glGenVertexArrays(1, &vao);
    ready = true;
    stale = true;
    return true;
}

void SplatFx_Unload() {
    SplatFx_Clear();
    if (ready) {
        GpuMemTag tag("splats");
        sparks.destroy();
        glDeleteVertexArrays(1, &vao);
        vao = 0;
        program.unload();
        shader.unload();
    }
    ready = failed = false;
}

// Appends the queued sparks to the GPU ring, overwriting the oldest.
static void Upload() {
    if (stale) { // zeroed: age 0 >= life 0, dead
        const std::vector<SplatSpark> zero(kSplatFxCapacity);
        sparks.upload(zero.data(), (unsigned)(zero.size() * sizeof(SplatSpark)));
        stale = false;
    }
    const int n = (int)pending.size();
    const int first = std::min(n, kSplatFxCapacity - cursor);
    if (first > 0) sparks.upload(pending.data(), first * sizeof(SplatSpark), cursor * sizeof(SplatSpark));
    if (n > first) sparks.upload(pending.data() + first, (n - first) * sizeof(SplatSpark), 0);
    cursor = (cursor + n) % kSplatFxCapacity;
    pending.clear();
    pendingNext = 0;
}

void SplatFx_Draw(Scene& world, float gravity, float drag) {
    lastDrawn = 0;
    if (remaining <= 0.0f || !SplatFx_Init()) return;
    shader.reloadIfChanged();
    if (!shader.shader.id) return;
    rlDrawRenderBatchActive();

    // Per body slot: local -> render space (columns: the rotated axes, then the centre), and its gravity (< 0: it is gone).
    float body[kSplatFxBodies][16] = {};
    float g[kSplatFxBodies] = {};
    for (int i = 0; i < slots; ++i) {
        const Planetoid* b = Planetoid::find(slotBody[i]);
        if (!b) { g[i] = -1.0f; continue; }
        const Vector3 cols[4] = { b->dirToWorld({ 1, 0, 0 }), b->dirToWorld({ 0, 1, 0 }), b->dirToWorld({ 0, 0, 1 }),
                                  (b->toWorldD(DVec3(Vector3{ 0, 0, 0 })) - world.renderOrigin).toFloat() };
        for (int c = 0; c < 4; ++c) { body[i][c * 4] = cols[c].x; body[i][c * 4 + 1] = cols[c].y; body[i][c * 4 + 2] = cols[c].z; }
        body[i][15] = 1.0f;
        g[i] = b->surfaceGravity * gravity;
    }

    // Age what is already there, then add the new sparks (age 0, at their spawn point).
    if (stale) Upload();
    sparks.bind(kSparkBinding);
    if (ageDue > 0.0f) {
        program.use();
        program.setFloat("uAge", ageDue);
        program.setFloat("uDt", std::min(ageDue, 0.1f));
        program.setFloat("uDrag", drag);
        glUniform1fv(program.uniform("uGravity"), kSplatFxBodies, g);
        program.dispatch((kSplatFxCapacity + 63) / 64);
        rlDisableShader();
        ageDue = 0.0f;
    }
    if (!pending.empty()) Upload();

    const unsigned id = shader.shader.id;
    rlEnableShader(id);
    rlSetUniformMatrix(GetShaderLocation(shader.shader, "uView"), rlGetMatrixModelview());
    rlSetUniformMatrix(GetShaderLocation(shader.shader, "uProj"), rlGetMatrixProjection());
    glUniformMatrix4fv(glGetUniformLocation(id, "uBody"), kSplatFxBodies, GL_FALSE, &body[0][0]);
    sparks.bind(kSparkBinding);
    GLint prevVao = 0;
    glGetIntegerv(GL_VERTEX_ARRAY_BINDING, &prevVao);
    glBindVertexArray(vao);
    const GLboolean cull = glIsEnabled(GL_CULL_FACE);
    glDisable(GL_CULL_FACE);
    glEnable(GL_BLEND);
    glBlendFunc(GL_ONE, GL_ONE); // order independent: no sort
    rlDisableDepthMask();
    glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, 4, kSplatFxCapacity);
    if (cull) glEnable(GL_CULL_FACE);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA); // rlSetBlendMode is a no-op here: rlgl still records ALPHA
    rlEnableDepthMask();
    glBindVertexArray((GLuint)prevVao);
    rlDisableShader();
    GpuTimer_Mark("splat:fx");
    lastDrawn = kSplatFxCapacity;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <fstream>
#include <iterator>
#include <string>

namespace {
void SetSplatFx(const char* v) {
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_SPLAT_FX", v);
#else
    if (*v) setenv("RAYLIBGAME_SPLAT_FX", v, 1); else unsetenv("RAYLIBGAME_SPLAT_FX");
#endif
}
struct FlagScope { // restores the variable and leaves no queued sparks
    std::string saved = getenv("RAYLIBGAME_SPLAT_FX") ? getenv("RAYLIBGAME_SPLAT_FX") : "";
    explicit FlagScope(const char* v) { SetSplatFx(v); SplatFx_Clear(); }
    ~FlagScope() { SetSplatFx(saved.c_str()); SplatFx_Clear(); }
};
}

TEST(SplatFx, OffByDefaultSoSparksStayOnTheCpu) {
    FlagScope flag("");
    EXPECT_FALSE(SplatFx_Enabled());
    EXPECT_EQ(SplatFx_BodySlot(1), -1);
    EXPECT_FALSE(SplatFx_Init()); // no GL context here: off must not touch GL
}

TEST(SplatFx, BodySlotsAreStableAndLimited) {
    FlagScope flag("1");
    for (int i = 0; i < kSplatFxBodies; ++i) EXPECT_EQ(SplatFx_BodySlot(100 + i), i);
    EXPECT_EQ(SplatFx_BodySlot(100), 0) << "the same body keeps its slot";
    EXPECT_EQ(SplatFx_BodySlot(999), -1) << "full: that body's sparks go to the CPU pool";
}

TEST(SplatFx, QueueIsBoundedAndGoesIdleWhenTheLastSparkDies) {
    FlagScope flag("1");
    SplatSpark s;
    s.life = 0.25f;
    for (int i = 0; i < kSplatFxCapacity + 10; ++i) SplatFx_Push(s);
    EXPECT_EQ(SplatFx_Pending(), kSplatFxCapacity);
    SplatFx_Update(0.1f);
    SplatFx_Update(0.1f);
    EXPECT_TRUE(SplatFx_Active());
    SplatFx_Update(1.0f); // clamped to 0.1 s, as the CPU pool
    EXPECT_FALSE(SplatFx_Active());
    EXPECT_EQ(SplatFx_Pending(), 0);
    ASSERT_EQ(SplatFx_BodySlot(7), 0) << "idle frees the body slots";
}

TEST(SplatFx, ShadersFollowTheContract) {
    auto read = [](const char* p) {
        std::ifstream f(p);
        return std::string(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
    };
    for (const char* p : { "resources/compute/splat_fx.comp", "resources/splat_fx.vs" }) {
        const std::string src = read(p);
        EXPECT_NE(src.find("#version 430"), std::string::npos) << p;
        EXPECT_NE(src.find("binding = 25"), std::string::npos) << p;
        EXPECT_NE(src.find("vec4 posAge; vec4 velLife; float size; float groundR; uint color; uint body;"), std::string::npos) << p << ": SplatSpark's layout";
    }
}
#endif // RAYLIBGAME_UNIT_TESTS
