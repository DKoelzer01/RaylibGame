#include "wardfx.h"

#include "animclock.h"
#include "scene.h"
#include "spellicons.h"
#include "worldtypes.h"

#include <raymath.h>
#include <rlgl.h>

#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <vector>

namespace {
    struct Dome { uint32_t id; WardFxAt at; Vector3 up; float radius; uint32_t colour; };
    struct Rune { uint32_t id; WardFxAt at; Vector3 normal; std::string glyph; float size; uint32_t colour; };
    // The render-space model for this draw (the body form built now, against this frame's render origin).
    Matrix ModelOf(const WardFxAt& at, const Scene& world) { return at.body ? at.body->localModel(at.local, world.renderOrigin) : at.model; }
    struct Hit { Vector3 dir; float age; };
    std::vector<Dome> domes;                                  // this frame's, forgotten after the draw
    std::vector<Rune> runes;
    std::unordered_map<uint32_t, std::vector<Hit>> hits;      // dome id -> live ripples (oldest first)
    std::unordered_map<uint32_t, float> pulses;               // rune id -> seconds since its trigger
    double fxClock = 0.0;                                     // game seconds, for the runes' breath and the shimmer
    int domesDrawn = 0, runesDrawn = 0;

    HotShader shader{ "resources/ward.vs", "resources/ward.fs" };
    bool shaderReady = false;
    int locColour = -1, locUp = -1, locView = -1, locHits = -1, locTime = -1;
    Mesh sphere{};
    Material material{};

    constexpr size_t kMaxDomes = 64, kMaxRunes = 256; // per frame (a mistake upstream must not flood the draw)

    Color ToColor(uint32_t c, float a) {
        return { (unsigned char)(c >> 16), (unsigned char)(c >> 8), (unsigned char)c, (unsigned char)(255.0f * std::clamp(a, 0.0f, 1.0f)) };
    }
    bool EnsureGpu() {
        if (shader.reloadIfChanged(!shaderReady) || !shaderReady) {
            shaderReady = shader.shader.id > 0;
            locColour = GetShaderLocation(shader.shader, "wardColour");
            locUp = GetShaderLocation(shader.shader, "wardUp");
            locView = GetShaderLocation(shader.shader, "viewPos");
            locHits = GetShaderLocation(shader.shader, "hits");
            locTime = GetShaderLocation(shader.shader, "time");
            if (material.maps == nullptr) material = LoadMaterialDefault();
            material.shader = shader.shader;
        }
        if (shaderReady && sphere.vertexCount == 0) sphere = GenMeshSphere(1.0f, 24, 36); // a unit sphere, scaled per dome
        return shaderReady && sphere.vertexCount > 0;
    }

    void DrawDomes(Scene& world) {
        if (domes.empty() || !EnsureGpu()) return;
        SetShaderValue(shader.shader, locView, &world.camera.position, SHADER_UNIFORM_VEC3);
        const float now = WrappedClock(fxClock, kWardClockPeriod);
        SetShaderValue(shader.shader, locTime, &now, SHADER_UNIFORM_FLOAT);
        rlDrawRenderBatchActive();
        rlDisableDepthMask();          // translucent: tested against the ground, writes no depth
        rlDisableBackfaceCulling();    // the far side shows through the near one (a bubble, not a ball)
        BeginBlendMode(BLEND_ADDITIVE);
        for (const Dome& d : domes) {
            if (d.radius <= 0.0f) continue;
            const Matrix model = ModelOf(d.at, world);
            const Vector3 centre = Vector3Transform({ 0, 0, 0 }, model);
            if (!world.inView(centre, d.radius)) continue;
            // The ripples: xyz the hit direction scaled by the ripple's strength, w the angle its ring has run to.
            float h[kWardMaxHits * 4] = {};
            if (auto it = hits.find(d.id); it != hits.end()) {
                int k = 0;
                for (const Hit& hit : it->second) {
                    if (k == kWardMaxHits) break;
                    const float s = WardFx_RippleStrength(hit.age);
                    h[k * 4 + 0] = hit.dir.x * s; h[k * 4 + 1] = hit.dir.y * s; h[k * 4 + 2] = hit.dir.z * s;
                    h[k * 4 + 3] = WardFx_RippleAngle(hit.age);
                    ++k;
                }
            }
            SetShaderValueV(shader.shader, locHits, h, SHADER_UNIFORM_VEC4, kWardMaxHits);
            const Color c = ToColor(d.colour, 1.0f);
            const float col[4] = { c.r / 255.0f, c.g / 255.0f, c.b / 255.0f, 1.0f };
            SetShaderValue(shader.shader, locColour, col, SHADER_UNIFORM_VEC4);
            const Vector3 up = Vector3Normalize(d.up);
            SetShaderValue(shader.shader, locUp, &up, SHADER_UNIFORM_VEC3);
            rlPushMatrix();
            rlMultMatrixf(MatrixToFloat(model));
            DrawMesh(sphere, material, MatrixScale(d.radius, d.radius, d.radius));
            rlPopMatrix();
            ++domesDrawn;
        }
        rlDrawRenderBatchActive();
        EndBlendMode();
        rlEnableBackfaceCulling();
        rlEnableDepthMask();
    }

    void DrawRunes(Scene& world) {
        if (runes.empty()) return;
        const Texture2D atlas = SpellIcons_Texture();
        if (atlas.id == 0) return;
        // m off the surface it lies on, clear of its depth: the drawn mesh differs from the sampled surface by cm (a rune at 3 cm
        // was hidden by the ground: visual/ward-dome, 2026-12-01). As SpellFx's ground marks.
        constexpr float kLift = 0.15f;
        rlDrawRenderBatchActive();
        rlDisableDepthMask();
        rlDisableBackfaceCulling();
        BeginBlendMode(BLEND_ADDITIVE);
        for (const Rune& r : runes) {
            const Matrix model = ModelOf(r.at, world);
            const Vector3 centre = Vector3Transform({ 0, 0, 0 }, model);
            if (!world.inView(centre, r.size)) continue;
            const auto p = pulses.find(r.id);
            const float glow = WardFx_RuneGlow(WrappedClock(fxClock, 3.0), p == pulses.end() ? -1.0f : p->second);
            const Vector3 n = Vector3Normalize(r.normal);
            const Vector3 ref = fabsf(n.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
            const Vector3 ax = Vector3Scale(Vector3Normalize(Vector3CrossProduct(n, ref)), 0.5f * r.size);
            const Vector3 az = Vector3Scale(Vector3Normalize(Vector3CrossProduct(ax, n)), 0.5f * r.size);
            const Vector3 o = Vector3Scale(n, kLift);
            float uv0[2], uv1[2];
            SpellIcons_UV(r.glyph, uv0, uv1);
            // The corners through the model on the CPU, drawn in render space (as SpellFx's marks): one batch for every rune.
            const auto at = [&model](Vector3 v) { return Vector3Transform(v, model); };
            rlSetTexture(atlas.id);
            rlBegin(RL_QUADS);
            // Layers: a wide soft halo (the glyph at 1.8x, faint), the glyph itself, and while a trigger flashes (glow over 1)
            // the glyph again a little larger: additive, so the flash adds light where one layer would clip at alpha 1.
            for (int layer = 0; layer < 3; ++layer) {
                const float s = layer == 0 ? 1.8f : layer == 1 ? 1.0f : 1.12f;
                const float alpha = layer == 0 ? 0.4f * std::min(glow, 1.0f) : layer == 1 ? std::min(glow, 1.0f) : glow - 1.0f;
                if (alpha <= 0.0f) continue;
                const Color c = ToColor(r.colour, alpha);
                const Vector3 a = Vector3Scale(ax, s), b = Vector3Scale(az, s);
                const Vector3 q0 = at(Vector3Add(o, Vector3Subtract(Vector3Negate(a), b))), q1 = at(Vector3Add(o, Vector3Add(Vector3Negate(a), b)));
                const Vector3 q2 = at(Vector3Add(o, Vector3Add(a, b))), q3 = at(Vector3Add(o, Vector3Subtract(a, b)));
                rlColor4ub(c.r, c.g, c.b, c.a);
                rlTexCoord2f(uv0[0], uv1[1]); rlVertex3f(q0.x, q0.y, q0.z);
                rlTexCoord2f(uv0[0], uv0[1]); rlVertex3f(q1.x, q1.y, q1.z);
                rlTexCoord2f(uv1[0], uv0[1]); rlVertex3f(q2.x, q2.y, q2.z);
                rlTexCoord2f(uv1[0], uv1[1]); rlVertex3f(q3.x, q3.y, q3.z);
            }
            rlEnd();
            rlSetTexture(0);
            ++runesDrawn;
        }
        rlDrawRenderBatchActive();
        EndBlendMode();
        rlEnableBackfaceCulling();
        rlEnableDepthMask();
    }
}

void WardFx_Dome(uint32_t id, const WardFxAt& at, Vector3 up, float radiusM, uint32_t colour) {
    if (domes.size() < kMaxDomes) domes.push_back({ id, at, up, radiusM, colour });
}
void WardFx_Hit(uint32_t id, Vector3 dir) {
    if (Vector3Length(dir) < 1e-6f) return;
    std::vector<Hit>& v = hits[id];
    if ((int)v.size() == kWardMaxHits) v.erase(v.begin()); // the oldest gives way
    v.push_back({ Vector3Normalize(dir), 0.0f });
}
void WardFx_Rune(uint32_t id, const WardFxAt& at, Vector3 normal, const std::string& glyph, float sizeM, uint32_t colour) {
    if (runes.size() < kMaxRunes && sizeM > 0.0f) runes.push_back({ id, at, normal, glyph, sizeM, colour });
}
void WardFx_RuneTrigger(uint32_t id) { pulses[id] = 0.0f; }

float WardFx_RippleAngle(float age) { return std::max(0.0f, age) * kWardRippleSpeed; }
float WardFx_RippleStrength(float age) { return age < 0.0f || age >= kWardRippleS ? 0.0f : 1.0f - age / kWardRippleS; }
float WardFx_RuneGlow(float t, float sinceTrigger) {
    const float breath = 0.6f + 0.2f * sinf(t * 2.0f * PI / 3.0f); // a slow 3 s breath, never dark
    const float flash = sinceTrigger >= 0.0f && sinceTrigger < kRunePulseS ? 1.0f - sinceTrigger / kRunePulseS : 0.0f;
    return breath + 1.2f * flash;
}

void WardFx_Update(float dt) {
    fxClock += dt; // (#4843) wrapped where it is read: the dome and the runes have no common period
    for (auto it = hits.begin(); it != hits.end();) {
        for (Hit& h : it->second) h.age += dt;
        auto& v = it->second;
        v.erase(std::remove_if(v.begin(), v.end(), [](const Hit& h) { return h.age >= kWardRippleS; }), v.end());
        it = v.empty() ? hits.erase(it) : std::next(it);
    }
    for (auto it = pulses.begin(); it != pulses.end();) {
        it->second += dt;
        it = it->second >= kRunePulseS ? pulses.erase(it) : std::next(it);
    }
}

void WardFx_Draw3D(Scene& world) {
    domesDrawn = runesDrawn = 0;
    DrawRunes(world);  // under the domes: a rune inside a ward shows through it
    DrawDomes(world);
    domes.clear();
    runes.clear();
}

void WardFx_Clear() { domes.clear(); runes.clear(); hits.clear(); pulses.clear(); domesDrawn = runesDrawn = 0; }
int WardFx_DomesDrawn() { return domesDrawn; }
int WardFx_RunesDrawn() { return runesDrawn; }
int WardFx_HitCount(uint32_t id) { const auto it = hits.find(id); return it == hits.end() ? 0 : (int)it->second.size(); }

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
TEST(WardFx, RipplesRunOutFadeAndEnd) {
    EXPECT_FLOAT_EQ(WardFx_RippleAngle(0.0f), 0.0f);
    EXPECT_NEAR(WardFx_RippleAngle(kWardRippleS), kWardRippleSpeed * kWardRippleS, 1e-5f);
    EXPECT_FLOAT_EQ(WardFx_RippleStrength(0.0f), 1.0f);
    EXPECT_NEAR(WardFx_RippleStrength(0.5f * kWardRippleS), 0.5f, 1e-5f);
    EXPECT_FLOAT_EQ(WardFx_RippleStrength(kWardRippleS), 0.0f);

    WardFx_Clear();
    for (int i = 0; i < kWardMaxHits + 2; ++i) { WardFx_Hit(7, { 0, 1, 0 }); WardFx_Update(0.05f); }
    EXPECT_EQ(WardFx_HitCount(7), kWardMaxHits) << "capped, the oldest dropped";
    WardFx_Hit(7, { 0, 0, 0 });
    EXPECT_EQ(WardFx_HitCount(7), kWardMaxHits) << "no direction: no hit";
    EXPECT_EQ(WardFx_HitCount(8), 0);
    WardFx_Update(kWardRippleS);
    EXPECT_EQ(WardFx_HitCount(7), 0) << "every ripple ran out";
    WardFx_Clear();
}
TEST(WardFx, RunesBreatheAndFlashOnTrigger) {
    float lo = 9.0f, hi = 0.0f;
    for (int i = 0; i < 300; ++i) { const float g = WardFx_RuneGlow(i * 0.01f, -1.0f); lo = std::min(lo, g); hi = std::max(hi, g); }
    EXPECT_GT(lo, 0.3f) << "an idle rune never goes dark";
    EXPECT_LT(hi, 1.0f) << "an idle rune is dimmer than a triggered one";
    EXPECT_GT(WardFx_RuneGlow(0.0f, 0.0f), 1.5f) << "a trigger flashes";
    EXPECT_FLOAT_EQ(WardFx_RuneGlow(0.0f, kRunePulseS), WardFx_RuneGlow(0.0f, -1.0f)) << "and the flash ends";
}
TEST(AnimClock, EveryWrapPeriodHoldsWholeCyclesOfItsRates) { // (#4843)
    const auto whole = [](double cycles) { return std::abs(cycles - std::round(cycles)) < 1e-9; };
    const double tau = 4.0 * std::acos(0.0); // raylib's PI is a float: too coarse here
    // trees.vs, grass.vs, lighting.fs's lava, ambience.cpp's flicker (rad/s)
    for (double r : { 0.7, 0.9, 1.2, 1.3, 2.0, 4.0, 11.0, 13.0, 27.3, 31.0 }) EXPECT_TRUE(whole(r * kSinClockPeriod / tau)) << r;
    EXPECT_TRUE(whole(0.05 * kWardClockPeriod / tau)) << "ward.fs";
    // waterfall.fs: cells scrolled per wrap, in repeats of the 32-cell lattice
    for (double r : { 0.5, 0.7, 1.3 }) EXPECT_TRUE(whole(r * kWaterfallClockPeriod / 32.0)) << r;
    for (double r : { 2.0, 3.0, 9.0 }) EXPECT_TRUE(whole(r / 255.0 * kWaterfallClockPeriod / 32.0)) << r;
}
#endif
