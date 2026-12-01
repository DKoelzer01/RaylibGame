#include "spellfx.h"

#include "locallights.h"
#include "particles.h"
#include "scene.h"
#include "worldtypes.h"

#include <raymath.h>
#include <rlgl.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <vector>

namespace {
std::map<std::string, std::vector<ParticleBurst>> bursts;
bool loaded = false; // (tried: the first Deliver loads the file, once)

struct FxLight { const Planetoid* body; Vector3 local; float range, life, age; Vector3 color; };
std::vector<FxLight> lights;
constexpr float kLightIntensity = 1.5f; // a campfire is 1.3 at 10 m (ambience.cpp)
constexpr float kLightFade = 1.0f;      // s: the last second fades out
constexpr size_t kMaxLights = 48;       // the oldest goes first (the light tiles keep the nearest 128 of all lights)

struct FxRing { const Planetoid* body; Vector3 local; float radius, age; uint32_t colour; }; // (#2808) radius in m
std::vector<FxRing> rings;
constexpr size_t kMaxRings = 64;        // the oldest goes first (a ring lives under half a second)
int ringsMade = 0;

std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    return s.substr(a, s.find_last_not_of(" \t\r\n") - a + 1);
}
bool KindOf(const std::string& n, ParticleKind& k) {
    static const char* names[] = { "smoke", "fire", "dust", "debris", "spark", "splash", "firefly" };
    for (int i = 0; i < (int)ParticleKind::Count; ++i) if (n == names[i]) { k = (ParticleKind)i; return true; }
    return false;
}
Vector3 Linear(uint32_t rgb) { // 0xRRGGBB (display) -> linear 0..1, as LocalLight wants
    auto c = [](uint32_t v) { const float s = (float)v / 255.0f; return s * s; }; // (gamma 2, close enough for a glow)
    return { c((rgb >> 16) & 255), c((rgb >> 8) & 255), c(rgb & 255) };
}
}

bool SpellFx_LoadText(const std::string& text, std::string& error) {
    std::map<std::string, std::vector<ParticleBurst>> out;
    std::istringstream in(text);
    int lineNo = 0;
    auto fail = [&](const std::string& why) { error = "spellfx.txt line " + std::to_string(lineNo) + ": " + why; return false; };
    for (std::string line; std::getline(in, line);) {
        ++lineNo;
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        std::vector<std::string> f;
        { std::istringstream fs(line); for (std::string s; std::getline(fs, s, '|');) f.push_back(Trim(s)); }
        if (f.size() < 2 || f[0].rfind("burst ", 0) != 0) return fail("not a burst line");
        const std::string code = Trim(f[0].substr(6));
        if (code.size() != 2 || code[0] < 'a' || code[0] > 'z' || code[1] < 'a' || code[1] > 'z') return fail("a code is 2 lower-case letters");
        ParticleBurst b;
        if (!KindOf(f[1], b.kind)) return fail("unknown particle kind '" + f[1] + "'");
        for (size_t i = 2; i < f.size(); ++i) {
            std::istringstream fs(f[i]);
            std::string key; fs >> key;
            if (key == "colour") {
                std::string hex; fs >> hex;
                const uint32_t v = (uint32_t)strtoul(hex.c_str(), nullptr, 16);
                b.color = { (unsigned char)(v >> 16), (unsigned char)(v >> 8), (unsigned char)v, 255 };
                continue;
            }
            float v = 0.0f;
            if (!(fs >> v) || v < 0.0f) return fail("'" + key + "' needs a number >= 0");
            if (key == "count") b.count = std::clamp((int)v, 1, 200);
            else if (key == "size") b.size = v;
            else if (key == "life") b.life = v;
            else if (key == "speed") b.speed = v;
            else if (key == "spread") b.spread = std::min(v, 1.0f);
            else return fail("unknown field '" + key + "'");
        }
        out[code].push_back(b);
    }
    bursts = std::move(out);
    return true;
}

bool SpellFx_Load(const char* path) {
    loaded = true;
    std::ifstream f(path);
    if (!f) { printf("spellfx: cannot read %s\n", path); return false; }
    std::stringstream ss; ss << f.rdbuf();
    std::string error;
    if (!SpellFx_LoadText(ss.str(), error)) { printf("spellfx: %s\n", error.c_str()); return false; }
    return true;
}

int SpellFx_BurstCount(const std::string& code) {
    const auto it = bursts.find(code);
    return it == bursts.end() ? 0 : (int)it->second.size();
}

bool SpellFx_Deliver(const std::string& code, const Planetoid& body, Vector3 local) {
    if (!loaded) SpellFx_Load();
    const auto it = bursts.find(code);
    if (it == bursts.end()) return false;
    for (const ParticleBurst& b : it->second) Particles_Emit(body, local, b);
    return true;
}

void SpellFx_Light(const Planetoid* body, Vector3 local, int radiusDm, int tenths, uint32_t colour) {
    if (radiusDm <= 0 || tenths <= 0) return;
    if (lights.size() >= kMaxLights) lights.erase(lights.begin());
    lights.push_back({ body, local, radiusDm * 0.1f, tenths * 0.1f, 0.0f, Linear(colour) });
}

void SpellFx_Update(float dt) {
    for (FxLight& l : lights) l.age += dt;
    lights.erase(std::remove_if(lights.begin(), lights.end(), [](const FxLight& l) { return l.age >= l.life; }), lights.end());
    for (FxRing& g : rings) g.age += dt;
    rings.erase(std::remove_if(rings.begin(), rings.end(), [](const FxRing& g) { return g.age >= kSpellRingLifeS; }), rings.end());
}

void SpellFx_AddLights(Scene& world) {
    for (const FxLight& l : lights) {
        if (!l.body) continue;
        LocalLight L;
        L.position = l.body->toWorld(l.local); // render space
        L.range = l.range;
        L.color = l.color;
        L.intensity = kLightIntensity * std::clamp((l.life - l.age) / kLightFade, 0.0f, 1.0f);
        world.localLights.push_back(L);
    }
}

int SpellFx_LightCount() { return (int)lights.size(); }
void SpellFx_Clear() { lights.clear(); rings.clear(); }

// ---- (#2808) The ring of a burst (SpellFx kind 2) ----

void SpellFx_Ring(const Planetoid* body, Vector3 local, int radiusDm, uint32_t colour) {
    if (radiusDm <= 0) return;
    if (rings.size() >= kMaxRings) rings.erase(rings.begin());
    rings.push_back({ body, local, radiusDm * 0.1f, 0.0f, colour });
    ++ringsMade;
}

float SpellFx_RingRadius(float age, float radiusM) { return radiusM * std::clamp(age / kSpellRingGrowS, 0.0f, 1.0f); }
float SpellFx_RingAlpha(float age) { return std::clamp((kSpellRingLifeS - age) / (kSpellRingLifeS - kSpellRingGrowS), 0.0f, 1.0f); }

void SpellFx_Draw3D(Scene& world) {
    if (rings.empty()) return;
    constexpr int kSegments = 48;
    constexpr float kBand = 0.18f;        // m: the ring's width
    constexpr float kLift = 0.15f;        // m above its point, clear of the ground it lies on
    rlDrawRenderBatchActive();
    rlDisableDepthMask();
    rlDisableBackfaceCulling();
    BeginBlendMode(BLEND_ADDITIVE);
    for (const FxRing& g : rings) {
        if (!g.body) continue;
        const float len = Vector3Length(g.local);
        if (len < 1e-3f) continue;
        // Sizes in metres under the body's localModel, as the shots are drawn (projectiles.cpp, ShotFrame). The ground plane at the point, body-local: up is away from the body's centre.
        const Vector3 up = Vector3Scale(g.local, 1.0f / len);
        const Vector3 ref = fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
        const Vector3 ax = Vector3Normalize(Vector3CrossProduct(up, ref));
        const Vector3 az = Vector3CrossProduct(up, ax);
        const float outer = SpellFx_RingRadius(g.age, g.radius);
        const float inner = std::max(0.0f, outer - kBand);
        const float lift = kLift;
        const unsigned char a = (unsigned char)(200.0f * SpellFx_RingAlpha(g.age));
        const unsigned char cr = (unsigned char)(g.colour >> 16), cg = (unsigned char)(g.colour >> 8), cb = (unsigned char)g.colour;
        rlPushMatrix();
        rlMultMatrixf(MatrixToFloat(g.body->localModel(DVec3(g.local), world.renderOrigin)));   // the point is the origin
        rlBegin(RL_TRIANGLES);
        rlColor4ub(cr, cg, cb, a);
        auto at = [&](float r, int s) {
            const float t = 2.0f * PI * (float)s / (float)kSegments;
            const Vector3 p = Vector3Add(Vector3Add(Vector3Scale(ax, cosf(t) * r), Vector3Scale(az, sinf(t) * r)), Vector3Scale(up, lift));
            rlVertex3f(p.x, p.y, p.z);
        };
        for (int s = 0; s < kSegments; ++s) {
            at(inner, s); at(outer, s); at(outer, s + 1);
            at(inner, s); at(outer, s + 1); at(inner, s + 1);
        }
        rlEnd();
        rlPopMatrix();
    }
    rlDrawRenderBatchActive();
    EndBlendMode();
    rlEnableBackfaceCulling();
    rlEnableDepthMask();
}

int SpellFx_RingCount() { return (int)rings.size(); }
int SpellFx_RingsMade() { return ringsMade; }

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
TEST(SpellFx, LoadsTheBurstTableAndRejectsBadLines) {
    std::string err;
    ASSERT_TRUE(SpellFx_LoadText("# c\nburst bu | fire | colour ffb040 | count 24 | size 0.25\nburst bu | smoke | count 8\nburst ch | spark\n", err)) << err;
    EXPECT_EQ(SpellFx_BurstCount("bu"), 2);
    EXPECT_EQ(SpellFx_BurstCount("ch"), 1);
    EXPECT_EQ(SpellFx_BurstCount("zz"), 0);
    EXPECT_FALSE(SpellFx_LoadText("burst bu | lava\n", err));
    EXPECT_FALSE(SpellFx_LoadText("burst BUR | fire\n", err));
    EXPECT_FALSE(SpellFx_LoadText("burst bu | fire | glow 3\n", err));
    EXPECT_EQ(SpellFx_BurstCount("bu"), 2) << "a failed load keeps the table";
    EXPECT_TRUE(SpellFx_Load()) << "resources/data/spellfx.txt (tests run from the repo root)";
    for (const char* c : { "bu", "ch", "he", "li" }) EXPECT_GT(SpellFx_BurstCount(c), 0) << c;
}
TEST(SpellFx, LightsLastTheirTimeAndFade) {
    SpellFx_Clear();
    const Planetoid* none = nullptr; // (no body: kept and aged, never drawn)
    SpellFx_Light(none, { 0, 0, 0 }, 80, 20, 0xFFAA33); // 8 m for 2 s
    SpellFx_Light(none, { 0, 0, 0 }, 0, 20, 0xFFFFFF);  // no radius: none
    EXPECT_EQ(SpellFx_LightCount(), 1);
    SpellFx_Update(1.9f);
    EXPECT_EQ(SpellFx_LightCount(), 1);
    SpellFx_Update(0.2f);
    EXPECT_EQ(SpellFx_LightCount(), 0);
    for (int i = 0; i < 60; ++i) SpellFx_Light(none, { 0, 0, 0 }, 10, 10, 0xFFFFFF);
    EXPECT_EQ(SpellFx_LightCount(), 48) << "capped, the oldest dropped";
    SpellFx_Clear();
}
TEST(SpellFx, BurstRingsGrowFadeAndEnd) { // (#2808)
    EXPECT_FLOAT_EQ(SpellFx_RingRadius(0.0f, 4.0f), 0.0f);
    EXPECT_NEAR(SpellFx_RingRadius(0.15f, 4.0f), 2.0f, 1e-4f) << "half way at half the growing time";
    EXPECT_FLOAT_EQ(SpellFx_RingRadius(kSpellRingGrowS, 4.0f), 4.0f);
    EXPECT_FLOAT_EQ(SpellFx_RingRadius(1.0f, 4.0f), 4.0f) << "never past the burst's radius";
    EXPECT_FLOAT_EQ(SpellFx_RingAlpha(0.1f), 1.0f);
    EXPECT_NEAR(SpellFx_RingAlpha((kSpellRingGrowS + kSpellRingLifeS) * 0.5f), 0.5f, 1e-4f);
    EXPECT_FLOAT_EQ(SpellFx_RingAlpha(kSpellRingLifeS), 0.0f);

    SpellFx_Clear();
    const Planetoid* none = nullptr; // (no body: kept and aged, never drawn)
    const int made = SpellFx_RingsMade();
    SpellFx_Ring(none, { 0, 0, 0 }, 40, 0x9AD8FF);
    SpellFx_Ring(none, { 0, 0, 0 }, 0, 0xFFFFFF); // no radius: none
    EXPECT_EQ(SpellFx_RingCount(), 1);
    EXPECT_EQ(SpellFx_RingsMade() - made, 1);
    SpellFx_Update(kSpellRingLifeS - 0.05f);
    EXPECT_EQ(SpellFx_RingCount(), 1);
    SpellFx_Update(0.1f);
    EXPECT_EQ(SpellFx_RingCount(), 0) << "gone at the end of its life";
    for (int i = 0; i < 80; ++i) SpellFx_Ring(none, { 0, 0, 0 }, 40, 0xFFFFFF);
    EXPECT_EQ(SpellFx_RingCount(), 64) << "capped, the oldest dropped";
    SpellFx_Clear();
    EXPECT_EQ(SpellFx_RingCount(), 0);
}
#endif
