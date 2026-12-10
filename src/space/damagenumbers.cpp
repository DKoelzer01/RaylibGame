// Floating combat damage numbers (#3388): see damagenumbers.h.
#include "damagenumbers.h"
#include "combat.h"
#include "menus.h"
#include "scene.h"
#include "worldtypes.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>

namespace {
DamageNumber ring[kDamageNumberRing];
int head = 0;
int spawned = 0;

Color colourTable[7] = {}; // 0..5 indexed by DamageType, 6 = unknown
bool colourTried = false;

std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n"), b = s.find_last_not_of(" \t\r\n");
    return a == std::string::npos ? std::string() : s.substr(a, b - a + 1);
}

bool IsHex6(const std::string& s) {
    if (s.size() != 6) return false;
    for (char c : s) {
        if (!((c >= '0' && c <= '9') || (c >= 'A' && c <= 'F') || (c >= 'a' && c <= 'f'))) return false;
    }
    return true;
}

int ParseHex(const std::string& s) {
    int v = 0;
    for (char c : s) {
        v <<= 4;
        if (c >= '0' && c <= '9') v |= c - '0';
        else if (c >= 'A' && c <= 'F') v |= c - 'A' + 10;
        else v |= c - 'a' + 10;
    }
    return v;
}

void EnsureColours() {
    if (colourTried) return;
    colourTried = true;
    for (int i = 0; i < 7; ++i) colourTable[i] = WHITE;
    if (!DamageNumbers_Load()) {
        TraceLog(LOG_WARNING, "damage numbers: colour table failed, using white");
    }
}
}

void DamageNumbers_Spawn(uint64_t body, const DVec3& pos, const Vector3& up, float value, DamageType type, float extra, DamageType extraType, bool crit, bool taken) {
    if (!settings.damageNumbers) return; // (#3473) setting off: nothing spawns, so nothing waits to pop up when it is turned on
    if (value <= 0.0f && extra <= 0.0f) return;
    DamageNumber& dn = ring[head % kDamageNumberRing];
    dn.used = true;
    dn.body = body;
    dn.pos = pos;
    dn.up = up;
    dn.value = value;
    dn.extra = extra;
    dn.type = type;
    dn.extraType = extraType;
    dn.crit = crit;
    dn.taken = taken;
    dn.age = 0;
    dn.seed = (uint32_t)spawned * 2654435761u;
    head = (head + 1) % kDamageNumberRing;
    ++spawned;
}

void DamageNumbers_Split(float dealt, float amount, float extra, float& primary, float& second) {
    if (amount + extra <= 0.0f) {
        primary = dealt;
        second = 0.0f;
    } else {
        primary = dealt * amount / (amount + extra);
        second = dealt - primary;
    }
}

void DamageNumbers_FromHit(uint64_t body, const DVec3& pos, const Vector3& up, const DamageEvent& e, float dealt, bool crit, bool taken) {
    float p1, p2;
    DamageNumbers_Split(dealt, e.amount, e.extraAmount, p1, p2);
    DamageNumbers_Spawn(body, pos, up, p1, e.type, p2, e.extraType, crit, taken);
}

void DamageNumbers_Taken(const DVec3& playerPos, const Vector3& up, bool hasSource, const DVec3& sourceWorld, float value, DamageType type, float extra, DamageType extraType) {
    DVec3 pos = playerPos + Vector3{up.x, up.y, up.z};
    if (hasSource) {
        Vector3 d = (sourceWorld - playerPos).toFloat();
        const float dot = d.x * up.x + d.y * up.y + d.z * up.z;
        d.x -= up.x * dot;
        d.y -= up.y * dot;
        d.z -= up.z * dot;
        const float len = std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z);
        if (len > 0.01f) {
            const float s = 0.8f / len;
            pos = pos + Vector3{d.x * s, d.y * s, d.z * s};
        }
    }
    DamageNumbers_Spawn(0, pos, up, value, type, extra, extraType, false, true);
}

void DamageNumbers_Taken(uint64_t body, const DVec3& playerLocal, bool hasSource, const DVec3& sourceLocal, float value, DamageType type, float extra, DamageType extraType) {
    // (#3473) Body-local: up is the local normal (playerLocal is a planet-scale position in metres, so a unit length is tiny next
    // to its components); 1.0 m above the player, then 0.8 m toward the source along the ground.
    const double len = playerLocal.length();
    const Vector3 up = len > 1e-9 ? Vector3{(float)(playerLocal.x / len), (float)(playerLocal.y / len), (float)(playerLocal.z / len)}
                                  : Vector3{0, 1, 0};
    DVec3 pos = playerLocal + up;
    if (hasSource) {
        Vector3 d = (sourceLocal - playerLocal).toFloat();
        const float dot = d.x * up.x + d.y * up.y + d.z * up.z;
        d.x -= up.x * dot;
        d.y -= up.y * dot;
        d.z -= up.z * dot;
        const float dLen = std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z);
        if (dLen > 0.01f) {
            const float s = 0.8f / dLen;
            pos = pos + Vector3{d.x * s, d.y * s, d.z * s};
        }
    }
    DamageNumbers_Spawn(body, pos, up, value, type, extra, extraType, false, true);
}

float DamageNumbers_Alpha(float age) {
    // Semi-transparent so the target shows through (0.8), held for the first 0.2 s so the number can be read, then a linear
    // fade to nothing at the end of its life (tuned in captures: a plain linear fade from 0.65 was too faint to read).
    constexpr float kPeak = 0.8f, kHold = 0.2f;
    const float t = (kDamageNumberLife - age) / (kDamageNumberLife - kHold);
    return kPeak * std::clamp(t, 0.0f, 1.0f);
}

void DamageNumbers_Layout(float w1, float w2, float gap, float& x1, float& x2) {
    float total = w1 + gap + w2;
    x1 = -total / 2.0f;
    x2 = x1 + w1 + gap;
}

void DamageNumbers_Update(float dt) {
    for (int i = 0; i < kDamageNumberRing; ++i) {
        if (!ring[i].used) continue;
        ring[i].age += dt;
        if (ring[i].age >= kDamageNumberLife) ring[i].used = false;
    }
}

namespace {
// 10 and over, or a whole number: no decimals ("12", "3"); else one ("2.5").
std::string NumberText(float v, bool taken) {
    const bool whole = v >= 10.0f || std::fabs(v - std::round(v)) < 0.05f;
    char buf[24];
    snprintf(buf, sizeof buf, whole ? "%s%.0f" : "%s%.1f", taken ? "-" : "", v);
    return buf;
}

// One text: a black outline (four offsets) and then the colour, all at the number's fading alpha. A crit fakes bold (the
// default font has none): the colour pass twice, 1 px apart, and a wider outline.
void DrawNumberText(const std::string& text, int x, int y, int size, Color col, float alpha, bool crit, int px) {
    const int bold = crit ? px : 0; // the second colour pass sits `px` to the right
    const Color black = Fade(BLACK, alpha);
    DrawText(text.c_str(), x - px, y, size, black);
    DrawText(text.c_str(), x + px + bold, y, size, black);
    DrawText(text.c_str(), x, y - px, size, black);
    DrawText(text.c_str(), x, y + px, size, black);
    const Color fill = Fade(col, alpha);
    DrawText(text.c_str(), x, y, size, fill);
    if (crit) DrawText(text.c_str(), x + bold, y, size, fill);
}
}

void DamageNumbers_Draw(Scene& world) {
    if (!settings.damageNumbers || DamageNumbers_Live() == 0) return;
    const int sw = GetScreenWidth(), sh = GetScreenHeight();
    const float ui = sh / 1080.0f; // sizes are for a 1080p screen (the HUD scale is smaller than the text a hit needs)
    const Vector3 camPos = world.camera.position;
    const Vector3 camFwd = Vector3Subtract(world.camera.target, camPos);
    for (int i = 0; i < kDamageNumberRing; ++i) {
        const DamageNumber& n = ring[i];
        if (!n.used) continue;
        const float t = std::clamp(n.age / kDamageNumberLife, 0.0f, 1.0f);
        const float alpha = DamageNumbers_Alpha(n.age);
        // A body turns and orbits: its entries keep a body-local point and take the body's pose of this frame.
        const Planetoid* b = n.body ? Planetoid::findNet(n.body) : nullptr;
        if (n.body && !b) continue;
        const DVec3 w = b ? b->toWorldD(n.pos) : n.pos;
        // m, ease-out. A number on our own player stays put: rising it would carry it up onto the crosshair.
        const float rise = n.taken ? 0.0f : 0.6f * (1.0f - (1.0f - t) * (1.0f - t));
        const Vector3 f = Vector3Add((w - world.renderOrigin).toFloat(), Vector3Scale(n.up, rise));
        const Vector3 toNum = Vector3Subtract(f, camPos);
        if (Vector3DotProduct(toNum, camFwd) <= 0.0f || Vector3Length(toNum) > 60.0f) continue; // behind, or too far to read
        Vector2 sp = GetWorldToScreen(f, world.camera);
        if (sp.x < -60.0f || sp.x > sw + 60.0f || sp.y < -60.0f || sp.y > sh + 60.0f) continue;
        sp.x += (float)((int)((n.seed >> 8) % 29) - 14); // fans rapid hits out sideways, off the crosshair
        if (n.taken) sp.y += 90.0f * ui;                // below the centre
        const int size = std::max(14, (int)std::lround((n.crit ? 52 : 38) * ui));
        const int px = std::max(1, (int)std::lround(2.0f * ui)); // outline width, and a crit's fake-bold offset
        const std::string t1 = NumberText(n.value > 0.0f ? n.value : n.extra, n.taken);
        const Color c1 = DamageNumbers_Colour(n.value > 0.0f ? n.type : n.extraType);
        const int x0 = (int)sp.x, y0 = (int)sp.y - size / 2;
        if (n.value > 0.0f && n.extra > 0.0f) {
            const std::string t2 = NumberText(n.extra, n.taken);
            float x1, x2;
            DamageNumbers_Layout((float)MeasureText(t1.c_str(), size), (float)MeasureText(t2.c_str(), size), 16.0f * ui, x1, x2);
            DrawNumberText(t1, x0 + (int)x1, y0, size, c1, alpha, n.crit, px);
            DrawNumberText(t2, x0 + (int)x2, y0, size, DamageNumbers_Colour(n.extraType), alpha, n.crit, px);
        } else {
            DrawNumberText(t1, x0 - MeasureText(t1.c_str(), size) / 2, y0, size, c1, alpha, n.crit, px);
        }
    }
}

void DamageNumbers_Reset() {
    for (int i = 0; i < kDamageNumberRing; ++i) ring[i] = DamageNumber{};
    head = 0;
    spawned = 0;
}

int DamageNumbers_Live() {
    int n = 0;
    for (int i = 0; i < kDamageNumberRing; ++i) if (ring[i].used) ++n;
    return n;
}

int DamageNumbers_Spawned() {
    return spawned;
}

const DamageNumber* DamageNumbers_At(int slot) {
    if (slot < 0 || slot >= kDamageNumberRing) return nullptr;
    return &ring[slot];
}

bool DamageNumbers_LoadText(const std::string& text) {
    // Parse into a local table first; only commit on success.
    Color local[7];
    for (int i = 0; i < 7; ++i) local[i] = WHITE;
    bool seen[7] = {};

    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        const size_t bar = line.find('|');
        if (bar == std::string::npos) return false;
        std::string name = Trim(line.substr(0, bar));
        std::string hex = Trim(line.substr(bar + 1));
        int idx = -1;
        if (name == "unknown") {
            idx = 6;
        } else {
            for (int t = 0; t < (int)DamageType::Count; ++t) {
                if (name == DamageType_Name((DamageType)t)) { idx = t; break; }
            }
        }
        if (idx < 0 || idx > 6) return false;
        if (!IsHex6(hex)) return false;
        int rgb = ParseHex(hex);
        local[idx] = Color{ (uint8_t)((rgb >> 16) & 0xFF), (uint8_t)((rgb >> 8) & 0xFF), (uint8_t)(rgb & 0xFF), 255 };
        seen[idx] = true;
    }
    // All 7 rows must be present.
    for (int i = 0; i < 7; ++i) if (!seen[i]) return false;
    for (int i = 0; i < 7; ++i) colourTable[i] = local[i];
    return true;
}

bool DamageNumbers_Load(const char* path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return false;
    std::stringstream ss;
    ss << f.rdbuf();
    return DamageNumbers_LoadText(ss.str());
}

Color DamageNumbers_Colour(DamageType t) {
    EnsureColours();
    int idx = (t >= DamageType::Count) ? 6 : (int)t;
    return colourTable[idx];
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(DamageNumbers, ColourTableLoads) {
    ASSERT_TRUE(DamageNumbers_Load());
    const Color slash = DamageNumbers_Colour(DamageType::Slash);
    EXPECT_EQ(slash.r, 0xF0); EXPECT_EQ(slash.g, 0xE4); EXPECT_EQ(slash.b, 0x42); EXPECT_EQ(slash.a, 255);
    const Color heat = DamageNumbers_Colour(DamageType::Heat);
    EXPECT_EQ(heat.r, 0xFF); EXPECT_EQ(heat.g, 0x6A); EXPECT_EQ(heat.b, 0x2B); EXPECT_EQ(heat.a, 255);
    const Color unk = DamageNumbers_Colour(DamageType::Count);
    EXPECT_EQ(unk.r, 255); EXPECT_EQ(unk.g, 255); EXPECT_EQ(unk.b, 255); EXPECT_EQ(unk.a, 255);
    // All 7 (six types + Count) pairwise distinct on (r,g,b)
    Color cols[7];
    for (int i = 0; i < 7; ++i) cols[i] = DamageNumbers_Colour((DamageType)i);
    for (int i = 0; i < 7; ++i)
        for (int j = i + 1; j < 7; ++j)
            EXPECT_TRUE(cols[i].r != cols[j].r || cols[i].g != cols[j].g || cols[i].b != cols[j].b)
                << "colours " << i << " and " << j << " not distinct";

    // Missing rows
    EXPECT_FALSE(DamageNumbers_LoadText("blunt | D0D0D0\n"));
    // Full 7-row text but heat's hex is invalid
    EXPECT_FALSE(DamageNumbers_LoadText(
        "blunt | D0D0D0\nslash | F0E442\npierce | 7FD6B0\nheat | ZZZZZZ\ncold | 56B4E9\nenergy | E08AD0\nunknown | FFFFFF\n"));
    // Table unchanged after failures
    const Color slash2 = DamageNumbers_Colour(DamageType::Slash);
    EXPECT_EQ(slash2.r, 0xF0); EXPECT_EQ(slash2.g, 0xE4); EXPECT_EQ(slash2.b, 0x42);
}

TEST(DamageNumbers, FadeAlpha) {
    EXPECT_NEAR(DamageNumbers_Alpha(0.0f), 0.8f, 1e-5f);
    EXPECT_NEAR(DamageNumbers_Alpha(0.2f), 0.8f, 1e-5f); // holds, then fades
    EXPECT_NEAR(DamageNumbers_Alpha(0.5f), 0.4f, 1e-5f);
    EXPECT_NEAR(DamageNumbers_Alpha(0.8f), 0.0f, 1e-5f);
    EXPECT_NEAR(DamageNumbers_Alpha(2.0f), 0.0f, 1e-5f);
}

TEST(DamageNumbers, TwoComponentLayout) {
    float x1, x2;
    DamageNumbers_Layout(20.0f, 30.0f, 4.0f, x1, x2);
    EXPECT_FLOAT_EQ(x1, -27.0f);
    EXPECT_FLOAT_EQ(x2, -3.0f);
    EXPECT_FLOAT_EQ(x2 + 30.0f, 27.0f);
}

TEST(DamageNumbers, RingOverwritesOldest) {
    DamageNumbers_Reset();
    // Spawn 70 numbers with value i (1..70), Blunt, extra 0
    for (int i = 1; i <= 70; ++i) {
        DamageNumbers_Spawn(0, DVec3{}, Vector3{0, 1, 0}, (float)i, DamageType::Blunt, 0.0f, DamageType::Heat, false, false);
    }
    EXPECT_EQ(DamageNumbers_Live(), 64);
    EXPECT_EQ(DamageNumbers_Spawned(), 70);
    // Sum of values in slots 0..63 where used == sum of 7..70 = 2464
    float sum = 0.0f;
    for (int i = 0; i < 64; ++i) {
        const DamageNumber* dn = DamageNumbers_At(i);
        if (dn && dn->used) sum += dn->value;
    }
    EXPECT_FLOAT_EQ(sum, 2464.0f);
    DamageNumbers_Update(0.9f);
    EXPECT_EQ(DamageNumbers_Live(), 0);
    // Spawn one more
    DamageNumbers_Spawn(0, DVec3{}, Vector3{0, 1, 0}, 1.0f, DamageType::Blunt, 0.0f, DamageType::Heat, false, false);
    EXPECT_EQ(DamageNumbers_Live(), 1);
    // Spawn with value 0 and extra 0 adds nothing
    int before = DamageNumbers_Spawned();
    DamageNumbers_Spawn(0, DVec3{}, Vector3{0, 1, 0}, 0.0f, DamageType::Blunt, 0.0f, DamageType::Heat, false, false);
    EXPECT_EQ(DamageNumbers_Spawned(), before);
    DamageNumbers_Reset();
}

TEST(DamageNumbers, TakenIsBodyLocal) {
    DamageNumbers_Reset();
    const DVec3 p{0.0, 60000.0, 0.0};
    DamageNumbers_Taken(77, p, true, DVec3{3.0, 60000.0, 0.0}, 5.0f, DamageType::Blunt, 0.0f, DamageType::Heat);
    const DamageNumber* dn = nullptr;
    for (int i = 0; i < kDamageNumberRing; ++i) if (const DamageNumber* c = DamageNumbers_At(i)) if (c->taken) dn = c;
    ASSERT_NE(dn, nullptr);
    EXPECT_EQ(dn->body, 77u);
    const DVec3 pos0 = dn->pos;
    EXPECT_NEAR(dn->pos.x, 0.8, 1e-4);   // the source is 3 m along +x on the ground
    EXPECT_NEAR(dn->pos.y, 60001.0, 1e-4);
    EXPECT_NEAR(dn->up.y, 1.0, 1e-6);
    DamageNumbers_Update(0.1f);
    DamageNumbers_Update(0.1f);
    DamageNumbers_Update(0.1f);
    // Body-local, so an update never re-pins it to a world position
    ASSERT_NE(dn, nullptr);
    EXPECT_EQ(dn->body, 77u);
    EXPECT_TRUE(dn->pos.x == pos0.x && dn->pos.y == pos0.y); // exact doubles: unchanged by Update
    DamageNumbers_Reset();
}

TEST(DamageNumbers, AgeWithoutDrawing) {
    DamageNumbers_Reset();
    DamageNumbers_Spawn(0, DVec3{}, Vector3{0, 1, 0}, 1.0f, DamageType::Blunt, 0.0f, DamageType::Heat, false, false);
    DamageNumbers_Update(0.5f);
    EXPECT_EQ(DamageNumbers_Live(), 1);
    DamageNumbers_Update(0.4f);
    EXPECT_EQ(DamageNumbers_Live(), 0); // it ages and dies with no draw call
    DamageNumbers_Reset();
}

TEST(DamageNumbers, SettingOffSpawnsNothing) {
    DamageNumbers_Reset();
    const bool old = settings.damageNumbers;
    settings.damageNumbers = false;
    const int before = DamageNumbers_Spawned();
    DamageNumbers_Spawn(0, DVec3{}, Vector3{0, 1, 0}, 1.0f, DamageType::Blunt, 0.0f, DamageType::Heat, false, false);
    DamageNumbers_Taken(5, DVec3{0.0, 60000.0, 0.0}, true, DVec3{3.0, 60000.0, 0.0}, 5.0f, DamageType::Blunt, 0.0f, DamageType::Heat);
    EXPECT_EQ(DamageNumbers_Live(), 0);
    EXPECT_EQ(DamageNumbers_Spawned(), before);
    settings.damageNumbers = old;
    DamageNumbers_Reset();
}

TEST(DamageNumbers, SplitSumsToDealt) {
    float p1, p2;
    DamageNumbers_Split(10.0f, 6.0f, 4.0f, p1, p2);
    EXPECT_FLOAT_EQ(p1, 6.0f);
    EXPECT_FLOAT_EQ(p2, 4.0f);

    DamageNumbers_Split(5.0f, 3.0f, 0.0f, p1, p2);
    EXPECT_FLOAT_EQ(p1, 5.0f);
    EXPECT_FLOAT_EQ(p2, 0.0f);

    DamageNumbers_Split(3.0f, 0.0f, 0.0f, p1, p2);
    EXPECT_FLOAT_EQ(p1, 3.0f);
    EXPECT_FLOAT_EQ(p2, 0.0f);
}

TEST(DamageNumbers, TakenSitsBetweenPlayerAndSource) {
    DamageNumbers_Reset();
    const DVec3 playerPos{0.0, 0.0, 0.0};
    const Vector3 up{0.0f, 1.0f, 0.0f};
    const DVec3 sourceWorld{10.0, 5.0, 0.0};

    DamageNumbers_Taken(playerPos, up, true, sourceWorld, 3.0f, DamageType::Pierce, 0.0f, DamageType::Heat);
    const DamageNumber* dn = DamageNumbers_At(0);
    ASSERT_NE(dn, nullptr);
    EXPECT_TRUE(dn->used);
    EXPECT_EQ(dn->body, 0u);
    EXPECT_TRUE(dn->taken);
    EXPECT_NEAR(dn->pos.x, 0.8, 1e-6);
    EXPECT_NEAR(dn->pos.y, 1.0, 1e-6);
    EXPECT_NEAR(dn->pos.z, 0.0, 1e-6);

    DamageNumbers_Taken(playerPos, up, false, sourceWorld, 3.0f, DamageType::Pierce, 0.0f, DamageType::Heat);
    const DamageNumber* dn2 = DamageNumbers_At(1);
    ASSERT_NE(dn2, nullptr);
    EXPECT_TRUE(dn2->used);
    EXPECT_EQ(dn2->body, 0u);
    EXPECT_TRUE(dn2->taken);
    EXPECT_NEAR(dn2->pos.x, 0.0, 1e-6);
    EXPECT_NEAR(dn2->pos.y, 1.0, 1e-6);
    EXPECT_NEAR(dn2->pos.z, 0.0, 1e-6);
    DamageNumbers_Reset();
}
#endif
