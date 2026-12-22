#include "uipalette.h"

#include <raymath.h>
#include <algorithm>
#include <cstdlib>

namespace {
// Normal: the colours the game used. RedGreen: sky blue against vermillion (they differ in blue-yellow and in lightness,
// which protan and deutan keep). BlueYellow: bluish green against reddish purple (they differ in red-green, which tritan
// keeps). Okabe & Ito, "Color Universal Design" (2008).
const UiPalette kPalettes[] = {
    { { 0, 228, 48, 255 }, { 230, 41, 55, 255 }, { 255, 203, 0, 255 }, { 102, 191, 255, 255 } },   // Normal (raylib GREEN, RED, GOLD, SKYBLUE)
    { { 86, 180, 233, 255 }, { 213, 94, 0, 255 }, { 240, 228, 66, 255 }, { 230, 230, 230, 255 } },  // RedGreen
    { { 0, 158, 115, 255 }, { 204, 121, 167, 255 }, { 240, 240, 240, 255 }, { 0, 114, 178, 255 } }, // BlueYellow
};
const RolePalette kRoles[] = {
    { { 230, 70, 70, 255 }, { 120, 200, 90, 255 }, { 90, 200, 255, 255 }, { 250, 210, 70, 255 }, { 255, 60, 40, 255 }, { 230, 180, 110, 255 } }, // Normal: today's colours
    { { 213, 94, 0, 255 }, { 86, 180, 233, 255 }, { 230, 230, 230, 255 }, { 240, 228, 66, 255 }, { 213, 94, 0, 255 }, { 240, 228, 66, 255 } },  // RedGreen: hp,telegraph=bad; food=good; o2=info; pwr,wild=warn
    { { 180, 40, 60, 255 }, { 255, 205, 0, 255 }, { 140, 240, 240, 255 }, { 0, 90, 150, 255 }, { 204, 121, 167, 255 }, { 150, 100, 240, 255 } },  // BlueYellow: telegraph=bad; wild violet (warn is near-white, like the tame dot)
};
// RAYLIBGAME_COLOR_VISION=0/1/2 overrides the setting (benches and captures don't read settings.txt).
int EnvMode() { static const int m = [] { const char* e = getenv("RAYLIBGAME_COLOR_VISION"); return e && *e ? atoi(e) : -1; }(); return m; }
ColorVision gMode = EnvMode() >= 0 ? (ColorVision)EnvMode() : ColorVision::Normal;
}

void UiPalette_Set(ColorVision v) {
    if (EnvMode() >= 0) v = (ColorVision)EnvMode();
    gMode = (int)v >= 0 && v < ColorVision::Count ? v : ColorVision::Normal;
}
ColorVision UiPalette_Mode() { return gMode; }
const UiPalette& UiPaletteFor(ColorVision v) { return kPalettes[(int)v >= 0 && v < ColorVision::Count ? (int)v : 0]; }
const UiPalette& Ui() { return UiPaletteFor(gMode); }
const RolePalette& UiRolesFor(ColorVision v) { return kRoles[(int)v >= 0 && v < ColorVision::Count ? (int)v : 0]; }
const RolePalette& UiRoles() { return UiRolesFor(gMode); }
Color UiPalette_Lerp(float t) {
    t = std::clamp(t, 0.0f, 1.0f);
    const UiPalette& p = Ui();
    return t < 0.5f ? ColorLerp(p.bad, p.warn, t * 2.0f) : ColorLerp(p.warn, p.good, t * 2.0f - 1.0f);
}
const char* ColorVisionName(ColorVision v) {
    switch (v) {
    case ColorVision::RedGreen: return "Red-green";
    case ColorVision::BlueYellow: return "Blue-yellow";
    default: return "Normal";
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <cmath>
#include <vector>

namespace {
// Colour vision deficiency, simulated (Machado, Oliveira & Fernandes 2009, severity 1.0, on linear RGB), and the difference
// a viewer sees as CIE76 delta E in Lab (D65); the #1017 tests below use CIEDE2000.
enum class Cvd { Protan, Deutan, Tritan };
const float kMachado[3][9] = {
    { 0.152286f, 1.052583f, -0.204868f, 0.114503f, 0.786281f, 0.099216f, -0.003882f, -0.048116f, 1.051998f },
    { 0.367322f, 0.860646f, -0.227968f, 0.280085f, 0.672501f, 0.047413f, -0.011820f, 0.042940f, 0.968881f },
    { 1.255528f, -0.076749f, -0.178779f, -0.078411f, 0.930809f, 0.147602f, 0.004733f, 0.691367f, 0.303900f },
};
float ToLinear(unsigned char c) { const float v = c / 255.0f; return v <= 0.04045f ? v / 12.92f : powf((v + 0.055f) / 1.055f, 2.4f); }
Vector3 Seen(Color c, const float* m) {
    const float r = ToLinear(c.r), g = ToLinear(c.g), b = ToLinear(c.b);
    if (!m) return { r, g, b };
    return { std::clamp(m[0] * r + m[1] * g + m[2] * b, 0.0f, 1.0f), std::clamp(m[3] * r + m[4] * g + m[5] * b, 0.0f, 1.0f),
             std::clamp(m[6] * r + m[7] * g + m[8] * b, 0.0f, 1.0f) };
}
Vector3 Lab(Vector3 rgb) {
    const float X = (0.4124f * rgb.x + 0.3576f * rgb.y + 0.1805f * rgb.z) / 0.95047f;
    const float Y = 0.2126f * rgb.x + 0.7152f * rgb.y + 0.0722f * rgb.z;
    const float Z = (0.0193f * rgb.x + 0.1192f * rgb.y + 0.9505f * rgb.z) / 1.08883f;
    auto f = [](float t) { return t > 0.008856f ? cbrtf(t) : 7.787f * t + 16.0f / 116.0f; };
    return { 116.0f * f(Y) - 16.0f, 500.0f * (f(X) - f(Y)), 200.0f * (f(Y) - f(Z)) };
}
float DeltaE(Color a, Color b, const float* m) { return Vector3Distance(Lab(Seen(a, m)), Lab(Seen(b, m))); }
constexpr float kApart = 40.0f; // delta E: clearly different at a glance (2.3 is "just noticeable")
}

TEST(UiPalette, GoodAndBadStayApartForTheVisionTheyAreFor) {
    const UiPalette& rg = UiPaletteFor(ColorVision::RedGreen);
    EXPECT_GT(DeltaE(rg.good, rg.bad, kMachado[(int)Cvd::Protan]), kApart);
    EXPECT_GT(DeltaE(rg.good, rg.bad, kMachado[(int)Cvd::Deutan]), kApart);
    EXPECT_GT(DeltaE(rg.good, rg.bad, nullptr), kApart);
    const UiPalette& by = UiPaletteFor(ColorVision::BlueYellow);
    EXPECT_GT(DeltaE(by.good, by.bad, kMachado[(int)Cvd::Tritan]), kApart);
    EXPECT_GT(DeltaE(by.good, by.bad, nullptr), kApart);
    // And the reason for the setting: the normal green and red come much closer under deutan vision than they look normally.
    const UiPalette& n = UiPaletteFor(ColorVision::Normal);
    EXPECT_LT(DeltaE(n.good, n.bad, kMachado[(int)Cvd::Deutan]), DeltaE(n.good, n.bad, nullptr) * 0.5f);
}

TEST(UiPalette, BadIsApartFromWarnToo) {
    for (ColorVision v : { ColorVision::RedGreen, ColorVision::BlueYellow }) {
        const UiPalette& p = UiPaletteFor(v);
        const float* m = kMachado[v == ColorVision::RedGreen ? (int)Cvd::Deutan : (int)Cvd::Tritan];
        EXPECT_GT(DeltaE(p.bad, p.warn, m), 25.0f) << ColorVisionName(v);
    }
}

TEST(UiPalette, TheModeSwitchesTheColours) {
    UiPalette_Set(ColorVision::RedGreen);
    EXPECT_EQ(Ui().good.b, UiPaletteFor(ColorVision::RedGreen).good.b);
    EXPECT_EQ(UiPalette_Lerp(0.0f).r, Ui().bad.r);
    EXPECT_EQ(UiPalette_Lerp(1.0f).b, Ui().good.b);
    UiPalette_Set(ColorVision::Normal);
    EXPECT_EQ(Ui().bad.r, 230);
}

namespace {
// CIEDE2000 (Sharma, Wu & Dalal 2005): the measure of the #1017 proposal's contrast table.
float DeltaE2000(Color x, Color y, const float* m) {
    const Vector3 p = Lab(Seen(x, m)), q = Lab(Seen(y, m));
    const float c7 = powf((hypotf(p.y, p.z) + hypotf(q.y, q.z)) * 0.5f, 7.0f), k = powf(25.0f, 7.0f);
    const float a = 1.0f + 0.5f * (1.0f - sqrtf(c7 / (c7 + k)));
    const float c1 = hypotf(p.y * a, p.z), c2 = hypotf(q.y * a, q.z);
    auto hue = [](float b, float aa) { const float h = atan2f(b, aa) * RAD2DEG; return h < 0.0f ? h + 360.0f : h; };
    const float h1 = hue(p.z, p.y * a), h2 = hue(q.z, q.y * a);
    float dh = h2 - h1, hm = h1 + h2;
    if (c1 * c2 == 0.0f) dh = 0.0f;
    else {
        if (dh > 180.0f) dh -= 360.0f; else if (dh < -180.0f) dh += 360.0f;
        if (fabsf(h1 - h2) > 180.0f) hm += hm < 360.0f ? 360.0f : -360.0f;
        hm *= 0.5f;
    }
    const float dH = 2.0f * sqrtf(c1 * c2) * sinf(dh * 0.5f * DEG2RAD);
    const float lm = (p.x + q.x) * 0.5f, cm = (c1 + c2) * 0.5f, l50 = (lm - 50.0f) * (lm - 50.0f);
    auto cosd = [](float d) { return cosf(d * DEG2RAD); };
    const float t = 1.0f - 0.17f * cosd(hm - 30.0f) + 0.24f * cosd(2.0f * hm) + 0.32f * cosd(3.0f * hm + 6.0f) - 0.2f * cosd(4.0f * hm - 63.0f);
    const float dTheta = 30.0f * expf(-powf((hm - 275.0f) / 25.0f, 2.0f));
    const float rc = 2.0f * sqrtf(powf(cm, 7.0f) / (powf(cm, 7.0f) + k));
    const float l = (q.x - p.x) / (1.0f + 0.015f * l50 / sqrtf(20.0f + l50)), c = (c2 - c1) / (1.0f + 0.045f * cm), h = dH / (1.0f + 0.015f * cm * t);
    return sqrtf(l * l + c * c + h * h - sinf(2.0f * dTheta * DEG2RAD) * rc * c * h);
}
}

// (#1017 option C) Blue-yellow: every signal pair stays at least as far apart as the proposal's table says, in each
// simulated vision {normal, deutan, protan, tritan}.
TEST(UiPalette, BlueYellowSignalPairsReachTheProposalsContrast) {
    const UiPalette& p = UiPaletteFor(ColorVision::BlueYellow);
    const RolePalette& r = UiRolesFor(ColorVision::BlueYellow);
    struct Group { const char* name; std::vector<Color> colours; float min[4]; };
    const Group groups[] = {
        { "build: good / bad", { p.good, p.bad }, { 63, 16, 28, 55 } },
        { "meters: good / warn / bad", { p.good, p.warn, p.bad }, { 34, 16, 28, 33 } },
        { "minimap: hostile / wild / tame", { p.bad, r.wild, RAYWHITE }, { 22, 23, 16, 25 } },
        { "vitals: O2 / PWR / HP / FOOD", { r.o2, r.pwr, r.hp, r.food }, { 41, 37, 32, 37 } },
    };
    const float* visions[4] = { nullptr, kMachado[(int)Cvd::Deutan], kMachado[(int)Cvd::Protan], kMachado[(int)Cvd::Tritan] };
    for (const Group& g : groups)
        for (int v = 0; v < 4; ++v)
            for (size_t i = 0; i < g.colours.size(); ++i)
                for (size_t j = i + 1; j < g.colours.size(); ++j)
                    EXPECT_GT(DeltaE2000(g.colours[i], g.colours[j], visions[v]), g.min[v] - 0.5f) // (the table is rounded)
                        << g.name << ", vision " << v << ", pair " << i << "/" << j;
}

// (#1017) The retune is Blue-yellow only: the wild dot keeps tan in Normal and the warn yellow in Red-green.
TEST(UiPalette, WildDotKeepsItsColourOutsideBlueYellow) {
    const Color normal = UiRolesFor(ColorVision::Normal).wild, rg = UiRolesFor(ColorVision::RedGreen).wild;
    const Color warn = UiPaletteFor(ColorVision::RedGreen).warn;
    EXPECT_EQ(normal.r, 230); EXPECT_EQ(normal.g, 180); EXPECT_EQ(normal.b, 110);
    EXPECT_EQ(rg.r, warn.r); EXPECT_EQ(rg.g, warn.g); EXPECT_EQ(rg.b, warn.b);
}
#endif
