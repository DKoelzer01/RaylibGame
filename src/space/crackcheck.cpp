// --crack-check (#725), shared by main.cpp and the visual/crack-check scenario: see crackcheck.h.
#include "crackcheck.h"
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

// --crack-check (#725): magenta (the clear colour, nothing drawn) pixels that are holes in the terrain, not open sky. With
// the skybox off the sky is magenta too: magenta connected to the screen's top edge (4-way, through the gaps in the HUD's
// text) is sky; magenta enclosed by drawn pixels is a hole. Colour test loose enough for the tonemapped composite. The sky
// spreads through magenta-tinted pixels too (anti-aliased edges, where far terrain blends into it), or a horizon pixel pair
// sealing a bit of sky off reads as a hole (the 4-5 left after the HUD went, #725).
// step: sample every step-th pixel both ways. skyOut: the magenta samples taken as sky.
long CrackHoles(const Color* px, int w, int h, int step, long* skyOut, const std::function<bool(int, int)>& rayToSky) {
    auto magenta = [](Color c) { return c.r > 200 && c.g < 60 && c.b > 200; };
    const int gw = (w + step - 1) / step, gh = (h + step - 1) / step;
    auto tinted = [](Color c) { return (int)c.r - (int)c.g > 25 && (int)c.b - (int)c.g > 25; }; // magenta, or a blend with it
    std::vector<uint8_t> m((size_t)gw * gh), t((size_t)gw * gh), seen((size_t)gw * gh, 0);
    long total = 0;
    for (int y = 0; y < gh; ++y)
        for (int x = 0; x < gw; ++x) { const Color c = px[(size_t)(y * step) * w + x * step]; m[(size_t)y * gw + x] = magenta(c); t[(size_t)y * gw + x] = magenta(c) || tinted(c); total += m[(size_t)y * gw + x]; }
    std::vector<int> stack;
    for (int x = 0; x < gw; ++x) if (t[x]) { seen[x] = 1; stack.push_back(x); }
    long sky = 0;
    while (!stack.empty()) {
        const int i = stack.back(); stack.pop_back(); sky += m[i];
        const int x = i % gw, y = i / gw;
        const int nb[4] = { x > 0 ? i - 1 : -1, x + 1 < gw ? i + 1 : -1, y > 0 ? i - gw : -1, y + 1 < gh ? i + gw : -1 };
        for (int j : nb) if (j >= 0 && t[j] && !seen[j]) { seen[j] = 1; stack.push_back(j); }
    }
    // (#904/#910) Enclosed magenta can still be sky: between tree canopies. With rayToSky, each enclosed patch's middle pixel
    // is cast from the camera and the patch counts as sky when that ray misses the ground.
    if (rayToSky)
        for (int s0 = 0; s0 < gw * gh; ++s0) {
            if (!m[s0] || seen[s0]) continue;
            std::vector<int> comp{ s0 }; seen[s0] = 1;
            for (size_t k = 0; k < comp.size(); ++k) {
                const int i = comp[k], x = i % gw, y = i / gw;
                const int nb[4] = { x > 0 ? i - 1 : -1, x + 1 < gw ? i + 1 : -1, y > 0 ? i - gw : -1, y + 1 < gh ? i + gw : -1 };
                for (int j : nb) if (j >= 0 && t[j] && !seen[j]) { seen[j] = 1; comp.push_back(j); }
            }
            const int mid = comp[comp.size() / 2];
            if (rayToSky((mid % gw) * step, (mid / gw) * step)) for (int i : comp) sky += m[i];
        }
    if (skyOut) *skyOut = sky;
    return total - sky;
}

std::string FlatEvidencePath(const std::string& runDir) {
    return runDir.empty() ? "bench_flat_view.png" : runDir + "/flat_view.png";
}

std::string FlatFailureMessage(const std::string& label, double x, double y, double z, double height, const std::string& path) {
    char buf[512];
    std::snprintf(buf, sizeof buf, "bench: flat view evidence: %s | camera %.1f %.1f %.1f, %.1f m over the ground | saved %s\n",
                  label.c_str(), x, y, z, height, path.c_str());
    return buf;
}

bool FlatPicture(const Color* px, long n) {
    long other = 0;
    for (long i = 1; i < n; ++i)
        other += std::abs(px[i].r - px[0].r) > 4 || std::abs(px[i].g - px[0].g) > 4 || std::abs(px[i].b - px[0].b) > 4;
    return other * 1000 <= n;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(FlatEvidencePath, RunFolderWhenThereIsOne) {
    EXPECT_EQ(FlatEvidencePath("/runs/ci/scenarios/part1/fluid_x"), "/runs/ci/scenarios/part1/fluid_x/flat_view.png");
    EXPECT_EQ(FlatEvidencePath(""), "bench_flat_view.png");
}

TEST(FlatFailureMessage, NamesTestCameraAndSavedPath) {
    EXPECT_EQ(FlatFailureMessage("light/flare-cave", 1.25, 2.5, 3.75, -1.0, "/runs/light/flare-cave/flat_view.png"),
              "bench: flat view evidence: light/flare-cave | camera 1.2 2.5 3.8, -1.0 m over the ground | saved /runs/light/flare-cave/flat_view.png\n");
    EXPECT_EQ(FlatFailureMessage("--seed 9 --bench 3 --test-wall", 0.0, 0.0, 0.0, 42.0, "bench_flat_view.png"),
              "bench: flat view evidence: --seed 9 --bench 3 --test-wall | camera 0.0 0.0 0.0, 42.0 m over the ground | saved bench_flat_view.png\n");
}

TEST(FlatPicture, OneColourIsFlatAndADrawnViewIsNot) {
    std::vector<Color> px(2000, Color{ 0, 0, 0, 255 });
    EXPECT_TRUE(FlatPicture(px.data(), (long)px.size()));
    EXPECT_TRUE(FlatPicture(nullptr, 0));
    px[1] = { 4, 4, 4, 255 };                                 // within the tolerance
    px[2] = px[3] = { 200, 200, 200, 255 };                   // 2 in 2000: still flat
    EXPECT_TRUE(FlatPicture(px.data(), (long)px.size()));
    px[4] = { 0, 0, 5, 255 };                                 // the third one that differs
    EXPECT_FALSE(FlatPicture(px.data(), (long)px.size()));
    for (size_t i = 0; i < px.size(); ++i) px[i] = { (unsigned char)(i % 256), 90, 40, 255 };
    EXPECT_FALSE(FlatPicture(px.data(), (long)px.size()));
}
#endif
