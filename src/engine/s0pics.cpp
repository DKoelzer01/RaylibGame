#include "s0pics.h"

#include <cmath>
#include <fstream>
#include <limits>

namespace s0pics {
namespace {

// Ground height in metres: groundUm (micrometres) when given, else the column's bed.
float GroundM(const s0snap::Snapshot& s, int i, int j, const std::vector<int64_t>* groundUm) {
    if (groundUm) return (*groundUm)[(size_t)j * s.nx + i] * 1e-6f;
    return s.at(i, j).bedM;
}

uint8_t LerpChannel(uint8_t a, uint8_t b, float t) {
    return (uint8_t)std::lround((float)a + ((float)b - (float)a) * t);
}

Pixel LerpPixel(Pixel a, Pixel b, float t) {
    return Pixel{LerpChannel(a.r, b.r, t), LerpChannel(a.g, b.g, t), LerpChannel(a.b, b.b, t)};
}

} // namespace

Image TopMap(const s0snap::Snapshot& s, const std::vector<int64_t>* groundUm) {
    if (s.nx <= 0 || s.ny <= 0 || s.col.size() < (size_t)s.nx * (size_t)s.ny) return Image{};

    float minGround = std::numeric_limits<float>::infinity();
    float maxGround = -std::numeric_limits<float>::infinity();
    for (int j = 0; j < s.ny; ++j)
        for (int i = 0; i < s.nx; ++i) {
            const float g = GroundM(s, i, j, groundUm);
            if (g < minGround) minGround = g;
            if (g > maxGround) maxGround = g;
        }

    Image img;
    img.w = s.nx;
    img.h = s.ny;
    img.px.resize((size_t)img.w * img.h);
    for (int j = 0; j < s.ny; ++j)
        for (int i = 0; i < s.nx; ++i) {
            const s0snap::Column& c = s.at(i, j);
            Pixel p;
            if (c.depthM > 0) {
                const float t = std::min(c.depthM, 2.0f) / 2.0f; // 2 m depth is fully deep blue
                p = LerpPixel(Pixel{60, 140, 200}, Pixel{10, 50, 140}, t);
            } else {
                const float t = (maxGround > minGround) ? (GroundM(s, i, j, groundUm) - minGround) / (maxGround - minGround) : 0.0f;
                p = LerpPixel(Pixel{90, 80, 70}, Pixel{180, 165, 140}, t);
            }
            if (std::isfinite(c.lidM)) { // a roof over the column darkens it
                p.r = (uint8_t)(p.r / 2);
                p.g = (uint8_t)(p.g / 2);
                p.b = (uint8_t)(p.b / 2);
            }
            img.at(i, img.h - 1 - j) = p; // row 0 is the top, so north (high j) goes first
        }
    return img;
}

bool WritePpm(const char* path, const Image& img) {
    std::ofstream out(path, std::ios::binary);
    if (!out) return false;
    out << "P6\n" << img.w << ' ' << img.h << "\n255\n";
    if (!out) return false;
    for (const Pixel& p : img.px) {
        const char bytes[3] = {(char)p.r, (char)p.g, (char)p.b};
        out.write(bytes, 3);
        if (!out) return false;
    }
    out.flush();
    return (bool)out;
}

Image CrossSection(const s0snap::Snapshot&, Axis, int, const std::vector<int64_t>*) {
    return Image{}; // implemented in the next chunk
}

} // namespace s0pics

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

#include <cstdio>
#include <fstream>
#include <vector>

TEST(S0Pics, TopMapShowsBedStepAndWaterDepth) {
    s0snap::Snapshot s;
    s.nx = 4;
    s.ny = 3;
    s.cellM = 1; // 1 m columns
    s.col.resize(12);
    auto at = [&](int i, int j) -> s0snap::Column& { return s.col[(size_t)j * s.nx + i]; };
    for (int j = 0; j < s.ny; ++j)
        for (int i = 0; i < s.nx; ++i) at(i, j).bedM = (i < 2) ? 0.0f : 2.0f; // bed step at i = 2
    at(0, 0).depthM = 0.5f;
    at(3, 2).depthM = 2.0f;
    at(1, 1).lidM = 5.0f; // finite lid: a roof over a dry low column

    const s0pics::Image img = s0pics::TopMap(s);
    ASSERT_EQ(img.w, 4);
    ASSERT_EQ(img.h, 3);
    ASSERT_EQ(img.px.size(), 12u);

    // Shallow (0.5 m): t = 0.25 between shallow and deep blue.
    EXPECT_EQ(img.at(0, 2), (s0pics::Pixel{48, 118, 185})); // j = 0 maps to the bottom row
    // Deep (2.0 m): fully deep blue.
    EXPECT_EQ(img.at(3, 0), (s0pics::Pixel{10, 50, 140})); // j = 2 maps to the top row
    // Dry beds: high bed is the bright end of the ramp, low bed the dark end.
    EXPECT_EQ(img.at(2, 1), (s0pics::Pixel{180, 165, 140}));
    EXPECT_EQ(img.at(0, 1), (s0pics::Pixel{90, 80, 70}));
    EXPECT_LT(img.at(0, 1).r, img.at(2, 1).r);
    // Lid pixel: low-bed dry colour halved by integer division.
    EXPECT_EQ(img.at(1, 1), (s0pics::Pixel{45, 40, 35}));
}

TEST(S0Pics, WritePpmRoundTripsPixels) {
    s0pics::Image img;
    img.w = 2;
    img.h = 1;
    img.px = {s0pics::Pixel{255, 0, 0}, s0pics::Pixel{0, 255, 0}};
    const char* path = "s0pics_test.ppm";
    ASSERT_TRUE(s0pics::WritePpm(path, img));

    std::ifstream in(path, std::ios::binary);
    ASSERT_TRUE(in.good());
    std::vector<char> data((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    in.close();
    std::remove(path);

    const std::string header = "P6\n2 1\n255\n";
    ASSERT_EQ(data.size(), header.size() + 6u);
    EXPECT_EQ(std::string(data.begin(), data.begin() + (long)header.size()), header);
    const char expected[6] = {(char)255, 0, 0, 0, (char)255, 0};
    EXPECT_TRUE(std::equal(expected, expected + 6, data.begin() + (long)header.size()));
}

#endif // RAYLIBGAME_UNIT_TESTS
