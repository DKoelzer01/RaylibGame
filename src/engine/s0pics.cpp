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

Image CrossSection(const s0snap::Snapshot& s, Axis axis, int fixed, const std::vector<int64_t>* groundUm) {
    if (s.nx <= 0 || s.ny <= 0 || s.col.size() < (size_t)s.nx * (size_t)s.ny) return Image{};
    if (groundUm && groundUm->size() < (size_t)s.nx * (size_t)s.ny) return Image{};
    if (axis == Axis::Row && (fixed < 0 || fixed >= s.ny)) return Image{};
    if (axis == Axis::Column && (fixed < 0 || fixed >= s.nx)) return Image{};

    const float cellM = s.cellM <= 0 ? 1.0f : s.cellM; // non-positive cell edge counts as 1 m
    const int w = (axis == Axis::Row) ? s.nx : s.ny; // x runs over i for a row, over j for a column

    // Height of the tallest thing on the line: ground, water surface, or a roof.
    float top = -std::numeric_limits<float>::infinity();
    for (int x = 0; x < w; ++x) {
        const int i = (axis == Axis::Row) ? x : fixed;
        const int j = (axis == Axis::Row) ? fixed : x;
        const s0snap::Column& c = s.at(i, j);
        top = std::max(top, GroundM(s, i, j, groundUm));
        if (c.depthM > 0) top = std::max(top, c.surfM);
        if (std::isfinite(c.lidM)) top = std::max(top, c.lidM);
    }
    const int h = std::max(1, (int)std::ceil(top / cellM));

    Image img;
    img.w = w;
    img.h = h;
    img.px.resize((size_t)w * h);
    for (int y = 0; y < h; ++y) {
        const float z0 = (float)(h - 1 - y) * cellM; // bottom of the pixel's height band, m
        for (int x = 0; x < w; ++x) {
            const int i = (axis == Axis::Row) ? x : fixed;
            const int j = (axis == Axis::Row) ? fixed : x;
            const s0snap::Column& c = s.at(i, j);
            Pixel p;
            const int k = (int)(z0 / cellM); // cell layer holding the band's bottom
            const s0snap::Box3* box = nullptr;
            if (c.box >= 0 && (size_t)c.box < s.box.size()) {
                const s0snap::Box3& b = s.box[(size_t)c.box];
                if (i >= b.x0 && i < b.x0 + b.nx && j >= b.y0 && j < b.y0 + b.ny) box = &b;
            }
            if (box && k >= 0 && k < box->nz && box->cells.size() >= (size_t)box->nx * (size_t)box->ny * (size_t)box->nz) {
                const s0snap::Cell& cell = box->at(i, j, k);
                if ((cell.flags & s0snap::kCellSolid) || z0 < (float)k * cellM + cell.shareM) {
                    p = Pixel{110, 100, 90}; // solid
                } else if (cell.fillM > 0 && z0 < (float)k * cellM + cell.shareM + cell.fillM) {
                    const float t = std::min(cell.fillM, 2.0f) / 2.0f; // 2 m depth is fully deep blue
                    p = LerpPixel(Pixel{60, 140, 200}, Pixel{10, 50, 140}, t);
                } else {
                    p = Pixel{190, 220, 235}; // sky
                }
            } else {
                const float groundM = GroundM(s, i, j, groundUm);
                if (z0 < groundM) {
                    p = Pixel{110, 100, 90}; // solid ground
                } else if (c.depthM > 0 && z0 < c.surfM) {
                    const float t = std::min(c.depthM, 2.0f) / 2.0f; // 2 m depth is fully deep blue
                    p = LerpPixel(Pixel{60, 140, 200}, Pixel{10, 50, 140}, t);
                } else if (std::isfinite(c.lidM) && z0 >= c.lidM) {
                    p = Pixel{110, 100, 90}; // solid roof
                } else {
                    p = Pixel{190, 220, 235}; // sky
                }
            }
            img.at(x, y) = p;
        }
    }
    return img;
}

} // namespace s0pics

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

#include <chrono>
#include <cstdio>
#include <filesystem>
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
    const std::string path = (std::filesystem::temp_directory_path() /
        ("s0pics_test_" + std::to_string((long long)std::chrono::steady_clock::now().time_since_epoch().count()) + ".ppm")).string();
    ASSERT_TRUE(s0pics::WritePpm(path.c_str(), img));

    std::ifstream in(path.c_str(), std::ios::binary);
    ASSERT_TRUE(in.good());
    std::vector<char> data((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    in.close();
    std::remove(path.c_str());

    const std::string header = "P6\n2 1\n255\n";
    ASSERT_EQ(data.size(), header.size() + 6u);
    EXPECT_EQ(std::string(data.begin(), data.begin() + (long)header.size()), header);
    const char expected[6] = {(char)255, 0, 0, 0, (char)255, 0};
    EXPECT_TRUE(std::equal(expected, expected + 6, data.begin() + (long)header.size()));
}

// Shared fixture: 4 x 3 columns, 1 m cells, bed step at i = 2 along row j = 1,
// with surfM 1.0 (depth 1) at i = 0 and surfM 3.0 (depth 1) at i = 2, dry elsewhere.
s0snap::Snapshot CrossSectionSnapshot() {
    s0snap::Snapshot s;
    s.nx = 4;
    s.ny = 3;
    s.cellM = 1; // 1 m columns
    s.col.resize(12);
    auto at = [&](int i, int j) -> s0snap::Column& { return s.col[(size_t)j * s.nx + i]; };
    for (int j = 0; j < s.ny; ++j)
        for (int i = 0; i < s.nx; ++i) at(i, j).bedM = (i < 2) ? 0.0f : 2.0f; // bed step at i = 2
    at(0, 1).depthM = 1.0f;
    at(0, 1).surfM = 1.0f;
    at(2, 1).depthM = 1.0f;
    at(2, 1).surfM = 3.0f;
    return s;
}

TEST(S0Pics, CrossSectionRowShowsBedWaterAndSky) {
    const s0pics::Image img = s0pics::CrossSection(CrossSectionSnapshot(), s0pics::Axis::Row, 1);
    ASSERT_EQ(img.w, 4);
    ASSERT_EQ(img.h, 3); // tallest surface is 3 m
    EXPECT_EQ(img.at(0, 0), (s0pics::Pixel{190, 220, 235})); // top row: above the 1 m surface
    EXPECT_EQ(img.at(0, 1), (s0pics::Pixel{190, 220, 235})); // middle row: band [1, 2) is above the 1 m surface
    EXPECT_EQ(img.at(0, 2), (s0pics::Pixel{35, 95, 170})); // bottom row: water, depth 1 m (t = 0.5)
    EXPECT_EQ(img.at(2, 0), (s0pics::Pixel{35, 95, 170})); // top row: water, depth 1 m over the 2 m bed
    EXPECT_EQ(img.at(2, 1), (s0pics::Pixel{110, 100, 90})); // middle row: below the 2 m bed
    EXPECT_EQ(img.at(2, 2), (s0pics::Pixel{110, 100, 90})); // bottom row: below the 2 m bed
}

TEST(S0Pics, CrossSectionColumnAndGroundOverride) {
    const s0pics::Image img = s0pics::CrossSection(CrossSectionSnapshot(), s0pics::Axis::Column, 0);
    ASSERT_EQ(img.w, 3);
    ASSERT_EQ(img.h, 1); // tallest surface on column i = 0 is 1 m
    EXPECT_EQ(img.at(1, 0), (s0pics::Pixel{35, 95, 170})); // j = 1: water, depth 1 m (t = 0.5)
    EXPECT_EQ(img.at(0, 0), (s0pics::Pixel{190, 220, 235})); // j = 0: dry, band [0, 1) is at the 0 m bed: sky
    EXPECT_EQ(img.at(2, 0), (s0pics::Pixel{190, 220, 235})); // j = 2: dry, band [0, 1) is at the 0 m bed: sky

    // Ground override: column (0, 1) raised to 2.0 m beats the 0 m bed.
    s0snap::Snapshot s = CrossSectionSnapshot();
    std::vector<int64_t> groundUm(12, 0);
    groundUm[(size_t)1 * s.nx + 0] = 2000000; // 2.0 m in micrometres
    const s0pics::Image over = s0pics::CrossSection(s, s0pics::Axis::Column, 0, &groundUm);
    EXPECT_EQ(over.at(1, 1), (s0pics::Pixel{110, 100, 90})); // middle row: solid ground at 2 m
}

#endif // RAYLIBGAME_UNIT_TESTS
