#include "picturemetrics.h"
#include <cmath>
#include <algorithm>
#include <cstdlib>

long Picture_NonFinite(const float* rgba, int w, int h) {
    if (!rgba || w <= 0 || h <= 0) return 0;
    size_t pixels = (size_t)w * (size_t)h;
    long count = 0;
    for (size_t i = 0; i < pixels; ++i) {
        size_t base = i * 4;
        if (!std::isfinite(rgba[base]) || !std::isfinite(rgba[base+1]) ||
            !std::isfinite(rgba[base+2]) || !std::isfinite(rgba[base+3])) {
            ++count;
        }
    }
    return count;
}

long Picture_OverBrightF(const float* rgba, int w, int h, float limit) {
    if (!rgba || w <= 0 || h <= 0) return 0;
    size_t pixels = (size_t)w * (size_t)h;
    long count = 0;
    for (size_t i = 0; i < pixels; ++i) {
        size_t base = i * 4;
        float r = rgba[base], g = rgba[base+1], b = rgba[base+2], a = rgba[base+3];
        if (!std::isfinite(r) || !std::isfinite(g) || !std::isfinite(b) || !std::isfinite(a)) continue;
        float luma = 0.2126f * r + 0.7152f * g + 0.0722f * b;
        if (luma > limit) ++count;
    }
    return count;
}

static inline int Luma8(const unsigned char* rgba, size_t idx) {
    size_t base = idx * 4;
    return (54 * rgba[base] + 183 * rgba[base+1] + 19 * rgba[base+2]) >> 8;
}

long Picture_OverBright8(const unsigned char* rgba, int w, int h, int limit) {
    if (!rgba || w <= 0 || h <= 0) return 0;
    size_t pixels = (size_t)w * (size_t)h;
    long count = 0;
    for (size_t i = 0; i < pixels; ++i) {
        if (Luma8(rgba, i) >= limit) ++count;
    }
    return count;
}

long Picture_Speckles(const unsigned char* rgba, int w, int h, int minDiff) {
    if (!rgba || w <= 0 || h <= 0) return 0;
    long count = 0;
    for (int y = 1; y < h - 1; ++y) {
        for (int x = 1; x < w - 1; ++x) {
            size_t idx = (size_t)y * (size_t)w + (size_t)x;
            int center = Luma8(rgba, idx);
            int maxN = 0;
            for (int dy = -1; dy <= 1; ++dy) {
                for (int dx = -1; dx <= 1; ++dx) {
                    if (dx == 0 && dy == 0) continue;
                    size_t nidx = (size_t)(y + dy) * (size_t)w + (size_t)(x + dx);
                    int nl = Luma8(rgba, nidx);
                    if (nl > maxN) maxN = nl;
                }
            }
            if (center >= maxN + minDiff) ++count;
        }
    }
    return count;
}

static inline int MaxAbsDiff(const unsigned char* a, const unsigned char* b, size_t idx) {
    size_t base = idx * 4;
    int dr = abs((int)a[base] - (int)b[base]);
    int dg = abs((int)a[base+1] - (int)b[base+1]);
    int db = abs((int)a[base+2] - (int)b[base+2]);
    return std::max({dr, dg, db});
}

double Picture_FlickerShare(const unsigned char* prev, const unsigned char* mid, const unsigned char* next, int w, int h, int threshold) {
    if (!prev || !mid || !next || w <= 0 || h <= 0) return 0.0;
    size_t pixels = (size_t)w * (size_t)h;
    long flickerCount = 0;
    for (size_t i = 0; i < pixels; ++i) {
        int diffPrevMid = MaxAbsDiff(prev, mid, i);
        int diffMidNext = MaxAbsDiff(mid, next, i);
        int diffPrevNext = MaxAbsDiff(prev, next, i);
        if (diffPrevMid > threshold && diffMidNext > threshold && diffPrevNext <= threshold) {
            ++flickerCount;
        }
    }
    return (double)flickerCount / (double)pixels;
}

long Picture_SkyNear(const unsigned char* rgba, int w, int h, int x0, int y0, int x1, int y1, int sr, int sg, int sb, int tol) {
    if (!rgba || w <= 0 || h <= 0) return 0;
    x0 = std::max(0, std::min(x0, w)); y0 = std::max(0, std::min(y0, h));
    x1 = std::max(0, std::min(x1, w)); y1 = std::max(0, std::min(y1, h));
    if (x1 <= x0 || y1 <= y0) return 0;
    long n = 0;
    for (int y = y0; y < y1; ++y)
        for (int x = x0; x < x1; ++x) {
            const unsigned char* p = rgba + ((size_t)y * w + x) * 4;
            if (std::max({std::abs((int)p[0] - sr), std::abs((int)p[1] - sg), std::abs((int)p[2] - sb)}) <= tol) ++n;
        }
    return n;
}

void Picture_SkyMask(const unsigned char* rgba, int w, int h, int x0, int y0, int x1, int y1, int sr, int sg, int sb, int tol, unsigned char* out) {
    if (!rgba || !out || w <= 0 || h <= 0) return;
    x0 = std::max(0, std::min(x0, w)); y0 = std::max(0, std::min(y0, h));
    x1 = std::max(0, std::min(x1, w)); y1 = std::max(0, std::min(y1, h));
    if (x1 <= x0 || y1 <= y0) return;
    for (int y = y0; y < y1; ++y)
        for (int x = x0; x < x1; ++x) {
            const unsigned char* p = rgba + ((size_t)y * w + x) * 4;
            out[(size_t)(y - y0) * (x1 - x0) + (x - x0)] =
                std::max({std::abs((int)p[0] - sr), std::abs((int)p[1] - sg), std::abs((int)p[2] - sb)}) <= tol ? 1 : 0;
        }
}

long Picture_SkyTransient(const unsigned char* cur, const unsigned char* settled, size_t count) {
    if (!cur || !settled) return 0;
    long n = 0;
    for (size_t i = 0; i < count; ++i)
        if (cur[i] && !settled[i]) ++n;
    return n;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#include <vector>
#include <limits>

static std::vector<unsigned char> Flat(int w, int h, unsigned char v) {
    std::vector<unsigned char> buf((size_t)w * (size_t)h * 4, v);
    for (size_t i = 0; i < (size_t)w * (size_t)h; ++i)
        buf[i * 4 + 3] = 255;
    return buf;
}

static std::vector<float> FlatF(int w, int h, float v) {
    std::vector<float> buf((size_t)w * (size_t)h * 4, v);
    for (size_t i = 0; i < (size_t)w * (size_t)h; ++i)
        buf[i * 4 + 3] = 1.0f;
    return buf;
}

TEST(PictureMetrics, SkyNear) {
    // 4x3 RGBA; reference sky (100,150,200), tol 10.
    std::vector<unsigned char> img(4u * 3u * 4u, 0);
    auto setPx = [&](int x, int y, int r, int g, int b) {
        size_t p = ((size_t)y * 4 + x) * 4;
        img[p] = (unsigned char)r; img[p + 1] = (unsigned char)g; img[p + 2] = (unsigned char)b; img[p + 3] = 255;
    };
    setPx(0, 0, 100, 150, 200); // exact
    setPx(1, 0, 110, 150, 200); // diff 10: in
    setPx(2, 0, 111, 150, 200); // diff 11: out
    setPx(3, 0, 100, 140, 190); // diff 10: in
    setPx(0, 1, 50, 50, 50);    // out
    EXPECT_EQ(Picture_SkyNear(img.data(), 4, 3, 0, 0, 4, 1, 100, 150, 200, 10), 3L);
    EXPECT_EQ(Picture_SkyNear(img.data(), 4, 3, 1, 0, 3, 1, 100, 150, 200, 10), 1L); // only (1,0)
    EXPECT_EQ(Picture_SkyNear(img.data(), 4, 3, -2, -1, 99, 99, 100, 150, 200, 10), 3L); // clamped
    EXPECT_EQ(Picture_SkyNear(nullptr, 4, 3, 0, 0, 4, 3, 100, 150, 200, 10), 0L);
    EXPECT_EQ(Picture_SkyNear(img.data(), 0, 3, 0, 0, 4, 3, 100, 150, 200, 10), 0L);
    EXPECT_EQ(Picture_SkyNear(img.data(), 4, 3, 2, 0, 2, 1, 100, 150, 200, 10), 0L); // empty rect
}

TEST(PictureMetrics, SkyTransient) {
    const unsigned char cur[] = {1, 1, 0, 1, 0};
    const unsigned char settled[] = {1, 0, 0, 1, 1};
    EXPECT_EQ(Picture_SkyTransient(cur, settled, 5), 1L);
    EXPECT_EQ(Picture_SkyTransient(cur, cur, 5), 0L);
    EXPECT_EQ(Picture_SkyTransient(nullptr, settled, 5), 0L);
    EXPECT_EQ(Picture_SkyTransient(cur, nullptr, 5), 0L);
    EXPECT_EQ(Picture_SkyTransient(cur, settled, 0), 0L);
    // 4x3 RGBA; reference sky (100,150,200), tol 10; row 0 as in SkyNear.
    std::vector<unsigned char> img(4u * 3u * 4u, 0);
    auto setPx = [&](int x, int y, int r, int g, int b) {
        size_t p = ((size_t)y * 4 + x) * 4;
        img[p] = (unsigned char)r; img[p + 1] = (unsigned char)g; img[p + 2] = (unsigned char)b; img[p + 3] = 255;
    };
    setPx(0, 0, 100, 150, 200);
    setPx(1, 0, 110, 150, 200);
    setPx(2, 0, 111, 150, 200);
    setPx(3, 0, 100, 140, 190);
    std::vector<unsigned char> mask(4, 0);
    Picture_SkyMask(img.data(), 4, 3, 0, 0, 4, 1, 100, 150, 200, 10, mask.data());
    EXPECT_EQ(mask, (std::vector<unsigned char>{1, 1, 0, 1}));
}

TEST(PictureMetrics, NonFinite) {
    auto img = FlatF(8, 8, 0.5f);
    // pixel (2,3): g = NaN
    size_t p23 = ((size_t)3 * 8 + 2) * 4;
    img[p23 + 1] = std::numeric_limits<float>::quiet_NaN();
    // pixel (5,5): r = +Inf
    size_t p55 = ((size_t)5 * 8 + 5) * 4;
    img[p55 + 0] = std::numeric_limits<float>::infinity();
    // pixel (0,0): a = -Inf
    img[0 * 4 + 3] = -std::numeric_limits<float>::infinity();
    EXPECT_EQ(Picture_NonFinite(img.data(), 8, 8), 3L);

    // all finite -> 0
    auto clean = FlatF(8, 8, 0.5f);
    EXPECT_EQ(Picture_NonFinite(clean.data(), 8, 8), 0L);

    // pixel with two NaN channels counts once
    auto twoNaN = FlatF(8, 8, 0.5f);
    twoNaN[0] = std::numeric_limits<float>::quiet_NaN();
    twoNaN[1] = std::numeric_limits<float>::quiet_NaN();
    EXPECT_EQ(Picture_NonFinite(twoNaN.data(), 8, 8), 1L);
}

TEST(PictureMetrics, OverBrightF) {
    auto img = FlatF(8, 8, 0.5f);
    EXPECT_EQ(Picture_OverBrightF(img.data(), 8, 8, 4.0f), 0L);

    // set 2 pixels to r=g=b=10
    size_t p1 = ((size_t)1 * 8 + 1) * 4;
    img[p1 + 0] = 10.0f;
    img[p1 + 1] = 10.0f;
    img[p1 + 2] = 10.0f;
    size_t p3 = ((size_t)3 * 8 + 3) * 4;
    img[p3 + 0] = 10.0f;
    img[p3 + 1] = 10.0f;
    img[p3 + 2] = 10.0f;
    EXPECT_EQ(Picture_OverBrightF(img.data(), 8, 8, 4.0f), 2L);

    // NaN pixel not counted
    size_t p5 = ((size_t)5 * 8 + 5) * 4;
    img[p5 + 0] = std::numeric_limits<float>::quiet_NaN();
    EXPECT_EQ(Picture_OverBrightF(img.data(), 8, 8, 4.0f), 2L);
}

TEST(PictureMetrics, OverBright8) {
    auto img = Flat(8, 8, 100);
    EXPECT_EQ(Picture_OverBright8(img.data(), 8, 8, 250), 0L);

    // 3 pixels set r=g=b=255
    for (int p : {0, 9, 20}) {
        img[p * 4 + 0] = 255;
        img[p * 4 + 1] = 255;
        img[p * 4 + 2] = 255;
    }
    EXPECT_EQ(Picture_OverBright8(img.data(), 8, 8, 250), 3L);

    // pixel (255,0,0) has luma 53, not counted at limit 250
    auto img2 = Flat(8, 8, 100);
    img2[0] = 255; img2[1] = 0; img2[2] = 0;
    EXPECT_EQ(Picture_OverBright8(img2.data(), 8, 8, 250), 0L);
}

TEST(PictureMetrics, Speckles) {
    // one pixel (4,4)=250 -> 1
    auto img = Flat(8, 8, 40);
    size_t idx = ((size_t)4 * 8 + 4) * 4;
    img[idx] = 250; img[idx+1] = 250; img[idx+2] = 250;
    EXPECT_EQ(Picture_Speckles(img.data(), 8, 8, 100), 1L);

    // 2x2 block of 250 -> 0 (each has a bright neighbour)
    auto img2 = Flat(8, 8, 40);
    for (int dy = 0; dy < 2; ++dy)
        for (int dx = 0; dx < 2; ++dx) {
            size_t i = ((size_t)(3+dy) * 8 + (3+dx)) * 4;
            img2[i] = 250; img2[i+1] = 250; img2[i+2] = 250;
        }
    EXPECT_EQ(Picture_Speckles(img2.data(), 8, 8, 100), 0L);

    // lone bright pixel on border (0,0) -> 0 (not interior)
    auto img3 = Flat(8, 8, 40);
    img3[0] = 250; img3[1] = 250; img3[2] = 250;
    EXPECT_EQ(Picture_Speckles(img3.data(), 8, 8, 100), 0L);

    // smooth horizontal gradient (value = x*10) -> 0
    std::vector<unsigned char> img4 = Flat(8, 8, 0);
    for (int y = 0; y < 8; ++y)
        for (int x = 0; x < 8; ++x) {
            size_t i = ((size_t)y * 8 + x) * 4;
            unsigned char v = (unsigned char)(x * 10);
            img4[i] = v; img4[i+1] = v; img4[i+2] = v; img4[i+3] = 255;
        }
    EXPECT_EQ(Picture_Speckles(img4.data(), 8, 8, 100), 0L);

    // pixel brighter by only 50 -> 0
    auto img5 = Flat(8, 8, 40);
    size_t i5 = ((size_t)4 * 8 + 4) * 4;
    img5[i5] = 90; img5[i5+1] = 90; img5[i5+2] = 90;
    EXPECT_EQ(Picture_Speckles(img5.data(), 8, 8, 100), 0L);
}

TEST(PictureMetrics, FlickerShare) {
    // three Flat 100 frames -> 0.0
    auto a = Flat(8, 8, 100);
    EXPECT_DOUBLE_EQ(Picture_FlickerShare(a.data(), a.data(), a.data(), 8, 8, 20), 0.0);

    // mid with 4 of 64 pixels set to 200 -> share 4/64
    std::vector<unsigned char> mid = Flat(8, 8, 100);
    for (int p : {0, 1, 2, 3}) {
        mid[p*4] = 200; mid[p*4+1] = 200; mid[p*4+2] = 200;
    }
    EXPECT_DOUBLE_EQ(Picture_FlickerShare(a.data(), mid.data(), a.data(), 8, 8, 20), 4.0 / 64.0);

    // pixel where prev=100, mid=100, next=200 (plain change) -> not counted
    {
        auto prev = Flat(8, 8, 100);
        auto m = Flat(8, 8, 100);
        auto next = Flat(8, 8, 100);
        size_t i = 0;
        next[i*4] = 200; next[i*4+1] = 200; next[i*4+2] = 200;
        EXPECT_DOUBLE_EQ(Picture_FlickerShare(prev.data(), m.data(), next.data(), 8, 8, 20), 0.0);
    }

    // prev=next=100 and mid=130 with threshold 20 -> counted
    {
        auto prev = Flat(8, 8, 100);
        auto m = Flat(8, 8, 100);
        auto next = Flat(8, 8, 100);
        size_t i = 0;
        m[i*4] = 130; m[i*4+1] = 130; m[i*4+2] = 130;
        EXPECT_DOUBLE_EQ(Picture_FlickerShare(prev.data(), m.data(), next.data(), 8, 8, 20), 1.0 / 64.0);
    }

    // mid=110 threshold 20 -> not counted (diff 10 <= 20)
    {
        auto prev = Flat(8, 8, 100);
        auto m = Flat(8, 8, 100);
        auto next = Flat(8, 8, 100);
        size_t i = 0;
        m[i*4] = 110; m[i*4+1] = 110; m[i*4+2] = 110;
        EXPECT_DOUBLE_EQ(Picture_FlickerShare(prev.data(), m.data(), next.data(), 8, 8, 20), 0.0);
    }

    // prev=100, next=150 (neighbours disagree) mid=200, threshold 20 -> not counted
    {
        auto prev = Flat(8, 8, 100);
        auto m = Flat(8, 8, 100);
        auto next = Flat(8, 8, 100);
        size_t i = 0;
        m[i*4] = 200; m[i*4+1] = 200; m[i*4+2] = 200;
        next[i*4] = 150; next[i*4+1] = 150; next[i*4+2] = 150;
        EXPECT_DOUBLE_EQ(Picture_FlickerShare(prev.data(), m.data(), next.data(), 8, 8, 20), 0.0);
    }

    // w*h=0 -> 0.0
    EXPECT_DOUBLE_EQ(Picture_FlickerShare(a.data(), a.data(), a.data(), 0, 8, 20), 0.0);

    // null pointer -> 0.0
    EXPECT_DOUBLE_EQ(Picture_FlickerShare(nullptr, a.data(), a.data(), 8, 8, 20), 0.0);
}
#endif
