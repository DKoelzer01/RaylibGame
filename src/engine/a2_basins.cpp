#ifdef RAYLIBGAME_UNIT_TESTS
// (#2516 step A2) The test-area tool of a2_basins.h: today's baked planet as the parent, passes 3 and 5a on a square of
// two neighbouring basins, the order test, the numbers and pictures of today's ground beside the new one. Nothing here
// runs in the game. The long run is skipped unless RAYLIBGAME_A2=1:
//   RAYLIBGAME_A2=1 game_tests --gtest_filter=A2Basins.TestArea
// RAYLIBGAME_A2_TIMING=1 as well: only the phase table of passes 3 and 5a (seconds, memory, bytes), no pictures.
// RAYLIBGAME_A2_OUT=<folder> (pictures), _CACHE=<bake file>, _LAT, _LON, _THREADS.
#include <gtest/gtest.h>
#include <raylib.h>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <numeric>
#include <string>
#include <thread>
#include "a2_basins.h"
#include "erosion.h"
#include "parallel_cells.h"
#include "raymath.h"
#include "strata.h"
#include "voxel.h"

namespace {

using namespace a2;

constexpr int kHalf = 10000, kApron = 2000, kL = 2 * (kHalf + kApron); // m

double Now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
long StatusKb(const char* key) {
    long v = 0; char line[256];
    if (FILE* f = fopen("/proc/self/status", "r")) { while (fgets(line, sizeof line, f)) if (!strncmp(line, key, strlen(key))) v = atol(line + strlen(key) + 1); fclose(f); }
    return v;
}

struct Frame {
    double R; Vector3 c, east, north;
    Frame(double lat, double lon, double radius) : R(radius) {
        const double la = lat * PI / 180.0, lo = lon * PI / 180.0;
        c = { (float)(cos(la) * cos(lo)), (float)sin(la), (float)(cos(la) * sin(lo)) };
        east = { (float)-sin(lo), 0.0f, (float)cos(lo) };
        north = { (float)(-sin(la) * cos(lo)), (float)cos(la), (float)(-sin(la) * sin(lo)) };
    }
    Vector3 dir(double x, double y) const { // x, y: m from the square's south-west corner
        const float u = (float)((x - kL / 2) / R), v = (float)((y - kL / 2) / R);
        return Vector3Normalize(Vector3Add(c, Vector3Add(Vector3Scale(east, u), Vector3Scale(north, v))));
    }
    bool local(Vector3 d, double& x, double& y) const {
        const double s = (double)d.x * c.x + (double)d.y * c.y + (double)d.z * c.z;
        x = R * ((double)d.x * east.x + (double)d.z * east.z) / s + kL / 2;
        y = R * ((double)d.x * north.x + (double)d.y * north.y + (double)d.z * north.z) / s + kL / 2;
        return s > 0 && x >= 0 && y >= 0 && x <= kL && y <= kL;
    }
};

// Today's bake's rock columns on a 100 m grid; the rock at a place and height, as whole numbers.
struct Rocks {
    int n = kL / 100 + 1; std::vector<StrataColumn> col; float scale = 1; unsigned seed = 0;
    Rock at(int x, int y, int32_t h) const {
        const int i = std::min(x / 100, n - 2), j = std::min(y / 100, n - 2), rx = x - i * 100, ry = y - j * 100;
        StrataColumn c = col[(size_t)(j + (ry >= 50)) * n + i + (rx >= 50)];
        auto lerp = [&](float StrataColumn::*m) { const float a = col[(size_t)j * n + i].*m, b = col[(size_t)j * n + i + 1].*m, d = col[(size_t)(j + 1) * n + i].*m, e = col[(size_t)(j + 1) * n + i + 1].*m;
            return ((a * (100 - rx) + b * rx) * (100 - ry) + (d * (100 - rx) + e * rx) * ry) / 10000.0f; };
        c.offset = lerp(&StrataColumn::offset); c.thick = lerp(&StrataColumn::thick);
        const RockType r = Strata_RockAt(c, h * 0.001f / scale, seed);
        return { std::max(48, (int)(Strata_Erodibility(r) * c.kMul * 256.0f)), 700 + (int)(Strata_Hardness(r) * 1000.0f) };
    }
};

// What enters the square: today's flow cells inside (away from the edge) fed by one from outside it.
struct Inflow { double x, y; double m2; };

struct Level { int s; int steps; };

Record Pass3All(const Grid& parent, const std::vector<Inflow>& in, const Rocks& rocks, uint64_t seed, std::vector<double>& seconds, std::vector<uint8_t>* outletOut) {
    Grid g = parent; std::vector<int32_t> sed(g.cells(), 0); Routing r; std::vector<uint8_t> outlet; std::vector<int64_t> inflow;
    for (const Level lv : { Level{ 100, 10 }, Level{ 50, 6 }, Level{ 25, 4 } }) {
        const double t0 = Now();
        if (lv.s != g.s) {
            Grid fine; fine.s = lv.s; fine.n = kL / lv.s + 1; fine.h.resize(fine.cells());
            std::vector<int32_t> fs(fine.cells());
            for (int j = 0; j < fine.n; ++j)
                for (int i = 0; i < fine.n; ++i) {
                    fine.h[(size_t)j * fine.n + i] = Sample(g, g.h, i * lv.s, j * lv.s);
                    fs[(size_t)j * fine.n + i] = std::max(0, Sample(g, sed, i * lv.s, j * lv.s));
                }
            g = std::move(fine); sed = std::move(fs);
        }
        outlet.assign(g.cells(), 0); inflow.assign(g.cells(), 0);
        for (int j = 0; j < g.n; ++j)
            for (int i = 0; i < g.n; ++i) { const size_t c = (size_t)j * g.n + i; outlet[c] = i == 0 || j == 0 || i == g.n - 1 || j == g.n - 1 || g.h[c] <= 0; }
        for (const Inflow& f : in) {
            const int i = std::clamp((int)(f.x / g.s + 0.5), 1, g.n - 2), j = std::clamp((int)(f.y / g.s + 0.5), 1, g.n - 2);
            inflow[(size_t)j * g.n + i] += (int64_t)(f.m2 / ((double)g.s * g.s));
        }
        Pass3Params p; p.steps = lv.steps;
        gPhaseNs[P3Up] += (int64_t)((Now() - t0) * 1e9);
        Pass3(g, sed, outlet, inflow, p, seed, [&](size_t c, int32_t h) { return rocks.at((int)(c % g.n) * g.s, (int)(c / g.n) * g.s, h); }, r);
        seconds.push_back(Now() - t0);
    }
    Record rc; rc.g = std::move(g); rc.sed = std::move(sed);
    if (outletOut) *outletOut = outlet;
    return rc;
}

// Tiles of `size` nodes over the box [lo, lo + side) of 10 m nodes, built in the order given by `shuffle`.
struct Fine { int lo = 0, side = 0; std::vector<int32_t> h, water; std::vector<uint64_t> tileHash; };
Fine Build(const Record& rc, const std::vector<Seg>& courses, const Rocks& rocks, const Pass5Params& p, uint64_t seed, int lo, int side, int size, int threads, int orderMode, const std::vector<int>* tileBasin = nullptr) {
    Fine f; f.lo = lo; f.side = side; f.h.resize((size_t)side * side); f.water.resize(f.h.size());
    std::vector<Tile> tiles;
    for (int j = 0; j < side; j += size) for (int i = 0; i < side; i += size) tiles.push_back({ lo + i, lo + j, std::min(size, side - i), std::min(size, side - j) });
    std::vector<int> order(tiles.size()); std::iota(order.begin(), order.end(), 0);
    if (orderMode == 1) std::reverse(order.begin(), order.end());
    if (orderMode == 2) std::sort(order.begin(), order.end(), [](int a, int b) { return Hash(a) < Hash(b); });
    if (tileBasin) std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return (orderMode == 0 ? 1 : -1) * ((*tileBasin)[a] - (*tileBasin)[b]) < 0; });
    f.tileHash.assign(tiles.size(), 0);
    std::atomic<size_t> next{ 0 };
    auto work = [&] {
        for (size_t k; (k = next.fetch_add(1)) < order.size();) {
            const Tile& t = tiles[order[k]];
            const TileOut o = Pass5(rc, courses, t, p, seed, [&](int x, int y, int32_t h) { return rocks.at(x, y, h); });
            for (int b = 0; b < t.d; ++b) {
                memcpy(&f.h[(size_t)(t.j0 - lo + b) * side + t.i0 - lo], &o.h[(size_t)b * t.w], (size_t)t.w * 4);
                memcpy(&f.water[(size_t)(t.j0 - lo + b) * side + t.i0 - lo], &o.water[(size_t)b * t.w], (size_t)t.w * 4);
            }
            f.tileHash[order[k]] = HashBytes(o.water.data(), o.water.size() * 4, HashBytes(o.h.data(), o.h.size() * 4));
        }
    };
    std::vector<std::thread> team;
    for (int t = 1; t < threads; ++t) team.emplace_back(work);
    work();
    for (auto& t : team) t.join();
    return f;
}
uint64_t HashOf(const Fine& f) { return HashBytes(f.water.data(), f.water.size() * 4, HashBytes(f.h.data(), f.h.size() * 4)); }

// Bytes of a height field as int16 of 0.1 m, and packed (each value against its left, lower and lower-left neighbours).
size_t Packed(const std::vector<int32_t>& h, int w, size_t& raw) {
    std::vector<unsigned char> bytes(h.size() * 2);
    for (size_t c = 0; c < h.size(); ++c) {
        auto q = [&](size_t k) { return (int)((h[k] + (h[k] >= 0 ? 50 : -50)) / 100); };
        const size_t i = c % w; const bool up = c >= (size_t)w;
        const int pred = i && up ? q(c - 1) + q(c - w) - q(c - w - 1) : i ? q(c - 1) : up ? q(c - w) : 0;
        const int16_t r = (int16_t)(q(c) - pred);
        memcpy(&bytes[c * 2], &r, 2);
    }
    raw = bytes.size();
    const std::string path = ::testing::TempDir() + "a2-pack.bin";
    FILE* f = fopen(path.c_str(), "wb"); if (!f) return 0;
    WritePieces(f, bytes); const long n = ftell(f); fclose(f); std::remove(path.c_str());
    return (size_t)n;
}

// ------------------------------------------------------------------------------------------------------------- pictures
struct View { int side; std::vector<float> h, water; std::vector<uint8_t> mark; }; // 10 m nodes, metres; water -1e9: none
float Bil(const View& v, const std::vector<float>& f, float x, float y) { // x, y in nodes
    const int i = std::clamp((int)x, 0, v.side - 2), j = std::clamp((int)y, 0, v.side - 2);
    const float u = std::clamp(x - i, 0.0f, 1.0f), w = std::clamp(y - j, 0.0f, 1.0f);
    const float* p = &f[(size_t)j * v.side + i];
    return (p[0] * (1 - u) + p[1] * u) * (1 - w) + (p[v.side] * (1 - u) + p[v.side + 1] * u) * w;
}
Color Shade(const View& v, float x, float y, bool wet) {
    const float gx = (Bil(v, v.h, x + 1, y) - Bil(v, v.h, x - 1, y)) / 20.0f, gy = (Bil(v, v.h, x, y + 1) - Bil(v, v.h, x, y - 1)) / 20.0f;
    const float len = sqrtf(gx * gx + gy * gy + 1.0f), light = std::clamp((0.55f * gx - 0.55f * gy + 0.63f) / len, 0.0f, 1.0f); // sun in the north-west
    const float h = Bil(v, v.h, x, y), slope = sqrtf(gx * gx + gy * gy);
    Vector3 base = h < 60 ? Vector3{ 112, 140, 84 } : h < 250 ? Vector3{ 140, 146, 96 } : h < 500 ? Vector3{ 158, 136, 104 } : Vector3{ 182, 176, 168 };
    if (slope > 0.6f) base = { 138, 122, 108 }; // bare rock
    if (wet) base = { 40, 96, 200 };
    const uint8_t m = v.mark[(size_t)std::clamp((int)(y + 0.5f), 0, v.side - 1) * v.side + std::clamp((int)(x + 0.5f), 0, v.side - 1)];
    if (m == 1) base = { 230, 40, 40 }; // the divide
    const float k = wet ? 0.9f : 0.35f + 0.85f * light;
    return { (unsigned char)std::min(255.0f, base.x * k), (unsigned char)std::min(255.0f, base.y * k), (unsigned char)std::min(255.0f, base.z * k), 255 };
}
// Left today, right new, one frame: top-down over `span` nodes from (x0, y0), px pixels square each.
void TopPair(const View& a, const View& b, int x0, int y0, int span, int px, const std::string& path) {
    Image img = GenImageColor(px * 2 + 8, px, BLACK);
    Color* out = (Color*)img.data;
    int k = 0;
    for (const View* v : { &a, &b }) {
        const int ox = k++ * (px + 8);
        for (int y = 0; y < px; ++y)
            for (int x = 0; x < px; ++x) {
                const float fx = x0 + (float)x * span / px, fy = y0 + (float)(px - 1 - y) * span / px; // north up
                bool wet = false; // any node of the pixel's footprint, so narrow rivers show
                const int step = std::max(1, span / px);
                for (int dy = 0; dy < step && !wet; ++dy) for (int dx = 0; dx < step && !wet; ++dx) {
                    const size_t c = (size_t)std::clamp((int)fy + dy, 0, v->side - 1) * v->side + std::clamp((int)fx + dx, 0, v->side - 1);
                    wet = v->water[c] > -1e8f && v->water[c] > v->h[c];
                }
                out[(size_t)y * img.width + ox + x] = Shade(*v, fx, fy, wet);
            }
    }
    ExportImage(img, path.c_str()); UnloadImage(img);
}
// An oblique perspective view, the same camera on both; positions in metres of the box (x east, y north, z up).
void ObliquePair(const View& a, const View& b, Vector3 eye, Vector3 at, const std::string& path) {
    const int W = 960, H = 600;
    Image img = GenImageColor(W * 2 + 8, H, BLACK);
    Color* out = (Color*)img.data;
    const Vector3 f = Vector3Normalize(Vector3Subtract(at, eye)), r = Vector3Normalize(Vector3CrossProduct(f, { 0, 0, 1 })), u = Vector3CrossProduct(r, f);
    int k = 0;
    for (const View* v : { &a, &b }) {
        const int ox = k++ * (W + 8);
        std::atomic<int> hits{ 0 };
        ParallelCells((size_t)H, (int)std::thread::hardware_concurrency(), [&](size_t py) {
            for (int px = 0; px < W; ++px) {
                const Vector3 d = Vector3Normalize(Vector3Add(f, Vector3Add(Vector3Scale(r, (px - W / 2) / (float)W * 1.15f), Vector3Scale(u, (H / 2 - (int)py) / (float)W * 1.15f))));
                Color c = { 168, 196, 226, 255 };
                float t = 5.0f, last = 0.0f;
                for (; t < 9000.0f; last = t, t += std::max(2.0f, t * 0.004f)) {
                    const Vector3 p = Vector3Add(eye, Vector3Scale(d, t));
                    const float x = p.x / 10.0f, y = p.y / 10.0f;
                    if (x < 0 || y < 0 || x > v->side - 2 || y > v->side - 2) continue;
                    const float g = Bil(*v, v->h, x, y), wl = v->water[(size_t)(int)(y + 0.5f) * v->side + (int)(x + 0.5f)];
                    const bool wet = wl > g;
                    if (p.z > (wet ? wl : g)) continue;
                    for (int it = 0; it < 8; ++it) { const float m = (last + t) / 2; const Vector3 q = Vector3Add(eye, Vector3Scale(d, m)); if (q.z > std::max(Bil(*v, v->h, q.x / 10, q.y / 10), wet ? wl : -1e9f)) last = m; else t = m; }
                    const Vector3 q = Vector3Add(eye, Vector3Scale(d, t));
                    c = Shade(*v, q.x / 10, q.y / 10, wet);
                    const float haze = std::clamp(t / 12000.0f, 0.0f, 0.6f);
                    c.r = (unsigned char)(c.r + (168 - c.r) * haze); c.g = (unsigned char)(c.g + (196 - c.g) * haze); c.b = (unsigned char)(c.b + (226 - c.b) * haze);
                    ++hits;
                    break;
                }
                out[py * img.width + ox + px] = c;
            }
        });
        printf("    %s: %.0f%% of pixels on ground, ground under the camera %.0f m, camera %.0f m\n", k == 1 ? "today" : "new", 100.0 * hits / (W * H), Bil(*v, v->h, eye.x / 10, eye.y / 10), eye.z);
    }
    ExportImage(img, path.c_str()); UnloadImage(img);
}

// The tile order, tile size and thread count change no byte; a tiled build equals one build of the whole box.
TEST(A2Basins, TilesDoNotDependOnOrder) {
    Record rc; rc.g.s = 25; rc.g.n = 81; rc.g.h.resize(rc.g.cells());
    for (int j = 0; j < 81; ++j) for (int i = 0; i < 81; ++i) rc.g.h[(size_t)j * 81 + i] = 5000 + j * 900 + std::abs(i - 40) * 1500 + Noise(i * 25, j * 25, 200, 3) * 6;
    std::vector<uint8_t> outlet(rc.g.cells(), 0); for (int i = 0; i < 81; ++i) outlet[i] = 1;
    Routing r; Route(rc.g, outlet, std::vector<int64_t>(rc.g.cells(), 0), 9, r);
    rc.sed.assign(rc.g.cells(), 0);
    WaterParams w; w.riverArea = 100000;
    Freeze(rc, r, outlet, w);
    for (int c = 0; c < (int)rc.g.cells(); ++c) // no flowing water is flat or runs uphill
        if (const int d = rc.recv[c]; d >= 0 && rc.width[c] && !rc.lake[c] && rc.water[d] != kDry && !rc.lake[d]) EXPECT_GT(rc.water[c], rc.water[d]);
    const std::vector<Seg> courses = Courses(rc, 9);
    Pass5Params p; p.iterations = 8;
    auto rock = [](int x, int, int32_t h) { return Rock{ (h / 20000) % 2 ? 80 : 300, x > 1000 ? 1500 : 700 }; };
    auto build = [&](int size, bool reverse) {
        std::vector<int32_t> out((size_t)128 * 128);
        std::vector<Tile> tiles; for (int j = 0; j < 128; j += size) for (int i = 0; i < 128; i += size) tiles.push_back({ 40 + i, 40 + j, std::min(size, 128 - i), std::min(size, 128 - j) });
        if (reverse) std::reverse(tiles.begin(), tiles.end());
        for (const Tile& t : tiles) { const TileOut o = Pass5(rc, courses, t, p, 9, rock); for (int b = 0; b < t.d; ++b) memcpy(&out[(size_t)(t.j0 - 40 + b) * 128 + t.i0 - 40], &o.h[(size_t)b * t.w], (size_t)t.w * 4); }
        return out;
    };
    const std::vector<int32_t> whole = build(128, false);
    EXPECT_EQ(whole, build(32, false));
    EXPECT_EQ(whole, build(48, true));
}

TEST(A2Basins, TestArea) {
    const char* on = getenv("RAYLIBGAME_A2");
    if (!on || on[0] != '1') GTEST_SKIP() << "set RAYLIBGAME_A2=1";
    auto env = [](const char* n, const char* d) { const char* v = getenv(n); return std::string(v && v[0] ? v : d); };
    const std::string outDir = env("RAYLIBGAME_A2_OUT", ".");
    const double lat = atof(env("RAYLIBGAME_A2_LAT", "-35.1").c_str()), lon = atof(env("RAYLIBGAME_A2_LON", "164.5").c_str());
    const int threads = atoi(env("RAYLIBGAME_A2_THREADS", "12").c_str());
    const uint64_t seed = 42;
    SetTraceLogLevel(LOG_WARNING);
    PlanetField field(42u, 60000.0f, false);
    double t0 = Now();
    field.bakeErosion(env("RAYLIBGAME_A2_CACHE", ""));
    const PlanetErosion* e = field.testErosion();
    ASSERT_NE(e, nullptr);
    ASSERT_NE(field.rivers(), nullptr);
    printf("a2: today's bake %016llx ready in %.0f s\n", (unsigned long long)e->hash(), Now() - t0);
    const Frame fr(lat, lon, field.radius);

    // Today's basins in the square and which of them share a divide.
    t0 = Now();
    std::map<int, int> endOf; // flow cell -> where it leaves the drainage
    std::vector<int> inside;
    std::vector<Inflow> inflows;
    double maxDonor = 0;
    for (int g = 0; g < e->flowCells(); ++g) {
        double x, y;
        if (!fr.local(e->flowDir(g), x, y)) continue;
        inside.push_back(g);
        int nb[8]; e->flowNeighbours(g, nb);
        for (int k = 0; k < 8; ++k) {
            double a, b;
            if (nb[k] < 0 || e->flowReceiver(nb[k]) != g || fr.local(e->flowDir(nb[k]), a, b)) continue;
            const double m2 = e->flowArea(nb[k]);
            if (m2 >= 1e6) { inflows.push_back({ x, y, m2 }); maxDonor = std::max(maxDonor, m2); }
        }
    }
    printf("a2: inflows from outside: %zu of 1 km2 or more, the largest %.0f km2\n", inflows.size(), maxDonor * 1e-6);
    std::vector<int> path;
    for (int g : inside) {
        path.clear(); int c = g;
        while (!endOf.count(c)) { path.push_back(c); const int r = e->flowReceiver(c); if (r < 0 || r == c || path.size() > 200000) { endOf[c] = c; break; } c = r; }
        const int end = endOf[c];
        for (int q : path) endOf[q] = end;
    }
    auto inSquare = [&](int g) { double x, y; return fr.local(e->flowDir(g), x, y) && x >= kApron && y >= kApron && x <= kL - kApron && y <= kL - kApron; };
    std::map<int, int> size; std::map<std::pair<int, int>, int> share;
    int landCells = 0;
    for (int g : inside) {
        if (!inSquare(g) || e->flowHeight(g) <= 0) continue;
        ++landCells; const int a = endOf[g]; ++size[a];
        int nb[8]; e->flowNeighbours(g, nb);
        for (int k = 0; k < 8; k += 2) { const int o = nb[k]; if (o >= 0 && inSquare(o) && e->flowHeight(o) > 0 && endOf[o] != a) ++share[{ std::min(a, endOf[o]), std::max(a, endOf[o]) }]; }
    }
    std::vector<std::pair<int, int>> top; for (auto& [end, n] : size) top.push_back({ n, end });
    std::sort(top.rbegin(), top.rend());
    for (size_t i = 0; i < top.size() && i < 5; ++i) {
        const Vector3 d = e->flowDir(top[i].second);
        printf("a2: basin %zu ends %.2f %.2f: %.0f%% of the square's land\n", i, asin(d.y) * RAD2DEG, atan2(d.z, d.x) * RAD2DEG, 100.0 * top[i].first / landCells);
    }
    int bestA = -1, bestB = -1, bestScore = 0;
    for (size_t i = 0; i < top.size() && i < 5; ++i)
        for (size_t j = i + 1; j < top.size() && j < 5; ++j) {
            const int s = share[{ std::min(top[i].second, top[j].second), std::max(top[i].second, top[j].second) }];
            if (s) printf("a2: basins %zu and %zu share %d cell edges of divide (about %.1f km)\n", i, j, s, s * 0.05);
            const int score = s > 40 ? std::min(top[i].first, top[j].first) * s : 0; // both large, and a long divide
            if (score > bestScore) { bestScore = score; bestA = top[i].second; bestB = top[j].second; }
        }
    ASSERT_GE(bestA, 0) << "no two large basins share a divide: move the square";
    printf("a2: the two basins: %.0f%% and %.0f%% of the land, sharing %.1f km of divide; flow cells done in %.1f s\n", 100.0 * size[bestA] / landCells, 100.0 * size[bestB] / landCells,
           share[{ std::min(bestA, bestB), std::max(bestA, bestB) }] * 0.05, Now() - t0);

    // The parent: today's baked ground (pass 2a stands for itself: today's coarse stream power) and rock, on 100 m.
    const long rss0 = StatusKb("VmRSS:");
    if (FILE* f = fopen("/proc/self/clear_refs", "w")) { fputs("5", f); fclose(f); }
    t0 = Now();
    Grid parent; parent.s = 100; parent.n = kL / 100 + 1; parent.h.resize(parent.cells());
    Rocks rocks; rocks.col.resize(parent.cells()); rocks.scale = e->heightScale; rocks.seed = field.terrainSeed();
    ParallelCells(parent.cells(), threads, [&](size_t c) {
        const Vector3 d = fr.dir((double)(c % parent.n) * 100, (double)(c / parent.n) * 100);
        parent.h[c] = (int32_t)lround(e->heightAt(d, 10.0f) * 1000.0);
        rocks.col[c] = field.bakeStrataColumn(d, field.testBakeInputHeight(d, 100.0f));
    });
    const double tParent = Now() - t0;

    const bool timing = env("RAYLIBGAME_A2_TIMING", "0") == "1"; // passes 3 and 5a only, phase table, then stop
    for (auto& ns : gPhaseNs) ns = 0;
    std::vector<double> sec; std::vector<uint8_t> outlet;
    Record rc = Pass3All(parent, inflows, rocks, seed, sec, &outlet);
    t0 = Now();
    Routing r; { std::vector<int64_t> in(rc.g.cells(), 0); for (const Inflow& f : inflows) { const int i = std::clamp((int)(f.x / 25 + 0.5), 1, rc.g.n - 2), j = std::clamp((int)(f.y / 25 + 0.5), 1, rc.g.n - 2); in[(size_t)j * rc.g.n + i] += (int64_t)(f.m2 / 625); } Route(rc.g, outlet, in, Hash(seed, 25, 4), r); }
    const auto lakes = Freeze(rc, r, outlet, WaterParams{});
    const double tFreeze = Now() - t0;
    auto recordHash = [](const Record& x) { uint64_t h = HashBytes(x.g.h.data(), x.g.h.size() * 4); h = HashBytes(x.water.data(), x.water.size() * 4, h); h = HashBytes(x.bed.data(), x.bed.size() * 4, h); h = HashBytes(x.recv.data(), x.recv.size() * 4, h); return HashBytes(x.sed.data(), x.sed.size() * 4, h); };
    printf("a2: parent %.1f s; pass 3: 100 m %.2f s, 50 m %.2f s, 25 m %.2f s, freeze %.2f s; record hash %016llx\n", tParent, sec[0], sec[1], sec[2], tFreeze, (unsigned long long)recordHash(rc));
    if (timing) {
        auto table = [](int from, int to, const char* what) {
            double sum = 0; for (int p = from; p < to; ++p) sum += gPhaseNs[p] * 1e-9;
            printf("a2t: %s, %.2f thread-seconds:\n", what, sum);
            for (int p = from; p < to; ++p) printf("a2t:   %-32s %8.2f s %5.1f%%\n", kPhaseName[p], gPhaseNs[p] * 1e-9, 100.0 * gPhaseNs[p] * 1e-9 / std::max(1e-9, sum));
        };
        const double p3 = sec[0] + sec[1] + sec[2];
        printf("a2t: machine threads %u; box %.0f km2, square %.0f km2; record hash %016llx\n", std::thread::hardware_concurrency(), kL * 1e-3 * kL * 1e-3, 4e-6 * kHalf * kHalf, (unsigned long long)recordHash(rc));
        printf("a2t: parent (%d threads) %.2f s; pass 3 wall on 1 thread %.2f s (100 m %.2f, 50 m %.2f, 25 m %.2f); freeze with its route %.2f s\n", threads, tParent, p3, sec[0], sec[1], sec[2], tFreeze);
        table(P3Up, P5Setup, "pass 3 and freeze (1 thread)");
        const size_t nodes = rc.g.cells();
        printf("a2t: 25 m nodes %zu; record %.1f MB; peak memory after pass 3 %.0f MB (before the tool %.0f MB)\n", nodes,
               nodes * (4 * 5 + 8 + 1) / 1048576.0, StatusKb("VmHWM:") / 1024.0, rss0 / 1024.0);
        const std::vector<Seg> courses = Courses(rc, seed);
        const Pass5Params p;
        const int lo = kApron / 10, side = 2 * kHalf / 10 + 1;
        const int hw = std::max(1, (int)std::thread::hardware_concurrency());
        const double km2 = (side - 1) * 10.0 * (side - 1) * 10.0 * 1e-6;
        uint64_t first = 0;
        for (const auto& [n, tile] : { std::pair{ 1, 256 }, std::pair{ hw, 256 }, std::pair{ hw, 512 }, std::pair{ std::max(1, hw / 2), 256 } }) {
            for (auto& ns : gPhaseNs) ns = 0;
            if (FILE* f = fopen("/proc/self/clear_refs", "w")) { fputs("5", f); fclose(f); }
            const double a = Now(); const Fine f = Build(rc, courses, rocks, p, seed, lo, side, tile, n, 0); const double w = Now() - a;
            if (!first) first = HashOf(f);
            EXPECT_EQ(HashOf(f), first);
            printf("a2t: pass 5a %.0f km2, %d threads, tile %d: %.2f s wall (%.1f ms per km2), hash %016llx, peak %.0f MB\n", km2, n, tile, w, w / km2 * 1000, (unsigned long long)HashOf(f), StatusKb("VmHWM:") / 1024.0);
            table(P5Setup, kPhases, "pass 5a");
            if (n == 1) { size_t raw; const size_t packed = Packed(f.h, side, raw); printf("a2t: 10 m ground bytes per km2: raw %.0f, packed %.0f\n", raw / km2, packed / km2); }
            fflush(stdout);
        }
        size_t raw, rawSed;
        const size_t p25 = Packed(rc.g.h, rc.g.n, raw), pSed = Packed(rc.sed, rc.g.n, rawSed);
        printf("a2t: record bytes per km2 of box: 25 m ground packed %.0f, sediment packed %.0f\n", p25 / (kL * 1e-3 * kL * 1e-3), pSed / (kL * 1e-3 * kL * 1e-3));
        return;
    }
    { // the same again
        std::vector<double> s2; Record again = Pass3All(parent, inflows, rocks, seed, s2, nullptr);
        ASSERT_EQ(HashBytes(again.g.h.data(), again.g.h.size() * 4), HashBytes(rc.g.h.data(), rc.g.h.size() * 4)) << "pass 3 is not repeatable";
    }

    // The network: nothing flat, nothing uphill.
    const Grid& g = rc.g;
    int links = 0, flat = 0, under = 0, uphill = 0, falls = 0; double km = 0, moved = 0;
    for (int c = 0; c < (int)g.cells(); ++c) {
        const int d = rc.recv[c];
        if (d < 0 || !rc.width[c] || rc.lake[c] || rc.water[d] == kDry || rc.lake[d]) continue;
        const int x = (c % g.n) * g.s, y = (c / g.n) * g.s;
        if (x < kApron || y < kApron || x > kL - kApron || y > kL - kApron) continue;
        ++links; km += g.s * Dist1000(g.n, c, d) * 1e-6;
        const int ppm = LinkSlopePpm(rc, c, d);
        flat += ppm == 0; under += ppm > 0 && ppm < 990; uphill += ppm < 0; falls += ppm > 150000;
    }
    for (size_t c = 0; c < g.cells(); ++c) moved += std::abs(g.h[c] - Sample(parent, parent.h, (int)(c % g.n) * 25, (int)(c / g.n) * 25));
    int closed = 0; for (auto& l : lakes) closed += l.second;
    printf("a2: rivers in the square: %.0f km in %d links; dead flat %.2f%%, under 0.1%% fall %.2f%%, uphill %d, steeper than 15%% %d; %zu lakes (%d closed)\n",
           km, links, 100.0 * flat / std::max(1, links), 100.0 * under / std::max(1, links), uphill, falls, lakes.size(), closed);
    printf("a2: pass 3 moved the ground %.1f m on average from the parent\n", moved * 0.001 / g.cells());
    EXPECT_EQ(uphill, 0);

    // Pass 5a over the square, and the order test.
    const std::vector<Seg> courses = Courses(rc, seed);
    Pass5Params p;
    const int lo = kApron / 10, side = 2 * kHalf / 10 + 1;
    t0 = Now(); const Fine one = Build(rc, courses, rocks, p, seed, lo, side, 256, 1, 0); const double t1 = Now() - t0;
    t0 = Now(); const Fine rev = Build(rc, courses, rocks, p, seed, lo, side, 256, threads, 1); const double tn = Now() - t0;
    const Fine mix = Build(rc, courses, rocks, p, seed, lo, side, 384, 5, 2);
    const Fine all = Build(rc, courses, rocks, p, seed, lo, side, side, 1, 0);
    std::vector<int> tileBasin; // by the basin at each tile's middle
    for (int j = 0; j < side; j += 256) for (int i = 0; i < side; i += 256) {
        const int end = endOf.count(e->flowCellOf(fr.dir((lo + i + 128) * 10.0, (lo + j + 128) * 10.0))) ? endOf[e->flowCellOf(fr.dir((lo + i + 128) * 10.0, (lo + j + 128) * 10.0))] : -1;
        tileBasin.push_back(end == bestA ? 0 : end == bestB ? 1 : 2);
    }
    const Fine ab = Build(rc, courses, rocks, p, seed, lo, side, 256, 3, 0, &tileBasin);
    const Fine ba = Build(rc, courses, rocks, p, seed, lo, side, 256, 3, 1, &tileBasin);
    printf("a2: order test: 256 tiles forward/1 thread %016llx, reverse/%d %016llx, 384 shuffled/5 %016llx, one build %016llx, basin A first %016llx, basin B first %016llx\n",
           (unsigned long long)HashOf(one), threads, (unsigned long long)HashOf(rev), (unsigned long long)HashOf(mix), (unsigned long long)HashOf(all), (unsigned long long)HashOf(ab), (unsigned long long)HashOf(ba));
    for (const Fine* x : { &rev, &mix, &all, &ab, &ba }) EXPECT_EQ(HashOf(one), HashOf(*x));
    EXPECT_EQ(one.tileHash, rev.tileHash);
    printf("a2: tile hashes (%zu tiles):", one.tileHash.size());
    for (size_t i = 0; i < one.tileHash.size(); ++i) printf("%s%016llx", i % 8 ? " " : "\n  ", (unsigned long long)one.tileHash[i]);
    const double km2 = (side - 1) * 10.0 * (side - 1) * 10.0 * 1e-6;
    printf("\na2: pass 5a: %.0f km2, 1 thread %.1f s (%.1f ms per km2), %d threads %.1f s\n", km2, t1, t1 / km2 * 1000, threads, tn);
    { // does 5a do more than roughness? The same without its erosion and slope failure.
        Pass5Params p0 = p; p0.iterations = 0;
        const Fine rough = Build(rc, courses, rocks, p0, seed, lo, side, 256, threads, 0);
        double d = 0; size_t over = 0;
        for (size_t c = 0; c < one.h.size(); ++c) { const int a = std::abs(one.h[c] - rough.h[c]); d += a; over += a > 1000; }
        printf("a2: pass 5a's erosion and slope failure: %.2f m on average, over 1 m on %.1f%% of the nodes\n", d * 0.001 / one.h.size(), 100.0 * over / one.h.size());
    }
    { // the channel at 10 m: flat or uphill pieces of the course, and river water standing beside lower dry ground
        size_t flat10 = 0, up10 = 0, perched = 0, nodes = 0;
        for (const Seg& s : courses) { flat10 += s.wa == s.wb; up10 += s.wa < s.wb; }
        for (size_t c = 0; c < g.cells(); ++c) if (rc.width[c] && !rc.lake[c]) { ++nodes; perched += rc.water[c] > g.h[c]; }
        printf("a2: record river nodes with water above their own ground: %.1f%% of %zu\n", 100.0 * perched / std::max<size_t>(1, nodes), nodes);
        Pass5Params ps = p; ps.bend = 0;
        const std::vector<Seg> straight = Courses(rc, seed, 0);
        const Fine plain = Build(rc, straight, rocks, ps, seed, lo, side, 256, threads, 0);
        for (const Fine* f : { &one, &plain }) {
        size_t wet = 0, open = 0;
        for (int j = 1; j < side - 1; ++j) for (int i = 1; i < side - 1; ++i) {
            const size_t c = (size_t)j * side + i;
            const int x = (lo + i) * 10, y = (lo + j) * 10;
            const size_t pc = (size_t)((y + 12) / 25) * g.n + (x + 12) / 25;
            if (f->water[c] == kDry || f->h[c] <= 0 || rc.lake[pc]) continue;
            ++wet;
            for (size_t o : { c - 1, c + 1, c - side, c + side }) if (f->water[o] == kDry && f->h[o] < f->water[c] - 500) { ++open; break; }
        }
        printf("a2: 10 m channel (%s): %zu course pieces, dead flat %.2f%%, uphill %.2f%%; %zu river water nodes, %.1f%% beside dry ground over 0.5 m below the water\n",
               f == &one ? "bent" : "straight", courses.size(), 100.0 * flat10 / std::max<size_t>(1, courses.size()), 100.0 * up10 / std::max<size_t>(1, courses.size()), wet, 100.0 * open / std::max<size_t>(1, wet));
        }
    }
    double fineMoved = 0;
    for (int j = 0; j < side; ++j) for (int i = 0; i < side; ++i) fineMoved += std::abs(one.h[(size_t)j * side + i] - Sample(g, g.h, (lo + i) * 10, (lo + j) * 10));
    printf("a2: pass 5a differs from the smooth parent by %.2f m on average\n", fineMoved * 0.001 / one.h.size());
    size_t raw10, raw25, rawSed;
    const size_t p10 = Packed(one.h, side, raw10), p25 = Packed(g.h, g.n, raw25), pSed = Packed(rc.sed, g.n, rawSed);
    int river = 0, lakeCells = 0; for (size_t c = 0; c < g.cells(); ++c) { river += rc.width[c] > 0; lakeCells += rc.lake[c]; }
    const double region = kL * 1e-3 * kL * 1e-3;
    printf("a2: bytes per km2: 10 m ground raw %.0f, packed %.0f; record (25 m ground, sediment, receivers, %d river and %d lake nodes) raw %.0f, packed about %.0f\n",
           raw10 / km2, p10 / km2, river, lakeCells, (raw25 + rawSed + g.cells() + (river + lakeCells) * 12.0) / region, (p25 + pSed + g.cells() / 3.0 + (river + lakeCells) * 6.0) / region);
    printf("a2: memory: %.0f MB before the tool (today's planet), peak %.0f MB during it\n", rss0 / 1024.0, StatusKb("VmHWM:") / 1024.0);

    // ---- pictures: today's ground and water on the same nodes.
    View now, today; now.side = today.side = side;
    for (View* v : { &now, &today }) { v->h.resize((size_t)side * side); v->water.assign(v->h.size(), -1e9f); v->mark.assign(v->h.size(), 0); }
    t0 = Now();
    ParallelCells(now.h.size(), threads, [&](size_t c) {
        const Vector3 d = fr.dir((lo + (int)(c % side)) * 10.0, (lo + (int)(c / side)) * 10.0);
        today.h[c] = field.elevation(d, 10.0f);
        const float w = field.waterElevation(d, 10.0f);
        if (w != PlanetField::kNoWater) today.water[c] = w;
        if (today.h[c] < 0 && today.water[c] < 0) today.water[c] = 0;
        now.h[c] = one.h[c] * 0.001f;
        now.water[c] = one.water[c] != kDry ? one.water[c] * 0.001f : now.h[c] < 0 ? 0.0f : -1e9f;
    });
    printf("a2: today's ground sampled in %.1f s\n", Now() - t0);
    // Divides: today's between the two basins; the new one between the pass 3 catchments that hold those basins' ends.
    std::vector<int> root(g.cells(), -1);
    for (int c : r.order) root[c] = r.recv[c] < 0 ? c : root[r.recv[c]];
    std::vector<uint8_t> was(now.h.size(), 0); std::vector<int> nowRoot(now.h.size());
    std::map<int, std::pair<int, int>> vote;
    for (size_t c = 0; c < now.h.size(); ++c) {
        const int x = (lo + (int)(c % side)) * 10, y = (lo + (int)(c / side)) * 10;
        const auto it = endOf.find(e->flowCellOf(fr.dir(x, y)));
        was[c] = it == endOf.end() ? 0 : it->second == bestA ? 1 : it->second == bestB ? 2 : 0;
        nowRoot[c] = root[(size_t)((y + 12) / 25) * g.n + (x + 12) / 25];
        if (was[c] == 1) ++vote[nowRoot[c]].first; else if (was[c] == 2) ++vote[nowRoot[c]].second;
    }
    std::vector<uint8_t> is(now.h.size(), 0);
    for (size_t c = 0; c < now.h.size(); ++c) { auto it = vote.find(nowRoot[c]); if (it != vote.end()) is[c] = it->second.first >= it->second.second ? 1 : 2; }
    int same = 0, both = 0;
    for (size_t c = 0; c < now.h.size(); ++c) {
        if (was[c] && is[c]) { ++both; same += was[c] == is[c]; }
        for (auto [v, ids] : { std::pair{ &today, &was }, std::pair{ &now, &is } }) {
            const size_t i = c % side;
            const uint8_t a = (*ids)[c];
            if (!a || i + 2 >= (size_t)side || c + 2 * side >= now.h.size()) continue;
            for (size_t o : { c + 2, c + 2 * side }) if ((*ids)[o] && (*ids)[o] != a) v->mark[c] = 1;
        }
    }
    printf("a2: %.1f%% of the two basins' ground still drains to the same basin\n", 100.0 * same / std::max(1, both));
    TopPair(today, now, 0, 0, side - 1, 1000, outDir + "/a2-map.png");

    // Places to look at: the steepest fall, the deepest valley and the sharpest bend of a fair-sized river.
    std::vector<int> donor(g.cells(), -1);
    for (int c = 0; c < (int)g.cells(); ++c) if (const int d = rc.recv[c]; d >= 0 && (donor[d] < 0 || rc.area[c] > rc.area[donor[d]])) donor[d] = c;
    int fall = -1, gorge = -1, bend = -1; double fallBest = 0, gorgeBest = 0, bendBest = 0;
    for (int c = 0; c < (int)g.cells(); ++c) {
        const int i = c % g.n, j = c / g.n, d = rc.recv[c];
        const int m = (kApron + 1500) / g.s;
        if (d < 0 || !rc.width[c] || rc.lake[c] || i < m || j < m || i >= g.n - m || j >= g.n - m || rc.area[c] * 625 < 3000000) continue;
        const double drop = std::min(rc.water[c] - rc.water[d], 40000) * sqrt((double)rc.area[c]);
        if (rc.water[d] != kDry && drop > fallBest) { fallBest = drop; fall = c; }
        double wall = 0; // the lower of the two sides' highest ground within 150 m, across the course
        const int dx = d % g.n - i, dy = d / g.n - j;
        double sideHigh[2] = { 0, 0 };
        for (int k = 1; k <= 6; ++k) for (int s = 0; s < 2; ++s) { const int q = (j + (s ? -dx : dx) * k) * g.n + i + (s ? dy : -dy) * k; sideHigh[s] = std::max(sideHigh[s], (g.h[q] - rc.bed[c]) * 0.001 / (k * 25.0)); }
        wall = std::min(sideHigh[0], sideHigh[1]) * std::min<double>(20.0, sqrt(rc.area[c] * 625e-6));
        if (wall > gorgeBest) { gorgeBest = wall; gorge = c; }
        int u = c, v = c; for (int k = 0; k < 8; ++k) { if (donor[u] >= 0) u = donor[u]; if (rc.recv[v] >= 0) v = rc.recv[v]; }
        const double ax = i - u % g.n, ay = j - u / g.n, bx = v % g.n - i, by = v / g.n - j;
        const double turn = (1.0 - (ax * bx + ay * by) / std::max(1e-9, sqrt((ax * ax + ay * ay) * (bx * bx + by * by)))) * std::min<double>(10.0, sqrt(rc.area[c] * 625e-6));
        if (turn > bendBest) { bendBest = turn; bend = c; }
    }
    auto look = [&](const char* name, int c) {
        if (c < 0) { printf("a2: no %s found\n", name); return; }
        int u = c, v = c; for (int k = 0; k < 10; ++k) { if (donor[u] >= 0) u = donor[u]; if (rc.recv[v] >= 0) v = rc.recv[v]; }
        const float x = (float)((c % g.n) * g.s - kApron), y = (float)((c / g.n) * g.s - kApron);
        Vector3 dn = Vector3Normalize({ (float)(v % g.n - u % g.n), (float)(v / g.n - u / g.n), 0 });
        const float z = rc.water[c] * 0.001f;
        const int nx = (int)(x / 10), ny = (int)(y / 10);
        printf("a2: %s at box %.0f, %.0f m: water %.1f m, width %.1f m, drainage %.1f km2, fall here %.1f%%\n", name, x, y, z, rc.width[c] * 0.001, rc.area[c] * 625e-6,
               rc.recv[c] >= 0 && rc.water[rc.recv[c]] != kDry ? LinkSlopePpm(rc, c, rc.recv[c]) * 1e-4 : 0.0);
        // From downstream and above, looking up the valley (a fall or a bend also from the side).
        const float back = 550.0f;
        Vector3 eye{ x + dn.x * back, y + dn.y * back, 0 };
        const float ground = std::max(Bil(now, now.h, eye.x / 10, eye.y / 10), Bil(today, today.h, eye.x / 10, eye.y / 10));
        eye.z = std::max(z + 260.0f, ground + 90.0f);
        ObliquePair(today, now, eye, { x, y, z }, outDir + "/a2-" + name + ".png");
        const int span = 150;
        TopPair(today, now, std::clamp(nx - span / 2, 0, side - span - 1), std::clamp(ny - span / 2, 0, side - span - 1), span, 750, outDir + "/a2-" + name + "-map.png");
    };
    look("fall", fall); look("gorge", gorge); look("bend", bend);
    int lake = -1; // the lake node of the largest drainage, away from the edge
    for (int c = 0; c < (int)g.cells(); ++c) {
        const int i = c % g.n, j = c / g.n, m = (kApron + 1500) / g.s;
        if (rc.lake[c] && i >= m && j >= m && i < g.n - m && j < g.n - m && (lake < 0 || rc.area[c] > rc.area[lake])) lake = c;
    }
    if (lake >= 0) {
        const int span = 200, nx = (lake % g.n * g.s - kApron) / 10, ny = (lake / g.n * g.s - kApron) / 10;
        TopPair(today, now, std::clamp(nx - span / 2, 0, side - span - 1), std::clamp(ny - span / 2, 0, side - span - 1), span, 750, outDir + "/a2-lake-map.png");
    }
}

} // namespace
#endif
