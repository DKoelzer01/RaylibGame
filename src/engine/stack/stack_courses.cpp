#ifdef RAYLIBGAME_UNIT_TESTS
// (#2516 new stack, board 11309) Which way do the rivers run? Measured per river layer, with each cure switched on in turn.
//   RAYLIBGAME_STACK_COURSES=1 [RAYLIBGAME_STACK_OUT=<folder for pictures>] game_tests --gtest_filter=Stack.Courses
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <string>
#include <raylib.h>
#include "layers_region.h"
#include "stacks.h"

namespace {

using namespace stack;

// The thin stack's river layers with the cures of board 11309.
std::vector<Layer> Cured(int pinch, int jitter, int rough, bool slopes) {
    std::vector<Layer> l = ThinStack();
    if (!slopes) l.pop_back();
    for (Layer& x : l) {
        if (x.name.rfind("rivers", 0) != 0) continue;
        x.pinch = pinch;
        for (Setting& s : x.settings) {
            if (std::string(s.name) == "jitter") s.value = jitter;
            if (std::string(s.name) == "rough") s.value = rough;
        }
    }
    return l;
}

struct Pos { double x, y; };
std::vector<Pos> Spots(const Skeleton& s, int jitter, uint64_t seed) {
    std::vector<Pos> p(s.rcv.size());
    for (size_t k = 0; k < p.size(); ++k) {
        int64_t ox, oy; NodeSpot(k % s.W, k / s.W, s.cell, jitter, seed, ox, oy);
        p[k] = { (double)((int64_t)(k % s.W) * s.cell + ox), (double)((int64_t)(k / s.W) * s.cell + oy) };
    }
    return p;
}

int Bin(const Pos& a, const Pos& b) { // 0: east-west, 1: 45, 2: north-south, 3: 135 degrees; +-22.5
    double deg = std::atan2(b.y - a.y, b.x - a.x) * 180.0 / PI;
    if (deg < 0) deg += 180;
    return (int)std::floor((deg + 22.5) / 45.0) % 4;
}

// Ground with 60 m or more between its lowest and highest point within 1 km (the 200 m layer's ground).
bool Hilly(const Field& h, const Pos& p) {
    int32_t lo = INT32_MAX, hi = INT32_MIN;
    for (int dy = -1000; dy <= 1000; dy += 500)
        for (int dx = -1000; dx <= 1000; dx += 500) { const int32_t v = h.sample((int64_t)p.x + dx, (int64_t)p.y + dy); lo = std::min(lo, v); hi = std::max(hi, v); }
    return hi - lo > 60000;
}

// Rivers of 2 km2 and more inside the box.
void Directions(const char* what, const Skeleton& s, const std::vector<Pos>& p, const Field& relief, const Field& lake, const Box& box) {
    const size_t N = s.rcv.size();
    std::vector<uint8_t> river(N, 0);
    for (size_t k = 0; k < N; ++k)
        river[k] = s.rcv[k] >= 0 && s.area[k] >= 2000000 && s.height->v[k] > 0 && p[k].x >= box.x0 && p[k].x <= box.x1 && p[k].y >= box.y0 && p[k].y <= box.y1;
    std::vector<uint8_t> straight(N, 0);
    double one[4] = {}, four[4] = {}, len = 0, len4 = 0, wet = 0, hillyLen = 0, straightLen = 0, maxAll = 0, maxHilly = 0;
    for (size_t k = 0; k < N; ++k) {
        if (!river[k]) continue;
        const size_t r = s.rcv[k];
        const double l = std::hypot(p[r].x - p[k].x, p[r].y - p[k].y);
        one[Bin(p[k], p[r])] += l; len += l;
        if (lake.v[k] > 0) wet += l;
        size_t a = k; int n = 0; while (n < 4 && s.rcv[a] >= 0) { a = s.rcv[a]; ++n; }
        if (n == 4) { four[Bin(p[k], p[a])] += l; len4 += l; }
        // the longest stretch downstream from here whose nodes all lie within half a cell of its chord
        std::vector<size_t> path{ k };
        size_t end = 0;
        for (size_t c = k; s.rcv[c] >= 0 && path.size() < 200;) {
            c = s.rcv[c]; path.push_back(c);
            const double vx = p[c].x - p[k].x, vy = p[c].y - p[k].y, v = std::hypot(vx, vy);
            bool on = v > 0;
            for (size_t q = 1; on && q + 1 < path.size(); ++q) on = std::abs((p[path[q]].x - p[k].x) * vy - (p[path[q]].y - p[k].y) * vx) / v <= 0.5 * s.cell;
            if (!on) break;
            end = path.size() - 1;
        }
        if (!end) continue;
        const Pos &z = p[path[end]];
        const double cells = std::hypot(z.x - p[k].x, z.y - p[k].y) / s.cell;
        const bool hilly = Hilly(relief, { (z.x + p[k].x) / 2, (z.y + p[k].y) / 2 });
        maxAll = std::max(maxAll, cells);
        if (hilly) { maxHilly = std::max(maxHilly, cells); if (cells > 10) for (size_t q = 0; q < end; ++q) straight[path[q]] = 1; }
    }
    for (size_t k = 0; k < N; ++k) {
        if (!river[k]) continue;
        const size_t r = s.rcv[k];
        const double l = std::hypot(p[r].x - p[k].x, p[r].y - p[k].y);
        if (Hilly(relief, p[k])) { hillyLen += l; if (straight[k]) straightLen += l; }
    }
    const double a = 100.0 / std::max(1.0, len), b = 100.0 / std::max(1.0, len4);
    printf("courses %s, %d m: %.0f km of river; link direction %% 0/45/90/135: %.1f / %.1f / %.1f / %.1f; over 4 links: %.1f / %.1f / %.1f / %.1f; "
           "longest straight run cells: all %.1f, hilly %.1f; hilly river length in runs over 10 cells %.1f%% (hilly is %.0f%% of length); on lakes %.1f%%\n",
           what, s.cell, len / 1000, one[0] * a, one[1] * a, one[2] * a, one[3] * a, four[0] * b, four[1] * b, four[2] * b, four[3] * b,
           maxAll, maxHilly, 100.0 * straightLen / std::max(1.0, hillyLen), 100.0 * hillyLen / std::max(1.0, len), wet * a);
}

// Relief with lakes, and the rivers as straight lines from node to node where the nodes are (the same for every variant).
void Drawing(const Result& r, const Skeleton& s, const std::vector<Pos>& p, const Box& box, const std::string& path) {
    Map(r.at("slopes10.height"), r.fields.at("rivers25.area"), r.fields.at("rivers25.lake"), INT32_MAX, box, path);
    Image img = LoadImage(path.c_str());
    ASSERT_TRUE(img.data);
    const float kx = img.width / (float)(box.x1 - box.x0), ky = img.height / (float)(box.y1 - box.y0);
    auto at = [&](const Pos& q) { return Vector2{ (float)(q.x - box.x0) * kx, (float)(box.y1 - q.y) * ky }; };
    for (size_t k = 0; k < s.rcv.size(); ++k) {
        if (s.rcv[k] < 0 || s.area[k] < 2000000 || s.height->v[k] <= 0) continue;
        const float w = s.area[k] > 100000000 ? 4.0f : s.area[k] > 25000000 ? 3.0f : s.area[k] > 8000000 ? 2.0f : 1.0f;
        ImageDrawLineEx(&img, at(p[k]), at(p[s.rcv[k]]), (int)w, Color{ 30, 90, 200, 255 });
    }
    ExportImage(img, path.c_str());
    UnloadImage(img);
}

TEST(Stack, Courses) {
    const char* on = getenv("RAYLIBGAME_STACK_COURSES");
    if (!on || on[0] != '1') GTEST_SKIP() << "set RAYLIBGAME_STACK_COURSES=1";
    SetTraceLogLevel(LOG_WARNING);
    const char* out = getenv("RAYLIBGAME_STACK_OUT");
    const std::string dir = out && out[0] ? out : "stack-out";
    std::filesystem::create_directories(dir);
    Config c; c.world = { 0, 0, 24000, 24000 }; c.area = { 2000, 2000, 22000, 22000 }; c.threads = 6; c.seed = 42;
    const struct { const char* name; int pinch, jitter, rough; } v[] = {
        { "as-now", 0, 0, 0 },           { "pinch", 1, 0, 0 },              { "jitter", 0, 400, 0 },
        { "rough", 0, 0, 200 },          { "pinch+jitter", 1, 400, 0 },     { "pinch+jitter+rough", 1, 400, 200 },
        { "jitter+rough", 0, 400, 200 },
    };
    for (const auto& x : v) {
        const std::vector<Layer> list = Cured(x.pinch, x.jitter, x.rough, true);
        Result r; std::map<std::string, double> best;
        for (int run = 0; run < 3; ++run) {
            r = stack::Run(list, c);
            ASSERT_TRUE(r.ok) << r.error;
            for (const Timing& t : r.times) { auto [it, isNew] = best.emplace(t.layer, t.seconds); if (!isNew) it->second = std::min(it->second, t.seconds); }
        }
        printf("cost %s (best of 3, s):", x.name);
        for (const Timing& t : r.times) printf(" %s %.3f", t.layer.c_str(), best[t.layer]);
        printf("\nhash %s:", x.name);
        for (const Timing& t : r.times) printf(" %s %016llx", t.layer.c_str(), (unsigned long long)HashIn(r.fields.at(t.layer + ".height"), c.area));
        printf("\n");
        for (const char* layer : { "rivers200", "rivers100", "rivers50", "rivers25" }) {
            const Skeleton s = ReadSkeleton(r, c.seed, layer, x.jitter, x.rough);
            const std::vector<Pos> p = Spots(s, x.jitter, c.seed);
            Directions(x.name, s, p, r.fields.at("rivers200.height"), r.fields.at(std::string(layer) + ".lake"), c.area);
            if (std::string(layer) == "rivers25") Drawing(r, s, p, c.area, dir + "/" + x.name + ".png");
        }
        fflush(stdout);
    }
}

} // namespace
#endif
