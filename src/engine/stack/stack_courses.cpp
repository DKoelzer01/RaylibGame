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

// ------------------------------------------------------------------------------------------- board 11353: the start relief
// The ruler on the river cells themselves (25 m), at every angle: how far downstream of a cell do the river's cells stay
// within one cell of some straight line (a strip 50 m wide, whatever its direction).
struct Stretch { double length; std::vector<size_t> cells; };
std::vector<Stretch> StraightRuns(const Skeleton& c, const std::vector<uint8_t>& river) {
    const int A = 720; // a quarter of a degree; a 1 km run has about 3 degrees of play
    std::vector<double> cs(A), sn(A);
    for (int a = 0; a < A; ++a) { cs[a] = std::cos(PI * a / A); sn[a] = std::sin(PI * a / A); }
    auto at = [&](size_t n) { return Pos{ (double)(n % c.W) * c.cell, (double)(n / c.W) * c.cell }; };
    std::vector<Stretch> out;
    std::vector<int> alive; std::vector<double> lo(A), hi(A);
    for (size_t k = 0; k < river.size(); ++k) {
        if (!river[k]) continue;
        const Pos from = at(k);
        alive.resize(A);
        for (int a = 0; a < A; ++a) { alive[a] = a; lo[a] = hi[a] = from.x * cs[a] + from.y * sn[a]; }
        Stretch s{ 0, { k } };
        for (size_t q = k; c.rcv[q] >= 0 && river[c.rcv[q]];) {
            q = c.rcv[q];
            const Pos p = at(q);
            size_t keep = 0;
            for (const int a : alive) {
                const double v = p.x * cs[a] + p.y * sn[a];
                lo[a] = std::min(lo[a], v); hi[a] = std::max(hi[a], v);
                if (hi[a] - lo[a] <= 50.001) alive[keep++] = a;
            }
            alive.resize(keep);
            if (!keep) break;
            s.cells.push_back(q);
            s.length = std::hypot(p.x - from.x, p.y - from.y);
        }
        if (s.length >= 500) out.push_back(std::move(s));
    }
    std::sort(out.begin(), out.end(), [](const Stretch& a, const Stretch& b) { return a.length != b.length ? a.length > b.length : a.cells[0] < b.cells[0]; });
    return out;
}

// Is the ground at p lower than 300 m to either side of it, across the direction (vx, vy)?
bool InValley(const Field& h, const Pos& p, double vx, double vy) {
    const double v = std::hypot(vx, vy), nx = -vy / v * 300, ny = vx / v * 300;
    const int32_t z = h.sample((int64_t)p.x, (int64_t)p.y);
    return h.sample((int64_t)(p.x + nx), (int64_t)(p.y + ny)) > z + 1000 && h.sample((int64_t)(p.x - nx), (int64_t)(p.y - ny)) > z + 1000;
}

void Ruler(const char* what, uint64_t seed, int jitter, const Result& r, const Box& box, const std::string& picture) {
    const Field &h = r.fields.at("rivers25.height"), &area = r.fields.at("rivers25.area"), &lake = r.fields.at("rivers25.lake");
    const Field &start = r.fields.at("rock400.height"), &mid = r.fields.at("rivers200.height");
    // the receivers of the finished ground (a flood with no steps)
    std::vector<int32_t> ground = h.v, sed(h.v.size(), 0), rain(h.v.size());
    const Field& rn = r.fields.at("rock400.rain");
    for (size_t n = 0; n < rain.size(); ++n) rain[n] = rn.sample((int64_t)(n % h.w) * 25, (int64_t)(n / h.w) * 25);
    RiverGrid g; g.W = h.w; g.D = h.h; g.cell = 25; g.seed = seed; g.rain = rain.data(); g.h = ground.data(); g.sed = sed.data(); g.jitter = jitter; // as the layer's last flood
    SolveRivers(g);
    size_t other = 0;
    for (size_t n = 0; n < g.area.size(); ++n) other += std::min<int64_t>(g.area[n] / 1000, INT32_MAX) != area.v[n];
    EXPECT_EQ(other, 0u) << "the receivers are not the layer's";
    Skeleton c; c.cell = 25; c.W = h.w; c.D = h.h; c.rcv = g.rcv;
    const size_t N = h.v.size();
    std::vector<uint8_t> river(N, 0), hilly(N, 0), inLong(N, 0), inLongHilly(N, 0);
    auto at = [&](size_t n) { return Pos{ (double)(n % c.W) * 25, (double)(n / c.W) * 25 }; };
    double len = 0, lenHilly = 0, lenLong = 0, lenLongHilly = 0;
    for (size_t n = 0; n < N; ++n) {
        const Pos p = at(n);
        river[n] = c.rcv[n] >= 0 && area.v[n] >= 2000 && h.v[n] > 0 && p.x >= box.x0 && p.x <= box.x1 && p.y >= box.y0 && p.y <= box.y1;
        if (river[n]) hilly[n] = Hilly(mid, p);
    }
    const std::vector<Stretch> runs = StraightRuns(c, river);
    double longest = 0, longestHilly = 0;
    int distinct = 0, valleyStart = 0, valleyMid = 0, points = 0, wet = 0;
    std::vector<uint8_t> seen(N, 0);
    std::string top;
    for (const Stretch& s : runs) {
        const Pos a = at(s.cells.front()), z = at(s.cells.back()), m = { (a.x + z.x) / 2, (a.y + z.y) / 2 };
        const bool hl = Hilly(mid, m);
        longest = std::max(longest, s.length); if (hl) longestHilly = std::max(longestHilly, s.length);
        if (s.length <= 1000) continue;
        size_t old = 0; for (const size_t q : s.cells) { old += seen[q]; inLong[q] = 1; if (hl) inLongHilly[q] = 1; }
        if (old * 2 > s.cells.size()) continue; // the same stretch again, starting a little further down
        for (const size_t q : s.cells) seen[q] = 1;
        if (!hl) continue;
        ++distinct;
        for (size_t i = 0; i < s.cells.size(); i += 4) { // every 100 m or so: does the ground it started from already hold a valley there?
            const Pos p = at(s.cells[i]);
            ++points; wet += lake.v[s.cells[i]] > 0;
            valleyStart += InValley(start, p, z.x - a.x, z.y - a.y); valleyMid += InValley(mid, p, z.x - a.x, z.y - a.y);
        }
        if (distinct <= 4) { char t[96]; snprintf(t, sizeof t, " %.0f m from (%.0f, %.0f) at %.0f deg;", s.length, a.x, a.y, std::atan2(z.y - a.y, z.x - a.x) * 180 / PI); top += t; }
    }
    for (size_t n = 0; n < N; ++n) {
        if (!river[n]) continue;
        const Pos a = at(n), b = at(c.rcv[n]);
        const double l = std::hypot(b.x - a.x, b.y - a.y);
        len += l; if (inLong[n]) lenLong += l;
        if (hilly[n]) { lenHilly += l; if (inLongHilly[n]) lenLongHilly += l; }
    }
    const double pc = 100.0 / std::max(1, points);
    printf("ruler %s seed %llu: %.0f km of river, %.0f km of it hilly; longest within +-25 m of a line: all %.0f m, hilly %.0f m; in stretches over 1 km: hilly %.1f%% of hilly length (%d stretches), all %.1f%%; "
           "along the hilly stretches the 400 m start ground is a valley at %.0f%%, the 200 m ground at %.0f%%, on lakes %.0f%%; longest:%s\n",
           what, (unsigned long long)seed, len / 1000, lenHilly / 1000, longest, longestHilly, 100.0 * lenLongHilly / std::max(1.0, lenHilly), distinct,
           100.0 * lenLong / std::max(1.0, len), valleyStart * pc, valleyMid * pc, wet * pc, top.c_str());
    if (picture.empty()) return;
    const std::string plain = picture + ".png", marked = picture + "-marked.png";
    Map(r.fields.at("slopes10.height"), area, lake, 2000, box, plain, 1001);
    Image img = LoadImage(plain.c_str());
    ASSERT_TRUE(img.data);
    const float k = img.width / (float)(box.x1 - box.x0);
    for (size_t n = 0; n < N; ++n)
        if (river[n] && inLongHilly[n]) {
            const Pos a = at(n), b = at(c.rcv[n]);
            ImageDrawLineEx(&img, { (float)(a.x - box.x0) * k, (float)(box.y1 - a.y) * k }, { (float)(b.x - box.x0) * k, (float)(box.y1 - b.y) * k }, 3, RED);
        }
    ExportImage(img, marked.c_str());
    UnloadImage(img);
}

// RAYLIBGAME_STACK_STRAIGHT=1 [_VARIANTS a,b,..] [_SEEDS 42,7,1234] [_RUNS 1] [_OUT folder]: 24 km world, central 20 km.
TEST(Stack, Straight) {
    auto env = [](const char* n, const char* d) { const char* v = getenv(n); return std::string(v && v[0] ? v : d); };
    if (env("RAYLIBGAME_STACK_STRAIGHT", "0") != "1") GTEST_SKIP() << "set RAYLIBGAME_STACK_STRAIGHT=1";
    SetTraceLogLevel(LOG_WARNING);
    const std::string dir = env("RAYLIBGAME_STACK_OUT", "stack-out");
    std::filesystem::create_directories(dir);
    // name, jitter (permille, every river layer), spline (0, 1: start relief into the 200 m layer, 2: every river layer), warp (m)
    const struct { const char* name; int jitter, smooth, warp; } all[] = {
        { "base", 0, 0, 0 },        { "jit", 400, 0, 0 },         { "spline", 400, 1, 0 },     { "splineall", 400, 2, 0 },
        { "warp250", 400, 0, 250 }, { "warp400", 400, 0, 400 },   { "warp700", 400, 0, 700 },
        { "spline+warp400", 400, 1, 400 },
    };
    const std::string wanted = "," + env("RAYLIBGAME_STACK_VARIANTS", "base,jit,spline,splineall,warp250,warp400,warp700,spline+warp400") + ",";
    const int runs = std::max(1, atoi(env("RAYLIBGAME_STACK_RUNS", "1").c_str()));
    std::string seeds = env("RAYLIBGAME_STACK_SEEDS", "42") + ",";
    for (size_t at = 0; at < seeds.size(); at = seeds.find(',', at) + 1) {
        Config c; c.world = { 0, 0, 24000, 24000 }; c.area = { 2000, 2000, 22000, 22000 }; c.threads = 6; c.seed = (uint64_t)atoll(seeds.c_str() + at);
        for (const auto& x : all) {
            if (wanted.find("," + std::string(x.name) + ",") == std::string::npos) continue;
            std::vector<Layer> list = Cured(0, x.jitter, 0, true);
            for (Layer& l : list) {
                if (l.name == "rock400") l.settings[0].value = x.warp;
                l.smooth = x.smooth == 2 ? l.name.rfind("rivers", 0) == 0 : x.smooth == 1 && l.name == "rivers200";
            }
            Result r; std::map<std::string, double> best;
            for (int run = 0; run < runs; ++run) {
                r = stack::Run(list, c);
                ASSERT_TRUE(r.ok) << r.error;
                for (const Timing& t : r.times) { auto [it, isNew] = best.emplace(t.layer, t.seconds); if (!isNew) it->second = std::min(it->second, t.seconds); }
            }
            double total = 0;
            printf("cost %s seed %llu (best of %d, s):", x.name, (unsigned long long)c.seed, runs);
            for (const Timing& t : r.times) { printf(" %s %.3f", t.layer.c_str(), best[t.layer]); total += best[t.layer]; }
            printf("; total %.3f\nhash %s seed %llu: rivers25 %016llx slopes10 %016llx\n", total, x.name, (unsigned long long)c.seed,
                   (unsigned long long)HashIn(r.fields.at("rivers25.height"), c.area), (unsigned long long)HashIn(r.fields.at("slopes10.height"), c.area));
            Ruler(x.name, c.seed, x.jitter, r, c.area, dir + "/" + x.name + "-" + std::to_string(c.seed));
            fflush(stdout);
        }
    }
}

} // namespace
#endif
