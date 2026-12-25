// world/s0-river-steady (#4176, #5655): a window on three rivers of the seed 42 home planet, of different sizes, for
// 10 simulated minutes each: the mean depth of the wet river columns ends within 5% of where it opened. A window opens
// settled (s0sites: run on the build job to its steady flow), so the notes also give the opening depth and the level at the
// window's edges against the generated river's: a window that settled half empty would pass the first check. Then a second
// window half a window up the valley, settled by itself: the two agree in the columns both have. 72000 ticks of a 256 m
// window and more: far too long for CI ("local"). Field queries and the sim only.
#include "scenario.h"
#include "jobsystem.h"
#include "rivers.h"
#include "s0source.h"
#include "voxel.h"
#include "bodies.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <map>
#include <string>
#include <thread>
#include <vector>

namespace {

using s0sites::kChunk;

constexpr int kTicksAMinute = 2400; // 25 ms ticks

struct Reading {
    double wetMean = 0.0, allMean = 0.0; // m: over the river columns holding over 1 cm, and over all of them
    double tableMean = 0.0;              // m: the generated depth, over the columns that generate water
    double edgeMean = 0.0, edgeWorst = 0.0; // m: the level less the generated one, on the window's outer 2 columns
    int river = 0, wet = 0;
};

// The window's columns, from the source.
std::vector<s0sites::Column> Columns(const s0source::Source& src, int ox, int oy, int W) {
    std::vector<s0sites::Column> col((size_t)W * W), ch((size_t)kChunk * kChunk);
    for (int cy = oy / kChunk; cy <= (oy + W - 1) / kChunk; ++cy)
        for (int cx = ox / kChunk; cx <= (ox + W - 1) / kChunk; ++cx) {
            src.chunk(cx, cy, ch.data());
            for (int j = std::max(oy, cy * kChunk); j < std::min(oy + W, (cy + 1) * kChunk); ++j)
                for (int i = std::max(ox, cx * kChunk); i < std::min(ox + W, (cx + 1) * kChunk); ++i)
                    col[(size_t)(j - oy) * W + (i - ox)] = ch[(size_t)(j - cy * kChunk) * kChunk + (i - cx * kChunk)];
        }
    return col;
}

// The window's river columns: those the source gives a flow direction.
Reading Read(const swe::Hybrid& h, const std::vector<s0sites::Column>& col, int window) {
    Reading r;
    double sum = 0.0, wetSum = 0.0, table = 0.0, edge = 0.0;
    int tables = 0, edges = 0;
    for (int j = 0; j < window; ++j)
        for (int i = 0; i < window; ++i) {
            const s0sites::Column& k = col[(size_t)j * window + i];
            if (k.flow == s0sites::Flow::None) continue;
            const int64_t um = h.columnWaterUm(i, j);
            if (k.depthUm > 0) {
                ++tables;
                table += k.depthUm * 1e-6;
                if (um > 10000 && (i < 2 || j < 2 || i >= window - 2 || j >= window - 2)) {
                    const double d = (h.bedUm(i, j) + um - k.bedUm - k.depthUm) * 1e-6;
                    ++edges;
                    edge += d;
                    r.edgeWorst = std::max(r.edgeWorst, std::fabs(d));
                }
            }
            ++r.river;
            sum += um * 1e-6;
            if (um <= 10000) continue;
            ++r.wet;
            wetSum += um * 1e-6;
        }
    r.wetMean = wetSum / std::max(1, r.wet);
    r.allMean = sum / std::max(1, r.river);
    r.tableMean = table / std::max(1, tables);
    r.edgeMean = edge / std::max(1, edges);
    return r;
}

// (#4176) The S0 gate's per-tick spread on a real river: opens a window round dir and times Site::tick, one by one. A
// measurement, no timing gate. RAYLIBGAME_S0_P99_TICKS sets the ticks (2400 by default).
void TickTimes(ScenarioCtx& c, const std::string& name, Vector3 dir) {
    const std::shared_ptr<const PlanetField> field(std::shared_ptr<const PlanetField>(), c.field);
    const s0source::Region reg = s0source::FitRegion(*field, dir, 1024, 1024);
    std::string why;
    const auto src = s0source::Make(field, nullptr, reg, &why);
    if (!c.check((name + ": a source").c_str(), src != nullptr, why)) return;
    int px = 0, py = 0;
    if (!c.check((name + ": the spot is in the region").c_str(), s0source::ColumnOf(reg, dir, field->radius, px, py))) return;
    JobSystem js;
    s0sites::Site site(reg.config(), src, &js);
    const double start = GetTime(); // wall-clock: a hang guard
    do {
        site.update(px, py);
        if (!site.building()) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
    } while (GetTime() - start < 2400.0); // wall-clock: a hang guard
    if (!c.check((name + ": the window builds, its river steady").c_str(), site.window() != nullptr)) return;

    const char* env = std::getenv("RAYLIBGAME_S0_P99_TICKS");
    const int ticks = env && std::atoi(env) > 0 ? std::atoi(env) : kTicksAMinute;
    std::vector<double> ms;
    ms.reserve((size_t)ticks);
    for (int k = 0; k < ticks; ++k) {
        const auto t0 = std::chrono::steady_clock::now(); // wall-clock: a timing metric (ms per tick)
        const bool ran = site.tick();
        if (ran) ms.push_back(std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count()); // wall-clock: a timing metric (ms per tick)
    }
    if (!c.check((name + ": every tick ran").c_str(), (int)ms.size() == ticks, std::to_string(ms.size()))) return;
    std::sort(ms.begin(), ms.end());
    const double median = ms[(ms.size() - 1) / 2], p99 = ms[(ms.size() * 99 + 99) / 100 - 1];
    const Reading r = Read(*site.window(), Columns(*src, site.originX(), site.originY(), reg.config().window), reg.config().window);
    c.note(name + ": " + std::to_string(ticks) + " ticks on " + std::to_string(js.threadCount()) + " workers + the caller: median "
           + std::to_string(median) + " ms, p99 " + std::to_string(p99) + " ms, max " + std::to_string(ms.back())
           + " ms per 25 ms tick; wet " + std::to_string(r.wet) + "/" + std::to_string(r.river) + " river columns, mean "
           + std::to_string(r.wetMean) + " m, boxes " + std::to_string(site.window()->boxCount()));
    c.metric((name + ": median tick (ms)").c_str(), (float)median, "ms");
    c.metric((name + ": p99 tick (ms)").c_str(), (float)p99, "ms");
    c.check((name + ": exact mass").c_str(), site.massErrorUm() == 0, std::to_string(site.massErrorUm()));
}

// Opens a window round dir and runs it for 10 simulated minutes.
void Run(ScenarioCtx& c, const std::string& name, Vector3 dir) {
    const std::shared_ptr<const PlanetField> field(std::shared_ptr<const PlanetField>(), c.field);
    const PlanetField& f = *field;
    const s0source::Region reg = s0source::FitRegion(f, dir, 1024, 1024);
    std::string why;
    const auto src = s0source::Make(field, nullptr, reg, &why);
    if (!c.check((name + ": a source").c_str(), src != nullptr, why)) return;
    int px = 0, py = 0;
    if (!c.check((name + ": the spot is in the region").c_str(), s0source::ColumnOf(reg, dir, f.radius, px, py))) return;
    JobSystem js;
    s0sites::Site site(reg.config(), src, &js);
    const double begun = GetTime(); // wall-clock: a metric and a hang guard
    auto build = [&](s0sites::Site& w, int x, int y) { // settles on the job: minutes
        const double start = GetTime(); // wall-clock: a hang guard
        do {
            w.update(x, y);
            if (!w.building()) break;
            std::this_thread::sleep_for(std::chrono::milliseconds(20));
        } while (GetTime() - start < 2400.0); // wall-clock: a hang guard
        return w.window() != nullptr;
    };
    const bool built = build(site, px, py);
    if (!c.check((name + ": the window builds, its river steady").c_str(), built, std::to_string(site.unsteadyBuilds()) + " refused")) return;
    c.metric((name + ": settled for (simulated s)").c_str(), (float)site.lastSettleTicks() / 40.0f, "s");
    c.metric((name + ": window build with the settling (s)").c_str(), (float)site.lastBuildMs() * 1e-3f, "s"); // wall-clock: a metric

    const int W = reg.config().window, ox = site.originX(), oy = site.originY();
    const std::vector<s0sites::Column> col = Columns(*src, ox, oy, W);

    site.tick(); // the grid's column speeds come from a step's discharges
    const Reading open = Read(*site.window(), col, W);
    auto line = [&](int minute, const Reading& r) {
        c.note(name + " minute " + std::to_string(minute) + ": wet mean " + std::to_string(r.wetMean) + " m, all mean "
               + std::to_string(r.allMean) + " m, wet " + std::to_string(r.wet) + "/" + std::to_string(r.river) + ", inflow "
               + std::to_string(site.sourceRateMm3s() * 1e-9) + " m^3/s, left " + std::to_string(site.ledger().leftEdges * 1e-6)
               + ", boxes " + std::to_string(site.window()->boxCount()) + ", wall " + std::to_string(GetTime() - begun) + " s"); // wall-clock: a metric
    };
    line(0, open);
    c.note(name + " at open: generated mean " + std::to_string(open.tableMean) + " m, the wet mean is "
           + std::to_string(100.0 * (open.wetMean / open.tableMean - 1.0)) + "% off it; level at the edges off the generated by "
           + std::to_string(open.edgeMean) + " m, worst " + std::to_string(open.edgeWorst) + " m; out in the first tick "
           + std::to_string(site.ledger().leftEdges * 40e-6) + " m^3/s");
    { // diag (board 10788): the river's level over the generated one, and columns wet in S0 but generated dry
        auto wetAt = [&](size_t k) { return site.window()->columnWaterUm((int)(k % W), (int)(k / W)) > 10000; };
        auto levelAt = [&](size_t k) { return (site.window()->bedUm((int)(k % W), (int)(k / W)) + site.window()->columnWaterUm((int)(k % W), (int)(k / W))) * 1e-6; };
        auto gen = [&](size_t k) { return (col[k].bedUm + col[k].depthUm) * 1e-6; };
        const size_t N = (size_t)W * W;
        std::vector<double> five(N, 1e30);
        auto report = [&](int minute) {
            double sum = 0.0, hi = -1e30, lo = 1e30, ch = 0.0, chMax = 0.0;
            int n = 0, chN = 0;
            for (size_t k = 0; k < N; ++k) {
                if (col[k].flow == s0sites::Flow::None || col[k].depthUm <= 0 || !wetAt(k)) continue;
                const double d = levelAt(k) - gen(k);
                sum += d; hi = std::max(hi, d); lo = std::min(lo, d); ++n;
                if (minute == 5) five[k] = levelAt(k);
                if (minute == 10 && five[k] < 1e29) { const double e = levelAt(k) - five[k]; ch += e; chMax = std::max(chMax, std::fabs(e)); ++chN; }
            }
            c.note("S0DIAG minute " + std::to_string(minute) + " river: n " + std::to_string(n) + " over generated mean " + std::to_string(sum / std::max(1, n))
                   + " max " + std::to_string(hi) + " min " + std::to_string(lo));
            if (minute == 10) c.note("S0DIAG change 5 to 10: mean " + std::to_string(ch / std::max(1, chN)) + " max abs " + std::to_string(chMax));
            if (minute != 0 && minute != 10) return;
            // nearest wet generated-wet column of every column (4-neighbour BFS)
            std::vector<int> near(N, -1);
            std::vector<size_t> q;
            for (size_t k = 0; k < N; ++k)
                if (col[k].depthUm > 0 && wetAt(k)) { near[k] = (int)k; q.push_back(k); }
            auto around = [&](size_t k, auto fn) {
                const int i = (int)(k % W), j = (int)(k / W);
                if (i > 0) fn(k - 1);
                if (i < W - 1) fn(k + 1);
                if (j > 0) fn(k - W);
                if (j < W - 1) fn(k + W);
            };
            for (size_t h = 0; h < q.size(); ++h) around(q[h], [&](size_t m) { if (near[m] < 0) { near[m] = near[q[h]]; q.push_back(m); } });
            std::vector<char> seen(N, 0);
            struct Sum { int parts = 0, cols = 0, bedOver = 0, bedUnder = 0; double over = 0.0, depth = 0.0; int biggest = 0; } kind[2]; // touches, separate
            for (size_t k = 0; k < N; ++k) {
                if (seen[k] || col[k].depthUm > 0 || !wetAt(k)) continue;
                std::vector<size_t> part{ k };
                seen[k] = 1;
                bool touches = false;
                for (size_t h = 0; h < part.size(); ++h)
                    around(part[h], [&](size_t m) {
                        if (!wetAt(m)) return;
                        if (col[m].depthUm > 0) touches = true;
                        else if (!seen[m]) { seen[m] = 1; part.push_back(m); }
                    });
                Sum& s = kind[touches ? 0 : 1];
                ++s.parts;
                s.cols += (int)part.size();
                s.biggest = std::max(s.biggest, (int)part.size());
                for (size_t m : part) {
                    s.depth += site.window()->columnWaterUm((int)(m % W), (int)(m / W)) * 1e-6;
                    if (near[m] < 0) continue;
                    s.over += levelAt(m) - gen((size_t)near[m]);
                    if (site.window()->bedUm((int)(m % W), (int)(m / W)) * 1e-6 >= gen((size_t)near[m])) ++s.bedOver; else ++s.bedUnder;
                }
            }
            for (int t = 0; t < 2; ++t)
                c.note("S0DIAG minute " + std::to_string(minute) + (t ? " separate pools" : " touching the river") + ": parts " + std::to_string(kind[t].parts)
                       + " columns " + std::to_string(kind[t].cols) + " biggest " + std::to_string(kind[t].biggest) + " mean depth " + std::to_string(kind[t].depth / std::max(1, kind[t].cols))
                       + " level over nearest river's generated " + std::to_string(kind[t].over / std::max(1, kind[t].cols)) + " bed at or above that level "
                       + std::to_string(kind[t].bedOver) + " bed below " + std::to_string(kind[t].bedUnder));
        };
        report(0);
        for (int minute = 1; minute <= 10; ++minute) {
            for (int k = 0; k < kTicksAMinute; ++k) site.tick();
            if (minute == 2 || minute == 5 || minute == 10) report(minute);
        }
        c.check((name + ": exact mass").c_str(), site.massErrorUm() == 0, std::to_string(site.massErrorUm()));
        c.note("S0DIAG inflow " + std::to_string(site.sourceRateMm3s() * 1e-9) + " window " + std::to_string(W));
        return;
    }
    std::vector<int64_t> level((size_t)W * W, -1); // of the wet river columns at open
    for (int j = 0; j < W; ++j)
        for (int i = 0; i < W; ++i)
            if (col[(size_t)j * W + i].flow != s0sites::Flow::None && site.window()->columnWaterUm(i, j) > 10000)
                level[(size_t)j * W + i] = site.window()->bedUm(i, j) + site.window()->columnWaterUm(i, j);
    c.check((name + ": the river flows in").c_str(), site.sourceRateMm3s() > 0, std::to_string(site.sourceRateMm3s()));
    Reading now = open;
    for (int minute = 1; minute <= 10; ++minute) {
        for (int k = 0; k < kTicksAMinute; ++k) site.tick();
        now = Read(*site.window(), col, W);
        line(minute, now);
        int speed = 0;
        int64_t deep = 0;
        for (int j = 0; j < W; ++j)
            for (int i = 0; i < W; ++i) {
                const swe::ColumnProbe p = site.window()->probe(i, j);
                if (p.depthUm > 10000) speed = std::max({ speed, std::abs(p.uMmS), std::abs(p.vMmS), std::abs(p.vzMaxMmS) });
                deep = std::max(deep, site.window()->columnWaterUm(i, j));
            }
        c.check((name + ": exact mass, no blow-up, minute " + std::to_string(minute)).c_str(),
                site.massErrorUm() == 0 && speed < 20000 && deep < 40000000,
                std::to_string(site.massErrorUm()) + " um, " + std::to_string(speed) + " mm/s, " + std::to_string(deep) + " um");
    }
    c.metric((name + ": wet mean at open (m)").c_str(), (float)open.wetMean);
    c.metric((name + ": wet mean after 10 min (m)").c_str(), (float)now.wetMean);
    c.check((name + ": the wet mean depth is within 5% after 10 minutes").c_str(), std::fabs(now.wetMean / open.wetMean - 1.0) <= 0.05,
            std::to_string(now.wetMean) + " of " + std::to_string(open.wetMean));

    // half a window up the valley: against the flow of the first window's middle river column
    int up[2] = { 0, 0 };
    for (const s0sites::Column& k : col) {
        up[0] += (k.flow == s0sites::Flow::West) - (k.flow == s0sites::Flow::East);
        up[1] += (k.flow == s0sites::Flow::South) - (k.flow == s0sites::Flow::North);
    }
    const int axis = std::abs(up[0]) >= std::abs(up[1]) ? 0 : 1, by = up[axis] >= 0 ? W / 2 : -W / 2;
    s0sites::Site other(reg.config(), src, &js);
    if (!c.check((name + ": the second window builds, its river steady").c_str(), build(other, px + (axis ? 0 : by), py + (axis ? by : 0)))) return;
    other.tick();
    const int dx = other.originX() - ox, dy = other.originY() - oy, m = 16; // m: the edges' own tiles hold the source or outlet
    double sum = 0.0, worst = 0.0;
    int n = 0, over = 0;
    for (int j = std::max(0, dy) + m; j < std::min(W, W + dy) - m; ++j)
        for (int i = std::max(0, dx) + m; i < std::min(W, W + dx) - m; ++i) {
            const int64_t um = other.window()->columnWaterUm(i - dx, j - dy);
            if (level[(size_t)j * W + i] < 0 || um <= 10000) continue;
            const double d = std::fabs((other.window()->bedUm(i - dx, j - dy) + um - level[(size_t)j * W + i]) * 1e-6);
            sum += d;
            worst = std::max(worst, d);
            over += d > 0.05;
            ++n;
        }
    c.note(name + " and a window (" + std::to_string(dx) + ", " + std::to_string(dy) + ") from it: inflow " + std::to_string(other.sourceRateMm3s() * 1e-9)
           + " m^3/s; levels off by " + std::to_string(sum / std::max(1, n)) + " m on " + std::to_string(n) + " columns, worst "
           + std::to_string(worst) + " m, " + std::to_string(over) + " over 5 cm");
    c.check((name + ": the two windows' levels agree within 5 cm on the mean").c_str(), n > 0 && sum / std::max(1, n) < 0.05);
}

// The link nearest to `from`, out of a lake, with a full width in [lo, hi] m: its middle. False: none.
bool Pick(ScenarioCtx& c, const std::string& name, Vector3 from, float lo, float hi, Vector3& dir) {
    const float R = c.field->radius;
    const Vector3 at = Vector3Scale(from, R);
    float best = 1e30f, width = 0.0f, fall = 0.0f, len = 0.0f;
    c.field->rivers()->forEachLink([&](const RiverNetwork::Link& l) {
        const float w = 0.5f * (l.wa + l.wb);
        const Vector3 mid = Vector3Scale(Vector3Add(l.a, l.b), 0.5f);
        const float d = Vector3Distance(mid, at);
        if (l.inLake || w < lo || w > hi || d >= best) return;
        best = d;
        dir = Vector3Normalize(mid);
        width = w;
        fall = std::fabs(l.la - l.lb);
        len = Vector3Distance(l.a, l.b);
    });
    c.note(name + ": link " + std::to_string(best) + " m from the spot, width " + std::to_string(width) + " m, falls "
           + std::to_string(fall) + " m over " + std::to_string(len) + " m");
    return c.check((name + ": a river").c_str(), best < 1e29f);
}

void Steady(ScenarioDef& s, const char* name, float lo, float hi) {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 6000.0;
    s.record = false;
    s.step("river", 5900.0, [name, lo, hi](ScenarioCtx& c) {
        if (!c.check("a river network", c.field->rivers() != nullptr)) return true;
        const Vector3 spot = s0terrain::DirAt(0.0f, 0.0f, c.field->radius);
        Vector3 dir = spot;
        if (lo > 0.0f && !Pick(c, name, spot, lo, hi, dir)) return true;
        Run(c, name, dir);
        return true;
    });
}

} // namespace

// (#4176) Per-tick times on the large river of world/s0-steady-large.
SCENARIO("world/s0-tick-p99") {
    s.tags = { "world", "water", "perf", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.timeout = 3000.0;
    s.record = false;
    s.step("river", 2900.0, [](ScenarioCtx& c) {
        if (!c.check("a river network", c.field->rivers() != nullptr)) return true;
        Vector3 dir{};
        if (Pick(c, "large", s0terrain::DirAt(0.0f, 0.0f, c.field->radius), 30.0f, 80.0f, dir)) TickTimes(c, "large", dir);
        return true;
    });
}

SCENARIO("world/s0-steady-spot") { Steady(s, "spot (link 331417)", 0.0f, 0.0f); }
SCENARIO("world/s0-steady-small") { Steady(s, "small", 3.0f, 8.0f); }
SCENARIO("world/s0-steady-large") { Steady(s, "large", 30.0f, 80.0f); }
