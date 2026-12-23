// world/s0-river-steady (#4176, #5655): a window on three rivers of the seed 42 home planet, of different sizes, for
// 10 simulated minutes each: the mean depth of the wet river columns ends within 5% of where it opened. 72000 ticks of a
// 256 m window: far too long for CI ("local"). Field queries and the sim only.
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
#include <cstdio>
#include <sys/stat.h>
#include <string>
#include <thread>
#include <vector>

namespace {

using s0sites::kChunk;

constexpr int kTicksAMinute = 2400; // 25 ms ticks

struct Reading {
    double wetMean = 0.0, allMean = 0.0; // m: over the river columns holding over 1 cm, and over all of them
    int river = 0, wet = 0;
};

// The window's river columns: those the source gives a flow direction.
Reading Read(const swe::Hybrid& h, const std::vector<s0sites::Column>& col, int window) {
    Reading r;
    double sum = 0.0, wetSum = 0.0;
    for (int j = 0; j < window; ++j)
        for (int i = 0; i < window; ++i) {
            if (col[(size_t)j * window + i].flow == s0sites::Flow::None) continue;
            const int64_t um = h.columnWaterUm(i, j);
            ++r.river;
            sum += um * 1e-6;
            if (um <= 10000) continue;
            ++r.wet;
            wetSum += um * 1e-6;
        }
    r.wetMean = wetSum / std::max(1, r.wet);
    r.allMean = sum / std::max(1, r.river);
    return r;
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
    do {
        site.update(px, py);
        if (!site.building()) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
    } while (GetTime() - begun < 600.0); // wall-clock: a hang guard
    if (!c.check((name + ": the window builds").c_str(), site.window() != nullptr)) return;

    const int W = reg.config().window, ox = site.originX(), oy = site.originY();
    std::vector<s0sites::Column> col((size_t)W * W), ch((size_t)kChunk * kChunk);
    for (int cy = oy / kChunk; cy <= (oy + W - 1) / kChunk; ++cy)
        for (int cx = ox / kChunk; cx <= (ox + W - 1) / kChunk; ++cx) {
            src->chunk(cx, cy, ch.data());
            for (int j = std::max(oy, cy * kChunk); j < std::min(oy + W, (cy + 1) * kChunk); ++j)
                for (int i = std::max(ox, cx * kChunk); i < std::min(ox + W, (cx + 1) * kChunk); ++i)
                    col[(size_t)(j - oy) * W + (i - ox)] = ch[(size_t)(j - cy * kChunk) * kChunk + (i - cx * kChunk)];
        }

    site.tick(); // the grid's column speeds come from a step's discharges
    const Reading open = Read(*site.window(), col, W);
    auto line = [&](int minute, const Reading& r) {
        c.note(name + " minute " + std::to_string(minute) + ": wet mean " + std::to_string(r.wetMean) + " m, all mean "
               + std::to_string(r.allMean) + " m, wet " + std::to_string(r.wet) + "/" + std::to_string(r.river) + ", inflow "
               + std::to_string(site.sourceRateMm3s() * 1e-9) + " m^3/s, left " + std::to_string(site.ledger().leftEdges * 1e-6)
               + ", boxes " + std::to_string(site.window()->boxCount()) + ", wall " + std::to_string(GetTime() - begun) + " s"); // wall-clock: a metric
    };
    line(0, open);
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

SCENARIO("world/s0-steady-spot") { Steady(s, "spot (link 331417)", 0.0f, 0.0f); }
SCENARIO("world/s0-steady-small") { Steady(s, "small", 3.0f, 8.0f); }
SCENARIO("world/s0-steady-large") { Steady(s, "large", 30.0f, 80.0f); }

// TEMPORARY probe (not for the PR): the three rivers' columns to files.
SCENARIO("world/s0-dump") {
    s.tags = { "local" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 1500.0;
    s.record = false;
    s.step("dump", 1400.0, [](ScenarioCtx& c) {
        const std::string out = std::getenv("RAYLIBGAME_S0_DUMP");
        mkdir(out.c_str(), 0755);
        const std::shared_ptr<const PlanetField> field(std::shared_ptr<const PlanetField>(), c.field);
        const PlanetField& f = *field;
        const Vector3 spot = s0terrain::DirAt(0.0f, 0.0f, f.radius);
        struct R { const char* name; float lo, hi; };
        for (const R& rv : { R{ "spot", 0, 0 }, R{ "small", 3, 8 }, R{ "large", 30, 80 } }) {
            Vector3 dir = spot;
            if (rv.lo > 0 && !Pick(c, rv.name, spot, rv.lo, rv.hi, dir)) continue;
            const s0source::Region reg = s0source::FitRegion(f, dir, 1024, 1024);
            std::string why;
            const auto src = s0source::Make(field, nullptr, reg, &why);
            int px = 0, py = 0;
            if (!src || !s0source::ColumnOf(reg, dir, f.radius, px, py)) continue;
            auto origin = [](int p) { return (std::clamp(p - 128 + 8, 0, 1024 - 256) / 16) * 16; };
            const int cx0 = std::max(0, origin(px) / kChunk - 1), cy0 = std::max(0, origin(py) / kChunk - 1);
            const int ncx = std::min(16 - cx0, 7), ncy = std::min(16 - cy0, 7);
            FILE* fp = std::fopen((out + "/" + rv.name + ".bin").c_str(), "wb");
            const int head[8] = { px, py, cx0, cy0, ncx, ncy, reg.layers, (int)sizeof(s0sites::Column) };
            std::fwrite(head, sizeof(head), 1, fp);
            std::vector<s0sites::Column> ch((size_t)kChunk * kChunk);
            std::vector<float> lv((size_t)kChunk * kChunk * 4);
            for (int cy = cy0; cy < cy0 + ncy; ++cy)
                for (int cx = cx0; cx < cx0 + ncx; ++cx) {
                    src->chunk(cx, cy, ch.data());
                    std::fwrite(ch.data(), sizeof(s0sites::Column), ch.size(), fp);
                    for (int j = 0; j < kChunk; ++j)
                        for (int i = 0; i < kChunk; ++i) { // the natural river's level over the floor, its direction, distance
                            const RiverNetwork::Hit hit = f.rivers()->nearest(s0source::ColumnDir(reg, cx * kChunk + i, cy * kChunk + j, f.radius), 60.0f);
                            float* v = &lv[(size_t)(j * kChunk + i) * 4];
                            v[0] = hit.found ? hit.level - reg.floorM : -1e9f;
                            v[1] = Vector3DotProduct(hit.down, reg.frame.east);
                            v[2] = Vector3DotProduct(hit.down, reg.frame.north);
                            v[3] = hit.found ? hit.dist : 1e9f;
                        }
                    std::fwrite(lv.data(), sizeof(float), lv.size(), fp);
                }
            std::fclose(fp);
            c.note(std::string(rv.name) + ": dumped at " + std::to_string(px) + "," + std::to_string(py));
        }
        return true;
    });
}
