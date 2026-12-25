// Throwaway diagnostic (branch diag/s0-steady-small, not for merge): the sources of the two windows of world/s0-steady-small.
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
#include <memory>
#include <string>
#include <thread>
#include <vector>
#include "s0sites.h"

namespace {

// reads the private Site::srcs: an explicit instantiation is not access-checked
struct SrcsTag { friend auto get(SrcsTag); };
template <auto M> struct Rob { friend auto get(SrcsTag) { return M; } };
template struct Rob<&s0sites::Site::srcs>;

void Dump(ScenarioCtx& c, const std::string& tag, const s0source::Source& src, s0sites::Site& site, int W) {
    using s0sites::Flow;
    using s0sites::kChunk;
    const int ox = site.originX(), oy = site.originY();
    std::vector<s0sites::Column> col((size_t)W * W), ch((size_t)kChunk * kChunk);
    for (int cy = oy / kChunk; cy <= (oy + W - 1) / kChunk; ++cy)
        for (int cx = ox / kChunk; cx <= (ox + W - 1) / kChunk; ++cx) {
            src.chunk(cx, cy, ch.data());
            for (int j = std::max(oy, cy * kChunk); j < std::min(oy + W, (cy + 1) * kChunk); ++j)
                for (int i = std::max(ox, cx * kChunk); i < std::min(ox + W, (cx + 1) * kChunk); ++i)
                    col[(size_t)(j - oy) * W + (i - ox)] = ch[(size_t)(j - cy * kChunk) * kChunk + (i - cx * kChunk)];
        }
    c.note(tag + " origin " + std::to_string(ox) + " " + std::to_string(oy) + ", inflow " + std::to_string(site.sourceRateMm3s() * 1e-9));
    const char* names[4] = { "west", "east", "south", "north" };
    const Flow out[4] = { Flow::West, Flow::East, Flow::South, Flow::North }, in[4] = { Flow::East, Flow::West, Flow::North, Flow::South };
    for (int s = 0; s < 4; ++s)
        for (int dir = 0; dir < 2; ++dir) {
            auto at = [&](int p) -> const s0sites::Column& {
                const int i = s == 0 ? 0 : s == 1 ? W - 1 : p, j = s == 2 ? 0 : s == 3 ? W - 1 : p;
                return col[(size_t)j * W + i];
            };
            const Flow f = dir ? out[s] : in[s];
            for (int p = 0; p < W; ++p) {
                const int from = p;
                int64_t rate = 0;
                int width = 0;
                for (; p < W && (at(p).flow == f || at(p).cross == f); ++p) {
                    rate = std::max(rate, at(p).riverMm3s);
                    width = std::max(width, (int)at(p).widthMm);
                }
                if (p > from)
                    c.note(tag + " edge " + names[s] + (dir ? " out" : " in") + " p " + std::to_string(from) + ".." + std::to_string(p - 1)
                           + " river " + std::to_string(rate * 1e-9) + " m^3/s width " + std::to_string(width * 1e-3));
            }
        }
    // the window's sources, by 64 x 64 block: an edge reach lies within 2 columns of a side, the rest is gain
    struct B { double rate = 0, riverLo = 1e30, riverHi = 0, widthLo = 1e30, widthHi = 0; int n = 0; };
    std::map<std::string, B> blocks;
    for (const auto& q : site.*get(SrcsTag{})) {
        const bool edge = q.i < 2 || q.j < 2 || q.i >= W - 2 || q.j >= W - 2;
        const s0sites::Column& k = col[(size_t)q.j * W + q.i];
        B& b = blocks[std::string(edge ? "reach" : "gain") + " block " + std::to_string((q.i + ox) / 64 * 64 - ox) + "," + std::to_string((q.j + oy) / 64 * 64 - oy)];
        b.rate += q.rate * 1e-9;
        b.riverLo = std::min(b.riverLo, k.riverMm3s * 1e-9);
        b.riverHi = std::max(b.riverHi, k.riverMm3s * 1e-9);
        b.widthLo = std::min(b.widthLo, k.widthMm * 1e-3);
        b.widthHi = std::max(b.widthHi, k.widthMm * 1e-3);
        ++b.n;
    }
    for (const auto& [name, b] : blocks)
        c.note(tag + " source " + name + ": " + std::to_string(b.rate) + " m^3/s on " + std::to_string(b.n) + " columns, their river "
               + std::to_string(b.riverLo) + ".." + std::to_string(b.riverHi) + " m^3/s, width " + std::to_string(b.widthLo) + ".." + std::to_string(b.widthHi));
}

void Probe(ScenarioCtx& c) {
    const std::shared_ptr<const PlanetField> field(std::shared_ptr<const PlanetField>(), c.field);
    const PlanetField& f = *field;
    const Vector3 at = Vector3Scale(s0terrain::DirAt(0.0f, 0.0f, f.radius), f.radius);
    float best = 1e30f;
    Vector3 dir{};
    f.rivers()->forEachLink([&](const RiverNetwork::Link& l) {
        const float w = 0.5f * (l.wa + l.wb);
        const Vector3 mid = Vector3Scale(Vector3Add(l.a, l.b), 0.5f);
        const float d = Vector3Distance(mid, at);
        if (l.inLake || w < 3.0f || w > 8.0f || d >= best) return;
        best = d;
        dir = Vector3Normalize(mid);
    });
    const s0source::Region reg = s0source::FitRegion(f, dir, 1024, 1024);
    std::string why;
    const auto src = s0source::Make(field, nullptr, reg, &why);
    int px = 0, py = 0;
    if (!c.check("a source and the spot", src != nullptr && s0source::ColumnOf(reg, dir, f.radius, px, py), why)) return;
    JobSystem js;
    const int W = reg.config().window;
    for (int k = 0; k < 2; ++k) {
        s0sites::Site site(reg.config(), src, &js);
        const double start = GetTime(); // wall-clock: a hang guard
        do {
            site.update(px + k * W / 2, py);
            if (!site.building()) break;
            std::this_thread::sleep_for(std::chrono::milliseconds(20));
        } while (GetTime() - start < 1200.0); // wall-clock: a hang guard
        if (!c.check("the window builds", site.window() != nullptr)) return;
        Dump(c, k ? "second" : "first", *src, site, W);
    }
}

} // namespace

SCENARIO("world/s0-probe-diag") {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 3000.0;
    s.record = false;
    s.step("probe", 2900.0, [](ScenarioCtx& c) {
        Probe(c);
        return true;
    });
}
