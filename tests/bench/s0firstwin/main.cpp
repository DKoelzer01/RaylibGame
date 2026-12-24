// STUDY ONLY (#4176, never merge): the first S0 water window. s0firstwin time [river] [threads]: full build, phase times.
// s0firstwin live [river] [threads]: go live after N sim s of settling (and after all of it), run 60 s, and measure what
// changes under the player. Fixtures: 4 x 4 chunks of real river columns beside this file; run from the repo root.
// The columns come from memory, so the terrain sampling a game would pay is NOT in any time here.
#include "s0sites.h"
#include "jobsystem.h"
#include "utils/logger.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <thread>
#include <vector>

void Log_Write(LogLevel, const char* c, const char* f, ...) { va_list a; va_start(a, f); printf("LOG %s ", c); vprintf(f, a); va_end(a); printf("\n"); }
void Log_SetThreadName(const char*) {}

namespace s0sites { extern int gStudyLiveTicks; extern bool gStudyTrace; }
using namespace s0sites;

struct Fixture : ColumnSource {
    struct Raw { int64_t bed; int32_t d; int16_t r0, r1; uint8_t fl, cr; int32_t w, c, s; };
    int head[7] = {}; // px, py, layers, first chunk x, y, chunks x, y
    std::vector<Raw> raw;
    bool load(const std::string& path) {
        FILE* f = fopen(path.c_str(), "rb");
        if (!f) return false;
        bool ok = sizeof(Raw) == 32 && fread(head, sizeof(head), 1, f) == 1;
        if (ok) raw.resize((size_t)head[5] * head[6] * 4096);
        ok = ok && fread(raw.data(), sizeof(Raw), raw.size(), f) == raw.size();
        fclose(f);
        return ok;
    }
    void chunk(int cx, int cy, Column* out) const override {
        const int x = cx - head[3], y = cy - head[4];
        for (int q = 0; q < 4096; ++q) {
            out[q] = Column{};
            if (x < 0 || y < 0 || x >= head[5] || y >= head[6]) { out[q].bedUm = (int64_t)head[2] * 1000000; continue; }
            const Raw& a = raw[((size_t)y * head[5] + x) * 4096 + q];
            Column& k = out[q];
            k.bedUm = a.bed; k.depthUm = a.d; k.roofK0 = a.r0; k.roofK1 = a.r1; k.flow = (Flow)a.fl; k.cross = (Flow)a.cr;
            k.widthMm = a.w; k.carvedUm = a.c; k.slopeE6 = a.s;
            if (k.flow != Flow::None) k.riverMm3s = RiverMm3s(k.widthMm, k.carvedUm);
        }
    }
};

constexpr int W = 256, kWet = 10000; // um

struct Snap {
    std::vector<double> surf; // m
    std::vector<int32_t> depth; // um; -1: not loaded
};
static Snap Take(const Site& s) {
    Snap n;
    n.surf.assign(W * W, 0);
    n.depth.assign(W * W, -1);
    for (int j = 0; j < W; ++j)
        for (int i = 0; i < W; ++i) {
            if (!s.loaded(s.originX() + i, s.originY() + j)) continue;
            const int64_t um = s.window()->columnWaterUm(i, j);
            n.depth[j * W + i] = (int32_t)um;
            n.surf[j * W + i] = (s.window()->bedUm(i, j) + um) * 1e-6;
        }
    return n;
}

// max, p99 and counts of a per-column change over the columns that were wet at either end
struct Stat {
    std::vector<double> v;
    double max = 0;
    int i = -1, j = -1, over10 = 0, over25 = 0;
    void add(double d, int x, int y) {
        v.push_back(d);
        if (d > max) { max = d; i = x; j = y; }
        over10 += d > 0.10;
        over25 += d > 0.25;
    }
    void print(const char* name) {
        double p99 = 0;
        if (!v.empty()) { std::nth_element(v.begin(), v.begin() + v.size() * 99 / 100, v.end()); p99 = v[v.size() * 99 / 100]; }
        printf("   %-6s n %5zu  max %.3f m at %d,%d  p99 %.3f  >0.1 m %d  >0.25 m %d\n", name, v.size(), max, i, j, p99, over10, over25);
    }
};

static double Volume(const Snap& n) { double v = 0; for (int32_t d : n.depth) if (d > 0) v += d * 1e-6; return v; }

static std::unique_ptr<Site> Open(const std::shared_ptr<Fixture>& src, JobSystem* js, double& wallS) {
    Config c;
    c.regionNx = c.regionNy = 1024;
    c.layers = src->head[2];
    auto s = std::make_unique<Site>(c, src, js);
    const auto t0 = std::chrono::steady_clock::now();
    auto wall = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    do {
        s->update(src->head[0], src->head[1]);
        if (!s->window()) std::this_thread::sleep_for(std::chrono::milliseconds(2));
    } while (!s->window() && !s->unsteadyBuilds() && wall() < 1200);
    wallS = wall();
    return s;
}

int main(int argc, char** argv) {
    const std::string mode = argc > 1 ? argv[1] : "time", only = argc > 2 ? argv[2] : "all";
    const int threads = argc > 3 ? atoi(argv[3]) : 0; // 0 in time mode: 1 and 6
    setvbuf(stdout, nullptr, _IOLBF, 0);
    for (const char* river : { "small", "spot", "large" }) {
        if (only != "all" && only != river) continue;
        auto src = std::make_shared<Fixture>();
        if (!src->load(std::string("tests/bench/s0firstwin/") + river + ".col")) { printf("no fixture %s\n", river); return 1; }
        if (mode == "time") {
            for (int th : { 1, 6 }) {
                if (threads && th != threads) continue;
                JobSystem js(th);
                gStudyTrace = true;
                gStudyLiveTicks = -1;
                printf("== %s threads %d\n", river, th);
                double wallS = 0;
                auto s = Open(src, th > 1 ? &js : nullptr, wallS);
                if (!s->window()) { printf("S0B %s no window after %.1f s\n", river, wallS); continue; }
                printf("S0B %s threads %d: first window %.0f ms (build %.0f ms), settled %.0f sim s, massErr %lld\n", river, th, wallS * 1e3, s->lastBuildMs(), s->lastSettleTicks() / 40.0, (long long)s->massErrorUm());
            }
            continue;
        }
        JobSystem js(threads > 1 ? threads : 1);
        Snap full; // the fully settled window as it goes live
        std::vector<int> cuts{ -1, 0, 5, 15, 30, 60, 120, 300 };
        if (argc > 4) { // e.g. 60,120: those alone (the "off the fully settled window" lines then mean nothing)
            cuts.clear();
            for (const char* p = argv[4]; *p;) { cuts.push_back(atoi(p)); while (*p && *p != ',') ++p; if (*p) ++p; }
            full.surf.assign(W * W, 0);
            full.depth.assign(W * W, -1);
        }
        for (int cut : cuts) {
            gStudyTrace = true;
            gStudyLiveTicks = cut < 0 ? -1 : cut * 40;
            printf("== %s live after %s%d s\n", river, cut < 0 ? "full settle " : "", cut);
            double wallS = 0;
            auto s = Open(src, threads > 1 ? &js : nullptr, wallS);
            gStudyTrace = false;
            if (!s->window()) { printf("no window\n"); continue; }
            const Snap a = Take(*s);
            if (cut < 0) full = a;
            std::vector<double> move(W * W, 0);
            std::vector<uint8_t> wet(W * W, 0), box(W * W, 0);
            const Ledger l0 = s->ledger();
            const int boxes0 = s->window()->boxCount();
            long long massErr = 0;
            for (int t = 1; t <= 2400; ++t) {
                s->tick();
                if (t % 20) continue;
                massErr = std::max<long long>(massErr, std::llabs((long long)s->massErrorUm()));
                const Snap n = Take(*s);
                for (int q = 0; q < W * W; ++q) {
                    if (n.depth[q] < 0 || a.depth[q] < 0 || std::max(n.depth[q], a.depth[q]) <= kWet) continue;
                    wet[q] = 1;
                    move[q] = std::max(move[q], std::abs(n.surf[q] - a.surf[q]));
                    if (s->window()->boxAt(q % W, q / W) >= 0) box[q] = 1;
                }
            }
            const Snap b = Take(*s);
            const Ledger l1 = s->ledger();
            // a fall: a wet column within 2 of a step of the bed of 1 m or more between two wet columns
            std::vector<uint8_t> fall(W * W, 0);
            for (int j = 1; j < W; ++j)
                for (int i = 1; i < W; ++i)
                    for (int d : { 1, W }) {
                        const int q = j * W + i, p = q - d;
                        if (!wet[q] || !wet[p] || std::abs(s->window()->bedUm(i, j) - s->window()->bedUm(p % W, p / W)) < 1000000) continue;
                        for (int y = std::max(0, j - 2); y <= std::min(W - 1, j + 2); ++y)
                            for (int x = std::max(0, i - 2); x <= std::min(W - 1, i + 2); ++x) fall[y * W + x] = 1;
                    }
            Stat all, edge, falls, rest, near, off0, off60;
            int boxWet = 0;
            for (int j = 0; j < W; ++j)
                for (int i = 0; i < W; ++i) {
                    const int q = j * W + i;
                    boxWet += box[q];
                    if (!wet[q]) continue;
                    const bool e = i < 8 || j < 8 || i >= W - 8 || j >= W - 8;
                    all.add(move[q], i, j);
                    (e ? edge : fall[q] ? falls : rest).add(move[q], i, j);
                    if (std::hypot(s->originX() + i - src->head[0], s->originY() + j - src->head[1]) <= 48) near.add(move[q], i, j);
                }
            for (int j = 0; j < W; ++j)
                for (int i = 0; i < W; ++i) {
                    const int q = j * W + i;
                    if (a.depth[q] >= 0 && std::max(a.depth[q], full.depth[q]) > kWet) off0.add(std::abs(a.surf[q] - full.surf[q]), i, j);
                    if (b.depth[q] >= 0 && std::max(b.depth[q], full.depth[q]) > kWet) off60.add(std::abs(b.surf[q] - full.surf[q]), i, j);
                }
            printf("S0R %s cut %d: settled %.0f sim s, open wall %.1f s, volume %.0f -> %.0f m3 (%+.1f%%), source %.2f m3/s, in %.2f out %.2f m3/s, boxes %d -> %d (wet columns ever in a box %d), massErr max %lld\n",
                   river, cut, gStudyLiveTicks < 0 ? s->lastSettleTicks() / 40.0 : (double)cut, wallS, Volume(a), Volume(b), 100 * (Volume(b) / Volume(a) - 1), s->sourceRateMm3s() * 1e-9,
                   (l1.sourced - l0.sourced) * 1e-6 / 60, (l1.leftEdges - l0.leftEdges) * 1e-6 / 60, boxes0, s->window()->boxCount(), boxWet, massErr);
            printf("  surface change in 60 s after going live\n");
            all.print("all"); edge.print("edge"); falls.print("fall"); rest.print("rest"); near.print("near48");
            printf("  off the fully settled window: at go-live, after 60 s\n");
            off0.print("t0"); off60.print("t60");
        }
    }
}
