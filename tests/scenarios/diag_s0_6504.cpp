// (#6504) DIAG, never merged: S0 after a mine under real generated water breaks open. RAYLIBGAME_6504_SITES: comma list of
// deep,shallow,river,coast (default deep,shallow). RAYLIBGAME_6504_CASES: of control,roof1,mine (default roof1,mine).
#include "scenario.h"
#include "s0sites.h"
#include "s0source.h"
#include "s0spot.h"
#include "s0world.h"
#include "terraindeltas.h"
#include "voxel.h"
#include "worldtypes.h"
#include "weather.h"
#include "world.h"
#include "rivers.h"
#include "swe_tier.h"
#include "raymath.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <thread>
#include <vector>

namespace {

double gStart = 0.0; // wall-clock: the sandbox's limit

struct Pick {
    std::string kind, what;
    Vector3 dir{};
};

std::string Env(const char* n, const char* d) { const char* v = std::getenv(n); return v && *v ? v : d; }

Vector3 Offset(Vector3 d, float ex, float ny, float R) {
    const s0world::Anchor a = s0world::AnchorAt(Vector3Scale(d, R), R);
    return Vector3Normalize(Vector3Add(Vector3Scale(d, R), Vector3Add(Vector3Scale(a.east, ex), Vector3Scale(a.north, ny))));
}

bool PickLake(const PlanetField& f, float lo, float hi, Pick& out) {
    const RiverNetwork* net = f.rivers();
    for (int id = 0; id < net->lakeCount(); ++id) {
        const RiverNetwork::LakeInfo& L = net->lakeInfo(id);
        if (L.r < 20.0f || L.r > 90.0f || L.level < 3.0f || L.depth < lo) continue;
        const float step = std::max(3.0f, L.r / 12.0f);
        float best = 0.0f;
        Vector3 at{};
        for (float y = -L.r; y <= L.r; y += step)
            for (float x = -L.r; x <= L.r; x += step) {
                const Vector3 d = Offset(L.dir, x, y, f.radius);
                float level = 0, outside = 1;
                int got = -1;
                if (!net->lakeAt(d, level, outside, got) || got != id || outside > 0.0f) continue;
                const float depth = level - f.elevation(d, 0.0f);
                if (depth > best) best = depth, at = d;
            }
        if (best < lo || best > hi) continue;
        out.dir = at;
        char s[160];
        std::snprintf(s, sizeof s, "lake %d r %.0f level %.2f bakeDepth %.1f; groundDepth at site %.2f", id, L.r, L.level, L.depth, best);
        out.what = s;
        return true;
    }
    return false;
}

bool PickRiver(const PlanetField& f, Pick& out) {
    bool found = false;
    f.rivers()->forEachCentrePoint(20.0f, [&](Vector3 d, float level, float depth) {
        if (found || depth < 2.0f || depth > 8.0f || level < 8.0f) return;
        float l = 0;
        if (f.rivers()->lakeAt(d, l)) return;
        const float g = level - f.elevation(d, 0.0f);
        if (g < 1.5f || g > 8.0f) return;
        out.dir = d;
        char s[120];
        std::snprintf(s, sizeof s, "river level %.2f channel depth %.1f; groundDepth %.2f", level, depth, g);
        out.what = s;
        found = true;
    });
    return found;
}

bool PickCoast(const PlanetField& f, Pick& out) {
    const int n = 400000;
    for (int k = 0; k < n; ++k) {
        const float y = 1.0f - 2.0f * (k + 0.5f) / n, r = std::sqrt(1.0f - y * y), a = 2.39996323f * k;
        const Vector3 d{ r * std::cos(a), y, r * std::sin(a) };
        const float e = f.elevation(d, 0.0f);
        if (e > -5.0f || e < -14.0f) continue;
        float l = 0;
        if (f.rivers()->lakeAt(d, l)) continue;
        for (int q = 0; q < 8; ++q) {
            if (f.elevation(Offset(d, 40.0f * std::cos(q * 0.785398f), 40.0f * std::sin(q * 0.785398f), f.radius), 0.0f) < 1.0f) continue;
            out.dir = d;
            char s[80];
            std::snprintf(s, sizeof s, "coast, sea depth %.2f, land within 40 m", -e);
            out.what = s;
            return true;
        }
    }
    return false;
}

void Carve(Planetoid& a, s0world::World& w, Vector3 at, float radius) {
    TerrainDeltasBuilder b(a.edits ? *a.edits : TerrainDeltas{});
    TerrainEdit e{ at, radius, 0.0f };
    e.carve = true;
    b.apply(e, *a.field);
    a.edits = b.finish();
    w.TerrainEdited(a, at, radius);
}

// --- per-stage trace of the boxes (RAYLIBGAME_6504_TRACE=1)
int gTraceTick = -100000; // ticks since the dig
struct Trace {
    int64_t levelUm = 0;
    int hx = 0, hy = 0, sub = 0, lastTick = -100000;
    std::string Profile(const swe::Cells& c, int i, int j) const {
        std::string o;
        char b[200];
        int k = 0;
        const int n = c.nz();
        while (k < n) {
            const int kind = c.solid(i, j, k) ? 1 : c.fillUm(i, j, k) > 0 ? 2 : 0;
            int e = k;
            double sum = 0, over = 0, wlo = 0, whi = 0;
            while (e < n && (c.solid(i, j, e) ? 1 : c.fillUm(i, j, e) > 0 ? 2 : 0) == kind) {
                if (kind == 2) {
                    sum += c.fillUm(i, j, e) * 1e-6;
                    over = std::max(over, (c.fillUm(i, j, e) - c.openUm(i, j, e)) * 1e-6);
                    const double w = c.velE9(i, j, e, 2) * 1e-9;
                    wlo = std::min(wlo, w), whi = std::max(whi, w);
                }
                ++e;
            }
            if (kind == 1) std::snprintf(b, sizeof b, " rock[%d,%d)", k, e);
            else if (kind == 2) std::snprintf(b, sizeof b, " water[%d,%d) %.2fm over %.3f w %.1f..%.1f", k, e, sum, over, wlo, whi);
            else std::snprintf(b, sizeof b, " air[%d,%d)", k, e);
            o += b;
            k = e;
        }
        return o;
    }
    void operator()(const swe::Hybrid& h, const char* stage, int64_t arg) {
        if (gTraceTick < 0 || gTraceTick > std::atoi(Env("RAYLIBGAME_6504_TRACETO", "150").c_str())) return;
        if (gTraceTick != lastTick) lastTick = gTraceTick, sub = 0;
        if (std::string(stage) == "eval" && (gTraceTick == 8 || gTraceTick == 9 || gTraceTick == 20 || gTraceTick == 35 || gTraceTick == 47 || gTraceTick % 10 == 0)) {
            // per column round the hole: B boxed: water/max overfill, bed; D 2D: depth, bed, lid
            for (int y = -4; y <= 2; ++y) {
                std::string row;
                char b[120];
                for (int x = -2; x <= 8; x += 1) {
                    const int X = hx + x, Y = hy + y, bi = h.boxAt(X, Y);
                    if (bi < 0) {
                        const int32_t lid = h.g.lidUm(X, Y);
                        std::snprintf(b, sizeof b, " D%.1f/b%.0f%s", h.g.depthUm(X, Y) * 1e-6, h.bedUm(X, Y) * 1e-6, lid == swe::kNoLidUm ? "" : "/L");
                    } else {
                        const swe::Cells& c = *h.cells(bi);
                        double over = 0;
                        for (int k = 0; k < c.nz(); ++k)
                            if (!c.solid(X - h.boxX(bi), Y - h.boxY(bi), k))
                                over = std::max(over, (c.fillUm(X - h.boxX(bi), Y - h.boxY(bi), k) - c.openUm(X - h.boxX(bi), Y - h.boxY(bi), k)) * 1e-6);
                        std::snprintf(b, sizeof b, " B%.1f/o%.1f/b%.0f", h.columnWaterUm(X, Y) * 1e-6, over, h.bedUm(X, Y) * 1e-6);
                    }
                    row += b;
                }
                printf("D6504M +%d y%d:%s\n", gTraceTick, y, row.c_str());
            }
        }
        if (std::string(stage) == "box") ++sub;
        double stored = 0; // m3 held over capacity
        double maxTop = -1e9, maxW = 0, maxUV = 0, maxOver = 0, total = 0, vol1 = 0;
        int tx = -1, ty = -1, tb = -1, ox = -1, oy = -1, ob = -1, ok = 0, n1 = 0, wx = -1, wy = -1, wk = 0, wb = -1;
        for (int bi = 0; bi < h.boxCount(); ++bi) {
            const swe::Cells& c = *h.cells(bi);
            for (int j = 0; j < c.ny(); ++j)
                for (int i = 0; i < c.nx(); ++i) {
                    double top = -1e9;
                    for (int k = 0; k < c.nz(); ++k) {
                        if (c.solid(i, j, k)) continue;
                        const int64_t f = c.fillUm(i, j, k);
                        if (f <= 0) continue;
                        total += f * 1e-6;
                        const double z = (c.cellFloorUm(i, j, k) + std::min<int64_t>(f, c.openUm(i, j, k)) - levelUm) * 1e-6;
                        if (z > 1.0) vol1 += f * 1e-6;
                        const double over = (f - c.openUm(i, j, k)) * 1e-6;
                        if (over > 0) stored += over;
                        if (over > maxOver) maxOver = over, ox = h.boxX(bi) + i, oy = h.boxY(bi) + j, ok = k, ob = bi;
                        if (f < 100000) continue;
                        top = std::max(top, z);
                        const double w = std::abs(c.velE9(i, j, k, 2) * 1e-9);
                        if (w > maxW) maxW = w, wx = h.boxX(bi) + i, wy = h.boxY(bi) + j, wk = k, wb = bi;
                        for (int a = 0; a < 2; ++a) maxUV = std::max(maxUV, std::abs(c.velE9(i, j, k, a) * 1e-9));
                    }
                    if (top > 1.0) ++n1;
                    if (top > maxTop) maxTop = top, tx = h.boxX(bi) + i, ty = h.boxY(bi) + j, tb = bi;
                }
        }
        if (std::string(stage) == "grid" || std::string(stage) == "box") return;
        printf("D6504T +%d sub %d %s(%lld) boxes %d:", gTraceTick, sub, stage, (long long)arg, h.boxCount());
        for (int bi = 0; bi < h.boxCount(); ++bi) printf(" [%d,%d %dx%d]", h.boxX(bi) - hx, h.boxY(bi) - hy, h.cells(bi)->nx(), h.cells(bi)->ny());
        printf(" stored %.1f boxwater %.1f maxTopOverLevel %.2f at (%d,%d) cols>1m %d above %.1f; maxw %.1f at (%d,%d,k%d) maxuv %.1f maxoverfill %.3f at (%d,%d,k%d)\n",
               stored, total, maxTop, tx - hx, ty - hy, n1, vol1, maxW, wx - hx, wy - hy, wk, maxUV, maxOver, ox - hx, oy - hy, ok);
        const bool full = false;
        if (!full) return;
        auto col = [&](const char* tag, int x, int y) {
            const int bi = h.boxAt(x, y);
            if (bi < 0) {
                printf("D6504T   %s (%d,%d) 2D depth %.2f bed %.2f\n", tag, x - hx, y - hy, h.g.depthUm(x, y) * 1e-6, h.bedUm(x, y) * 1e-6);
                return;
            }
            printf("D6504T   %s (%d,%d) bed %.2f water %.2f:%s\n", tag, x - hx, y - hy, h.bedUm(x, y) * 1e-6, h.columnWaterUm(x, y) * 1e-6,
                   Profile(*h.cells(bi), x - h.boxX(bi), y - h.boxY(bi)).c_str());
        };
        col("hole", hx, hy);
        if (tx >= 0 && maxTop > 1.0) col("tallest", tx, ty);
        if (ox >= 0 && maxOver > 0.05) col("overfilled", ox, oy);
        if (wx >= 0 && maxW > 8.0) col("fastest-w", wx, wy);
        fflush(stdout);
    }
} gTrace;

// --- first-event finder (RAYLIBGAME_6504_FIND=1): after every stage, the first column over the lake level + 1 m and the first
// cell 0.5 m / 2 m over capacity; RAYLIBGAME_6504_FOCUS="x,y" (from the hole) with _FROM/_TO prints that column every stage.
struct Find {
    const s0sites::Site* site = nullptr;
    int hx = 0, hy = 0, W = 0, sub = 0, lastTick = -100000, fx = 0, fy = 0, from = 0, to = -1;
    bool focus = false, gotRise = false, gotO1 = false, gotO2 = false, gotSurf = false;
    int64_t levelUm = 0;
    struct Col { float sim = 0, cnt = 0, bed = 0; int8_t box = -1, lid = 0; };
    std::vector<Col> prevTick, prevStage, cur;
    std::vector<float> base; // surface over the level before the dig, at least 0
    std::string boxes;
    double held[2] = { 0, 0 }; // m over capacity now, in supported / unsupported cells
    double in[3] = { 0, 0, 0 }; // m of water moved into over-full cells this tick: sideways, vertical, port
    void start(const s0sites::Site& s, int x, int y, int w, int64_t level) {
        *this = Find{};
        site = &s, hx = x, hy = y, W = w, levelUm = level;
        if (const char* e = std::getenv("RAYLIBGAME_6504_FOCUS")) focus = std::sscanf(e, "%d,%d", &fx, &fy) == 2;
        from = std::atoi(Env("RAYLIBGAME_6504_FROM", "0").c_str()), to = std::atoi(Env("RAYLIBGAME_6504_TO", "60").c_str());
        snap(*s.window(), prevTick);
        prevStage = prevTick;
        for (const Col& c : prevTick) base.push_back(c.sim > 0.3f ? std::max(0.0f, c.bed + c.sim - (float)(level * 1e-6)) : 0.0f);
    }
    void snap(const swe::Hybrid& h, std::vector<Col>& o) const {
        o.assign((size_t)W * W, Col{});
        for (int y = 0; y < W; ++y)
            for (int x = 0; x < W; ++x) {
                Col& c = o[(size_t)y * W + x];
                c.sim = (float)(h.columnWaterUm(x, y) * 1e-6);
                c.cnt = (float)(site->countedUm(site->originX() + x, site->originY() + y) * 1e-6);
                c.bed = (float)(h.bedUm(x, y) * 1e-6);
                c.box = (int8_t)h.boxAt(x, y);
                c.lid = h.g.lidUm(x, y) != swe::kNoLidUm;
            }
    }
    std::string Desc(const Col& c) const {
        char b[160];
        std::snprintf(b, sizeof b, "sim %.2f counted %.2f floor %.2f surf-level %.2f box %d lid %d", c.sim, c.cnt, c.bed, c.bed + c.sim - levelUm * 1e-6, c.box, c.lid);
        return b;
    }
    // water into column (x, y) through each face in the last box substep, m (W E S N, the box floor)
    std::string Flux(const swe::Hybrid& h, int x, int y) const {
        const int bi = h.boxAt(x, y);
        if (bi < 0) return "2D";
        const swe::Cells& c = *h.cells(bi);
        const int i = x - h.boxX(bi), j = y - h.boxY(bi);
        double q[5] = { 0, 0, 0, 0, 0 };
        for (int k = 0; k < c.nz(); ++k) {
            q[0] += c.transferXUm(i, j, k) * 1e-6, q[1] -= c.transferXUm(i + 1, j, k) * 1e-6;
            q[2] += c.transferYUm(i, j, k) * 1e-6, q[3] -= c.transferYUm(i, j + 1, k) * 1e-6;
        }
        q[4] = c.transferZUm(i, j, 0) * 1e-6;
        char b[200];
        std::snprintf(b, sizeof b, "in W %.3f E %.3f S %.3f N %.3f floor %.3f (box i %d/%d j %d/%d)", q[0], q[1], q[2], q[3], q[4], i, c.nx(), j, c.ny());
        return b;
    }
    void Cell(const swe::Hybrid& h, int bi, int i, int j, int k, const char* tag, bool flux) const {
        const swe::Cells& c = *h.cells(bi);
        if (i < 0 || j < 0 || k < 0 || i >= c.nx() || j >= c.ny() || k >= c.nz()) {
            printf("D6504F     %s: outside the box\n", tag);
            return;
        }
        if (c.solid(i, j, k)) { printf("D6504F     %s: rock\n", tag); return; }
        printf("D6504F     %s (%d,%d,k%d): fill %.3f open %.3f sup %d v %.1f %.1f %.1f", tag, h.boxX(bi) + i - hx, h.boxY(bi) + j - hy, k, c.fillUm(i, j, k) * 1e-6,
               c.openUm(i, j, k) * 1e-6, (int)c.supported(i, j, k), c.velE9(i, j, k, 0) * 1e-9, c.velE9(i, j, k, 1) * 1e-9, c.velE9(i, j, k, 2) * 1e-9);
        if (flux)
            printf(" | into it: W %.3f E %.3f S %.3f N %.3f below %.3f above %.3f", c.transferXUm(i, j, k) * 1e-6, -c.transferXUm(i + 1, j, k) * 1e-6,
                   c.transferYUm(i, j, k) * 1e-6, -c.transferYUm(i, j + 1, k) * 1e-6, c.transferZUm(i, j, k) * 1e-6, -c.transferZUm(i, j, k + 1) * 1e-6);
        printf("\n");
    }
    void operator()(const swe::Hybrid& h, const char* stage, int64_t arg) {
        const std::string st = stage;
        if (gTraceTick < 0) return;
        if (gTraceTick != lastTick) lastTick = gTraceTick, sub = 0, in[0] = in[1] = in[2] = 0;
        if (st == "grid") ++sub;
        {
            std::string b;
            char t[80];
            for (int bi = 0; bi < h.boxCount(); ++bi) {
                std::snprintf(t, sizeof t, " [%d,%d %dx%d]", h.boxX(bi) - hx, h.boxY(bi) - hy, h.cells(bi)->nx(), h.cells(bi)->ny());
                b += t;
            }
            if (b != boxes) printf("D6504F +%d sub %d %s: boxes now%s\n", gTraceTick, sub, stage, b.c_str()), boxes = b;
        }
        snap(h, cur);
        if (focus && gTraceTick >= from && gTraceTick <= to) {
            const int x = hx + fx, y = hy + fy;
            printf("D6504C +%d sub %d %s(%lld): %s | %s\n", gTraceTick, sub, stage, (long long)arg, Desc(cur[(size_t)y * W + x]).c_str(),
                   st == "box" ? Flux(h, x, y).c_str() : "");
        }
        // the first column over the level
        if (!gotRise) {
            int bx = -1, by = -1, n = 0;
            float best = 1.0f;
            for (int y = 1; y < W - 1; ++y)
                for (int x = 1; x < W - 1; ++x) {
                    const Col& c = cur[(size_t)y * W + x];
                    const float ex = c.bed + c.sim - (float)(levelUm * 1e-6) - base[(size_t)y * W + x];
                    if (c.sim > 0.3f && ex > 1.0f && c.sim - prevTick[(size_t)y * W + x].sim > 0.2f) {
                        ++n;
                        if (ex > best) best = ex, bx = x, by = y;
                    }
                }
            if (n) {
                gotRise = true;
                const size_t q = (size_t)by * W + bx;
                printf("D6504F RISE +%d sub %d %s: %d columns, highest (%d,%d)\n", gTraceTick, sub, stage, n, bx - hx, by - hy);
                printf("D6504F   tick before: %s\n   D6504F   stage before: %s\n   D6504F   now: %s\n", Desc(prevTick[q]).c_str(), Desc(prevStage[q]).c_str(), Desc(cur[q]).c_str());
                if (st == "box") printf("D6504F   flux this substep: %s\n", Flux(h, bx, by).c_str());
                const int d[4][2] = { { -1, 0 }, { 1, 0 }, { 0, -1 }, { 0, 1 } };
                for (auto& o : d) {
                    const size_t r = (size_t)(by + o[1]) * W + bx + o[0];
                    printf("D6504F   nbr (%d,%d) before: %s / now: %s\n", o[0], o[1], Desc(prevTick[r]).c_str(), Desc(cur[r]).c_str());
                }
            }
        }
        // over-full cells
        double maxOver = 0;
        if (st == "settled") held[0] = held[1] = 0;
        int ob = -1, oi = 0, oj = 0, ok = 0;
        for (int bi = 0; bi < h.boxCount(); ++bi) {
            const swe::Cells& c = *h.cells(bi);
            for (int k = 0; k < c.nz(); ++k)
                for (int j = 0; j < c.ny(); ++j)
                    for (int i = 0; i < c.nx(); ++i) {
                        if (c.solid(i, j, k)) continue;
                        const double over = (c.fillUm(i, j, k) - c.openUm(i, j, k)) * 1e-6;
                        if (over > 0 && st == "settled") held[c.supported(i, j, k) ? 0 : 1] += over;
                        if (over > maxOver) maxOver = over, ob = bi, oi = i, oj = j, ok = k;
                        if (st == "box" && over > 0.5) {
                            const double t[6] = { c.transferXUm(i, j, k) * 1e-6, -c.transferXUm(i + 1, j, k) * 1e-6, c.transferYUm(i, j, k) * 1e-6,
                                                  -c.transferYUm(i, j + 1, k) * 1e-6, c.transferZUm(i, j, k) * 1e-6, -c.transferZUm(i, j, k + 1) * 1e-6 };
                            for (int f = 0; f < 6; ++f) {
                                if (t[f] <= 0) continue;
                                const bool edge = (f == 0 && i == 0) || (f == 1 && i == c.nx() - 1) || (f == 2 && j == 0) || (f == 3 && j == c.ny() - 1) || (f == 4 && k == 0);
                                in[edge ? 2 : f < 4 ? 0 : 1] += t[f];
                            }
                        }
                    }
        }
        auto dump = [&](const char* what) {
            printf("D6504F %s +%d sub %d %s(%lld): max over %.3f\n", what, gTraceTick, sub, stage, (long long)arg, maxOver);
            const bool fl = st == "box";
            Cell(h, ob, oi, oj, ok, "cell", fl);
            Cell(h, ob, oi - 1, oj, ok, "west", fl);
            Cell(h, ob, oi + 1, oj, ok, "east", fl);
            Cell(h, ob, oi, oj - 1, ok, "south", fl);
            Cell(h, ob, oi, oj + 1, ok, "north", fl);
            Cell(h, ob, oi, oj, ok - 1, "below", fl);
            Cell(h, ob, oi, oj, ok + 1, "above", fl);
            const int x = h.boxX(ob) + oi, y = h.boxY(ob) + oj;
            printf("D6504F     its column: tick before %s / now %s\n", Desc(prevTick[(size_t)y * W + x]).c_str(), Desc(cur[(size_t)y * W + x]).c_str());
        };
        if (!gotO1 && maxOver > 0.5) gotO1 = true, dump("OVER0.5");
        if (!gotO2 && maxOver > 2.0) gotO2 = true, dump("OVER2");
        if (st == "settled") {
            int n = 0;
            float best = -1e9f, cn = 0;
            for (size_t q = 0; q < cur.size(); ++q) {
                const Col& c = cur[q];
                const float ex = c.bed + c.sim - (float)(levelUm * 1e-6) - base[q];
                if (c.sim > 0.3f) best = std::max(best, ex), n += ex > 1.0f;
                cn += c.cnt;
            }
            if (gTraceTick <= 40 || gTraceTick % 5 == 0)
                printf("D6504F +%d end: substeps %d highest %.2f cols>1m %d counted %.1f maxover %.2f; into cells 0.5 m over (m): side %.2f vert %.2f port %.2f; held over cap: supported %.1f unsupported %.1f\n", gTraceTick, sub,
                       best, n, cn, maxOver, in[0], in[1], in[2], held[0], held[1]);
            prevTick = cur;
            fflush(stdout);
        }
        prevStage = cur;
    }
} gFind;

struct Run {
    s0world::World w{ s0world::PlanetMaker() };
    Planetoid a;
    const PlanetField& f;
    Vector3 player{};
    s0source::Region reg{};
    int kI = 0, kJ = 0, W = 0, tick = 0;
    double floorM = 0.0, level = 0.0, holeBed0 = 0.0, wet0 = 0.0;
    double stepS = 0.0, measureS = 0.0;
    std::vector<double> surf0; // by window column; -1e9: dry at the start
    double peak = -1e9, peakNear = -1e9, peakDepth = 0.0;
    int peakAt = 0, first1 = -1, last1 = -1, n1max = 0;
    // the drawn surface (s0surface: solver floor + simulated water; counted water only deepens it downwards)
    double vis = -1e9, visNow = -1e9;
    int visAt = 0, visFirst = -1, visLast = -1;
    std::string visInfo;
    std::string peakInfo, tag;

    Run(ScenarioCtx& c, const PlanetField& field, const Pick& p)
        : a("d6504", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, c.body->seed, field.radius), f(field) {
        a.field = std::shared_ptr<PlanetField>(std::shared_ptr<PlanetField>(), const_cast<PlanetField*>(&field));
        player = Vector3Scale(p.dir, f.radius + std::max(f.elevation(p.dir, 0.0f), 0.0f) + 20.0f);
        if (std::getenv("RAYLIBGAME_6504_GAMEVIEW")) { // the look scenario's camera: 80 m off on the lowest side, 110 m up
            const float level = f.elevation(p.dir, 0.0f) + 12.19f;
            Vector3 side = p.dir;
            float low = 1e9f;
            for (int q = 0; q < 16; ++q) {
                const Vector3 d = Offset(p.dir, 80.0f * std::cos(q * 0.3926991f), 80.0f * std::sin(q * 0.3926991f), f.radius);
                float h = 0.0f;
                for (int k = 1; k <= 4; ++k) h = std::max(h, f.elevation(Vector3Normalize(Vector3Lerp(p.dir, d, k * 0.25f)), 0.0f));
                if (h < low) low = h, side = d;
            }
            player = Vector3Scale(side, f.radius + std::max(level, low) + 110.0f);
            printf("D6504 gameview: player %.0f m from the site\n", f.radius * std::acos(std::clamp(Vector3DotProduct(p.dir, side), -1.0f, 1.0f)));
        }
    }
    void step() {
        const double t0 = GetTime(); // wall-clock: a metric
        w.Step(a, player, 0.025);
        w.Wait();
        stepS += GetTime() - t0; // wall-clock: a metric
        ++tick;
    }
    bool start(const Pick& p) {
        for (int n = 0; n < 200000 && !w.view().now; ++n) {
            w.Step(a, player, 0.0);
            w.Wait();
            std::this_thread::sleep_for(std::chrono::milliseconds(2));
        }
        if (!w.view().now) return false;
        reg = s0source::FitRegion(f, w.view().anchor.up, s0world::kPlanetRegion, s0world::kPlanetRegion);
        if (!s0source::ColumnOf(reg, p.dir, f.radius, kI, kJ)) return false;
        floorM = (double)w.view().floorRadius - f.radius;
        W = w.view().window;
        for (int n = 0; n < 40; ++n) step();
        return true;
    }
    // metres above sea level of the column's water surface (bed + water, rock between runs not counted); false: under 0.3 m
    bool surface(int i, int j, double& s, double& depth) const {
        int64_t um = 0, bed = 0;
        if (!w.site()->columnWater(i, j, um, bed)) return false;
        depth = um * 1e-6;
        s = floorM + (bed + um) * 1e-6;
        return depth > 0.3;
    }
    // drawn surface of window column (x, y), m above sea level; false: under 0.3 m of water
    bool drawn(int x, int y, double& z) const {
        const swe::Hybrid& h = *w.site()->window();
        const double sim = h.columnWaterUm(x, y) * 1e-6, cnt = w.site()->countedUm(w.site()->originX() + x, w.site()->originY() + y) * 1e-6;
        if (sim > 1.0) { // thinner: a film running down a slope
            z = floorM + h.bedUm(x, y) * 1e-6 + sim;
            return true;
        }
        int64_t um = 0, bed = 0;
        w.site()->columnWater(w.site()->originX() + x, w.site()->originY() + y, um, bed);
        z = floorM + bed * 1e-6 + cnt;
        return cnt > 1.0;
    }
    void baseline() {
        const int ox = w.site()->originX(), oy = w.site()->originY();
        surf0.assign((size_t)W * W, -1e9);
        for (int y = 0; y < W; ++y)
            for (int x = 0; x < W; ++x) {
                double s, d;
                if (surface(ox + x, oy + y, s, d)) surf0[(size_t)y * W + x] = s;
            }
        int64_t um = 0, bed = 0;
        w.site()->columnWater(kI, kJ, um, bed);
        holeBed0 = floorM + bed * 1e-6;
        level = floorM + (bed + um) * 1e-6;
    }
    std::string column(int i, int j) const {
        const s0sites::Site& s = *w.site();
        const swe::Hybrid& h = *s.window();
        const int x = i - s.originX(), y = j - s.originY();
        if (x < 1 || y < 1 || x >= W - 1 || y >= W - 1) return "outside window";
        int64_t um = 0, bed = 0;
        s.columnWater(i, j, um, bed);
        const swe::ColumnProbe p = h.probe(x, y);
        char b[600];
        std::snprintf(b, sizeof b,
                      "(%d,%d) from mine: solver floor %.2f true bed %.2f water(depth figure = simulated+counted) %.2f = sim %.2f + counted %.2f; probe run-from-bed %.2f hidden %d; boxAt %d; lid %.2f; surf %.2f; nbr water %.2f %.2f %.2f %.2f; spans",
                      i - kI, j - kJ, floorM + h.bedUm(x, y) * 1e-6, floorM + bed * 1e-6, um * 1e-6, h.columnWaterUm(x, y) * 1e-6, s.countedUm(i, j) * 1e-6, p.depthUm * 1e-6,
                      (int)p.hidden, h.boxAt(x, y), h.g.lidUm(x, y) == swe::kNoLidUm ? 9999.0 : floorM + h.g.lidUm(x, y) * 1e-6,
                      floorM + h.bedUm(x, y) * 1e-6 + h.columnWaterUm(x, y) * 1e-6, s.waterUm(i - 1, j) * 1e-6, s.waterUm(i + 1, j) * 1e-6, s.waterUm(i, j - 1) * 1e-6,
                      s.waterUm(i, j + 1) * 1e-6);
        std::string out = b;
        for (const swe::SolidSpan& q : h.terrain().spans(x, y)) {
            std::snprintf(b, sizeof b, " [%.2f %.2f]", floorM + q.z0Um * 1e-6, floorM + q.z1Um * 1e-6);
            out += b;
        }
        return out;
    }
    void measure(bool print) {
        const double m0 = GetTime(); // wall-clock: a metric
        const s0sites::Site& s = *w.site();
        const int ox = s.originX(), oy = s.originY();
        double best = -1e9, near = -1e9, deep = 0.0;
        int bi = kI, bj = kJ, n1 = 0;
        for (int y = 0; y < W; ++y)
            for (int x = 0; x < W; ++x) {
                double sf, d;
                if (!surface(ox + x, oy + y, sf, d)) continue;
                const double ex = sf - std::max(level, surf0[(size_t)y * W + x]);
                if (ex > best) best = ex, bi = ox + x, bj = oy + y, deep = d;
                if (std::max(std::abs(ox + x - kI), std::abs(oy + y - kJ)) <= 8) near = std::max(near, ex);
                if (ex > 1.0) ++n1;
            }
        {
            double v = -1e9;
            int vi = kI, vj = kJ;
            for (int y = 0; y < W; ++y)
                for (int x = 0; x < W; ++x) {
                    double z;
                    if (!drawn(x, y, z)) continue;
                    const double ex = z - std::max(level, surf0[(size_t)y * W + x]);
                    if (ex > v) v = ex, vi = ox + x, vj = oy + y;
                }
            visNow = v;
            if (v > 1.0) {
                if (visFirst < 0) visFirst = tick;
                visLast = tick;
            }
            if (v > vis) vis = v, visAt = tick, visInfo = column(vi, vj);
            if (print) printf("D6504 %s t %d DRAWN excess max %.2f at %s\n", tag.c_str(), tick, v, column(vi, vj).c_str());
        }
        measureS += GetTime() - m0; // wall-clock: a metric
        if (print) {
            // m3 over the window (1 m2 columns): simulated, counted, the counted part that sits under a floor over the true bed,
            // and what stands above the level where the floor was raised
            double sim = 0, cnt = 0, over = 0, above = 0;
            int nCnt = 0, nRaised = 0, nAbove = 0;
            const swe::Hybrid& h = *s.window();
            for (int y = 0; y < W; ++y)
                for (int x = 0; x < W; ++x) {
                    const double c = s.countedUm(ox + x, oy + y) * 1e-6, v = h.columnWaterUm(x, y) * 1e-6;
                    sim += v;
                    cnt += c;
                    if (c > 0) ++nCnt;
                    int64_t um = 0, bed = 0;
                    s.columnWater(ox + x, oy + y, um, bed);
                    const double fl = floorM + h.bedUm(x, y) * 1e-6, tb = floorM + bed * 1e-6;
                    if (c > 0 && fl > tb + 0.01) over += std::min(c, fl - tb), ++nRaised;
                    const double ex = tb + um * 1e-6 - std::max(level, surf0[(size_t)y * W + x]);
                    if (um > 300000 && ex > 1.0) above += std::min(um * 1e-6, ex), ++nAbove;
                }
            printf("D6504 %s t %d sums: sim %.1f counted %.1f (in %d cols; under a raised floor %.1f in %d) sim+counted %.1f; above level+1m: %.1f m3 in %d cols; wall step %.0f s measure %.0f s\n",
                   tag.c_str(), tick, sim, cnt, nCnt, over, nRaised, sim + cnt, above, nAbove, stepS, measureS);
        }
        if (best > 1.0) {
            if (first1 < 0) first1 = tick;
            last1 = tick;
        }
        n1max = std::max(n1max, n1);
        if (best > peak) peak = best, peakAt = tick, peakDepth = deep, peakInfo = column(bi, bj);
        peakNear = std::max(peakNear, near);
        if (!print) return;
        const s0sites::Ledger l = s.ledger();
        printf("D6504 %s t %d: excess max %.2f (near hole %.2f) cols>1m %d; gen %.1f src %.1f sunk %.1f left %.1f evap %.1f edits %.1f total %.1f massErr %lld rebuilds %d [m3]\n",
               tag.c_str(), tick, best, near, n1, l.generated * 1e-6, l.sourced * 1e-6, l.sunk * 1e-6, l.leftEdges * 1e-6, l.evaporated * 1e-6,
               l.edits * 1e-6, s.totalUm() * 1e-6, (long long)s.massErrorUm(), s.rebuilds());
        printf("D6504 %s t %d hole column %s\n", tag.c_str(), tick, column(kI, kJ).c_str());
        if (best > 1.0) printf("D6504 %s t %d tallest column %s\n", tag.c_str(), tick, column(bi, bj).c_str());
        fflush(stdout);
    }
};

// (#6504) DIAG checks: held over capacity per stage, and the surface the game draws (BoxColumn: the top supported cell, fill
// clipped to the cell)
struct Over {
    double last = 0;
    double d[6] = { 0, 0, 0, 0, 0, 0 }; // change of held water, m3: grid, box, eval, edit-before, edit-open, edit-done
    static double held(const swe::Hybrid& h) {
        double s = 0;
        for (int b = 0; b < h.boxCount(); ++b) {
            const swe::Cells& c = *h.cells(b);
            for (int k = 0; k < c.nz(); ++k)
                for (int j = 0; j < c.ny(); ++j)
                    for (int i = 0; i < c.nx(); ++i)
                        if (!c.solid(i, j, k)) s += std::max(0, c.fillUm(i, j, k) - c.openUm(i, j, k)) * 1e-6;
        }
        return s;
    }
    void operator()(const swe::Hybrid& h, const char* st) {
        const std::string s = st;
        const double now = held(h);
        const int n = s == "grid" ? 0 : s == "box" ? 1 : s == "eval" ? 2 : s == "edit-before-open" ? 3 : s == "edit-opened" ? 4 : s == "edit-done" ? 5
                      : s == "apply-settled" ? 6 : 7;
        if (n < 6) d[n] += now - last;
        else if (n == 7) settled += now - last;
        else applied += now - last;
        last = now;
    }
    double settled = 0, applied = 0;
} gOver;

struct Clip { double peak = -1e9; int at = 0, x = 0, y = 0, first = -1, lastT = -1, maxN = 0; double depth = 0; };

} // namespace
namespace {

void Case(ScenarioCtx& c, const PlanetField& f, const Pick& p, const std::string& cs) {
    const double t0 = GetTime(); // wall-clock: a metric
    auto r = std::make_unique<Run>(c, f, p);
    r->tag = p.kind + "/" + cs + "/seed" + std::to_string(c.body->seed);
    const char* tag = r->tag.c_str();
    if (!c.check(r->tag + ": window", r->start(p))) return;
    r->baseline();
    const double bed = r->holeBed0;
    auto at = [&](float depth, float ex) {
        const Vector3 d = Offset(s0source::ColumnDir(r->reg, r->kI, r->kJ, f.radius), ex, 0.0f, f.radius);
        return Vector3Scale(d, f.radius + (float)bed - depth);
    };
    printf("D6504 %s start: %s; player elev ground %.2f; floor %.2f layers %d (box top %.2f); window %d; site col bed %.2f level %.2f depth %.2f\n", tag,
           p.what.c_str(), f.elevation(p.dir, 0.0f), r->floorM, r->reg.layers, r->floorM + r->reg.layers, r->W, bed, r->level, r->level - bed);
    r->measure(true);
    // a sealed room under a 2 m roof first: nothing may move
    auto arm = [&](const s0sites::Site& site, int x, int y) {
        gFind.start(site, x, y, r->W, (int64_t)((r->level - r->floorM) * 1e6));
        gTraceTick = 0;
        swe::gDiag6504 = [](const swe::Hybrid& h, const char* st, int64_t arg) { gFind(h, st, arg); };
    };
    const bool find = std::getenv("RAYLIBGAME_6504_FIND") != nullptr;
    if (cs == "sealed") {
        if (find) arm(*r->w.site(), r->kI - r->w.site()->originX(), r->kJ - r->w.site()->originY());
        for (float ex : { 0.0f, 4.0f, 8.0f }) Carve(r->a, r->w, at(2.0f + 3.0f, ex), 3.0f);
        for (int t = 1; t <= std::atoi(Env("RAYLIBGAME_6504_TICKS", "200").c_str()); ++t) {
            gTraceTick = t;
            r->step();
        }
        swe::gDiag6504 = nullptr;
        gTraceTick = -100000;
        r->measure(true);
        return;
    }
    if (cs == "mine")
        for (float ex : { 0.0f, 4.0f, 8.0f }) Carve(r->a, r->w, at(2.0f + 3.0f, ex), 3.0f);
    for (int n = 0; n < 200 || (n < 800 && r->w.waitingBlocks() > 0); ++n) {
        r->step();
        if (n % 10 == 0) r->measure(false);
    }
    r->measure(true);
    printf("D6504 %s pre-dig peak excess %.2f\n", tag, r->peak);
    r->peak = r->peakNear = -1e9;
    r->first1 = r->last1 = -1;
    r->n1max = 0;
    r->vis = -1e9;
    r->visFirst = r->visLast = -1;
    const int digTick = r->tick;
    if (std::getenv("RAYLIBGAME_6504_TRACE")) {
        gTrace.hx = r->kI - r->w.site()->originX();
        gTrace.hy = r->kJ - r->w.site()->originY();
        gTrace.levelUm = (int64_t)((r->level - r->floorM) * 1e6);
        printf("D6504T hole window (%d,%d) level_um %lld\n", gTrace.hx, gTrace.hy, (long long)gTrace.levelUm);
        gTraceTick = 0;
        swe::gDiag6504 = [](const swe::Hybrid& h, const char* st, int64_t arg) { gTrace(h, st, arg); };
    }
    if (find) arm(*r->w.site(), r->kI - r->w.site()->originX(), r->kJ - r->w.site()->originY());
    if (cs == "roof1") Carve(r->a, r->w, at(1.0f + 2.5f, 0.0f), 2.5f); // #6504's case
    if (cs == "mine") Carve(r->a, r->w, at(1.0f, 0.0f), 2.0f);         // the roof broken open
    const int marks[] = { 1, 10, 50, 200, 500, 1000, 2000, 3000, 4000 };
    int m = 0;
    const int ticks = std::atoi(Env("RAYLIBGAME_6504_TICKS", "4000").c_str());
    const double budget = std::atof(Env("RAYLIBGAME_6504_WALL", "700").c_str());
    int t = 1;
    Clip cl;
    for (auto& a : swe::gOver6504) for (auto& v : a) v = 0;
    for (auto& a : swe::gHalf6504) for (auto& v : a) v = 0;
    gOver = Over{};
    gOver.last = Over::held(*r->w.site()->window());
    printf("D6504C %s held over cap before the dig %.1f m3\n", tag, gOver.last);
    swe::gDiag6504 = [](const swe::Hybrid& h, const char* st, int64_t) { gOver(h, st); };
    double cnt0 = 0;
    auto counted = [&] {
        const s0sites::Site& s = *r->w.site();
        double v = 0;
        for (int y = 0; y < r->W; ++y)
            for (int x = 0; x < r->W; ++x) v += s.countedUm(s.originX() + x, s.originY() + y) * 1e-6;
        return v;
    };
    cnt0 = counted();
    auto clip = [&](int tk) {
        const swe::Hybrid& h = *r->w.site()->window();
        int n1 = 0;
        for (int y = 0; y < r->W; ++y)
            for (int x = 0; x < r->W; ++x) {
                double depth = 0, surf = -1e9;
                const int bi = h.boxAt(x, y);
                if (bi < 0) {
                    depth = h.g.depthUm(x, y) * 1e-6;
                    surf = r->floorM + h.bedUm(x, y) * 1e-6 + depth;
                } else {
                    const swe::Cells& cc = *h.cells(bi);
                    const int i = x - h.boxX(bi), j = y - h.boxY(bi);
                    for (int k = 0; k < cc.nz(); ++k) {
                        if (cc.solid(i, j, k) || !cc.supported(i, j, k)) continue;
                        const double fill = std::max(0, std::min(cc.fillUm(i, j, k), cc.openUm(i, j, k))) * 1e-6;
                        if (fill <= 0) continue;
                        depth += fill;
                        surf = r->floorM + cc.cellFloorUm(i, j, k) * 1e-6 + fill;
                    }
                }
                if (depth <= 0.3) continue;
                const double ex = surf - std::max(r->level, r->surf0[(size_t)y * r->W + x]);
                if (ex > 1.0) ++n1;
                if (ex > cl.peak) cl.peak = ex, cl.at = tk, cl.x = x, cl.y = y, cl.depth = depth;
            }
        cl.maxN = std::max(cl.maxN, n1);
        if (n1 > 0) {
            if (cl.first < 0) cl.first = tk;
            cl.lastT = tk;
        }
    };
    auto dump = [&](int tk) {
        static const char* face[6] = { "sideX", "sideY", "fromAbove", "fromBelow", "sidePort", "downPort" };
        std::string a, b;
        double ta = 0, tb = 0;
        for (int n = 0; n < 6; ++n)
            for (int sp = 0; sp < 2; ++sp) {
                const double v = swe::gOver6504[n][sp].exchange(0) * 1e-6, w = swe::gHalf6504[n][sp].exchange(0) * 1e-6;
                ta += v, tb += w;
                char q[60];
                if (v >= 0.05) std::snprintf(q, sizeof q, " %s/%s %.1f", face[n], sp ? "sup" : "fall", v), a += q;
                if (w >= 0.05) std::snprintf(q, sizeof q, " %s/%s %.1f", face[n], sp ? "sup" : "fall", w), b += q;
            }
        const double cn = counted();
        double hs = 0;
        printf("D6504C %s to+%d: overcap-in %.1f [%s ] into>0.5over %.1f [%s ] dHeld grid %.1f box %.1f eval %.1f rebuild %.1f/%.1f/%.1f apply %.1f settle %.1f held %.1f dCounted %.1f counted %.1f\n",
               tag, tk, ta, a.c_str(), tb, b.c_str(), gOver.d[0], gOver.d[1], gOver.d[2], gOver.d[3], gOver.d[4], gOver.d[5], gOver.applied,
               gOver.settled, gOver.last, cn - cnt0, cn);
        (void)hs;
        cnt0 = cn;
        const double keep = gOver.last;
        gOver = Over{};
        gOver.last = keep;
    };
    for (; t <= ticks; ++t) {
        gTraceTick = t;
        r->step();
        if (t <= 100 ? t % 2 == 0 : t % 10 == 0) clip(t);
        if (t == 8 || t == 10 || t == 12 || t == 14 || t == 16 || t == 20 || t == 30 || t == 50 || t == 100 || t == 200 || t == 500 || t == 1000 || t == 2000 || t == 3000 || t == 4000) dump(t);
        const bool mark = m < 9 && t == marks[m];
        if (mark) ++m;
        const bool out = GetTime() - gStart > budget; // wall-clock: the sandbox kills a command at 900 s
        if (mark || out || t % 20 == 0 || t < 100 && t % 5 == 0) r->measure(mark || out);
        if (out) break;
    }
    t = std::min(t, ticks);
    swe::gDiag6504 = nullptr;
    {
        const s0sites::Site& site = *r->w.site();
        printf("D6504C RESULT-CLIP %s: peak %.2f m over level at +%d (column (%d,%d) from mine, drawn depth %.1f); >1m from +%d to +%d; max cols>1m %d; end of run +%d\n",
               tag, cl.peak, cl.at, cl.x + site.originX() - r->kI, cl.y + site.originY() - r->kJ, cl.depth, cl.first, cl.lastT, cl.maxN, std::min(t, ticks));
    }
    printf("D6504 RESULT %s: peak excess over level %.2f m at tick +%d (column depth %.2f), near hole %.2f; >1m from +%d to +%d of %d run; max cols >1m %d; wall %.0f s\n",
           tag, r->peak, r->peakAt - digTick, r->peakDepth, r->peakNear, r->first1 < 0 ? -1 : r->first1 - digTick,
           r->last1 < 0 ? -1 : r->last1 - digTick, t, r->n1max, GetTime() - t0); // wall-clock: a metric
    printf("D6504 %s peak column %s\n", tag, r->peakInfo.c_str());
    printf("D6504 RESULT-DRAWN %s: drawn surface peak %.2f m over level at +%d; >1m from +%d to +%d; at the end %.2f\n", tag, r->vis, r->visAt - digTick,
           r->visFirst < 0 ? -1 : r->visFirst - digTick, r->visLast < 0 ? -1 : r->visLast - digTick, r->visNow);
    printf("D6504 %s drawn peak column %s\n", tag, r->visInfo.c_str());
    fflush(stdout);
}

} // namespace

SCENARIO("diag/s0-6504") {
    s.tags = { "diag6504" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 3000.0;
    s.record = false;
    s.step("run", 2900.0, [](ScenarioCtx& c) {
        gStart = GetTime(); // wall-clock: the sandbox's limit
        const PlanetField& f = *c.field;
        const std::string sites = Env("RAYLIBGAME_6504_SITES", "deep,shallow"), cases = Env("RAYLIBGAME_6504_CASES", "roof1,mine");
        for (const std::string kind : { "deep", "shallow", "river", "coast" }) {
            if (sites.find(kind) == std::string::npos) continue;
            Pick p;
            p.kind = kind;
            const bool ok = kind == "deep"      ? PickLake(f, 10.0f, 30.0f, p)
                            : kind == "shallow" ? PickLake(f, 2.0f, 4.5f, p)
                            : kind == "river"   ? PickRiver(f, p)
                                                : PickCoast(f, p);
            if (!c.check(kind + ": a site", ok)) continue;
            for (const std::string cs : { "control", "sealed", "roof1", "mine" })
                if (cases.find(cs) != std::string::npos) Case(c, f, p, cs);
        }
        return true;
    });
}

// pictures of the deep lake's case in the real game
namespace {

Pick gLook;
double gLookStart = 0.0;

void Frame6504(ScenarioCtx& c, float back, float up) {
    const PlanetField& f = *c.field;
    const float g = f.elevation(gLook.dir, 0.0f), level = g + 12.19f;
    // the side with the lowest ground, the eye over it
    Vector3 side = gLook.dir;
    float low = 1e9f;
    for (int q = 0; q < 16; ++q) {
        const Vector3 d = Offset(gLook.dir, back * std::cos(q * 0.3926991f), back * std::sin(q * 0.3926991f), f.radius);
        float h = 0.0f;
        for (int k = 1; k <= 4; ++k) {
            const Vector3 m = Vector3Normalize(Vector3Lerp(gLook.dir, d, k * 0.25f));
            h = std::max(h, f.elevation(m, 0.0f));
        }
        if (h < low) low = h, side = d;
    }
    c.camera(Vector3Scale(side, f.radius + std::max(level, low) + up), Vector3Scale(gLook.dir, f.radius + level + 15.0f), side);
    const Vector3 ahead = Vector3Normalize(Vector3Subtract(gLook.dir, side));
    c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(side, 0.7f), Vector3Scale(ahead, -0.5f))));
    Weather_Force((int)WeatherKind::Clear);
}

void Shot6504(ScenarioDef& s, const char* name, float back, float up, double wait) {
    s.step(name, 900.0, [name, back, up, wait](ScenarioCtx& c) {
        if (c.frame < 2 || gLookStart < 0) gLookStart = c.t;
        Frame6504(c, back, up);
        c.waitingFor("the view");
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now || c.t - gLookStart < wait || !WorldIdle()) return false;
        const float R = c.field->radius, g = c.field->elevation(gLook.dir, 0.0f);
        s0spot::Sample q;
        const float floorM = w->view().floorRadius - R;
        for (float z = 100.0f; z > -12.0f; z -= 1.0f)
            if (s0world::Query(*c.body, Vector3Scale(gLook.dir, R + g + z), q) && q.underwater) {
                c.note(TextFormat("D6504LOOK %s: water at the hole up to %.1f m over the old bed; surface %.2f", name, z, floorM + q.surfM));
                break;
            }
        s0world::Wait();
        if (const s0sites::Site* site = w->site(); site && site->window()) {
            const swe::Hybrid& h = *site->window();
            const int W = w->view().window;
            const double level = g + 12.19;
            double best = -1e9, depth = 0.0, at = 0.0;
            int n = 0;
            for (int y = 0; y < W; ++y)
                for (int x = 0; x < W; ++x) {
                    const double sim = h.columnWaterUm(x, y) * 1e-6, ex = floorM + h.bedUm(x, y) * 1e-6 + sim - level;
                    if (sim <= 1.0) continue;
                    if (ex > 1.0) ++n;
                    if (ex > best) best = ex, depth = sim, at = floorM + h.bedUm(x, y) * 1e-6;
                }
            c.note(TextFormat("D6504LOOK %s: window drawn excess max %.2f m (sim %.2f on floor %.2f), cols>1m %d, level %.2f, ledger total %.0f m3 rebuilds %d",
                              name, best, depth, at, n, level, site->totalUm() * 1e-6, site->rebuilds()));
        }
        c.shot(name, 100.0);
        Image img = LoadImageFromScreen();
        ExportImage(img, TextFormat("diag6504_%s.png", name));
        UnloadImage(img);
        gLookStart = -1;
        return true;
    });
}

} // namespace

SCENARIO("diag/s0-6504-look") {
    s.tags = { "diag6504look" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    s.timeout = 2800.0;
    s.needsRender = true;
    s.record = false;
    s.step("site", 100.0, [](ScenarioCtx& c) {
        gLookStart = -1;
        return c.check("a site", PickLake(*c.field, 10.0f, 30.0f, gLook), gLook.what);
    });
    Shot6504(s, "before", 80.0f, 110.0f, 15.0);
    s.step("dig", 60.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const float bed = f.elevation(gLook.dir, 0.0f);
        ApplyTerrainEdit(*c.body, TerrainEdit{ Vector3Scale(gLook.dir, f.radius + bed - 3.5f), 2.5f, -1.0f, true }, EditCause::Test);
        return true;
    });
    Shot6504(s, "after3s", 80.0f, 110.0f, 3.0);
    Shot6504(s, "after20s", 80.0f, 110.0f, 17.0);
    Shot6504(s, "after60s_side", 140.0f, 40.0f, 40.0);
}
