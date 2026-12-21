// (#4176) S0 seam scenes E-H and the scene harness with image output (headless; unit-test build only).
//
// Scenes (the 2D grid of swe.h and a 3D box of swe3d.h joined by Coupled):
//   E  a river runs off a ledge: the fall is 3D cells, the pool below is shallow water (lateral seams up and down)
//   F  a river breaks into a cave: a sinkhole in its bed drops into a sealed chamber; once full, the river flows on
//   G  a two-storey flood: a 2D flood rises round a building (3D: door, stairwell, upper windows) and fills it
//   H  a U-bend under a rock wall joins two 2D pools at different levels; they meet at the level the volume allows
// Every scene checks exact mass and the seam ledger at every substep, the step at the seam (2D surface vs the 3D
// volume level, or the head of a capped cell, in the boundary column, where both are wet), and its own physics.
// The gate (S0: no visible step) is the time-averaged step under 1 cm over a documented window per scene: a seiche
// or slosh running through the seam averages out, a standing offset does not; the instantaneous step is reported and
// only bounded. The level on the 3D side is the column's water volume over its footprint, as the 2D depth is (cells
// under a flowing surface slab run a few mm underfilled within the suction limit, and the slab's top then reads
// 5-10 mm above the column's water); the top-cell surface step is printed beside it. SweScenes.HashesOneFourEight
// runs E-H on 1, 4 and 8 threads.
//
// Images: set SWE_PROTO_DIR=<dir> (e.g. Z:/claude-media/notes/water/swe-proto) and every scene writes a PNG every
// 0.5 s of sim time to <dir>/<scene>/ (top view: bed relief, water depth and speed, flow arrows every 2 m, the box
// footprint showing its top water; below it the side view of the box's middle row) plus contact.png (16 frames).
// Scenes A-D (seed 42's reach from the planet field) need the game's terrain and belong in a game-side bench; the
// harness here takes any Grid/Cells pair.

#include "swe_scenes.h"

#include <algorithm>

namespace swe {
namespace {
Config Cfg2(int nx, int ny) {
    Config c;
    c.nx = nx; c.ny = ny; c.cellMm = 1000;
    return c;
}
Config3 Cfg3(int nx, int ny, int nz) {
    Config3 c;
    c.nx = nx; c.ny = ny; c.nz = nz; c.cellMm = 1000;
    return c;
}
void BlockOut(Grid& g, int ox, int oy, int nx, int ny) {
    for (int j = oy; j < oy + ny; ++j)
        for (int i = ox; i < ox + nx; ++i) g.setBedUm(i, j, 100000000);
}
} // namespace

static std::unique_ptr<SceneRig> MakeSceneE() {
    Config c2 = Cfg2(60, 12);
    c2.edge[East] = Edge::ManningOutflow; c2.edgeSlopeE6[East] = 1000;
    auto sc = std::make_unique<SceneRig>("E-waterfall", c2, Cfg3(8, 12, 14), 20, 0, 240);
    for (int j = 0; j < 12; ++j)
        for (int i = 0; i < 60; ++i) sc->g.setBedUm(i, j, i < 20 ? 10000000 : i >= 54 ? 1000000 : 0); // a sill holds the pool
    BlockOut(sc->g, 20, 0, 8, 12);
    for (int j = 0; j < 12; ++j)
        for (int i = 0; i < 3; ++i)
            for (int k = 0; k < 10; ++k) sc->c.setSolid(i, j, k, true);
    sc->s.autoPorts(true, false);
    sc->g.fillToLevelUm(1400000);                                // the pool up to its sill's normal flow depth
    for (int j = 0; j < 12; ++j) sc->g.setSourceMm3s(0, j, 250000000); // 3 m^3/s over the river's width
    return sc;
}

static std::unique_ptr<SceneRig> MakeSceneF() {
    Config c2 = Cfg2(70, 8);
    c2.edge[East] = Edge::ManningOutflow; c2.edgeSlopeE6[East] = 1000;
    auto sc = std::make_unique<SceneRig>("F-river-into-cave", c2, Cfg3(10, 8, 6), 25, 0, 960);
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 70; ++i) sc->g.setBedUm(i, j, 3000000);
    BlockOut(sc->g, 25, 0, 10, 8);
    Cells& c = sc->c;
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 10; ++i)
            for (int k = 0; k < 3; ++k) {
                bool chamber = i >= 1 && i <= 8 && j >= 1 && j <= 6 && k <= 1;
                bool hole = (i == 2 || i == 3) && (j == 3 || j == 4) && k == 2;
                if (!chamber && !hole) c.setSolid(i, j, k, true);
            }
    sc->s.autoPorts(true, false);
    for (int j = 0; j < 8; ++j) sc->g.setSourceMm3s(0, j, 125000000); // 1 m^3/s
    return sc;
}

static std::unique_ptr<SceneRig> MakeSceneG() {
    auto sc = std::make_unique<SceneRig>("G-two-storey-flood", Cfg2(40, 30), Cfg3(10, 10, 8), 15, 10, 400);
    BlockOut(sc->g, 15, 10, 10, 10);
    Cells& c = sc->c;
    for (int k = 0; k < 8; ++k)
        for (int j = 0; j < 10; ++j)
            for (int i = 0; i < 10; ++i) {
                bool wall = i == 0 || i == 9 || j == 0 || j == 9;
                bool door = i == 0 && (j == 4 || j == 5) && k <= 1;
                bool window = i == 9 && (j == 3 || j == 6) && (k == 4 || k == 5);
                bool slab = k == 3 && !((i == 6 || i == 7) && (j == 6 || j == 7));
                if ((wall && !door && !window) || slab || k == 7) c.setSolid(i, j, k, true);
            }
    sc->s.autoPorts(true, false);
    for (int j = 13; j < 18; ++j) sc->g.setSourceMm3s(1, j, 6000000000ll); // 30 m^3/s at the west edge
    return sc;
}

static std::unique_ptr<SceneRig> MakeSceneH() {
    auto sc = std::make_unique<SceneRig>("H-u-bend", Cfg2(40, 8), Cfg3(10, 8, 6), 15, 0, 300);
    BlockOut(sc->g, 15, 0, 10, 8);
    for (int j = 0; j < 8; ++j)
        for (int i = 2; i < 8; ++i)
            for (int k = 1; k < 6; ++k) sc->c.setSolid(i, j, k, true);
    sc->s.autoPorts(true, false);
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 40; ++i) {
            if (i >= 15 && i < 25) continue;
            sc->g.setDepthUm(i, j, i < 15 ? 4000000 : 1000000);
        }
    for (int j = 0; j < 8; ++j)                                  // the box: open columns at the pools' levels, tunnel full
        for (int i = 0; i < 10; ++i)
            for (int k = 0; k < 6; ++k) {
                if (sc->c.solid(i, j, k)) continue;
                int64_t lvl = i < 2 ? 4000000 : 1000000, z = sc->c.floorUm(k);
                sc->c.setFillUm(i, j, k, (int32_t)std::clamp<int64_t>(lvl - z, 0, sc->c.capUm()));
            }
    return sc;
}

std::unique_ptr<SceneRig> MakeScene(char id) {
    switch (id) {
    case 'E': return MakeSceneE();
    case 'F': return MakeSceneF();
    case 'G': return MakeSceneG();
    case 'H': return MakeSceneH();
    default: return nullptr;
    }
}

void SceneEvents(SceneRig& sc, char id, int tick) {
    if (id == 'G' && tick == 200 * 40)
        for (int j = 13; j < 18; ++j) sc.g.setSourceMm3s(1, j, 0); // stop at ~5.2 m and let it settle
}

// ---- (#4176 l) automatic boxes ----
namespace {
TierConfig AutoTiers(int tile = 8) {
    TierConfig t;
    t.tileSize = tile;
    return t;
}
Config AutoCfg2(int nx, int ny, int tile = 8) {
    Config c = Cfg2(nx, ny);
    c.tileSize = tile;                                              // the grid's sleep tile = the mask's tile (exact either way)
    return c;
}
} // namespace

static std::unique_ptr<Hybrid> AutoE() {                         // the river's rock to x 22 (the hand box's ledge), drop at 23
    Config c2 = AutoCfg2(60, 12);
    c2.edge[East] = Edge::ManningOutflow; c2.edgeSlopeE6[East] = 1000;
    Terrain3 t(60, 12, 14);
    for (int j = 0; j < 12; ++j)
        for (int i = 0; i < 60; ++i)
            for (int k = 0; k < (i < 23 ? 10 : i >= 54 ? 1 : 0); ++k) t.set(i, j, k, true);
    auto h = std::make_unique<Hybrid>(c2, Cfg3(1, 1, 1), t, AutoTiers());
    for (int j = 0; j < 12; ++j)
        for (int i = 0; i < 60; ++i) h->setDepthUm(i, j, (int32_t)std::max<int64_t>(0, 1400000 - h->bedUm(i, j)));
    for (int j = 0; j < 12; ++j) h->setSourceMm3s(0, j, 250000000);
    h->evaluate();
    return h;
}

static std::unique_ptr<Hybrid> AutoG() {                         // the building of MakeSceneG at x 15..24, y 10..19
    Terrain3 t(40, 30, 8);
    for (int k = 0; k < 8; ++k)
        for (int j = 0; j < 10; ++j)
            for (int i = 0; i < 10; ++i) {
                bool wall = i == 0 || i == 9 || j == 0 || j == 9;
                bool door = i == 0 && (j == 4 || j == 5) && k <= 1;
                bool window = i == 9 && (j == 3 || j == 6) && (k == 4 || k == 5);
                bool slab = k == 3 && !((i == 6 || i == 7) && (j == 6 || j == 7));
                if ((wall && !door && !window) || slab || k == 7) t.set(15 + i, 10 + j, k, true);
            }
    // 4 x 4 tiles: with 8 the door tile's halo reached the 30 m^3/s bed source at x 1, which then poured into a full
    // bottom cell under 5 m of water (overfill jets, airborne water, K1) and kept the whole floodplain 3D
    auto h = std::make_unique<Hybrid>(AutoCfg2(40, 30, 4), Cfg3(1, 1, 1), t, AutoTiers(4));
    for (int j = 13; j < 18; ++j) h->setSourceMm3s(1, j, 6000000000ll);
    h->evaluate();
    return h;
}

static std::unique_ptr<Hybrid> AutoH() {                         // the rock wall of MakeSceneH over x 17..22, tunnel at 0-1 m
    Terrain3 t(40, 8, 6);
    for (int j = 0; j < 8; ++j)
        for (int i = 17; i < 23; ++i)
            for (int k = 1; k < 6; ++k) t.set(i, j, k, true);
    auto h = std::make_unique<Hybrid>(AutoCfg2(40, 8), Cfg3(1, 1, 1), t, AutoTiers());
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 40; ++i) h->setDepthUm(i, j, i < 17 ? 4000000 : 1000000); // the tunnel full
    h->evaluate();
    return h;
}

std::unique_ptr<Hybrid> MakeAutoScene(char id) {
    switch (id) {
    case 'E': return AutoE();
    case 'G': return AutoG();
    case 'H': return AutoH();
    default: return nullptr;
    }
}

void AutoSceneEvents(Hybrid& h, char id, int tick) {
    if (id == 'G' && tick == 200 * 40)
        for (int j = 13; j < 18; ++j) h.setSourceMm3s(1, j, 0);
}

} // namespace swe

#ifdef RAYLIBGAME_UNIT_TESTS
#include "swe3d.h"
#include "jobsystem.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

namespace {
using namespace swe;

// ---- A minimal PNG writer (stored deflate blocks: no compression, no dependencies) ----
struct Image {
    int w = 0, h = 0;
    std::vector<uint8_t> rgb;
    Image(int w_, int h_) : w(w_), h(h_), rgb((size_t)w_ * h_ * 3, 0) {}
    void set(int x, int y, uint32_t c) {
        if (x < 0 || y < 0 || x >= w || y >= h) return;
        uint8_t* p = &rgb[((size_t)y * w + x) * 3];
        p[0] = (uint8_t)(c >> 16); p[1] = (uint8_t)(c >> 8); p[2] = (uint8_t)c;
    }
    void rect(int x, int y, int rw, int rh, uint32_t c) {
        for (int b = 0; b < rh; ++b) for (int a = 0; a < rw; ++a) set(x + a, y + b, c);
    }
    void line(int x0, int y0, int x1, int y1, uint32_t c) {
        int dx = std::abs(x1 - x0), dy = -std::abs(y1 - y0), sx = x0 < x1 ? 1 : -1, sy = y0 < y1 ? 1 : -1, e = dx + dy;
        for (;;) {
            set(x0, y0, c);
            if (x0 == x1 && y0 == y1) break;
            int e2 = 2 * e;
            if (e2 >= dy) { e += dy; x0 += sx; }
            if (e2 <= dx) { e += dx; y0 += sy; }
        }
    }
    void blit(const Image& o, int x, int y) {
        for (int b = 0; b < o.h; ++b)
            for (int a = 0; a < o.w; ++a) {
                const uint8_t* p = &o.rgb[((size_t)b * o.w + a) * 3];
                set(x + a, y + b, (uint32_t)p[0] << 16 | (uint32_t)p[1] << 8 | p[2]);
            }
    }
};

uint32_t Crc32(const uint8_t* d, size_t n, uint32_t c = 0) {
    c = ~c;
    for (size_t i = 0; i < n; ++i) {
        c ^= d[i];
        for (int k = 0; k < 8; ++k) c = (c >> 1) ^ (0xEDB88320u & (0u - (c & 1)));
    }
    return ~c;
}

bool WritePng(const std::string& path, const Image& im) {
    std::vector<uint8_t> raw;                                  // filter byte 0 + the row
    for (int y = 0; y < im.h; ++y) {
        raw.push_back(0);
        raw.insert(raw.end(), im.rgb.begin() + (size_t)y * im.w * 3, im.rgb.begin() + (size_t)(y + 1) * im.w * 3);
    }
    std::vector<uint8_t> z = { 0x78, 0x01 };
    for (size_t o = 0; o < raw.size() || o == 0;) {
        size_t n = std::min<size_t>(65535, raw.size() - o);
        bool last = o + n >= raw.size();
        z.push_back(last ? 1 : 0);
        z.push_back((uint8_t)n); z.push_back((uint8_t)(n >> 8));
        z.push_back((uint8_t)~n); z.push_back((uint8_t)(~n >> 8));
        z.insert(z.end(), raw.begin() + o, raw.begin() + o + n);
        o += n;
        if (last) break;
    }
    uint32_t a = 1, b = 0;
    for (uint8_t v : raw) { a = (a + v) % 65521; b = (b + a) % 65521; }
    uint32_t ad = b << 16 | a;
    for (int s = 24; s >= 0; s -= 8) z.push_back((uint8_t)(ad >> s));
    FILE* fp = std::fopen(path.c_str(), "wb");
    if (!fp) return false;
    auto be32 = [&](uint32_t v) { uint8_t q[4] = { (uint8_t)(v >> 24), (uint8_t)(v >> 16), (uint8_t)(v >> 8), (uint8_t)v }; std::fwrite(q, 1, 4, fp); };
    auto chunk = [&](const char* type, const std::vector<uint8_t>& data) {
        be32((uint32_t)data.size());
        std::vector<uint8_t> td(type, type + 4);
        td.insert(td.end(), data.begin(), data.end());
        std::fwrite(td.data(), 1, td.size(), fp);
        be32(Crc32(td.data(), td.size()));
    };
    static const uint8_t sig[8] = { 137, 80, 78, 71, 13, 10, 26, 10 };
    std::fwrite(sig, 1, 8, fp);
    std::vector<uint8_t> ihdr = { (uint8_t)(im.w >> 24), (uint8_t)(im.w >> 16), (uint8_t)(im.w >> 8), (uint8_t)im.w,
                                  (uint8_t)(im.h >> 24), (uint8_t)(im.h >> 16), (uint8_t)(im.h >> 8), (uint8_t)im.h,
                                  8, 2, 0, 0, 0 };
    chunk("IHDR", ihdr);
    chunk("IDAT", z);
    chunk("IEND", {});
    std::fclose(fp);
    return true;
}

uint32_t Rgb(double r, double g, double b) {
    auto c = [](double v) { return (uint32_t)std::lround(std::clamp(v, 0.0, 1.0) * 255); };
    return c(r) << 16 | c(g) << 8 | c(b);
}
// water colour: deeper is darker blue, faster tends to white-yellow (speed / 6 m/s saturates)
uint32_t WaterRgb(double depthM, double speedMs) {
    double d = std::clamp(depthM / 4.0, 0.0, 1.0), s = std::clamp(speedMs / 6.0, 0.0, 1.0);
    double r = 0.15 * (1 - d) + 0.9 * s, g = 0.45 * (1 - d) + 0.25 + 0.6 * s, b = 0.95 - 0.35 * d + 0.05 * s;
    return Rgb(r, g, b);
}
uint32_t BedRgb(double bedM) { double t = std::clamp(bedM / 15.0, 0.0, 1.0); return Rgb(0.35 + 0.4 * t, 0.3 + 0.35 * t, 0.2 + 0.25 * t); }
constexpr uint32_t kRock = 0x4a3a2c, kAir = 0xd8e4ec;

// ---- The scene harness ----
struct Scene {
    std::unique_ptr<SceneRig> rig; // the set-up (swe_scenes.h, shared with the game's debug view)
    std::string ownName;           // (pass l) a view of an automatic box (Hybrid) has no rig
    std::string& name;
    Grid& g;
    Cells& c;
    Coupled& s;
    int ox, oy;
    explicit Scene(std::unique_ptr<SceneRig> r)
        : rig(std::move(r)), name(rig->name), g(rig->g), c(rig->c), s(rig->s), ox(rig->ox), oy(rig->oy) {}
    Scene(const char* n, Grid& g_, Cells& c_, Coupled& s_, int ox_, int oy_)
        : ownName(n), name(ownName), g(g_), c(c_), s(s_), ox(ox_), oy(oy_) {}
    // metrics over the run
    int64_t worstLedger = 0;
    int64_t worstStepUm = 0;     // the instantaneous seam step, worst over the measured window (slosh included)
    // the time-averaged step: per seam pair, the sum of (eta2D - level3D) over the ticks of the window it was valid in
    std::vector<int64_t> stepSum;
    std::vector<int> stepN;
    int stepTicks = 0;
    std::vector<int64_t> surfSum;   // the same with the top cell's surface (BoxLevel) as level3D: reported, not gated
    std::vector<int> surfN;
};

// The box's own surface in column (i, j): the top of its highest supported water, or the head of a full cell under
// rock (a capped tunnel's pressure level). -1 when the column holds no supported water.
int64_t BoxLevel(const Cells& c, int i, int j) {
    for (int k = c.nz() - 1; k >= 0; --k) {
        if (c.solid(i, j, k) || c.fillUm(i, j, k) == 0) continue;
        if (!c.supported(i, j, k)) continue;
        if (c.fillUm(i, j, k) >= c.capUm() && (k + 1 >= c.nz() || c.solid(i, j, k + 1))) return c.headUm(i, j, k);
        return c.floorUm(k) + std::min(c.fillUm(i, j, k), c.capUm());
    }
    return -1;
}

// The box's volume level in column (i, j), the 3D counterpart of the 2D surface (bed + depth, a volume per
// footprint): the floor of the supported stack under the top supported water plus the water it holds (each cell's
// min(f, cap): overfill is pressure, not level). A capped full cell reads its head, as BoxLevel. It differs from
// BoxLevel where a cell under the surface slab is underfilled (within the suction limit, as in flowing water): the
// slab's top then floats above the column's water by the missing volume. -1 when no supported water.
int64_t BoxVolumeLevel(const Cells& c, int i, int j) {
    for (int k = c.nz() - 1; k >= 0; --k) {
        if (c.solid(i, j, k) || c.fillUm(i, j, k) == 0) continue;
        if (!c.supported(i, j, k)) continue;
        if (c.fillUm(i, j, k) >= c.capUm() && (k + 1 >= c.nz() || c.solid(i, j, k + 1))) return c.headUm(i, j, k);
        int64_t sum = 0;
        int b = k;
        for (; b >= 0 && !c.solid(i, j, b) && c.supported(i, j, b) && c.fillUm(i, j, b) > 0; --b)
            sum += std::min(c.fillUm(i, j, b), c.capUm());
        return c.floorUm(b + 1) + sum;
    }
    return -1;
}

// The step at the lateral seam: for each boundary column of the box next to a 2D column, eta2D - level3D where
// both are wet and the 2D surface is above the box cell's floor at that level (the water can see across). level3D is
// BoxVolumeLevel (volume per footprint on both sides), or BoxLevel (the top cell's surface) with surface = true.
// perPair(index, diff) is called for every valid pair (index: the pair's fixed position in the walk); returns the
// largest |diff| (the instantaneous step).
template <class F> int64_t SeamPairs(const Scene& sc, F&& perPair, bool surface = false) {
    const Grid& g = sc.g;
    const Cells& c = sc.c;
    const int64_t wet = g.config().wetEpsUm * 10;              // 1 cm: thinner 2D water is a film, not a surface
    int64_t worst = 0;
    int idx = 0;
    auto pair = [&](int i3, int j3, int i2, int j2) {
        const int q = idx++;
        if (i2 < 0 || j2 < 0 || i2 >= g.nx() || j2 >= g.ny() || g.depthUm(i2, j2) < wet) return;
        int64_t l3 = surface ? BoxLevel(c, i3, j3) : BoxVolumeLevel(c, i3, j3);
        if (l3 < 0) return;
        int64_t e2 = g.surfaceUm(i2, j2);
        // the 2D surface must be within an open box cell of that column (not against rock)
        int k = (int)((e2 - c.config().originZUm) / c.capUm());
        if (k < 0 || k >= c.nz() || c.solid(i3, j3, k)) return;
        worst = std::max<int64_t>(worst, std::llabs(e2 - l3));
        perPair(q, e2 - l3);
    };
    for (int j = 0; j < c.ny(); ++j) { pair(0, j, sc.ox - 1, sc.oy + j); pair(c.nx() - 1, j, sc.ox + c.nx(), sc.oy + j); }
    for (int i = 0; i < c.nx(); ++i) { pair(i, 0, sc.ox + i, sc.oy - 1); pair(i, c.ny() - 1, sc.ox + i, sc.oy + c.ny()); }
    return worst;
}

// One tick of the step measurement: the instantaneous worst and the per-pair sums for the time average.
void MeasureStep(Scene& sc) {
    const size_t pairs = 2 * (size_t)(sc.c.nx() + sc.c.ny());
    if (sc.stepSum.size() != pairs) {
        sc.stepSum.assign(pairs, 0); sc.stepN.assign(pairs, 0); sc.surfSum.assign(pairs, 0); sc.surfN.assign(pairs, 0);
    }
    ++sc.stepTicks;
    sc.worstStepUm = std::max(sc.worstStepUm, SeamPairs(sc, [&](int q, int64_t d) { sc.stepSum[q] += d; ++sc.stepN[q]; }));
    SeamPairs(sc, [&](int q, int64_t d) { sc.surfSum[q] += d; ++sc.surfN[q]; }, true);
}
// The time-averaged seam step: the largest |mean(eta2D - level3D)| of any pair valid in at least half the window's
// ticks. A slosh or a seiche running through the seam averages out; a standing offset does not. surface: with the
// top cell's surface as level3D (BoxLevel) instead of the volume level.
int64_t MeanStepUm(const Scene& sc, bool surface = false) {
    const std::vector<int64_t>& sum = surface ? sc.surfSum : sc.stepSum;
    const std::vector<int>& n = surface ? sc.surfN : sc.stepN;
    int64_t worst = 0;
    for (size_t q = 0; q < sum.size(); ++q)
        if (n[q] > 0 && 2 * n[q] >= sc.stepTicks) worst = std::max<int64_t>(worst, std::llabs(sum[q] / n[q]));
    return worst;
}
double Sec(const Scene& sc);
// SWE_SCENE_DEBUG: a profile along box row j3 (x direction): 2D columns, then the box columns (level, vx of the
// top supported cell, fills), then 2D again
void Profile(const Scene& sc, int j3) {
    if (!std::getenv("SWE_SCENE_DEBUG")) return;
    const Grid& g = sc.g;
    const Cells& c = sc.c;
    const int j2 = sc.oy + j3;
    std::printf("  %s %.1f s row %d:\n", sc.name.c_str(), Sec(sc), j3);
    auto col2 = [&](int i2) {
        if (i2 < 0 || i2 >= g.nx()) return;
        std::printf("    2D %2d: eta %.4f h %.4f u %.3f qxW %.4f\n", i2, g.surfaceUm(i2, j2) * 1e-6, g.depthUm(i2, j2) * 1e-6,
                    g.velXMmS(i2, j2) * 1e-3, g.qxE9(i2, j2) * 1e-9);
    };
    for (int i2 = sc.ox - 4; i2 < sc.ox; ++i2) col2(i2);
    for (int i = 0; i < c.nx(); ++i) {
        std::printf("    3D %2d: level %.4f |", i, BoxLevel(c, i, j3) * 1e-6);
        for (int k = 0; k < c.nz(); ++k)
            if (!c.solid(i, j3, k) && c.fillUm(i, j3, k) > 0)
                std::printf(" k%d f %.4f H %.4f vx %.3f vz %.3f s%d", k, c.fillUm(i, j3, k) * 1e-6, c.headUm(i, j3, k) * 1e-6,
                            c.velE9(i, j3, k, 0) * 1e-9, c.velE9(i, j3, k, 2) * 1e-9, (int)c.supported(i, j3, k));
        std::printf(" | Tx west face:");
        for (int k = 0; k < c.nz(); ++k) if (c.transferXUm(i, j3, k)) std::printf(" k%d %d", k, c.transferXUm(i, j3, k));
        std::printf("\n");
    }
    std::printf("    3D east face:");
    for (int k = 0; k < c.nz(); ++k) if (c.transferXUm(c.nx(), j3, k)) std::printf(" k%d %d", k, c.transferXUm(c.nx(), j3, k));
    std::printf("\n");
    for (int i2 = sc.ox + c.nx(); i2 < sc.ox + c.nx() + 5; ++i2) col2(i2);
}
// SWE_SCENE_DEBUG: every measured pair's mean (pairs walk west/east per row j, then south/north per column i)
void DumpPairs(const Scene& sc) {
    if (!std::getenv("SWE_SCENE_DEBUG")) return;
    for (size_t q = 0; q < sc.stepSum.size(); ++q)
        if (sc.stepN[q] > 0)
            std::printf("  %s pair %zu: mean %.1f mm (top-cell surface %.1f) over %d of %d ticks\n", sc.name.c_str(), q,
                        sc.stepSum[q] * 1e-3 / sc.stepN[q], sc.surfN[q] ? sc.surfSum[q] * 1e-3 / sc.surfN[q] : 0.0,
                        sc.stepN[q], sc.stepTicks);
}

Image Render(const Scene& sc) {
    const Grid& g = sc.g;
    const Cells& c = sc.c;
    const int sp = std::max(2, std::min(12, 720 / std::max(g.nx(), 1)));    // px per 2D column
    const int sv = std::max(4, std::min(16, 320 / std::max(c.nz(), 1)));    // px per cell in the side view
    const int topH = g.ny() * sp, sideW = c.nx() * sv, sideH = c.nz() * sv;
    Image im(std::max(g.nx() * sp, sideW + 8), topH + 8 + sideH);
    im.rect(0, 0, im.w, im.h, 0x202020);
    const double cell = g.config().cellMm * 1e-3;
    for (int j = 0; j < g.ny(); ++j)
        for (int i = 0; i < g.nx(); ++i) {
            int bi = i - sc.ox, bj = j - sc.oy;
            uint32_t col;
            if (bi >= 0 && bj >= 0 && bi < c.nx() && bj < c.ny()) {
                // box footprint: its highest water (depth = water in the top wet cell), else the top rock
                col = kRock;
                for (int k = c.nz() - 1; k >= 0; --k) {
                    if (c.solid(bi, bj, k)) { if (k == c.nz() - 1) col = kRock; break; }
                    if (c.fillUm(bi, bj, k) > 0) {
                        double v = 0;
                        for (int a = 0; a < 3; ++a) v += std::pow(c.velE9(bi, bj, k, a) * 1e-9, 2);
                        col = WaterRgb(std::min(c.fillUm(bi, bj, k), c.capUm()) * 1e-6 + 0.5, std::sqrt(v));
                        break;
                    }
                    col = kAir;
                }
            } else if (g.depthUm(i, j) > 1000) {
                col = WaterRgb(g.depthUm(i, j) * 1e-6, g.speedMmS(i, j) * 1e-3);
            } else {
                col = BedRgb(g.bedUm(i, j) * 1e-6);
            }
            im.rect(i * sp, (g.ny() - 1 - j) * sp, sp, sp, col);
        }
    // flow arrows every 2 m (2D columns): length 1 px per 0.25 m/s, capped
    const int every = std::max(1, (int)std::lround(2.0 / cell));
    for (int j = every / 2; j < g.ny(); j += every)
        for (int i = every / 2; i < g.nx(); i += every) {
            if (g.depthUm(i, j) <= 1000) continue;
            double u = g.velXMmS(i, j) * 1e-3, v = g.velYMmS(i, j) * 1e-3;
            if (u * u + v * v < 0.01) continue;
            int x0 = i * sp + sp / 2, y0 = (g.ny() - 1 - j) * sp + sp / 2;
            double L = std::min(std::sqrt(u * u + v * v) * 4, every * sp * 0.9), n = std::sqrt(u * u + v * v);
            im.line(x0, y0, x0 + (int)(u / n * L), y0 - (int)(v / n * L), 0xffffff);
            im.set(x0, y0, 0xff2020);
        }
    // side view of the box's middle row (x right, z up)
    const int jm = c.ny() / 2, y0 = topH + 8;
    for (int k = 0; k < c.nz(); ++k)
        for (int i = 0; i < c.nx(); ++i) {
            int x = i * sv, y = y0 + (c.nz() - 1 - k) * sv;
            if (c.solid(i, jm, k)) { im.rect(x, y, sv, sv, kRock); continue; }
            im.rect(x, y, sv, sv, kAir);
            int32_t f = c.fillUm(i, jm, k);
            if (f <= 0) continue;
            double v = 0;
            for (int a = 0; a < 3; ++a) v += std::pow(c.velE9(i, jm, k, a) * 1e-9, 2);
            uint32_t wc = c.supported(i, jm, k) ? WaterRgb(1.5, std::sqrt(v)) : WaterRgb(0.2, std::sqrt(v) * 0.5);
            int hpx = std::max(1, (int)std::lround(std::min(1.0, (double)f / c.capUm()) * sv));
            if (!c.supported(i, jm, k)) hpx = std::max(1, hpx);           // falling water: drawn from the cell top
            im.rect(x, c.supported(i, jm, k) ? y + sv - hpx : y, sv, hpx, wc);
        }
    return im;
}

struct Frames {
    std::string dir;
    std::vector<Image> kept;
    int n = 0;
    explicit Frames(const std::string& scene) {
        const char* root = std::getenv("SWE_PROTO_DIR");
        if (!root || !*root) return;
        dir = std::string(root) + "/" + scene;
        std::error_code ec;
        std::filesystem::create_directories(dir, ec);                  // portable (MinGW mkdir takes one argument)
    }
    bool on() const { return !dir.empty(); }
    void add(const Scene& sc) {
        if (!on()) return;
        Image im = Render(sc);
        char name[64];
        std::snprintf(name, sizeof name, "/f%04d.png", n++);
        WritePng(dir + name, im);
        kept.push_back(std::move(im));
    }
    void contact() {                                            // 16 frames evenly spaced, 4 x 4
        if (!on() || kept.empty()) return;
        const int cols = 4, rows = 4, w = kept[0].w, h = kept[0].h;
        Image sheet(cols * (w + 4), rows * (h + 4));
        for (int q = 0; q < cols * rows; ++q) {
            size_t f = (size_t)q * (kept.size() - 1) / (cols * rows - 1);
            sheet.blit(kept[f], (q % cols) * (w + 4), (q / cols) * (h + 4));
        }
        WritePng(dir + "/contact.png", sheet);
        kept.clear();
    }
};

// Runs a scene for `seconds` in 25 ms ticks: the ledgers checked every substep, the seam step measured from
// stepFromS on, a frame every 0.5 s. `perTick` runs before each tick (scene events).
template <class F> void RunScene(Scene& sc, double seconds, double stepFromS, F&& perTick, Frames* fr = nullptr) {
    const int ticks = (int)std::lround(seconds * 40);
    for (int t = 0; t < ticks; ++t) {
        perTick(t);
        int64_t rem = 25000;
        while (rem > 0) {                                       // as Coupled::step, checking the ledgers per substep
            int64_t lim = std::min<int64_t>(sc.g.config().maxSubstepUs, sc.c.cflLimitUs());
            int64_t s2 = sc.g.maxWaveSpeedUmS();
            if (s2 > 0) lim = std::min<int64_t>(lim, (int64_t)sc.g.config().cflPermille * sc.g.config().cellMm * 1000000ll / s2);
            lim = std::max<int64_t>(lim, 1);
            int64_t parts = (rem + lim - 1) / lim, d = (rem + parts - 1) / parts;
            sc.s.substep(d);
            rem -= d;
            sc.worstLedger = std::max<int64_t>(sc.worstLedger, std::llabs(sc.g.massErrorUm()) +
                                               std::llabs(sc.c.massErrorUm()) + std::llabs(sc.s.seamErrorUm()));
        }
        if (t >= stepFromS * 40) MeasureStep(sc);
        if (fr && t % 20 == 19) fr->add(sc);
    }
    if (fr) fr->contact();
}

double Sec(const Scene& sc) { return sc.g.timeUs() * 1e-6; }
double Mm(int64_t um) { return um * 1e-3; }

// ---- E: a river runs off a ledge into a pool ----
// 2D: an upper river (bed 10 m, x 0..19) and a plunge pool (bed 0, x 28..53, held by a 1 m sill at x 54..59 with a
// Manning outflow east), 12 m wide. The box
// (x 20..27, 14 m tall) holds the cliff: rock below 10 m for its first 3 columns, then a 10 m drop to the floor.
std::unique_ptr<Scene> SceneE() { return std::make_unique<Scene>(MakeScene('E')); }

TEST(SweScenes, E_WaterfallIntoPool) {
    auto sc = SceneE();
    Frames fr(sc->name);
    int64_t tot0 = 0, out0 = 0, src0 = 0;
    double vImpact = 0;
    RunScene(*sc, 240, 210, [&](int t) {
        if (t == 210 * 40) { src0 = sc->g.ledger().sourced; out0 = sc->g.ledger().leftEdges; tot0 = sc->c.totalUm(); }
    }, &fr);
    for (int j = 0; j < 12; ++j)                                 // impact: the fastest downward water in layer 0-1
        for (int i = 3; i < 8; ++i)
            for (int k = 0; k < 2; ++k) vImpact = std::max(vImpact, -sc->c.velE9(i, j, k, 2) * 1e-9);
    double fallMax = 0;
    for (int j = 0; j < 12; ++j)
        for (int i = 3; i < 8; ++i)
            for (int k = 0; k < 14; ++k) fallMax = std::max(fallMax, -sc->c.velE9(i, j, k, 2) * 1e-9);
    // Pass d (#4176): the jet is not braked in the air. The lowest airborne cell of each falling column (unsupported, at
    // least 1 cm of water) against free fall from the lip (10 m) to its centre: 12.32 m/s at the 2.5 m centre against
    // 12.13 (12.37 from the brink surface, ~0.13 m higher). fallMax reads cell centres, so its ceiling is that cell's
    // free fall, not sqrt(2 g 9 m) at the pool surface; it was 12.32 with and without pass 4's sideways mix.
    double ffLo = 1e9, ffHi = 0;
    for (int j = 0; j < 12; ++j)
        for (int i = 3; i < 8; ++i)
            for (int k = 0; k < 9; ++k)
                if (!sc->c.supported(i, j, k) && sc->c.fillUm(i, j, k) >= 10000) {
                    const double r = -sc->c.velE9(i, j, k, 2) * 1e-9 / std::sqrt(2 * 9.81 * (10.0 - (k + 0.5)));
                    ffLo = std::min(ffLo, r); ffHi = std::max(ffHi, r);
                    break;
                }
    std::printf("[ swe scene E ] lowest airborne cells: speed / free fall from the lip %.3f .. %.3f\n", ffLo, ffHi);
    EXPECT_GT(ffLo, 0.95) << "the jet falls freely: nothing brakes it in the air";
    EXPECT_LT(ffHi, 1.06);
    double qSrc = (sc->g.ledger().sourced - src0) * 1e-6 / 30, qOut = (sc->g.ledger().leftEdges - out0) * 1e-6 / 30;
    std::printf("[ swe scene E ] %.0f s: fall speed max %.2f m/s (sqrt(2 g 9 m) %.2f), pool outflow %.3f of %.3f m^3/s "
                "(last 30 s), box volume change %.3f m^3, seam step %.1f mm time-averaged over 210-240 s (top-cell "
                "surface %.1f; instantaneous max %.1f), ledger %lld um\n", Sec(*sc), fallMax, std::sqrt(2 * 9.81 * 9.0),
                qOut, qSrc, (sc->c.totalUm() - tot0) * 1e-6, Mm(MeanStepUm(*sc)), Mm(MeanStepUm(*sc, true)),
                Mm(sc->worstStepUm), (long long)sc->worstLedger);
    DumpPairs(*sc);
    Profile(*sc, 6);
    (void)vImpact;
    if (std::getenv("SWE_SCENE_DEBUG"))
        for (int j = 0; j < 12; j += 3)
            for (int i = 5; i < 8; ++i)
                std::printf("  j%d box i%d: level %.3f vx %.2f f0 %d f1 %d | 2D col %d: eta %.3f u %.2f\n", j, i,
                            BoxLevel(sc->c, i, j) * 1e-6, sc->c.velE9(i, j, 0, 0) * 1e-9, sc->c.fillUm(i, j, 0),
                            sc->c.fillUm(i, j, 1), 28 + i - 7, sc->g.surfaceUm(28 + i - 7, j) * 1e-6,
                            sc->g.velXMmS(28 + i - 7, j) * 1e-3);
    EXPECT_EQ(sc->worstLedger, 0);
    EXPECT_GT(fallMax, 0.8 * std::sqrt(2 * 9.81 * 9.0)) << "the fall keeps its speed";
    EXPECT_NEAR(qOut, qSrc, 0.05 * qSrc) << "steady: what the river brings leaves the pool";
    // Gate 1 cm: 5.1 mm (pass 4; 4.0 mm in pass 3, 10.2 mm before while donor-cell transfers spread the jet into 2-5 mm of spray over every
    // box column and ~12% of the outflow left through the east ports above the pool: falling water now falls in its
    // column and delivers its sideways momentum where it lands).
    EXPECT_LT(MeanStepUm(*sc), 10000) << "gate: under 1 cm, time-averaged, across the seams";
    EXPECT_LT(sc->worstStepUm, 150000) << "the instantaneous step (slosh included) stays bounded";
}

// ---- F: a river breaks into a cave ----
// 2D: a channel 70 x 8, flat bed at 3 m (the box floor's level: box cells are flat, so a sloped 2D bed met the box
// with a 4.5 cm drop upstream and a 3.4 cm sill downstream, and the river ran supercritical through the box and over
// the sinkhole, which then caught a fraction of it: the chamber took 500 s), a Manning outflow east (normal depth at
// a 0.1% slope). The box (x 25..34, the channel's width) continues the bed as rock (layers 0-2) but for a 2 x 2
// sinkhole at x 27-28 over a sealed chamber (layers 0-1 of x 26..33, rock between the chamber and the bed above it).
// The river pours in, fills the chamber, then flows on over the full sinkhole (outflow and step
// averaged over 560-960 s: the 70 m flat channel keeps a seiche of ~80 s period that a 40 s window does not average out).
std::unique_ptr<Scene> SceneF() { return std::make_unique<Scene>(MakeScene('F')); }

TEST(SweScenes, F_RiverIntoCave) {
    auto sc = SceneF();
    Frames fr(sc->name);
    const double chamber = 8 * 6 * 2 + 4;                         // m^3: the chamber and the sinkhole
    double tFull = -1;
    int64_t out0 = 0, src0 = 0;
    const bool dbg = std::getenv("SWE_SCENE_DEBUG") != nullptr;
    const int secs = 960, win = 400;                              // full by ~210 s; the 35 m below fills by ~400 s
    int64_t outPrev = 0;
    std::vector<double> prof(20, 0.0), profU(20, 0.0);           // SWE_SCENE_DEBUG: row 4 means over the window, x 20..39
    int profN = 0;
    RunScene(*sc, secs, secs - win, [&](int t) {
        if (dbg && t >= (secs - win) * 40) {
            for (int q = 0; q < 20; ++q) {
                int x = 20 + q;
                if (x >= 25 && x < 35) {
                    prof[q] += BoxVolumeLevel(sc->c, x - 25, 4) * 1e-6;
                    profU[q] += sc->c.velE9(x - 25, 4, 3, 0) * 1e-9;
                } else {
                    prof[q] += sc->g.surfaceUm(x, 4) * 1e-6;
                    profU[q] += sc->g.velXMmS(x, 4) * 1e-3;
                }
            }
            ++profN;
        }
        int64_t held = 0;
        for (int k = 0; k < 3; ++k)
            for (int j = 0; j < 8; ++j)
                for (int i = 1; i < 9; ++i) held += k < 2 || ((i == 2 || i == 3) && (j == 3 || j == 4)) ? std::min(sc->c.fillUm(i, j, k), sc->c.capUm()) : 0;
        if (tFull < 0 && held * 1e-6 > 0.98 * chamber) tFull = Sec(*sc);
        if (t == (secs - win) * 40) { src0 = sc->g.ledger().sourced; out0 = sc->g.ledger().leftEdges; }
        if (dbg && t % 800 == 0) {
            int64_t wIn = 0, eOut = 0;
            for (int p = 0; p < sc->c.externalCount(); ++p) {
                int64_t tot = sc->c.externalTotalUm(p);
                (tot > 0 ? wIn : eOut) += tot;
            }
            std::printf("  F %5.1f s: chamber held %.2f m^3, in from the west %.1f m^3, out east %.1f m^3, off the edge "
                        "%.3f m^3/s\n", Sec(*sc), held * 1e-6, wIn * 1e-6, -eOut * 1e-6,
                        (sc->g.ledger().leftEdges - outPrev) * 1e-6 / 20);
            outPrev = sc->g.ledger().leftEdges;
        }
    }, &fr);
    double qSrc = (sc->g.ledger().sourced - src0) * 1e-6 / win, qOut = (sc->g.ledger().leftEdges - out0) * 1e-6 / win;
    DumpPairs(*sc);
    Profile(*sc, 4);
    if (dbg)
        for (int q = 0; q < 20; ++q)
            std::printf("  F mean x %d %s: level %.4f u %.3f\n", 20 + q, q >= 5 && q < 15 ? "3D" : "2D", prof[q] / profN,
                        profU[q] / profN);
    std::printf("[ swe scene F ] chamber (%.0f m^3) 98%% full at %.1f s (%.1f s at 1 m^3/s after the ~%.0f s the river "
                "takes to arrive); then outflow %.3f of %.3f m^3/s; seam step %.1f mm time-averaged over the last 400 s "
                "(top-cell surface %.1f; instantaneous max %.1f); ledger %lld um\n", chamber, tFull, chamber, 25.0, qOut,
                qSrc, Mm(MeanStepUm(*sc)), Mm(MeanStepUm(*sc, true)), Mm(sc->worstStepUm), (long long)sc->worstLedger);
    EXPECT_EQ(sc->worstLedger, 0);
    EXPECT_GT(tFull, 0) << "the cave fills";
    // Pass d (#4176): a weir estimate for the 2 x 2 m sinkhole (critical flow over its 8 m rim at ~0.3 m of head,
    // sqrt(g) (2/3 0.3)^1.5 8 = 2.2 m^3/s) says it swallows the whole 1 m^3/s river: ~100 s after the ~25-30 s the
    // river takes to arrive. Pass 4's Laplacian slab mix (a 2.5 m^2/s viscosity) slowed it to 268 s; without any mix
    // 197 s; the biharmonic mix 228 s. What remains is the model's bypass over the hole, not the damping.
    EXPECT_LT(tFull, 240) << "the slab mix must not brake the river's turn into the hole";
    EXPECT_NEAR(qOut, qSrc, 0.05 * qSrc) << "then the river flows on";
    // Gate 1 cm: 1.6 mm (pass 4; was 13.8 mm, the 2D side above the box at both seams with a seiche of up to 27 cm
    // passing through: the box's slab ran an odd-even slosh of its own, which the sideways mix of slabs now damps).
    EXPECT_LT(MeanStepUm(*sc), 10000) << "gate: under 1 cm, time-averaged, across the seams";
    EXPECT_LT(sc->worstStepUm, 300000) << "the instantaneous step (the channel seiche) stays bounded";
}

// ---- G: a two-storey flood ----
// 2D: a 40 x 30 floodplain (bed 0) with a source raising it; the box (x 15..24, y 10..19, 8 tall) is a building:
// outer walls (rock) with a 2 m door on the west at ground level and 1 m windows on the east at 4-5 m; a floor slab
// at layer 3 with a 2 x 2 stairwell; roof at layer 7. The flood rises to ~5.5 m; inside it must meet the outside level.
std::unique_ptr<Scene> SceneG() { return std::make_unique<Scene>(MakeScene('G')); }

TEST(SweScenes, G_TwoStoreyFlood) {
    auto sc = SceneG();
    Frames fr(sc->name);
    const bool dbg = std::getenv("SWE_SCENE_DEBUG") != nullptr;
    auto outsideMean = [&]() {                                  // area mean of the 2D surface (the box footprint excluded)
        int64_t s = 0; int n = 0;
        for (int j = 0; j < 30; ++j)
            for (int i = 0; i < 40; ++i)
                if (!(i >= 15 && i < 25 && j >= 10 && j < 20)) { s += sc->g.surfaceUm(i, j); ++n; }
        return s * 1e-6 / n;
    };
    // The outside basin keeps a seiche of several cm (period ~10 s, slow Manning decay at 5 m depth) long after the
    // source stops: one column's snapshot read 5 cm under the inside level (pass 1) where the area mean was 2 mm
    // under it. So both levels are time-averaged over 240-400 s, the seam step too.
    double outSum = 0, upSum = 0;
    int nAvg = 0;
    RunScene(*sc, 400, 240, [&](int t) {
        SceneEvents(*sc->rig, 'G', t);                                // stops the flood at 200 s (~5.2 m) to settle
        if (t > 240 * 40) { outSum += outsideMean(); upSum += BoxVolumeLevel(sc->c, 3, 6) * 1e-6; ++nAvg; }
        if (dbg && t >= 200 * 40 && t % 80 == 0)
            std::printf("  G %5.1f s: out(5,5) %.4f mean %.4f door2D %.4f win2D %.4f | ground %.4f up %.4f win3D %.4f "
                        "door u %.3f win u %.3f\n", Sec(*sc), sc->g.surfaceUm(5, 5) * 1e-6, outsideMean(),
                        sc->g.surfaceUm(14, 14) * 1e-6, sc->g.surfaceUm(25, 13) * 1e-6, BoxLevel(sc->c, 3, 3) * 1e-6,
                        BoxLevel(sc->c, 3, 6) * 1e-6, BoxLevel(sc->c, 9, 3) * 1e-6, sc->c.velE9(0, 4, 0, 0) * 1e-9,
                        sc->c.velE9(9, 3, 4, 0) * 1e-9);
    }, &fr);
    double out = outSum / nAvg, upper = upSum / nAvg, ground = BoxLevel(sc->c, 3, 3) * 1e-6;
    std::printf("[ swe scene G ] 240-400 s means: outside (area) %.4f m, upstairs %.4f m; now: at (5,5) %.4f m, ground "
                "floor %.4f m (under the slab: head); seam step %.1f mm time-averaged (top-cell surface %.1f; "
                "instantaneous max %.1f); ledger %lld um\n", out, upper, sc->g.surfaceUm(5, 5) * 1e-6, ground,
                Mm(MeanStepUm(*sc)), Mm(MeanStepUm(*sc, true)), Mm(sc->worstStepUm), (long long)sc->worstLedger);
    DumpPairs(*sc);
    EXPECT_EQ(sc->worstLedger, 0);
    EXPECT_GT(out, 4.2) << "the flood reaches the upper storey";
    EXPECT_NEAR(upper, out, 0.01) << "inside settles at the outside level";
    EXPECT_LT(MeanStepUm(*sc), 10000) << "gate: under 1 cm, time-averaged, across the seams";
    EXPECT_LT(sc->worstStepUm, 150000) << "the instantaneous step (the seiche) stays bounded";
}

// ---- H: a U-bend between two pools ----
// 2D: 40 x 8, bed 0; west pool (x < 15) at 4 m, east pool (x > 24) at 1 m. The box (x 15..24, 6 tall) is a rock
// wall above a 1 m tunnel (layer 0) for x 17..22: the pools meet through the tunnel. Final level from the volume.
std::unique_ptr<Scene> SceneH() { return std::make_unique<Scene>(MakeScene('H')); }

TEST(SweScenes, H_UBendBetweenPools) {
    auto sc = SceneH();
    Frames fr(sc->name);
    const double vol = sc->s.totalUm() * 1e-6;                    // m^3 (1 m columns)
    RunScene(*sc, 300, 240, [](int) {}, &fr);
    // expected: 2D pools (30 x 8) + open box columns (4 x 8) to L; tunnel cells (6 x 8) full plus their slot overfill:
    // a capped cell holds (H - ceiling) / slotK over its cap, here (L - 1 m) / 50 = 30 mm each, 1.44 m^3 in all. Pass d
    // (#4176): ignoring it read the pools 5.3 mm low (2.4947 against 2.5000); the water is in the tunnel, not stranded.
    const double K = sc->c.config().slotK, L = (vol - 48.0 + 48.0 / K) / (30 * 8 + 4 * 8 + 48.0 / K);
    double w = sc->g.surfaceUm(5, 4) * 1e-6, e = sc->g.surfaceUm(34, 4) * 1e-6;
    if (std::getenv("SWE_SCENE_DEBUG")) {
        for (int i = 11; i < 15; ++i) std::printf(" 2D%d %.4f", i, sc->g.surfaceUm(i, 4) * 1e-6);
        for (int i = 0; i < 10; ++i) std::printf(" B%d %.4f", i, BoxLevel(sc->c, i, 4) * 1e-6);
        for (int i = 25; i < 29; ++i) std::printf(" 2D%d %.4f", i, sc->g.surfaceUm(i, 4) * 1e-6);
        std::printf("\n");
        for (int k = 0; k < 4; ++k) std::printf(" k%d f %d sup %d H %lld vx %lld\n", k, sc->c.fillUm(0, 4, k),
            (int)sc->c.supported(0, 4, k), (long long)sc->c.headUm(0, 4, k), (long long)sc->c.velE9(0, 4, k, 0));
    }
    std::printf("[ swe scene H ] west pool %.4f m, east pool %.4f m, expected %.4f m (volume); seam step %.1f mm "
                "time-averaged over 240-300 s (top-cell surface %.1f; instantaneous max %.1f); ledger %lld um\n", w, e, L,
                Mm(MeanStepUm(*sc)), Mm(MeanStepUm(*sc, true)), Mm(sc->worstStepUm), (long long)sc->worstLedger);
    DumpPairs(*sc);
    EXPECT_EQ(sc->worstLedger, 0);
    EXPECT_NEAR(w, e, 0.01);
    EXPECT_NEAR(w, L, 0.001) << "the pools hold the volume less the tunnel's slot overfill: nothing stranded";
    EXPECT_LT(MeanStepUm(*sc), 10000) << "gate: under 1 cm, time-averaged, across the seams";
    EXPECT_LT(sc->worstStepUm, 150000) << "the instantaneous step (the slosh) stays bounded";
}

// ---- Thread independence of E-H ----
uint64_t HashOf(std::unique_ptr<Scene> sc, JobSystem* js, double seconds) {
    sc->s.setJobs(js);
    RunScene(*sc, seconds, 1e9, [](int) {});
    EXPECT_EQ(sc->worstLedger, 0) << sc->name;
    return sc->s.stateHash();
}

TEST(SweScenes, HashesOneFourEight) {
    JobSystem js4(4), js8(8);
    struct S { const char* n; std::unique_ptr<Scene> (*make)(); double sec; };
    for (const S& s : { S{ "E", SceneE, 20 }, S{ "F", SceneF, 40 }, S{ "G", SceneG, 20 }, S{ "H", SceneH, 20 } }) {
        uint64_t h1 = HashOf(s.make(), nullptr, s.sec), h4 = HashOf(s.make(), &js4, s.sec), h8 = HashOf(s.make(), &js8, s.sec);
        std::printf("[ swe scene %s ] hash after %.0f s: 1 thread %016llx, 4 %016llx, 8 %016llx\n", s.n, s.sec,
                    (unsigned long long)h1, (unsigned long long)h4, (unsigned long long)h8);
        EXPECT_EQ(h4, h1) << s.n;
        EXPECT_EQ(h8, h1) << s.n;
    }
}

// ---- (#4176 l) E, G, H with the box placed by the tier mask (swe_tier.h): the same gates on the automatic box ----
// The column's level: the 2D surface, or the box's volume level (-1: dry) where the box holds the column.
int64_t AutoLevel(const Hybrid& h, int i, int j) {
    const int b = h.boxAt(i, j);
    if (b >= 0) return BoxVolumeLevel(*h.cells(b), i - h.boxX(b), j - h.boxY(b));
    return h.g.depthUm(i, j) > 0 ? h.g.surfaceUm(i, j) : -1;
}

// Runs the scene; from stepFromS on, the seam step is measured on a view of the box (which must not change then): the
// first box, or (pass n: several boxes) the one holding column (atI, atJ).
template <class F> std::unique_ptr<Scene> RunAuto(Hybrid& h, const char* name, double seconds, double stepFromS, F&& perTick,
                                                  int atI = -1, int atJ = -1) {
    const int ticks = (int)std::lround(seconds * 40);
    std::unique_ptr<Scene> view;
    const Cells* viewCells = nullptr;
    int seen = h.rebuilds();
    for (int t = 0; t < ticks; ++t) {
        perTick(t);
        h.tick();
        if (h.rebuilds() != seen && seen < 12) {                 // the box's history: when, where, and why
            uint8_t why = 0;
            for (int q = 0; q < h.mask.tileCount(); ++q) why |= h.mask.why(q);
            const Cells* c = h.cells();
            std::printf("  %s %.2f s: box x %d..%d y %d..%d, D3 tiles %d, triggers G1 %d G2 %d K1 %d K2 %d K3 %d air %d\n",
                        name, h.tickNo() / 40.0, h.boxX(), c ? h.boxX() + c->nx() - 1 : -1, h.boxY(),
                        c ? h.boxY() + c->ny() - 1 : -1, h.mask.count(Tier::D3), !!(why & WhyG1), !!(why & WhyG2),
                        !!(why & WhyK1), !!(why & WhyK2), !!(why & WhyK3), !!(why & WhyAir));
            seen = h.rebuilds();
        }
        if (t < stepFromS * 40) continue;
        const int b = atI >= 0 ? h.boxAt(atI, atJ) : 0;
        if (!view) {
            if (!h.hasBox() || b < 0) { ADD_FAILURE() << name << ": no box at the window's start"; return nullptr; }
            view = std::make_unique<Scene>(name, h.g, *h.cells(b), *h.coupled(b), h.boxX(b), h.boxY(b));
            viewCells = h.cells(b);
        }
        // a box that keeps its rectangle keeps its cells (Hybrid::rebuild), so the same cells = the same box
        if (b < 0 || h.cells(b) != viewCells) { ADD_FAILURE() << name << ": the box changed in the window"; return nullptr; }
        MeasureStep(*view);
    }
    if (view) view->worstLedger = h.worstLedgerUm();
    return view;
}

void PrintAuto(const Hybrid& h, const char* n, int64_t firstBoxTick) {
    const Cells* c = h.cells();
    std::printf("[ swe auto %s ] box x %d..%d y %d..%d (from %.2f s), rebuilds %d, D3 tiles %d of %d, promotions %lld, "
                "demotions %lld, ledger %lld um\n", n, h.boxX(), c ? h.boxX() + c->nx() - 1 : -1, h.boxY(),
                c ? h.boxY() + c->ny() - 1 : -1, firstBoxTick / 40.0, h.rebuilds(), h.mask.count(Tier::D3),
                h.mask.tileCount(), (long long)h.mask.promotions(), (long long)h.mask.demotions(),
                (long long)h.worstLedgerUm());
}

// the automatic box covers the hand-placed box (x0..x1-1, y0..y1-1)
void ExpectCovers(const Hybrid& h, int x0, int y0, int x1, int y1) {
    ASSERT_TRUE(h.hasBox());
    EXPECT_LE(h.boxX(), x0); EXPECT_LE(h.boxY(), y0);
    EXPECT_GE(h.boxX() + h.cells()->nx(), x1); EXPECT_GE(h.boxY() + h.cells()->ny(), y1);
}

TEST(SweScenesAuto, E_WaterfallIntoPool) {
    auto h = MakeAutoScene('E');
    int64_t src0 = 0, out0 = 0, first = -1;
    auto v = RunAuto(*h, "E-auto", 240, 210, [&](int t) {
        if (first < 0 && h->hasBox()) first = t;
        if (t == 210 * 40) { src0 = h->g.ledger().sourced; out0 = h->g.ledger().leftEdges; }
    });
    ASSERT_TRUE(v);
    PrintAuto(*h, "E", first);
    double qSrc = (h->g.ledger().sourced - src0) * 1e-6 / 30, qOut = (h->g.ledger().leftEdges - out0) * 1e-6 / 30;
    std::printf("[ swe auto E ] pool outflow %.3f of %.3f m^3/s (last 30 s); seam step %.1f mm time-averaged over 210-240 s "
                "(top-cell surface %.1f; instantaneous max %.1f)\n", qOut, qSrc, Mm(MeanStepUm(*v)),
                Mm(MeanStepUm(*v, true)), Mm(v->worstStepUm));
    DumpPairs(*v);
    EXPECT_EQ(h->worstLedgerUm(), 0);
    ExpectCovers(*h, 20, 0, 28, 12);
    EXPECT_TRUE(h->mask.why(h->mask.tileOf(22, 5)) & (WhyG2 | WhyAir)) << "the fall keeps its tile 3D";
    EXPECT_NEAR(qOut, qSrc, 0.05 * qSrc) << "steady: what the river brings leaves the pool";
    EXPECT_LT(MeanStepUm(*v), 10000) << "gate: under 1 cm, time-averaged, across the seams";
    EXPECT_LT(v->worstStepUm, 150000);
}

// (pass n) Auto G with multi-box regions (a study: see the end): the 30 m^3/s source's dry-bed bore trips K1/K2 across the floodplain (a bore
// over 0.5 m deep with a 0.5+ slope: what K1 is for); its tiles make their own boxes and demote behind it, the building
// its own. The source's tile never promotes (it sits outside the boxes). Pass l (one bounding box, a study): the box took
// in the source, which poured into a full bottom cell under metres of water, and the tiles that only filled the
// bounding box followed it as it grew and shrank: 7.12 s between two changes of one tile. Gated: ledger 0,
// the building's box covers the hand box at 300 s, the flood upstairs over 4.2 m, and (G seam pass) the flip-flop gate.
TEST(SweScenesAuto, G_TwoStoreyFloodStudy) {
    auto h = MakeAutoScene('G');
    int64_t first = -1, minGap = INT64_MAX;
    int gapTile = -1, maxBoxes = 0;
    std::vector<int64_t> last(h->mask.tileCount(), INT64_MIN / 2);
    std::vector<uint8_t> prev(h->mask.tileCount(), 0), whyAt(h->mask.tileCount(), 0);
    bool covered = false;
    double outSum = 0, upSum = 0;
    int nAvg = 0;
    auto outsideMean = [&]() {                                  // area mean of the 2D surface outside every box
        int64_t sum = 0; int n = 0;
        for (int j = 0; j < 30; ++j)
            for (int i = 0; i < 40; ++i)
                if (h->boxAt(i, j) < 0) { sum += h->g.surfaceUm(i, j); ++n; }
        return n ? sum * 1e-6 / n : 0.0;
    };
    const double runS = std::getenv("SWE_G_RUN") ? std::atof(std::getenv("SWE_G_RUN")) : 400;      // debug: longer
    // the seam step of the building's box over 240-400 s, per interval it holds still (a view each), measured where the
    // interval lasts 10 s or more; the box's changes in the window counted
    std::unique_ptr<Scene> view;
    const Cells* viewCells = nullptr;
    int64_t viewFrom = 0, longest = 0, worstMean = -1, worstInst = 0;
    int viewX1 = 0, viewY1 = 0;
    int changesInWindow = -1, measured = 0;
    auto closeView = [&](int t) {
        if (!view) return;
        longest = std::max<int64_t>(longest, t - viewFrom);
        if (t - viewFrom >= 400) { worstMean = std::max(worstMean, MeanStepUm(*view)); worstInst = std::max(worstInst, view->worstStepUm); ++measured; }
        if (std::getenv("SWE_SCENE_DEBUG")) {
            // (the view's cells may be gone: the box changed) its rectangle as recorded when it opened
            std::printf("  G view %.2f-%.2f s: box x %d..%d y %d..%d, step %.1f mm mean (top-cell %.1f), inst max %.1f\n",
                        viewFrom / 40.0, t / 40.0, view->ox, viewX1, view->oy, viewY1, Mm(MeanStepUm(*view)),
                        Mm(MeanStepUm(*view, true)), Mm(view->worstStepUm));
            if (t - viewFrom >= 400) DumpPairs(*view);
        }
        view.reset();
    };
    RunAuto(*h, "G-auto", runS, 1e9, [&](int t) {
        if (first < 0 && h->hasBox()) first = t;
        AutoSceneEvents(*h, 'G', t);
        maxBoxes = std::max(maxBoxes, h->boxCount());
        for (int q = 0; q < h->mask.tileCount(); ++q) {
            const uint8_t w = (uint8_t)h->mask.tier(q);
            if (w != prev[q]) {
                if (std::getenv("SWE_SCENE_DEBUG") && (int64_t)t - last[q] < 400)
                    std::printf("  G flip %.2f s: tile %d,%d -> %s after %.2f s, why %02x, boxes %d\n", t / 40.0,
                                q % h->mask.tilesX(), q / h->mask.tilesX(), w ? "3D" : "2D", (t - last[q]) / 40.0,
                                h->mask.why(q), h->boxCount());
                if ((int64_t)t - last[q] < minGap) { minGap = (int64_t)t - last[q]; gapTile = q; }
                last[q] = t; prev[q] = w;
            }
            whyAt[q] |= h->mask.why(q);
        }
        if (t == 300 * 40) {
            const int b = h->boxAt(20, 15);
            covered = b >= 0 && h->boxX(b) <= 15 && h->boxY(b) <= 10 && h->boxX(b) + h->cells(b)->nx() >= 25 &&
                      h->boxY(b) + h->cells(b)->ny() >= 20;
        }
        if (t > 240 * 40) { outSum += outsideMean(); upSum += AutoLevel(*h, 18, 16) * 1e-6; ++nAvg; }
        if (t >= 240 * 40) {                                    // after the previous tick: the box as it stands now
            const int b = h->boxAt(20, 15);
            const Cells* cb = b >= 0 ? h->cells(b) : nullptr;
            if (cb != viewCells) {
                closeView(t);
                ++changesInWindow;
                viewCells = cb;
                if (cb) {
                    view = std::make_unique<Scene>("G-auto", h->g, *h->cells(b), *h->coupled(b), h->boxX(b), h->boxY(b));
                    viewFrom = t; viewX1 = h->boxX(b) + cb->nx() - 1; viewY1 = h->boxY(b) + cb->ny() - 1;
                }
            }
            if (view) MeasureStep(*view);
        }
        // SWE_G_MAP=<s>[,<s>...]: the level map at those seconds (cm; 2D surface, 3D volume level in [ ], '#' dry or
        // rock), and the cells of the column in the middle of each box's north edge
        if (const char* mp = std::getenv("SWE_G_MAP")) {
            bool at = false;
            for (const char* q = mp; *q;) { if ((int)(std::atof(q) * 40) == t) at = true; while (*q && *q != ',') ++q; if (*q) ++q; }
            if (at) {
                std::printf("  G map %.2f s (cm):\n", t / 40.0);
                for (int j = 29; j >= 0; --j) {
                    std::printf("   %2d", j);
                    for (int i = 0; i < 40; ++i) {
                        const int64_t l = AutoLevel(*h, i, j);
                        if (l < 0) std::printf("    #");
                        else std::printf(h->boxAt(i, j) >= 0 ? " [%3d" : "  %3d", (int)(l / 10000));
                    }
                    std::printf("\n");
                }
                for (int b = 0; b < h->boxCount(); ++b) {
                    const Cells& cc = *h->cells(b);
                    const int ci = cc.nx() / 2, cj = cc.ny() - 1;
                    std::printf("   box %d col (%d, %d):", b, h->boxX(b) + ci, h->boxY(b) + cj);
                    for (int k = 0; k < cc.nz(); ++k)
                        if (!cc.solid(ci, cj, k))
                            std::printf(" k%d f %d s%d H %lld vy %.3f;", k, cc.fillUm(ci, cj, k), (int)cc.supported(ci, cj, k),
                                        (long long)cc.headUm(ci, cj, k), cc.velE9(ci, cj, k, 1) * 1e-9);
                    std::printf("\n");
                    if (h->boxY(b) + cc.ny() < 30)
                        std::printf("   2D north of it: h %d v %.3f\n", h->g.depthUm(h->boxX(b) + ci, h->boxY(b) + cc.ny()),
                                    h->g.velYMmS(h->boxX(b) + ci, h->boxY(b) + cc.ny()) * 1e-3);
                }
                // the building's columns: room, stairwell, inside and outside a window and the door
                for (auto [ci2, cj2] : { std::pair<int, int>{ 18, 16 }, { 21, 16 }, { 23, 13 }, { 24, 13 }, { 25, 13 },
                                         { 16, 14 }, { 15, 14 }, { 14, 14 }, { 25, 11 }, { 25, 12 } }) {
                    const int b = h->boxAt(ci2, cj2);
                    if (b < 0) { std::printf("   col (%d, %d) 2D: surf %lld\n", ci2, cj2, (long long)h->g.surfaceUm(ci2, cj2)); continue; }
                    const Cells& cc = *h->cells(b);
                    const int li = ci2 - h->boxX(b), lj = cj2 - h->boxY(b);
                    std::printf("   col (%d, %d):", ci2, cj2);
                    for (int k = 0; k < cc.nz(); ++k)
                        if (!cc.solid(li, lj, k))
                            std::printf(" k%d f %d s%d H %lld v %.3f,%.3f,%.3f;", k, cc.fillUm(li, lj, k), (int)cc.supported(li, lj, k),
                                        (long long)cc.headUm(li, lj, k), cc.velE9(li, lj, k, 0) * 1e-9,
                                        cc.velE9(li, lj, k, 1) * 1e-9, cc.velE9(li, lj, k, 2) * 1e-9);
                    std::printf("\n");
                }
            }
        }
        static std::string lastBoxes;
        std::string bx;
        for (int b = 0; b < h->boxCount(); ++b)
            bx += std::to_string(h->boxX(b)) + "," + std::to_string(h->boxY(b)) + "," + std::to_string(h->cells(b)->nx()) + ";";
        const bool changed = bx != lastBoxes;
        lastBoxes = bx;
        if (std::getenv("SWE_SCENE_DEBUG") && (t % 400 == 0 || (changed && (t > 200 * 40 || std::getenv("SWE_G_FROM") && t >= std::atoi(std::getenv("SWE_G_FROM")) * 40)))) { // the boxes and triggers
            std::printf("  G %3d s:", t / 40);
            for (int b = 0; b < h->boxCount(); ++b)
                std::printf(" [x %d..%d y %d..%d]", h->boxX(b), h->boxX(b) + h->cells(b)->nx() - 1, h->boxY(b),
                            h->boxY(b) + h->cells(b)->ny() - 1);
            std::printf(" |");
            for (int q = 0; q < h->mask.tileCount(); ++q)
                if (h->mask.why(q)) std::printf(" %d,%d:%02x", q % h->mask.tilesX(), q / h->mask.tilesX(), h->mask.why(q));
            // the steepest face of wet columns, not at a lid or a source (K1's test), over 0.5 m deep
            int64_t worst = 0; int wi = -1, wj = -1, wd = 0;
            for (int j = 0; j < 30; ++j)
                for (int i = 0; i < 40; ++i)
                    for (int dir = 0; dir < 2; ++dir) {
                        const int i2 = i + (dir == 0), j2 = j + (dir == 1);
                        if (i2 >= 40 || j2 >= 30) continue;
                        const ColumnProbe a = h->probe(i, j), b2 = h->probe(i2, j2);
                        if (a.depthUm < 10000 || b2.depthUm < 10000 || a.source || b2.source || a.surfUm() >= a.lidUm ||
                            b2.surfUm() >= b2.lidUm || std::max(a.depthUm, b2.depthUm) < 500000) continue;
                        const int64_t de = std::llabs(a.surfUm() - b2.surfUm());
                        if (de > worst) { worst = de; wi = i; wj = j; wd = dir; }
                    }
            std::printf(" | steepest %.3f m at (%d, %d) %s | outside %.4f m, upstairs %.4f m, ground (16, 14) %.4f m\n",
                        worst * 1e-6, wi, wj, wd ? "north" : "east", outsideMean(), AutoLevel(*h, 18, 16) * 1e-6,
                        AutoLevel(*h, 16, 14) * 1e-6);
            // EXP port ledger (never merged): the last 10 s per port class, then the ports that moved the most water
            // against the head
            if (t % 400 == 0)
                for (int b = 0; b < h->boxCount(); ++b) {
                    Cells& cc = *h->cells(b);
                    static const char* nm[4] = { "closed", "down", "free", "drowned" };
                    std::printf("   ledger box %d [x %d..%d y %d..%d]:", b, h->boxX(b), h->boxX(b) + cc.nx() - 1, h->boxY(b),
                                h->boxY(b) + cc.ny() - 1);
                    for (int m = 1; m < 4; ++m) {
                        const double* r = cc.portLedger(m);
                        std::printf(" %s net %.3f in %.3f out %.3f U %.4f KEin %.4f KEout %.4f;", nm[m], r[0], r[1], r[2], r[3], r[4], r[5]);
                    }
                    std::printf("\n");
                    std::vector<std::pair<double, int>> top;
                    for (int q = 0; q < cc.portCount(); ++q) { double o[7]; cc.portLedgerOf(q, o); top.push_back({ -o[3], q }); }
                    std::sort(top.begin(), top.end());
                    for (int n = 0; n < (int)top.size() && n < 8; ++n) {
                        double o[7]; cc.portLedgerOf(top[n].second, o);
                        int pi, pj, pk; PortDir pd;
                        cc.portFace(top[n].second, &pi, &pj, &pk, &pd);
                        static const char* dn[5] = { "W", "E", "S", "N", "D" };
                        std::printf("    port (%d, %d, k%d) %s mode %s: net %.3f in %.3f out %.3f U %.4f KEin %.4f KEout %.4f\n",
                                    h->boxX(b) + pi, h->boxY(b) + pj, pk, dn[(int)pd], nm[(int)o[6]], o[0], o[1], o[2], o[3], o[4], o[5]);
                    }
                    cc.resetPortLedger();
                }
        }
    });
    closeView((int)std::lround(runS * 40));
    PrintAuto(*h, "G", first);
    std::printf("[ swe auto G ] shrinks refused (seam step over %.0f mm): %lld box-ticks\n",
                h->mask.config().shrinkStepUm * 1e-3, (long long)h->shrinkRefusals());
    const double out = nAvg ? outSum / nAvg : 0, upper = nAvg ? upSum / nAvg : 0;
    std::printf("[ swe auto G ] boxes at most %d at once; shortest time between two tier changes of one tile %.2f s (tile %d, "
                "x %d y %d, triggers seen %02x)\n", maxBoxes, minGap / 40.0, gapTile, gapTile >= 0 ? gapTile % h->mask.tilesX() : -1,
                gapTile >= 0 ? gapTile / h->mask.tilesX() : -1, gapTile >= 0 ? whyAt[gapTile] : 0);
    std::printf("[ swe auto G ] 240-400 s: the building's box changed %d times (longest still %.1f s); seam step, worst of the "
                "%d still intervals of 10 s or more: %.1f mm time-averaged (instantaneous max %.1f); means: outside 2D "
                "(area) %.4f m, upstairs %.4f m\n", changesInWindow, longest / 40.0, measured, worstMean * 1e-3,
                worstInst * 1e-3, out, upper);
    EXPECT_EQ(h->worstLedgerUm(), 0);
    EXPECT_TRUE(covered) << "the building's box covers the hand box once the flood is in the building";
    EXPECT_GT(upper, 4.2) << "the flood reaches the upper storey";
    // Gate (G seam pass): no tile changes tier twice within 10 s, over the whole 400 s. Pass n: 3.77 s (tile (0, 0) after
    // the source stopped) and the building's box changed 23 times in 240-400 s. With the probe's depth the column's
    // volume (an underfilled cell no longer hides the water above it) and the conditional shrink (a box shrinks only if
    // the columns it gives back stand within 1 cm of their neighbours; TierConfig::shrinkStepUm): 16.95 s, 13 changes.
    EXPECT_GE(minGap, 400) << "flip-flop gate: 10 s between two tier changes of one tile";
    // Gate (#4176 S0): the seam step over the building's still intervals in 240-400 s under 1 cm, time-averaged, as the
    // hand G's. 3.8 mm (sandbox -O1) once a free-surface side port's inflow memory is advected from upwind (swe3d
    // passFaces) and the seam momentum mixes into the 2D column (Grid::addSeamMomentum); 42.0 mm before, with a surface
    // slab at the south seam running at 3.6-4.0 m/s. Still a study, not gated: inside at the outside level.
    EXPECT_GT(measured, 0) << "at least one still interval of 10 s";
    EXPECT_LT(worstMean, 10000) << "gate: the seam step under 1 cm, time-averaged";
    // G seam pass (sandbox -O1): worst still interval 350.9 mm (pass n 268.5). The step is not made by the demote
    // (rebuild already gives a column its cells' total water) or the shrink (it now happens only at <= 10 mm): a box
    // shrunk at a 1 cm step stands ~5 cm above the 2D side 18 s later and ~0.5 m 25 s later, K1 fires and it grows back.
    // The 3D side gains water through its open lateral seam in deep water: a flat 5.2 m lake, 40 x 30, its east half a
    // held box, a 5 cm bump on the 2D side's west edge: the box's mean level 5.215 -> 5.318 m and the 2D's 5.195 ->
    // 5.092 m over 120 s (5.215 -> 5.241 with Config3::seamMomentum off), and the same lake all-3D (no seam) keeps a
    // growing vertical motion (|vz| up to 6.2 m/s at 120 s). The next step is in the 3D cells' vertical dynamics in
    // deep open water (swe3d), not in the tier switching. SWE_G_MAP=<s>,... prints the level map and a seam column.
    // S0 vz pass (swe3d: a supported slab drains down through the whole face; Swe3Deep.LakeHoldsLevel): the all-3D lake
    // now holds within 0.1 mm and |vz| 0.15 mm/s, but the seam pump stays (box 5.205 -> 5.326 m at 90 s, 2D -> 5.084 m;
    // with seamMomentum off 5.274 m at 60 s): it is in the lateral port, not the vertical dynamics. Scene G: worst still
    // interval 244.0 mm (instantaneous max 521.4), shortest gap 14.70 s, 8 box changes in 240-400 s.
    // S0 seam pump pass (swe3d: a drowned side port takes inflow at the cell's velocity; SweHybrid.SeamLakeHoldsLevel):
    // the lake across the seam holds its level (box over the last 60 s 0.07 mm off, was 122 mm), and the building's box
    // no longer changes in 240-400 s (0 changes, shortest gap 228.6 s), but the seam step is 298.2 mm (instantaneous
    // max 393.9): the inside stays low, upstairs 4.964 m against 5.138 m outside (with the cell's velocity on every side
    // face 96.9 mm, but then the hand G's door and windows stood 25.9 mm, gate 10 mm). So the step here is the inside
    // not filling to the outside level, not a pump; still a study (superseded: the fill pass below measures 3.8 mm
    // time-averaged, gate 10 mm).
    // G fill pass (staging 5ba0070b, sandbox -O1; the gate above passes: 3.8 mm, instantaneous max 12.6, 0 box changes):
    // the inside does reach the outside level, late. The upstairs (18, 16) stands 5.050 m at 250 s against 5.201 outside,
    // 5.181 at 330 s, 5.192 at 390 s (outside 5.194): a lag with a time constant of about 35 s (a rough orifice estimate
    // for the two windows and the stairwell gives a few seconds, not measured); hence the 240-400 s means 5.154 against 5.196. Hypothesis: the
    // full cells' sideways velocity mix (passLimit `mix`, a Laplacian of 1/16 per substep) throttles the flow through
    // the openings, rather than the tier switch or the seam; the A/B runs below point that way, but none isolates the
    // seam or the tier switch. Measured A/Bs, each reverted:
    // - full cells mixing sideways biharmonic as slabs do: upstairs 5.227 m against 5.195 (overshoot), the box never
    //   shrinks (56 tiles 3D) and the deep water speckles +-5 cm; seam step 29.8 mm (gate fails).
    // - half Laplacian + half biharmonic: upstairs 5.1941 against 5.1943 (filled by ~280 s) but a standing 0.2 m slope
    //   off the building's north-east corner (an eddy the 2D side does not share) and the room 1.8 cm over the outside;
    //   seam step 18.7 mm (gate fails).
    // - only the face-normal component half biharmonic (shear kept): gate passes (7.3 mm), upstairs 5.157 (no gain).
    // So the shear part of the mix may both throttle the openings and keep the box's eddies as weak as the 2D side's;
    // the next step is a mix that tells the two apart (e.g. Manning-like drag on the 3D side's open water matching the 2D
    // grid's, so the Laplacian can be lowered), not a change to the seam. SWE_SCENE_DEBUG prints the levels every 10 s.
    // Fill pass 2 (exp/fill-4176-knobs, sandbox -O1; 19 configs, never merged): lowering the full cells' mix to 1/32 or
    // 1/64 (side and/or vertical, with or without a Manning drag matched to the 2D law) fills the room fast, but with the
    // building's box in 2D water the room then overfills by 3-17 cm for 60-150 s (a 0.3-0.5 m step at the east windows,
    // the 2D outside 1 cm low; the cells outside the east wall 1 m off hydrostatic at 0.1-0.3 m/s: a slot-pressure
    // slosh). Seam step 16-31 mm (gate fails). With the whole domain 3D the same mix fills within 1-2 mm. A bulk damping
    // of the slot (explicit head term) went unstable. Mechanism: measured, not proven. Best next hypothesis: the 1/16
    // mix hides a seam-fed pump; find it first (per-port ledger of net inflow, free-surface vs drowned ports, and
    // seamMomentum off), then lower the mix.
}

TEST(SweScenesAuto, H_UBendBetweenPools) {
    auto h = MakeAutoScene('H');
    ASSERT_TRUE(h->hasBox()) << "G1: the full tunnel promotes at set-up";
    const double vol = h->totalUm() * 1e-6;
    auto v = RunAuto(*h, "H-auto", 300, 240, [](int) {});
    ASSERT_TRUE(v);
    PrintAuto(*h, "H", 0);
    const double K = h->cells()->config().slotK, L = (vol - 48.0 + 48.0 / K) / (30 * 8 + 4 * 8 + 48.0 / K);
    const double w = AutoLevel(*h, 5, 4) * 1e-6, e = AutoLevel(*h, 34, 4) * 1e-6;
    std::printf("[ swe auto H ] west pool %.4f m, east pool %.4f m, expected %.4f m; seam step %.1f mm time-averaged over "
                "240-300 s (top-cell surface %.1f; instantaneous max %.1f)\n", w, e, L, Mm(MeanStepUm(*v)),
                Mm(MeanStepUm(*v, true)), Mm(v->worstStepUm));
    DumpPairs(*v);
    EXPECT_EQ(h->worstLedgerUm(), 0);
    ExpectCovers(*h, 15, 0, 25, 8);
    EXPECT_NEAR(w, e, 0.01);
    EXPECT_NEAR(w, L, 0.001);
    EXPECT_LT(MeanStepUm(*v), 10000) << "gate: under 1 cm, time-averaged, across the seams";
    EXPECT_LT(v->worstStepUm, 150000);
}

TEST(SweScenesAuto, HashesOneFourEight) {
    JobSystem js4(4), js8(8);
    for (auto [id, sec] : { std::pair<char, double>{ 'E', 40 }, { 'G', 90 }, { 'H', 20 } }) {
        auto run = [&, id = id, sec = sec](JobSystem* js) {
            auto h = MakeAutoScene(id);
            h->setJobs(js);
            for (int t = 0; t < (int)(sec * 40); ++t) { AutoSceneEvents(*h, id, t); h->tick(); }
            EXPECT_EQ(h->worstLedgerUm(), 0) << id;
            EXPECT_TRUE(h->hasBox()) << id;
            return h->stateHash();
        };
        uint64_t a = run(nullptr), b = run(&js4), c = run(&js8);
        std::printf("[ swe auto %c ] hash after %.0f s: 1 thread %016llx, 4 %016llx, 8 %016llx\n", id, sec,
                    (unsigned long long)a, (unsigned long long)b, (unsigned long long)c);
        EXPECT_EQ(b, a) << id;
        EXPECT_EQ(c, a) << id;
    }
}

} // namespace
#endif
