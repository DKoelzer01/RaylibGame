#ifdef RAYLIBGAME_UNIT_TESTS
// (#2516, plan A3, docs/notes/terrain-a3-rock.md) The offline prototype of stored 3D rock: its tests, and the run on one site:
//   RAYLIBGAME_ROCK3D=b|run|measure RAYLIBGAME_ROCK3D_SITE=gorge|bend|chute RAYLIBGAME_ROCK3D_EXPORT=<file.rgbp> RAYLIBGAME_ROCK3D_FIELDS=<stacksim
//   --out> RAYLIBGAME_ROCK3D_OUT=<folder> game_tests --gtest_filter=Rock3d.Site
// b: the river and B only, no wear. run: every pass line, pictures and the packed bricks. measure: run without the tilings; lines: that without
// pictures; pictures, wide, side: near and along the river, from 50 m, or along both valley sides, without the slow lines; bytes: only the
// tilings. The sandbox stops a command after 15 min and pictures are slow on a busy machine, so with the wall step: lines + bytes, pictures,
// wide, side.
// RAYLIBGAME_ROCK3D_SITE=made|made-bend: a made-up valley of a site's size, to try the run itself; it says nothing about the sites.
// RAYLIBGAME_ROCK3D_WALL=1: with the wall step (page, sections 8 and 9), else set 1. ground: b, and how much steep ground there is, no wear.
// section, with RAYLIBGAME_ROCK3D_METRE and _BANK=left|right: the wall step on the bricks round ONE section (6 m of river either way, one
// bank), beside rock3d_wall.py's section mode; not the site. counts: the river page's counts (terrain-a3-river.md): where its rule would open,
// and its new lines read on the state of set 1 with the wall step (RAYLIBGAME_ROCK3D_WALL=1), whose brick hash is printed.
// RAYLIBGAME_ROCK3D_RIVER=1 (with the wall step): the river page's rule, flood + 1 m, fade 10 m, one never-rising level, 100 m worked past
// each end. =2: with the river page's second round (section 13): bed edge, ramp of the steep test, no wear under 0.25 m. =3: that without the 0.25 m and with the ribs' cure (section 18). cost (=3): the cure against the same state without it, in turns. Pictures without the view down the river (along: that alone); side-left, side-right: one valley side. The cameras stay those of the 12-31 run: they are chosen on its state, built again. time: seconds per km, three runs.
#include <gtest/gtest.h>
#include <chrono>
#include <cstdlib>
#include <raylib.h>
#ifndef _WIN32
#include <sys/resource.h>
#endif
#include "rock3d_counts.h"
#include "rock3d_dry.h"

namespace {

using namespace stack::rock3d;
using stack::Beds;
using stack::Sequences;

// A straight river along x with a bank of 35 degrees (or `slope` permille) on either side; the shale top `over` mm over the water at 100 m.
struct Made {
    Ground gr; River rv; Set s; Rect all{ 0, 0, 0, 0 };
    // tall: mm over the bed where the bank ends in a plain; shelf: a flat step 4.5 m over the water (too low a rise to be steep ground), m wide, before the bank goes on
    explicit Made(int64_t over, int64_t area = 70000, int slope = 700, int tall = 1000000, int shelf = 0) {
        gr.g = { 0, 0, 2, 141, 141 };
        const size_t n = 141 * 141; gr.h.resize(n); gr.water.assign(n, bakedfile::kNoLevel); gr.bed.resize(n); gr.seq.assign(n, 0); gr.massive.assign(n, -1);
        int seq = -1, top = 0; // a sequence with 6 m of shale under 4 m of hard sandstone
        for (int q = 0; q < Sequences::STEPS && seq < 0; ++q) for (int y = 6; y + 4 < Sequences::TALL && seq < 0; ++y) {
            bool ok = true; for (int k = -6; k < 4; ++k) ok = ok && Beds().hard[q][y + k] == (k < 0 ? 150 : 650);
            if (ok) { seq = q; top = y; }
        }
        for (int j = 0; j < 141; ++j) for (int i = 0; i < 141; ++i) {
            const size_t k = (size_t)j * 141 + i; const int d = std::abs(j * 2 - 140);
            const int rise = std::max(0, d - 9) * slope; gr.h[k] = 98000 + std::min(tall, shelf ? std::max(std::min(rise, 6500), rise - shelf * slope) : rise); if (gr.h[k] < 100000) gr.water[k] = 100000;
            gr.bed[k] = 100000 + (int32_t)over - top * 1000; gr.seq[k] = (uint8_t)std::max(0, seq);
        }
        for (int k = 0; k <= 200; ++k) { Place p; p.p = { 40000 + k * 1000, 140000 }; p.ux = 1024; p.area = area; p.fall = 6000; p.half = 120; p.depth = 1200; p.level = 100000; rv.line.push_back(p); }
        rv.first = 70; rv.last = 130;
        all = { 144, 184, 416, 376 };
    }
    Built build(int threads = 1, int tile = 0, int shift = 0, bool back = false) const { return Build(gr, rv, s, all, s.rounds, threads, tile, shift, back); }
};

TEST(Rock3d, SetOneIsThePages) {
    EXPECT_EQ(Weakness(150), 1024); EXPECT_EQ(Weakness(350), 503); EXPECT_EQ(Weakness(550), 198); EXPECT_EQ(Weakness(650), 108); EXPECT_EQ(Weakness(850), 18); EXPECT_EQ(Weakness(1000), 1);
    EXPECT_EQ(Shade(0), 1024); EXPECT_EQ(Shade(3), 609); EXPECT_EQ(Shade(4), 512); EXPECT_EQ(Shade(8), 256);
    EXPECT_EQ(Quant(0), 0); EXPECT_EQ(Quant(1), 1); EXPECT_EQ(Quant(-1), 0); EXPECT_EQ(Quant(500), 7); EXPECT_EQ(Quant(-500), -8);
    for (int64_t c = -500; c < 500; ++c) { const int64_t d = Joint(c + 1, 0, 5) - Joint(c, 0, 5); EXPECT_TRUE(d == 0 || d == 1) << c; } // every cell has one joint block
}

TEST(Rock3d, GroundIsReadExactly) {
    const Made m(2500);
    for (int j = 5; j < 130; j += 7) for (int i = 5; i < 130; i += 11) EXPECT_EQ(m.gr.height(i * 4, j * 4), m.gr.h[(size_t)j * 141 + i]);
    EXPECT_EQ(m.gr.height(101, 401), (m.gr.height(100, 400) * 3 + m.gr.height(100, 404)) / 4); // a plane between its nodes
}

std::string Cut(const Look& l, int64_t X, int64_t y0, int64_t y1, int64_t z0, int64_t z1) { // rock s shale, S sandstone, B block, . gone, blank air
    std::string t;
    for (int64_t z = z1; z >= z0; --z) { for (int64_t y = y0; y < y1; ++y) { bool k = false; const uint8_t c = l.code(X, y, z, &k); t += l.rock(X, y, z) ? k ? 'B' : c == SHALE ? 's' : c == SANDSTONE ? 'S' : 'o' : l.high[l.col(X, y)] > z * CELL ? '.' : ' '; } t += '\n'; }
    return t;
}

// 54 degrees: on a flat bank the roof's thin end does not hold
TEST(Rock3d, ShaleGoesBackUnderAHardBed) {
    const Made m(3500, 70000, 1400); const Built b = m.build(); const Look l(m.gr, m.rv, m.s, m.all, b);
    SCOPED_TRACE(Cut(l, 280, 285, 325, 198, 216) + TextFormat("worn %d fell %d carried %d lying %d", (int)b.n.worn, (int)b.n.fell, (int)b.n.carried, (int)b.n.lying));
    double deepest = 0; for (const Roof& r : l.overhangs(1, true)) deepest = std::max(deepest, r.depth);
    EXPECT_GT(deepest, 2); EXPECT_LT(deepest, 6);
    double reach = 0; for (const Roof& r : l.overhangs(1)) reach = std::max(reach, r.depth);
    EXPECT_GE(reach, deepest); EXPECT_LT(reach, 6); // the page's measure keeps the inner end of a wedge
    EXPECT_EQ(l.floating(), 0);
    EXPECT_EQ(b.n.fell - b.n.again, b.n.lying + b.n.carried);
    Made one(3500, 70000, 1400); one.gr.oneRock = true; const Built c = one.build(); const Look k(one.gr, one.rv, one.s, one.all, c);
    double control = 0; for (const Roof& r : k.overhangs(0.5)) control = std::max(control, r.depth);
    EXPECT_LE(control, 1.5);
}

// wall step off and no discharge: 0 cells changed
TEST(Rock3d, NoRiverNoWear) { const Made m(2500, 0); const Built b = m.build(); EXPECT_EQ(m.s.wall, 0); EXPECT_TRUE(b.bricks.empty()); EXPECT_EQ(b.n.worn, 0); EXPECT_EQ(b.n.fell, 0); }

TEST(Rock3d, OneFaceOfShaleAtTheCapGoesFourMetres) {
    const Made m(9000); const Built b = m.build(); const Look l(m.gr, m.rv, m.s, m.all, b);
    EXPECT_NEAR(l.back(100, false), 4.0, 0.6); EXPECT_NEAR(l.back(100, true), 4.0, 0.6);
}

TEST(Rock3d, SameBytesInAnyTilesAndThreads) {
    const Made m(2500); const std::vector<uint8_t> a = Bytes(m.build().bricks);
    EXPECT_EQ(a, Bytes(m.build(8, 128).bricks)); EXPECT_EQ(a, Bytes(m.build(3, 128, 0, true).bricks)); EXPECT_EQ(a, Bytes(m.build(8, 96, 32).bricks));
}

TEST(Rock3d, CutHatchesOnlyWhatWent) { // and before any wear nothing went
    const Made m(2500); const Built none, b = m.build(); const Look before(m.gr, m.rv, m.s, m.all, none), after(m.gr, m.rv, m.s, m.all, b);
    auto hatch = [](const Pic& p) { int n = 0; for (size_t k = 0; k < p.rgb.size(); k += 3) n += p.rgb[k] == 250 && p.rgb[k + 1] == 214 && p.rgb[k + 2] == 208; return n; };
    EXPECT_EQ(hatch(Section(before, 100, 32, 4, 14)), 0); EXPECT_GT(hatch(Section(after, 100, 32, 4, 14)), 100);
}

TEST(Rock3d, NoSeamBesideABrick) { // where a neighbour has no brick, a brick's outer samples are the ground's own
    const Made m(2500); const Built b = m.build(); const Look l(m.gr, m.rv, m.s, m.all, b); int64_t wrong = 0;
    for (const Brick3& q : b.bricks) if (!l.at.count({ q.x + 1, q.y, q.z })) for (int k = 0; k < 64; ++k) {
        const int64_t X = q.x * 8 + 7, Y = q.y * 8 + (k & 7), Z = q.z * 8 + (k >> 3);
        wrong += std::abs(l.dist(X, Y, Z) - Quant(std::clamp<int64_t>(m.gr.height(X, Y) - Z * CELL, -CELL, CELL))) > 8;
    }
    EXPECT_EQ(wrong, 0);
}

uint64_t Hash(const std::vector<uint8_t>& b) { uint64_t h = 1469598103934665603ull; for (uint8_t v : b) h = (h ^ v) * 1099511628211ull; return h; }
double Deepest(const Look& l, double clear) { double d = 0; for (const Roof& r : l.overhangs(clear)) d = std::max(d, r.depth); return d; }
bool Adds(const Counts& n) { return n.dry + n.fell - n.again == n.lying + n.carried; } // scree: nothing lost, nothing made
Set Walled() { Set s; s.wall = 8; return s; }

TEST(Rock3dWall, OffIsSetOne) { // the bytes of the code before the wall step was in it (9aa9beece)
    EXPECT_EQ(Set{}.wall, 0);
    EXPECT_EQ(Hash(Bytes(Made(2500).build().bricks)), 0xd1c5d3b85732cdebull); EXPECT_EQ(Hash(Bytes(Made(3500, 70000, 1400).build().bricks)), 0x101679277ef31320ull); EXPECT_EQ(Hash(Bytes(Made(9000).build().bricks)), 0x137424b3998a3851ull);
}

TEST(Rock3dWall, SteepGroundIsThePages) { // over 690 permille on 10 m, begun within 40 m
    auto bank = [](const Made& m, int within = REACH * 1000) { return SteepBank([&](int64_t X, int64_t Y) -> int64_t { return m.gr.height(X, Y); }, m.rv.line[100].p, 0, 1000, m.s.bank, within); };
    const Bank b = bank(Made(9000, 0, 700, 16000)); // rises 700 permille from 9 m to 16 m over the bed: ends 22.9 m further on
    EXPECT_NEAR(b.first, 19, 1); EXPECT_NEAR(b.end, 64, 2);
    EXPECT_EQ(bank(Made(9000, 0, 680, 16000)).first, -1);
    const Made off(9000, 0, 700, 16000, 40); EXPECT_LT(bank(off).end, 2 * REACH); EXPECT_EQ(bank(off).first, -1); // 6.5 m of rise, then the shelf, the wall begins past 40 m
    EXPECT_GT(bank(off, OUTER * 1000).first, 2 * REACH);
}

TEST(Rock3dWall, ShaleWeathersBackAsThePageReckons) { // 3.75 m in 8 rounds, with no discharge at all
    Made m(20000, 0, 1000, 16000); m.s = Walled(); const Built none, b = m.build(); const Look before(m.gr, m.rv, m.s, m.all, none), l(m.gr, m.rv, m.s, m.all, b); const WallLook wl(before, l);
    for (int side = 0; side < 2; ++side) { const auto w = wl.way(100, side); double sum = 0; for (int64_t Z = 203; Z <= 210; ++Z) sum += (WallLook::first(l, w, Z, 160) - WallLook::first(before, w, Z, 160)) / 2; EXPECT_NEAR(sum / 8, 3.75, 0.5) << side; }
    EXPECT_GT(b.n.dry, 1000); EXPECT_TRUE(Adds(b.n)); EXPECT_EQ(l.floating(), 0);
    const auto e = wl.edges(); EXPECT_LE(e.seam, 0.5); EXPECT_LE(e.bed, 0.13);
    Made river(20000, 70000, 1000, 16000); river.s = Walled(); EXPECT_EQ(Bytes(Build(river.gr, river.rv, river.s, river.all, 0).bricks), Bytes(b.bricks));
}

TEST(Rock3dWall, NoSteepGroundNoWallStep) { Made m(20000, 0, 680, 16000); m.s = Walled(); const Built b = m.build(); EXPECT_TRUE(b.bricks.empty()); EXPECT_EQ(b.n.worn, 0); }

// without discharge the river's rounds change nothing after the wall step: a code check, not evidence about the rule
TEST(Rock3dWall, NoDischargeTheRiversRoundsChangeNothing) {
    for (int shelf : { 0, 12 }) {
        Made m(3500, 0, 1000, 18000, shelf); m.s = Walled(); const Built b = m.build(), wallOnly = Build(m.gr, m.rv, m.s, m.all, 0);
        EXPECT_FALSE(b.bricks.empty()) << shelf; EXPECT_EQ(Bytes(b.bricks), Bytes(wallOnly.bricks)) << shelf;
    }
}

TEST(Rock3dWall, ScreeLiesOnAShelfAndAddsUp) {
    Made m(20000, 0, 1000, 22000, 12); m.s = Walled(); const Built none, b = m.build(); const Look before(m.gr, m.rv, m.s, m.all, none), l(m.gr, m.rv, m.s, m.all, b);
    EXPECT_GT(b.n.lying, 200) << "carried " << b.n.carried; EXPECT_TRUE(Adds(b.n)); EXPECT_EQ(l.floating(), 0);
    double most = 0; for (int64_t y = 320; y < 340; ++y) most = std::max(most, WallLook::surface(l, 280, y) - WallLook::surface(before, 280, y)); // the shelf's inner end came up
    EXPECT_GT(most, 0.5);
}

TEST(Rock3dWall, DeeperRoofsUnderAHardBedAndNoneInOneRock) {
    Made m(3500, 70000, 1000, 14000), set1(3500, 70000, 1000, 14000); m.s = Walled();
    const Built b = m.build(), a = set1.build(); const Look l(m.gr, m.rv, m.s, m.all, b), k(set1.gr, set1.rv, set1.s, set1.all, a);
    EXPECT_GE(Deepest(l, 1), 2); EXPECT_GT(Deepest(l, 1), Deepest(k, 1)); EXPECT_LE(Deepest(l, 1), 6); EXPECT_EQ(l.floating(), 0); EXPECT_TRUE(Adds(b.n));
    m.gr.oneRock = true; const Built c = m.build(); EXPECT_LE(Deepest(Look(m.gr, m.rv, m.s, m.all, c), 0.5), 1.5);
}

TEST(Rock3dWall, SameBytesInAnyTilesAndThreads) {
    for (int shelf : { 0, 12 }) {
        Made m(3500, 70000, 1000, 18000, shelf); m.s = Walled(); const Built whole = m.build(); const std::vector<uint8_t> a = Bytes(whole.bricks); EXPECT_GT(a.size(), 10000u); if (shelf) EXPECT_GT(whole.n.lying, 200); // scree that stays is in it
        EXPECT_EQ(a, Bytes(m.build(8, 128).bricks)); EXPECT_EQ(a, Bytes(m.build(3, 128, 0, true).bricks)); EXPECT_EQ(a, Bytes(m.build(8, 96, 32).bricks));
    }
}

// ---- the river page's rule ----
struct MadeRiver : Made { // the hard bed's foot 3.5 m over the water up to x = 140 m; from there 20 m, so closed
    explicit MadeRiver(int32_t level = 100000) : Made(3500, 70000, 1000, 14000) {
        s.wall = 8; s.river = true; for (Place& p : rv.line) p.level = level;
        for (int j = 0; j < 141; ++j) for (int i = 70; i < 141; ++i) gr.bed[(size_t)j * 141 + i] += 16500;
        Open(gr, rv, s);
    }
};

TEST(Rock3dRiver, OneLevelNeverRises) {
    Made m(3500); m.rv.line[50].level = 99000; m.rv.line[120].level = 100700; OneLevel(m.rv);
    EXPECT_EQ(m.rv.line[50].level, 100700); EXPECT_EQ(m.rv.line[121].level, 100000); for (size_t k = 1; k < m.rv.line.size(); ++k) EXPECT_LE(m.rv.line[k].level, m.rv.line[k - 1].level);
}

TEST(Rock3dRiver, StrengthGoesUpOverTenMetres) {
    const MadeRiver m; for (int side = 0; side < 2; ++side) {
        int last = -1; for (int k = 0; k < (int)m.rv.line.size(); ++k) if (m.rv.line[(size_t)k].open[(size_t)side]) last = k;
        ASSERT_GT(last, 80); ASSERT_LT(last, 110);
        for (int d = 0; d < 20; ++d) EXPECT_EQ(m.rv.line[(size_t)(last - d)].open[(size_t)side], std::min(10, d + 1) * 1024 / 10);
        EXPECT_EQ(m.rv.line[0].open[(size_t)side], 102);
    }
}

TEST(Rock3dRiver, NothingGoesFromAClosedBankOrUnderTheWater) {
    for (int level : { 100000, 100190, 100490, 101200 }) { // the floor at the level or up to 1/16 m over it, wherever the level lies in a cell
        const MadeRiver m(level); const Built none, b = m.build(); const Look before(m.gr, m.rv, m.s, m.all, none), l(m.gr, m.rv, m.s, m.all, b); ASSERT_FALSE(b.bricks.empty());
        int64_t closed = 0, under = 0, cut = 0; double wet = 0; std::vector<double> floors;
        for (int64_t Y = m.all.y0; Y < m.all.y1; ++Y) for (int64_t X = m.all.x0; X < m.all.x1; ++X) {
            const int k = l.near[l.col(X, Y)]; if (k < 0) continue;
            const bool open = m.rv.line[(size_t)k].open[l.right(X, Y, k)];
            for (int64_t Z = 180; Z < 260; ++Z) { const int d = l.dist(X, Y, Z) - before.dist(X, Y, Z); closed += !open && d < 0; cut += d < 0; }
            const double a = WallLook::surface(before, X, Y), z = WallLook::surface(l, X, Y), w = level / 1000.0; under += std::abs(std::min(a, w) - std::min(z, w)) > 0.001;
            if (open && a - z > 1 && z < w + 0.4) { wet = std::max(wet, w - z); floors.push_back(z - w); }
        }
        EXPECT_EQ(closed, 0) << level; EXPECT_EQ(under, 0) << level; EXPECT_GT(cut, 1000) << level; EXPECT_LE(wet, 0.0) << level; ASSERT_GT(floors.size(), 100u); EXPECT_GE(std::count_if(floors.begin(), floors.end(), [](double v) { return v <= 0.0626; }) / (double)floors.size(), 0.8) << level; // the rest: the wall's foot, half worn cells
        EXPECT_EQ(l.floating(), 0) << level; EXPECT_TRUE(Adds(b.n)) << level;
    }
}

TEST(Rock3dRiver, SameBytesInAnyTilesAndThreads) {
    const MadeRiver m(100190); const std::vector<uint8_t> a = Bytes(m.build().bricks); EXPECT_GT(a.size(), 10000u);
    EXPECT_EQ(a, Bytes(m.build(8, 128).bricks)); EXPECT_EQ(a, Bytes(m.build(3, 128, 0, true).bricks)); EXPECT_EQ(a, Bytes(m.build(8, 96, 32).bricks));
}

TEST(Rock3dRiver, OneHardnessOpensNothing) { Made m(3500, 70000, 1000, 14000); m.s.wall = 8; m.s.river = true; m.gr.oneRock = true; Open(m.gr, m.rv, m.s); EXPECT_TRUE(m.build().bricks.empty()); }

TEST(Rock3dWall, StripeNumberAndStrictFaces) {
    auto wave = [](double high, double apart) { std::vector<double> d; for (int i = 0; i < 80; ++i) d.push_back(3 + high * std::sin(i * 0.5 / apart * 6.2831853)); return std::vector<std::vector<double>>{ d }; };
    const Even a = Stripes(wave(0.4, 2)); EXPECT_STREQ(a.says, "MISSED"); EXPECT_NEAR(std::fmod(a.apart, 2), 0, 0.01); EXPECT_GT(a.back, 0.9);
    EXPECT_STREQ(Stripes(wave(0.17, 2)).says, "near, look at the picture"); EXPECT_STREQ(Stripes(wave(0.05, 2)).says, "met");
    EXPECT_STREQ(Stripes({ std::vector<double>(30, 3.0) }).says, "too little to say"); EXPECT_STREQ(Stripes({ std::vector<double>(60, 3.0) }).says, "met");
    for (int slope : { 700, 1400, 2500 }) { const Made m(9000, 0, slope, 12000); const Built none; const Look l(m.gr, m.rv, m.s, m.all, none); EXPECT_EQ(WallLook::upright(l, WallLook(l, l).way(100, 1), false).high >= 2, slope == 2500) << slope; }
}

// ---- the second round (section 13) ----
Set Second(Set s) { s.bedEdge = true; s.steepFade = 10; s.thin = 250; return s; }
struct MadeSecond : MadeRiver { explicit MadeSecond(int32_t level = 100190) : MadeRiver(level) { s = Second(s); Ramp(gr, rv, s); } };

TEST(Rock3dSecond, SameBytesInAnyTilesAndThreads) {
    MadeSecond m; for (bool even : { false, true }) {
        m.s.even = even; const std::vector<uint8_t> a = Bytes(m.build().bricks); EXPECT_GT(a.size(), 10000u);
        EXPECT_EQ(a, Bytes(m.build(8, 128).bricks)); EXPECT_EQ(a, Bytes(m.build(3, 128, 0, true).bricks)); EXPECT_EQ(a, Bytes(m.build(8, 96, 32).bricks));
    }
}

TEST(Rock3dSecond, NothingUnderAQuarterMetreAndNothingFromAClosedBank) {
    const MadeSecond m; const Built none, b = m.build(); const Look before(m.gr, m.rv, m.s, m.all, none), l(m.gr, m.rv, m.s, m.all, b); ASSERT_FALSE(b.bricks.empty()); EXPECT_EQ(l.floating(), 0);
    int64_t closed = 0; int lowered = 0, film = 0;
    for (int64_t Y = m.all.y0; Y < m.all.y1; ++Y) for (int64_t X = m.all.x0; X < m.all.x1; ++X) {
        const int k = l.near[l.col(X, Y)]; if (k < 0) continue;
        if (!m.rv.line[(size_t)k].open[l.right(X, Y, k)]) for (int64_t Z = 180; Z < 260; ++Z) closed += l.dist(X, Y, Z) < before.dist(X, Y, Z);
        else lowered += WallLook::surface(before, X, Y) - WallLook::surface(l, X, Y) > 0.03;
    }
    Set thick = m.s; thick.thin = 0; const Built q0 = Build(m.gr, m.rv, thick, m.all, thick.rounds); const Look t(m.gr, m.rv, m.s, m.all, q0);
    for (int64_t Y = m.all.y0; Y < m.all.y1; ++Y) for (int64_t X = m.all.x0; X < m.all.x1; ++X) { const double a = WallLook::surface(before, X, Y), q = a - WallLook::surface(t, X, Y); film += q > 0.03 && q < 0.2 && a - WallLook::surface(l, X, Y) > 0.07; }
    EXPECT_EQ(closed, 0); EXPECT_GT(lowered, 1000); EXPECT_EQ(film, 0);
}

TEST(Rock3dSecond, UndersideLiesAtTheBedsBoundary) { // the hard bed's foot is 3.5 m over the water, 0.31 m over a sample
    Made m(3500, 70000, 1000, 14000); m.s.wall = 8; m.s.river = true; for (int32_t& v : m.gr.bed) v += 310; Open(m.gr, m.rv, m.s);
    for (bool on : { false, true }) {
        m.s.bedEdge = on; const Built b = m.build(); const Look l(m.gr, m.rv, m.s, m.all, b); std::vector<double> off;
        for (int64_t Y = m.all.y0; Y < m.all.y1; ++Y) for (int64_t X = m.all.x0; X < m.all.x1; ++X) for (int64_t Z = 204; Z < 210; ++Z)
            if (l.dist(X, Y, Z) <= 0 && l.dist(X, Y, Z + 1) > 0) off.push_back(std::abs((Z + (double)-l.dist(X, Y, Z) / (l.dist(X, Y, Z + 1) - l.dist(X, Y, Z))) * 0.5 - 103.81));
        ASSERT_GT(off.size(), 100u); std::sort(off.begin(), off.end()); printf("underside off the boundary, %s: middle %.3f, 95 %% %.3f m, %zu points\n", on ? "on" : "off", off[off.size() / 2], off[off.size() * 95 / 100], off.size());
        if (on) EXPECT_LE(off[off.size() / 2], 0.0625);
        EXPECT_EQ(l.floating(), 0);
    }
}

TEST(Rock3dSecond, RampStartsInsideTheSteepStretch) { // steep up to x = 140 m, then a gentle bank
    Made m(3500, 70000, 1000, 14000); m.s = Second(Walled()); for (int j = 0; j < 141; ++j) for (int i = 70; i < 141; ++i) m.gr.h[(size_t)j * 141 + i] = 98000 + std::max(0, std::abs(j * 2 - 140) - 9) * 300;
    const Place flat; EXPECT_EQ(flat.steep[0], 1024); Ramp(m.gr, m.rv, m.s);
    for (int side = 0; side < 2; ++side) { int last = -1; for (int k = 0; k < (int)m.rv.line.size(); ++k) if (m.rv.line[(size_t)k].steep[(size_t)side]) last = k; ASSERT_GT(last, 90); EXPECT_LE(last, 101); for (int d = 0; d < 20; ++d) EXPECT_EQ(m.rv.line[(size_t)(last - d)].steep[(size_t)side], std::min(10, d + 1) * 1024 / 10); }
}

// ---- the ribs' cure (section 18) ----
Set Cured(Set s) { s = Second(s); s.thin = 0; s.tops = true; s.hang = true; return s; }

TEST(Rock3dTops, SameBytesInAnyTilesAndThreadsAndAddsUp) {
    for (int shelf : { 0, 12 }) for (int level : { 100000, 100190 }) {
        Made m(3500, 70000, 1000, 18000, shelf); m.s.wall = 8; m.s.river = true; for (Place& p : m.rv.line) p.level = level;
        for (int j = 0; j < 141; ++j) for (int i = 70; i < 141; ++i) m.gr.bed[(size_t)j * 141 + i] += 16500;
        Open(m.gr, m.rv, m.s); m.s = Cured(m.s); Ramp(m.gr, m.rv, m.s);
        const Built b = m.build(); const std::vector<uint8_t> a = Bytes(b.bricks); EXPECT_GT(a.size(), 10000u); EXPECT_TRUE(Adds(b.n)) << b.n.dry << " " << b.n.fell << " " << b.n.again << " " << b.n.lying << " " << b.n.carried;
        EXPECT_EQ(a, Bytes(m.build(8, 128).bricks)); EXPECT_EQ(a, Bytes(m.build(3, 128, 0, true).bricks)); EXPECT_EQ(a, Bytes(m.build(8, 96, 32).bricks));
        printf("tops, shelf %d level %d: worn %lld, dry %lld, broke %lld, lying %lld, carried %lld\n", shelf, level, (long long)b.n.worn, (long long)b.n.dry, (long long)(b.n.fell - b.n.again), (long long)b.n.lying, (long long)b.n.carried);
    }
}

TEST(Rock3dTops, NothingGoesFromAClosedBankOrUnderTheWater) {
    for (int level : { 100000, 100190, 100490, 101200 }) {
        MadeRiver m(level); m.s = Cured(m.s); Ramp(m.gr, m.rv, m.s); const Built none, b = m.build(); const Look before(m.gr, m.rv, m.s, m.all, none), l(m.gr, m.rv, m.s, m.all, b); ASSERT_FALSE(b.bricks.empty());
        int64_t closed = 0, under = 0, cut = 0; double wet = 0;
        for (int64_t Y = m.all.y0; Y < m.all.y1; ++Y) for (int64_t X = m.all.x0; X < m.all.x1; ++X) {
            const int k = l.near[l.col(X, Y)]; if (k < 0) continue;
            const bool open = m.rv.line[(size_t)k].open[l.right(X, Y, k)];
            for (int64_t Z = 180; Z < 260; ++Z) { const int d = l.dist(X, Y, Z) - before.dist(X, Y, Z); closed += !open && d < 0; cut += d < 0; }
            const double a = WallLook::surface(before, X, Y), z = WallLook::surface(l, X, Y), w = level / 1000.0; under += std::abs(std::min(a, w) - std::min(z, w)) > 0.001;
            if (open && a - z > 1 && z < w + 0.4) wet = std::max(wet, w - z);
        }
        EXPECT_EQ(closed, 0) << level; EXPECT_EQ(under, 0) << level; EXPECT_GT(cut, 1000) << level; EXPECT_LE(wet, 0.0) << level; EXPECT_EQ(l.floating(), 0) << level;
    }
}

// Set::hang against the same state without it, sample by sample. changed: samples that differ; wrong: of them not rock without and air with;
// outside: of them in no floating piece of the state without; pieces, biggest: the floating pieces without and the samples in the largest.
struct Hung { int64_t changed = 0, wrong = 0, outside = 0, pieces = 0, biggest = 0, left = 0; std::vector<std::array<int64_t, 3>> at; };
Hung Compare(const Look& off, const Look& on) {
    Hung h; std::vector<std::vector<std::array<int64_t, 3>>> pieces; h.pieces = off.floating(&pieces); h.left = on.floating();
    std::set<std::array<int64_t, 3>> loose; for (const auto& p : pieces) { h.biggest = std::max<int64_t>(h.biggest, (int64_t)p.size()); loose.insert(p.begin(), p.end()); }
    for (int64_t Z = std::min(off.zl, on.zl); Z < std::max(off.zh, on.zh); ++Z) for (int64_t Y = off.all.y0; Y < off.all.y1; ++Y) for (int64_t X = off.all.x0; X < off.all.x1; ++X) {
        const int a = off.dist(X, Y, Z), b = on.dist(X, Y, Z); if (a == b) continue;
        ++h.changed; h.wrong += !(a > 0 && b <= 0); h.outside += !loose.count({ X, Y, Z }); h.at.push_back({ X, Y, Z });
    }
    return h;
}

TEST(Rock3dTops, HangingSamplesGoBackAndTwoTilesAgree) {
    int64_t all = 0;
    for (int over : { 0, 100, 200, 310, 400 }) for (int level : { 100000, 100190 }) {
        Made m(3500, 70000, 1000, 14000); m.s.wall = 8; m.s.river = true; for (Place& p : m.rv.line) p.level = level; for (int32_t& v : m.gr.bed) v += over;
        Open(m.gr, m.rv, m.s); m.s = Cured(m.s); Ramp(m.gr, m.rv, m.s);
        Set was = m.s; was.hang = false;
        const Built a = Build(m.gr, m.rv, was, m.all, was.rounds), b = m.build(); const Look off(m.gr, m.rv, was, m.all, a), on(m.gr, m.rv, m.s, m.all, b); const Hung h = Compare(off, on);
        printf("hang, bed +%d level %d: %lld samples back to air; %lld floating pieces without the rule, largest %lld samples, %lld with it\n", over, level, (long long)h.changed, (long long)h.pieces, (long long)h.biggest, (long long)h.left);
        EXPECT_EQ(h.wrong, 0); EXPECT_EQ(h.outside, 0); if (h.biggest <= 3) EXPECT_EQ(h.left, 0);
        all += h.changed; if (!h.changed) continue;
        const std::vector<uint8_t> one = Bytes(b.bricks); std::set<int> shifts; // a tile border 0 to 7 cells to either side of each such sample
        for (const auto& p : h.at) if (shifts.size() < 4) for (int64_t X : { p[0] / 8 * 8, p[0] / 8 * 8 + 8 }) shifts.insert((int)(X % 128));
        for (int shift : shifts) EXPECT_EQ(one, Bytes(m.build(8, 128, shift).bricks)) << shift;
    }
    EXPECT_GT(all, 0) << "no made case fires the rule: the test says nothing";
}

TEST(Rock3dTops, HangProbe) {
    for (int rough : { 200, 600 }) for (int dip : { 60, 220, 500 }) for (int slope : { 1000, 1600 }) for (int over : { 1500, 3500 }) {
        Made m(over, 70000, slope, 14000); m.s.wall = 8; m.s.river = true; for (Place& p : m.rv.line) p.level = 100190;
        for (int j = 0; j < 141; ++j) for (int i = 0; i < 141; ++i) { const size_t k = (size_t)j * 141 + i; m.gr.bed[k] += (i - 70) * dip; if (m.gr.h[k] > 100500) m.gr.h[k] += (int)(stack::Hash32(k * 7919ull) % (2 * rough)) - rough; }
        Open(m.gr, m.rv, m.s); m.s = Cured(m.s); Ramp(m.gr, m.rv, m.s); Set was = m.s; was.hang = false;
        const Built a = Build(m.gr, m.rv, was, m.all, was.rounds, 6), b = m.build(6); const Look off(m.gr, m.rv, was, m.all, a), on(m.gr, m.rv, m.s, m.all, b); const Hung h = Compare(off, on);
        printf("PROBE rough %d dip %d slope %d over %d: changed %lld wrong %lld outside %lld pieces %lld biggest %lld left %lld\n", rough, dip, slope, over, (long long)h.changed, (long long)h.wrong, (long long)h.outside, (long long)h.pieces, (long long)h.biggest, (long long)h.left); fflush(stdout);
    }
}

// One row of the wear's own whole numbers: mm an even face goes back in `rounds`
int64_t Inwards(const Set& s, int64_t a, int rounds, int32_t hard) {
    int64_t k = 0, lost = 0;
    for (int r = 0; r < rounds; ++r) for (int64_t left = a; left > 0;) { const int64_t wf = (int64_t)Weakness(hard) * Shade((int)k), need = CELL - lost; if (left * wf >> 20 < need) { lost += left * wf >> 20; break; } left -= ((need << 20) + wf - 1) / wf; ++k; lost = 0; }
    (void)s; return k * CELL + lost;
}

// The made slope in 3D (section 18): RAYLIBGAME_ROCK3D_SLOPE=<folder> game_tests --gtest_filter=Rock3dTops.Slope. The 2D test's valley (shale alone,
// flood 16 m over the water, without scree) beside a straight river, turned against the grid. Off the exact old slope, less the own mean over
// 4 x 4 m, root mean square over 40 m of river, both banks; the windows of the 2D test. Writes the loss as the old ribs' test does.
TEST(Rock3dTops, Slope) {
    const char* to = getenv("RAYLIBGAME_ROCK3D_SLOPE"); if (!to) GTEST_SKIP() << "a study";
    struct Case { int slope, crest, turn; }; double worst = 0; bool seen = true;
    for (const Case& q : { Case{ 250, 60, 0 }, Case{ 750, 75, 0 }, Case{ 1500, 50, 0 }, Case{ 250, 60, 20 }, Case{ 750, 75, 20 }, Case{ 750, 75, 30 } }) {
        Made m(3500); m.s = Cured(Walled()); m.s.river = true; m.s.bare = true; m.all = { 64, 64, 496, 496 }; const double C = std::cos(q.turn * 3.14159265358979 / 180), S = std::sin(q.turn * 3.14159265358979 / 180);
        for (int j = 0; j < 141; ++j) for (int i = 0; i < 141; ++i) { const size_t k = (size_t)j * 141 + i; const double d = std::abs((j * 2 - 140) * C - (i * 2 - 140) * S); m.gr.h[k] = 98000 + (int32_t)std::lround(std::max(0.0, std::min<double>(d, q.crest) - 4.5) * q.slope); m.gr.massive[k] = SHALE; m.gr.water[k] = m.gr.h[k] < 100000 ? 100000 : bakedfile::kNoLevel; }
        for (int k = 0; k <= 200; ++k) { Place& p = m.rv.line[(size_t)k]; p.p = { 140000 + (int64_t)std::lround((k - 100) * 1000 * C), 140000 + (int64_t)std::lround((k - 100) * 1000 * S) }; p.ux = (int32_t)std::lround(1024 * C); p.uy = (int32_t)std::lround(1024 * S); p.depth = 5368; }
        m.rv.first = 50; m.rv.last = 150; const Place& mid = m.rv.line[100]; const double rise = q.slope / 1000.0, x1 = 4.5 + 2 / rise, x2 = 4.5 + ((double)mid.flood(m.s) / 1000 - 98) / rise;
        const Bank bank = SteepBank([&](int64_t X, int64_t Y) -> int64_t { return m.gr.height(X, Y); }, mid.p, mid.uy, -mid.ux, m.s.bank); const double end = bank.end / 2.0, dry = bank.first < 0 ? 0 : Inwards(m.s, m.s.dry, 8, 150) / 1000.0, wet = Inwards(m.s, mid.attack(m.s, true), 8, 150) / 1000.0;
        const Built none; const Look before(m.gr, m.rv, m.s, m.all, none);
        for (bool cure : { false, true }) {
            Set s = m.s; s.tops = cure; const Built b = Build(m.gr, m.rv, s, m.all, s.rounds); const Look l(m.gr, m.rv, s, m.all, b);
            const std::vector<uint8_t> bytes = Bytes(b.bricks); const bool same = bytes == Bytes(Build(m.gr, m.rv, s, m.all, s.rounds, 6, 128).bricks); EXPECT_TRUE(same); EXPECT_EQ(b.n.lying, 0);
            std::vector<double> off((size_t)432 * 432, 0); std::vector<int32_t> v; for (int64_t Y = 64; Y < 496; ++Y) for (int64_t X = 64; X < 496; ++X) off[(size_t)((Y - 64) * 432 + X - 64)] = WallLook::surface(l, X, Y) - l.high[l.col(X, Y)] / 1000.0;
            for (int64_t Y = 120; Y < 440; ++Y) for (int64_t X = 120; X < 440; ++X) v.push_back((int32_t)std::lround((WallLook::surface(before, X, Y) - WallLook::surface(l, X, Y)) * 1000));
            if (FILE* f = fopen(TextFormat("%s/%d-%d-%s.i32", to, q.slope, q.turn, cure ? "cure" : "now"), "wb")) { fwrite(v.data(), 4, v.size(), f); fclose(f); }
            struct Part { const char* name; double lo, hi; }; // the 4 m mean lies inside; the foot ends 2.5 m short of the cut's rim, and short of the river's reach
            for (const Part& p : { Part{ "foot, river-worn", x1 + dry + wet + 1, std::min(x2 + dry + wet - 2.5, 39.0) }, Part{ "slope, dry-worn", x2 + dry + wet + 2, dry > 0 ? end - 6 : -1 } }) {
                double sum = 0, mean = 0; int n = 0; const double lo = p.lo + 2 * (C + S), hi = p.hi - 2 * (C + S);
                for (int j = 4; j < 428; ++j) for (int i = 4; i < 428; ++i) {
                    const double x = (64 + i) / 2.0 - 140, y = (64 + j) / 2.0 - 140, d = std::abs(y * C - x * S); if (std::abs(x * C + y * S) > 20 || d < lo || d > hi) continue;
                    double a = 0; for (int e = -4; e <= 4; ++e) for (int c = -4; c <= 4; ++c) a += off[(size_t)(j + e) * 432 + i + c];
                    const double r = off[(size_t)j * 432 + i] - a / 81; sum += r * r; mean -= off[(size_t)j * 432 + i]; ++n;
                }
                if (n < 200) { printf("R3 slope %.2f turned %2d %s %s: too narrow to read (%d columns)\n", rise, q.turn, cure ? "cure " : "today", p.name, n); continue; }
                const double r = std::sqrt(sum / n); printf("R3 slope %.2f turned %2d %s %s: ripple %.4f m, loss %.2f m (asked %.2f), %d columns, %.1f to %.1f m out\n", rise, q.turn, cure ? "cure " : "today", p.name, r, mean / n, (p.name[0] == 'f' ? dry + wet : dry) * rise, n, lo, hi);
                if (cure) worst = std::max(worst, r); else if (q.slope < 1000) seen = seen && r > 0.03;
            }
            printf("R3 slope %.2f turned %2d %s: worn %lld cells, tiles and threads %s, bytes %016llx, %.0f MB\n", rise, q.turn, cure ? "cure " : "today", (long long)b.n.worn, same ? "same" : "DIFFERENT", (unsigned long long)Hash(bytes), b.bytes / 1048576.0);
        }
    }
    printf("R3 slope LINE 0 today's rule over 0.03 m wherever read at 0.25 and 0.75: %s\nR3 slope LINE 1 the cure 0.03 m at most everywhere: %s, worst %.4f m\n", seen ? "met" : "MISSED, the test says nothing there", worst <= 0.03 ? "met" : "MISSED", worst);
}

// The ribs' one test (section 13): RAYLIBGAME_ROCK3D_RIBS=<folder> game_tests --gtest_filter=Rock3dRibs.Slope. An even slope of shale alone
// beside a straight river that runs 20 degrees off the grid, so that crests along the contour and crests along the grid differ. Writes how far the
// top came down, mm, by column: <slope>-<wall: the wall step alone, both>-<now, even>.i32, 320 x 320 from cell 120 120.
TEST(Rock3dRibs, Slope) {
    const char* to = getenv("RAYLIBGAME_ROCK3D_RIBS"); if (!to) GTEST_SKIP() << "a study";
    for (int slope : { 250, 750 }) {
        Made m(3500); m.s = Walled(); m.s.river = true; m.all = { 64, 64, 496, 496 }; constexpr double C = 0.9396926, S = 0.3420201;
        for (int j = 0; j < 141; ++j) for (int i = 0; i < 141; ++i) { const size_t k = (size_t)j * 141 + i; const double d = std::abs((j * 2 - 140) * C - (i * 2 - 140) * S); m.gr.h[k] = 98000 + (int32_t)std::lround(std::max(0.0, d - 9) * slope); m.gr.massive[k] = SHALE; }
        for (int k = 0; k <= 200; ++k) { Place& p = m.rv.line[(size_t)k]; p.p = { 140000 + (int64_t)std::lround((k - 100) * 1000 * C), 140000 + (int64_t)std::lround((k - 100) * 1000 * S) }; p.ux = 962; p.uy = 350; p.depth = 2500; }
        m.rv.first = 50; m.rv.last = 150; const Built none; const Look before(m.gr, m.rv, m.s, m.all, none);
        for (bool even : { false, true }) for (int rounds : { 0, m.s.rounds }) {
            m.s.even = even; const Built b = Build(m.gr, m.rv, m.s, m.all, rounds); const Look l(m.gr, m.rv, m.s, m.all, b); std::vector<int32_t> v;
            for (int64_t Y = 120; Y < 440; ++Y) for (int64_t X = 120; X < 440; ++X) v.push_back((int32_t)std::lround((WallLook::surface(before, X, Y) - WallLook::surface(l, X, Y)) * 1000));
            if (FILE* f = fopen(TextFormat("%s/%d-%s-%s.i32", to, slope, rounds ? "both" : "wall", even ? "even" : "now"), "wb")) { fwrite(v.data(), 4, v.size(), f); fclose(f); }
            printf("R3 ribs slope %d %s %s: worn %lld, dry %lld, lying %lld, attack %lld mm a round, flood %.2f m over the water\n", slope, rounds ? "both" : "wall", even ? "even" : "now", (long long)b.n.worn, (long long)b.n.dry, (long long)b.n.lying, (long long)m.rv.line[100].attack(m.s, true), (m.rv.line[100].flood(m.s) - 100000) / 1000.0);
        }
    }
}

const char* Env(const char* n) { const char* v = getenv(n); return v ? v : ""; }
const SiteSpec kSites[] = { // chain nodes of rivers25 whose nearest places are the page's ends
    { "gorge", { 8500, 13350 }, { 8450, 13425 }, false, {}, {} },
    { "bend", { 4000, 11050 }, { 3950, 10925 }, false, {}, {} },
    { "chute", { 16525, 18250 }, { 16525, 18175 }, true, { 16520, 18250 }, { 16540, 18180 } },
};

// The wall step on the bricks round one section, one bank, for the comparison with rock3d_wall.py's: 6 m of river either way (more than
// the widest a bed may stand out, 5.3 m, so the unworn sides hold nothing up at the section), 10 m past the steep ground's end.
void OneSection(const Ground& gr, const River& whole, Set s, int metre, int side, const std::string& out) {
    s.runout = 6; River rv = whole; rv.first = rv.last = whole.first + metre;
    const Built none; Rect wide{ 0, 0, 8, 8 }; const Look bare(gr, rv, s, wide, none); const WallLook::Way w = WallLook(bare, bare).way(rv.first, side);
    const int end = w.bank.first >= 0 ? w.bank.end : 2 * REACH;
    auto box = [&](double from, double to, int pad) { // half metres along the way out
        const double ax = w.x + w.wx * from, bx = w.x + w.wx * to, ay = w.y + w.wy * from, by = w.y + w.wy * to; auto low = [](double v) { return stack::FloorDiv((int64_t)std::floor(v), 8) * 8; };
        return Rect{ low(std::min(ax, bx) - pad), low(std::min(ay, by) - pad), low(std::max(ax, bx) + pad) + 8, low(std::max(ay, by) + pad) + 8 };
    };
    const Rect core = box(8, end + 20, 12); wide = box(-80, end + 40, 60);
    const Built dry = Build(gr, rv, s, core, 0), both = Build(gr, rv, s, core, s.rounds);
    const Look before(gr, rv, s, wide, none), a(gr, rv, s, wide, dry), b(gr, rv, s, wide, both);
    printf("R3 section metre %d %s: water %.2f flood %.2f, attack %lld mm; steep ground %.1f to %.1f m from the middle line; computed: %lld x %lld columns of 0.5 m, 12 m of river, one bank; NOT the site\n", metre, side ? "right" : "left", w.t->level / 1000.0, w.t->flood(s) / 1000.0, (long long)w.t->attack(s, side), w.bank.first / 2.0, w.bank.end / 2.0, (long long)(core.x1 - core.x0 + 32), (long long)(core.y1 - core.y0 + 32));
    for (const auto& [l, q, what] : { std::tuple{ &a, &dry, "wall only" }, std::tuple{ &b, &both, "both" } }) {
        Roof deep; for (const Roof& r : l->overhangs(1)) if (r.depth > deep.depth) deep = r;
        Roof wider; for (const Roof& r : l->overhangs(1, false, rv.first - 2, rv.first + 2)) if (r.depth > wider.depth) wider = r;
        printf("R3 section %s: roof %.1f m (clear %.1f), over 5 m of river %.1f m (%.1f) | upright in hard rock %.1f, any %.1f m; worn %lld (dry %lld), broke %lld, scree lying %lld, carried %lld cells; longest way %.1f m; floating %lld\n", what, deep.depth, deep.there, wider.depth, wider.there,
               WallLook::upright(*l, w, true).high, WallLook::upright(*l, w, false).high, (long long)q->n.worn, (long long)q->n.dry, (long long)(q->n.fell - q->n.again), (long long)q->n.lying, (long long)q->n.carried, q->n.way / 1000.0, (long long)l->floating());
    }
    for (int64_t Z = stack::FloorDiv(w.t->level, CELL) + 1; Z * CELL <= (int64_t)(WallLook::ground(before, w, end) * 1000); ++Z)
        printf("R3 section z %.1f: %.2f %.2f %.2f\n", Z / 2.0, WallLook::first(before, w, Z, 160) / 2, WallLook::first(a, w, Z, 160) / 2, WallLook::first(b, w, Z, 160) / 2);
    if (out.empty()) return;
    for (const auto& [l, what] : { std::pair{ &before, "before" }, std::pair{ &a, "wall" }, std::pair{ &b, "both" } }) {
        Pic c = Section(*l, rv.first, 34, 3, 18);
        c.caption({ TextFormat("ONE SECTION, METRE %d, LOOKING DOWNSTREAM: %s. ONLY THE %s BANK IS WORKED OUT", metre, what, side ? "RIGHT" : "LEFT"), "LINES 1 M UP, 5 M ACROSS. BLUE: WATER. RED DASHES: FLOOD = 10 X BANKFULL: CHOSEN, NOT MEASURED" });
        stack::WritePng(out + "/section-" + what + ".png", c.w, c.h, c.rgb);
    }
}
double Now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
const char* Side(int s) { return s ? "right" : "left"; }

// The count for #6802 (rock3d_dry.h): RAYLIBGAME_ROCK3D_DRY=<name> RAYLIBGAME_ROCK3D_FIELDS=<stacksim --out>.
TEST(Rock3dDry, Count) {
    const std::string name = Env("RAYLIBGAME_ROCK3D_DRY"); if (name.empty()) GTEST_SKIP() << "a study: RAYLIBGAME_ROCK3D_DRY=<name>";
    ASSERT_TRUE(stack::rock3d::DryLayers(Env("RAYLIBGAME_ROCK3D_FIELDS"), name.c_str()));
    if (std::string(Env("RAYLIBGAME_ROCK3D")) != "layers") ASSERT_TRUE(stack::rock3d::DryCount(Env("RAYLIBGAME_ROCK3D_FIELDS"), name.c_str()));
}

TEST(Rock3d, Site) {
    const std::string mode = Env("RAYLIBGAME_ROCK3D"), name = Env("RAYLIBGAME_ROCK3D_SITE"), out = Env("RAYLIBGAME_ROCK3D_OUT");
    if (mode.empty()) GTEST_SKIP() << "a study: RAYLIBGAME_ROCK3D=b|run";
    const SiteSpec* site = nullptr; for (const SiteSpec& q : kSites) if (name == q.name) site = &q;
    const SiteSpec made{ name.c_str(), {}, {}, false, {}, {} }; const bool isMade = name == "made" || name == "made-bend"; if (isMade) site = &made;
    ASSERT_NE(site, nullptr);
    Ground gr; Fields f; River rv; Set s; const bool wall = mode == "section" || std::string(Env("RAYLIBGAME_ROCK3D_WALL")) == "1", cure = std::string(Env("RAYLIBGAME_ROCK3D_RIVER")) == "3", second = cure || std::string(Env("RAYLIBGAME_ROCK3D_RIVER")) == "2", river = wall && (second || std::string(Env("RAYLIBGAME_ROCK3D_RIVER")) == "1"); if (wall) s.wall = 8;
    if (isMade) { Made m(3500, 70000, 1000, 14000); gr = m.gr; rv = m.rv; if (name == "made-bend") for (Place& p : rv.line) p.rate = 512; }
    else { ASSERT_TRUE(gr.load(Env("RAYLIBGAME_ROCK3D_EXPORT"))); ASSERT_TRUE(f.load(Env("RAYLIBGAME_ROCK3D_FIELDS"))); ASSERT_TRUE(rv.find(f, gr, *site, s)) << rv.error; }
    const River rv0 = rv; const Set set0 = s; // the 12-31 run's: its cameras are used again
    if (river) { s.river = true; s.runout = 100; OneLevel(rv); Open(gr, rv, s); if (second) { s = cure ? Cured(s) : Second(s); Ramp(gr, rv, s); } }
    printf("R3 %s: constant set 1%s; flood = 10 x bankfull, chosen, not measured\n", site->name, wall ? " with the wall step, 8 rounds of 886 mm before the river's" : "");
    for (int k = rv.first; k <= rv.last; k += 10) {
        const Place& p = rv.line[k];
        printf("R3 %s place %3d at %lld %lld area %.1f km2 fall %.1f permille width %.1f m water %.2f flood +%.2f rate %+.2f B left %.2f right %.2f attack left %lld right %lld mm%s\n", site->name, k - rv.first, (long long)p.p.x / 1000, (long long)p.p.y / 1000,
               p.area / 1000.0, p.fall / 1000.0, p.half / 5.0, p.level / 1000.0, (p.flood(s) - p.level) / 1000.0, p.rate / 1024.0, p.factor(s, false) / 1024.0, p.factor(s, true) / 1024.0, (long long)p.attack(s, false), (long long)p.attack(s, true), p.wet ? "" : " (no water)");
    }
    if (river) {
        printf("R3 %s the river page's rule: opens up to flood + %d mm, fade %d m, one level that never rises (raised by %.2f m at most in the site), %d m worked past each end\n", site->name, s.openOver, s.openFade, [&] { int64_t d = 0; for (int k = rv.first; k <= rv.last; ++k) d = std::max(d, rv.line[k].level - rv0.line[k].level); return d / 1000.0; }(), s.runout);
        for (int side = 0; side < 2; ++side) { std::string row; int open = 0; for (int k = rv.first; k <= rv.last; ++k) { const int v = rv.line[k].open[(size_t)side]; open += v > 0; if ((k - rv.first) % 5 == 0) row += TextFormat(" %.1f", v / 1024.0); } printf("R3 %s strength, %s bank: open on %d of %d m; every 5 m:%s\n", site->name, Side(side), open, rv.last - rv.first + 1, row.c_str()); }
        if (second) for (int side = 0; side < 2; ++side) { std::string row; for (int k = rv.first; k <= rv.last; ++k) if ((k - rv.first) % 5 == 0) row += TextFormat(" %.1f", rv.line[k].steep[(size_t)side] / 1024.0); printf("R3 %s second round: bed edge, steep ramp %d m, nothing under %d mm, even %s, tops in the cells %s; ramp, %s bank, every 5 m:%s\n", site->name, s.steepFade, s.thin, s.even ? "on" : "off", s.tops ? "on" : "off", Side(side), row.c_str()); }
    }
    if (rv.foot >= 0) printf("R3 %s: lip %.2f foot %.2f drop %.2f m; attack whole to %.2f, none from %.2f over the foot; foot at place %d\n", site->name, (rv.footLevel + rv.drop) / 1000.0, rv.footLevel / 1000.0, rv.drop / 1000.0, rv.drop / 4000.0, rv.drop / 2000.0, rv.foot - rv.first);
    if (mode == "b") return;
    if (mode == "counts" || mode == "open") { OpenBanks(gr, rv, site->name); }
    if (mode == "open") return;
    if (mode == "ground") {
        for (int past : { 0, s.runout }) { const Steep g = SteepGround(gr, rv, s, rv.first - past, rv.last + past); printf("R3 %s steep ground beside %d m of river: %.0f m2 worked, ends %.1f m from the middle line at most; %.0f m2 left out, it begins past 40 m (%.1f to %.1f m)\n", site->name, rv.last - rv.first + 2 * past, g.kept, g.end, g.left, g.left ? g.nearest : 0, g.furthest); }
        return;
    }
    if (mode == "section") { OneSection(gr, rv, s, atoi(Env("RAYLIBGAME_ROCK3D_METRE")), std::string(Env("RAYLIBGAME_ROCK3D_BANK")) == "right", out); return; }

    const int m = rv.last - rv.first; const double km = m / 1000.0; const bool isFall = site->fall, isBend = !river && (name == "bend" || name == "made-bend"), sides = mode.rfind("side", 0) == 0, numbers = mode != "pictures" && mode != "along" && mode != "wide" && !sides, nearby = mode != "wide" && !sides && mode != "along", alongs = mode == "along" || (nearby && !(river && mode == "pictures")); const double clear = isFall ? 2 : 1;
    int64_t x0 = INT64_MAX, y0 = x0, x1 = INT64_MIN, y1 = x1;
    for (int k = std::max(0, rv.first - s.runout); k <= std::min((int)rv.line.size() - 1, rv.last + s.runout); ++k) { const Spot& p = rv.line[k].p; x0 = std::min(x0, p.x); x1 = std::max(x1, p.x); y0 = std::min(y0, p.y); y1 = std::max(y1, p.y); }
    auto low = [](int64_t v) { return stack::FloorDiv(v / CELL, 8) * 8; };
    const Rect all{ low(x0 - 72000), low(y0 - 72000), low(x1 + 76000), low(y1 + 76000) };
    if (mode == "cost") { // the cure against the same state without it, in turns on one thread; first the cure's own memory, in a process that has built nothing else
        Set was = s; was.tops = false; const double workKm = (m + 2 * s.runout) / 1000.0; std::vector<double> sec[2];
        for (int r = -1; r < 6; ++r) {
            const bool on = r < 0 || r % 2; const double t0 = Now(); const Built q = Build(gr, rv, on ? s : was, all, s.rounds); const double took = (Now() - t0) / workKm;
#ifndef _WIN32
            if (r < 0) { rusage ru; getrusage(RUSAGE_SELF, &ru); printf("R3 %s memory with the cure: arrays %lld bytes = %.0f MB, starting tops among them, process peak %ld MB (line 500)\n", site->name, (long long)q.bytes, q.bytes / 1048576.0, ru.ru_maxrss / 1024); }
#endif
            if (r >= 0) sec[on].push_back(took);
            printf("R3 %s cost %s: %.1f s per km%s; of it columns and fill %.1f, wear %.1f, support and scree %.1f, shade or tops %.1f, store %.1f; worn %lld, lying %lld, arrays %.0f MB, bricks %016llx\n", site->name, on ? "cure " : "today", took, r < 0 ? " (first, not counted)" : "", q.parts[0] / workKm, q.parts[1] / workKm, q.parts[2] / workKm, q.parts[3] / workKm, q.parts[4] / workKm, (long long)q.n.worn, (long long)q.n.lying, q.bytes / 1048576.0, (unsigned long long)Hash(Bytes(q.bricks)));
        }
        for (auto& v : sec) std::sort(v.begin(), v.end());
        printf("R3 %s line 20 s per km, one thread, median of three in turns over %.0f m worked: cure %.1f, today %.1f s per km: %s\n", site->name, workKm * 1000, sec[1][1], sec[0][1], sec[1][1] <= 20 ? "met" : "MISSED");
        return;
    }
    if (mode == "hang") { // Set::hang against the same state without it: every sample, then the build time, the two in turns on one thread
        ASSERT_TRUE(s.tops && s.hang); Set was = s; was.hang = false; const double workKm = (m + 2 * s.runout) / 1000.0;
        {
            const Built a = Build(gr, rv, was, all, was.rounds), b = Build(gr, rv, s, all, s.rounds); const Look off(gr, rv, was, all, a), on(gr, rv, s, all, b); const Hung h = Compare(off, on);
            printf("R3 %s hang: bricks without %016llx, with %016llx\n", site->name, (unsigned long long)Hash(Bytes(a.bricks)), (unsigned long long)Hash(Bytes(b.bricks)));
            printf("R3 %s hang: floating pieces without %lld (largest %lld samples), with %lld; samples that differ %lld, not rock-to-air %lld, not in a floating piece %lld\n", site->name, (long long)h.pieces, (long long)h.biggest, (long long)h.left, (long long)h.changed, (long long)h.wrong, (long long)h.outside);
            for (const auto& p : h.at) printf("R3 %s hang sample at %.1f %.1f %.1f\n", site->name, p[0] * 0.5, p[1] * 0.5, p[2] * 0.5);
        }
        auto cpu = [] {
#ifndef _WIN32
            timespec t; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t); return t.tv_sec + t.tv_nsec * 1e-9;
#else
            return Now();
#endif
        };
        std::vector<double> wallS[2], cpuS[2];
        for (int r = -1; r < 10; ++r) for (int k = 0; k < 2; ++k) { // round -1 is not counted; who goes first changes
            const bool on = (k == 1) != (r % 2 != 0); const double t0 = Now(), c0 = cpu(); Build(gr, rv, on ? s : was, all, s.rounds); const double c1 = cpu(), t1 = Now();
            if (r < 0) continue;
            wallS[on].push_back((t1 - t0) / workKm); cpuS[on].push_back((c1 - c0) / workKm);
            printf("R3 %s hang time round %d %s: %.3f s per km, processor %.3f\n", site->name, r, on ? "with" : "without", wallS[on].back(), cpuS[on].back());
        }
        auto mid = [](std::vector<double> v) { std::sort(v.begin(), v.end()); return (v[(v.size() - 1) / 2] + v[v.size() / 2]) / 2; };
        auto low = [](const std::vector<double>& v) { return *std::min_element(v.begin(), v.end()); };
        printf("R3 %s hang time, s per km, 10 rounds: processor median without %.3f with %.3f (%+.1f %%), least %.3f and %.3f (%+.1f %%); wall median %.3f and %.3f (%+.1f %%)\n", site->name,
               mid(cpuS[0]), mid(cpuS[1]), (mid(cpuS[1]) / mid(cpuS[0]) - 1) * 100, low(cpuS[0]), low(cpuS[1]), (low(cpuS[1]) / low(cpuS[0]) - 1) * 100, mid(wallS[0]), mid(wallS[1]), (mid(wallS[1]) / mid(wallS[0]) - 1) * 100);
        return;
    }
    if (mode == "time") {
        std::vector<double> wallS, cpuS; const double workKm = (m + 2 * s.runout) / 1000.0;
        for (int r = 0; r < 3; ++r) {
            double c0 = 0, c1 = 0; const double t0 = Now();
#ifndef _WIN32
            auto cpu = [] { timespec t; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t); return t.tv_sec + t.tv_nsec * 1e-9; }; c0 = cpu();
#endif
            const Built q = Build(gr, rv, s, all, s.rounds);
#ifndef _WIN32
            c1 = cpu();
#endif
            wallS.push_back((Now() - t0) / workKm); cpuS.push_back((c1 - c0) / workKm);
            printf("R3 %s time run %d: %.1f s per km (processor time %.1f), bricks %016llx\n", site->name, r, wallS.back(), cpuS.back(), (unsigned long long)Hash(Bytes(q.bricks)));
        }
        std::sort(wallS.begin(), wallS.end()); std::sort(cpuS.begin(), cpuS.end());
        printf("R3 %s line 20 s per km, one thread, median of three over %.0f m worked: %.1f s per km (processor time %.1f); see the load printed by the sandbox\n", site->name, workKm * 1000, wallS[1], cpuS[1]);
        return;
    }
    if (mode == "counts") {
        const Built state = Build(gr, rv, s, all, s.rounds);
        printf("R3 %s state: bricks %016llx\n", site->name, (unsigned long long)Hash(Bytes(state.bricks)));
        NewLines(gr, rv, s, all, state, site->name);
        return;
    }

    const struct { const char* what; int threads, tile, shift; bool back; } ways[] = { { "one tile, 8 threads", 8, 0, 0, false }, { "64 m, 1 thread", 1, 128, 0, false }, { "64 m, 8 threads, backwards", 8, 128, 0, true }, { "48 m by 16, 8 threads", 8, 96, 32, false }, { "48 m by 16, 1 thread, backwards", 1, 96, 32, true } };
    auto bytes = [&](uint64_t h) { for (const auto& w : ways) { const uint64_t k = Hash(Bytes(Build(gr, rv, s, all, s.rounds, w.threads, w.tile, w.shift, w.back).bricks)); printf("R3 %s bytes: %s %016llx %s\n", site->name, w.what, (unsigned long long)k, k == h ? "same" : "DIFFERENT"); EXPECT_EQ(k, h); } };
    if (mode == "bytes") { const uint64_t h = Hash(Bytes(Build(gr, rv, s, all, s.rounds).bricks)); printf("R3 %s bytes: one tile, 1 thread %016llx\n", site->name, (unsigned long long)h); bytes(h); return; }

    double t0 = Now(); const Built b = Build(gr, rv, s, all, s.rounds); const double took = Now() - t0;
    long peak = 0;
#ifndef _WIN32
    rusage ru; getrusage(RUSAGE_SELF, &ru); peak = ru.ru_maxrss / 1024;
#endif
    const double workKm = (m + 2 * s.runout) / 1000.0;
    printf("R3 %s run: %.2f s on one thread for %.0f m worked = %.1f s per km; arrays %.0f MB, process peak %ld MB (line 500)\n", site->name, took, workKm * 1000, took / workKm, b.bytes / 1048576.0, peak);
    if (!river) printf("R3 %s line 20 s per km: NOT MEASURED (it needs a quiet machine; the time above is from a shared one)\n", site->name);
    printf("R3 %s line switch off = same bits: NOT MEASURED by this run (the export is compared apart, without the site)\n", site->name);
    if (wall) printf("R3 %s cells: worn %lld, %lld of them dry; broke %lld; scree lying %lld, carried off %lld; dry + broke = lying + carried: %s; scree's longest way %.1f m (the tiles' halo is 76 m)\n", site->name, (long long)b.n.worn, (long long)b.n.dry, (long long)(b.n.fell - b.n.again), (long long)b.n.lying, (long long)b.n.carried, b.n.dry + b.n.fell - b.n.again == b.n.lying + b.n.carried ? "yes" : "NO", b.n.way / 1000.0);
    else printf("R3 %s cells: worn %lld, fell %lld in %lld pieces (%lld of them again), lying %lld, carried off %lld; fell - again = lying + carried: %s\n", site->name, (long long)b.n.worn, (long long)b.n.fell, (long long)b.n.pieces, (long long)b.n.again, (long long)b.n.lying, (long long)b.n.carried, b.n.fell - b.n.again == b.n.lying + b.n.carried ? "yes" : "NO");

    const Built none; const Look before(gr, rv, s, all, none); Look after(gr, rv, s, all, b); if (river) OneWater(after);
    auto meets = [&](const Look& l, bool cut = false) { std::array<int, 2> n{}; for (const Roof& r : l.overhangs(clear, cut)) if (r.depth >= 2 && r.depth <= 5 && (name == "gorge" || r.length >= 10)) ++n[(size_t)r.side]; return n; };
    if (s.thin && numbers) { // what the rule against thin wear leaves out: the same state without it
        Set t = s; t.thin = 0; const Built q = Build(gr, rv, t, all, t.rounds); const Look l(gr, rv, s, all, q); int low = 0, dropped = 0, less = 0;
        for (int64_t Y = all.y0; Y < all.y1; ++Y) for (int64_t X = all.x0; X < all.x1; ++X) { const int k = l.near[l.col(X, Y)]; if (k < rv.first || k > rv.last) continue; const double a = WallLook::surface(before, X, Y), u = a - WallLook::surface(l, X, Y), v = a - WallLook::surface(after, X, Y); if (u > 0.03) { ++low; dropped += v <= 0.03; less += v > 0.03 && u - v > 0.03; } }
        printf("R3 %s thin wear: %d columns lowered without the rule, %d of them (%.0f %%) left as they were by it, %d more lowered less\n", site->name, low, dropped, 100.0 * dropped / std::max(1, low), less);
        for (const Look* o : { &l, (const Look*)&after }) for (const Roof& r : o->overhangs(clear)) if (r.depth >= 1) printf("R3 %s roofs %s the thin rule: %s, river metre %.0f-%.0f: depth %.1f m, %d m long where 2 m deep, %zu columns\n", site->name, o == &l ? "without" : "with", Side(r.side), r.from, r.to, r.depth, r.length, r.columns);
    }
    double st = 0, tall = 0; const auto s0 = before.steep(&st, &tall);
    printf("R3 %s steep bank (> 60 degrees, >= 2 m) BEFORE: left %d right %d of %d m each; steepest over that width %.0f degrees\n", site->name, s0[0], s0[1], m + 1, st);
    int64_t was = 0;
    for (int r = river ? s.rounds : wall ? 0 : 1; numbers && r <= s.rounds; ++r) { // round 0: the wall step alone
        const Built q = r == s.rounds ? b : Build(gr, rv, s, all, r); const Look l(gr, rv, s, all, q); const auto n = meets(l); const auto e = l.steep(), n0 = meets(l, true); double deep = 0, deep0 = 0;
        for (const Roof& o : l.overhangs(clear)) deep = std::max(deep, o.depth);
        for (const Roof& o : l.overhangs(clear, true)) deep0 = std::max(deep0, o.depth);
        printf("R3 %s round %d: overhangs that meet the line left %d right %d, deepest %.1f m (set 1's first measure: left %d right %d, %.1f m); steep bank left %d right %d m; worn in it %lld cells\n", site->name, r, n[0], n[1], deep, n0[0], n0[1], deep0, e[0], e[1], (long long)(q.n.worn - was)); was = q.n.worn;
    }
    st = tall = 0; const auto s1 = after.steep(&st, &tall);
    printf("R3 %s steep bank AFTER: left %d right %d m; tallest face %.1f m\n", site->name, s1[0], s1[1], tall);
    std::array<std::array<int, 2>, 2> edges{}; after.steep(nullptr, nullptr, &edges);
    printf("R3 %s steep bank in shale alone: left %d right %d m; its top edge within 0.5 m of flood level: left %d right %d m = %.0f %% of all steep bank\n", site->name, edges[0][0], edges[1][0], edges[0][1], edges[1][1], 100.0 * (edges[0][1] + edges[1][1]) / std::max(1, s1[0] + s1[1]));
    for (const Roof& r : after.overhangs(clear, true)) if (r.depth >= 1) printf("R3 %s set 1's first measure: overhang %s, river metre %.0f-%.0f: depth %.1f m\n", site->name, Side(r.side), r.from, r.to, r.depth);
    if (wall && numbers) {
        WallLook(before, after).tell(site->name);
        if (isFall) for (const Roof& r : after.overhangs(clear, false, rv.last + 1, rv.last + 15)) if (r.depth >= 0.5) printf("R3 %s BELOW THE FOOT, outside the line: overhang %s, river metre %.0f-%.0f: depth %.1f m, clear at the lip %.1f m\n", site->name, Side(r.side), r.from, r.to, r.depth, r.there);
    }
    double deepReal = 0; const std::vector<Roof> roofs = after.overhangs(clear); int shown = 0;
    for (const Roof& r : roofs) if (r.depth >= 1 && shown++ < 14)
        printf("R3 %s overhang %s, river metre %.0f-%.0f: depth %.1f m, %d m long where 2 m deep, clear at the lip %.1f m where it is deepest, least %.1f middle %.1f most %.1f m, roof %s %.1f m over water, %zu columns%s\n", site->name, Side(r.side), r.from, r.to, r.depth, r.length, r.there, r.least, r.middle, r.most, kCodeName[r.rock], r.over, r.columns, r.depth >= 2 && r.depth <= 5 && (name == "gorge" || r.length >= 10) ? " MEETS" : "");
    printf("R3 %s overhangs with %.0f m clear: %zu in all, %d of them under 1 m deep\n", site->name, clear, roofs.size(), (int)std::count_if(roofs.begin(), roofs.end(), [](const Roof& r) { return r.depth < 1; }));
    const std::vector<Roof> loose = after.overhangs(0.5); for (const Roof& r : loose) deepReal = std::max(deepReal, r.depth);
    double loose0 = 0; for (const Roof& r : after.overhangs(0.5, true)) loose0 = std::max(loose0, r.depth);
    printf("R3 %s with 0.5 m clear: %zu overhangs, deepest %.1f m (set 1's first measure: %.1f m)\n", site->name, loose.size(), deepReal, loose0);
    printf("R3 %s floating pieces in the stored samples: after %lld, before %lld\n", site->name, (long long)after.floating(), (long long)before.floating());
    for (int side = 0; side < 2; ++side) { // is it an even groove?
        double a = 0, a2 = 0; int n = 0; std::string row;
        for (int k = rv.first; k <= rv.last; ++k) { const double d = after.back(k, side); if (d < 0) continue; a += d; a2 += d * d; ++n; if ((k - rv.first) % 5 == 0) row += TextFormat(" %.1f", d); }
        if (n) printf("R3 %s shale between water and flood, %s bank: went back %.2f m, spread %.2f, on %d places; every 5 m:%s\n", site->name, Side(side), a / n, std::sqrt(std::max(0.0, a2 / n - a * a / n / n)), n, row.c_str());
    }
    int other[2] = { -1, -1 }; // per bank: where the roof stands out furthest
    for (int side = 0; side < 2; ++side) {
        std::array<double, 4> o{}, sum{}; int n = 0; double far = -1e9; std::string row;
        for (int k = rv.first; k <= rv.last; ++k) if (after.ledge(k, side, o)) {
            ++n; for (int q = 0; q < 4; ++q) sum[(size_t)q] += o[(size_t)q];
            if (o[2] > far) { far = o[2]; other[side] = k; }
            if ((k - rv.first) % 10 == 0) row += TextFormat(" [%d: %.1f %.1f %.1f %.1f]", k - rv.first, o[0], o[1], o[2], o[3]);
        }
        if (n) printf("R3 %s ledge, %s bank, %d places: shale's top went back %.2f, the rock over it %.2f, that stands out %.2f, over a floor 1 m lower %.2f m (means); most out %.1f at metre %d; every 10 m:%s\n", site->name, Side(side), n, sum[0] / n, sum[1] / n, sum[2] / n, sum[3] / n, far, other[side] - rv.first, row.c_str());
    }
    if (isBend && numbers) {
        auto ratio = [&](const Look& l, bool whole) {
        double o = 0, i = 0; int no = 0, ni = 0;
        for (int k = rv.first; k <= rv.last; ++k) { const int r = rv.line[k].rate; if (std::abs(r) * 3 < 1024) continue; const double a = l.back(k, r > 0, whole), c = l.back(k, r < 0, whole); if (a >= 0) { o += a; ++no; } if (c >= 0) { i += c; ++ni; } }
        return std::array<double, 5>{ no ? o / no : 0, (double)no, ni ? i / ni : 0, (double)ni, no && ni && i > 0 ? o / no / (i / ni) : 0 };
        };
        River flat = rv; for (Place& p : flat.line) p.rate = 0; // the control: the same bend, B = 1 on both banks; places and sides stay the bend's
        const Built even = Build(gr, flat, s, all, s.rounds); const Look level(gr, rv, s, all, even);
        for (int whole = 0; whole < 2; ++whole) {
            const auto x = ratio(after, whole), y = ratio(level, whole);
            printf("R3 bend measure: %s\n", whole ? "second (stops where the first rock ended): THE ONE THAT COUNTS (board 16379)" : "first, set 1's: not counted, beside it only");
            printf("R3 bend |rate| >= 1/3: outer %.2f m (%.0f places), inner %.2f m (%.0f places), ratio as first written %.2f (line 1.4)\n", x[0], x[1], x[2], x[3], x[4]);
            printf("R3 bend control, rate = 0, same places: outer %.2f m (%.0f), inner %.2f m (%.0f), ratio as first written %.2f (line: under 1.1)\n", y[0], y[1], y[2], y[3], y[4]);
            if (!wall) continue;
            // the wall step takes from both banks before the river does; the river's own part is what is left without it (board 16681)
            const Built dryOnly = Build(gr, rv, s, all, 0); const Look start(gr, rv, s, all, dryOnly); const auto z = ratio(start, whole);
            const double out = x[0] - z[0], in = x[2] - z[2], flatOut = y[0] - z[0], flatIn = y[2] - z[2];
            const bool read = in >= 0.5, flatRead = flatIn >= 0.5; // under one step of the measure any ratio could come out
            const double own = read ? out / in : 0, even2 = flatRead ? flatOut / flatIn : 0;
            printf("R3 bend the wall step alone: outer %.2f m, inner %.2f m\n", z[0], z[2]);
            printf("R3 bend the river's own part: outer %.2f m, inner %.2f m, ratio %s; with rate = 0: outer %.2f m, inner %.2f m, ratio %s\n",
                   out, in, read ? TextFormat("%.2f", own) : "not readable", flatOut, flatIn, flatRead ? TextFormat("%.2f", even2) : "not readable");
            if (!whole) continue;
            printf("R3 bend BOTH RATIOS: river's own part %s | as first written %.2f (line 1.4, own part's rate = 0 under 1.1): %s\n", read ? TextFormat("%.2f", own) : "not readable", x[4],
                   !read || !flatRead ? "NOT READABLE (an inner bank's own part under 0.5 m): NOT met" : even2 >= 1.1 ? "MISSED: the control fails" : own < 1.4 ? "MISSED" : x[4] < 1.4 ? "met for the river's own part, missed as first written" : "met");
        }
    }

    Ground single = gr; single.oneRock = true; const Built c = Build(single, rv, s, all, s.rounds); Look one(single, rv, s, all, c); if (river) OneWater(one); double deepOne = 0;
    for (const Roof& r : one.overhangs(0.5)) deepOne = std::max(deepOne, r.depth);
    printf("R3 %s one hardness (650%s): deepest %.1f m against min(1.5, half of %.1f): %s; steep bank left %d right %d m; worn %lld\n", site->name, river ? ", the open places kept as they are with the real beds" : "", deepOne, deepReal, deepOne <= std::min(1.5, deepReal / 2) ? "ok" : "FAILS", one.steep()[0], one.steep()[1], (long long)c.n.worn);
    River dry = rv; for (Place& p : dry.line) p.area = 0;
    const Built d = Build(gr, dry, s, all, s.rounds);
    if (wall) { const bool same = Bytes(d.bricks) == Bytes(Build(gr, rv, s, all, 0).bricks); printf("R3 %s no discharge (a code check, not evidence about the rule): the river's rounds change %s after the wall step\n", site->name, same ? "nothing" : "SOMETHING"); EXPECT_TRUE(same); }
    else printf("R3 %s no discharge: %zu bricks, %lld cells (line 0)\n", site->name, d.bricks.size(), (long long)(d.n.worn + d.n.fell));

    const std::vector<uint8_t> raw = Bytes(b.bricks); const uint64_t h = Hash(raw);
    printf("R3 %s bytes: one tile, 1 thread %016llx\n", site->name, (unsigned long long)h);
    if (mode == "run") bytes(h);

    std::vector<Brick3> own; int blocks = 0; for (const Brick3& q : b.bricks) { const int k = after.near[after.col(q.x * 8 + 4, q.y * 8 + 4)]; if (k >= rv.first && k <= rv.last) { own.push_back(q); blocks += q.blocks(); } }
    std::vector<uint8_t> pack = Bytes(own); int size = 0; unsigned char* z = CompressData(pack.data(), (int)pack.size(), &size); MemFree(z);
    printf("R3 %s stored: %zu bricks (%d with blocks) beside the site's %d m: raw %.2f MB per km, DEFLATE %.2f MB per km (line 1.5, by zstd 12)\n", site->name, own.size(), blocks, m, pack.size() / 1e6 / km, size / 1e6 / km);
    if (out.empty() || mode == "lines") return;
    if (FILE* o = fopen((out + "/" + name + ".bricks").c_str(), "wb")) { fwrite(pack.data(), 1, pack.size(), o); fclose(o); }

    // With the river page's rule the cameras are chosen on the 12-31 run's state, so every view is the same as then; only an eye that would be in rock or water goes up.
    const auto around = [&](const River& v, int past) { int64_t a0 = INT64_MAX, b0 = a0, a1 = INT64_MIN, b1 = a1; for (int q = std::max(0, v.first - past); q <= std::min((int)v.line.size() - 1, v.last + past); ++q) { const Spot& p = v.line[q].p; a0 = std::min(a0, p.x); a1 = std::max(a1, p.x); b0 = std::min(b0, p.y); b1 = std::max(b1, p.y); } return Rect{ low(a0 - 72000), low(b0 - 72000), low(a1 + 76000), low(b1 + 76000) }; };
    const Rect all0 = around(rv0, set0.runout); const Built then = river ? Build(gr, rv0, set0, all0, set0.rounds) : Built{};
    std::vector<Look> old; if (river) { old.reserve(2); old.emplace_back(gr, rv0, set0, all0, none); old.emplace_back(gr, rv0, set0, all0, then); printf("R3 %s cameras from the 12-31 state: bricks %016llx\n", site->name, (unsigned long long)Hash(Bytes(then.bricks))); }
    const Look &cb = river ? old[0] : before, &ca = river ? old[1] : after; const River& cr = river ? rv0 : rv;
    if (river) for (int side = 0; side < 2; ++side) { std::array<double, 4> o{}; double far = -1e9; other[side] = -1; for (int q = rv.first; q <= rv.last; ++q) if (ca.ledge(q, side, o) && o[2] > far) { far = o[2]; other[side] = q; } }
    auto lift = [&](Eye& e, const char* view) {
        if (!river) return;
        const int q = after.near[after.col(std::lround(e.at[0] * 2), std::lround(e.at[1] * 2))]; const double least = std::max(after.top(std::lround(e.at[0] * 2), std::lround(e.at[1] * 2)), q < 0 ? -1e9 : rv.line[q].level / 1000.0) + 1;
        if (e.at[2] < least) { printf("R3 %s view %s: the eye stood in rock or water, %.1f m higher than on 12-31\n", site->name, view, least - e.at[2]); e.at[2] = least; }
    };
    // The camera: at the deepest overhang that meets the line, else at the largest, else the middle; chosen on the after state, the same for all.
    const Roof* best = nullptr; const std::vector<Roof> cam = ca.overhangs(clear, true), cam2 = ca.overhangs(0.5, true); // set 1's first measure, so the pictures of every set show one place
    for (const std::vector<Roof>* v : { &cam, &cam2 }) for (const Roof& r : *v) if (!best || (v == &cam && r.length > best->length)) best = &r;
    int k = (rv.first + rv.last) / 2, side = 1; if (best) { k = std::max(rv.first, ca.near[ca.col(best->X, best->Y)]); side = best->side; }
    const Place& p = cr.line[k]; const V3 u{ p.ux / 1024.0, p.uy / 1024.0, 0 }, n{ (side ? 1 : -1) * u[1], (side ? -1 : 1) * u[0], 0 }, mid{ p.p.x / 1000.0, p.p.y / 1000.0, p.level / 1000.0 };
    double edge = 0; while (edge < 38 && cb.top(std::lround((mid + n * edge)[0] * 2), std::lround((mid + n * edge)[1] * 2)) < p.level / 1000.0 + 1.5) edge += 0.25;
    const V3 to = mid + n * edge + V3{ 0, 0, 1.5 }, light = n * -0.75 + u * 0.55 + V3{ 0, 0, 0.75 };
    V3 foot = mid + n * (edge - 2); foot[2] = after.top(std::lround(foot[0] * 2), std::lround(foot[1] * 2)); foot[2] = std::max(foot[2], rv.line[k].level / 1000.0);
    const Look* looks[3] = { &before, &after, &one }; const char* names[3] = { "before", "after", "onehard" }; Eye eye; int most = -1;
    for (double q = -14; q <= edge - 9; q += 1) for (double a = -14; a <= 14; a += 2) {
        V3 e = mid + n * q + u * a; e[2] = std::max(p.level / 1000.0, ca.top(std::lround(e[0] * 2), std::lround(e[1] * 2))) + 1.7; const double far = std::sqrt(Dot(to - e, to - e)); if (far < 13 || far > 24) continue;
        int seen = 0; for (const Look* l : { &cb, &ca }) { const Rays r(*l, light, foot); for (double x = -8; x <= 8; x += 2) for (double y = 0; y <= 4; y += 1) { const V3 v = to + u * x + V3{ 0, 0, y - 1 } - e; const double g = std::sqrt(Dot(v, v)), t = r.hit(e, Unit(v), g + 4); seen += t < 0 || t > g - 3; } }
        if (seen > most) { most = seen; eye = { e, to }; }
    }
    ASSERT_GE(most, 0); lift(eye, "near");
    const std::vector<float> mean[3] = { {}, river ? MeanLoss(before, after) : std::vector<float>{}, river ? MeanLoss(before, one) : std::vector<float>{} };
    std::vector<float> tops[3]; for (int q = 0; q < 3; ++q) if (!mean[q].empty()) { tops[q].resize(mean[q].size()); for (size_t c = 0; c < tops[q].size(); ++c) tops[q][c] = (float)looks[q]->top(all.x0 + (int64_t)(c % after.nx), all.y0 + (int64_t)(c / after.nx)); }
    auto rays = [&](int q, const V3& sun) { Rays r(*looks[q], sun, foot); if (!mean[q].empty()) { r.loss = &mean[q]; r.tops = &tops[q]; } return r; };
    printf("R3 %s camera %.1f %.1f %.1f to %.1f %.1f %.1f: river metre %d, %s bank, sees %d of 90 points (before + after)", site->name, eye.at[0], eye.at[1], eye.at[2], to[0], to[1], to[2], k - rv.first, Side(side), most);
    for (int q = 0; q < 3; ++q) { const Rays r(*looks[q], light, foot); printf(", %s: rock at %.1f m, in rock %s", names[q], r.hit(eye.at, Unit(eye.to - eye.at), 100), r.rock(eye.at) > 0 ? "YES" : "no"); }
    printf("\n");
    const char* what[3] = { "BEFORE: THE EXPORT'S GROUND", cure ? "AFTER, WITH THE RIBS' CURE, TO FLOOD + 1 M" : second ? "AFTER, 2ND ROUND: OPEN BANKS ONLY, TO FLOOD + 1 M" : river ? "AFTER: OPEN BANKS ONLY, TO FLOOD + 1 M, FADE 10 M" : wall ? "AFTER: WALL STEP, THEN THE RIVER" : "AFTER: SET 1, 8 ROUNDS", wall ? "CONTROL: ALL ROCK 650 HARD, WALL STEP AND RIVER" : "CONTROL: ALL ROCK 650 HARD, SET 1, 8 ROUNDS" };
    std::vector<Pic> views, cuts;
    for (int q = 0; nearby && q < 3; ++q) {
        const Rays r = rays(q, light); Pic a = r.shoot(eye, 1280, 760, 8);
        a.caption({ TextFormat("A3 PROTOTYPE, OFFLINE, SEED 42, %s: %s", site->name, what[q]), TextFormat("RIVER METRE %d, %s BANK, FROM %.0f M; POLE 2 M. SOIL AND BED STRIPES ARE PAINT", k - rv.first, Side(side), std::sqrt(Dot(to - eye.at, to - eye.at))), "FLOOD = 10 X BANKFULL: CHOSEN, NOT MEASURED" });
        stack::WritePng(out + "/" + name + "-" + names[q] + ".png", a.w, a.h, a.rgb); views.push_back(a);
        Pic c2 = Section(*looks[q], k, 32, 4, 14);
        c2.caption({ TextFormat("%s, CUT AT RIVER METRE %d, LOOKING DOWNSTREAM, RIGHT BANK AT THE RIGHT: %s", site->name, k - rv.first, q == 0 ? "BEFORE" : q == 1 ? "AFTER" : "ONE HARDNESS"), "LINES 1 M UP, 5 M ACROSS. BLUE: WATER. RED DASHES: FLOOD. PINK HATCH: ROCK THAT WENT", "GREY-BLUE SHALE, TAN SANDSTONE, PALE LIMESTONE. FLOOD = 10 X BANKFULL: CHOSEN, NOT MEASURED" });
        stack::WritePng(out + "/" + name + "-cut-" + names[q] + ".png", c2.w, c2.h, c2.rgb); cuts.push_back(c2);
    }
    std::vector<Pic> wide; std::array<std::vector<Pic>, 2> valley;
    if (wall && mode != "pictures" && mode != "along" && !sides) { // the same place from 50 m
        Eye far50; int seen50 = -1;
        for (double a = -45; a <= 45; a += 5) for (double up = 2; up <= 14; up += 3) {
            const double f = std::sqrt(2500 - a * a); V3 e = to + n * -f + u * a; e[2] = std::max(p.level / 1000.0, ca.top(std::lround(e[0] * 2), std::lround(e[1] * 2))) + up;
            int seen = 0; const Rays r(ca, light, foot); for (double x = -16; x <= 16; x += 4) for (double y = 0; y <= 8; y += 2) { const V3 v = to + u * x + V3{ 0, 0, y - 1 } - e; const double g = std::sqrt(Dot(v, v)), t = r.hit(e, Unit(v), g + 8); seen += t < 0 || t > g - 6; }
            if (seen > seen50) { seen50 = seen; far50 = { e, to + V3{ 0, 0, 3 }, 45 }; }
        }
        lift(far50, "50 m");
        for (int q = 0; q < 2; ++q) {
            Pic w = rays(q, light).shoot(far50, 1280, 760, 8);
            w.caption({ TextFormat("A3 PROTOTYPE, OFFLINE, SEED 42, %s: %s", site->name, what[q]), TextFormat("RIVER METRE %d, %s BANK, FROM 50 M. SOIL AND BED STRIPES ARE PAINT", k - rv.first, Side(side)), "FLOOD = 10 X BANKFULL: CHOSEN, NOT MEASURED" }); wide.push_back(w);
        }
    }
    // along each valley side in low sun from over the river, so that steps would show; each picture says whether the stripe line judges its bank
    for (int s2 = 0; wall && mode != "pictures" && mode != "along" && mode != "wide" && s2 < 2; ++s2) {
        if (mode == (s2 ? "side-left" : "side-right")) continue;
        const V3 n2{ (s2 ? 1 : -1) * u[1], (s2 ? -1 : 1) * u[0], 0 };
        double edge2 = 0; while (edge2 < 38 && cb.top(std::lround((mid + n2 * edge2)[0] * 2), std::lround((mid + n2 * edge2)[1] * 2)) < p.level / 1000.0 + 1.5) edge2 += 0.25;
        const Place &a = cr.line[std::max(0, rv.first - 12)], &z = cr.line[std::min(rv.last, k + 25)]; const double h = s2 ? 1 : -1;
        Eye side50; side50.at = { a.p.x / 1000.0, a.p.y / 1000.0, a.level / 1000.0 + 9 }; side50.to = { z.p.x / 1000.0 + h * z.uy / 1024.0 * (edge2 + 8), z.p.y / 1000.0 - h * z.ux / 1024.0 * (edge2 + 8), z.level / 1000.0 + 7 };
        lift(side50, Side(s2));
        const V3 low = n2 * -1.0 + u * 0.3 + V3{ 0, 0, 0.22 };
        const Even judged = WallLook(before, after).stripes(s2, true);
        int open = 0; for (int q = rv.first; q <= rv.last; ++q) open += rv.line[q].open[(size_t)s2] > 0;
        const std::string line = river ? TextFormat("THIS BANK IS OPEN TO THE RULE ON %d OF %d M", open, m + 1) : judged.read >= 20 ? TextFormat("STRIPE LINE: JUDGED ON THIS BANK: %s", judged.says) : TextFormat("STRIPE LINE: NOT JUDGED ON THIS BANK (%.0f M OF SOFT WALL, 20 NEEDED)", judged.read);
        printf("R3 %s view along the %s valley side: %s\n", site->name, Side(s2), line.c_str());
        std::vector<Pic> both;
        for (int q = 0; q < 2; ++q) {
            Rays plain = rays(q, low); plain.stripes = false; Pic v = plain.shoot(side50, 1280, 760, 8);
            v.caption({ TextFormat("A3 PROTOTYPE, OFFLINE, SEED 42, %s: %s", site->name, what[q]), TextFormat("ALONG THE %s VALLEY SIDE, LOW SUN FROM OVER THE RIVER. SOIL IS PAINT, NO BED STRIPES DRAWN", Side(s2)), line, "FLOOD = 10 X BANKFULL: CHOSEN, NOT MEASURED" }); both.push_back(v);
        }
        valley[(size_t)s2] = std::move(both);
    }
    std::vector<Pic> along, cuts2; // down the river from over its middle, and a cut at the other bank's furthest ledge
    const Place &from = cr.line[std::max(0, rv.first - 12)], &ahead = cr.line[rv.first + m / 2]; const int k2 = other[1 - side];
    V3 downEye{};
    for (int q = 0; alongs && q < 2; ++q) {
        Eye e{ { from.p.x / 1000.0, from.p.y / 1000.0, from.level / 1000.0 + 5 }, { ahead.p.x / 1000.0, ahead.p.y / 1000.0, ahead.level / 1000.0 + 2 }, 80 }; if (!q) lift(e, "along"); else if (river) e.at = downEye;
        downEye = e.at;
        Pic a = rays(q, light).shoot(e, 1280, 760, 8);
        a.caption({ TextFormat("A3 PROTOTYPE, OFFLINE, SEED 42, %s: %s", site->name, what[q]), "DOWN THE RIVER FROM 5 M OVER THE WATER, 12 M ABOVE THE SITE. SOIL AND BED STRIPES ARE PAINT", "FLOOD = 10 X BANKFULL: CHOSEN, NOT MEASURED" });
        along.push_back(a);
        if (k2 < 0) continue;
        Pic c2 = Section(*looks[q], k2, 32, 4, 14);
        c2.caption({ TextFormat("%s, CUT AT RIVER METRE %d, LOOKING DOWNSTREAM, RIGHT BANK AT THE RIGHT: %s", site->name, k2 - rv.first, q ? "AFTER" : "BEFORE"), "LINES 1 M UP, 5 M ACROSS. BLUE: WATER. RED DASHES: FLOOD. PINK HATCH: ROCK THAT WENT", "GREY-BLUE SHALE, TAN SANDSTONE, PALE LIMESTONE. FLOOD = 10 X BANKFULL: CHOSEN, NOT MEASURED" });
        cuts2.push_back(c2);
    }
    for (const auto& [v, kind] : { std::pair{ &views, "" }, std::pair{ &cuts, "-cut" }, std::pair{ &along, "-along" }, std::pair{ &cuts2, "-cut2" }, std::pair{ &wide, "-50m" }, std::pair{ &valley[0], "-side-left" }, std::pair{ &valley[1], "-side-right" } }) { // before and after side by side, same scale
        if (v->size() < 2) continue;
        const Pic &a = (*v)[0], &c2 = (*v)[1]; Pic j(a.w * 2 + 8, a.h);
        for (int y = 0; y < a.h; ++y) { std::copy_n(&a.rgb[(size_t)y * a.w * 3], a.w * 3, &j.rgb[(size_t)y * j.w * 3]); std::copy_n(&c2.rgb[(size_t)y * a.w * 3], a.w * 3, &j.rgb[((size_t)y * j.w + a.w + 8) * 3]); }
        stack::WritePng(out + "/" + name + kind + "-pair.png", j.w, j.h, j.rgb);
    }
}

} // namespace
#endif // RAYLIBGAME_UNIT_TESTS
