// (#4176) A window of S0 water that moves takes the water both places share along as it flows: Hybrid::carry (swe_tier.h)
// and what it needs of the grid, the mask, the cells and the seam. Integer copies throughout: the same for any thread count.

#include "swe_tier.h"

#include <algorithm>
#include <cstdio>

namespace swe {

int64_t Grid::carry(const Grid& o, int x0, int y0, const std::vector<uint8_t>& keep) {
    const int nx = cfg.nx, ny = cfg.ny, onx = o.cfg.nx, ony = o.cfg.ny;
    auto kept = [&](int i, int j) { return keep[idx(i, j)] != 0; };
    int64_t um = 0;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            if (!kept(i, j)) continue;
            const size_t k = idx(i, j), a = o.idx(i + x0, j + y0);
            b[k] = o.b[a];                         // under a box: blocked, as it was
            um += (int64_t)o.h[a] - h[k];
            h[k] = o.h[a];
            setCut(i, j, o.cut(i + x0, j + y0));
            fed[k] = o.fed[a];
        }
    // the grid is fresh: every tile is awake and every hash block dirty already
    auto xFace = [&](int i, int j, int oi) {
        const size_t k = (size_t)j * (nx + 1) + i, a = (size_t)(j + y0) * (onx + 1) + oi;
        ux[k] = o.ux[a]; qx[k] = o.qx[a]; rx[k] = o.rx[a];
    };
    for (int j = 0; j < ny; ++j) {
        for (int i = 1; i < nx; ++i)
            if (kept(i - 1, j) && kept(i, j)) xFace(i, j, i + x0);
        if (x0 == 0 && cfg.edge[West] == o.cfg.edge[West] && kept(0, j)) xFace(0, j, 0);
        if (x0 + nx == onx && cfg.edge[East] == o.cfg.edge[East] && kept(nx - 1, j)) xFace(nx, j, onx);
    }
    auto yFace = [&](int i, int j, int oj) {
        const size_t k = (size_t)j * nx + i, a = (size_t)oj * onx + i + x0;
        uy[k] = o.uy[a]; qy[k] = o.qy[a]; ry[k] = o.ry[a];
    };
    for (int i = 0; i < nx; ++i) {
        for (int j = 1; j < ny; ++j)
            if (kept(i, j - 1) && kept(i, j)) yFace(i, j, j + y0);
        if (y0 == 0 && cfg.edge[South] == o.cfg.edge[South] && kept(i, 0)) yFace(i, 0, 0);
        if (y0 + ny == ony && cfg.edge[North] == o.cfg.edge[North] && kept(i, ny - 1)) yFace(i, ny, ony);
    }
    const int S = cfg.tileSize;                    // the CFL cache: at or above the truth, the next substep makes it exact
    for (int t = 0; t < tilesX * tilesY; ++t) {
        const int a = t % tilesX + x0 / S, c = t / tilesX + y0 / S;
        if (a >= 0 && c >= 0 && a < o.tilesX && c < o.tilesY) tileSpeed[t] = std::max(tileSpeed[t], o.tileSpeed[c * o.tilesX + a]);
    }
    led.edits += um;
    filmUs = o.filmUs;
    nSub = o.nSub;
    simUs = o.simUs;
    return um;
}

void TierMask::carry(const TierMask& o, int tx0, int ty0) {
    const int a0 = std::max(0, tx0), b0 = std::max(0, ty0);
    const int w = std::min(o.tx, tx0 + tx) - a0, h = std::min(o.ty, ty0 + ty) - b0;
    if (w > 0 && h > 0) copyFrom(o, a0, b0, w, h, a0 - tx0, b0 - ty0);
}

void Cells::adoptPorts(const Cells& o, int di, int dj) {
    for (Port& q : ports) {
        const int i = q.i - di, j = q.j - dj;
        if (i < 0 || j < 0 || i >= o.cfg.nx || j >= o.cfg.ny || q.k >= o.cfg.nz) continue;
        const int axis = q.dir == PortDir::West || q.dir == PortDir::East ? 0 : q.dir == PortDir::Down ? 2 : 1;
        const int fi = q.dir == PortDir::East ? 1 : 0, fj = q.dir == PortDir::North ? 1 : 0;
        // the face must be on o's boundary on the same side
        if ((q.dir == PortDir::West && i != 0) || (q.dir == PortDir::East && i != o.cfg.nx - 1) ||
            (q.dir == PortDir::South && j != 0) || (q.dir == PortDir::North && j != o.cfg.ny - 1)) continue;
        const int p2 = o.portAt(axis, i + fi, j + fj, q.k);
        if (p2 < 0) continue;
        q.u = o.ports[p2].u;
        q.lastIn = o.ports[p2].lastIn;
        if (axis == 0) rx[fxi(q.i + fi, q.j, q.k)] = o.rx[o.fxi(i + fi, j, q.k)];
        else if (axis == 1) ry[fyi(q.i, q.j + fj, q.k)] = o.ry[o.fyi(i, j + fj, q.k)];
        else rz[fzi(q.i, q.j, 0)] = o.rz[o.fzi(i, j, 0)];
        wakeRow(q.j);
    }
}

Coupled::Coupled(Grid& g2, Cells& c3, const Coupled& o, int x0, int y0) : g(g2), c(c3), ox(o.ox - x0), oy(o.oy - y0) {
    const int on = o.g.nx();
    extCol.reserve(o.extCol.size());
    for (int q : o.extCol) extCol.push_back((q / on - y0) * g.nx() + q % on - x0);
}

std::vector<uint8_t> Hybrid::carryColumns(const Hybrid& o, int x0, int y0) const {
    const int nx = g.nx(), ny = g.ny(), onx = o.g.nx(), ony = o.g.ny();
    const Config &a = g.config(), &b = o.g.config();
    const int S = mask.config().tileSize;
    if (a.tileSize != b.tileSize || a.cellMm != b.cellMm || S != o.mask.config().tileSize || terr.nz != o.terr.nz ||
        x0 % S || y0 % S || x0 % a.tileSize || y0 % a.tileSize || x0 >= onx || y0 >= ony || x0 + nx <= 0 || y0 + ny <= 0 ||
        !o.drops.empty() || !boxes.empty() || tickN != 0) return {};
    for (int s = 0; s < 4; ++s)
        if (a.spongeCols[s] || b.spongeCols[s]) return {};
    std::vector<uint8_t> keep((size_t)nx * ny, 0);
    for (int j = std::max(0, -y0); j < std::min(ny, ony - y0); ++j)
        for (int i = std::max(0, -x0); i < std::min(nx, onx - x0); ++i) {
            const uint32_t n = terr.count(i, j), r = 2 * terr.first(i, j), q = 2 * o.terr.first(i + x0, j + y0);
            keep[(size_t)j * nx + i] = !o.cellared(i + x0, j + y0) && // (#6427) its held water goes by the store
                                       n == o.terr.count(i + x0, j + y0) && terr.shareUm(i, j) == o.terr.shareUm(i + x0, j + y0) &&
                                       std::equal(terr.runs.begin() + r, terr.runs.begin() + r + 2 * n, o.terr.runs.begin() + q) &&
                                       ((placed.empty() && o.placed.empty()) || g.cut(i, j) == o.g.cut(i + x0, j + y0));
            static int shown = 0;
            if (!keep[(size_t)j * nx + i] && shown < 8) {
                ++shown;
                std::printf("[diag] not carried (%d, %d): runs new %u old %u, share %d / %d, cut same %d/%d; new", i, j, (unsigned)n, (unsigned)o.terr.count(i + x0, j + y0),
                            (int)terr.shareUm(i, j), (int)o.terr.shareUm(i + x0, j + y0), (int)(g.cut(i, j) == o.g.cut(i + x0, j + y0)), 1);
                for (uint32_t k = 0; k < 2 * n; ++k) std::printf(" %d", (int)terr.runs[r + k]);
                std::printf(" old");
                for (uint32_t k = 0; k < 2 * o.terr.count(i + x0, j + y0); ++k) std::printf(" %d", (int)o.terr.runs[q + k]);
                std::printf("; placed %d/%d\n", (int)placed.count((size_t)j * nx + i), (int)o.placed.count((size_t)(j + y0) * onx + i + x0));
            }
        }
    return keep;
}

// (#6562) the same rock but for the height of the floor under the lowest opening
static bool FloorOnly(const RockColumns& a, int ai, int aj, const RockColumns& b, int bi, int bj) {
    const uint32_t ga = a.groundK(ai, aj) > 0, gb = b.groundK(bi, bj) > 0;    // a floor is a run of its own
    const uint32_t na = a.count(ai, aj) - ga, nb = b.count(bi, bj) - gb;
    const auto ra = a.runs.begin() + 2 * (a.first(ai, aj) + ga);
    return na == nb && std::equal(ra, ra + 2 * na, b.runs.begin() + 2 * (b.first(bi, bj) + gb));
}

std::vector<std::array<int, 4>> Hybrid::cutBoxes(int x0, int y0, int nx, int ny) const {
    std::vector<std::array<int, 4>> cut;
    for (const Box& b : boxes) {
        const Rect f{ b.r.x0 - x0, b.r.y0 - y0, b.r.x1 - x0, b.r.y1 - y0 };
        const Rect r{ std::max(0, f.x0), std::max(0, f.y0), std::min(nx, f.x1), std::min(ny, f.y1) };
        if (r.empty()) continue;
        const bool inside = f.x0 > 0 && f.y0 > 0 && f.x1 < nx && f.y1 < ny &&
                            b.r.x0 > 0 && b.r.y0 > 0 && b.r.x1 < g.nx() && b.r.y1 < g.ny();
        if (!inside) cut.push_back({ r.x0, r.y0, r.x1, r.y1 });
    }
    return cut;
}

void Hybrid::prepareBox(const std::array<int, 4>& r) {
    Box b;
    b.r = Rect{ r[0], r[1], r[2], r[3] };
    b.c = boxCells(b.r);
    spare.push_back(std::move(b));
}

int64_t Hybrid::carry(Hybrid& o, int x0, int y0, const std::vector<uint8_t>& keep) {
    const int nx = g.nx(), ny = g.ny(), S = mask.config().tileSize;
    int64_t um = g.carry(o.g, x0, y0, keep);
    mask.carry(o.mask, x0 / S, y0 / S);
    for (Box& ob : o.boxes) {
        const Rect f{ ob.r.x0 - x0, ob.r.y0 - y0, ob.r.x1 - x0, ob.r.y1 - y0 };
        const Rect r{ std::max(0, f.x0), std::max(0, f.y0), std::min(nx, f.x1), std::min(ny, f.y1) };
        if (r.empty()) continue;
        // the box can move as it is: its ports' columns are in both windows, and the rock under it is the same
        bool whole = f.x0 > 0 && f.y0 > 0 && f.x1 < nx && f.y1 < ny &&
                     ob.r.x0 > 0 && ob.r.y0 > 0 && ob.r.x1 < o.g.nx() && ob.r.y1 < o.g.ny();
        for (int j = r.y0; j < r.y1 && whole; ++j)
            for (int i = r.x0; i < r.x1 && whole; ++i) whole = keep[(size_t)j * nx + i] != 0;
        Box nb;
        nb.r = r;
        nb.grownAt = ob.grownAt;
        // the steady clock goes on (moves come faster than steadyCloseTicks); not over columns that come in
        nb.stillAt = ob.stillAt;
        for (int j = r.y0; j < r.y1 && !ob.ref.empty(); ++j)
            for (int i = r.x0; i < r.x1; ++i) {
                if (!keep[(size_t)j * nx + i]) { ob.ref.clear(); break; }
                nb.ref.push_back(ob.ref[(size_t)(j - f.y0) * (f.x1 - f.x0) + (i - f.x0)]);
            }
        if (ob.ref.empty()) nb.ref.clear();
        if (whole) {
            nb.s = std::make_unique<Coupled>(g, *ob.c, *ob.s, x0, y0);
            ob.s.reset();
            nb.c = std::move(ob.c);
            const int64_t t = nb.c->totalUm();
            nb.c->setLedger(Ledger3{ t, 0, 0, 0 });
            um += t;
            boxes.push_back(std::move(nb));
            continue;
        }
        for (Box& p : spare)
            if (p.c && p.r == r) { nb.c = std::move(p.c); break; }
        if (!nb.c) nb.c = boxCells(r);
        Cells& c = *nb.c;
        const int di = f.x0 - r.x0, dj = f.y0 - r.y0;
        c.adoptState(*ob.c, di, dj);
        auto enters = [&](auto&& fn) {             // the box's columns that are not carried
            for (int j = r.y0; j < r.y1; ++j)
                for (int i = r.x0; i < r.x1; ++i)
                    if (!keep[(size_t)j * nx + i]) fn(i, j);
        };
        enters([&](int i, int j) {                 // other rock: o's water there is not taken
            const size_t q = (size_t)j * nx + i, a = (size_t)(j + y0) * o.g.nx() + i + x0;
            if (!cellar(q) && !o.cellar(a) && !placed.count(q) && !o.placed.count(a) &&
                FloorOnly(terr, i, j, o.terr, i + x0, j + y0)) { // (#6562) but over another floor it stays where it is
                const int64_t d = g.depthUm(i, j), held = c.fitColumnUm(i - r.x0, j - r.y0, d);
                g.setDepthUm(i, j, (int32_t)(d - held)); // 0, but where the caller gave more than there is room for: enters below
                um -= held;                        // counted with the cells below
                if (held == d) stacked.erase(q);
                return;
            }
            for (int k = 0; k < c.nz(); ++k)
                if (c.fillUm(i - r.x0, j - r.y0, k) > 0) c.setFillUm(i - r.x0, j - r.y0, k, 0);
        });
        const int64_t t = c.totalUm();
        c.setLedger(Ledger3{ t, 0, 0, 0 });
        um += t;
        enters([&](int i, int j) {                 // as rebuild's step 3
            const size_t q = (size_t)j * nx + i;
            const int64_t u = (int64_t)g.velXMmS(i, j) * 1000000, v = (int64_t)g.velYMmS(i, j) * 1000000;
            g.exchangeSeamUm(i, j, -c.enterColumnUm(i - r.x0, j - r.y0, kb2[q], kl2[q], g.depthUm(i, j), u, v, stacked.erase(q) > 0));
            g.setBedUm(i, j, kBlockedBedUm);
            g.setFaceVelE9(0, i, j, 0); g.setFaceVelE9(0, i + 1, j, 0);
            g.setFaceVelE9(1, i, j, 0); g.setFaceVelE9(1, i, j + 1, 0);
            if (const auto it = cellars.find(q); it != cellars.end() && it->second.heldUm > 0) // (#6427) and the cellar's
                it->second.heldUm -= c.enterColumnUm(i - r.x0, j - r.y0, terr.groundK(i, j), terr.lidK(i, j), it->second.heldUm, 0, 0);
        });
        addBox(std::move(nb));
        boxes.back().c->adoptPorts(*ob.c, di, dj);
    }
    spare.clear();
    for (const size_t a : o.stacked) {             // (#6562) still waiting for a box
        const int i = (int)(a % o.g.nx()) - x0, j = (int)(a / o.g.nx()) - y0;
        if (i >= 0 && j >= 0 && i < nx && j < ny && keep[(size_t)j * nx + i]) stacked.insert((size_t)j * nx + i);
    }
    std::sort(boxes.begin(), boxes.end(), [](const Box& p, const Box& q) { return p.r.y0 != q.r.y0 ? p.r.y0 < q.r.y0 : p.r.x0 < q.r.x0; });
    tickN = o.tickN;
    worstLedger = std::max(worstLedger, o.worstLedger);
    nRebuild += o.nRebuild;
    nShrinkRefused += o.nShrinkRefused;
    nSteadyClosed += o.nSteadyClosed; nCapClosed += o.nCapClosed; nCapRefused += o.nCapRefused; nCapLogged += o.nCapLogged;
    capLogAt = o.capLogAt;
    nProbed += o.nProbed;
    evalCache = o.evalCache;
    probesOk = false;
    std::fill(waterT.begin(), waterT.end(), 1);
    leaveParts();                              // (#6092) parts in the columns that came in
    return um;
}

} // namespace swe

#ifdef RAYLIBGAME_UNIT_TESTS
#include "jobsystem.h"
#include <gtest/gtest.h>

namespace {

using namespace swe;

// A stream along rows 20..25 of a world 160 x 48, flowing west over a 5 m step at column 80 into a pool. 1.5 m^3/s.
Terrain3 FallWorld(int x0, int y0, int nx, int ny) {
    Terrain3 t(nx, ny, 14);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const int wi = i + x0, wj = j + y0;
            const bool river = wj >= 20 && wj < 26;
            const int64_t bed = wi >= 80 ? 7000000 + (wi - 80) * 5000 : wi >= 68 ? 1000000 : 2000000 + wi * 5000;
            t.setBedUm(i, j, river ? bed : bed + 3000000);
        }
    return t;
}

std::unique_ptr<Hybrid> FallWindow(int x0, int y0, int nx, int ny) {
    Config c;
    c.nx = nx; c.ny = ny;
    return std::make_unique<Hybrid>(c, Config3{}, FallWorld(x0, y0, nx, ny), TierConfig{});
}

bool Falling(const Hybrid& h) {
    for (int b = 0; b < h.boxCount(); ++b) {
        const Cells& c = *h.cells(b);
        for (int k = 1; k < c.nz(); ++k)
            for (int j = 0; j < c.ny(); ++j)
                for (int i = 0; i < c.nx(); ++i)
                    if (c.fillUm(i, j, k) > 0 && !c.supported(i, j, k)) return true;
    }
    return false;
}

std::unique_ptr<Hybrid> RunningFall(int x0, int y0, int nx, int ny) {
    auto h = FallWindow(x0, y0, nx, ny);
    for (int j = 20 - y0; j < 26 - y0; ++j)
        for (int i = 68 - x0; i < 140 - x0; ++i) h->setDepthUm(i, j, i + x0 < 80 ? 1300000 : 260000);
    h->evaluate();
    for (int j = 20; j < 26; ++j) h->setSourceMm3s(140 - x0, j - y0, 250000000);
    for (int t = 0; t < 240; ++t) h->tick();
    EXPECT_TRUE(h->hasBox());
    EXPECT_TRUE(Falling(*h));
    return h;
}

// Carried to the same place, a window steps on bit-identically: the box moved whole (48 rows more on each side) and, where
// it stands at the window's edge, made again with its ports' memory.
TEST(SweCarry, SamePlaceStepsOnBitIdentical) {
    for (const bool edge : { false, true }) {
        SCOPED_TRACE(edge ? "box at the edge" : "box inside");
        const int y0 = edge ? 0 : -48, ny = edge ? 48 : 144;
        auto a = RunningFall(0, y0, 160, ny), twin = RunningFall(0, y0, 160, ny);
        ASSERT_EQ(a->stateHash(), twin->stateHash());
        EXPECT_EQ(a->cutBoxes(0, 0, 160, ny).empty(), !edge);
        auto n = FallWindow(0, y0, 160, ny);
        const auto keep = n->carryColumns(*a, 0, 0);
        ASSERT_EQ(std::count(keep.begin(), keep.end(), 1), 160 * ny);
        const int64_t um = a->totalUm();
        EXPECT_EQ(n->carry(*a, 0, 0, keep), um);
        for (int j = 20; j < 26; ++j) n->setSourceMm3s(140, j - y0, 250000000);
        EXPECT_EQ(n->totalUm(), um);
        EXPECT_EQ(n->massErrorUm(), 0);
        EXPECT_EQ(n->seamErrorUm(), 0);
        EXPECT_EQ(n->stateHash(), twin->stateHash());
        for (int t = 0; t < 200; ++t) {
            n->tick();
            twin->tick();
            ASSERT_EQ(n->stateHash(), twin->stateHash()) << "tick " << t;
        }
        EXPECT_EQ(n->worstLedgerUm(), 0);
    }
}

// (#6562) Carried over a floor a metre higher or lower, a column keeps its cells over it and their momentum: no water in the
// rock, no gap over a lower floor, and what the caller counted is what comes in or goes.
TEST(SweCarry, AnotherFloorKeepsTheWaterOverIt) {
    const auto ref = RunningFall(0, 0, 160, 48);
    // whole: the caller counts a whole metre, a little more than the buried cell held: the rest comes off the top
    for (const auto& [up, whole] : { std::pair{ 1, false }, std::pair{ 1, true }, std::pair{ -1, true } }) {
        SCOPED_TRACE(testing::Message() << "up " << up << ", whole metre " << whole);
        auto a = RunningFall(0, 0, 160, 48);
        Terrain3 t = FallWorld(0, 0, 160, 48);
        auto moved = [](int i, int j) { return i >= 71 && i < 75 && j >= 22 && j < 24; }; // in the pool, its bed at 1 m
        for (int j = 22; j < 24; ++j)
            for (int i = 71; i < 75; ++i) t.setBedUm(i, j, 1000000 + up * 1000000);
        Config c;
        c.nx = 160; c.ny = 48;
        Hybrid n(c, Config3{}, t, TierConfig{});
        const auto keep = n.carryColumns(*a, 0, 0);
        auto cell = [](const Hybrid& h, int i, int j, int k) { // its fill
            const int b = h.boxAt(i, j);
            return (int64_t)h.cells(b)->fillUm(i - h.boxX(b), j - h.boxY(b), k);
        };
        int64_t want = 0, moving = 0;
        for (int j = 0; j < 48; ++j)
            for (int i = 0; i < 160; ++i) {
                ASSERT_EQ(keep[(size_t)j * 160 + i] == 0, moved(i, j)) << i << ", " << j;
                int64_t um = ref->columnWaterUm(i, j);
                if (moved(i, j)) {
                    ASSERT_GE(ref->boxAt(i, j), 0);
                    ASSERT_GT(um, 1000000);
                    um -= whole ? up * 1000000 : cell(*ref, i, j, 1); // counted now, or it was
                    n.setDepthUm(i, j, (int32_t)um);
                }
                want += um;
            }
        n.carry(*a, 0, 0, keep);
        EXPECT_EQ(n.totalUm(), want);
        EXPECT_EQ(n.massErrorUm(), 0);
        for (int j = 22; j < 24; ++j)
            for (int i = 71; i < 75; ++i) {
                const int b = n.boxAt(i, j), ob = ref->boxAt(i, j);
                ASSERT_GE(b, 0);
                const Cells &now = *n.cells(b), &was = *ref->cells(ob);
                const int x = i - n.boxX(b), y = j - n.boxY(b), ox = i - ref->boxX(ob), oy = j - ref->boxY(ob), floor = 1 + up;
                for (int k = 0; k < floor; ++k) EXPECT_TRUE(now.solid(x, y, k) && now.fillUm(x, y, k) == 0) << "water in the rock";
                if (up < 0) { EXPECT_EQ(now.fillUm(x, y, 0), now.openUm(x, y, 0)) << "a gap over the floor"; }
                int64_t off = up > 0 && whole ? 1000000 - was.fillUm(ox, oy, 1) : 0;
                EXPECT_GE(off, 0);
                for (int k = now.nz() - 1; k >= std::max(1, floor); --k) {
                    const int64_t had = was.fillUm(ox, oy, k), cut = std::min(off, had);
                    off -= cut;
                    EXPECT_EQ(now.fillUm(x, y, k), had - cut) << "layer " << k;
                    for (int ax = 0; ax < 3 && had > 0; ++ax) { // what is left keeps its velocity
                        EXPECT_EQ(now.momentum(x, y, k, ax), (int64_t)((__int128)was.momentum(ox, oy, k, ax) * (had - cut) / had)) << "layer " << k;
                        moving += std::abs(now.momentum(x, y, k, ax));
                    }
                }
                EXPECT_EQ(off, 0);
            }
        EXPECT_GT(moving, 0);
        for (int t2 = 0; t2 < 100; ++t2) n.tick();
        EXPECT_EQ(n.massErrorUm(), 0);
        EXPECT_EQ(n.worstLedgerUm(), 0);
    }
}

// (#6562) More than the column has room for is in it all the same: none is lost
TEST(SweCarry, AnotherFloorWithoutRoomLosesNothing) {
    auto a = RunningFall(0, 0, 160, 48);
    Terrain3 t = FallWorld(0, 0, 160, 48);
    t.setBedUm(72, 22, 2000000);
    Config c;
    c.nx = 160; c.ny = 48;
    Hybrid n(c, Config3{}, t, TierConfig{});
    const auto keep = n.carryColumns(*a, 0, 0);
    ASSERT_EQ(keep[(size_t)22 * 160 + 72], 0);
    ASSERT_GE(a->boxAt(72, 22), 0);
    const int64_t want = a->totalUm() - a->columnWaterUm(72, 22) + 20000000;
    n.setDepthUm(72, 22, 20000000); // 12 m of room
    n.carry(*a, 0, 0, keep);
    EXPECT_EQ(n.totalUm(), want);
    EXPECT_EQ(n.columnWaterUm(72, 22), 20000000);
    EXPECT_EQ(n.massErrorUm(), 0);
}

// Windows that cut the box: every kept cell, column and inner face as it was, falling water in the air; the ledgers exact;
// the same on 1, 4 and 8 threads.
TEST(SweCarry, CutBoxKeepsItsWaterAndMomentum) {
    struct Cut { int x0, y0; };
    const auto ref = RunningFall(0, 0, 160, 48);
    for (const Cut w : { Cut{ 80, 0 }, Cut{ -80, 0 }, Cut{ 32, 16 }, Cut{ 16, -16 } }) {
        SCOPED_TRACE(testing::Message() << w.x0 << ", " << w.y0);
        uint64_t hash[3];
        for (int run = 0; run < 3; ++run) {
            JobSystem js(run == 0 ? 1 : run == 1 ? 4 : 8);
            auto a = RunningFall(0, 0, 160, 48);
            auto n = FallWindow(w.x0, w.y0, 160, 48);
            for (const auto& r : a->cutBoxes(w.x0, w.y0, 160, 48)) n->prepareBox(r);
            const auto keep = n->carryColumns(*a, w.x0, w.y0);
            ASSERT_FALSE(keep.empty());
            int64_t want = 0;
            const int64_t got = n->carry(*a, w.x0, w.y0, keep);
            for (int j = 0; j < 48; ++j)
                for (int i = 0; i < 160; ++i) {
                    if (!keep[(size_t)j * 160 + i]) continue;
                    const int oi = i + w.x0, oj = j + w.y0, b = n->boxAt(i, j), ob = ref->boxAt(oi, oj);
                    want += ref->columnWaterUm(oi, oj);
                    ASSERT_EQ(n->columnWaterUm(i, j), ref->columnWaterUm(oi, oj)) << i << ", " << j;
                    ASSERT_EQ(b < 0, ob < 0);
                    if (i > 0 && keep[(size_t)j * 160 + i - 1]) { ASSERT_EQ(n->g.qxE9(i, j), ref->g.qxE9(oi, oj)); }
                    if (b < 0) continue;
                    const Cells &c = *n->cells(b), &oc = *ref->cells(ob);
                    for (int k = 0; k < c.nz(); ++k) {
                        const int ci = i - n->boxX(b), cj = j - n->boxY(b), di = oi - ref->boxX(ob), dj = oj - ref->boxY(ob);
                        ASSERT_EQ(c.fillUm(ci, cj, k), oc.fillUm(di, dj, k));
                        for (int ax = 0; ax < 3; ++ax) ASSERT_EQ(c.momentum(ci, cj, k, ax), oc.momentum(di, dj, k, ax));
                    }
                }
            EXPECT_EQ(got, want);
            EXPECT_EQ(n->totalUm(), want);
            n->setJobs(&js);
            for (int t = 0; t < 120; ++t) n->tick();
            EXPECT_EQ(n->massErrorUm(), 0);
            EXPECT_EQ(n->worstLedgerUm(), 0);
            hash[run] = n->stateHash();
            n->setJobs(nullptr);
        }
        EXPECT_EQ(hash[0], hash[1]);
        EXPECT_EQ(hash[0], hash[2]);
    }
}

// A box at rest keeps its steady clock (TierConfig::steadyCloseTicks), moved whole or cut: else a walking player's moves
// would keep every box open for good.
TEST(SweCarry, SteadyClockGoesOn) {
    for (const int x0 : { 16, 64 }) {
        SCOPED_TRACE(x0);
        Terrain3 t(160, 160, 8);
        for (int j = 0; j < 160; ++j)
            for (int i = 0; i < 160; ++i) t.setBedUm(i, j, 2000000);
        Config c;
        c.nx = c.ny = 160;
        Hybrid a(c, Config3{}, t, TierConfig{}), n(c, Config3{}, t, TierConfig{});
        for (int j = 0; j < 160; ++j)
            for (int i = 0; i < 160; ++i) a.setDepthUm(i, j, 2000000);
        a.evaluate();
        a.receiveDrop(80, 80, 81, 81, 1000);
        for (int k = 0; k < 100; ++k) a.tick();
        ASSERT_EQ(a.boxCount(), 1);
        const int64_t steady = a.steadyTicks(0);
        ASSERT_GT(steady, 50);
        ASSERT_EQ(a.cutBoxes(x0, 0, 160, 160).empty(), x0 == 16);
        const auto keep = n.carryColumns(a, x0, 0);
        for (int j = 0; j < 160; ++j)
            for (int i = 160 - x0; i < 160; ++i) n.setDepthUm(i, j, 2000000); // the lake goes on where the window comes in
        n.carry(a, x0, 0, keep);
        ASSERT_EQ(n.boxCount(), 1);
        EXPECT_EQ(n.steadyTicks(0), steady);
        EXPECT_EQ(n.massErrorUm(), 0);
        if (x0 == 16) { // the cut box's new edge is a wall where a port was: only the whole one is sure to stay as it is
            for (int k = 0; k < 20; ++k) n.tick();
            EXPECT_EQ(n.steadyTicks(0), steady + 20);
        }
    }
}

// (#6092) A wall cut into a column after the old window's rock was read has the same runs as no wall: such a column is not carried,
// nor one whose cut went. The same cuts are carried with their water.
TEST(SweCarry, NewAndGoneCutsAreNotCarriedOver) {
    swe::Cut thin;                                     // a wall 0.5 m thick in the west half of the column
    thin.topUm = 6000000;
    thin.mask.fill(0xff00);
    thin.edge = { 0, 0xffff, 0xff00, 0xff00 };
    auto window = [&](bool wall) {
        Config c;
        c.nx = c.ny = 48;
        auto h = std::make_unique<Hybrid>(c, Config3{}, Terrain3(48, 48, 8), TierConfig{});
        std::vector<ColumnRock> cols;
        for (int j = 0; j < 48 && wall; ++j) {
            ColumnRock r{ 20, j, {} };
            r.placed = true;
            r.cut = thin;
            cols.push_back(r);
        }
        h->setColumns(cols);
        return h;
    };
    for (const bool was : { false, true })
        for (const bool is : { false, true }) {
            SCOPED_TRACE(testing::Message() << was << " to " << is);
            auto o = window(was), n = window(is);
            for (int j = 0; j < 48; ++j)
                for (int i = 0; i < 48; ++i) o->setDepthUm(i, j, 1000000);
            const auto keep = n->carryColumns(*o, 0, 0);
            ASSERT_EQ(keep.size(), 48u * 48u);
            const int64_t got = n->carry(*o, 0, 0, keep);
            for (int j = 0; j < 48; ++j) {
                ASSERT_EQ(keep[(size_t)j * 48 + 20], was == is);
                ASSERT_EQ(n->g.cut(20, j) == thin, is) << "row " << j;
            }
            EXPECT_EQ(std::count(keep.begin(), keep.end(), 1), was == is ? 48 * 48 : 48 * 47);
            EXPECT_EQ(got, n->totalUm());
            for (int t = 0; t < 40; ++t) n->tick();
            EXPECT_EQ(n->massErrorUm(), 0);
        }
}

TEST(SweCarry, NothingToCarry) {
    auto a = FallWindow(0, 0, 160, 48);
    EXPECT_TRUE(FallWindow(8, 0, 160, 48)->carryColumns(*a, 8, 0).empty());      // not on the tile grid
    EXPECT_TRUE(FallWindow(160, 0, 160, 48)->carryColumns(*a, 160, 0).empty());  // no overlap
    a->receiveDrop(100, 22, 101, 23, 100000);
    EXPECT_TRUE(FallWindow(16, 0, 160, 48)->carryColumns(*a, 16, 0).empty());    // a drop pending
    a->evaluate();
    // a column whose rock changed is left out
    Terrain3 t = FallWorld(16, 0, 160, 48);
    t.set(10, 30, 13, true);
    auto b = FallWindow(0, 0, 160, 48);
    Config c;
    c.nx = 160; c.ny = 48;
    const auto keep = Hybrid(c, Config3{}, t, TierConfig{}).carryColumns(*b, 16, 0);
    ASSERT_EQ(keep.size(), 160u * 48u);
    EXPECT_EQ(keep[30 * 160 + 10], 0);
    EXPECT_EQ(std::count(keep.begin(), keep.end(), 1), 144 * 48 - 1);
}

} // namespace
#endif
