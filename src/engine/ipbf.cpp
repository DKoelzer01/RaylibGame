#include "ipbf.h"
#include <algorithm>
namespace Ipbf {

// KernelW, KernelGradCoef, KernelGradW: inline in ipbf.h (cost pass: an out-of-line call per neighbour pair)

void Grid::Build(const std::vector<Vec3>& pos, float cell, ParRanges* par) {
    cell_ = cell;
    pos_ = pos;
    const int n = (int)pos.size();
    offs_.clear(); sorted_.clear(); spos_.clear();
    if (n == 0) { ox_ = oy_ = oz_ = nx_ = ny_ = nz_ = 0; return; }
    // (#4906) the parallel path: at least 4096 particles and parts > 1 (checked again once the cell count is known)
    const int parts = par && n >= 4096 ? par->parts(n) : 1;
    float minx = pos[0].x, maxx = minx, miny = pos[0].y, maxy = miny, minz = pos[0].z, maxz = minz;
    if (parts > 1) { // per-part min/max, combined: min/max are exact in any order
        struct Box { float lo[3], hi[3]; };
        std::vector<Box> bx(parts);
        par->ranges(n, [&](int p, int a, int e) {
            Box b{{pos[a].x, pos[a].y, pos[a].z}, {pos[a].x, pos[a].y, pos[a].z}};
            for (int i = a; i < e; ++i) {
                const float v[3] = {pos[i].x, pos[i].y, pos[i].z};
                for (int k = 0; k < 3; ++k) { if (v[k] < b.lo[k]) b.lo[k] = v[k]; if (v[k] > b.hi[k]) b.hi[k] = v[k]; }
            }
            bx[p] = b;
        });
        minx = bx[0].lo[0]; miny = bx[0].lo[1]; minz = bx[0].lo[2]; maxx = bx[0].hi[0]; maxy = bx[0].hi[1]; maxz = bx[0].hi[2];
        for (int p = 1; p < parts; ++p) {
            minx = std::min(minx, bx[p].lo[0]); miny = std::min(miny, bx[p].lo[1]); minz = std::min(minz, bx[p].lo[2]);
            maxx = std::max(maxx, bx[p].hi[0]); maxy = std::max(maxy, bx[p].hi[1]); maxz = std::max(maxz, bx[p].hi[2]);
        }
    } else
    for (const Vec3& p : pos) {
        if (p.x < minx) minx = p.x; if (p.x > maxx) maxx = p.x;
        if (p.y < miny) miny = p.y; if (p.y > maxy) maxy = p.y;
        if (p.z < minz) minz = p.z; if (p.z > maxz) maxz = p.z;
    }
    ox_ = (int)std::floor(minx / cell); oy_ = (int)std::floor(miny / cell); oz_ = (int)std::floor(minz / cell);
    nx_ = (int)std::floor(maxx / cell) - ox_ + 1;
    ny_ = (int)std::floor(maxy / cell) - oy_ + 1;
    nz_ = (int)std::floor(maxz / cell) - oz_ + 1;
    const int cells = nx_ * ny_ * nz_;
    std::vector<int>& cellOf = cellOf_; // (pass f) scratch kept across builds: no allocation per build
    cellOf.resize(n);
    auto cellIndex = [&](int i) {
        return ((int)std::floor(pos[i].z / cell) - oz_) * ny_ * nx_
             + ((int)std::floor(pos[i].y / cell) - oy_) * nx_
             + ((int)std::floor(pos[i].x / cell) - ox_);
    };
    sorted_.resize(n);
    spos_.resize(n); // (pass k) the sorted copy for ForEachRun
    // the histograms are parts x cells ints: only when that stays within 8 n (a sparse grid builds serially)
    if (parts > 1 && (int64_t)cells * parts <= 8 * (int64_t)n) {
        hist_.assign((size_t)cells * parts, 0); // hist_[p * cells + c]: part p's count in cell c
        par->ranges(n, [&](int p, int a, int e) {
            int* h = hist_.data() + (size_t)p * cells;
            for (int i = a; i < e; ++i) { const int c = cellIndex(i); cellOf[i] = c; ++h[c]; }
        });
        // per cell range: total per cell (offs_[c + 1]), and each part's count turned into its exclusive prefix in the cell
        offs_.assign(cells + 1, 0);
        const int cparts = par->parts(cells);
        chunk_.assign(cparts + 1, 0);
        par->ranges(cells, [&](int q, int a, int e) {
            int sum = 0;
            for (int c = a; c < e; ++c) {
                int run = 0;
                for (int p = 0; p < parts; ++p) { int& h = hist_[(size_t)p * cells + c]; const int cnt = h; h = run; run += cnt; }
                sum += run;
                offs_[c + 1] = run;
            }
            chunk_[q + 1] = sum;
        });
        for (int q = 1; q <= cparts; ++q) chunk_[q] += chunk_[q - 1];
        par->ranges(cells, [&](int q, int a, int e) { // the running prefix of the cell totals, from the range's start
            int s = chunk_[q];
            for (int c = a; c < e; ++c) { const int t = offs_[c + 1]; offs_[c + 1] = s += t; }
        });
        par->ranges(n, [&](int p, int a, int e) { // part p's particles land after parts 0..p-1's in the cell: stable
            int* h = hist_.data() + (size_t)p * cells;
            for (int i = a; i < e; ++i) { const int c = cellOf[i]; sorted_[offs_[c] + h[c]++] = i; }
        });
        par->ranges(n, [&](int, int a, int e) { for (int k = a; k < e; ++k) spos_[k] = pos[sorted_[k]]; });
        return;
    }
    offs_.assign(cells + 1, 0);
    for (int i = 0; i < n; ++i) {
        const int c = cellIndex(i);
        cellOf[i] = c;
        ++offs_[c + 1];
    }
    for (int c = 1; c <= cells; ++c) offs_[c] += offs_[c - 1];
    std::vector<int>& cursor = cursor_;
    cursor.assign(offs_.begin(), offs_.begin() + cells);
    for (int i = 0; i < n; ++i) sorted_[cursor[cellOf[i]]++] = i; // stable: indices ascend within a cell
    for (int k = 0; k < n; ++k) spos_[k] = pos[sorted_[k]];
}

} // namespace Ipbf

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#include <algorithm>
#include <cmath>

namespace {
// 200 pseudo-random particles in [0, 2)^3 m from a fixed LCG (Numerical Recipes constants).
std::vector<Ipbf::Vec3> LcgParticles() {
    std::vector<Ipbf::Vec3> pos(200);
    uint32_t s = 12345u;
    for (int i = 0; i < 200; ++i) {
        auto rnd = [&]() { s = s * 1664525u + 1013904223u; return (float)((s >> 8) & 0xFFFFFFu) / 16777215.f; };
        pos[i] = Ipbf::Vec3{rnd() * 2.f, rnd() * 2.f, rnd() * 2.f};
    }
    return pos;
}
} // namespace

TEST(IpbfGrid, BuildIsDeterministic) {
    const std::vector<Ipbf::Vec3> pos = LcgParticles();
    Ipbf::Grid a, b;
    a.Build(pos);
    b.Build(pos);
    std::vector<int> seqA, seqB;
    for (int i = 0; i < 200; ++i) a.ForEachNeighbour(i, [&](int j, Ipbf::Vec3) { seqA.push_back(j); });
    for (int i = 0; i < 200; ++i) b.ForEachNeighbour(i, [&](int j, Ipbf::Vec3) { seqB.push_back(j); });
    EXPECT_EQ(seqA, seqB);
    EXPECT_FALSE(seqA.empty()) << "0.25 m spacing in a 2 m cube must give neighbours within 0.5 m";
}

TEST(IpbfGrid, NeighboursMatchBruteForce) {
    // The visit order (cell-major in the fixed stencil order, ascending index within a cell) is what
    // makes density/impulse sums identical on any thread count (#4210).
    using namespace Ipbf;
    const std::vector<Vec3> pos = LcgParticles(); // in [0,2)^3: Build's origin cell is (0,0,0)
    Grid g;
    g.Build(pos);
    auto cell = [](const Vec3& p, int& x, int& y, int& z) {
        x = (int)std::floor(p.x / kRadius); y = (int)std::floor(p.y / kRadius); z = (int)std::floor(p.z / kRadius);
    };
    int ix, iy, iz;
    for (int i = 0; i < 200; ++i) {
        std::vector<int> got;
        g.ForEachNeighbour(i, [&](int j, Vec3) { got.push_back(j); });
        std::vector<int> bf; // brute force: every j != i within kRadius, ascending j
        for (int j = 0; j < 200; ++j)
            if (j != i && dot(pos[j] - pos[i], pos[j] - pos[i]) <= kRadius * kRadius) bf.push_back(j);
        std::vector<int> sortedGot(got);
        std::sort(sortedGot.begin(), sortedGot.end());
        EXPECT_EQ(sortedGot, bf) << "neighbour set of particle " << i;
        cell(pos[i], ix, iy, iz);
        long long prev = -1;
        for (const int j : got) {
            int jx, jy, jz;
            cell(pos[j], jx, jy, jz);
            const long long key = ((long long)(jz - iz + 1) * 9 + (jy - iy + 1) * 3 + (jx - ix + 1)) * 1000 + j;
            EXPECT_GT(key, prev) << "visit order of particle " << i << " at neighbour " << j;
            prev = key;
        }
    }
}

namespace {
// parts = 5 ranges run in reverse order on the calling thread: any order must give the same sort
struct ReverseRanges : Ipbf::ParRanges {
    int parts(int n) const override { return n < 5 ? 1 : 5; }
    void ranges(int n, const std::function<void(int, int, int)>& f) override {
        const int np = parts(n);
        for (int p = np - 1; p >= 0; --p) f(p, (int)((long long)n * p / np), (int)((long long)n * (p + 1) / np));
    }
};
} // namespace

TEST(IpbfGrid, ParallelBuildMatchesSerial) { // (#4906)
    std::vector<Ipbf::Vec3> pos(6000);
    uint32_t s = 777u;
    for (auto& p : pos) {
        auto rnd = [&]() { s = s * 1664525u + 1013904223u; return (float)((s >> 8) & 0xFFFFFFu) / 16777215.f; };
        p = Ipbf::Vec3{rnd() * 6.f - 1.f, rnd() * 3.f, rnd() * 4.f - 2.f};
    }
    ReverseRanges par;
    for (const float cell : {Ipbf::kRadius, 0.75f}) {
        Ipbf::Grid a, b;
        a.Build(pos, cell);
        b.Build(pos, cell, &par);
        EXPECT_EQ(a.sorted(), b.sorted());
        for (size_t k = 0; k < pos.size(); ++k) {
            ASSERT_EQ(a.spos()[k].x, b.spos()[k].x);
            ASSERT_EQ(a.spos()[k].y, b.spos()[k].y);
            ASSERT_EQ(a.spos()[k].z, b.spos()[k].z);
        }
        std::vector<int> sa, sb;
        for (int i = 0; i < 6000; i += 7) {
            a.ForEachNeighbour(i, [&](int j, Ipbf::Vec3) { sa.push_back(j); });
            b.ForEachNeighbour(i, [&](int j, Ipbf::Vec3) { sb.push_back(j); });
        }
        EXPECT_EQ(sa, sb);
        EXPECT_FALSE(sa.empty());
    }
}

TEST(IpbfKernel, Poly6Values) {
    using namespace Ipbf;
    // W(0) = 315/(64 pi h^9) * h^6 = 315/(64 pi h^3).
    EXPECT_NEAR(KernelW(0.f), 315.f / (64.f * 3.14159265358979323846f * kRadius * kRadius * kRadius), 1e-4f);
    EXPECT_FLOAT_EQ(KernelW(kRadius * kRadius), 0.f); // r^2 == h^2 is at/outside the kernel
    EXPECT_GT(KernelW(0.25f * kRadius * kRadius), 0.f);
    EXPECT_GT(KernelW(0.5f * kRadius * kRadius), 0.f);
}
#endif // RAYLIBGAME_UNIT_TESTS
