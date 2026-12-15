#include "ipbf.h"
namespace Ipbf {

float KernelW(float r2) {
    // poly6: 315/(64 pi h^9) (h^2 - r^2)^3 for r^2 < h^2, else 0.
    const float h2 = kRadius * kRadius;
    if (r2 >= h2) return 0.f;
    // (pass f) folded at compile time (was std::pow(kRadius, 9) per call)
    constexpr float h3 = kRadius * kRadius * kRadius;
    constexpr float kPoly6 = 315.f / (64.f * 3.14159265358979323846f * h3 * h3 * h3);
    const float t = h2 - r2;
    return kPoly6 * t * t * t;
}

Vec3 KernelGradW(Vec3 d, float r2) {
    // Spiky gradient -45/(pi h^6) (h - r)^2 d / r. Spiky, not poly6: it stays strong near r = 0
    // (the poly6 gradient vanishes there), which the PBF pressure/impulse terms need (Diaz 2025).
    const float h = kRadius;
    if (r2 <= 0.f || r2 >= h * h) return {0.f, 0.f, 0.f}; // spiky is singular at r = 0: zero
    const float r = std::sqrt(r2);
    constexpr float h3 = kRadius * kRadius * kRadius;
    constexpr float kSpiky = -45.f / (3.14159265358979323846f * h3 * h3); // (pass f) folded (was std::pow(h, 6) per call)
    const float coeff = kSpiky * (h - r) * (h - r) / r;
    return d * coeff;
}

void Grid::Build(const std::vector<Vec3>& pos, float cell) {
    cell_ = cell;
    pos_ = pos;
    const int n = (int)pos.size();
    offs_.clear(); sorted_.clear(); spos_.clear();
    if (n == 0) { ox_ = oy_ = oz_ = nx_ = ny_ = nz_ = 0; return; }
    float minx = pos[0].x, maxx = minx, miny = pos[0].y, maxy = miny, minz = pos[0].z, maxz = minz;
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
    offs_.assign(cells + 1, 0);
    for (int i = 0; i < n; ++i) {
        const int c = ((int)std::floor(pos[i].z / cell) - oz_) * ny_ * nx_
                    + ((int)std::floor(pos[i].y / cell) - oy_) * nx_
                    + ((int)std::floor(pos[i].x / cell) - ox_);
        cellOf[i] = c;
        ++offs_[c + 1];
    }
    for (int c = 1; c <= cells; ++c) offs_[c] += offs_[c - 1];
    sorted_.resize(n);
    std::vector<int>& cursor = cursor_;
    cursor.assign(offs_.begin(), offs_.begin() + cells);
    for (int i = 0; i < n; ++i) sorted_[cursor[cellOf[i]]++] = i; // stable: indices ascend within a cell
    spos_.resize(n); // (pass k) the sorted copy for ForEachRun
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

TEST(IpbfKernel, Poly6Values) {
    using namespace Ipbf;
    // W(0) = 315/(64 pi h^9) * h^6 = 315/(64 pi h^3).
    EXPECT_NEAR(KernelW(0.f), 315.f / (64.f * 3.14159265358979323846f * kRadius * kRadius * kRadius), 1e-4f);
    EXPECT_FLOAT_EQ(KernelW(kRadius * kRadius), 0.f); // r^2 == h^2 is at/outside the kernel
    EXPECT_GT(KernelW(0.25f * kRadius * kRadius), 0.f);
    EXPECT_GT(KernelW(0.5f * kRadius * kRadius), 0.f);
}
#endif // RAYLIBGAME_UNIT_TESTS
