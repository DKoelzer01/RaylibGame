#pragma once
#include <cmath>
#include <cstdint>
#include <functional>
#include <vector>

// Implicit Position-Based Fluids (Diaz et al., SIGGRAPH Asia 2025), part 1: grid + kernels (#4210).
namespace Ipbf {

constexpr float kSpacing = 0.25f; // m, particle spacing
constexpr float kRadius = 0.5f;   // m, kernel radius = 2 * spacing
constexpr float kRho0 = 1000.f;   // kg/m^3, rest density
constexpr float kMass = kRho0 * kSpacing * kSpacing * kSpacing; // kg per particle
constexpr float kDt = 1.f / 60.f; // s, sim timestep
// the kernels' constants (folded at compile time; shared by ipbf.cpp and the lane walk in ipbf_lanes.cpp)
constexpr float kPoly6Coef = 315.f / (64.f * 3.14159265358979323846f * (kRadius * kRadius * kRadius) * (kRadius * kRadius * kRadius) * (kRadius * kRadius * kRadius));
constexpr float kSpikyCoef = -45.f / (3.14159265358979323846f * (kRadius * kRadius * kRadius) * (kRadius * kRadius * kRadius));

struct Vec3 { float x, y, z; };
inline Vec3 operator+(Vec3 a, Vec3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec3 operator-(Vec3 a, Vec3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec3 operator*(Vec3 a, float s) { return {a.x * s, a.y * s, a.z * s}; }
inline float dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

// poly6 weight; r2 = squared distance in m^2: 315/(64 pi h^9) (h^2 - r^2)^3 for r^2 < h^2, else 0.
// (cost pass, #4210) the kernels are inline (they were an out-of-line call per neighbour pair; the engine builds with
// -ffp-contract=off and no -ffast-math, so inlining does not change a bit: the pinned hashes hold)
inline float KernelW(float r2) {
    const float h2 = kRadius * kRadius;
    if (r2 >= h2) return 0.f;
    const float t = h2 - r2;
    return kPoly6Coef * t * t * t; // (pass f) folded at compile time (was std::pow(kRadius, 9) per call)
}
// (cost pass) the spiky gradient's scalar: KernelGradW(d, r2) == d * KernelGradCoef(r2) bit for bit when
// 0 < r2 < kRadius^2 ({0, 0, 0} otherwise), so a neighbour list can store the coefficient (4 B) instead of the vector
inline float KernelGradCoef(float r2) {
    const float r = std::sqrt(r2);
    return kSpikyCoef * (kRadius - r) * (kRadius - r) / r;
}
// Spiky gradient -45/(pi h^6) (h - r)^2 d / r. Spiky, not poly6: it stays strong near r = 0 (the poly6 gradient vanishes
// there), which the PBF pressure/impulse terms need (Diaz 2025).
inline Vec3 KernelGradW(Vec3 d, float r2) {
    if (r2 <= 0.f || r2 >= kRadius * kRadius) return {0.f, 0.f, 0.f}; // spiky is singular at r = 0: zero
    return d * KernelGradCoef(r2);
}

// Uniform grid, cell size kRadius. Build: stable counting sort (parallel with a ParRanges, same result). ForEachNeighbour: 27-cell
// stencil, fixed order (dz, dy, dx loops outer to inner, each -1..1 ascending), ascending index
// within a cell: neighbour sums identical on any thread count.
// (#4906) Parallel-for hook for Grid::Build: parts(n) is the part count for n items, ranges(n, f) calls f(part, begin, end)
// for the parts 0..parts(n)-1 (split n * p / parts), in any order and on any thread, returning when all are done.
struct ParRanges {
    virtual ~ParRanges() = default;
    virtual int parts(int n) const = 0;
    virtual void ranges(int n, const std::function<void(int, int, int)>& f) = 0;
};

class Grid {
public:
    // cell: the cell size and the neighbour radius (pass g: > kRadius for the skin list of Solver; kRadius = the
    // kernel's neighbours, bit-identical to before)
    // par (#4906): a stable parallel counting sort (per-part histograms laid out in part order), the same sorted_/offs_/spos_
    // as the serial build on any part count; null, or too many cells for the histograms: the serial build.
    void Build(const std::vector<Vec3>& pos, float cell = kRadius, ParRanges* par = nullptr);
    template <class F>
    void ForEachNeighbour(int i, F&& f) const {
        const Vec3 p = pos_[i];
        const int cx = (int)std::floor(p.x / cell_) - ox_, cy = (int)std::floor(p.y / cell_) - oy_,
                  cz = (int)std::floor(p.z / cell_) - oz_;
        const float r2max = cell_ * cell_;
        for (int dz = -1; dz <= 1; ++dz)
            for (int dy = -1; dy <= 1; ++dy)
                for (int dx = -1; dx <= 1; ++dx) {
                    const int x = cx + dx, y = cy + dy, z = cz + dz;
                    if (x < 0 || x >= nx_ || y < 0 || y >= ny_ || z < 0 || z >= nz_) continue;
                    const int c = (z * ny_ + y) * nx_ + x;
                    for (int k = offs_[c]; k < offs_[c + 1]; ++k) {
                        const int j = sorted_[k];
                        if (j == i) continue;
                        const Vec3 d = pos_[j] - p;
                        if (dot(d, d) <= r2max) f(j, d);
                    }
                }
    }
    // (pass k) Green-2008 style sorted cell runs: the positions gathered in cell order (spos()[k] = pos[sorted()[k]]), and
    // ForEachRun(p, f) calls f(k0, k1) for the 9 (dz, dy) rows of p's 27-cell stencil in ForEachNeighbour's order, each
    // row's 3 x-cells (clipped to the grid) being ONE contiguous slot range [k0, k1) (cells are x-fastest). Walking the
    // slots in order (and skipping the particle's own slot) visits the same candidates in the same order as
    // ForEachNeighbour: sums over them are bit-identical, with no per-particle neighbour list stored.
    const std::vector<int>& sorted() const { return sorted_; }
    const Vec3* spos() const { return spos_.data(); }
    template <class F>
    void ForEachRun(Vec3 p, F&& f) const {
        const int cx = (int)std::floor(p.x / cell_) - ox_, cy = (int)std::floor(p.y / cell_) - oy_,
                  cz = (int)std::floor(p.z / cell_) - oz_;
        const int x0 = cx > 0 ? cx - 1 : 0, x1 = cx + 1 < nx_ ? cx + 1 : nx_ - 1;
        if (x0 > x1) return;
        for (int dz = -1; dz <= 1; ++dz)
            for (int dy = -1; dy <= 1; ++dy) {
                const int y = cy + dy, z = cz + dz;
                if (y < 0 || y >= ny_ || z < 0 || z >= nz_) continue;
                const int row = (z * ny_ + y) * nx_;
                const int k0 = offs_[row + x0], k1 = offs_[row + x1 + 1];
                if (k0 < k1) f(k0, k1);
            }
    }
    size_t bytes() const { // (pass k) allocated working set
        return (pos_.capacity() + spos_.capacity()) * sizeof(Vec3)
             + (offs_.capacity() + sorted_.capacity() + cellOf_.capacity() + cursor_.capacity() + hist_.capacity() + chunk_.capacity()) * sizeof(int);
    }
private:
    std::vector<Vec3> pos_, spos_;
    std::vector<int> offs_;   // [cells+1]; cell c's range in sorted_ is [offs_[c], offs_[c+1])
    std::vector<int> sorted_; // particle indices grouped by cell, ascending within a cell
    std::vector<int> cellOf_, cursor_; // Build's scratch (pass f: kept, not allocated per build)
    std::vector<int> hist_, chunk_; // (#4906) the parallel build's per-part histograms and per-cell-range sums
    float cell_ = kRadius;
    int ox_ = 0, oy_ = 0, oz_ = 0; // origin cell = floor(min / kRadius) per axis
    int nx_ = 0, ny_ = 0, nz_ = 0; // dimensions in cells
};

} // namespace Ipbf
