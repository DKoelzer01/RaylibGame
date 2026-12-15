#pragma once
#include <cmath>
#include <cstdint>
#include <vector>

// Implicit Position-Based Fluids (Diaz et al., SIGGRAPH Asia 2025), part 1: grid + kernels (#4210).
namespace Ipbf {

constexpr float kSpacing = 0.25f; // m, particle spacing
constexpr float kRadius = 0.5f;   // m, kernel radius = 2 * spacing
constexpr float kRho0 = 1000.f;   // kg/m^3, rest density
constexpr float kMass = kRho0 * kSpacing * kSpacing * kSpacing; // kg per particle
constexpr float kDt = 1.f / 60.f; // s, sim timestep

struct Vec3 { float x, y, z; };
inline Vec3 operator+(Vec3 a, Vec3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec3 operator-(Vec3 a, Vec3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec3 operator*(Vec3 a, float s) { return {a.x * s, a.y * s, a.z * s}; }
inline float dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

float KernelW(float r2);            // poly6 weight; r2 = squared distance in m^2
Vec3 KernelGradW(Vec3 d, float r2); // spiky gradient (why: ipbf.cpp)

// Uniform grid, cell size kRadius. Build: serial stable counting sort. ForEachNeighbour: 27-cell
// stencil, fixed order (dz, dy, dx loops outer to inner, each -1..1 ascending), ascending index
// within a cell: neighbour sums identical on any thread count.
class Grid {
public:
    // cell: the cell size and the neighbour radius (pass g: > kRadius for the skin list of Solver; kRadius = the
    // kernel's neighbours, bit-identical to before)
    void Build(const std::vector<Vec3>& pos, float cell = kRadius);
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
private:
    std::vector<Vec3> pos_;
    std::vector<int> offs_;   // [cells+1]; cell c's range in sorted_ is [offs_[c], offs_[c+1])
    std::vector<int> sorted_; // particle indices grouped by cell, ascending within a cell
    std::vector<int> cellOf_, cursor_; // Build's scratch (pass f: kept, not allocated per build)
    float cell_ = kRadius;
    int ox_ = 0, oy_ = 0, oz_ = 0; // origin cell = floor(min / kRadius) per axis
    int nx_ = 0, ny_ = 0, nz_ = 0; // dimensions in cells
};

} // namespace Ipbf
