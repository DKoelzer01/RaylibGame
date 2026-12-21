#pragma once
// (pass g, #4210 / #4176) The terrain heightfield as IPBF's signed-distance surface, and the terrain-contact metric of the
// 3D half (User ruling 12-15: gap median <= 0.5 spacing, p95 <= 1 spacing, for the particles and the S0 cells alike).
#include "ipbf.h"

#include <functional>
#include <vector>

namespace Ipbf {

// A heightfield of samples h[j * nx + i] at (x0 + i * cell, y0 + j * cell), bilinear between them (clamped at the
// edges). The SDF is the first-order distance (z - h) / sqrt(1 + |grad h|^2) with the normal (-hx, -hy, 1) / norm: exact
// for a plane, a good fit where the terrain is planar over a kernel radius (Domain::sdf's assumption).
struct Heightfield {
    int nx = 0, ny = 0;
    float x0 = 0, y0 = 0, cell = 1;
    std::vector<float> h;
    float height(float x, float y, float* hx = nullptr, float* hy = nullptr) const;
};
std::function<float(Vec3, Vec3*)> MakeHeightfieldSdf(const Heightfield& hf);

// The contact gap: particles binned into columns of colSize in x, y; a column counts when it holds a particle inside
// [xMin, xMax) and below zMax; its gap is its lowest particle's SDF distance. Reported over the counted columns in
// metres: median, p95, max, and the share of columns with a gap over `spacing` (spacing units: divide by spacing).
struct ContactGapStats {
    int columns = 0;
    float median = 0, p95 = 0, max = 0, overOne = 0; // overOne: share of columns with a gap > `spacing`
};
ContactGapStats ContactGap(const std::vector<Vec3>& pos, const std::function<float(Vec3, Vec3*)>& sdf, float colSize,
                           float xMin, float xMax, float zMax, float spacing);
// the same statistics over given gaps (the S0 cells' metric uses it)
ContactGapStats GapStats(std::vector<float> gaps, float spacing);

} // namespace Ipbf
