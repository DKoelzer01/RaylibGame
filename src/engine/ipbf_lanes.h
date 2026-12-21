#pragma once
// IPBF cost pass (#4210, S0 #4176): the density walk over the sorted cell runs with its sums in 8 lanes of a fixed order
// (SolverConfig::laneSum). Slot k of a run [k0, k1) goes to lane (k - k0) % 8; the lanes are reduced as
// ((l0 + l4) + (l2 + l6)) + ((l1 + l5) + (l3 + l7)). The AVX2 walk and the scalar twin do the same IEEE operations in the
// same order per lane (no FMA: the AVX2 function's target has none and the engine builds with -ffp-contract=off), so
// their results are bit-equal: the hash does not depend on the CPU, the thread count or the path taken.
#include "ipbf.h"

#include <cstdint>

namespace Ipbf {

struct LaneSums {
    float rho;      // sum of kMass W(r2) over the neighbours (r2 <= kRadius^2), the particle's own term NOT included
    Vec3 g;         // sum of -KernelGradW(d, r2) over them (grad_xi of the kernel sum)
    int count;      // neighbours kept
};

// The particle at slot `self` with position xi against the runs (nr pairs k0, k1 from Grid::ForEachRun). sx, sy, sz: the
// sorted positions (Grid::spos) as SoA, readable 8 floats past the last slot. outK / outC (each may be null): the kept
// slots in run order, ascending within a run (the order the sequential walk keeps), and their KernelGradCoef (0 where
// the gradient is zero: r2 = 0 or r2 = kRadius^2); room for every candidate of the runs.
LaneSums DensityLanesScalar(const float* sx, const float* sy, const float* sz, Vec3 xi, int self, const int* runs, int nr,
                            uint32_t* outK, float* outC);
// The AVX2 walk; false from LanesAvx2Supported() on a CPU or build without AVX2 (then the scalar twin is the path).
bool LanesAvx2Supported();
LaneSums DensityLanesAvx2(const float* sx, const float* sy, const float* sz, Vec3 xi, int self, const int* runs, int nr,
                          uint32_t* outK, float* outC);

} // namespace Ipbf
