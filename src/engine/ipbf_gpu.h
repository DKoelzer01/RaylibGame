#pragma once
// (#5064, #4210 Option 3) GPU IPBF particle water, prototype: client-only, non-authoritative, no mass. The GPU twin of
// Ipbf::Solver's default step (resources/compute/ipbf_gpu.comp) in a fixed window over a heightfield. Off unless
// RAYLIBGAME_GPU_WATER=1: then Init makes no GL call. Nothing in the game draws it yet.
#include "ipbf.h"
#include "ipbf_terrain.h"

#include <functional>
#include <memory>
#include <vector>

namespace Ipbf {

constexpr int kGpuMaxParticles = 32768;
constexpr float kGpuMaxWindowXY = 48.f, kGpuMaxWindowZ = 24.f; // m: the grid cap (96 x 96 x 48 cells of 0.5 m)

bool GpuWater_Enabled(); // RAYLIBGAME_GPU_WATER, default off

// The window in whole metres, at least 2 m and at most the cap (NaN: 2 m).
struct GpuWindow { int nx = 2, ny = 2, nz = 2; };
GpuWindow CapGpuWindow(float x, float y, float z);

struct GpuStats { float vMax = 0, meanZ = 0; uint32_t over5cm = 0, nanResets = 0; };
// within the kernel radius (max, sum), and scanned in the 3 x 3 x 3 stencil (max, sum). The port has no neighbour cap.
struct GpuNeighbours { uint32_t max = 0, sum = 0, scannedMax = 0, scannedSum = 0; };
// the parts of a step that Step marks the end of (kGpuStart: its beginning)
enum GpuPhase { kGpuStart = -1, kGpuGrid, kGpuDensity, kGpuSolve, kGpuVelocity, kGpuXsph, kGpuStatsPass, kGpuPhases };

class GpuSolver {
public:
    GpuSolver();
    ~GpuSolver();
    // hf in window-local metres (x0 = y0 = 0), covering the window; particles past kGpuMaxParticles are dropped.
    // false: the switch is off, no compute, the shader failed or bad input.
    bool Init(GpuWindow win, const Heightfield& hf, const std::vector<Vec3>& pos);
    void Step(bool stats = false);      // one step of kDt; stats: queue a readback of this step's GpuStats
    bool PollStats(GpuStats& out, bool wait = false); // the oldest queued readback that is ready (never stalls unless wait)
    std::vector<Vec3> Download() const; // stalls: tests and the bench only
    int count() const;
    std::function<void(GpuPhase)> mark; // bench only: called between dispatches (a timestamp query)
    GpuNeighbours Neighbours();         // stalls, bench only: counted over the last Step's grid

private:
    struct Impl;
    std::unique_ptr<Impl> p_;
};

// `--ipbf-gpu-bench SECONDS`: a 32k blob dropped on the flattest 20 x 20 m patch near the start. ground(x, y): the
// terrain height (m) at x, y metres from the start. Prints GPU ms per 25 ms tick (mean, p99, worst) and the resting
// speeds; cpuReference also runs the CPU solver on the same scene (slow). 0 = it ran (the PASS/FAIL line has the gates), 1 = it could not run.
int GpuWater_Bench(const std::function<float(float, float)>& ground, float seconds, bool cpuReference = false);

} // namespace Ipbf
