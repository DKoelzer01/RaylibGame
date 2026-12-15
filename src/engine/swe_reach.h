#ifndef SWE_REACH_H
#define SWE_REACH_H

// (#4176) S0 scenes A-D: open water on a river reach (2D shallow water alone, swe.h).
//   A  a reach (320 x 320 columns of 1 m in the issue), its bed and starting level from a sampled height field, the
//      river's discharge in at the west edge (spread over the wet edge columns by h^(5/3), as normal flow carries it),
//      out over a Manning rating curve at the east edge; north and south walls (the valley sides stand above the level).
//   B  a 50 m reservoir with a throughflow (0, 0.5, 2, 10 m^3/s): in by a channel from the west, out over a sill east.
//   C  A with a dam raised across it: the downstream travel time of the change.
//   D  all three stepped together (the bench: ms per tick at 1, 4 and 8 threads, identical hashes).
// The field comes from the caller: the game's planet field (scenario water/swe-bench-d, seed 42) or AnalyticReach (the
// unit tests: a meandering valley with a pier). The river runs along +x; bed and level are on a local datum (the
// caller subtracts its own offset: int32 micrometres hold +-2147 m).

#include "swe.h"

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace swe {

struct ReachField {
    int nx = 0, ny = 0, cellMm = 1000;
    std::vector<int32_t> bedUm;   // nx * ny, j * nx + i
    std::vector<int32_t> levelUm; // the generated water surface; kDryLevel where the column holds no water
    double qM3s = 0;              // the river's discharge
    double slope = 0.001;         // its energy slope (the east edge's rating curve)
    static constexpr int32_t kDryLevel = INT32_MIN;
};

// (#4176 m) A field to a file and back (raw: nx, ny, cellMm, qM3s, slope, bed, level; this machine's byte order), so the
// planet's reach (scenario water/swe-bench-d, RAYLIBGAME_SWE_REACH_DUMP) can be studied in a unit test
// (SweReach.A_FieldFilePopStudy, SWE_REACH_FILE). False on any I/O error or a bad header (cellMm outside 10 .. 100000,
// a non-finite or negative q, a slope not over 0); the field is untouched then.
bool SaveReachField(const ReachField& f, const char* path);
bool LoadReachField(ReachField& f, const char* path);

// A: the reach at rest at the field's level (depth = level - bed where above the bed), the discharge in at i = 0.
// (#4176 m) spongeCols > 0: a sponge of that many columns at the west (inflow) and east (outflow) edges (Config::spongeCols,
// its rate and time constant the Config defaults unless given > 0); 0 (the default, scene D's bench) none.
std::unique_ptr<Grid> MakeSceneA(const ReachField& f, int spongeCols = 0, int spongeRateE3 = 0, int spongeTauMs = 0);
// C: raises the bed of columns i and i + 1, every row, to at least crestUm (keeps the water volume: setBedUm).
void RaiseDam(Grid& g, int i, int32_t crestUm);
// B: the 50 m reservoir (a 50 x 50 m basin 3 m deep in a 70 x 60 grid, sill and channels at 3 m) full to the sill,
// qM3s in at the west.
std::unique_ptr<Grid> MakeSceneB(double qM3s);
// A meandering valley for the tests: a 12 m wide, 2 m deep channel winding along x (amplitude ny / 8, wavelength nx / 2,
// fall 1 mm/m), banks rising 0.3 m/m, full to its banks; a 2 x 2 m pier at mid-channel where the river runs straight
// (x = nx * 3 / 8). Discharge from Manning over the channel (n = 0.03).
ReachField AnalyticReach(int nx, int ny);
// Where AnalyticReach put its pier (column of its west-south corner) and the channel's centre line y(x), m.
void AnalyticPier(int nx, int ny, int* pi, int* pj);
double AnalyticCentreM(int nx, int ny, double xM);

// The largest |surface - eta0| over the wet columns, um (eta0: the surfaces at the start, j * nx + i).
// (#4176 e) Scene D's bench, shared by SweReach.D_* and the scenario water/swe-bench-d: A on f, B (2 m^3/s) and C (A with
// a dam 0.8 m over the level at column damI) stepped together for `ticks` 25 ms ticks on `threads` threads in all: the
// calling thread and threads - 1 pool workers (1: no pool). prof[g] holds each grid's timing (StepProf).
struct BenchD {
    double msPerTick = 0;
    uint64_t hash = 0;
    int64_t massErr = 0;       // worst |massErrorUm| of the three
    int awakeA = 0, awakeC = 0;
    StepProf prof[3];
};
// mode 0: pass d (fixed parts, grids one after another); 1: chunked parts, grids one after another; 2: chunked parts,
// the three grids at once (StepGrids).
BenchD RunBenchD(const ReachField& f, int damI, int threads, int ticks, int mode = 2);
const char* BenchDModeName(int mode);
// The breakdown of one RunBenchD as text lines (per tick: substeps, fork-joins, per-pass wall / busy / barrier wait,
// parts and tiles per part, the serial share).
std::string BenchDReport(const BenchD& r, int threads, int ticks);

int64_t MaxSurfaceChangeUm(const Grid& g, const std::vector<int64_t>& eta0);

// (#4176 m) A's spin-up before its pop is measured: steps a grid in 25 ms ticks until, over a window, what left over the
// edges (Ledger::leftEdges) is within tolPermille of what the sources gave (sourced), and the sponge's net (spongeIn -
// spongeOut) is within tolPermille of it too (so the sponge is not standing in for an edge), at least minTicks and at
// most maxTicks. Integer test, so where it stops is deterministic. run() steps up to `budget` ticks (a scenario frame's
// share) and returns true once settled or out of ticks (settled says which).
struct SpinUp {
    int windowTicks = 400, minTicks = 2400, maxTicks = 72000, tolPermille = 20; // 10 s windows, 60 s .. 30 min, 2%
    int ticks = 0, windows = 0;
    bool settled = false;
    int64_t in0 = 0, out0 = 0, sp0 = 0;
    double inM3s = 0, outM3s = 0, spongeNetM3s = 0; // the last window's rates (sponge: in - out)
    bool run(Grid& g, int budget);
};
std::vector<int64_t> Surfaces(const Grid& g);

} // namespace swe

#endif
