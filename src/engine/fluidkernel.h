#ifndef FLUIDKERNEL_H
#define FLUIDKERNEL_H
#include "envflag.h"

// The fluid step on the CPU (#654): the same three passes as resources/compute/fluid_step.comp, over the same packed
// layout, so a machine without compute shaders (a headless dedicated server, FLUID_CPU=1) simulates water as the GPU does.
// Keep the two in step: a change to one is a change to the other.
//
// Cells: uint32 = fill (bits 0-7) | flags (8-15) | target (16-23) | ground share (24-31), slot * 4096 + x + 16 y + 256 z.
// Faces (#642): per cell P (vec4: momentum flows across +x / +y as applied, carried units) and N (two vec4: this substep's
// flows and carries, the momentum flows alone).

#include <cstdint>
#include <vector>
#include <cstdlib>
#include <atomic>
#include <algorithm>
#include <functional>

namespace FluidKernel {

struct Vec4 { float x = 0.0f, y = 0.0f, z = 0.0f, w = 0.0f; };
float HalfRound(float f); // tests (#968): a float through IEEE half (nearest even), as the CPU kernel stores face flows

// Film evaporation depth (#3681, ruling 2026-12-12): a GUESS, tunable. Metres.
inline constexpr float kFilmEvapDepth = 0.02f;

struct Params {
    int minSpread[8] = {}, visc[8] = {};
    float frictionLin[8] = {}, frictionQuad[8] = {};
    float dt = 1.0f / 120.0f;
    bool evaporate = false;
    // Film evaporation (#3681): host-set on the evap fire substeps; a resting wet cell below
    // filmEvapUnits loses its whole fill. Gated by RAYLIBGAME_FILM_EVAP in fluid.cpp; minSpread
    // thinning keeps running beside it. No wall clock, no per-cell timer.
    bool filmEvap = false;
    int filmEvapUnits = 20; // fill units at 0.25 m cells; setCell rescales
    // The cell edge (m, W4c #642): fill units per m^3 (units) and per metre of height (hu); the column depth looks this many
    // cells down (columnCells, ~8 m). Set with setCell.
    float cellSize = 1.0f, units = 255.0f, hu = 255.0f;
    int columnCells = 8;
    // A sleeping neighbour brick is woken by a column pair only for a head difference of this many units (1.6 cm, the
    // settle tolerance, #855) or a spill into it: resting water beside it asked every substep, and no pond ever slept.
    int wakeUnits = 4;
    // The levelling share keeps its fraction (#1041): localDiff / visc in float. Integer division dropped up to 0.8 unit a
    // substep at every face, with no carry, and a low weir passed too little water (the pool stood ~2.5x the physical head).
    // RAYLIBGAME_FLUID_SHARE_INT=1: the old integer share, for A/B. The shader gets the same as the uniform shareFloat.
    bool shareFloat = !EnvFlag("RAYLIBGAME_FLUID_SHARE_INT");
    // Lateral flow per pair of water columns (#680), the default since #2291 (user 2026-11-28: the per-face flow moved deep
    // water through one layer, a river heaped behind a dam). FLUID_COLUMNS=0: the face flow, the escape for a playtest cycle.
    bool columns = EnvFlagOr("FLUID_COLUMNS", true);
    bool advect = !EnvFlag("FLUID_NOADVECT"); // #680: column flows carry their momentum downstream
    // The pressure pass (#1168): full cells carry the head of the free surface they connect to, so water climbs the far leg
    // of a U-bend. CPU and GPU (fluid_step.comp) run the same pass; on by default since #1898, RAYLIBGAME_FLUID_PRESSURE=0
    // turns it off (the fluid/u-bend-off baselines).
    bool pressure = EnvFlagOr("RAYLIBGAME_FLUID_PRESSURE", true);
    // The sub-unit carry (#2762, on by default since 2026-12-10, user ruling; FLUID_CARRY=0 turns it off, EnvFlag style): a column pair keeps the
    // fraction of a unit it planned but did not move (Grid::carry) instead of dropping it every substep, so a thin sheet's slow flow still arrives.
    // CPU and GPU (fluid_step.comp, uniform carryOn) run the same integer rule. Only with columns.
    bool carry = EnvFlagOr("FLUID_CARRY", true);
    // Damping of the column pairs' momentum (#3437, on by default, user 2026-12-09; FLUID_DAMP=0 turns it off): a pair that is not
    // driven (head difference under 2 units) or whose flow runs against its head difference (a slosh overshooting) gets this extra
    // linear friction (1/s) on top of frictionLin, so a disturbed pool calms in seconds instead of ringing and sleeping tilted.
    // A pair flowing with its head difference (a stream) is untouched. Strength 12 /s is a GUESS (tuned on fluid/displaced, stream-draw and leak, NO_GL: 2 /s never let the pen sleep with the carry on; 5 not asleep by 12 s; 7-12 asleep by 10 s; 20 broke stream-draw (min drawn current 0.24 m/s against 0.5)).
    // CPU and GPU (fluid_step.comp, uniform dampLin) run the same rule.
    float dampLin = EnvFlagOr("FLUID_DAMP", true) ? 12.0f : 0.0f;
    void setCell(float cs, int column) {
        cellSize = cs; units = 255.0f / (cs * cs * cs); hu = 255.0f / cs; columnCells = column;
        wakeUnits = std::max(4, (int)(0.016f * hu + 0.5f));
        filmEvapUnits = (int)(kFilmEvapDepth * hu + 0.5f);
    }
};

struct Grid {
    std::vector<uint32_t> a, b;   // A (the state between substeps), B (after the vertical pass)
    std::vector<Vec4> faceP;      // a vec4 a cell
    std::vector<Vec4> faceN;      // two vec4 a cell
    std::vector<int> nbr;         // slot * 6 + face (-x +x -y +y -z +z), -1 none
    std::vector<uint8_t> processed; // per slot
    std::vector<uint32_t> flags;  // per slot: bit 0 changed, bits 1-6 face requests
    std::vector<int> delta;       // per cell: column-pair flow units this substep (#680; zeroed in the vertical pass)
    // The column pairs' limiter (#680): pass 1 plans each pair's units and adds them to its giver's and taker's demand;
    // the move pass scales every pair by min(1, avail / out, room / in), so no cell gives or takes more than it has.
    // The layout is the GPU's (fluid_step.comp), integer atomics only, so CPU and GPU agree whatever the order:
    //   dem: per cell, demand out << 16 | in (sums stay under 2040: no carry); cap: avail << 16 | room (one value a cell,
    //   OR-ed); both reset in the vertical pass.
    //   pairCode: per run bottom cell and pair (x, y, z, w), 16 bits (the GPU packs a cell's four into two words): aGives |
    //   (giver row + 64) << 1 (8 bits: -64..191) | (taker row - giver row + 110) << 9 (7 bits: -110..17: mostly a drop, but
    //   a pair's momentum can carry water some rows uphill, a run-up), rows counted from the run's bottom row; the move pass
    //   walks back to the cells (giver in A's column when A gives, the neighbour's otherwise; the taker in the other). A
    //   pair out of that range plans no move.
    std::vector<uint32_t> dem, cap;
    std::vector<uint16_t> pairCode;
    // #2762, with Params::carry: per run bottom cell and pair (index 4 * gi + k, k as pairCode), the planned volume a pair has not moved yet,
    // in 1/16384 fill unit, |value| < 16384, signed like the flow. Only the cell that owns the pair reads or writes it. The host keeps it
    // per brick as the face flows (Brick::carry); the GPU's twin is ColCell carry01 / carry23 (fluid_step.comp).
    std::vector<int16_t> carry;
    std::vector<uint32_t> sinkOut; // per slot: fill units its sinks took in (river flow, #656; the caller zeroes it)
    // Per slot: the root of its body's gravity over Terra's (#1942; 1 on Terra): G k k drives the momentum, k scales the
    // levelling share. The GPU reads it from inS.
    std::vector<float> gRoot;
    // The pressure pass (#1168), per cell: the head H of the free surface a water cell is connected to, in fill units (255 a
    // row) above the cell's own bottom. pr: the last substep's (read by the vertical pass), prN: this substep's (written by it);
    // the apply pass copies prN to pr per cell. The host carries pr per brick between ticks, as faceP.
    std::vector<int32_t> pr, prN;
    // The dry-cell skip (#747, as the GPU's #675 fluid_groups.comp): per slot, 3 rotating substeps x 64 group bits (the
    // 64-cell groups that held water: group = z * 4 + y / 4), and the groups the next substep runs. groupsFull: the next
    // substep runs every cell (BeginTick seeds the masks instead; FLUID_CPU_FULLFIRST=1 keeps the full first substep).
    std::vector<uint32_t> gmask;  // slot * 6 + substep * 2 + word
    std::vector<uint64_t> gon;    // per slot
    // CPU flux readout (#3650): watchOf per slot is its flux block (-1: not watched); flux per watched block
    // 4096*4 ints: net fill units across the cell's faces this substep, signed along +axis (0 x, 1 y, 2 z up).
    std::vector<int> watchOf;
    std::vector<int> flux;
    int gcur = 0;
    bool groupsFull = true;
    void resize(int slots);       // keeps nothing
};

// One substep over the listed slots: vertical (A -> B), face flows (B -> N), apply (B, N -> A, P). Slots run in parallel
// on the job system (each pass writes only its own slot's cells, faces and flags).
void Substep(Grid& g, const Params& p, const std::vector<int>& list);
// A tick's start (#747), after the host packed `slots` slots into A and B: clears the per-cell scratch the slots carry from
// other bricks (face records of the processed slots, every slot's column deltas) and seeds the dry-cell skip's masks
// from the cells, so the first substep skips dry groups like the rest. Runs the slots on the job system.
void BeginTick(Grid& g, const std::vector<int>& list, int slots);
// (#747 step 2) Fused tick: n substeps with one fan-out per group of at most 4. beforeSubstep runs on the caller thread per substep.
void TickFused(Grid& g, const std::vector<int>& list, int slots, int n, bool fullFirst, const Params& p0, const std::function<void(int, Params&)>& beforeSubstep);
// Per-pass wall time for the CPU bench (#747). Off (the default): one bool read per pass in play.
void SetPassTiming(bool on);
// Copy the accumulated ms per pass into out[0..3], indexed by pass id (0 fall, 1 plan, 2 apply, 3 move).
void PassTimingMs(double out[4]);
// The summed per-slot busy ms per pass (#747 census), accumulated only while SetPassTiming is on. Reads only.
void PassBusyMs(double out[4]);
// Cell-visit hook (#747 census): called before every ps.cell(slot, local) of the next substeps, off (nullptr, the default):
// the off path keeps its one pointer read per slot. Census-only: the hook counts, it never changes what a cell does.
void SetVisitRoleHook(void (*hook)(int slot, int local, int pass));
// The drawn current of slot `slot` after a substep (#3418): per column (x + 16 y) its flow along +x, +y in cm/s (out: 512
// int16, x then y), from the run-bottom records of the column pairs - the CPU twin of fluid_flowpack.comp. Reads only.
void ColumnCurrent(const Grid& g, const Params& p, int slot, int16_t* out);

// The water surface's column record (#3450, phase 1 of #3449): what a later phase needs to draw one brick column (16 cells,
// bottom to top) as a height surface. The C++ twin of columnRecord() in resources/compute/fluid_flowpack.comp: integers
// only, and the two must return EQUAL words for the same cells (scenario fluid/column-records). Heights are in fill units
// above the brick's floor (255 a cell row, so 0..4080); "up" is the brick's +z, the site frame's up, as the flow pack has it.
//   bits 0-11   surface: the top of the highest run (its top cell's row * 255 + ground share + fill, at most the row's top)
//   bits 12-23  bed: the bottom of that run (its bottom cell's row * 255 + ground share)
//   bits 24-26  the fluid kind of the run's top cell
//   bits 27-28  class (kCol*)
//   bit 29      the run goes on into the brick below (bed is the brick's floor; the bed proper is in that brick's column)
//   bit 30      the run goes on into the brick above (the surface is in that brick's column; this one has class none)
// A run is an unbroken stack of wet cells (fill > 0, not solid). Classes:
//   none      no wet cell (the word is 0); or the surface is in the brick above; or a film on the ground thinner than
//             `filmMin` fill units (WaterField::FilmMinFill(): the mesher draws none either)
//   simple    exactly one run of one kind, open above (the cell over its top is neither solid nor wet, or there is no brick
//             there), resting on a solid cell, on its own ground share, on the brick below's water, or on no brick at all
//             (the kernels treat a missing brick as a wall)
//   generated every wet cell is water held at the generated level (kStatic, kind 0) and no open cell is dug: the mesher's
//             generatedColumn rule (waterfield.cpp), drawn as the sea, a lake or a river, never by the height surface
//   complex   anything else wet: two runs, two kinds (also across the brick's top or bottom), a roof on the run, a run
//             hanging over an open dry cell (falling water)
constexpr uint32_t kNoCell = 0xFFFFFFFFu; // "no brick there" for `above` / `below` (a cell's ground share never passes 240)
enum : uint32_t { kColNone = 0u, kColSimple = 1u, kColComplex = 2u, kColGenerated = 3u };
inline int ColSurface(uint32_t r) { return (int)(r & 0xFFFu); }
inline int ColBed(uint32_t r) { return (int)((r >> 12) & 0xFFFu); }
inline int ColKind(uint32_t r) { return (int)((r >> 24) & 7u); }
inline uint32_t ColClass(uint32_t r) { return (r >> 27) & 3u; }
inline bool ColJoinsBelow(uint32_t r) { return (r >> 29) & 1u; }
inline bool ColJoinsAbove(uint32_t r) { return (r >> 30) & 1u; }
// col: the column's 16 cell words, bottom to top; above / below: the cell over its top / under its bottom in the
// neighbouring bricks, kNoCell where no brick is.
uint32_t ColumnRecord(const uint32_t col[16], uint32_t above, uint32_t below, int filmMin);

} // namespace FluidKernel

#endif
