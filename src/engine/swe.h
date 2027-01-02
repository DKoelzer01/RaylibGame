#ifndef SWE_H
#define SWE_H

// (#4176) S0 prototype: a headless 2D shallow-water (Saint-Venant) kernel in fixed point.
//
// It is standalone: nothing in the game calls it yet. The design and its reasons are in
// Z:\claude-media\notes\water\2026-12-13-water-model-design-study.md (sections 3.2, 4 and 7.2).
//
// Model
// - Staggered C-grid. Depth h at column centres, discharge per metre of width q on faces (qx on the west face of a
//   column, qy on its south face). Bed b per column. Surface eta = b + h.
// - Momentum per face: q += dt * ( pressure - advection ) with Manning friction applied semi-implicitly
//   (q / (1 + g dt n^2 |q| / h^(7/3)), Bates et al. 2010), so friction never reverses a flow and stays stable on thin water.
// - Pressure by hydrostatic reconstruction (Audusse et al. 2004): the face bed is max(bW, bE), each side's depth over it
//   is h* = max(0, eta - bmax), and the force is -g (hE*^2 - hW*^2) / (2 dx). With eta equal on both sides the two h* are
//   the same integer, so a lake at rest gets exactly zero force over any bed (well-balanced), and a dry bank above the
//   lake has h* = 0 on both sides (no force, no flux). On a flat bed the term is the conservative g h^2 / 2 difference,
//   which gives the right bore speed (dam break against Stoker).
// - Advection: conservative first-order upwind fluxes of momentum, along the face direction and across it (the cross
//   term d(qx v)/dy that lets a current carry round a bend and shed eddies behind a pier). Momentum is only carried
//   toward a face that can take it (wet, not a wall): sending it toward a dry face destroyed it and held a dry-bed
//   front to 60% of Ritter's speed (the first test run).
// - Continuity: each face moves one integer depth T (micrometres of the column it leaves), subtracted from one column
//   and added to the other in the same pass: mass is exact. A per-column positivity limiter scales a column's outgoing
//   faces so it never gives more than it holds (depth never goes negative, no clamping that would create water).
//   What rounding T to whole um leaves over stays with the face (at most half a um, in 2^-15 um) and joins its next
//   transfer (#5365). Dropped every substep, any flow under 1/2 um a substep never moved: water stood still 1.8 mm over a
//   sill at 25 ms substeps and 4.8 mm at 3.125 ms. It is a memory of flow, not water: no ledger counts it. A face
//   that carries nothing, a limited face and an edited one (bed, velocity) forget it, so sleeping tiles hold none.
//   Sim state outside stateHash, as the films' marks: a difference in it shows in the depths. absorb and crop copy it.
// - Wet/dry: a face whose deeper reconstructed side is not above wetEpsUm carries nothing.
//
// Fixed point (no float anywhere in the state or the step: results do not depend on compiler, -O level or FTZ)
// - h, b: int32 micrometres (um). Surface eta is computed in int64.
// - q: int64 in 1e-9 m^2/s ("E9"). Velocity internally in 1e-9 m/s. Products in __int128 (GCC/Clang; MSVC is not a
//   supported compiler of this project).
// - dt: int microseconds. Cell size dx: int millimetres. Manning n: int, n * 1e4 (0.03 -> 300).
// - Per-substep coefficients are multipliers with a 64-bit binary scale (no division in the face pass except the
//   friction denominator and the velocity q / h), rounded half away from zero, so the kernel is mirror symmetric.
// - Cube roots (h^(1/3) for Manning) come from an integer table built at start-up with integer Newton steps.
//
// Roofs (#6073)
// - A column may have a lid (setLidUm). The transfers of a substep into it are scaled down together to the room left under the lid,
//   as a giver's are to what it holds; the rest stays in the neighbours. Its own outflow of that substep is not counted as room, so
//   a full tunnel passes water on a substep later. No pressure under the lid. A source or the sponge adds no more than fits.
// - Only these are limited: setDepthUm and exchangeSeamUm put in what they are told (their callers count it). A column over its lid
//   takes nothing in and drains by its faces.
// - A grid that was never given a lid runs the same arithmetic as before, bit for bit.
//
// Cut columns (#6092): placed parts that leave water a way through a column
// - setCut gives a column a mask of the part of its square metre that is open below topUm (the parts' top); over topUm the
//   column is whole. h stays the volume (um over the whole square), so mass, sources and the hash keep their unit; the level
//   is bed + h / share up to topUm, then 1:1 (surfaceUm, and volumeAtUm the other way).
// - A face passes water over the width where the two open parts touch, or over the narrowest place in either column on the way to
//   the face if that is less, times 0.7 + 0.3 * width for the contraction of the jet. By height: that width up to the lower of the two
//   tops, the higher column's own up to the higher, the full metre above. Where the lowest band is shut the face's bed is the
//   top of it, so a closed wall is a weir at its top, and passes at most a free weir's flow. One velocity a face; q is per metre of the whole face, as anywhere.
// - The share is at least half the column's widest side and a quarter, or the CFL limit would not hold; the wave speed in
//   a cut column counts sqrt(2) times.
// - One um of water moves the level of a cut column by up to 4 um, so levels that close count as equal at its faces (a
//   lake at rest sleeps).
// - A tile no cut column has a face in runs the arithmetic above, bit for bit. The grid's edge faces know no cuts.
//
// Determinism and threads
// - A substep is five passes (face velocity, face momentum, column outflow sum, face transfer, column update). Each
//   pass reads only what earlier passes wrote and writes disjoint data, so the parts can run on any thread in any
//   order: the state and its hash are the same for 1 or N threads (unit test). The engine's ParallelParts runs them: one
//   job per thread, pulling chunks of the tile list (pass e; see forParts).
//
// Sleep (per tile of tileSize x tileSize columns)
// - A tile is *active* after a substep in which any of its columns changed depth, any face it owns carries a discharge,
//   or it has a source. The next substep processes the active tiles and their 8 neighbours; every other tile is skipped.
//   This is exact, not a heuristic: a tile is skipped only when nothing within its stencil changed since it last
//   produced zero flux, so a full computation would give zero again. The state is bit-identical with sleep on or off
//   and for any tile size (unit test). A lake at rest sleeps after its first substep.
// - A steady throughflow never sleeps (its faces carry discharge). Holding steady fluxes is a later stage (study 3.4.5).
//
// Films dry up (#4903; user ruling 12-12, "Sim rules from the miplands review")
// - A column holding under kFilmDryUm loses kFilmDryUmPerS, in one step per kFilmDryWindowUs of simulated time, unless in
//   that window it was fed or part of a flow: a face of it carried kFilmFedUmPerS or more, an edit,
//   a source or sink, the seam or the sponge touched it, or a 3D box stands beside it (holdFilm). It also keeps its water
//   while a 4-neighbour that is not a film stands against it (its surface over this column's bed), so the columns beside a
//   lake or a puddle of kFilmDryUm or more never dry; and while a wet 4-neighbour was fed, so the rim of a trickle stays.
// - Why not every flow counts: a sheet whose source has stopped creeps on for an hour, 1 um now and then through a face
//   (#5365; before faces kept a remainder it stood still, 2 to 5 mm deep), and would never dry. The limit is a rate, not
//   a transfer, so it is the same at any substep.
// - The rule reads only sim state (depths, beds, the marks of the window) per column, not tiles, sleep or threads, so
//   those change nothing (unit test). Each window's end reads the columns of every tile with water, asleep or not. A loss
//   where the column or a neighbour is deep enough to flow (over wetEpsUm) wakes the tile, since it may start a flow; a
//   thinner film dries with its tile asleep. All of it is counted in Ledger::evaporated.
// - Limits: a column of a fed sheet dries if, for a whole window, less than kFilmFedUmPerS moves in it and in its
//   neighbours (or by the puddle rule, if nothing supplies it). 1 L/min loses nothing in an hour, on flat ground, 1 and 5 mm/m (SweFilm.TrickleArrives). A shore so flat
//   that more than one column of it is under kFilmDryUm dries beyond the first, and the lake feeds it again: such a lake
//   slowly loses water (#5347).
// - Puddles (#6220): a film under kPuddleUm that no water is feeding loses kPuddleLossUm a window, moving or not (1 mm in
//   5 minutes); where the rule above takes more, that one alone. "Fed" is not "moving": it is what can be reached from
//   water that has a supply, walking from wet column to wet 4-neighbour, only over a face the water stands above (the bed
//   step, or a placed wall's sill), and each step may rise kPuddleRiseUm (0.1 mm) in surface level, and the rises add up
//   with no total limit: a film over a 5 mm hollow on a very shallow up-slope (0.1 mm/m) counts as fed at any length.
//   The supplies are the columns a source, an edit, the seam, the sponge or a 3D box touched in the
//   window, and water of kFilmDryUm or more. So a trickle's sheet, a river's rim and a lake's or sea's shore are fed;
//   a spreading puddle is not, once nothing in it is kFilmDryUm deep, and nor is water above a lake draining into it.
//   The walk runs at a window's end only, serially, over films; what it reaches depends on depths, beds and marks alone.
// - The marks and the window's clock are sim state outside stateHash: a difference in them shows in the depths, so in
//   the hash, by the end of the window. (Hashed, a lake at rest would change its hash when its marks clear.)
//
// Time step
// - step(dtUs) splits dt into n equal (to the microsecond) substeps, n = max(ceil(dt / maxSubstepUs),
//   ceil(dt / cflDt)), with cflDt = cfl * dx / max(|u| + sqrt(g h)) over every column (sleeping ones included, from a
//   per-tile cache, so the substep count does not depend on which tiles sleep). Lockstep callers who want a fixed
//   count set maxSubstepUs to dt / count and keep cfl from ever needing more.
// - The S0 target: 1 m columns (scene A: 320 x 320), 25 ms ticks. Wave speed sqrt(g h) is 7 m/s at 5 m depth; with a
//   3 m/s flow CFL 0.45 allows 45 ms at 1 m, so one substep per tick; at 0.25 m columns it is three.
//
// Not in S0 (later stages): weir law at free overfalls (the reconstruction above already lets water fall off a step,
// pushed by g h^2 / 2), flux holding for steady throughflow. The 3D cell model and the seam to
// it are in swe3d.h.

#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <memory>
#include <vector>

class JobSystem;

namespace swe {

struct StateOut;   // swe_state.h
struct StateLater; // swe_state.h
struct StateIn;

// What an edge of the grid does with water reaching it.
enum class Edge : uint8_t {
    Wall,           // closed: no flux
    FreeOutflow,    // outward discharge copied from the face next to it (zero gradient), never inward
    ManningOutflow, // a rating curve: q = (1/n) h^(5/3) sqrt(S) outward, with S = edgeSlopeE6 (normal depth leaves),
                    // times the cosine of the flow's angle to square (only the part square to the face leaves)
};
enum Side : int { West = 0, East = 1, South = 2, North = 3 };

// Thin films dry up (see the header comment). GUESS, all three, for playtest tuning:
// kFilmDryUm covers where spread sheets stood still at 1 m columns before #5365 (measured on flat ground, um: 1 L/min for
// 1 h 2413, 1 L/s for 600 s 3048, 10 L/s for 300 s 3684, 100 L/s for 60 s 3968, 1 m^3/s for 20 s 4512); now they thin on, but
// slowly. 5 mm is its cap (Planner, 12-21).
constexpr int32_t kFilmDryUm = 5000;           // GUESS: a column under this depth (5 mm) is a film
constexpr int32_t kFilmDryUmPerS = 10;         // GUESS: what a film loses, um per second (1 mm in 100 s, 5 mm in 500 s)
// (#5365) 1 um/s (Planner, 12-22), window measured at substeps of 25 and 6.25 ms on flat ground, 1 and 5 mm/m (SweFilm.FedSheet-
// StaysStoppedSheetDries, SweFilm.TrickleArrives). Too low and a stopped sheet does not dry: 1 L/s for 600 s on flat ground is
// dry in 1030 s at 1, in 1150 s at 0.7, and not in 1200 s (the test's limit) at 0.5. Too high and a
// fed one dries: 1 L/min for an hour on flat ground loses nothing at 1, 66-68% of its water at 2 (on the slopes nothing at either).
constexpr int32_t kFilmFedUmPerS = 1;          // GUESS: a flow through a face that feeds a film, um of the column per second
constexpr int64_t kFilmDryWindowUs = 10000000; // GUESS: the time a film must be left alone first, and the step of the loss
constexpr int32_t kPuddleUm = 2000;            // (#6220, user 12-25) a film under this depth (2 mm) with no supply dries, moving or not
constexpr int32_t kPuddleLossUm = (int32_t)(1000 * kFilmDryWindowUs / 300000000); // ... by this a window: 1 mm in 5 minutes
constexpr int32_t kPuddleRiseUm = 100;         // GUESS: how far a surface may rise from a column to the next one it feeds

// (#5434) The bed of a column blocked out under a 3D box: a wall for the 2D faces around it, so it must stand over any water
// beside it. 2 km (beds are int32 um: 2147 m at most), which is also the highest real bed the tier switch hands the grid.
constexpr int32_t kBlockedBedUm = 2000000000;
constexpr int32_t kNoLidUm = INT32_MAX;        // (#6073) Grid::setLidUm: open to the sky

// (#6092) The open part of a column that placed parts cross, 16 x 16 samples at (x + 1/2, y + 1/2) / 16: one connected piece
// (the caller's duty: water anywhere in the column is at one level).
constexpr int kCutN = 16;
struct Cut {
    int32_t topUm = INT32_MIN;               // the parts' top, same datum as the bed; at or under the bed: no cut
    std::array<uint16_t, kCutN> mask{};      // row y, bit x: open
    std::array<uint16_t, 4> edge{};          // by Side: bit y (West, East) or x: open to the next column there
    bool operator==(const Cut& o) const { return topUm == o.topUm && mask == o.mask && edge == o.edge; }
};

// (#6008) A natural river's bed, per column (j * nx + i): Manning's n * 1e4 for the water up to the river's own level. What stands
// over that runs over it at the grid's own n (Config::manningE4; overE4 where it falls steeply), so a flood or a dam's wave is not slowed: the flow is
// h0^(5/3) / river n + (h^(5/3) - h0^(5/3)) / own n, h0 the river's own depth.
struct RiverBed {
    std::vector<uint16_t> nE4;
    std::vector<int32_t> levelUm; // same datum as the beds
    // Manning's n * 1e4 for what stands over it, never more than nE4 counts; empty: the grid's own everywhere
    std::vector<uint16_t> overE4;
    int64_t over(size_t q, int64_t ownE4) const { return overE4.empty() ? ownE4 : std::max<int64_t>(ownE4, std::min(overE4[q], nE4[q])); }
    // the one n that gives that flow at hUm deep, the river's own depth fullUm
    static int64_t MixE4(int64_t riverE4, int64_t ownE4, int64_t fullUm, int64_t hUm);
};

struct Config {
    int nx = 0, ny = 0;          // columns along x and y
    int cellMm = 1000;           // column size dx, millimetres (1 m: the S0 target)
    int tileSize = 16;           // sleep tile edge in columns
    int manningE4 = 300;         // Manning n * 1e4 (0.03 s/m^(1/3): a clean earth channel); 0 = no friction
    // (#6008) the rivers' beds, or null: manningE4 everywhere. A face takes the rougher of its two columns'; an outflow
    // edge's rating keeps manningE4. A fact of the ground, as the beds are: not in stateHash, not carried
    std::shared_ptr<const RiverBed> river;
    int wetEpsUm = 1000;         // a face with less than this depth over its bed carries nothing (1 mm)
    int cflPermille = 450;       // CFL number * 1000
    int maxSubstepUs = 25000;    // longest substep, microseconds
    int maxSpeedMmS = 20000;     // velocity cap on a face (20 m/s; a guard for films only a few um above wetEps)
    bool sleep = true;           // per-tile sleep (exact; off only for tests)
    bool dryFilms = true;        // films dry up (kFilmDryUm; off only for tests)
    bool dryPuddles = true;      // (#6220) with dryFilms: unsupplied films under kPuddleUm dry too (off only for tests)
    int filmFedNmPerS = kFilmFedUmPerS * 1000; // the flow that feeds a film, nm per second (other values only for tests)
    bool fixedParts = false;     // (pass e) pass d's split: threads * 4 + 4 fixed parts, every pass threaded (bench A/B only)
    Edge edge[4] = { Edge::Wall, Edge::Wall, Edge::Wall, Edge::Wall }; // by Side
    int edgeSlopeE6[4] = { 0, 0, 0, 0 }; // ManningOutflow energy slope * 1e6 per side (1e-3 -> 1000)
    // (#5942) true: water a 3D box gives a column keeps its speed past the box (addSeamMomentum). Off: it loses part of its
    // velocity head there, as it always did (the solver's pinned hashes)
    bool seamKeepsHead = false;
    // (#4176 m) Sponge (relaxation zone) at open edges: off (0) by default; see Grid::applySponge. The spongeCols[side]
    // columns next to that side relax their depth and face velocities toward their own running means (time constant
    // spongeTauMs) at spongeRateE3 / 1000 per second at the edge column, falling off as ((n - d) / n)^2 with the distance
    // d (0 at the edge). It absorbs the waves the open edges send and reflect; the mean flow passes. Every micrometre it
    // adds or takes is in Ledger::spongeIn / spongeOut.
    int spongeCols[4] = { 0, 0, 0, 0 };
    int spongeRateE3 = 1000;     // 1 / s * 1000 at the edge column
    int spongeTauMs = 20000;     // the running means' time constant
};

// Integer volume book-keeping, in "column micrometres": 1 unit = 1 um of depth over one column (dx^2 * 1e-6 m^3).
// Invariant, exact at every substep: totalUm() == edits + sourced - sunk - leftEdges + seam + spongeIn - spongeOut - evaporated.
struct Ledger {
    int64_t edits = 0;      // net depth set by setDepth / fillToLevel / clear
    int64_t sourced = 0;    // added by positive sources
    int64_t sunk = 0;       // taken by negative sources (never more than a column holds)
    int64_t leftEdges = 0;  // carried out through Free/Manning outflow edges
    int64_t seam = 0;       // net in from 3D cells through the seam (swe3d.h Coupled; equal and opposite there)
    int64_t spongeIn = 0;   // (#4176 m) added by the sponge (Config::spongeCols): an explicit inflow term
    int64_t spongeOut = 0;  // taken by the sponge: an explicit outflow term
    int64_t evaporated = 0; // (#4903) dried up from films (kFilmDryUm)
};

// (#4176 e) Optional timing of a grid's stepping, for the thread-scaling study (Grid::setProf; nullptr = off, one branch
// a pass). Per pass k (0 velocity, 1 momentum, 2 outflow, 3 transfer, 4 columns), summed over substeps, nanoseconds:
// wall from the pass's start to its return; busy = the parts' own run times summed over threads; maxPart the longest
// part; startLag the time until the first part started (the helper jobs' submits); join from the last part's end to
// the return (the barrier's wake-up). Waiting at the barrier = wall * threads - busy.
struct StepProf {
    int64_t steps = 0, substeps = 0, forkJoins = 0, partsRun = 0, tilesProc = 0, threadsUsed = 0;
    int64_t wallNs[5] = {}, busyNs[5] = {}, maxPartNs[5] = {}, startLagNs[5] = {}, joinNs[5] = {};
    int64_t buildNs = 0;     // buildProcessedList
    int64_t ledgerNs = 0;    // the tileLeft ledger loop + applySources
    int64_t cflNs = 0;       // step(): the CFL speed scans
    int64_t stepNs = 0;      // whole step() calls
    void add(const StepProf& o);
};

class Grid {
public:
    explicit Grid(const Config& cfg);

    // Threads: parts run on this pool (and the calling thread). nullptr = all on the calling thread. Same results.
    void setJobs(JobSystem* js) { jobs = js; }
    void setFixedParts(bool on) { cfg.fixedParts = on; } // (pass e) bench A/B: see Config::fixedParts
    void setProf(StepProf* p) { prof = p; } // (#4176 e) timing (see StepProf); the state is the same with or without

    // ---- Set-up and edits (each wakes the tiles it touches) ----
    void setBedUm(int i, int j, int32_t bedUm);       // keeps the column's depth (volume), so its surface moves
    void setLidUm(int i, int j, int32_t lidUm);       // (#6073) the underside of the rock over the column (same datum as the bed), or kNoLidUm
    void setCut(int i, int j, const Cut& cut);        // (#6092) keeps the volume, so the level moves; Cut{} makes the column whole
    void setDepthUm(int i, int j, int32_t depthUm);   // counted in Ledger::edits
    void fillToLevelUm(int64_t surfaceUm);            // every column: depth = volumeAtUm(level). A lake at rest.
    void clearFlow();                                 // all face discharges to zero
    // A source (rate > 0) or sink (rate < 0) in one column, in mm^3 per second (1 m^3/s = 1e9). 0 removes it.
    // Fractions of a micrometre carry over between substeps, so the long-run volume matches the rate exactly.
    void setSourceMm3s(int i, int j, int64_t rateMm3s);
    // (#4176 c) The seam to 3D cells: add (or with a negative delta take) depth in one column, counted in Ledger::seam.
    // The coupler (swe3d.h) never takes more than the column holds; it applies the same integer to the 3D side.
    void exchangeSeamUm(int i, int j, int64_t deltaUm);
    void seamToEdits(int64_t um) { led.edits += um; led.seam -= um; } // (#6427) no water moves
    // (#4176 c) Momentum that 3D water brought into column (i, j) through the seam, depth um * 1e-9 m/s along x and y
    // (T * v of what arrived), shared between the momentum control volumes of the column's open faces along each axis
    // (each face's volume holds half of each column beside it): two open faces each speed up by mom / (2 h), one open
    // face takes it all, mom / h. Faces toward a wall, a bank above the surface or a closed edge take none; nothing
    // for a column under wetEps. outUm (#4176 S0): the depth that arrived with it (the gross outflow, um). The column
    // already holds that water at its faces' own velocity u (exchangeSeamUm keeps u), so a face takes mom - outUm * u:
    // the arrivals mix in, as an upwind face's momentum does (the column never runs faster than what came in).
    void addSeamMomentum(int i, int j, int64_t momX, int64_t momY, int64_t outUm = 0);
    // (#4176 l) The tier switch (swe_tier.h): set the velocity of one face, 1e-9 m/s (axis 0: the x face i, the west
    // face of column i; axis 1: the y face j, the south face of row j). Wakes the face's tile. Not counted anywhere.
    void setFaceVelE9(int axis, int i, int j, int64_t vE9);
    // (#6651) one face's discharge from the current velocity and depths, pass 0's formula; Hybrid::rebuild calls it
    // after writing face velocities so velXMmS reads the new speed at once, before the next substep.
    void refreshFaceDischarge(int axis, int i, int j);
    int64_t faceDischarge(int axis, int i, int j, bool cutHere) const; // pass 0's q for one face, without writing it; cutHere: the face's tile has a cut
    // (#4903) column (i, j)'s film does not dry in the running window (swe3d.h Coupled: the columns beside a 3D box, whose
    // water this grid does not see)
    void holdFilm(int i, int j) { fed[idx(i, j)] |= kSupplied; }
    // (#4903) sets the films' clock to simulated time us (Hybrid::startAt: every site's windows end at the same ticks)
    void startFilmClock(int64_t us) { filmUs = us % kFilmDryWindowUs; }
    // (#4903, Sites in swe_tier.h) Copies grid o's state into this grid, o's column (i, j) at (i + di, j + dj): beds,
    // depths, face velocities and discharges (o's edge faces included), sources with their carried fractions, the CFL
    // cache per tile; adds o's ledger to this one's. o lies inside this grid, both have the same tileSize, di and dj are
    // multiples of it, neither has a sponge. Every tile stays awake (a fresh grid's are): the next substep processes them
    // all, so a grid absorbed at offset 0 into a fresh grid of its size steps on bit-identically (unit test).
    // Returns false, touching nothing, when those preconditions fail.
    bool absorb(const Grid& o, int di, int dj);
    // (#4903, Sites slice 3) The other way round: this fresh grid takes o's columns [x0, x0 + nx()) x [y0, y0 + ny()) (all
    // that absorb copies) and o's whole ledger. Everything of o outside them must be nothing: no depth, no source or
    // sink, no velocity or discharge on any face of a column outside (the cut's own faces included), so no water and no
    // momentum is lost and the kept columns step on bit-identically while their water stays clear of the cut (unit test).
    // x0, y0 are multiples of the common tileSize; neither grid has a sponge.
    // Returns false, touching nothing, when any of that fails.
    bool crop(const Grid& o, int x0, int y0);
    // (#4176, swe_carry.cpp) A window that moves: this fresh grid takes o's columns (i + x0, j + y0) for every own column (i, j)
    // with keep[j * nx() + i] set (each lies in o, over the same bed): beds, depths, films' marks and clock, and the faces
    // between two such columns with their velocity, discharge and remainder (an edge face where it is o's edge too). No
    // source. x0, y0 may be negative. Counted in this ledger's edits; returns the um taken. See Hybrid::carry.
    int64_t carry(const Grid& o, int x0, int y0, const std::vector<uint8_t>& keep);
    bool still() const;   // no depth, no source or sink, and no velocity or discharge on any face
    // (#6368, swe_state.cpp) Everything the next substep reads that the ground does not give, appended to out: depths, face
    // velocities and remainders, films' marks and clock, sources with their fractions, the sponge's means, the CFL cache, the
    // ledger. restoreState puts it into a grid of the same size over the same beds, lids and cuts, whatever that held; it
    // steps on bit-identically (unit test), and velXMmS and carry read the same before that: the discharges are kept. Not
    // kept: which tiles sleep (all wake). False: other ground or damaged bytes; the grid is then unusable.
    void captureState(StateOut& w) const;
    bool restoreState(StateIn& r);

    // ---- Stepping ----
    // Advances dtUs microseconds in CFL-limited substeps (see the header comment). Returns the substep count.
    int step(int64_t dtUs);
    // One substep of exactly dtUs (no CFL check): for tests and callers that pick their own substep.
    void substep(int64_t dtUs);

    // ---- Reads ----
    int nx() const { return cfg.nx; }
    int ny() const { return cfg.ny; }
    const Config& config() const { return cfg; }
    int32_t bedUm(int i, int j) const { return b[idx(i, j)]; }
    int32_t lidUm(int i, int j) const { return lid.empty() ? kNoLidUm : lid[idx(i, j)]; }
    int32_t depthUm(int i, int j) const { return h[idx(i, j)]; }
    int64_t surfaceUm(int i, int j) const { return levelUm(idx(i, j)); }
    // (#6092) the depth (volume) the column holds with its surface at level; negative under the bed
    int64_t volumeAtUm(int i, int j, int64_t level) const { return volumeAt(idx(i, j), level); }
    bool isCut(int i, int j) const { return isCut(idx(i, j)); }
    // (#6092) A 2D face with a cut column (axis 0: between (i - 1, j) and (i, j); 1: (i, j - 1) and (i, j)): the lowest height water
    // passes at (the ground, or the parts' top where they shut the face), and the samples along the face open at levelUm (bit k:
    // k / 16 to (k + 1) / 16 of it). False: neither column is cut.
    bool openFace(int axis, int i, int j, int64_t levelUm, int64_t& sillUm, uint16_t& open) const;
    Cut cut(int i, int j) const { const auto it = cuts.find(idx(i, j)); return it == cuts.end() ? Cut{} : it->second; }
    // Face discharge per metre of width, 1e-9 m^2/s. qx face i (0..nx) is the west face of column i; qy face j (0..ny)
    // the south face of row j.
    // (#5365) What rounding face (i, j)'s transfers has left over, 2^-15 um; axis 0: x-faces, 1: y-faces (tests)
    int faceRemainder(int axis, int i, int j) const { return axis == 0 ? rx[(size_t)j * (cfg.nx + 1) + i] : ry[(size_t)j * cfg.nx + i]; }
    int64_t qxE9(int i, int j) const { return qx[(size_t)j * (cfg.nx + 1) + i]; }
    int64_t qyE9(int i, int j) const { return qy[(size_t)j * cfg.nx + i]; }
    // the velocity of one face, 1e-9 m/s (setFaceVelE9's faces)
    int64_t faceVelE9(int axis, int i, int j) const { return axis == 0 ? ux[(size_t)j * (cfg.nx + 1) + i] : uy[(size_t)j * cfg.nx + i]; }
    // Column-centre velocity (mean of the two faces' discharge over the column depth), mm/s; 0 when dry.
    int32_t velXMmS(int i, int j) const;
    int32_t velYMmS(int i, int j) const;
    int32_t speedMmS(int i, int j) const;           // |(u, v)|, integer square root
    int64_t totalUm() const;                        // sum of depths, column micrometres (see Ledger)
    const Ledger& ledger() const { return led; }
    int64_t massErrorUm() const {
        return totalUm() - (led.edits + led.sourced - led.sunk - led.leftEdges + led.seam + led.spongeIn - led.spongeOut - led.evaporated);
    }
    // (#4908) h, ux, uy hashed per block of kHashBlock x kHashBlock columns (a block owns its columns' depths and their
    // west and south faces, plus the grid's east / north edge faces where it touches them), the block hashes folded in
    // block order, then the sponge's running means. The blocks do not depend on tileSize or the thread count, so neither
    // does the value. stateHash keeps each block's hash and recomputes only the blocks something changed since the
    // last call (a substep that changed a tile, an edit, a source, the sponge), on the pool when there are many; a call
    // with nothing changed returns the last value. stateHashFull recomputes every block (the same value). The caches
    // make stateHash a writer: not for concurrent calls on one grid.
    static constexpr int kHashBlock = 16;
    uint64_t stateHash() const;
    uint64_t stateHashFull() const;
#ifdef RAYLIBGAME_UNIT_TESTS
    // (#5348) test access only: rows where the flag differs from "holds a kFilmPend mark", and one column's marks
    int filmFlagMismatches() const {
        int rows = 0;
        for (int j = 0; j < cfg.ny; ++j) {
            bool hasMark = false;
            for (int i = 0; i < cfg.nx; ++i) if (fed[(size_t)j * (size_t)cfg.nx + (size_t)i] & kFilmPend) { hasMark = true; break; }
            if ((filmRowPend[(size_t)j] != 0) != hasMark) ++rows;
        }
        return rows;
    }
    uint8_t fedAt(int i, int j) const { return fed[(size_t)j * (size_t)cfg.nx + (size_t)i]; }
#endif
    int64_t hashWords() const { return hashWordsN; }   // state words stateHash has read since set-up (tests: its work)
    int64_t hashBlocks() const { return hashBlocksN; } // blocks stateHash has recomputed since set-up
    int hashBlockCount() const { return hbX * hbY; }
    // (#4901) For a reader that keeps values derived from the state (Hybrid's column probes): per hash block (block
    // order, hashBlockCount() entries), 1 where a column's depth or one of the faces the block owns (velocity or
    // discharge) may have changed since the last call; every block before the first. Copies the flags to out and clears
    // them. The marks are the hash caches' (every write to h, ux, uy, qx, qy marks its block), kept apart from them.
    void takeChangedBlocks(std::vector<uint8_t>& out);
    int tileCount() const { return tilesX * tilesY; }
    int awakeTiles() const;                         // active after the last substep
    int processedTiles() const { return (int)proc.size(); } // processed in the next substep
    int64_t substeps() const { return nSub; }
    int64_t timeUs() const { return simUs; }
    int64_t maxWaveSpeedUmS() const;                // max |u| + sqrt(g h), um/s, all columns (the CFL input)
    // (#4903) bytes of the momentum pass's scratch (per processed tile, see fnew), and of the arrays sized by the domain's
    // columns and faces (depth, bed, face velocity, discharge and transfer, the outflow sums): tests' memory evidence
    size_t scratchBytes() const { return fnew.size() * sizeof(FaceNew); }
    size_t denseBytes() const {
        return (b.size() + h.size() + lid.size() + tx.size() + ty.size() + cutTop.size()) * sizeof(int32_t) + cutShare.size() * sizeof(uint16_t)
             + (cutX.size() + cutY.size()) * sizeof(FaceWidth) + (rx.size() + ry.size()) * sizeof(int16_t)
             + (ux.size() + uy.size() + qx.size() + qy.size() + outSum.size() + inSum.size()) * sizeof(int64_t);
    }

private:
    size_t idx(int i, int j) const { return (size_t)j * cfg.nx + i; }
    bool stillColumn(int i, int j) const;   // no depth in the column, no velocity or discharge on its four faces
    // absorb and crop: o's columns [si, si + w) x [sj, sj + d) with their faces, sources and tiles to (di, dj), o's ledger added
    void copyFrom(const Grid& o, int si, int sj, int w, int d, int di, int dj);
    int tileOf(int i, int j) const { return (j / cfg.tileSize) * tilesX + i / cfg.tileSize; }
    void wake(int i, int j);
    void dirtyCol(int i, int j);        // (#4908) the hash block of column (i, j) must be hashed again
    void dirtyTile(int t);              // ... every block a sleep tile's columns overlap
    uint64_t hashBlock(int bl) const;   // one block's hash from the state
    uint64_t foldBlocks(const std::vector<uint64_t>& bh) const; // block hashes in block order, then the sponge
    void buildProcessedList();
    template <class F> void forParts(int pass, F&& perTile);
    void passVelocity(int t);
    void passMomentum(int t);
    void passOutflow(int t);
    void passTransfer(int t);
    void passColumns(int t);
    void applySources();
    void initSponge();
    void applySponge();
    void dryFilms();                    // (#4903) the films' clock, and at a window's end what they lose
    uint64_t groundHash() const;        // (#6368) of beds, lids and cuts
    int64_t colSpeed(size_t k, int i, int j) const; // a wet column's CFL speed from its depth and own (west, south) faces

    Config cfg;
    JobSystem* jobs = nullptr;
    StepProf* prof = nullptr;
    std::vector<int64_t> partT;         // prof: per part start, end, thread
    int tilesX = 0, tilesY = 0;
    // (#6073) what still fits under column k's lid, um (0 when it is over it); only while lid is not empty
    int64_t roomUm(size_t k) const { return lid[k] == kNoLidUm ? INT64_MAX : std::max<int64_t>(0, volumeAt(k, lid[k]) - h[k]); }
    // (#6092) cut columns; all empty until a column gets one
    struct FaceWidth { uint16_t both = 4096, one = 4096;      // of 4096: up to the lower of the two tops, up to the higher
                       uint16_t crest = 4096; };              // where the lowest band is shut: |the wall's normal along the face's axis|
    std::map<size_t, Cut> cuts;         // set-up and reads only; the passes use the arrays
    std::vector<int32_t> cutTop;        // per column: Cut::topUm (INT32_MIN: whole)
    std::vector<uint16_t> cutShare;     // per column: the stored share, of 256
    std::vector<FaceWidth> cutX, cutY;  // per face
    std::vector<uint8_t> cutT;          // per tile: a face it owns may touch a cut column (never cleared)
    bool isCut(size_t k) const { return !cutTop.empty() && cutTop[k] > b[k]; }
    int64_t levelUm(size_t k) const {
        if (!isCut(k)) return (int64_t)b[k] + h[k];
        const int64_t s = cutShare[k], full = ((int64_t)cutTop[k] - b[k]) * s / 256;
        return h[k] <= full ? b[k] + (int64_t)h[k] * 256 / s : cutTop[k] + (h[k] - full);
    }
    int64_t volumeAt(size_t k, int64_t level) const {
        if (!isCut(k) || level <= b[k]) return level - b[k];
        const int64_t s = cutShare[k], full = ((int64_t)cutTop[k] - b[k]) * s / 256;
        return level <= cutTop[k] ? (level - b[k]) * s / 256 : full + level - cutTop[k];
    }
    struct CutFace {                    // a face with a cut column: its bed and the open width above it
        int64_t bed, t0, t1, w0, w1;    // width w0 / 4096 up to t0, w1 up to t1, then whole
        int64_t same;                   // levels this close are equal, um
        int64_t crest;                  // > 0: a wall's top is the bed here, FaceWidth::crest
        // at most what a free weir passes: 1.7 H^1.5 for H um over its top, 1e-9 m^2/s. The stairs of faces along a slanted wall are longer
        // than the wall; with crest they add up to its length. With the lower level over the top too, S of H: / (1 - (S / H)^2), so
        // a wall deep under water stops nothing, also not at the few faces across a slightly tilted one (crest near 0)
        int64_t capped(int64_t q, int64_t up, int64_t down) const;   // the levels q comes from and goes to
        int64_t areaUm(int64_t level) const {   // um of depth times width: the wetted area over the column width
            const int64_t a = std::max<int64_t>(0, std::min(level, t0) - bed), c = std::max<int64_t>(0, std::min(level, t1) - std::max(bed, t0));
            return (a * w0 + c * w1) / 4096 + std::max<int64_t>(0, level - std::max(bed, t1));
        }
    };
    bool cutFace(const FaceWidth& w, size_t a, size_t c, CutFace& f) const;   // between columns a and c; false: neither is cut
    void cutWidths(int i, int j);       // the four faces of column (i, j)
    int64_t waveUmS(size_t k, int64_t d) const;   // sqrt(g h) of column k with d um in it, um/s
    std::vector<int32_t> b, h;
    std::vector<int32_t> lid;           // (#6073) per column, um; empty until a column gets a lid, as the next two
    std::vector<int64_t> inSum;         // per column: sum of raw incoming transfers (scratch, only in tiles with roofT)
    std::vector<uint8_t> roofT;         // per tile: a face it owns may lead into a column with a lid (never cleared)
    std::vector<int64_t> ux, uy;        // face velocity, 1e-9 m/s: the momentum state
    std::vector<int64_t> qx, qy;        // face discharge h_up * u, E9 (what moved last substep; pass 0 refreshes it)
    // (#4903) the momentum pass's results before the limiter (new velocity u and discharge q of each face), kept per tile
    // processed this substep, not per face of the domain: slot k holds proc[k]'s owned faces (x faces row by row,
    // tileSize x (tileSize + 1), then y faces, (tileSize + 1) x tileSize). Only the tile itself writes and reads its slot,
    // within one substep, so where the values sit changes nothing. Sized to the processed tiles (reallocated when they
    // outgrow it or fall under a quarter of it): a sleeping domain keeps none of it, where unx/uny/qnx/qny took 32 B per
    // column of the whole grid.
    struct FaceNew { int64_t u, q; };
    std::vector<FaceNew> fnew;
    std::vector<int32_t> procSlot;      // per tile: its slot in fnew this substep (valid for the tiles in proc)
    size_t slotFaces = 0;               // faces per slot, 2 * tileSize * (tileSize + 1)
    FaceNew* slotOf(int t) { return fnew.data() + (size_t)procSlot[t] * slotFaces; }
    std::vector<int32_t> tx, ty;        // face transfer this substep, um (positive: toward +x / +y)
    std::vector<int16_t> rx, ry;        // (#5365) per face: what rounding its transfers has left over, 2^-15 um
    std::vector<int64_t> outSum;        // per column: sum of raw outgoing transfers (scratch)
    std::vector<uint8_t> active;        // per tile, after the last substep
    std::vector<int64_t> tileSpeed;     // per tile: max |u| + c, um/s (cache for the CFL count)
    std::vector<int64_t> tileLeft;      // per tile: volume out of the edges this substep (scratch)
    std::vector<int> proc;              // tiles to process next substep, ascending
    struct Source { int64_t col; int64_t rateMm3s; int64_t accMm3Us; };
    std::vector<Source> sources;        // sorted by column
    Ledger led;
    // (#4176 m) the sponge: its columns (ascending), their rate (1e-6 / s) and running means (depth um << 16; the west and
    // south face velocities E9 << 16; the east / north edge faces are the edges' own)
    struct SpongeCol { int64_t col; int64_t rateE6; int64_t hRef, uxRef, uyRef; };
    std::vector<SpongeCol> sponge;
    bool spongeInit = false;
    // (#4908) the hash caches. tileChg: per sleep tile, written by its own passes (the tile's state may have changed this
    // substep: it was active before or is after); the substep turns it into dirty blocks. blockHash is valid for every
    // block not in dirtyBlocks; hashMemo is the fold, valid while hashOk.
    std::vector<uint8_t> tileChg;
    int hbX = 0, hbY = 0;
    mutable std::vector<uint64_t> blockHash;
    mutable std::vector<uint8_t> blockDirty;
    std::vector<uint8_t> blockChg;      // (#4901) per block: marked since the last takeChangedBlocks
    mutable std::vector<int> dirtyBlocks;
    mutable uint64_t hashMemo = 0;
    mutable bool hashOk = false;
    mutable int64_t hashWordsN = 0, hashBlocksN = 0;
    // (#4903) per column, this window's marks: flowing (or a sink's), supplied from outside the faces (#6220), and, at the
    // window's end only, reached from a supply (dryFilms)
    static constexpr uint8_t kMoved = 1, kSupplied = 2, kReached = 4;
    // (#5348) spread over the window by row: the scan marks only 0 < h < film; the drying decision is taken at the
    // window's end, so a save in the middle of a window carries the mark in the saved fed array
    static constexpr uint8_t kFilmPend = 8;
    std::vector<uint8_t> fed;
    int64_t filmUs = 0;                 // time into the window
    std::vector<uint8_t> filmRowPend;   // (#5348) rows scanned this window holding a kFilmPend column (fed carries the mark)
    int64_t nSub = 0, simUs = 0;
    // Per-substep coefficients (64-bit binary scale)
    int64_t curDtUs = 0;
    __int128 kPress = 0, kT = 0;
    int64_t qFed = 0;                   // the discharge of Config::filmFedNmPerS, 1e-9 m^2/s: the least that feeds a column (dryFilms)
    int64_t kFric = 0;                  // 981 * dt * n^2 (friction numerator without |q|)
};

// (#4176 e) Steps independent grids by dtUs at once on one pool: each grid's step() is a part, and its own passes nest
// inside (ParallelParts is safe to call from a pool job). The states are the same as stepping them one after another.
void StepGrids(Grid* const* g, int n, int64_t dtUs, JobSystem* js);

// Integer helpers (exposed for the tests)
uint64_t ISqrt(uint64_t x);             // floor(sqrt(x))
uint32_t CbrtE4(int64_t depthUm);       // (depth in m)^(1/3) * 1e4, table based (0.07% max error), depthUm >= 0

} // namespace swe

#endif
