#ifndef SWE3D_H
#define SWE3D_H

// (#4176 b, c) S0 hybrid prototype: 3D voxel water cells with momentum (falls, caves, rooms, pipes, overhangs) and the
// exact seam to the 2D shallow-water grid of swe.h. Standalone and headless: nothing in the game calls it yet.
//
// Model (Cells)
// - Cubic cells of edge dx in a box nx x ny x nz; each is solid or open. An open cell holds a fill f (int32 um of depth
//   over the cell's footprint, so a full cell holds cap = dx in um) and a momentum vector p = f * v (int64, um * 1e-9 m/s).
//   Momentum lives in the cells, not on faces, and moves with the water: a transfer of T um out of a cell carries
//   T * p / f of momentum with it, computed once and subtracted from one cell and added to the other. So water that
//   falls keeps its speed wherever it goes: a free-falling blob gains exactly g dt of speed per substep, and a steady
//   stream reaches v = sqrt(2 g h) after falling h (unit tests).
// - Support. A cell is *supported* when its water rests on something: a solid cell or the box floor below it, a full
//   supported cell below it (under water: down to its suction limit cap - tension), or (at a Down port) 2D water whose
//   surface reaches its floor. Supported water feels pressure; unsupported water falls freely (gravity only, no
//   pressure: a falling sheet does not spread by itself).
// - Head H (um, absolute) = static head + K * the cell's own overfill (f - cap), K = slotK the stiffness of a
//   "pressure slot": enclosed water (a capped tunnel, a pipe, a sealed room) is very slightly compressible, and the
//   overfill is its pressure. The static head is the surface z + f of an open slab, z + cap of a full cell with nothing
//   on it, and propagates unchanged down a connected column (the overfill does not), so a lake at rest has H equal to
//   its level everywhere with no overfill, and a capped tunnel below the level holds (level - ceiling) / K in every
//   cell. Under water a cell may also be underfilled down to its suction limit (suction, negative pressure): `tension`,
//   or D / (K - 1) under D of water when that is more, so the suction slope 1 + D / limit is never over K. Its head
//   goes linearly from the full column's (no gap) to a bare slab with the water above in free fall (gap = the limit),
//   continuous at both ends; the face above it feels that same head, its suction at most free fall. Unsupported cells
//   count as H = z (no pressure).
// - Forces per face (velocity change per substep): sideways -g (H_behind - H_ahead) / dx between two cells of a layer;
//   vertically, where the upper cell rests on the lower, g (H_below - H_above) / dx (= g K (over_below - over_above):
//   only pressure differences push), else -g (free fall). A cell's velocity change is the mean of its two faces' per
//   axis (a floor or roof counts 0), gravity for an unsupported cell; a rising open slab slows at g down to rest.
//   Momentum into a wall or a floor is dropped (inelastic). With every head equal and every velocity zero all of these
//   are exactly zero: a lake at rest, with caves, overhangs and capped tunnels, is an exact fixed point (unit test).
// - Transfer per face: the donor is the side the flow comes from (the sign of the mass-weighted mean velocity plus the
//   face force); its speed is the donor's own velocity plus the face force; T = speed * dt * min(f, cap) / cap (the
//   donor's water fraction; supported water moving down through its cell's floor rests on it, so there the whole face is
//   wet: T = speed * dt), rounded half away from zero (away from zero for films under 1 mm, which would otherwise
//   never move). (#6504) The receiver rule: a cell accepts its room plus what it passes on in the same substep, else all
//   its inflows are scaled by one share q (several donors in proportion; the refused water stays with its donor, which
//   loses that water's momentum into the face, and a port's own velocity is scaled by q). Room ends at the fill whose
//   pressure equals the highest total head pushing on the cell, H + v^2 / 2g of a neighbour with water (a port: the 2D
//   surface and velocity): cap + (that - the full cell's static head) / K. A falling cell is never overfilled. If q cuts
//   a cell's outflow downstream, it can pass that limit by at most one substep's outflow. A per-cell limiter scales a cell's outgoing faces so it never gives more than it holds: mass is exact
//   and fills never go negative. Cells may overfill (that is the slot). A limited cell gives exactly what it holds:
//   each face floor(T * have / want), its largest face also the remainder (else a 1 um droplet moving down and
//   sideways truncated both to 0 and hung in the air at the speed cap for ever).
// - What rounding a transfer leaves over stays with the face (at most half a um, in 2^-15 um) and joins its next transfer
//   (#5365), port faces too; dropped every substep, a flow under 1/2 um a substep never moved, and water stood still 3 mm
//   (25 ms substeps) to 13 mm (3.125 ms) over a sill. It is a memory of flow, not water: no ledger counts it. A face at rest,
//   closed (rock, a share or a roof put there, falling water sideways), limited or of a film under 1 mm keeps none, and a
//   box built by the tier switch starts with none except on faces whose two cells were 3D before (adoptState). Two
//   exceptions, at most half a um and the same on every run: a sideways face of falling water whose transfer already
//   rounds to 0 keeps what was left over, and setSolid(false) drops the share above without forgetting that cell's faces.
//   Sim state outside stateHash: a difference in it shows in the fills. A row whose remainders change is awake.
// - Falling (unsupported) water moves only vertically: it keeps its horizontal momentum and delivers it where it lands.
//   Donor-cell sideways transfers smeared a waterfall's jet into a few mm of spray over every column it passed (#4176
//   scene E: 12% of the pool's outflow left through the box's side ports above the pool).
// - Supported water in a partial cell lies on its floor: it never leaves through the cell's roof (it rises by filling),
//   and falling water above a cell presses on nothing (its face's -g is not a force on the cell below). Without these a
//   rising slab sprayed water up that fell back and dragged it down: a U-bend settled 0.34 m unlevel (UTubeLevelsEqual).
// - Friction (Manning, Config3::manningE4, default n = 0.03 as the 2D grid): supported water touching walls slows
//   semi-implicitly, v / (1 + g dt n^2 |v| / R^(4/3)), R = wet volume / wetted wall area of the cell (a slab on a floor:
//   R = depth, the 2D law; a full 1 m pipe cell walled on four sides: 0.25 m). Unit test against the analytic decay.
// - Damping: full supported neighbours, and sideways any two supported wet cells (slabs too), exchange 1/16 of their
//   velocity difference per substep, whatever its length (conservative; damps the odd-even velocity mode cell-centred momentum cannot see
//   through face-mean forces: undamped on slabs it drove a self-sustained slosh in a steady river, #4176 pass 4). Optional linear drag on
//   supported water (dragPermilleS, default 0, A/Bs only). Free fall is never damped.
//
// Cells with a solid bottom share (#5334: the bed at its true height, not on whole cells)
// - A cell on rock or on the box floor may have a solid layer of `share` um at its bottom (setShareUm): its water lies on
//   zf = z + share and it holds cc = cap - share. Everywhere above read zf for z and cc for cap: full, overfill, suction
//   limit (at most cc / 2), heads. A share of 0 gives the formulas above exactly, and so the same bits.
// - A side face between cells of different share is open from the higher floor up, zb = max(zf_b, zf_c): the force is
//   -g (max(H_b, zb) - max(H_c, zb)) / dx and the transfer's wet height is the donor's water over zb. A cell feels the
//   face by the face's open height over its own. The step under zb is a wall for the lower cell: water wholly under
//   it neither crosses nor is pushed, its momentum into the step is dropped, and the step's wet side counts as wall in
//   the friction. With all water at one level every such force is exactly zero: still an exact fixed point.
// - Vertical faces keep the distance dx (heads carry the difference) and a thin cell gives up through its roof by its
//   water over cc, so a thin cell is as stiff under overfill as a whole one. Its suction limit cc / 2 is reached at
//   D = (K - 1) cc / 2 (6.1 m of water at 0.25 m open); deeper, suction is stiffer than K and the CFL limit counts that.
// - At least a quarter of a cell stays open (setShareUm refuses less): SnapBedUm moves a bed height by at most cap / 8 to
//   the nearer of "a quarter open" and "none open". It never swaps two heights, so it makes no pit on a slope.
// - Side ports follow the same rules, with the 2D bed as the floor beyond the face (The seam, below).
// - The state hash also covers the box's terrain (solids and shares) while any share is not 0, and only then.
//
// Fixed point: no float in the state or the step. f int32 um; p int64; velocities 1e-9 m/s; dt int us; dx int mm;
// products in __int128. Gravity 9.81 m/s^2 = 9810 (1e-9 m/s) per microsecond.
//
// Determinism and threads: a substep is seven parallel passes over rows of cells (j), each writing only what its row
// owns and reading only what earlier passes wrote, plus three short serial passes over the ports and sources in index
// order. The state hash is the same for any thread count and any split (unit test).
//
// Sleep (exact): rows where nothing changed, crossed a face or felt a face force sleep; a substep computes the awake
// rows and two on each side. A lake at rest computes no row, and the hash is the same with sleep on or off (unit test).
//
// The seam (Coupled)
// - A Port joins one boundary face of the box (a side face, or the bottom face over a 2D column) to an External: the
//   2D column on the other side, seen as a virtual cell with head = its surface, bed, and the depth it can give.
// - Port faces are ordinary faces of the box (so the cell side's limiter, forces and momentum treat them like any
//   other face), with hydrostatic reconstruction over the face's bottom max(zf, bed), zf the cell's own floor (#5334): a dry
//   bank between two pools at different levels carries nothing, and a bed at or over the cell's top shuts the port. While
//   the box holds a share or a 2D bed beside it is not at a layer's edge, the 2D bed is to its cells what a neighbour's
//   share is: the face's force counts by its open height, water wholly under the bed is not pushed and loses its momentum
//   into the step, the step's wet side is wall in the friction. (Otherwise as before #5334, same bits.) A port also keeps its own velocity (the 2D side has no momentum on that face), so
//   inflow from the 2D side accelerates over substeps like a 2D face does, and (a side face with a free surface) is
//   advected from upwind toward the 2D water's velocity coming at the box plus the box column's shear (none for falling water, #6010) (#4176 S0: 2D
//   water at rest no longer enters at full speed for free); except through a side face drowned on both sides (2D
//   surface over the cell top, the cell full), whose velocity is the cell's plus the force both ways, as an interior
//   face (#4176 S0: the port's memory there pumped the 2D side into the box).
// - Per coupled substep: the 2D surfaces beside the box are read (readHeads), the 2D grid steps (its faces toward the box
//   are walls), the externals are set from those surfaces and the columns' depth and velocity now, the 3D box steps (an
//   external never gives more than its column holds: a serial limiter scales its ports), then each column gets minus the
//   net its ports moved, by Grid::exchangeSeamUm. One integer per port per substep, applied to both sides: 2D
//   Ledger::seam + 3D Ledger3::ports == 0 exactly, every substep (unit test).
// - (#5478) A column's 2D faces and its ports push against one surface, the one before the substep, as all faces inside
//   either solver do. With the surface after the grid's substep at the ports, a face on the seam also felt what the
//   column's far face had just brought in, a push along that face's own velocity: waves gained energy at the seam, at a
//   rate that goes with depth * dt, and in deep lakes faster than the box damps them (SweHybrid.DeepLakeSettlesAfterADrop).
// - Momentum: water that leaves the box carries its horizontal momentum (T * v) into its column, as a speed-up of the
//   column's open faces (Grid::addSeamMomentum, mixed in: a face takes T * (v - u), the column already holding the
//   arrived water at its own u), so a surge or a fall with sideways speed pushes the pool. Water that
//   enters the box takes no momentum from the 2D side (the port's own velocity stands in for it). Not counted in any
//   ledger: mass stays exact, momentum is not book-kept across the seam. Config3::seamMomentum = false for an A/B (the
//   water arrives at rest).
// - Requires the same cell size on both sides, and the 2D bed under a Down port below the box floor.
//
// Not in this milestone: air (an enclosed pocket below the water fills).

#include "swe.h"

#include <functional>
#include <memory>
#include <cstdint>
#include <vector>

class JobSystem;

namespace swe {

// Which face of its cell a port is on: the four sides or the bottom.
enum class PortDir : uint8_t { West, East, South, North, Down };

struct Config3 {
    int nx = 0, ny = 0, nz = 0;  // cells along x, y and z (z up)
    int cellMm = 1000;           // cell edge, millimetres (cubic cells)
    int64_t originZUm = 0;       // floor of layer 0 on the 2D grid's height datum, micrometres
    int slotK = 50;              // head per um of overfill. Levels that are a multiple of K um above originZ rest exactly
                                 // under capped tunnels; the slot wave speed sqrt(g K dx) is 22 m/s at 1 m cells.
    int tensionPermille = 50;    // suction limit: under water a cell stays "full" down to (1 - this) of its capacity,
                                 // its underfill a negative pressure (K * 5 cm = 2.5 m of suction head at 1 m cells)
    int manningE4 = 300;         // wall friction: Manning n * 1e4 (0.03, as the 2D grid's default; 0 = none). Supported
                                 // water touching a wall (floor, roof, side) slows semi-implicitly with its hydraulic
                                 // radius; free fall and water away from walls feel none.
    std::shared_ptr<const RiverBed> river; // (#6008) the box's columns' of Config::river, or null: manningE4 everywhere
    int dragPermilleS = 0;       // extra linear drag on supported water, per mille of its velocity per second (0: none;
                                 // free fall is never damped). For tests and A/Bs only; the friction law is manningE4.
    int cflPermille = 450;       // CFL number * 1000
    int cflPressurePermille = 400; // (#4176 S0 deep water) the CFL number for the pressure wave alone (c = sqrt(g (K dx +
                                 // head over the floor)), without |v|: the explicit 3D scheme holds a deep lake up to a
                                 // Courant number of about 0.447 on it (5-8 m deep, 20 x 12 columns), under cflPermille.
                                 // At or above cflPermille: no effect (the CFL as before)
    int maxSubstepUs = 25000;    // longest substep, microseconds
    bool skipDryLayers = true;   // (#5813) compute only the layers with water in or beside them (exact: the same state)
    int maxSpeedMmS = 40000;     // speed cap (40 m/s: an 80 m fall)
    bool seamMomentum = true;    // water leaving through a port hands its horizontal momentum to the 2D side (Coupled);
                                 // off: it arrives at rest (an A/B)
    bool sleep = true;           // skip rows of cells where nothing can change (exact; off only for tests)
};

// Volume book-keeping in cell micrometres (1 unit = 1 um over one cell's footprint).
// Invariant, exact at every substep: totalUm() == edits + sourced - sunk + ports.
struct Ledger3 {
    int64_t edits = 0;
    int64_t sourced = 0;
    int64_t sunk = 0;
    int64_t ports = 0;      // net in through the ports from their externals
};

// (#5334) The bed height a column of cells with edge cellUm can hold, nearest to bedUm: see "solid bottom share" above.
// Monotone (a <= b gives SnapBedUm(a) <= SnapBedUm(b)); a multiple of cellUm is kept.
inline int64_t SnapBedUm(int64_t bedUm, int64_t cellUm) {
    int64_t r = bedUm % cellUm;
    if (r < 0) r += cellUm;
    const int64_t openUm = cellUm - r, least = cellUm / 4;
    if (openUm >= least) return bedUm;
    return 2 * openUm < least ? bedUm + openUm : bedUm + openUm - least;
}

struct CGateState;
struct CGateStateOrig;

class Cells {
    friend struct CGate;                       // (#6504 2b, throwaway) swe3d_cgate.cpp
    std::shared_ptr<CGateState> gate;
    friend struct CGateOrig; friend struct CGateShadow; // (#6504) the form before the used-cells change, beside it
    std::shared_ptr<CGateStateOrig> gateOrig;
public:
    explicit Cells(const Config3& cfg);
    void setJobs(JobSystem* js) { jobs = js; }
    // (#6504) DIAG, test readings only (nothing reads them back): what the ports let in since set-up, head (with its speed
    // head) x volume, m3 x m, and m3; diagFaceKe: the coarse side's motion energy from its face speeds, m3 x m
    double diagSupply = 0, diagIn = 0, diagFaceKe = 0;
    int64_t extVelE9(int ext, int axis) const { return exts[ext].vel[axis]; }
    int64_t extHeadUm(int ext) const { return exts[ext].head; }
    int portExt(int port) const { return ports[port].ext; }

    // ---- Set-up and edits ----
    void setSolid(int i, int j, int k, bool s);      // a solid cell loses its water (counted in edits)
    // (#5334) The solid share at the bottom of an open cell on rock or on the box floor, um: 0 to 3/4 of a cell. False (and
    // nothing changed) for another cell or share. A cell whose share changes loses its water (counted in edits). A cell
    // made solid, or whose rock below is opened, has no share any more.
    bool setShareUm(int i, int j, int k, int32_t shareUm);
    void setFillUm(int i, int j, int k, int32_t fillUm); // counted in edits; momentum zero
    // Adds (or, negative, takes; never more than the cell holds) water in one open cell, counted in edits; returns the change.
    // Taken water takes its share of the momentum, added water comes at rest: the cell's velocity never grows.
    int64_t editFillUm(int i, int j, int k, int64_t deltaUm);
    void setVelE9(int i, int j, int k, int axis, int64_t vE9); // the cell's water moves at v along the axis (tests)
    // Every open cell below the level: full (with the overfill a capped cell needs to match the level), the cell
    // holding the level partial, the rest empty. Momentum zero. A lake at rest.
    void fillToLevelUm(int64_t levelUm);
    void setSourceMm3s(int i, int j, int k, int64_t rateMm3s); // as Grid::setSourceMm3s
    // (#4176 l) The tier switch (swe_tier.h). exchangeTierUm adds (or, negative, takes; never more than the cell holds)
    // water in one open cell, counted in Ledger3::ports: the 2D side counts the same integer in Ledger::seam, so
    // Coupled's seam invariant also covers promotion and demotion. Taking water takes its share of the momentum; adding
    // keeps the momentum (the caller sets the velocity). adoptState copies fills and momenta of box o into this box,
    // o's cell (i, j, k) being this box's (i + di, j + dj, k), where both are open, and o's ledger; sources and ports
    // are not copied. setLedger: a box rebuilt from nothing takes the ledger its predecessor left.
    void exchangeTierUm(int i, int j, int k, int64_t deltaUm);
    void adoptState(const Cells& o, int di, int dj);
    // (#4176, swe_carry.cpp) the velocity and the remainder of every port that o has on the same face of the same cell
    void adoptPorts(const Cells& o, int di, int dj);
    // One column of the switch (exchangeTierUm per cell). enter: depthUm of water at velocity (u, v) into the open run of
    // layers [k0, k1) from its floor up, each cell to what it holds, what is left over the run into its last cell; returns
    // what went in (0: an empty run). leave: takes all the column's water, returns it with its horizontal momentum. A
    // 2D bed equal to the run's floor (cellFloorUm of k0) gives the same level on both sides, and the same depth back.
    // above (#6562): what [k0, k1) cannot hold goes into the open cells over its lid; else, and what they have no room for,
    // into its last cell (overfill).
    int64_t enterColumnUm(int i, int j, int k0, int k1, int64_t depthUm, int64_t uE9, int64_t vE9, bool above = false);
    // (#6562) A column carried over another floor: its cells keep their water and momentum, and its total becomes um. More goes
    // into the room its cells have, from the floor up; less comes off the top. An edit of the ledger.
    // Returns what it holds then: less than um where it has no room for it.
    int64_t fitColumnUm(int i, int j, int64_t um);
    int64_t leaveColumnUm(int i, int j, int64_t mom[2]);
    void setLedger(const Ledger3& l) { led = l; }
    // (#6368, swe_state.cpp) as Grid::captureState and restoreState: fills, momenta, remainders, the ports' velocities and last
    // transfers, sources, the CFL cache and the rows' tops, the ledger. The box restored into has the same rock, shares and ports (in the same
    // order). Not kept: support and heads (made again), which rows sleep, the externals' totals since set-up
    void captureState(StateOut& w) const;
    bool restoreState(StateIn& r);
    // supported and headUm of the water as it stands, for a reader before the box's first substep (which computes them again:
    // no state changes). Until one of the two ran, every cell reads as unsupported
    void refreshSupport() { for (int j = 0; j < cfg.ny; ++j) passHeads(j); }

    // ---- Ports (the seam; normally set up by Coupled) ----
    int addExternal();
    void setExternal(int ext, int64_t headUm, int64_t bedUm, int64_t availUm, int64_t velXE9 = 0, int64_t velYE9 = 0);
    // A port on the given face of cell (i, j, k), which must be on the box boundary on that side (k == 0 for Down).
    int addPort(int i, int j, int k, PortDir dir, int ext);
    // (#5863) The ports and externals made anew, after the rock on the box's sides changed: make adds them (Coupled::autoPorts),
    // and a port on a face that had one keeps its velocity and last transfer. The cells are left as they are.
    void remakePorts(const std::function<void()>& make);
    int portCount() const { return (int)ports.size(); }
    int externalCount() const { return (int)exts.size(); }
    int64_t portTransferUm(int port) const { return ports[port].lastIn; } // last substep, + into the box
    int64_t portSpeedE9(int port) const { return ports[port].u; }         // + into the box, 1e-9 m/s
    // Where a port is: its box cell and the face of that cell (the debug view's seam overlay, swedbg.h)
    void portFace(int port, int* i, int* j, int* k, PortDir* dir) const {
        const Port& q = ports[port]; *i = q.i; *j = q.j; *k = q.k; *dir = q.dir;
    }
    int64_t externalNetUm(int ext) const { return exts[ext].net; }        // last substep, + into the box
    int64_t externalTotalUm(int ext) const { return exts[ext].total; }    // since set-up, + into the box
    // Last substep: horizontal momentum (axis 0 = x, 1 = y) the water that left the box carried out to this external,
    // um * 1e-9 m/s (T * v of each outgoing port transfer; inflow is not counted)
    int64_t externalOutMomentum(int ext, int axis) const { return exts[ext].mOut[axis]; }
    int64_t externalOutUm(int ext) const { return exts[ext].out; }   // last substep's gross outflow into it, um

    // ---- Stepping ----
    int step(int64_t dtUs);           // CFL-limited substeps, as Grid::step
    void substep(int64_t dtUs);
    int64_t cflLimitUs() const;       // the longest substep the CFL and maxSubstepUs allow now

    // ---- Reads ----
    const Config3& config() const { return cfg; }
    int nx() const { return cfg.nx; }
    int ny() const { return cfg.ny; }
    int nz() const { return cfg.nz; }
    int32_t capUm() const { return cap; }
    int64_t floorUm(int k) const { return cfg.originZUm + (int64_t)k * cap; }
    bool solid(int i, int j, int k) const { return sol[idx(i, j, k)] != 0; }
    int32_t fillUm(int i, int j, int k) const { return f[idx(i, j, k)]; }
    int32_t shareUm(int i, int j, int k) const { return shareAt(idx(i, j, k)); }
    int32_t openUm(int i, int j, int k) const { return cap - shareUm(i, j, k); }        // what the cell holds when full
    int64_t cellFloorUm(int i, int j, int k) const { return floorUm(k) + shareUm(i, j, k); } // what its water lies on
    int64_t headUm(int i, int j, int k) const { return H[idx(i, j, k)]; } // as of the last substep
    bool supported(int i, int j, int k) const { return sup[idx(i, j, k)] != 0; }
    // Cell velocity p / f, 1e-9 m/s (0 when empty); axis 0 = x, 1 = y, 2 = z (up).
    int64_t velE9(int i, int j, int k, int axis) const;
    // (#5365) What rounding the transfers of cell (i, j, k)'s west, south or down face (axis 0, 1, 2) has left over, 2^-15 um (tests)
    int faceRemainder(int axis, int i, int j, int k) const { return axis == 0 ? rx[fxi(i, j, k)] : axis == 1 ? ry[fyi(i, j, k)] : rz[fzi(i, j, k)]; }
    int64_t momentum(int i, int j, int k, int axis) const { return p[axis][idx(i, j, k)]; }
    // Last substep's transfer through a face, um, + toward +axis: x face i (0..nx) is the west face of cell i, y face
    // j the south face of row j, z face k the bottom face of layer k.
    int32_t transferXUm(int i, int j, int k) const { return tx[fxi(i, j, k)]; }
    int32_t transferYUm(int i, int j, int k) const { return ty[fyi(i, j, k)]; }
    int32_t transferZUm(int i, int j, int k) const { return tz[fzi(i, j, k)]; }
    int64_t totalUm() const;
    int64_t totalMomentum(int axis) const;
    const Ledger3& ledger() const { return led; }
    int64_t massErrorUm() const { return totalUm() - (led.edits + led.sourced - led.sunk + led.ports); }
    // (#4908) Hashed per row of cells j (its fills, then its momenta x, y, z, each layer by layer, then the velocities of
    // the ports in that row in port order), the row hashes folded in row order. stateHash keeps each row's hash and
    // recomputes only the rows something changed since the last call (a substep computed them, an edit, a port, a
    // source), on the pool when there are many; with nothing changed it returns the last value. stateHashFull
    // recomputes every row (the same value). Not for concurrent calls on one box.
    uint64_t stateHash() const;
    uint64_t stateHashFull() const;
    int64_t hashWords() const { return hashWordsN; } // state words stateHash has read since set-up
    int64_t hashRows() const { return hashRowsN; }   // rows stateHash has recomputed since set-up
    // (#4901) For a reader that keeps values derived from the cells (Hybrid's column probes): per row j (ny entries), 1
    // where a fill, a momentum or a support flag of the row may have changed since the last call; every row before the
    // first. The marks are the hash caches' (a substep's computed rows, the edits, ports and sources), kept apart from
    // them. Copies the flags to out and clears them.
    void takeChangedRows(std::vector<uint8_t>& out);
    int64_t substeps() const { return nSub; }
    // (#6504) The receiver rule since set-up, not sim state: cell-substeps that refused water, and the water refused, um
    int64_t cutCells() const { return nCutCells; }
    int64_t cutUm() const { return nCutUm; }
    int64_t timeUs() const { return simUs; }
    int64_t maxWaveSpeedUmS() const;
    int awakeRows() const;            // rows of cells that changed in the last substep (0: the box is at rest)
    // (#5813) the cells a substep computes while every row moves: per row, its lowest open layer to two above the water
    int64_t activeCells() const;
    int topK(int j) const { return rowTop[j]; }       // no cell of row j at or over this layer holds water
    int processedRows() const { return (int)proc.size(); } // rows the last substep computed

private:
    size_t idx(int i, int j, int k) const { return ((size_t)k * cfg.ny + j) * cfg.nx + i; }
    size_t fxi(int i, int j, int k) const { return ((size_t)k * cfg.ny + j) * (cfg.nx + 1) + i; }
    size_t fyi(int i, int j, int k) const { return ((size_t)k * (cfg.ny + 1) + j) * cfg.nx + i; }
    size_t fzi(int i, int j, int k) const { return ((size_t)k * cfg.ny + j) * cfg.nx + i; }
    bool open(int i, int j, int k) const; // inside the box and not solid
    int64_t changeFillUm(int i, int j, int k, int64_t deltaUm); // editFillUm and exchangeTierUm, no ledger
    int32_t shareAt(size_t c) const { return nShares > 0 ? share[c] : 0; }
    int32_t capAt(size_t c) const { return cap - shareAt(c); }
    uint64_t groundHash() const;             // (#6368) of the solids and shares, always
    uint64_t foldTerrain(uint64_t x) const;  // the hash with the box's terrain mixed in while a share is not 0
    template <class F> void forRows(F&& perRow);
    void forgetRemainders(int i, int j, int k); // (#5365) of the cell's six faces
    void passHeads(int j);
    void passFaces(int j);
    void passImpulse(int j);
    void passDonor(int j);
    void passRoom(int j);
    void passLimit(int j);
    void passCells(int j);
    void serialExternalLimits();
    void serialPortTotals();
    void applySources();
    int portAt(int axis, int i, int j, int k) const; // port on a boundary face, or -1

    struct Port {
        int i, j, k; PortDir dir; int ext;
        int64_t u = 0;       // own velocity, + into the box, 1e-9 m/s
        int64_t lastIn = 0;  // last substep's transfer, + into the box
    };
    struct External {
        int64_t head = 0, bed = 0, avail = 0, give = 0, net = 0, out = 0, total = 0, mOut[2] = { 0, 0 }, vel[2] = { 0, 0 };
        bool down = false;     // a Down port reads it
        bool part = false;     // (#5334) its bed is not at a layer's edge
        std::vector<int> rows; // rows of its ports (woken when it changes)
    };

    Config3 cfg;
    JobSystem* jobs = nullptr;
    int32_t cap = 0, tension = 0;
    std::vector<uint8_t> sol, sup;
    std::vector<int32_t> share;              // (#5334) per cell: its solid bottom share, um; empty until one is set
    int nShares = 0;                         // cells whose share is not 0
    int nPartBeds = 0;                       // externals whose bed is not at a layer's edge
    mutable uint64_t terrHash = 0;           // hash of sol and share, valid while terrOk
    mutable bool terrOk = false;
    std::vector<int32_t> f, fOut;            // fill; per cell sum of raw outgoing transfers (scratch)
    std::vector<int32_t> limRem;             // per limited cell: the rounding remainder its largest face also gives
    std::vector<uint8_t> limFace;            // ... and which face that is (0 W, 1 E, 2 S, 3 N, 4 down, 5 up) (scratch)
    std::vector<int64_t> qNum, qDen;         // (#6504) per cell: the share of its inflows it accepts (qDen 0: all) (scratch)
    std::vector<int32_t> cx, cy, cz;         // (#6504) per face: what the receiver refused of its transfer, um (scratch)
    std::vector<int> rowCutN;                // (#6504) per row: cells that refused water in its last substep
    std::vector<int64_t> rowCutUm;           // ... and how much, um (scratch)
    int64_t nCutCells = 0, nCutUm = 0;
    std::vector<int64_t> H, Hs;              // head and its static part (scratch, H kept for reads)
    std::vector<int32_t> ten;                // per cell: its suction limit this substep (depth-scaled, scratch)
    std::vector<int64_t> p[3];               // momentum
    std::vector<int64_t> pN[3];              // momentum after this substep's forces (scratch)
    std::vector<int32_t> tx, ty, tz;         // face transfers, um
    std::vector<int16_t> rx, ry, rz;         // (#5365) per face: what rounding its transfers has left over, 2^-15 um
    std::vector<uint8_t> rowRem;             // per row: one of them changed this substep (scratch)
    std::vector<int64_t> ax, ay, az;         // face forces, velocity change this substep (scratch)
    std::vector<int64_t> mx[3], my[3], mz[3]; // face momentum fluxes (scratch)
    std::vector<int32_t> portW, portE, portS, portN, portD; // port index per boundary face, -1 = wall
    std::vector<Port> ports;
    std::vector<External> exts;
    std::vector<int64_t> rowSpeed;           // per row: max of |v| + c and c * cflPermille / cflPressurePermille, um/s
    int64_t pressQ16 = 0;                    // cflPermille / cflPressurePermille, 16.16 fixed point (constructor)
    int64_t cflSpeed(int64_t cUmS, int64_t vUmS) const {  // a cell's CFL speed from its pressure wave c and |v|
        return std::max<int64_t>(cUmS + vUmS, (cUmS * pressQ16) >> 16);
    }
    // Sleep (exact): a row is awake when anything in it changed, crossed a face or felt a face force in the last
    // substep it was computed, or an edit, a source or an external touched it. A substep computes the awake rows and
    // the two rows on each side (the reach of one substep's stencil); a skipped row's state and scratch are what
    // recomputing them would give. Every term is a rounded multiple of dt, so a row found idle at substep length d
    // is idle at any length up to d; a longer substep computes it again (rowIdleDtUs).
    std::vector<uint8_t> rowAwake;
    std::vector<int64_t> rowIdleDtUs;
    // (#5813) see setBand. rowTopN: passCells' new tops (scratch: the rows run on the pool)
    std::vector<int> rowTop, rowTopN, rowHi, rowLo, bandLo, bandHi;
    std::vector<uint8_t> rowAll;
    std::vector<std::vector<int>> rowExts;   // per row: the externals of its ports
    void setBand(int j);
    int wetHi(int j) const;
    int lowestOpen(int j) const;
    std::vector<int> proc;                   // rows to compute this substep, ascending
    void wakeRow(int j) { rowAwake[j] = 1; dirtyRow(j); } // serial callers only (edits, port totals, sources)
    // (#4908) the hash caches: rowHash is valid for every row not in dirtyRows, hashMemo (the fold) while hashOk.
    // rowPorts: per row, its ports in port order. Serial callers only.
    void dirtyRow(int j) { if (!rowDirty[j]) { rowDirty[j] = 1; dirtyRows.push_back(j); } rowChg[j] = 1; hashOk = false; }
    std::vector<uint8_t> rowChg;             // (#4901) per row: marked since the last takeChangedRows
    uint64_t hashRow(int j) const;
    std::vector<std::vector<int>> rowPorts;
    mutable std::vector<uint64_t> rowHash;
    mutable std::vector<uint8_t> rowDirty;
    mutable std::vector<int> dirtyRows;
    mutable uint64_t hashMemo = 0;
    mutable bool hashOk = false;
    mutable int64_t hashWordsN = 0, hashRowsN = 0;
    struct Source { int64_t cell; int64_t rateMm3s; int64_t accMm3Us; };
    std::vector<Source> sources;
    Ledger3 led;
    int64_t nSub = 0, simUs = 0, curDtUs = 0;
};

// The seam: a 2D grid and a 3D box sharing one cell size. Box cell (i, j, *) sits over 2D column (ox + i, oy + j).
class Coupled {
public:
    Coupled(Grid& g2, Cells& c3, int ox, int oy);
    // (#4176, swe_carry.cpp) o's box with its ports as they are, over another grid: o's column (i, j) is g2's (i - x0, j - y0)
    Coupled(Grid& g2, Cells& c3, const Coupled& o, int x0, int y0);
    // Lateral ports: every open box cell on a side face of the box, joined to the 2D column outside it (when that
    // column is in the grid). Down ports: every open cell of layer 0, joined to the 2D column under it.
    void autoPorts(bool lateral, bool down);
    void setJobs(JobSystem* js) { g.setJobs(js); c.setJobs(js); }
    void substep(int64_t dtUs);       // readHeads, the grid's substep, then substepBox
    // (#5478) The 2D surfaces the ports push against, read before the grid's substep moves them: the same surfaces the
    // 2D faces of those columns push against in that substep. Every substepBox needs its own readHeads.
    void readHeads();
    // (#4176 n) the box's half of a substep, after the grid's (several boxes over one grid: Hybrid steps the grid once)
    void substepBox(int64_t dtUs);
    int step(int64_t dtUs);           // substeps of equal length within both CFL limits
    int64_t totalUm() const { return g.totalUm() + c.totalUm(); }
    int64_t massErrorUm() const { return g.massErrorUm() + c.massErrorUm(); }
    int64_t seamErrorUm() const { return g.ledger().seam + c.ledger().ports; } // 0: what one side lost the other got
    uint64_t stateHash() const;

private:
    Grid& g;
    Cells& c;
    int ox, oy;
    std::vector<int> extCol;          // per external: the 2D column index (j * nx + i)
    std::vector<int64_t> extHead;     // (#5478) per external: its column's surface as readHeads found it, um
    int externalFor(int i2, int j2);
};

} // namespace swe

#endif
