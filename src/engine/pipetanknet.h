#ifndef PIPETANKNET_H
#define PIPETANKNET_H

// (#3682, option A) One tank per pipe network: one fluid kind, an integer amount and a capacity in millilitres; pumps and
// buckets exchange whole millilitres in the same tick; only generated sources are infinite; mixed fluids are refused at
// build time. Deterministic; pure integer.
//
// Units: ml (1 L = 1000 ml; 1 bucket = 1 m^3 = 1000 L).

#include <cstdint>
#include <string>
#include <vector>

#include "conduit.h"
#include "pipetank.h"

constexpr int64_t kPipeTankCellMl = 1000; // ml per 1x1 cell (1 L)

struct PipeTankNetwork {
    std::vector<int64_t> runIds; // member ids, ascending: run ids, or cell keys (PipeTankNet_CellKey)
    PipeTank tank;               // capacity = sum of its members' capacities
    int64_t residue = 0;     // the exchange remainder, 1/255 ml (below); part of the network's content
};

// ceil(length_slots/8) * size * size * kPipeTankCellMl (#3682 formula)
int64_t PipeTankNet_RunCapacityMl(const ConduitRun& run);

// one network per connected component of `runs`; < 2 points ignored
std::vector<PipeTankNetwork> PipeTankNet_Build(const std::vector<ConduitRun>& runs);

// The game's water pipes are cells (PartType::Pipe), so the game builds networks from cells (#3682, board 4199 decision 5):
// one network per set of face-joined pipe cells, kPipeTankCellMl each, no size cap, ascending lowest key. A key orders
// cells by x, y, z; each coordinate must lie inside +-1000000. Repeated cells count once.
int64_t PipeTankNet_CellKey(CInt3 cell);
std::vector<PipeTankNetwork> PipeTankNet_BuildCells(const std::vector<CInt3>& cells);

// PipeTank_MixOk(net.fluid, fluid); false refuses the placement joining `fluid` into this network
bool PipeTankNet_JoinOk(const PipeTank& net, int fluid);

// World fill units <-> network ml (#3682, Water lane decision 1): a whole cell holds 255 fill units and, at the
// default 0.25 m cell, 15625 ml. Pure integer; the per-network residue keeps the remainder (1/255 ml units).
constexpr int64_t kPipeTankFillUnitsPerCell = 255;
constexpr int64_t kPipeTankCellUnitMl = 15625;

// Decision 1: whole world fill units per tick -> credited ml and kept remainder.
int64_t PipeTankNet_IntakeCreditMl(int64_t units);   // units * kPipeTankCellUnitMl / kPipeTankFillUnitsPerCell
int64_t PipeTankNet_IntakeRemainder(int64_t units);  // units * kPipeTankCellUnitMl % kPipeTankFillUnitsPerCell

// Decision 2: whole units an outlet can pour = floor((amount * 255 + residue) / 15625); the caller bounds it by
// the outlet's free capacity. Pure.
int64_t PipeTankNet_PourUnits(const PipeTank& tank, int64_t residue);

// Decision 1 (#3682): credit world fill units; `residue` (int64&, 1/255 ml, >= 0) keeps the remainder.
// Decision 6: an empty tank takes `fluid`; mixed kind credits 0.
int64_t PipeTankNet_ApplyIntake(PipeTank& tank, int fluid, int64_t& residue, int64_t units);

// Decision 2 (#3682): pour `units` out, debiting amount * 255 + residue exactly; pour then intake of the same
// units restores both. Returns ml debited.
int64_t PipeTankNet_ApplyPour(PipeTank& tank, int64_t& residue, int64_t units);

// One tick's exchange inputs for one network (#3682 decisions 1-2): each vector is in part-index order.
struct PipeTankNetTick {
    std::vector<int64_t> pumpUnits;   // decision 1: world fill units each pump on this network intakes
    std::vector<int64_t> outletUnits; // decision 2: whole units each outlet pours
    std::vector<int64_t> drawMl;      // machine draws (sinks), ml each; not a ledger cause
};

// Runs the tick in the fixed order: every pump intake, then every outlet pour, then every machine draw.
// ledger->pumped += ml the pump intakes credited (#1885 cause "pumped"); pours and draws are not ledger
// causes. Returns the ml the pump intakes credited.
int64_t PipeTankNet_ExchangeTick(PipeTank& tank, int fluid, int64_t& residue, const PipeTankNetTick& tick, PipeTankLedger* ledger = nullptr);

// One 0.5 s pass of a network through its tank (#3682): intake, pours and draws as whole numbers, so the world fill units
// taken equal the units poured + the litres drawn + what the tank keeps, exactly. Water only (kind 0).
// Draws: tanks take whole litres, split by room, from their share (by sink count; all of it without outlets). Pours: every
// whole fill unit left, split evenly, the first outlets one more. The tank keeps the rest (under a litre per tank plus a
// unit). Capacity does not limit a pass's throughput.
struct PipeTankPass {
    std::vector<int> drawLitres;      // one per room
    std::vector<int64_t> outletUnits; // one per outlet
};
PipeTankPass PipeTankNet_RunPass(PipeTank& tank, int64_t& residue, int64_t intakeUnits, const std::vector<int>& roomLitres,
                                 int outlets, PipeTankLedger* ledger = nullptr);
// Fill units still wanted to top up tanks alone (no outlets): the room, less what the tank already holds, rounded up.
int64_t PipeTankNet_UnitsForRoom(const PipeTank& tank, int64_t residue, int64_t roomLitres);

// Rebuild after a layout change: each old network's fluid and amount carry to the new networks holding its members; one
// spanning several splits by member-count weights (PipeTank_Split, destinations ascending), zero drift. Capacities
// recompute from the members; merged amounts sum; an old network with all members removed carries nothing. The caller must
// have asked PipeTankNet_PlaceOk (cells: PipeTankNet_PlaceCellOk) before a placement that merges networks.
// refusedJoins (nullable) counts merges refused for differing fluids: a safety net, never expected non-zero.
std::vector<PipeTankNetwork> PipeTankNet_Rebuild(const std::vector<PipeTankNetwork>& old, const std::vector<ConduitRun>& runs, int* refusedJoins = nullptr);
// Residue: a split gives all of it to the part that gets the amount's remainder; a merge sums it and carries whole ml
// while there is room. A drained network (amount and residue 0) has no kind here (decision 6).

// Rebuild for cell networks: `cells` is the whole new set of pipe cells.
std::vector<PipeTankNetwork> PipeTankNet_RebuildCells(const std::vector<PipeTankNetwork>& old, const std::vector<CInt3>& cells, int* refusedJoins = nullptr);

// false when a pipe cell placed at `cell` would join networks holding different fluids.
bool PipeTankNet_PlaceCellOk(const std::vector<PipeTankNetwork>& nets, CInt3 cell);

// Placement refusal: false when adding `candidate` (an id unused in `runs`) would join networks holding different fluids.
bool PipeTankNet_PlaceOk(const std::vector<PipeTankNetwork>& nets, const std::vector<ConduitRun>& runs, const ConduitRun& candidate);

// Save lines, one per network with content: "pipetank <minId> <fluid> <amountMl> <residue>\n". No save file
// writes or reads them yet.
std::string PipeTankNet_SaveLines(const std::vector<PipeTankNetwork>& nets);
// Adds a saved line's content to the network holding that member id (nets as built from the loaded runs or cells). False, nets
// unchanged: not a pipetank line, bad values, no such member, or a network that already has content. Amounts over
// capacity (a shrunk network) are kept.
bool PipeTankNet_LoadLine(std::vector<PipeTankNetwork>& nets, const char* line);

#endif // PIPETANKNET_H
