#ifndef PIPETANKNET_H
#define PIPETANKNET_H

// (#3682, option A) One tank per pipe network: one fluid kind, an integer amount and a capacity in millilitres; pumps and
// buckets exchange whole millilitres in the same tick; only generated sources are infinite; mixed fluids are refused at
// build time. Deterministic; pure integer.
//
// Units: ml (1 L = 1000 ml; 1 bucket = 1 m^3 = 1000 L).

#include <cstdint>
#include <vector>

#include "conduit.h"
#include "pipetank.h"

constexpr int64_t kPipeTankCellMl = 1000; // ml per 1x1 cell (1 L)

struct PipeTankNetwork {
    std::vector<int> runIds; // ascending
    PipeTank tank;           // capacity = sum of its runs' capacities
};

// ceil(length_slots/8) * size * size * kPipeTankCellMl (#3682 formula)
int64_t PipeTankNet_RunCapacityMl(const ConduitRun& run);

// one network per connected component of `runs`; < 2 points ignored
std::vector<PipeTankNetwork> PipeTankNet_Build(const std::vector<ConduitRun>& runs);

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

// Rebuild after a layout change: each old network's fluid and amount carry to the new networks holding its runs; one
// spanning several splits by run-count weights (PipeTank_Split, destinations ascending), zero drift. Capacities
// recompute from the runs; merged amounts sum (PipeTank_Join); an old network with all runs removed carries
// nothing. The caller must have enforced PipeTankNet_JoinOk before merging: differing fluids never reach here.
// refusedJoins (nullable) counts merges PipeTank_Join refused: a safety net, never expected non-zero.
std::vector<PipeTankNetwork> PipeTankNet_Rebuild(const std::vector<PipeTankNetwork>& old, const std::vector<ConduitRun>& runs, int* refusedJoins = nullptr);

#endif // PIPETANKNET_H
