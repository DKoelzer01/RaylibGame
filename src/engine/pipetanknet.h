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

#endif // PIPETANKNET_H
