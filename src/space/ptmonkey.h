#pragma once
#include <random>
#include "ptpolicy.h"

// (#4182) Monkey bot: seeded weighted-random playtester policy for soak runs. The sequence
// depends only on the seed and the Next call count (plus the inventory for the "craft planks 2"
// line, via PtPolicy_Resolve), so the same seed gives the same sequence. Next always returns
// true: the run ends on its turn budget.
class PtPolicy_Monkey : public PtPolicy {
public:
    explicit PtPolicy_Monkey(int seed);
    const char* Name() const override { return "monkey"; }
    bool Next(const PtObs& obs, PtAction& out) override;
    int seed = 0;
    int calls = 0; // Next calls so far
private:
    std::mt19937 rng;
};
