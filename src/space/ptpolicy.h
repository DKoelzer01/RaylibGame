#pragma once
#include <string>
#include <vector>
#include "ptparse.h"
#include "ptaction.h"
#include "ptobserve.h"
// (#3099) A playtester policy: picks the next action from the observation.
struct PtPolicy {
    virtual ~PtPolicy() = default;
    virtual const char* Name() const = 0;
    // The next action; false when the policy has nothing left (the run ends "policy_done").
    virtual bool Next(const PtObs& obs, PtAction& out) = 0;
    // The result of the action Next gave last.
    virtual void Result(const PtResult& r) { (void)r; }
};
// The scripted tier-0 walkthrough, one PtParse_Action line each.
const std::vector<std::string>& PtPolicy_Tier0Script();
// "craft planks" or "craft planks N": N is the count after "craft planks " (1 when the line has no count); the planks
// come from the first inventory entry "<species>_log K" with K >= N, else the one with the largest K >= 1 (ties: the
// first), so the logs really cover the crafts ("craft birch_planks N"; "" when no log has K >= 1). Every other line
// is returned unchanged.
std::string PtPolicy_Resolve(const std::string& line, const std::vector<std::string>& inventory);
// (#3099) assist 2: the scripted action for the first open task; tier 0 only. "" unless obs.tier == 0.
std::string PtPolicy_Tip(const PtObs& obs);
// Walks the script in order; a failed action is retried once, then skipped. Next is false at obs.tier >= 1 or the end.
class PtPolicy_Scripted : public PtPolicy {
public:
    const char* Name() const override { return "scripted"; }
    bool Next(const PtObs& obs, PtAction& out) override;
    void Result(const PtResult& r) override { lastFailed = !r.ok; }
    size_t index = 0;
    bool retried = false, lastFailed = false;
};
