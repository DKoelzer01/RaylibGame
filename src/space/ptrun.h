#pragma once
#include <string>
#include <vector>
#include "dvec3.h"
#include "ptpolicy.h"
#include "ptobserve.h"
#include "ptaction.h"
#include "ptstall.h"
#include "ptreport.h"

class Scene;

// (#3099) One AI playtester run: the policy, the turn budget and where the report goes.
struct PtRunConfig {
    int maxTurns = 120;
    int goalTier = 1;
    int maxStalls = 4;   // the run ends "stalls" at this many; a soak raises it (#4182)
    std::string outDir;
    DVec3 home{};        // home base, body-local metres (the body's frame), never world space
    std::string commit;
    std::string model;      // the model name for the report ("" = none)
    int seed = 0;
};

// Starts a run; the policy is borrowed, not owned.
void PtRun_Begin(PtPolicy* policy, const PtRunConfig& cfg);

// Every frame; true once the run ended. log.verdict: "PASS" (obs.tier >= goalTier),
// "turn_budget", "policy_done".
bool PtRun_Step(Scene& s, PtRunLog& log);

int PtRun_TasksDone(const std::vector<PtTask>& t);
// Sum of the integers before '/' in each progress ("3/8" -> 3, "" -> 0).
int PtRun_TaskProgress(const std::vector<PtTask>& t);

// "T3 gather tree 5 -> ok +5 (9 s)"; a failed action: "T3 mine clay 4 -> need_tool (0 s)".
// b is appended when not empty, n only when != 1.
std::string PtRun_ResultLine(int turn, const PtAction& a, const PtResult& r);

// (#3099) true when rule is non-empty and differs from the previous turn's rule, so a stall that holds for several
// turns is recorded once; lastRule becomes rule.
bool PtRun_NewStall(const std::string& rule, std::string& lastRule);

// Each done task whose text without a trailing " (K/D)" progress suffix is not yet an ms[].task is appended.
void PtRun_Milestones(const std::vector<PtTask>& tasks, int tier, int turn, double gameMin,
                      std::vector<PtMilestone>& ms);

// A task's text without one trailing " (K/D)" progress suffix: "Chop a tree (2/2)" -> "Chop a tree".
std::string PtRun_TaskKey(const std::string& text);

// Logs prevTasks as done at prevTier, then appends a "TIER CLOSED" milestone for prevTier if none is there yet.
void PtRun_CloseTier(const std::vector<PtTask>& prevTasks, int prevTier, int turn, double gameMin,
                     std::vector<PtMilestone>& ms);

// Fills each milestone's turnsSpent and failedActions from the turns since the previous milestone.
void PtRun_MilestoneStats(std::vector<PtMilestone>& ms, const std::vector<PtTurnLog>& turns);
