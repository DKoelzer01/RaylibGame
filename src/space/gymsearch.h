#ifndef GYMSEARCH_H
#define GYMSEARCH_H

// Stage A weight search of the Scavenger move picker with CMA-ES.
// Runs gym fights with varying move weights to find optimal weights for a creature species.

#include "spar.h"
#include "cmaes.h"

#include <cstdio>
#include <string>
#include <vector>

struct GymScore {
    double fitness = 0, winRate = 0, meanSeconds = 0;
    double dealt = 0, timeoutRate = 0, passiveRate = 0; // means over fights; dealt = mean (100-clamp(botHealth,0,100))/100
    double dps = 0; // sum of dealt / sum of seconds: the share of the bot's health removed per second
    double moveMix[(int)MoveKind::Count] = {};
    int fights = 0;
};

struct GymBands {
    double pressureLo = 0.20, pressureHi = 0.40;  // share of the bot's health removed per fight (D2)
    double dpsLo = 0.010, dpsHi = 0.040, dpsWeight = 1.0; // GUESS: creature damage per second (share of the bot's health); the single band's 20-40% in 12-30 s is 0.007-0.033
    double secondsLo = 12.0, secondsHi = 30.0;    // fight length (D2)
    double winMax = 0.10;                         // creature win-rate ceiling, lone Scavenger (D2)
    double winMin = 0.0;  // creature win-rate floor (0: none; the group band, D2)
    double shareFloor = 0.08, shareCeil = 0.45;   // each move's share of picks (GUESS)
    double passiveWeight = 2.0, timeoutWeight = 1.0, limitPenalty = 0.25; // GUESS
};
struct GymAggregate {   // what the fights of one candidate add up to
    double dealt = 0, seconds = 0, winRate = 0, timeoutRate = 0, passiveRate = 0; // means over fights
    double dps = -1; // < 0: not measured, the dps term is skipped
    double mix[(int)MoveKind::Count] = {};   // share of picks per move
    bool has[(int)MoveKind::Count] = { false, true, true, true, true, true }; // moves the species has
};
// Band score, 1.0 = every band met. 1 - sum of penalties; each penalty grows linearly with the distance outside its band:
//  dealt vs [pressureLo,pressureHi] scaled by the band width; seconds vs [secondsLo,secondsHi] by its width;
//  winRate above winMax: (winRate-winMax)/winMax; + timeoutWeight*timeoutRate + passiveWeight*passiveRate;
//  variety (skipped when the sum of mix[1..5] over has[] moves is 0): t = that sum; for each has[] move k in 1..5, s=mix[k]/t:
//  s<shareFloor adds (shareFloor-s)/shareFloor; s>shareCeil adds (s-shareCeil)/(1-shareCeil). Approach (0) is ignored.
double GymSearch_BandScore(const GymAggregate& a, const GymBands& b);
// limitPenalty per weight of x[5] on a search limit: x[0] <= 0 or x[i>=1] <= 0.05 (the floors of GymSearch_WithWeights), or any x >= 3.0 (1e-9 tolerance).
double GymSearch_LimitPenalty(const double x[5], const GymBands& b);
GymBands GymSearch_GroupBands();

struct GymSearchConfig {
    std::string creature = "cave_scavenger";
    int generations = 10, pop = 0, fights = 32;
    uint32_t seed = 1;
    float maxSeconds = 90.0f;
    float botLevel = 1.0f;
    uint8_t rosterTiers = 0; // (#3246) bit per SparTier; 0: the single bot level
    bool group = false; // 3 v 1 (the group bands: a creature win of 25-40% vs the Mid tier)
    int mapEvals = 0; int grid = 5; int mapMode = 2; float worstWeight = 0.5f; std::string archiveOut; // (#3251) mapEvals>0: MAP-Elites; mapMode 0 single, 1 group, 2 joint
};

struct GymSearchResult {
    bool ok = false;
    double best[5] = {}, base[5] = {};
    GymScore baseTrain, baseHeld, bestTrain, bestHeld;
    double bestLimitPenalty = 0;
    double wallSeconds = 0;
    int generations = 0;
};

// One fight's band score (a diagnostic): -1.0 when no strike was attempted (sum of strikes[0..4] is 0); else GymSearch_BandScore of a one-fight GymAggregate with dealt=(100-clamp(botHealth,0,100))/100, seconds=f.seconds, winRate=(winner==2), timeoutRate=(winner==0), passiveRate=0, mix all 0 (so no variety term), default GymBands. creatureHp0 and maxSeconds are unused ((void) them).
double GymSearch_FightFitness(const GymFight& f, float creatureHp0, float maxSeconds);

// Copy base spec; clamp x = {mvLight,mvCircle,mvBack,mvHeavy,mvFeint} to [floor,3], normalise so the five sum to the base's
// sum (shares are searched, not raw weights).
CreatureSpec GymSearch_WithWeights(const CreatureSpec& base, const double x[5]);

// Like Gym_RunAll: fill creatureHealth/walk/run from Animals_SpeciesStats when <=0; false if unknown.
bool GymSearch_Resolve(const GymConfig& in, GymConfig& out);

// (#3246) The train config (roster set 0) and the held-out config (roster set 1: the two styles never used in training)
// of a search; false if the creature is unknown.
bool GymSearch_Configs(const GymSearchConfig& cfg, GymConfig& train, GymConfig& held);

// Run `fights` gym fights; fitness and moveMix are means over fights, winRate = share with winner==2.
GymScore GymSearch_Evaluate(const CreatureSpec& spec, const GymConfig& resolved, int fights, uint32_t seed, const GymBands& bands = GymBands{});

struct GymRosterScore {
    GymScore all;
    double style[(int)SparStyle::Count] = {};
    int styleFights[(int)SparStyle::Count] = {};
    double mean = 0, worst = 0, fitness = 0;
};

// The band score of each style's fights (the aggregate of that style's fights, as GymSearch_Evaluate scores a run);
// mean = mean over the styles that had fights; worst = the smallest of them; fitness = mean - worstWeight * (mean - worst).
// With no roster (every fight style -1) there is one bucket: mean = worst = all.fitness.
GymRosterScore GymSearch_EvaluateRoster(const CreatureSpec& spec, const GymConfig& resolved, int fights, uint32_t seed, const GymBands& bands, double worstWeight);

// The pure part: n values with counts; styles with count 0 are skipped (all skipped: mean = worst = fitness = 0).
// Writes mean and worst, returns fitness as above.
double GymSearch_RosterCombine(const double style[], const int count[], int n, double worstWeight, double& mean, double& worst);

// Full CMA-ES search. log may be null.
GymSearchResult GymSearch_Run(const GymSearchConfig& cfg, FILE* log);

// (#3251) The mapMode a --gym-map-mode flag names: 0 single, 1 group, 2 joint; -1 for null or any other name.
int GymSearch_ParseMapMode(const char* s);

// Command-line entry point for --gym-search.
int GymSearch_Main(int argc, char** argv);

#endif
