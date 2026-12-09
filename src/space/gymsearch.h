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
    double moveMix[(int)MoveKind::Count] = {};
    int fights = 0;
};

struct GymSearchConfig {
    std::string creature = "cave_scavenger";
    int generations = 10, pop = 0, fights = 32;
    uint32_t seed = 1;
    float maxSeconds = 90.0f;
    float botLevel = 1.0f;
    uint8_t rosterTiers = 0; // (#3246) bit per SparTier; 0: the single bot level
};

struct GymSearchResult {
    bool ok = false;
    double best[5] = {}, base[5] = {};
    GymScore baseTrain, baseHeld, bestTrain, bestHeld;
    double wallSeconds = 0;
    int generations = 0;
};

// Fitness for a single fight: attempts = sum(strikes[0..4]); if attempts==0 return -1.0.
//   dealt = (100 - clamp(botHealth,0,100))/100, taken = (hp0 - clamp(creatureHealth,0,hp0))/hp0
//   return 2.0*(winner==2) + 1.0*dealt - 0.5*taken + (winner==2 ? 0.5*(1 - seconds/maxSeconds) : 0.0) ; a timeout (winner==0) also -0.75
double GymSearch_FightFitness(const GymFight& f, float creatureHp0, float maxSeconds);

// Copy base spec; set weights from x = {mvLight,mvCircle,mvBack,mvHeavy,mvFeint}, each clamped to [0,3].
CreatureSpec GymSearch_WithWeights(const CreatureSpec& base, const double x[5]);

// Like Gym_RunAll: fill creatureHealth/walk/run from Animals_SpeciesStats when <=0; false if unknown.
bool GymSearch_Resolve(const GymConfig& in, GymConfig& out);

// (#3246) The train config (roster set 0) and the held-out config (roster set 1: the two styles never used in training)
// of a search; false if the creature is unknown.
bool GymSearch_Configs(const GymSearchConfig& cfg, GymConfig& train, GymConfig& held);

// Run `fights` gym fights; fitness and moveMix are means over fights, winRate = share with winner==2.
GymScore GymSearch_Evaluate(const CreatureSpec& spec, const GymConfig& resolved, int fights, uint32_t seed);

// Full CMA-ES search. log may be null.
GymSearchResult GymSearch_Run(const GymSearchConfig& cfg, FILE* log);

// Command-line entry point for --gym-search.
int GymSearch_Main(int argc, char** argv);

#endif
