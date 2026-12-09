#ifndef GYMARCHIVE_H
#define GYMARCHIVE_H

#include "gymsearch.h"
#include "creatures.h"

constexpr int kGymDims = 14;

struct GymGene { const char* name; double lo, hi, sigma; };

const GymGene& GymGene_Info(int i);

void GymGenes_FromSpec(const CreatureSpec& s, double g[kGymDims]);

CreatureSpec GymGenes_Apply(const CreatureSpec& base, const double g[kGymDims]);

struct GymDescriptor { double aggression = 0, evasion = 0; };

GymDescriptor GymMap_Descriptor(const double mix[(int)MoveKind::Count]);

constexpr double kGymAggrLo = 0.05, kGymAggrHi = 0.45, kGymEvasLo = 0.45, kGymEvasHi = 0.85; // the descriptor ranges the grid spans (GUESS: the 3000-eval first run saw aggression 0.10-0.42, evasion 0.50-0.81); values outside land in the edge bins

int GymMap_Cell(const GymDescriptor& d, int n); // bin(v, lo, hi) = min(n-1, (int)(clamp((v-lo)/(hi-lo), 0, 1) * n)); returns bin(aggression, kGymAggrLo, kGymAggrHi)*n + bin(evasion, kGymEvasLo, kGymEvasHi).

struct GymElite {
    bool filled = false;
    double fitness = -1e30;
    double genes[kGymDims] = {};
    GymDescriptor desc;
    GymScore single, group;
    double singleFit = 0, groupFit = 0, heldFit = 0, heldSingle = 0, heldGroup = 0;
    bool heldDone = false;
};

class GymArchive {
public:
    explicit GymArchive(int n = 5);
    int N() const;
    int Filled() const;   // n*n cells, row = aggression bin, column = evasion bin
    bool Insert(int cell, const GymElite& e); // false if cell out of range or e.fitness <= the stored fitness of a filled cell; else stores e with filled=true, returns true
    const GymElite& At(int cell) const;
    GymElite& Mut(int cell);
    std::vector<int> FilledCells() const; // ascending
    bool Write(const char* path, const std::string& header) const;
private:
    int n_;
    std::vector<GymElite> cells_;
};

struct GymMapResult { bool ok = false; GymArchive archive; GymElite base; int evals = 0, rejected = 0; double wallSeconds = 0; };
GymMapResult GymMap_Run(const GymSearchConfig& cfg, FILE* log); // MAP-Elites over the 13 genes; cfg.mapEvals evaluations

#endif // GYMARCHIVE_H
