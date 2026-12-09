#include "gymarchive.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <random>

namespace {

struct MapContext {
    const CreatureSpec* spec;
    int grid;
    int fights;
    int mode;
    double worstWeight;
    uint32_t trainSeed;
    uint32_t heldSeed;
    GymConfig sTrain, sHeld, gTrain, gHeld;
};

GymElite EvaluateMap(const MapContext& ctx, const double genes[kGymDims]) {
    GymElite e;
    for (int i = 0; i < kGymDims; ++i) e.genes[i] = genes[i];

    const CreatureSpec spec = GymGenes_Apply(*ctx.spec, genes);
    double singleFit = 0.0;
    double groupFit = 0.0;

    if (ctx.mode != 1) {
        // Training always scores on the train configs; the held-out ones are only used by FillHeld.
        const GymConfig& cfg = ctx.sTrain;
        const uint32_t seed = ctx.trainSeed;
        GymRosterScore rs = GymSearch_EvaluateRoster(spec, cfg, ctx.fights, seed, GymBands{}, ctx.worstWeight);
        e.single = rs.all;
        singleFit = rs.fitness;
    }

    if (ctx.mode != 0) {
        const GymConfig& cfg = ctx.gTrain;
        const uint32_t seed = ctx.trainSeed;
        GymRosterScore rs = GymSearch_EvaluateRoster(spec, cfg, ctx.fights, seed, GymSearch_GroupBands(), ctx.worstWeight);
        e.group = rs.all;
        groupFit = rs.fitness;
    }

    if (ctx.mode == 0) e.fitness = singleFit;
    else if (ctx.mode == 1) e.fitness = groupFit;
    else e.fitness = 0.5 * (singleFit + groupFit);

    e.singleFit = singleFit;
    e.groupFit = groupFit;

    const GymScore& descriptorScore = ctx.mode == 1 ? e.group : e.single;
    e.desc = GymMap_Descriptor(descriptorScore.moveMix);
    return e;
}

void FillHeld(MapContext& ctx, GymArchive& archive) {
    for (int cell : archive.FilledCells()) {
        GymElite& e = archive.Mut(cell);
        const CreatureSpec spec = GymGenes_Apply(*ctx.spec, e.genes);

        double heldSingle = 0.0;
        double heldGroup = 0.0;
        if (ctx.mode != 1) {
            GymRosterScore rs = GymSearch_EvaluateRoster(spec, ctx.sHeld, ctx.fights, ctx.heldSeed, GymBands{}, ctx.worstWeight);
            heldSingle = rs.fitness;
        }
        if (ctx.mode != 0) {
            GymRosterScore rs = GymSearch_EvaluateRoster(spec, ctx.gHeld, ctx.fights, ctx.heldSeed, GymSearch_GroupBands(), ctx.worstWeight);
            heldGroup = rs.fitness;
        }

        if (ctx.mode == 0) e.heldFit = heldSingle;
        else if (ctx.mode == 1) e.heldFit = heldGroup;
        else e.heldFit = 0.5 * (heldSingle + heldGroup);

        e.heldSingle = heldSingle;
        e.heldGroup = heldGroup;
        e.heldDone = true;
    }
}

} // namespace

GymMapResult GymMap_Run(const GymSearchConfig& cfg, FILE* log) {
    auto t0 = std::chrono::steady_clock::now();
    GymMapResult result;

    const CreatureSpec* spec = Creature_Spec(cfg.creature);
    if (!spec) return result;

    const int grid = std::max(2, cfg.grid);
    const int n = grid * grid;

    MapContext ctx;
    ctx.spec = spec;
    ctx.grid = grid;
    ctx.fights = cfg.fights;
    ctx.mode = cfg.mapMode;
    ctx.worstWeight = cfg.worstWeight;
    ctx.trainSeed = cfg.seed;
    ctx.heldSeed = cfg.seed * 2246822519u + 0x9E3779B1u;

    GymSearchConfig sc = cfg;
    sc.group = false;
    if (sc.rosterTiers == 0) sc.rosterTiers = 4;
    if (!GymSearch_Configs(sc, ctx.sTrain, ctx.sHeld)) return result;

    GymSearchConfig gc = cfg;
    gc.group = true;
    gc.rosterTiers = 0;
    if (!GymSearch_Configs(gc, ctx.gTrain, ctx.gHeld)) return result;

    result.archive = GymArchive(grid);

    double genes0[kGymDims];
    GymGenes_FromSpec(*spec, genes0);

    GymElite base = EvaluateMap(ctx, genes0);
    result.base = base;

    double basePenalty = GymSearch_LimitPenalty(genes0, GymBands{});
    if (basePenalty <= 0.0) {
        int cell = GymMap_Cell(base.desc, grid);
        result.archive.Insert(cell, base);
    }

    std::mt19937 rng(cfg.seed ^ 0xA5F00Du);
    std::normal_distribution<double> dist(0.0, 1.0);

    const int explore = std::max(4, cfg.mapEvals / 4);
    const int logEvery = std::max(1, cfg.mapEvals / 10);
    double bestFitness = base.fitness;

    int evaluated = 1; // the base is the first evaluation
    for (int attempt = 1; evaluated < cfg.mapEvals && attempt < cfg.mapEvals * 20; ++attempt) {
        double child[kGymDims];

        if (evaluated <= explore || result.archive.Filled() == 0) {
            for (int g = 0; g < kGymDims; ++g) {
                child[g] = genes0[g] + 2.0 * GymGene_Info(g).sigma * dist(rng);
                child[g] = std::clamp(child[g], GymGene_Info(g).lo, GymGene_Info(g).hi);
            }
        } else {
            std::vector<int> filled = result.archive.FilledCells();
            int idx = (int)(rng() % filled.size());
            const GymElite& parent = result.archive.At(filled[idx]);
            for (int g = 0; g < kGymDims; ++g) {
                child[g] = parent.genes[g] + GymGene_Info(g).sigma * dist(rng);
                child[g] = std::clamp(child[g], GymGene_Info(g).lo, GymGene_Info(g).hi);
            }
        }

        double pen = GymSearch_LimitPenalty(child, GymBands{});
        if (pen > 0.0) {
            ++result.rejected;
            continue;
        }

        GymElite e = EvaluateMap(ctx, child);
        int cell = GymMap_Cell(e.desc, grid);
        result.archive.Insert(cell, e);
        ++evaluated;

        if (e.fitness > bestFitness) bestFitness = e.fitness;

        if (log && (evaluated % logEvery == 0)) {
            fprintf(log, "gym-map evals %d filled %d/%d best %.4f\n",
                    evaluated, result.archive.Filled(), n, bestFitness);
        }
    }

    FillHeld(ctx, result.archive);

    auto t1 = std::chrono::steady_clock::now();
    result.wallSeconds = std::chrono::duration<double>(t1 - t0).count();
    result.ok = true;
    result.evals = evaluated;

    return result;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(GymMap, Deterministic) {
    GymSearchConfig cfg;
    cfg.creature = "cave_scavenger";
    cfg.seed = 5;
    cfg.fights = 2;
    cfg.maxSeconds = 20.0f;
    cfg.mapEvals = 6;
    cfg.grid = 3;
    cfg.mapMode = 0;

    GymMapResult a = GymMap_Run(cfg, nullptr);
    ASSERT_TRUE(a.ok);
    GymMapResult b = GymMap_Run(cfg, nullptr);
    ASSERT_TRUE(b.ok);

    EXPECT_EQ(a.archive.Filled(), b.archive.Filled());
    for (int cell : a.archive.FilledCells()) {
        EXPECT_EQ(a.archive.At(cell).fitness, b.archive.At(cell).fitness);
        for (int g = 0; g < kGymDims; ++g) {
            EXPECT_EQ(a.archive.At(cell).genes[g], b.archive.At(cell).genes[g]);
        }
    }
}

TEST(GymMap, InsertBest) {
    GymSearchConfig cfg;
    cfg.creature = "cave_scavenger";
    cfg.seed = 5;
    cfg.fights = 2;
    cfg.maxSeconds = 20.0f;
    cfg.mapEvals = 6;
    cfg.grid = 3;
    cfg.mapMode = 0;

    GymMapResult r = GymMap_Run(cfg, nullptr);
    ASSERT_TRUE(r.ok);

    for (int cell : r.archive.FilledCells()) {
        const GymElite& e = r.archive.At(cell);
        EXPECT_EQ(GymMap_Cell(e.desc, cfg.grid), cell);
        EXPECT_LE(e.fitness, 1.0);
    }
}

TEST(GymMap, NoLimitRows) {
    GymSearchConfig cfg;
    cfg.creature = "cave_scavenger";
    cfg.seed = 5;
    cfg.fights = 2;
    cfg.maxSeconds = 20.0f;
    cfg.mapEvals = 6;
    cfg.grid = 3;
    cfg.mapMode = 0;

    GymMapResult r = GymMap_Run(cfg, nullptr);
    ASSERT_TRUE(r.ok);

    for (int cell : r.archive.FilledCells()) {
        const GymElite& e = r.archive.At(cell);
        EXPECT_EQ(GymSearch_LimitPenalty(e.genes, GymBands{}), 0.0);
    }
}

TEST(GymMap, JointModeRuns) {
    GymSearchConfig cfg;
    cfg.creature = "cave_scavenger";
    cfg.seed = 5;
    cfg.fights = 2;
    cfg.maxSeconds = 20.0f;
    cfg.mapEvals = 3;
    cfg.grid = 3;
    cfg.mapMode = 2;

    GymMapResult r = GymMap_Run(cfg, nullptr);
    ASSERT_TRUE(r.ok);

    bool anyGroupFit = false;
    for (int cell : r.archive.FilledCells()) {
        const GymElite& e = r.archive.At(cell);
        EXPECT_FALSE(std::isnan(e.fitness));
        EXPECT_FALSE(std::isnan(e.groupFit));
        if (e.groupFit != 0.0) anyGroupFit = true;
    }
    EXPECT_TRUE(anyGroupFit);
}

TEST(GymMap, UnknownCreature) {
    GymSearchConfig cfg;
    cfg.creature = "no_such_creature";
    EXPECT_FALSE(GymMap_Run(cfg, nullptr).ok);
}

TEST(GymMap, BaseIsTrainScore) {
    GymSearchConfig cfg;
    cfg.creature = "cave_scavenger";
    cfg.seed = 5;
    cfg.fights = 2;
    cfg.maxSeconds = 20.0f;
    cfg.mapEvals = 1;
    cfg.grid = 3;
    cfg.mapMode = 2;

    GymMapResult r = GymMap_Run(cfg, nullptr);
    ASSERT_TRUE(r.ok);

    // The train configs the way GymMap_Run builds them.
    GymSearchConfig sc = cfg;
    sc.group = false;
    sc.rosterTiers = 4;
    GymConfig sT, sH;
    ASSERT_TRUE(GymSearch_Configs(sc, sT, sH));

    GymSearchConfig gc = cfg;
    gc.group = true;
    gc.rosterTiers = 0;
    GymConfig gT, gH;
    ASSERT_TRUE(GymSearch_Configs(gc, gT, gH));

    // The base is scored on the species row: GymGenes_Apply of its own genes is that row up to a float round trip.
    const CreatureSpec* sp = Creature_Spec("cave_scavenger");
    ASSERT_NE(sp, nullptr);

    EXPECT_EQ(r.base.singleFit, GymSearch_EvaluateRoster(*sp, sT, cfg.fights, cfg.seed, GymBands{}, cfg.worstWeight).fitness);
    EXPECT_EQ(r.base.groupFit, GymSearch_EvaluateRoster(*sp, gT, cfg.fights, cfg.seed, GymSearch_GroupBands(), cfg.worstWeight).fitness);
}
#endif
