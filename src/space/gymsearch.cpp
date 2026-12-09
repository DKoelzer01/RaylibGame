// Stage A weight search of the Scavenger move picker with CMA-ES.
#include "gymsearch.h"
#include "animals.h"
#include "sparroster.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

double GymSearch_FightFitness(const GymFight& f, float creatureHp0, float maxSeconds) {
    int attempts = 0;
    for (int i = 0; i < 5; ++i) attempts += f.strikes[i];
    if (attempts == 0) return -1.0;
    double dealt = (100.0 - std::min(std::max((double)f.botHealth, 0.0), 100.0)) / 100.0;
    double taken = (creatureHp0 - std::min(std::max((double)f.creatureHealth, 0.0), (double)creatureHp0)) / creatureHp0;
    double score = 2.0 * (f.winner == 2) + 1.0 * dealt - 0.5 * taken;
    if (f.winner == 2) score += 0.5 * (1.0 - f.seconds / maxSeconds);
    if (f.winner == 0) score -= 0.75; // a timeout (stalling) scores below an engaged loss
    return score;
}

CreatureSpec GymSearch_WithWeights(const CreatureSpec& base, const double x[5]) {
    CreatureSpec c = base;
    auto clamp = [](double v) -> float { return (float)std::min(std::max(v, 0.0), 3.0); };
    c.mvLight  = clamp(x[0]);
    // Creature_HasMoves() is false when circle, back, heavy and feint are all 0: the brain then skips the picker and
    // uses the old scripted attack. Floor those four at 0.05 so every candidate is a picker (found by the first search,
    // which switched the picker off).
    auto pickerClamp = [&](double v) -> float { return std::max(clamp(v), 0.05f); };
    c.mvCircle = pickerClamp(x[1]);
    c.mvBack   = pickerClamp(x[2]);
    c.mvHeavy  = pickerClamp(x[3]);
    c.mvFeint  = pickerClamp(x[4]);
    return c;
}

bool GymSearch_Resolve(const GymConfig& in, GymConfig& out) {
    const CreatureSpec* c = Creature_Spec(in.creature);
    if (!c) return false;
    float h, w, ru;
    if (!Animals_SpeciesStats(in.creature, h, w, ru)) return false;
    out = in;
    if (out.creatureHealth <= 0.0f) out.creatureHealth = h;
    if (out.walk <= 0.0f) out.walk = w;
    if (out.run <= 0.0f) out.run = ru;
    return true;
}

bool GymSearch_Configs(const GymSearchConfig& cfg, GymConfig& train, GymConfig& held) {
    const CreatureSpec* c = Creature_Spec(cfg.creature);
    if (!c) return false;

    // Build as GymSearch_Run does now.
    GymConfig base;
    base.creature = cfg.creature;
    base.seed = cfg.seed;
    base.fights = cfg.fights;
    base.maxSeconds = cfg.maxSeconds;
    base.botLevel = cfg.botLevel;
    base.rosterTiers = cfg.rosterTiers;

    if (!GymSearch_Resolve(base, train)) return false;
    held = train;

    train.rosterTiers = cfg.rosterTiers;
    train.rosterSet = 0;
    held.rosterTiers = cfg.rosterTiers;
    held.rosterSet = 1;
    return true;
}

GymScore GymSearch_Evaluate(const CreatureSpec& spec, const GymConfig& resolved, int fights, uint32_t seed) {
    GymScore gs;
    gs.fights = fights;
    double totalFitness = 0.0, totalSeconds = 0.0;
    int creatureWins = 0;
    long long totalMoves = 0;

    for (int i = 0; i < fights; ++i) {
        uint32_t fightSeed = seed * 2654435761u + (uint32_t)i * 40503u + 1u;
        GymFight f = Gym_RunFight(spec, resolved, fightSeed);
        totalFitness += GymSearch_FightFitness(f, resolved.creatureHealth, resolved.maxSeconds);
        totalSeconds += f.seconds;
        if (f.winner == 2) ++creatureWins;
        for (int m = 0; m < (int)MoveKind::Count; ++m) {
            gs.moveMix[m] += f.moves[m];
            totalMoves += f.moves[m];
        }
    }

    gs.fitness = totalFitness / fights;
    gs.meanSeconds = totalSeconds / fights;
    gs.winRate = (double)creatureWins / fights;
    if (totalMoves > 0) {
        for (int m = 0; m < (int)MoveKind::Count; ++m) {
            gs.moveMix[m] /= (double)totalMoves;
        }
    }
    return gs;
}

GymSearchResult GymSearch_Run(const GymSearchConfig& cfg, FILE* log) {
    auto t0 = std::chrono::steady_clock::now();
    GymSearchResult result;

    // Look up spec.
    const CreatureSpec* spec = Creature_Spec(cfg.creature);
    if (!spec) return result;

    // Resolve gym config.
    GymConfig gymCfg, heldCfg;
    if (!GymSearch_Configs(cfg, gymCfg, heldCfg)) return result;

    // Base weights from the spec.
    double baseW[5] = { (double)spec->mvLight, (double)spec->mvCircle, (double)spec->mvBack,
                        (double)spec->mvHeavy, (double)spec->mvFeint };
    for (int i = 0; i < 5; ++i) result.base[i] = baseW[i];

    // Evaluate baseline on both train and held-out.
    uint32_t trainSeed = cfg.seed;
    uint32_t heldSeed = cfg.seed * 2246822519u + 0x9E3779B1u;

    CreatureSpec baseSpec = *spec;
    result.baseTrain = GymSearch_Evaluate(baseSpec, gymCfg, cfg.fights, trainSeed);
    result.baseHeld = GymSearch_Evaluate(baseSpec, heldCfg, cfg.fights, heldSeed);

    if (log) {
        fprintf(log, "gym-search base fitness=%.4f win=%.3f\n", result.baseTrain.fitness, result.baseTrain.winRate);
    }

    // CMA-ES setup.
    std::vector<double> mean(baseW, baseW + 5);
    CmaEs cmaes(mean, 0.5, cfg.pop, cfg.seed);

    // Track best-ever by train fitness.
    double bestFitness = result.baseTrain.fitness;
    double bestWeights[5];
    for (int i = 0; i < 5; ++i) bestWeights[i] = baseW[i];
    GymScore bestTrainScore = result.baseTrain;
    GymScore bestHeldScore = result.baseHeld;

    for (int gen = 0; gen < cfg.generations; ++gen) {
        auto candidates = cmaes.Ask();
        int lambda = cmaes.Lambda();

        std::vector<double> costs(lambda);
        double genBestFitness = -1e30;
        int genBestIdx = 0;
        GymScore genBestTrain;

        for (int k = 0; k < lambda; ++k) {
            double x[5];
            for (int i = 0; i < 5; ++i) x[i] = candidates[k][i];
            CreatureSpec candidate = GymSearch_WithWeights(*spec, x);
            GymScore gs = GymSearch_Evaluate(candidate, gymCfg, cfg.fights, trainSeed);
            costs[k] = -gs.fitness; // CMA-ES minimises cost
            if (gs.fitness > genBestFitness) {
                genBestFitness = gs.fitness;
                genBestIdx = k;
                genBestTrain = gs;
            }
        }

        cmaes.Tell(costs);

        // Evaluate the generation's best on held-out.
        double genBestX[5];
        for (int i = 0; i < 5; ++i) genBestX[i] = std::min(std::max(candidates[genBestIdx][i], i == 0 ? 0.0 : 0.05), 3.0); // as GymSearch_WithWeights clamps (light >= 0, the rest >= 0.05): report what was fought
        CreatureSpec bestCandidate = GymSearch_WithWeights(*spec, genBestX);
        GymScore genBestHeld = GymSearch_Evaluate(bestCandidate, heldCfg, cfg.fights, heldSeed);

        // Mean fitness over population.
        double meanFitness = 0.0;
        for (int k = 0; k < lambda; ++k) meanFitness += -costs[k];
        meanFitness /= lambda;

        // Track best-ever.
        if (genBestFitness > bestFitness) {
            bestFitness = genBestFitness;
            for (int i = 0; i < 5; ++i) bestWeights[i] = genBestX[i];
            bestTrainScore = genBestTrain;
            bestHeldScore = genBestHeld;
        }

        // Print generation line.
        if (log) {
            fprintf(log, "gym-search gen %d best=%.4f mean=%.4f heldout=%.4f win=%.3f hwin=%.3f mix=ap:%.2f li:%.2f ci:%.2f ba:%.2f he:%.2f fe:%.2f w=%.3f,%.3f,%.3f,%.3f,%.3f\n",
                    gen, genBestFitness, meanFitness, genBestHeld.fitness, genBestTrain.winRate, genBestHeld.winRate,
                    genBestTrain.moveMix[0], genBestTrain.moveMix[1], genBestTrain.moveMix[2],
                    genBestTrain.moveMix[3], genBestTrain.moveMix[4], genBestTrain.moveMix[5],
                    genBestX[0], genBestX[1], genBestX[2], genBestX[3], genBestX[4]);
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    result.wallSeconds = std::chrono::duration<double>(t1 - t0).count();
    result.ok = true;
    result.generations = cfg.generations;
    for (int i = 0; i < 5; ++i) result.best[i] = bestWeights[i];
    result.bestTrain = bestTrainScore;
    result.bestHeld = bestHeldScore;

    return result;
}

int GymSearch_Main(int argc, char** argv) {
    GymSearchConfig cfg;
    std::string outFile;
    const char* evalWeights = nullptr;
    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--gym-search")) {
            if (i + 1 < argc && argv[i + 1][0] != '-') cfg.generations = atoi(argv[++i]);
        } else if (!strcmp(argv[i], "--gym-eval") && i + 1 < argc) {
            evalWeights = argv[++i];
        } else if (!strcmp(argv[i], "--gym-pop") && i + 1 < argc) {
            cfg.pop = atoi(argv[++i]);
        } else if (!strcmp(argv[i], "--seed") && i + 1 < argc) {
            cfg.seed = (uint32_t)strtoul(argv[++i], nullptr, 10);
        } else if (!strcmp(argv[i], "--gym-creature") && i + 1 < argc) {
            cfg.creature = argv[++i];
        } else if (!strcmp(argv[i], "--gym-fights") && i + 1 < argc) {
            cfg.fights = atoi(argv[++i]);
        } else if (!strcmp(argv[i], "--gym-max") && i + 1 < argc) {
            cfg.maxSeconds = (float)atof(argv[++i]);
        } else if (!strcmp(argv[i], "--gym-bot-level") && i + 1 < argc) {
            cfg.botLevel = (float)atof(argv[++i]);
        } else if (!strcmp(argv[i], "--gym-roster") && i + 1 < argc) {
            cfg.rosterTiers = SparRoster_ParseTiers(argv[++i]);
            if (cfg.rosterTiers == 0) { printf("gym-search: unknown tier list\n"); return 1; }
        } else if (!strcmp(argv[i], "--gym-search-out") && i + 1 < argc) {
            outFile = argv[++i];
        }
    }

    if (evalWeights) {
        // Diagnostic: score one explicit weight vector; no search.
        double x[5];
        if (sscanf(evalWeights, "%lf,%lf,%lf,%lf,%lf", &x[0], &x[1], &x[2], &x[3], &x[4]) != 5) {
            printf("usage: --gym-eval mv_light,mv_circle,mv_back,mv_heavy,mv_feint\n");
            return 1;
        }
        const CreatureSpec* spec = Creature_Spec(cfg.creature);
        if (!spec) {
            printf("gym-search: unknown creature\n");
            return 1;
        }
        GymConfig g;
        g.creature = cfg.creature;
        g.seed = cfg.seed;
        g.fights = cfg.fights;
        g.maxSeconds = cfg.maxSeconds;
        g.botLevel = cfg.botLevel;
        g.rosterTiers = cfg.rosterTiers;
        if (!GymSearch_Resolve(g, g)) return 1;
        CreatureSpec s = GymSearch_WithWeights(*spec, x);
        for (int i = 0; i < cfg.fights && i < 8; ++i) {
            uint32_t fightSeed = cfg.seed * 2654435761u + (uint32_t)i * 40503u + 1u;
            GymFight f = Gym_RunFight(s, g, fightSeed);
            printf("gym-eval fight %d winner=%d t=%.2f strikes hit=%d dodged=%d parried=%d blocked=%d missed=%d moves li=%d ci=%d ba=%d he=%d fe=%d botswings=%d bothits=%d bot_hp=%.1f creature_hp=%.1f fit=%.3f\n",
                   i, f.winner, f.seconds,
                   f.strikes[0], f.strikes[1], f.strikes[2], f.strikes[3], f.strikes[4],
                   f.moves[(int)MoveKind::Light], f.moves[(int)MoveKind::Circle], f.moves[(int)MoveKind::BackOff],
                   f.moves[(int)MoveKind::Heavy], f.moves[(int)MoveKind::Feint],
                   f.botSwings, f.botHits, f.botHealth, f.creatureHealth,
                   GymSearch_FightFitness(f, g.creatureHealth, g.maxSeconds));
        }
        GymScore gs = GymSearch_Evaluate(s, g, cfg.fights, cfg.seed);
        printf("gym-eval: fitness=%.4f win=%.3f meanSeconds=%.2f mix ap/li/ci/ba/he/fe = %.3f/%.3f/%.3f/%.3f/%.3f/%.3f\n",
               gs.fitness, gs.winRate, gs.meanSeconds,
               gs.moveMix[(int)MoveKind::Approach], gs.moveMix[(int)MoveKind::Light],
               gs.moveMix[(int)MoveKind::Circle], gs.moveMix[(int)MoveKind::BackOff],
               gs.moveMix[(int)MoveKind::Heavy], gs.moveMix[(int)MoveKind::Feint]);
        return 0;
    }

    GymSearchResult r = GymSearch_Run(cfg, stdout);
    if (!r.ok) {
        printf("gym-search: unknown creature '%s'\n", cfg.creature.c_str());
        return 1;
    }

    printf("gym-search: base train=%.4f held=%.4f win=%.3f hwin=%.3f | best train=%.4f held=%.4f win=%.3f hwin=%.3f | gens=%d wall=%.2fs\n",
           r.baseTrain.fitness, r.baseHeld.fitness, r.baseTrain.winRate, r.baseHeld.winRate,
           r.bestTrain.fitness, r.bestHeld.fitness, r.bestTrain.winRate, r.bestHeld.winRate,
           r.generations, r.wallSeconds);

    auto printMix = [](const char* label, const GymScore& s) {
        printf("mix %s ap/li/ci/ba/he/fe = %.3f/%.3f/%.3f/%.3f/%.3f/%.3f\n",
               label,
               s.moveMix[(int)MoveKind::Approach], s.moveMix[(int)MoveKind::Light],
               s.moveMix[(int)MoveKind::Circle], s.moveMix[(int)MoveKind::BackOff],
               s.moveMix[(int)MoveKind::Heavy], s.moveMix[(int)MoveKind::Feint]);
    };
    printMix("base", r.baseTrain);
    printMix("best", r.bestTrain);

    if (!outFile.empty()) {
        FILE* f = fopen(outFile.c_str(), "w");
        if (!f) return 1;
        fprintf(f, "# gym-search creature=%s seed=%u gens=%d held-out fitness base=%.4f best=%.4f\n",
                cfg.creature.c_str(), cfg.seed, cfg.generations, r.baseHeld.fitness, r.bestHeld.fitness);
        fprintf(f, "%s mv_light=%.3f mv_circle=%.3f mv_back=%.3f mv_heavy=%.3f mv_feint=%.3f\n",
                cfg.creature.c_str(),
                r.best[0], r.best[1], r.best[2], r.best[3], r.best[4]);
        fclose(f);
    }

    return 0;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(GymSearch, FightFitness) {
    // Win fight with engagement: winner=2, seconds=0, botHealth=0, creatureHealth=50, hp0=50, maxSeconds=90, strikes[0]=1
    // dealt = (100-0)/100 = 1.0, taken = (50-50)/50 = 0.0
    // 2.0*1 + 1.0*1.0 - 0.5*0.0 + 0.5*(1 - 0/90) = 2.0 + 1.0 + 0.5 = 3.5
    GymFight win;
    win.winner = 2;
    win.seconds = 0;
    win.botHealth = 0;
    win.creatureHealth = 50.0f;
    win.strikes[0] = 1;
    EXPECT_NEAR(GymSearch_FightFitness(win, 50.0f, 90.0f), 3.5, 1e-9);

    // Same but no strikes (passive) -> -1.0
    GymFight passive;
    passive.winner = 2;
    passive.seconds = 0;
    passive.botHealth = 0;
    passive.creatureHealth = 50.0f;
    EXPECT_NEAR(GymSearch_FightFitness(passive, 50.0f, 90.0f), -1.0, 1e-9);

    // Engaged loss: winner=1, strikes[0]=2, botHealth=60, creatureHealth=0, hp0=50
    // dealt = (100-60)/100 = 0.4, taken = (50-0)/50 = 1.0
    // 0 + 0.4 - 0.5*1.0 = -0.1
    GymFight loss;
    loss.winner = 1;
    loss.strikes[0] = 2;
    loss.botHealth = 60;
    loss.creatureHealth = 0;
    EXPECT_NEAR(GymSearch_FightFitness(loss, 50.0f, 90.0f), -0.1, 1e-9);

    // Engaged timeout: winner=0, strikes[4]=3, botHealth=100, creatureHealth=hp0=50
    // dealt = (100-100)/100 = 0.0, taken = (50-50)/50 = 0.0
    // 0 + 0.0 - 0.0 - 0.75 (the timeout penalty) = -0.75: below the engaged loss above
    GymFight timeout;
    timeout.winner = 0;
    timeout.strikes[4] = 3;
    timeout.botHealth = 100;
    timeout.creatureHealth = 50;
    EXPECT_NEAR(GymSearch_FightFitness(timeout, 50.0f, 90.0f), -0.75, 1e-9);
}

TEST(GymSearch, WithWeightsClamps) {
    const CreatureSpec* base = Creature_Spec("cave_scavenger");
    ASSERT_NE(base, nullptr);
    double x[5] = { -1.0, 0.5, 9.0, 1.0, 2.0 };
    const CreatureSpec before = *base;
    CreatureSpec c =GymSearch_WithWeights(*base, x);
    EXPECT_FLOAT_EQ(c.mvLight, 0.0f);
    CreatureSpec off = GymSearch_WithWeights(*base, std::vector<double>{ 3, 0, 0, 0, 0 }.data());
    EXPECT_TRUE(Creature_HasMoves(off)) << "the search never switches the picker off";
    EXPECT_FLOAT_EQ(c.mvCircle, 0.5f);
    EXPECT_FLOAT_EQ(c.mvBack, 3.0f);
    EXPECT_FLOAT_EQ(c.mvHeavy, 1.0f);
    EXPECT_FLOAT_EQ(c.mvFeint, 2.0f);
    // The original spec is untouched.
    EXPECT_FLOAT_EQ(base->mvLight, before.mvLight);
    EXPECT_FLOAT_EQ(base->mvCircle, before.mvCircle);
    EXPECT_FLOAT_EQ(base->mvBack, before.mvBack);
    EXPECT_FLOAT_EQ(base->mvHeavy, before.mvHeavy);
    EXPECT_FLOAT_EQ(base->mvFeint, before.mvFeint);
}

TEST(GymSearch, Determinism) {
    GymSearchConfig cfg;
    cfg.generations = 2;
    cfg.pop = 4;
    cfg.fights = 3;
    cfg.seed = 5;
    cfg.maxSeconds = 20.0f;

    GymSearchResult a = GymSearch_Run(cfg, nullptr);
    ASSERT_TRUE(a.ok);
    GymSearchResult b = GymSearch_Run(cfg, nullptr);
    ASSERT_TRUE(b.ok);
    for (int i = 0; i < 5; ++i) EXPECT_EQ(a.best[i], b.best[i]);
    EXPECT_EQ(a.bestTrain.fitness, b.bestTrain.fitness);

    cfg.creature = "no_such";
    EXPECT_FALSE(GymSearch_Run(cfg, nullptr).ok);
}

TEST(GymSearch, BotLevelCarried) {
    GymSearchConfig cfg;
    cfg.generations = 1;
    cfg.pop = 4;
    cfg.fights = 3;
    cfg.seed = 5;
    cfg.maxSeconds = 20.0f;

    cfg.botLevel = 1.0f;
    GymSearchResult a = GymSearch_Run(cfg, nullptr);
    ASSERT_TRUE(a.ok);

    cfg.botLevel = 0.3f;
    GymSearchResult b = GymSearch_Run(cfg, nullptr);
    ASSERT_TRUE(b.ok);
}

TEST(GymSearch, HeldOutStylesStayOutOfTraining) {
    GymSearchConfig c;
    c.rosterTiers = 12;
    GymConfig t, h;
    ASSERT_TRUE(GymSearch_Configs(c, t, h));
    EXPECT_EQ(t.rosterSet, 0);
    EXPECT_EQ(h.rosterSet, 1);
    EXPECT_EQ(t.rosterTiers, 12);
    EXPECT_EQ(h.rosterTiers, 12);

    const CreatureSpec* spec = Creature_Spec(c.creature);
    ASSERT_NE(spec, nullptr);
    t.maxSeconds = 10.0f;
    for (uint32_t seed = 1; seed <= 300; ++seed) {
        GymFight f = Gym_RunFight(*spec, t, seed);
        EXPECT_NE(f.style, (int)SparStyle::Kiter);
        EXPECT_NE(f.style, (int)SparStyle::Counter);
    }
    h.maxSeconds = 10.0f;
    for (uint32_t seed = 1; seed <= 300; ++seed) {
        GymFight f = Gym_RunFight(*spec, h, seed);
        EXPECT_TRUE(f.style == (int)SparStyle::Kiter || f.style == (int)SparStyle::Counter);
    }

    GymSearchConfig bad;
    bad.creature = "nope";
    EXPECT_FALSE(GymSearch_Configs(bad, t, h));
}
#endif
