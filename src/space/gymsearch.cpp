// Stage A weight search of the Scavenger move picker with CMA-ES.
#include "gymsearch.h"
#include "animals.h"
#include "sparroster.h"
#include "gymarchive.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

double GymSearch_BandScore(const GymAggregate& a, const GymBands& b) {
    double penalty = 0.0;

    // Dealt pressure band
    double dealtWidth = b.pressureHi - b.pressureLo;
    if (a.dealt < b.pressureLo) penalty += (b.pressureLo - a.dealt) / dealtWidth;
    else if (a.dealt > b.pressureHi) penalty += (a.dealt - b.pressureHi) / dealtWidth;

    // Seconds band
    double secWidth = b.secondsHi - b.secondsLo;
    if (a.seconds < b.secondsLo) penalty += (b.secondsLo - a.seconds) / secWidth;
    else if (a.seconds > b.secondsHi) penalty += (a.seconds - b.secondsHi) / secWidth;

    if (a.dps >= 0.0) {
        if (a.dps < b.dpsLo) penalty += b.dpsWeight * (b.dpsLo - a.dps) / b.dpsLo;
        else if (a.dps > b.dpsHi) penalty += b.dpsWeight * (a.dps - b.dpsHi) / b.dpsHi;
    }

    // Win rate ceiling
    if (a.winRate > b.winMax) penalty += (a.winRate - b.winMax) / b.winMax;
    if (b.winMin > 0.0 && a.winRate < b.winMin) penalty += (b.winMin - a.winRate) / b.winMin;

    // Penalties for timeouts and passivity
    penalty += b.timeoutWeight * a.timeoutRate;
    penalty += b.passiveWeight * a.passiveRate;

    // Variety of moves
    double t = 0.0;
    for (int k = 1; k < (int)MoveKind::Count; ++k) {
        if (a.has[k]) t += a.mix[k];
    }
    if (t > 0.0) {
        for (int k = 1; k < (int)MoveKind::Count; ++k) {
            if (a.has[k]) {
                double s = a.mix[k] / t;
                if (s < b.shareFloor) penalty += (b.shareFloor - s) / b.shareFloor;
                else if (s > b.shareCeil) penalty += (s - b.shareCeil) / (1.0 - b.shareCeil);
            }
        }
    }

    return 1.0 - penalty;
}

double GymSearch_LimitPenalty(const double x[5], const GymBands& b) {
    double penalty = 0.0;
    const double eps = 1e-9;

    // x[0] <= 0
    if (x[0] <= 0.0) penalty += b.limitPenalty;

    // x[i>=1] <= 0.05
    for (int i = 1; i < 5; ++i) {
        if (x[i] <= 0.05) penalty += b.limitPenalty;
    }

    // any x >= 3.0 (with 1e-9 tolerance, i.e. x > 3.0 - 1e-9)
    for (int i = 0; i < 5; ++i) {
        if (x[i] >= 3.0 - eps) penalty += b.limitPenalty;
    }

    return penalty;
}

GymBands GymSearch_GroupBands() {
    GymBands b;
    b.pressureLo = 0.0;
    b.pressureHi = 1.0;
    b.secondsLo = 0.0;
    b.secondsHi = 1e9;
    b.dpsLo = 0.015; b.dpsHi = 1e9; // GUESS: the group bands switch pressure and seconds off, so a slow fight is held back by dps instead
    b.winMin = 0.25;
    b.winMax = 0.40;
    return b;
}

// One fight's band score (a diagnostic): -1.0 when no strike was attempted (sum of strikes[0..4] is 0); else GymSearch_BandScore of a one-fight GymAggregate with dealt=(100-clamp(botHealth,0,100))/100, seconds=f.seconds, winRate=(winner==2), timeoutRate=(winner==0), passiveRate=0, mix all 0 (so no variety term), default GymBands. creatureHp0 and maxSeconds are unused ((void) them).
double GymSearch_FightFitness(const GymFight& f, float creatureHp0, float maxSeconds) {
    (void)creatureHp0;
    (void)maxSeconds;

    int attempts = 0;
    for (int i = 0; i < 5; ++i) attempts += f.strikes[i];
    if (attempts == 0) return -1.0;

    GymAggregate agg;
    agg.dealt = (100.0 - std::min(std::max((double)f.botHealth, 0.0), 100.0)) / 100.0;
    agg.seconds = f.seconds;
    agg.winRate = (f.winner == 2) ? 1.0 : 0.0;
    agg.timeoutRate = (f.winner == 0) ? 1.0 : 0.0;
    agg.passiveRate = 0.0;

    GymBands bands;
    return GymSearch_BandScore(agg, bands);
}

CreatureSpec GymSearch_WithWeights(const CreatureSpec& base, const double x[5]) {
    // Shares, not raw weights: the five clamped values are scaled so they add up to the base row's sum, so every candidate
    // spends the same total weight as the species and x only moves it between the moves.
    double S0 = base.mvLight + base.mvCircle + base.mvBack + base.mvHeavy + base.mvFeint;
    if (S0 <= 0.0) S0 = 1.0;
    // Creature_HasMoves() is false when circle, back, heavy and feint are all 0: the brain then skips the picker and
    // uses the old scripted attack. Floor those four at 0.05 so every candidate is a picker (found by the first search,
    // which switched the picker off); light may go to 0.
    double v[5];
    double sum = 0.0;
    for (int i = 0; i < 5; ++i) {
        double floor = (i == 0) ? 0.0 : 0.05;
        v[i] = std::min(std::max(x[i], floor), 3.0);
        sum += v[i];
    }
    CreatureSpec c = base;
    c.mvLight  = (float)(v[0] * S0 / sum);
    c.mvCircle = (float)(v[1] * S0 / sum);
    c.mvBack   = (float)(v[2] * S0 / sum);
    c.mvHeavy  = (float)(v[3] * S0 / sum);
    c.mvFeint  = (float)(v[4] * S0 / sum);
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
    base.group = cfg.group ? 3 : 1;
    if (cfg.group && cfg.rosterTiers == 0) base.rosterTiers = 2; // the Mid tier bit, 1 << (int)SparTier::Mid

    if (!GymSearch_Resolve(base, train)) return false;
    held = train;

    train.rosterTiers = base.rosterTiers;
    train.rosterSet = 0;
    held.rosterTiers = base.rosterTiers;
    held.rosterSet = 1;
    // (#3251) Every search fight draws a kit: the training kits for the train, the held-out kit for the held-out set.
    // The kit sits on top of the roster (style and tier only) and melee only: the gym's bow always hits.
    train.kitMode = 1; held.kitMode = 2;
    train.kitOnRoster = held.kitOnRoster = true;
    train.kitMelee = held.kitMelee = true;
    return true;
}

static GymScore ScoreFights(const CreatureSpec& spec, const std::vector<GymFight>& fights, const GymBands& bands, const CreatureSpec& baseRow) {
    (void)spec;
    GymScore gs;
    gs.fights = fights.size();
    if (fights.empty()) return gs;

    double totalDealt = 0.0, totalSeconds = 0.0;
    int creatureWins = 0, timeouts = 0, passives = 0;
    long long totalMoves = 0;

    for (const GymFight& f : fights) {
        totalDealt += (100.0 - std::min(std::max((double)f.botHealth, 0.0), 100.0)) / 100.0;
        totalSeconds += f.seconds;
        if (f.winner == 2) ++creatureWins;
        if (f.winner == 0) ++timeouts;
        int attempts = 0;
        for (int s = 0; s < 5; ++s) attempts += f.strikes[s];
        if (attempts == 0) ++passives;
        for (int m = 0; m < (int)MoveKind::Count; ++m) {
            gs.moveMix[m] += f.moves[m];
            totalMoves += f.moves[m];
        }
    }

    int n = fights.size();
    gs.meanSeconds = totalSeconds / n;
    gs.winRate = (double)creatureWins / n;
    gs.dealt = totalDealt / n;
    gs.timeoutRate = (double)timeouts / n;
    gs.passiveRate = (double)passives / n;
    gs.dps = totalSeconds > 0.0 ? totalDealt / totalSeconds : 0.0;
    if (totalMoves > 0) {
        for (int m = 0; m < (int)MoveKind::Count; ++m) {
            gs.moveMix[m] /= (double)totalMoves;
        }
    }

    // Fitness is the band score of the candidate's aggregate over all fights, not the mean of per-fight scores.
    GymAggregate agg;
    agg.dealt = gs.dealt;
    agg.seconds = gs.meanSeconds;
    agg.winRate = gs.winRate;
    agg.timeoutRate = gs.timeoutRate;
    agg.passiveRate = gs.passiveRate;
    agg.dps = gs.dps;
    for (int m = 0; m < (int)MoveKind::Count; ++m) agg.mix[m] = gs.moveMix[m];
    agg.has[0] = false;
    agg.has[(int)MoveKind::Light] = baseRow.mvLight > 0.0f;
    agg.has[(int)MoveKind::Circle] = baseRow.mvCircle > 0.0f;
    agg.has[(int)MoveKind::BackOff] = baseRow.mvBack > 0.0f;
    agg.has[(int)MoveKind::Heavy] = baseRow.mvHeavy > 0.0f;
    agg.has[(int)MoveKind::Feint] = baseRow.mvFeint > 0.0f;
    gs.fitness = GymSearch_BandScore(agg, bands);
    return gs;
}

GymScore GymSearch_Evaluate(const CreatureSpec& spec, const GymConfig& resolved, int fights, uint32_t seed, const GymBands& bands) {
    std::vector<GymFight> run(fights);
    for (int i = 0; i < fights; ++i) {
        uint32_t fightSeed = seed * 2654435761u + (uint32_t)i * 40503u + 1u;
        run[i] = Gym_RunFight(spec, resolved, fightSeed);
    }
    const CreatureSpec* br = Creature_Spec(resolved.creature);
    return ScoreFights(spec, run, bands, *(br ? br : &spec));
}

double GymSearch_RosterCombine(const double style[], const int count[], int n, double worstWeight, double& mean, double& worst) {
    double sum = 0.0;
    int valid = 0;
    worst = 1e300;

    for (int i = 0; i < n; ++i) {
        if (count[i] > 0) {
            sum += style[i];
            if (style[i] < worst) worst = style[i];
            ++valid;
        }
    }

    if (valid == 0) {
        mean = worst = 0.0;
        return 0.0;
    }

    mean = sum / valid;
    return mean - worstWeight * (mean - worst);
}

GymRosterScore GymSearch_EvaluateRoster(const CreatureSpec& spec, const GymConfig& resolved, int fights, uint32_t seed, const GymBands& bands, double worstWeight) {
    GymRosterScore rs;
    const CreatureSpec* br = Creature_Spec(resolved.creature);
    const CreatureSpec& baseRow = *(br ? br : &spec);
    std::vector<std::vector<GymFight>> byStyle((int)SparStyle::Count);
    std::vector<GymFight> all(fights);

    for (int i = 0; i < fights; ++i) {
        uint32_t fightSeed = seed * 2654435761u + (uint32_t)i * 40503u + 1u;
        GymFight f = Gym_RunFight(spec, resolved, fightSeed);
        all[i] = f;
        if (f.style >= 0 && f.style < (int)SparStyle::Count) {
            byStyle[f.style].push_back(f);
        }
    }

    rs.all = ScoreFights(spec, all, bands, baseRow);

    bool anyStyle = false;
    for (int s = 0; s < (int)SparStyle::Count; ++s) {
        if (!byStyle[s].empty()) {
            anyStyle = true;
            break;
        }
    }

    if (!anyStyle) {
        rs.mean = rs.worst = rs.fitness = rs.all.fitness;
    } else {
        double styleScores[(int)SparStyle::Count] = {};
        int styleCounts[(int)SparStyle::Count] = {};
        for (int s = 0; s < (int)SparStyle::Count; ++s) {
            styleCounts[s] = byStyle[s].size();
            if (styleCounts[s] > 0) {
                GymScore gs = ScoreFights(spec, byStyle[s], bands, baseRow);
                styleScores[s] = gs.fitness;
            }
        }
        rs.fitness = GymSearch_RosterCombine(styleScores, styleCounts, (int)SparStyle::Count, worstWeight, rs.mean, rs.worst);
        for (int s = 0; s < (int)SparStyle::Count; ++s) {
            rs.style[s] = styleScores[s];
            rs.styleFights[s] = styleCounts[s];
        }
    }

    return rs;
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

    const GymBands bands = cfg.group ? GymSearch_GroupBands() : GymBands{};

    // Base weights from the spec.
    double baseW[5] = { (double)spec->mvLight, (double)spec->mvCircle, (double)spec->mvBack,
                        (double)spec->mvHeavy, (double)spec->mvFeint };
    for (int i = 0; i < 5; ++i) result.base[i] = baseW[i];

    // Evaluate baseline on both train and held-out.
    uint32_t trainSeed = cfg.seed;
    uint32_t heldSeed = cfg.seed * 2246822519u + 0x9E3779B1u;

    CreatureSpec baseSpec = *spec;
    result.baseTrain = GymSearch_Evaluate(baseSpec, gymCfg, cfg.fights, trainSeed, bands);
    result.baseHeld = GymSearch_Evaluate(baseSpec, heldCfg, cfg.fights, heldSeed, bands);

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
    double bestLimitPenalty = 0.0; // the base row carries no search-limit penalty

    for (int gen = 0; gen < cfg.generations; ++gen) {
        auto candidates = cmaes.Ask();
        int lambda = cmaes.Lambda();

        std::vector<double> costs(lambda);
        double genBestFitness = -1e30;
        int genBestIdx = 0;
        GymScore genBestTrain;
        double genBestPen = 0.0;
        double genBestRaw[5] = {};

        for (int k = 0; k < lambda; ++k) {
            double x[5];
            for (int i = 0; i < 5; ++i) x[i] = candidates[k][i];
            CreatureSpec candidate = GymSearch_WithWeights(*spec, x);
            GymScore gs = GymSearch_Evaluate(candidate, gymCfg, cfg.fights, trainSeed, bands);
            // The band score alone rewards collapsing onto one move; a candidate on a search limit is pushed back down.
            double pen = GymSearch_LimitPenalty(x, GymBands{});
            double fit = gs.fitness - pen;
            costs[k] = -fit; // CMA-ES minimises cost
            if (fit > genBestFitness) {
                genBestFitness = fit;
                genBestIdx = k;
                genBestTrain = gs;
                genBestPen = pen;
                for (int i = 0; i < 5; ++i) genBestRaw[i] = x[i];
            }
        }

        cmaes.Tell(costs);

        // Evaluate the generation's best on held-out (the held-out seeds and, with a roster, the held-out styles), on the weights actually fought.
        CreatureSpec bestCandidate = GymSearch_WithWeights(*spec, genBestRaw);
        double genBestX[5] = { (double)bestCandidate.mvLight, (double)bestCandidate.mvCircle, (double)bestCandidate.mvBack,
                               (double)bestCandidate.mvHeavy, (double)bestCandidate.mvFeint };
        GymScore genBestHeld = GymSearch_Evaluate(bestCandidate, heldCfg, cfg.fights, heldSeed, bands);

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
            bestLimitPenalty = genBestPen;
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
    result.bestLimitPenalty = bestLimitPenalty;

    return result;
}

int GymSearch_ParseMapMode(const char* s) {
    if (!s) return -1;
    if (!strcmp(s, "single")) return 0;
    if (!strcmp(s, "group")) return 1;
    if (!strcmp(s, "joint")) return 2;
    return -1;
}

int GymSearch_Main(int argc, char** argv) {
    GymSearchConfig cfg;
    std::string outFile;
    const char* evalWeights = nullptr;
    bool mapModeFlag = false;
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
        } else if (!strcmp(argv[i], "--gym-map") && i + 1 < argc) {
            cfg.mapEvals = atoi(argv[++i]);
        } else if (!strcmp(argv[i], "--gym-grid") && i + 1 < argc) {
            cfg.grid = atoi(argv[++i]);
        } else if (!strcmp(argv[i], "--gym-map-mode") && i + 1 < argc) {
            int mode = GymSearch_ParseMapMode(argv[++i]);
            if (mode == -1) {
                printf("gym-search: map mode is single, group or joint\n");
                return 1;
            }
            cfg.mapMode = mode;
            mapModeFlag = true;
        } else if (!strcmp(argv[i], "--gym-worst") && i + 1 < argc) {
            cfg.worstWeight = (float)atof(argv[++i]);
        } else if (!strcmp(argv[i], "--gym-map-out") && i + 1 < argc) {
            cfg.archiveOut = argv[++i];
        } else if (!strcmp(argv[i], "--gym-group")) {
            cfg.group = true;
        } else if (!strcmp(argv[i], "--gym-search-out") && i + 1 < argc) {
            outFile = argv[++i];
        }
    }

    if (cfg.group && cfg.mapEvals > 0 && !mapModeFlag) {
        cfg.mapMode = 1;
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

    if (cfg.mapEvals > 0) {
        GymMapResult m = GymMap_Run(cfg, stdout);
        if (!m.ok) {
            printf("gym-search: unknown creature '%s'\n", cfg.creature.c_str());
            return 1;
        }
        printf("gym-map: evals=%d rejected=%d filled=%d/%d wall=%.1fs\n",
               m.evals, m.rejected, m.archive.Filled(), m.archive.N() * m.archive.N(), m.wallSeconds);

        std::vector<int> cells = m.archive.FilledCells();
        std::sort(cells.begin(), cells.end(), [&](int a, int b) {
            return m.archive.At(a).fitness > m.archive.At(b).fitness;
        });
        for (int cell : cells) {
            const GymElite& elite = m.archive.At(cell);
            printf("gym-map cell=%d fit=%.4f held=%.4f single=%.4f group=%.4f aggression=%.2f evasion=%.2f\n",
                   cell, elite.fitness, elite.heldFit, elite.singleFit, elite.groupFit,
                   elite.desc.aggression, elite.desc.evasion);
        }

        if (!cfg.archiveOut.empty()) {
            const char* modeName = "joint";
            if (cfg.mapMode == 0) modeName = "single";
            else if (cfg.mapMode == 1) modeName = "group";

            std::string header = "gym-map creature=" + cfg.creature +
                                 " seed=" + std::to_string(cfg.seed) +
                                 " evals=" + std::to_string(cfg.mapEvals) +
                                 " grid=" + std::to_string(cfg.grid) +
                                 " mode=" + modeName +
                                 " fights=" + std::to_string(cfg.fights) +
                                 " worst=" + std::to_string(cfg.worstWeight) +
                                 "\nbase fit=" + std::to_string(m.base.fitness) +
                                 " single=" + std::to_string(m.base.singleFit) +
                                 " group=" + std::to_string(m.base.groupFit);

            if (!m.archive.Write(cfg.archiveOut.c_str(), header)) {
                return 1;
            }
        }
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

    auto printBands = [](const char* label, const GymScore& s, double limitPen) {
        printf("bands %s: pressure=%.3f seconds=%.1f win=%.3f timeout=%.3f passive=%.3f score=%.4f limitpen=%.2f\n",
               label, s.dealt, s.meanSeconds, s.winRate, s.timeoutRate, s.passiveRate, s.fitness, limitPen);
    };
    printBands("base", r.baseTrain, 0.0);
    printBands("best", r.bestTrain, r.bestLimitPenalty);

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
    // Test case 1: winner=1, seconds=20, botHealth=70, strikes[0]=1 -> 1.0
    GymFight f1;
    f1.winner = 1;
    f1.seconds = 20;
    f1.botHealth = 70;
    f1.strikes[0] = 1;
    EXPECT_NEAR(GymSearch_FightFitness(f1, 50.0f, 90.0f), 1.0, 1e-9);

    // Test case 2: Same but seconds=6 -> 1-(12-6)/18
    GymFight f2;
    f2.winner = 1;
    f2.seconds = 6;
    f2.botHealth = 70;
    f2.strikes[0] = 1;
    EXPECT_NEAR(GymSearch_FightFitness(f2, 50.0f, 90.0f), 1.0 - (12.0 - 6.0) / 18.0, 1e-9);

    // Test case 3: Same but botHealth=90 (dealt 0.1) -> 1-0.1/0.2=0.5
    GymFight f3;
    f3.winner = 1;
    f3.seconds = 20;
    f3.botHealth = 90;
    f3.strikes[0] = 1;
    EXPECT_NEAR(GymSearch_FightFitness(f3, 50.0f, 90.0f), 0.5, 1e-9);

    // Test case 4: winner=2 with seconds 20, botHealth 70 -> 1-(1-0.1)/0.1 = -8
    GymFight f4;
    f4.winner = 2;
    f4.seconds = 20;
    f4.botHealth = 70;
    f4.strikes[0] = 1;
    EXPECT_NEAR(GymSearch_FightFitness(f4, 50.0f, 90.0f), 1.0 - (1.0 - 0.1) / 0.1, 1e-9);

    // Test case 5: winner=0 (timeout), seconds 20, botHealth 70 -> 1-1.0 = 0.0
    GymFight f5;
    f5.winner = 0;
    f5.seconds = 20;
    f5.botHealth = 70;
    f5.strikes[0] = 1;
    EXPECT_NEAR(GymSearch_FightFitness(f5, 50.0f, 90.0f), 0.0, 1e-9);

    // Test case 6: All strikes 0 -> -1.0
    GymFight f6;
    f6.winner = 1;
    f6.seconds = 20;
    f6.botHealth = 70;
    EXPECT_NEAR(GymSearch_FightFitness(f6, 50.0f, 90.0f), -1.0, 1e-9);
}

TEST(GymSearch, BandAggregate) {
    // GymAggregate in every band (dealt .3, seconds 20, winRate .05, mix {0,.2,.2,.2,.2,.2}) -> 1.0
    GymAggregate a1;
    a1.dealt = 0.3;
    a1.seconds = 20;
    a1.winRate = 0.05;
    a1.mix[0] = 0.0;
    a1.mix[1] = 0.2;
    a1.mix[2] = 0.2;
    a1.mix[3] = 0.2;
    a1.mix[4] = 0.2;
    a1.mix[5] = 0.2;
    GymBands b;
    EXPECT_NEAR(GymSearch_BandScore(a1, b), 1.0, 1e-9);

    // Passive (same but passiveRate=1) -> -1.0
    GymAggregate a2 = a1;
    a2.passiveRate = 1.0;
    EXPECT_NEAR(GymSearch_BandScore(a2, b), -1.0, 1e-9);

    // One-move collapse (mix {0,.01,.01,.01,.96,.01}) -> 1 - (0.51/0.55 + 4*(0.07/0.08))
    GymAggregate a3;
    a3.dealt = 0.3;
    a3.seconds = 20;
    a3.winRate = 0.05;
    a3.mix[0] = 0.0;
    a3.mix[1] = 0.01;
    a3.mix[2] = 0.01;
    a3.mix[3] = 0.01;
    a3.mix[4] = 0.96;
    a3.mix[5] = 0.01;
    double expected = 1.0 - (0.51 / 0.55 + 4.0 * (0.07 / 0.08));
    EXPECT_NEAR(GymSearch_BandScore(a3, b), expected, 1e-9);

    // A species without light (has[1]=false, mix {0,0,.25,.25,.25,.25}) -> 1.0
    GymAggregate a4;
    a4.dealt = 0.3;
    a4.seconds = 20;
    a4.winRate = 0.05;
    a4.has[1] = false;
    a4.mix[0] = 0.0;
    a4.mix[1] = 0.0;
    a4.mix[2] = 0.25;
    a4.mix[3] = 0.25;
    a4.mix[4] = 0.25;
    a4.mix[5] = 0.25;
    EXPECT_NEAR(GymSearch_BandScore(a4, b), 1.0, 1e-9);
}

TEST(GymSearch, SlowEvasiveScoresWorseThanFast) {
    // Two GymAggregate with the same winRate 0.05, dealt 0.3, seconds 20 and mix (0,.2,.2,.2,.2,.2):
    // `fast` with dps 0.015, `slow` with dps 0.004; default GymBands b.
    GymAggregate fast;
    fast.dealt = 0.3;
    fast.seconds = 20;
    fast.winRate = 0.05;
    fast.mix[0] = 0.0;
    fast.mix[1] = 0.2;
    fast.mix[2] = 0.2;
    fast.mix[3] = 0.2;
    fast.mix[4] = 0.2;
    fast.mix[5] = 0.2;
    fast.dps = 0.015;

    GymAggregate slow = fast;
    slow.dps = 0.004;

    GymBands b;
    EXPECT_NEAR(GymSearch_BandScore(fast, b), 1.0, 1e-9);
    EXPECT_LT(GymSearch_BandScore(slow, b), GymSearch_BandScore(fast, b));
    EXPECT_NEAR(GymSearch_BandScore(slow, b), 1.0 - (0.010 - 0.004) / 0.010, 1e-9);

    // A third aggregate equal to fast but dps -1 scores 1.0 within 1e-9.
    GymAggregate noDps = fast;
    noDps.dps = -1;
    EXPECT_NEAR(GymSearch_BandScore(noDps, b), 1.0, 1e-9);
}

TEST(GymSearch, GroupBandsPunishASlowFight) {
    // b = GymSearch_GroupBands(); aggregate dealt 0.7, seconds 55, winRate 0.30, mix (0,.2,.2,.2,.2,.2), dps 0.005
    GymAggregate agg;
    agg.dealt = 0.7;
    agg.seconds = 55;
    agg.winRate = 0.30;
    agg.mix[0] = 0.0;
    agg.mix[1] = 0.2;
    agg.mix[2] = 0.2;
    agg.mix[3] = 0.2;
    agg.mix[4] = 0.2;
    agg.mix[5] = 0.2;
    agg.dps = 0.005;

    GymBands b = GymSearch_GroupBands();
    EXPECT_NEAR(GymSearch_BandScore(agg, b), 1.0 - (0.015 - 0.005) / 0.015, 1e-9);

    // same aggregate with dps 0.02 -> EXPECT_NEAR(score, 1.0, 1e-9).
    agg.dps = 0.02;
    EXPECT_NEAR(GymSearch_BandScore(agg, b), 1.0, 1e-9);
}

TEST(GymSearch, LimitPenalty) {
    GymBands b;

    // x={1,.5,.5,.5,.5} -> 0
    double x1[5] = {1.0, 0.5, 0.5, 0.5, 0.5};
    EXPECT_NEAR(GymSearch_LimitPenalty(x1, b), 0.0, 1e-9);

    // x={3,.5,.5,.5,.5} -> 0.25
    double x2[5] = {3.0, 0.5, 0.5, 0.5, 0.5};
    EXPECT_NEAR(GymSearch_LimitPenalty(x2, b), 0.25, 1e-9);

    // x={0,.05,.5,.5,.5} -> 0.5
    double x3[5] = {0.0, 0.05, 0.5, 0.5, 0.5};
    EXPECT_NEAR(GymSearch_LimitPenalty(x3, b), 0.5, 1e-9);

    // x={-1,.5,.5,.5,.5} -> 0.25 (GymBands defaults)
    double x4[5] = {-1.0, 0.5, 0.5, 0.5, 0.5};
    EXPECT_NEAR(GymSearch_LimitPenalty(x4, b), 0.25, 1e-9);
}

TEST(GymSearch, WithWeightsShares) {
    const CreatureSpec* base = Creature_Spec("cave_scavenger");
    ASSERT_NE(base, nullptr);
    double x[5] = { -1.0, 0.5, 9.0, 1.0, 2.0 };
    const CreatureSpec before = *base;
    CreatureSpec c =GymSearch_WithWeights(*base, x);
    EXPECT_FLOAT_EQ(c.mvLight, 0.0f);
    CreatureSpec off = GymSearch_WithWeights(*base, std::vector<double>{ 3, 0, 0, 0, 0 }.data());
    EXPECT_TRUE(Creature_HasMoves(off)) << "the search never switches the picker off";
    // v = {0,0.5,3,1,2} shares the base row's sum.
    double S0 = base->mvLight + base->mvCircle + base->mvBack + base->mvHeavy + base->mvFeint;
    EXPECT_NEAR(c.mvLight + c.mvCircle + c.mvBack + c.mvHeavy + c.mvFeint, S0, 1e-4);
    EXPECT_NEAR(c.mvBack / c.mvCircle, 6.0, 1e-4);
    EXPECT_NEAR(c.mvHeavy / c.mvCircle, 2.0, 1e-4);
    EXPECT_NEAR(c.mvFeint / c.mvCircle, 4.0, 1e-4);
    // Scaling x moves no share: {2,1,1,1,1} gives the same five weights as {1,0.5,0.5,0.5,0.5}.
    CreatureSpec half = GymSearch_WithWeights(*base, std::vector<double>{ 1.0, 0.5, 0.5, 0.5, 0.5 }.data());
    CreatureSpec full = GymSearch_WithWeights(*base, std::vector<double>{ 2.0, 1.0, 1.0, 1.0, 1.0 }.data());
    EXPECT_NEAR(full.mvLight, half.mvLight, 1e-5);
    EXPECT_NEAR(full.mvCircle, half.mvCircle, 1e-5);
    EXPECT_NEAR(full.mvBack, half.mvBack, 1e-5);
    EXPECT_NEAR(full.mvHeavy, half.mvHeavy, 1e-5);
    EXPECT_NEAR(full.mvFeint, half.mvFeint, 1e-5);
    // The original spec is untouched.
    EXPECT_FLOAT_EQ(base->mvLight, before.mvLight);
    EXPECT_FLOAT_EQ(base->mvCircle, before.mvCircle);
    EXPECT_FLOAT_EQ(base->mvBack, before.mvBack);
    EXPECT_FLOAT_EQ(base->mvHeavy, before.mvHeavy);
    EXPECT_FLOAT_EQ(base->mvFeint, before.mvFeint);
}

TEST(GymSearch, WeightFloorsKeepThePicker) {
    // (#3264) Each of the four non-light weights stays above 0 for every candidate, so no candidate runs the picker-less plain-strike path.
    const CreatureSpec* base = Creature_Spec("cave_scavenger");
    ASSERT_NE(base, nullptr);
    for (int i = 1; i < 5; ++i) {
        double x[5] = { 3.0, 0.0, 0.0, 0.0, 0.0 };
        x[i] = 0.0; // all four non-light at the floor
        const CreatureSpec c = GymSearch_WithWeights(*base, x);
        EXPECT_GT(c.mvCircle, 0.0f);
        EXPECT_GT(c.mvBack, 0.0f);
        EXPECT_GT(c.mvHeavy, 0.0f);
        EXPECT_GT(c.mvFeint, 0.0f);
        EXPECT_TRUE(Creature_HasMoves(c));
    }
    const double neg[5] = { -5.0, -5.0, -5.0, -5.0, -5.0 };
    const CreatureSpec n = GymSearch_WithWeights(*base, neg);
    EXPECT_GT(n.mvCircle, 0.0f); EXPECT_GT(n.mvBack, 0.0f); EXPECT_GT(n.mvHeavy, 0.0f); EXPECT_GT(n.mvFeint, 0.0f);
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
    EXPECT_EQ(a.bestLimitPenalty, b.bestLimitPenalty);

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

// (#3251) Every search fight draws a kit: the training kits for the train, the held-out kit for the held-out set.
TEST(GymSearch, ConfigsTrainWithKits) {
    GymSearchConfig c;
    c.creature = "cave_scavenger";
    GymConfig t, h;
    ASSERT_TRUE(GymSearch_Configs(c, t, h));
    EXPECT_EQ(t.kitMode, 1);
    EXPECT_EQ(h.kitMode, 2);
    EXPECT_TRUE(t.kitOnRoster);
    EXPECT_TRUE(h.kitOnRoster);
    EXPECT_TRUE(t.kitMelee);
    EXPECT_TRUE(h.kitMelee);
}

TEST(GymSearch, EvaluateBands) {
    const CreatureSpec* spec = Creature_Spec("cave_scavenger");
    ASSERT_NE(spec, nullptr);
    GymConfig g;
    g.creature = "cave_scavenger";
    g.seed = 3;
    g.fights = 4;
    g.maxSeconds = 20.0f;
    g.botLevel = 1.0f;
    ASSERT_TRUE(GymSearch_Resolve(g, g));

    GymScore gs = GymSearch_Evaluate(*spec, g, 4, 3);
    EXPECT_EQ(gs.fights, 4);
    EXPECT_GE(gs.dealt, 0.0);
    EXPECT_LE(gs.dealt, 1.0);
    EXPECT_LE(gs.fitness, 1.0);

    GymAggregate a;
    a.dealt = gs.dealt;
    a.seconds = gs.meanSeconds;
    a.winRate = gs.winRate;
    a.timeoutRate = gs.timeoutRate;
    a.passiveRate = gs.passiveRate;
    a.dps = gs.dps;
    for (int m = 0; m < (int)MoveKind::Count; ++m) a.mix[m] = gs.moveMix[m];
    a.has[0] = false;
    a.has[(int)MoveKind::Light] = spec->mvLight > 0.0f;
    a.has[(int)MoveKind::Circle] = spec->mvCircle > 0.0f;
    a.has[(int)MoveKind::BackOff] = spec->mvBack > 0.0f;
    a.has[(int)MoveKind::Heavy] = spec->mvHeavy > 0.0f;
    a.has[(int)MoveKind::Feint] = spec->mvFeint > 0.0f;
    EXPECT_NEAR(gs.fitness, GymSearch_BandScore(a, GymBands{}), 1e-9);
}

TEST(GymSearch, GroupModeRuns) {
    GymSearchConfig cfg;
    cfg.group = true;
    cfg.generations = 1;
    cfg.pop = 4;
    cfg.fights = 2;
    cfg.seed = 5;
    cfg.maxSeconds = 20.0f;

    GymSearchResult r = GymSearch_Run(cfg, nullptr);
    ASSERT_TRUE(r.ok);
    EXPECT_EQ(r.bestTrain.fights, 2);
}

TEST(GymSearch, GroupBands) {
    GymBands b = GymSearch_GroupBands();

    GymAggregate a;
    a.dealt = 0.3;
    a.seconds = 20;
    a.winRate = 0.3;
    a.mix[0] = 0.0;
    a.mix[1] = 0.2;
    a.mix[2] = 0.2;
    a.mix[3] = 0.2;
    a.mix[4] = 0.2;
    a.mix[5] = 0.2;
    EXPECT_NEAR(GymSearch_BandScore(a, b), 1.0, 1e-9);

    a.winRate = 0.1;
    EXPECT_NEAR(GymSearch_BandScore(a, b), 1.0 - (0.25 - 0.1) / 0.25, 1e-9);

    a.winRate = 0.5;
    EXPECT_NEAR(GymSearch_BandScore(a, b), 1.0 - (0.5 - 0.4) / 0.4, 1e-9);
}

TEST(GymSearch, GroupConfigs) {
    GymSearchConfig cfg;
    cfg.group = true;
    GymConfig t, h;
    ASSERT_TRUE(GymSearch_Configs(cfg, t, h));
    EXPECT_EQ(t.group, 3);
    EXPECT_EQ(h.group, 3);
    EXPECT_EQ(t.rosterTiers, 2);

    cfg.group = false;
    ASSERT_TRUE(GymSearch_Configs(cfg, t, h));
    EXPECT_EQ(t.group, 1);
}

TEST(GymSearch, RosterCombine) {
    double styles[3] = {0.8, 0.4, 0.6};
    int counts[3] = {3, 2, 0};
    double mean, worst;

    double fit = GymSearch_RosterCombine(styles, counts, 3, 0.5, mean, worst);
    EXPECT_NEAR(mean, 0.6, 1e-9);
    EXPECT_NEAR(worst, 0.4, 1e-9);
    EXPECT_NEAR(fit, 0.5, 1e-9);

    fit = GymSearch_RosterCombine(styles, counts, 3, 0.0, mean, worst);
    EXPECT_NEAR(mean, 0.6, 1e-9);
    EXPECT_NEAR(worst, 0.4, 1e-9);
    EXPECT_NEAR(fit, 0.6, 1e-9);

    int zeroCounts[3] = {0, 0, 0};
    fit = GymSearch_RosterCombine(styles, zeroCounts, 3, 0.5, mean, worst);
    EXPECT_NEAR(mean, 0.0, 1e-9);
    EXPECT_NEAR(worst, 0.0, 1e-9);
    EXPECT_NEAR(fit, 0.0, 1e-9);
}

TEST(GymSearch, RosterEvaluate) {
    const CreatureSpec* spec = Creature_Spec("cave_scavenger");
    ASSERT_NE(spec, nullptr);

    GymConfig g;
    g.creature = "cave_scavenger";
    g.maxSeconds = 20.0f;
    g.rosterTiers = 4;
    g.rosterSet = 0;
    g.seed = 3;
    ASSERT_TRUE(GymSearch_Resolve(g, g));

    int fights = 8;
    uint32_t seed = 3;
    GymBands bands;
    double w = 0.5;

    GymRosterScore rs1 = GymSearch_EvaluateRoster(*spec, g, fights, seed, bands, w);
    GymRosterScore rs2 = GymSearch_EvaluateRoster(*spec, g, fights, seed, bands, w);

    int sumFights = 0;
    for (int i = 0; i < (int)SparStyle::Count; ++i) {
        sumFights += rs1.styleFights[i];
    }
    EXPECT_EQ(sumFights, fights);

    double mean, worst;
    double expectedFit = GymSearch_RosterCombine(rs1.style, rs1.styleFights, (int)SparStyle::Count, w, mean, worst);
    EXPECT_NEAR(rs1.fitness, expectedFit, 1e-12);

    EXPECT_EQ(rs1.fitness, rs2.fitness);

    GymScore gs = GymSearch_Evaluate(*spec, g, fights, seed, bands);
    EXPECT_NEAR(rs1.all.fitness, gs.fitness, 1e-12);
}

TEST(GymSearch, MapFlagsParse) {
    EXPECT_EQ(GymSearch_ParseMapMode("single"), 0);
    EXPECT_EQ(GymSearch_ParseMapMode("group"), 1);
    EXPECT_EQ(GymSearch_ParseMapMode("joint"), 2);
    EXPECT_EQ(GymSearch_ParseMapMode("x"), -1);
    EXPECT_EQ(GymSearch_ParseMapMode(nullptr), -1);
}
#endif
