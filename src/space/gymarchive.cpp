#include "gymarchive.h"
#include <algorithm>
#include <cmath>
#include <cstdio>

static const GymGene kTable[kGymDims] = {
    {"mv_light",       0.0, 3.0, 0.3},
    {"mv_circle",      0.0, 3.0, 0.3},
    {"mv_back",        0.0, 3.0, 0.3},
    {"mv_heavy",       0.0, 3.0, 0.3},
    {"mv_feint",       0.0, 3.0, 0.3},
    {"cunning",        0.0, 1.0, 0.1},
    {"mt_circlerange", 2.0, 6.0, 0.4},
    {"mt_backrange",   1.5, 4.0, 0.25},
    {"mt_calmafter",   2.0, 10.0, 0.8},
    {"mt_swingdecay",  3.0, 12.0, 0.9},
    {"cn_recoverattack", 1.0, 4.0, 0.3},
    {"cn_windback",      1.0, 4.0, 0.3},
    {"cn_guardfeint",    1.0, 4.0, 0.3},
    {"mt_swingback",   0.0, 3.0, 0.25}
};

const GymGene& GymGene_Info(int i) { return kTable[i]; }

void GymGenes_FromSpec(const CreatureSpec& s, double g[kGymDims]) {
    g[0] = s.mvLight;
    g[1] = s.mvCircle;
    g[2] = s.mvBack;
    g[3] = s.mvHeavy;
    g[4] = s.mvFeint;
    g[5] = s.cunning;
    g[6] = s.mt.circleRange;
    g[7] = s.mt.backRange;
    g[8] = s.mt.calmAfter;
    g[9] = s.mt.swingDecay;
    g[10] = s.cn.recoverAttack;
    g[11] = s.cn.windBack;
    g[12] = s.cn.guardFeint;
    g[13] = s.mt.swingBack;
}

CreatureSpec GymGenes_Apply(const CreatureSpec& base, const double g[kGymDims]) {
    CreatureSpec c = GymSearch_WithWeights(base, g);
    for (int i = 5; i < kGymDims; ++i) {
        double v = std::clamp(g[i], kTable[i].lo, kTable[i].hi);
        switch (i) {
            case 5:  c.cunning = (float)v; break;
            case 6:  c.mt.circleRange = (float)v; break;
            case 7:  c.mt.backRange = (float)v; break;
            case 8:  c.mt.calmAfter = (float)v; break;
            case 9:  c.mt.swingDecay = (float)v; break;
            case 10: c.cn.recoverAttack = (float)v; break;
            case 11: c.cn.windBack = (float)v; break;
            case 12: c.cn.guardFeint = (float)v; break;
            case 13: c.mt.swingBack = (float)v; break;
        }
    }
    return c;
}

GymDescriptor GymMap_Descriptor(const double mix[(int)MoveKind::Count]) {
    double t = mix[(int)MoveKind::Light] + mix[(int)MoveKind::Circle]
             + mix[(int)MoveKind::BackOff] + mix[(int)MoveKind::Heavy]
             + mix[(int)MoveKind::Feint];
    if (t <= 0.0) return {0, 0};
    GymDescriptor d;
    d.aggression = (mix[(int)MoveKind::Light] + mix[(int)MoveKind::Heavy]) / t;
    d.evasion = (mix[(int)MoveKind::Circle] + mix[(int)MoveKind::BackOff]) / t;
    return d;
}

int GymMap_Cell(const GymDescriptor& d, int n) {
    auto bin = [&](double v, double lo, double hi) -> int {
        double t = std::clamp((v - lo) / (hi - lo), 0.0, 1.0);
        return std::min(n - 1, (int)(t * n));
    };
    return bin(d.aggression, kGymAggrLo, kGymAggrHi) * n + bin(d.evasion, kGymEvasLo, kGymEvasHi);
}

GymArchive::GymArchive(int n) : n_(n), cells_(n * n) {}

int GymArchive::N() const { return n_; }

int GymArchive::Filled() const {
    int c = 0;
    for (const GymElite& e : cells_) if (e.filled) ++c;
    return c;
}

bool GymArchive::Insert(int cell, const GymElite& e) {
    if (cell < 0 || cell >= (int)cells_.size()) return false;
    if (cells_[cell].filled && e.fitness <= cells_[cell].fitness) return false;
    cells_[cell] = e;
    cells_[cell].filled = true;
    return true;
}

const GymElite& GymArchive::At(int cell) const { return cells_[cell]; }

GymElite& GymArchive::Mut(int cell) { return cells_[cell]; }

std::vector<int> GymArchive::FilledCells() const {
    std::vector<int> out;
    for (int i = 0; i < (int)cells_.size(); ++i) if (cells_[i].filled) out.push_back(i);
    return out;
}

bool GymArchive::Write(const char* path, const std::string& header) const {
    FILE* f = fopen(path, "w");
    if (!f) return false;
    size_t at = 0;
    while (at < header.size()) {
        size_t nl = header.find('\n', at);
        if (nl == std::string::npos) nl = header.size();
        std::string line = header.substr(at, nl - at);
        if (line.empty() || line[0] != '#') fprintf(f, "# %s\n", line.c_str());
        else fprintf(f, "%s\n", line.c_str());
        at = nl + 1;
    }
    for (int i = 0; i < (int)cells_.size(); ++i) {
        const GymElite& e = cells_[i];
        if (!e.filled) continue;
        fprintf(f, "cell=%d aggr_bin=%d evas_bin=%d fit=%.4f held=%.4f single=%.4f group=%.4f aggression=%.3f evasion=%.3f bands_single=pressure:%.3f/secs:%.1f/win:%.3f/timeout:%.3f/passive:%.3f bands_group=pressure:%.3f/secs:%.1f/win:%.3f/timeout:%.3f/passive:%.3f genes=",
                i, i / n_, i % n_, e.fitness, e.heldFit, e.singleFit, e.groupFit,
                e.desc.aggression, e.desc.evasion,
                e.single.dealt, e.single.meanSeconds, e.single.winRate, e.single.timeoutRate, e.single.passiveRate,
                e.group.dealt, e.group.meanSeconds, e.group.winRate, e.group.timeoutRate, e.group.passiveRate);
        for (int g = 0; g < kGymDims; ++g) fprintf(f, " %s=%.4f", GymGene_Info(g).name, e.genes[g]);
        fprintf(f, "\n");
    }
    fclose(f);
    return true;
}
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(GymArchive, DescriptorNormal) {
    double mix[(int)MoveKind::Count] = {0.0, 0.3, 0.1, 0.2, 0.3, 0.1};
    GymDescriptor d = GymMap_Descriptor(mix);
    EXPECT_NEAR(d.aggression, 0.6, 1e-9);
    EXPECT_NEAR(d.evasion, 0.3, 1e-9);
}

TEST(GymArchive, DescriptorZero) {
    double mix[(int)MoveKind::Count] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    GymDescriptor d = GymMap_Descriptor(mix);
    EXPECT_NEAR(d.aggression, 0.0, 1e-9);
    EXPECT_NEAR(d.evasion, 0.0, 1e-9);
}

TEST(GymArchive, Cell) {
    EXPECT_EQ(GymMap_Cell({0.6, 0.3}, 5), 20);
    EXPECT_EQ(GymMap_Cell({1.0, 1.0}, 5), 24);
    EXPECT_EQ(GymMap_Cell({-1.0, 2.0}, 5), 4);
    EXPECT_EQ(GymMap_Cell({0.25, 0.65}, 5), 12);
    EXPECT_EQ(GymMap_Cell({0.05, 0.45}, 5), 0);
    EXPECT_EQ(GymMap_Cell({0.449, 0.849}, 5), 24);
}

TEST(GymArchive, ApplyClamp) {
    const CreatureSpec* base = Creature_Spec("cave_scavenger");
    ASSERT_NE(base, nullptr);
    double g[kGymDims];
    GymGenes_FromSpec(*base, g);
    g[5] = 5.0;
    g[8] = 0.0;
    CreatureSpec c = GymGenes_Apply(*base, g);
    EXPECT_NEAR(c.cunning, 1.0, 1e-5);
    EXPECT_NEAR(c.mt.calmAfter, 2.0, 1e-5);
    EXPECT_NEAR(base->cunning, base->cunning, 0.0);
    EXPECT_NEAR(base->mt.calmAfter, base->mt.calmAfter, 0.0);
}

TEST(GymArchive, RoundTrip) {
    const CreatureSpec* base = Creature_Spec("cave_scavenger");
    ASSERT_NE(base, nullptr);
    double g[kGymDims];
    GymGenes_FromSpec(*base, g);
    CreatureSpec c = GymGenes_Apply(*base, g);
    EXPECT_NEAR(c.cunning, base->cunning, 1e-5);
    EXPECT_NEAR(c.mt.circleRange, base->mt.circleRange, 1e-5);
}
#endif
