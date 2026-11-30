#include "foci.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>

namespace {
std::vector<FocusType> types;

std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    return s.substr(a, s.find_last_not_of(" \t\r\n") - a + 1);
}
}

bool Foci_LoadText(const std::string& text, std::string& error) {
    std::vector<FocusType> out;
    std::istringstream in(text);
    int lineNo = 0;
    for (std::string line; std::getline(in, line);) {
        ++lineNo;
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        const std::string at = "foci.txt line " + std::to_string(lineNo) + ": ";
        std::vector<std::string> fields;
        { std::istringstream fs(line); for (std::string f; std::getline(fs, f, '|');) fields.push_back(Trim(f)); }
        std::istringstream head(fields[0]);
        std::string what, id;
        head >> what >> id;
        if (what != "focus" || id.empty() || fields.size() < 2) { error = at + "expected 'focus <id> | <name> | effects N | ...'"; return false; }
        FocusType f; f.id = id; f.name = fields[1];
        for (size_t k = 2; k < fields.size(); ++k) {
            std::istringstream fs(fields[k]);
            std::string kw; int v = 0;
            fs >> kw >> v;
            if (kw == "effects") f.maxEffects = v;
            else if (kw == "slots") f.slots = v;
            else if (kw == "windup") f.windupPermille = v;
            else if (kw == "nodes") f.maxNodes = v;
            else if (kw == "expanded") f.maxExpanded = v;
            else if (kw == "depth") f.maxDepth = v;
            else if (kw == "delay") f.delayMs = v;
            else if (kw == "recharge") f.rechargeMs = v;
            else { error = at + "unknown focus field '" + kw + "'"; return false; }
        }
        if (f.maxEffects < 1 || f.slots < 1 || f.windupPermille < 1) { error = at + "effects >= 1, slots >= 1, windup >= 1"; return false; }
        if (f.maxNodes < 0 || f.maxExpanded < 0 || f.maxDepth < 0 || f.delayMs < 0 || f.rechargeMs < 0) { error = at + "nodes, expanded, depth, delay and recharge can't be negative"; return false; }
        for (const FocusType& o : out) if (o.id == id) { error = at + "duplicate focus '" + id + "'"; return false; }
        out.push_back(f);
    }
    types = std::move(out);
    return true;
}

bool Foci_Load(const char* path) {
    std::ifstream f(path);
    if (!f) return false;
    std::stringstream ss; ss << f.rdbuf();
    std::string error;
    if (!Foci_LoadText(ss.str(), error)) { printf("foci: %s\n", error.c_str()); return false; }
    return true;
}

const std::vector<FocusType>& Foci_Types() { return types; }
int Foci_Find(const std::string& id) { for (size_t i = 0; i < types.size(); ++i) if (types[i].id == id) return (int)i; return -1; }

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1253 slice c; #2596: the v1 fit and slot rules went, the table stays) ----
#include <gtest/gtest.h>

TEST(Foci, TheShippedTableLoadsInTierOrder) {
    ASSERT_TRUE(Foci_Load());
    ASSERT_EQ(Foci_Types().size(), 3u);
    EXPECT_EQ(Foci_Types()[0].id, "wand");
    EXPECT_EQ(Foci_Types()[2].id, "scepter");
    for (size_t i = 1; i < 3; ++i) {
        EXPECT_GT(Foci_Types()[i].maxNodes, Foci_Types()[i - 1].maxNodes) << "each tier holds more";
        EXPECT_GT(Foci_Types()[i].maxEffects, Foci_Types()[i - 1].maxEffects);
        EXPECT_GE(Foci_Types()[i].slots, Foci_Types()[i - 1].slots);
        EXPECT_GT(Foci_Types()[i].windupPermille, Foci_Types()[i - 1].windupPermille) << "and winds up slower";
        EXPECT_GT(Foci_Types()[i].rechargeMs, Foci_Types()[i - 1].rechargeMs);
    }
    EXPECT_EQ(Foci_Find("staff"), 1);
    EXPECT_EQ(Foci_Find("stick"), -1);
}

TEST(Foci, BadTablesAreRefusedAndTheOldOneStays) {
    ASSERT_TRUE(Foci_Load());
    std::string err;
    EXPECT_FALSE(Foci_LoadText("focus x | X | effects 0 | slots 1\n", err)) << "effects < 1";
    EXPECT_FALSE(Foci_LoadText("focus x | X | effects 1 | slots 1 | colour red\n", err));
    EXPECT_FALSE(Foci_LoadText("focus x | X | parts 3 | effects 1 | slots 1\n", err)) << "the v1 parts column is gone (#2596)";
    EXPECT_FALSE(Foci_LoadText("focus x | X | effects 1 | slots 1\nfocus x | Y | effects 1 | slots 1\n", err)) << "duplicate";
    EXPECT_FALSE(Foci_LoadText("focus x | X | effects 1 | slots 1 | delay -1\n", err));
    EXPECT_EQ(Foci_Types().size(), 3u);
}

// (The slot keys' rule, v1's Focus_Cycle, is MagicSight_CycleSlot: tested in magicsight.cpp. The wind-up factor of a focus
// is the compiler's: SpellCompile tests.)
#endif
