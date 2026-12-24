#include "llm/aivalidate_plan.h"
#include <algorithm>
#include <cstdlib>

namespace {
// Short reason for *reason (it may be null: callers that only branch on the bool pass nullptr).
void Fail(std::string* reason, const char* text) { if (reason) *reason = text; }
// Split on sep, keeping empty pieces: "a,,b" -> {"a","","b"}.
std::vector<std::string> Split(const std::string& s, char sep) {
    std::vector<std::string> out;
    size_t start = 0;
    while (true) {
        size_t pos = s.find(sep, start);
        if (pos == std::string::npos) {
            out.push_back(s.substr(start));
            break;
        }
        out.push_back(s.substr(start, pos - start));
        start = pos + 1;
    }
    return out;
}

// 1..32 chars, first [A-Za-z], rest [A-Za-z0-9_].
bool WordOk(const std::string& s) {
    if (s.size() < 1 || s.size() > 32) return false;
    char c0 = s[0];
    if (!((c0 >= 'A' && c0 <= 'Z') || (c0 >= 'a' && c0 <= 'z'))) return false;
    for (size_t i = 1; i < s.size(); ++i) {
        char c = s[i];
        if (!((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_')) return false;
    }
    return true;
}

// Digits only, 1..5 chars, no leading zeros unless the value is "0", and <= max.
bool NumOk(const std::string& s, int max) {
    if (s.size() < 1 || s.size() > 5) return false;
    for (size_t i = 0; i < s.size(); ++i) {
        if (s[i] < '0' || s[i] > '9') return false;
    }
    if (s.size() > 1 && s[0] == '0') return false;
    return std::atoi(s.c_str()) <= max;
}

// 2..32 chars, first '@', then first [a-z], rest [a-z0-9_].
bool SlotOk(const std::string& s) {
    if (s.size() < 2 || s.size() > 32) return false;
    if (s[0] != '@') return false;
    if (s[1] < 'a' || s[1] > 'z') return false;
    for (size_t i = 2; i < s.size(); ++i) {
        char c = s[i];
        if ((c < 'a' || c > 'z') && (c < '0' || c > '9') && c != '_') return false;
    }
    return true;
}

// 1..60 bytes, all printable ASCII (0x20..0x7E).
bool TextOk(const std::string& s) {
    if (s.size() < 1 || s.size() > 60) return false;
    for (size_t i = 0; i < s.size(); ++i) {
        unsigned char c = static_cast<unsigned char>(s[i]);
        if (c < 0x20 || c > 0x7E) return false;
    }
    return true;
}
}  // namespace

const std::vector<std::string>& Ai_PlanV2Allowed(const char* field) {
    static const std::vector<std::string> roofs = {"gable", "hip", "cone", "shed", "flat", "barrel", "dome", "pyramid", "none", "sawtooth"};
    static const std::vector<std::string> windows = {"low", "med", "high"};
    static const std::vector<std::string> decor = {"low", "med", "high"};
    static const std::vector<std::string> empty;
    if (!field) return empty;
    if (std::string(field) == "roof") return roofs;
    if (std::string(field) == "windows") return windows;
    if (std::string(field) == "decor") return decor;
    return empty;
}

bool Ai_PlanWordOk(const std::string& s) { return WordOk(s); }
bool Ai_PlanSlotOk(const std::string& s) { return SlotOk(s); }

std::string Ai_PlanPrompt(const std::string& size, const std::string& purpose, int maxStoreys, int sizeBudget) {
    return "Plan a " + size + " " + purpose + " building, at most " + std::to_string(maxStoreys) +
           " storeys, budget " + std::to_string(sizeBudget) + ".";
}

bool Ai_ParsePlanText(const std::string& text, PlanHints* out, std::string* reason) {
    if (text.empty() || text.back() != '\n') { Fail(reason, "no final newline"); return false; }
    std::string body = text.substr(0, text.size() - 1);
    std::vector<std::string> lines = Split(body, '\n');

    if (lines.size() < 2 || lines[0] != "plan v1 building surface") { Fail(reason, "bad header"); return false; }

    PlanHints h;
    std::string line = lines[1];
    if (line.rfind("intent ", 0) != 0) { Fail(reason, "bad intent line"); return false; }
    std::string val = line.substr(7);
    if (!WordOk(val)) { Fail(reason, "bad intent line"); return false; }
    h.purpose = val;

    int lastRank = -1;
    bool seen[9] = {false};
    int factCount = 0;

    for (size_t li = 2; li < lines.size(); ++li) {
        const std::string& line = lines[li];
        int rank = -1;

        // Check prefixes in the specified order.
        if (line.rfind("size ", 0) == 0) rank = 0;
        else if (line.rfind("storeys ", 0) == 0) rank = 1;
        else if (line.rfind("era ", 0) == 0) rank = 2;
        else if (line.rfind("wear ", 0) == 0) rank = 3;
        else if (line.rfind("budget ", 0) == 0) rank = 4;
        else if (line.rfind("building ", 0) == 0) rank = 5;
        else if (line.rfind("roof ", 0) == 0) rank = 6;
        else if (line.rfind("windows ", 0) == 0) rank = 7;
        else if (line.rfind("decor ", 0) == 0) rank = 8;
        else if (line.rfind("fact ", 0) == 0) rank = 9;

        if (rank < 0) { Fail(reason, "unknown line"); return false; }

        if (rank == 9) {
            if (factCount >= 4) { Fail(reason, "unknown line"); return false; }
            std::string rest = line.substr(5);
            size_t sp = rest.find(' ');
            if (sp == std::string::npos) { Fail(reason, "bad fact line"); return false; }
            std::string slot = rest.substr(0, sp);
            std::string ftext = rest.substr(sp + 1);
            if (!SlotOk(slot) || !TextOk(ftext)) { Fail(reason, "bad fact line"); return false; }
            h.facts.push_back({slot.substr(1), ftext});
            ++factCount;
            lastRank = 9;
            continue;
        }

        if (seen[rank] || rank <= lastRank) { Fail(reason, "unknown line"); return false; }
        seen[rank] = true;
        lastRank = rank;
        std::string val = line.substr(line.find(' ') + 1);

        switch (rank) {
            case 0:
                if (!WordOk(val)) { Fail(reason, "bad size line"); return false; }
                h.size = val;
                break;
            case 1:
                if (!NumOk(val, 99)) { Fail(reason, "bad storeys line"); return false; }
                h.storeys = std::atoi(val.c_str());
                break;
            case 2:
                if (val != "A" && val != "B" && val != "C") { Fail(reason, "bad era line"); return false; }
                h.era = val;
                break;
            case 3:
                if (val.size() != 1 || val[0] < '0' || val[0] > '9') { Fail(reason, "bad wear line"); return false; }
                h.wear10 = val[0] - '0';
                break;
            case 4:
                if (!NumOk(val, 99999)) { Fail(reason, "bad budget line"); return false; }
                h.budget = std::atoi(val.c_str());
                break;
            case 5:
                if (!WordOk(val)) { Fail(reason, "bad building line"); return false; }
                h.building = val;
                break;
            case 6:
                if (std::find(Ai_PlanV2Allowed("roof").begin(), Ai_PlanV2Allowed("roof").end(), val) == Ai_PlanV2Allowed("roof").end()) { Fail(reason, "bad roof line"); return false; }
                h.roof = val;
                break;
            case 7:
                if (std::find(Ai_PlanV2Allowed("windows").begin(), Ai_PlanV2Allowed("windows").end(), val) == Ai_PlanV2Allowed("windows").end()) { Fail(reason, "bad windows line"); return false; }
                h.windows = val;
                break;
            case 8:
                if (std::find(Ai_PlanV2Allowed("decor").begin(), Ai_PlanV2Allowed("decor").end(), val) == Ai_PlanV2Allowed("decor").end()) { Fail(reason, "bad decor line"); return false; }
                h.decor = val;
                break;
        }
    }

    *out = h;
    return true;
}

// Clamp parsed hints to the ctx: drop strings outside the ctx vocabulary, bound the numbers, keep ctx slots only.
// Never fails. An unset value (empty string, 0 storeys, -1 wear, 0 budget) stays unset.
void Ai_ClampPlanHints(PlanHints* hints, const PlanCtx& ctx) {
    if (!hints) return;
    auto drop = [](std::string& s, const std::vector<std::string>& vocab) {
        if (s.empty()) return;
        for (const std::string& w : vocab) if (s == w) return;
        s.clear();
    };
    drop(hints->purpose, ctx.purposes);
    drop(hints->size, ctx.sizes);
    drop(hints->era, ctx.eras);
    drop(hints->building, ctx.buildings);
    drop(hints->roof, ctx.roofs);
    drop(hints->windows, ctx.windows);
    drop(hints->decor, ctx.decor);
    if (hints->storeys != 0) {
        if (ctx.maxStoreys < 1) hints->storeys = 0;
        else hints->storeys = std::max(1, std::min(hints->storeys, ctx.maxStoreys));
    }
    if (hints->wear10 < -1) hints->wear10 = -1;
    if (hints->wear10 > 9) hints->wear10 = 9;
    if (hints->budget != 0) {
        if (ctx.sizeBudget <= 0) hints->budget = 0;
        else hints->budget = std::max(0, std::min(hints->budget, ctx.sizeBudget));
    }
    std::vector<std::pair<std::string, std::string>> kept;
    for (const auto& f : hints->facts) {
        bool known = false;
        for (const std::string& s : ctx.slots) if (f.first == s) known = true;
        if (!known) continue;
        kept.push_back({f.first, f.second.size() > 60 ? f.second.substr(0, 60) : f.second});
    }
    hints->facts.swap(kept);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
std::string ParseWhy(const std::string& text) {
    PlanHints h;
    std::string reason;
    if (Ai_ParsePlanText(text, &h, &reason)) return "";
    return reason;
}
}  // namespace

TEST(AiPlanText, RoundTrip) {
    std::string text = "plan v1 building surface\nintent farm\nsize small\nstoreys 3\nera B\nwear 7\nbudget 500\nbuilding mill\nfact @pit dig here\nfact @store near the well\n";
    PlanHints h;
    std::string why;
    ASSERT_TRUE(Ai_ParsePlanText(text, &h, &why)) << why;
    EXPECT_EQ(h.purpose, "farm");
    EXPECT_EQ(h.size, "small");
    EXPECT_EQ(h.storeys, 3);
    EXPECT_EQ(h.era, "B");
    EXPECT_EQ(h.wear10, 7);
    EXPECT_EQ(h.budget, 500);
    EXPECT_EQ(h.building, "mill");
    ASSERT_EQ(h.facts.size(), 2u);
    EXPECT_EQ(h.facts[0].first, "pit");
    EXPECT_EQ(h.facts[0].second, "dig here");
    EXPECT_EQ(h.facts[1].first, "store");
    EXPECT_EQ(h.facts[1].second, "near the well");
}

TEST(AiPlanText, Rejects) {
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent farm"), "no final newline");
    EXPECT_EQ(ParseWhy("plan v1 building surface\n"), "bad header");
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent 9farm\n"), "bad intent line");
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent farm\nstoreys 07\n"), "bad storeys line");
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent farm\nsize small\nintent mill\n"), "unknown line");
}

TEST(AiPlanText, V2FieldsParseAndReject) {
    PlanHints h;
    std::string why;
    ASSERT_TRUE(Ai_ParsePlanText("plan v1 building surface\nintent farm\nbuilding mill\nroof gable\nwindows high\ndecor low\nfact @pit dig\n", &h, &why)) << why;
    EXPECT_EQ(h.roof, "gable");
    EXPECT_EQ(h.windows, "high");
    EXPECT_EQ(h.decor, "low");
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent farm\nbuilding mill\nroof round\n"), "bad roof line");
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent farm\nbuilding mill\nwindows bright\n"), "bad windows line");
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent farm\nbuilding mill\ndecor fancy\n"), "bad decor line");
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent farm\nroof gable\nbuilding mill\n"), "unknown line");
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent farm\nbuilding mill\nroof gable\nroof hip\n"), "unknown line");
}

TEST(AiPlanClamp, V2FieldsDrop) {
    PlanCtx ctx;
    ctx.roofs = {"gable"};
    ctx.windows = {"low"};
    ctx.decor = {};
    PlanHints h;
    h.roof = "gable";
    h.windows = "high";
    h.decor = "low";
    Ai_ClampPlanHints(&h, ctx);
    EXPECT_EQ(h.roof, "gable");
    EXPECT_EQ(h.windows, "");
    EXPECT_EQ(h.decor, "");
}

TEST(AiPlanClamp, DropsAndClamps) {
    PlanCtx ctx;
    ctx.purposes = {"farm"};
    ctx.sizes = {"small"};
    ctx.eras = {"A"};
    ctx.buildings = {"mill"};
    ctx.slots = {"pit", "store"};
    ctx.maxStoreys = 3;
    ctx.sizeBudget = 500;
    PlanHints h;
    h.purpose = "farm";
    h.size = "huge";
    h.era = "C";
    h.building = "mill";
    h.storeys = 9;
    h.wear10 = 4;
    h.budget = 900;
    h.facts = {{"pit", "dig here"}, {"den", "x"}, {"store", std::string(80, 'a')}};
    Ai_ClampPlanHints(&h, ctx);
    EXPECT_EQ(h.purpose, "farm");
    EXPECT_EQ(h.size, "");        // "huge" is not in ctx.sizes
    EXPECT_EQ(h.era, "");         // "C" is not in ctx.eras
    EXPECT_EQ(h.building, "mill");
    EXPECT_EQ(h.storeys, 3);      // clamped to maxStoreys
    EXPECT_EQ(h.wear10, 4);
    EXPECT_EQ(h.budget, 500);     // lowered to sizeBudget
    ASSERT_EQ(h.facts.size(), 2u);  // "den" is not a ctx slot, so it is dropped
    EXPECT_EQ(h.facts[0].first, "pit");
    EXPECT_EQ(h.facts[0].second, "dig here");
    EXPECT_EQ(h.facts[1].first, "store");
    EXPECT_EQ(h.facts[1].second.size(), 60u);  // text cut to 60
    // An empty ctx: every string dropped, non-positive caps zero the numbers, unset stays unset.
    PlanCtx loose;
    PlanHints g;
    g.purpose = "farm";
    g.storeys = 2;
    g.budget = 300;
    g.facts = {{"pit", "x"}};
    Ai_ClampPlanHints(&g, loose);
    EXPECT_EQ(g.purpose, "");
    EXPECT_EQ(g.storeys, 0);
    EXPECT_EQ(g.budget, 0);
    EXPECT_EQ(g.wear10, -1);
    EXPECT_TRUE(g.facts.empty());
}

// Hand-written stand-in replies (#4124 slice 1): parser/clamp fixtures, eval material only, never a training target.

TEST(AiPlanFixtures, GoodRepliesParse) {
    struct Row { std::string text, purpose, size, era, building; int storeys, wear10, budget; int facts; };
    Row rows[] = {
        {"plan v1 building surface\nintent farm\nsize small\nstoreys 3\nera B\nwear 7\nbudget 500\nbuilding mill\nfact @pit dig here\n", "farm", "small", "B", "mill", 3, 7, 500, 1},
        {"plan v1 building surface\nintent mill\n", "mill", "", "", "", 0, -1, 0, 0},
        {"plan v1 building surface\nintent workshop\nsize medium\nera A\nbuilding forge\nfact @bench heat metal\nfact @door keep clear\n", "workshop", "medium", "A", "forge", 0, -1, 0, 2},
        {"plan v1 building surface\nintent storage\nsize large\nstoreys 1\nwear 0\nbuilding vault\n", "storage", "large", "", "vault", 1, 0, 0, 0},
        {"plan v1 building surface\nintent farm\nstoreys 99\nbudget 1\nfact @store a\nfact @pit b\nfact @door c\nfact @well d\n", "farm", "", "", "", 99, -1, 1, 4},
    };
    for (const Row& row : rows) {
        PlanHints h;
        std::string why;
        ASSERT_TRUE(Ai_ParsePlanText(row.text, &h, &why)) << why;
        EXPECT_EQ(h.purpose, row.purpose);
        EXPECT_EQ(h.size, row.size);
        EXPECT_EQ(h.era, row.era);
        EXPECT_EQ(h.building, row.building);
        EXPECT_EQ(h.storeys, row.storeys);
        EXPECT_EQ(h.wear10, row.wear10);
        EXPECT_EQ(h.budget, row.budget);
        EXPECT_EQ(h.facts.size(), static_cast<size_t>(row.facts));
    }
    // Row 1 keeps the parsed fact slot and text.
    PlanHints h;
    std::string why;
    ASSERT_TRUE(Ai_ParsePlanText(rows[0].text, &h, &why)) << why;
    EXPECT_EQ(h.facts[0].first, "pit");
    EXPECT_EQ(h.facts[0].second, "dig here");
    // Row 5 keeps all four fact slots in parse order.
    ASSERT_TRUE(Ai_ParsePlanText(rows[4].text, &h, &why)) << why;
    EXPECT_EQ(h.facts[0].first, "store");
    EXPECT_EQ(h.facts[1].first, "pit");
    EXPECT_EQ(h.facts[2].first, "door");
    EXPECT_EQ(h.facts[3].first, "well");
}

TEST(AiPlanFixtures, BadRepliesRejected) {
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent farm"), "no final newline");
    EXPECT_EQ(ParseWhy("plan 2 building surface\nintent farm\n"), "bad header");
    EXPECT_EQ(ParseWhy("plan v1 building surface\npurpose farm\n"), "bad intent line");
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent Farm!\n"), "bad intent line");
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent farm\nstoreys 3\nsize small\n"), "unknown line");
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent farm\nsize small\nsize big\n"), "unknown line");
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent farm\ncolour red\n"), "unknown line");
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent farm\nstoreys 03\n"), "bad storeys line");
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent farm\nera D\n"), "bad era line");
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent farm\nwear 10\n"), "bad wear line");
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent farm\nbudget 100000\n"), "bad budget line");
    EXPECT_EQ(ParseWhy("plan v1 building surface\nintent farm\nfact pit dig\n"), "bad fact line");
}

TEST(AiPlanFixtures, ClampFixtures) {
    PlanCtx ctx;
    ctx.purposes = {"farm", "mill"};
    ctx.sizes = {"small", "medium"};
    ctx.eras = {"A", "B"};
    ctx.buildings = {"mill", "forge"};
    ctx.slots = {"pit", "store", "door"};
    ctx.maxStoreys = 3;
    ctx.sizeBudget = 500;

    // (a) A fully in-vocabulary reply: every field stays as parsed.
    {
        PlanHints h;
        std::string why;
        ASSERT_TRUE(Ai_ParsePlanText("plan v1 building surface\nintent mill\n", &h, &why)) << why;
        Ai_ClampPlanHints(&h, ctx);
        EXPECT_EQ(h.purpose, "mill");
        EXPECT_EQ(h.size, "");
        EXPECT_EQ(h.era, "");
        EXPECT_EQ(h.building, "");
        EXPECT_EQ(h.storeys, 0);
        EXPECT_EQ(h.wear10, -1);
        EXPECT_EQ(h.budget, 0);
        EXPECT_EQ(h.facts.size(), 0u);
    }
    // (b) Out-of-vocab size is dropped, numbers clamp to the caps, the "den" fact is not a ctx slot.
    {
        PlanHints h;
        std::string why;
        ASSERT_TRUE(Ai_ParsePlanText("plan v1 building surface\nintent farm\nsize large\nstoreys 9\nbudget 900\nbuilding forge\nfact @den dig\nfact @pit keep\n", &h, &why)) << why;
        Ai_ClampPlanHints(&h, ctx);
        EXPECT_EQ(h.purpose, "farm");
        EXPECT_EQ(h.size, "");          // "large" is not in ctx.sizes
        EXPECT_EQ(h.storeys, 3);        // clamped to maxStoreys
        EXPECT_EQ(h.budget, 500);       // lowered to sizeBudget
        EXPECT_EQ(h.building, "forge");
        ASSERT_EQ(h.facts.size(), 1u);  // "den" is dropped, "pit" kept
        EXPECT_EQ(h.facts[0].first, "pit");
        EXPECT_EQ(h.facts[0].second, "keep");
    }
    // (c) An out-of-vocab purpose is dropped.
    {
        PlanHints h;
        std::string why;
        ASSERT_TRUE(Ai_ParsePlanText("plan v1 building surface\nintent dragon\n", &h, &why)) << why;
        Ai_ClampPlanHints(&h, ctx);
        EXPECT_EQ(h.purpose, "");       // "dragon" is not in ctx.purposes
    }
}
#endif  // RAYLIBGAME_UNIT_TESTS
