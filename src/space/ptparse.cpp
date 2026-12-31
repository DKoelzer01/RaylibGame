#include "ptparse.h"
#include <algorithm>
#include <cctype>
#include <set>
#include <sstream>
#include <vector>

static std::string Trim(const std::string& s) {
    size_t start = 0;
    while (start < s.size() && (s[start] == ' ' || s[start] == '\t' || s[start] == '\r' || s[start] == '\n')) ++start;
    size_t end = s.size();
    while (end > start && (s[end - 1] == ' ' || s[end - 1] == '\t' || s[end - 1] == '\r' || s[end - 1] == '\n')) --end;
    return s.substr(start, end - start);
}

static std::string ToLower(const std::string& s) {
    std::string r = s;
    for (auto& c : r) c = (char)std::tolower((unsigned char)c);
    return r;
}

static bool AllDigits(const std::string& s) {
    if (s.empty()) return false;
    for (char c : s) if (!std::isdigit((unsigned char)c)) return false;
    return true;
}

// s is all digits, of any length (model output is untrusted): the count clamped to 1..hi, never throwing.
static int ClampedCount(const std::string& s, int hi) {
    int n = 0;
    for (char c : s) n = std::min(n * 10 + (c - '0'), hi);
    return std::max(n, 1);
}

static bool IsKnownVerb(const std::string& v) {
    static const std::set<std::string> kVerbs = {
        "goto", "gather", "mine", "craft", "equip", "place", "insert",
        "take", "use", "eat", "wait", "read", "note"
    };
    return kVerbs.count(v) > 0;
}

bool PtParse_Action(const std::string& line, PtAction& out, std::string& err) {
    // Rule 1: trim
    std::string trimmed = Trim(line);
    if (trimmed.empty()) { err = "empty"; return false; }

    // Rule 2: strip leading "ACT:" (case-insensitive) and trim again
    std::string lower4 = ToLower(trimmed.substr(0, std::min<size_t>(4, trimmed.size())));
    if (trimmed.size() >= 4 && lower4 == "act:") {
        trimmed = Trim(trimmed.substr(4));
        if (trimmed.empty()) { err = "empty"; return false; }
    }

    // Rule 3: split on spaces into tokens
    std::vector<std::string> tokens;
    {
        std::istringstream iss(trimmed);
        std::string tok;
        while (iss >> tok) tokens.push_back(tok);
    }
    if (tokens.empty()) { err = "empty"; return false; }

    std::string verb = ToLower(tokens[0]);
    if (!IsKnownVerb(verb)) { err = "unknown_verb"; return false; }

    // Rule 4: reset out
    out.verb = verb;
    out.a.clear();
    out.b.clear();
    out.n = 1;

    // Rule 5: special case note
    if (verb == "note") {
        size_t pos = 0;
        // find end of first token in trimmed (after ACT: strip)
        while (pos < trimmed.size() && trimmed[pos] != ' ' && trimmed[pos] != '\t') ++pos;
        std::string rest = Trim(trimmed.substr(pos));
        if (rest.empty()) { err = "missing_arg"; return false; }
        if (rest.size() > 200) rest = rest.substr(0, 200);
        out.a = rest;
        return true;
    }

    // Rule 6: for all other verbs
    std::vector<std::string> remaining(tokens.begin() + 1, tokens.end());
    for (auto& t : remaining) t = ToLower(t);

    if (verb == "wait") {
        // wait: single numeric token is n (clamped 1..300); no tokens -> n=60
        if (!remaining.empty() && AllDigits(remaining[0])) {
            out.n = ClampedCount(remaining[0], 300);
            remaining.erase(remaining.begin());
            if (!remaining.empty()) out.a = remaining[0];
        } else if (remaining.empty()) {
            out.n = 60;
        } else {
            out.n = 1;
            out.a = remaining[0];
        }
        // wait needs nothing
        return true;
    }

    // If the LAST remaining token is all digits (and there is at least one token before it), it is n
    if (!remaining.empty() && AllDigits(remaining.back()) && remaining.size() >= 2) {
        out.n = ClampedCount(remaining.back(), 999);
        remaining.pop_back();
    }

    // a = first remaining token
    if (!remaining.empty()) out.a = remaining[0];

    // b = second remaining token joined with any further tokens by a single space
    if (remaining.size() >= 2) {
        std::string joined = remaining[1];
        for (size_t i = 2; i < remaining.size(); ++i) joined += " " + remaining[i];
        out.b = joined;
    }

    // Rule 7: required args
    if (verb == "goto" || verb == "gather" || verb == "mine" || verb == "craft" ||
        verb == "equip" || verb == "place" || verb == "eat" || verb == "take" || verb == "read") {
        if (out.a.empty()) { err = "missing_arg"; return false; }
    }
    if (verb == "insert" || verb == "use") {
        if (out.a.empty() || out.b.empty()) { err = "missing_arg"; return false; }
    }

    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(PtParse, Good13) {
    struct Line { const char* text; const char* verb; };
    const Line lines[] = {
        { "goto machine campfire", "goto" },
        { "gather tree 4", "gather" },
        { "mine any_stone 8", "mine" },
        { "craft stone_pickaxe 2", "craft" },
        { "equip pickaxe", "equip" },
        { "place campfire", "place" },
        { "insert campfire any_log 3", "insert" },
        { "take log", "take" },
        { "use campfire strike", "use" },
        { "eat bread", "eat" },
        { "wait 300", "wait" },
        { "read recipe campfire", "read" },
        { "note Clay is south of home.", "note" },
    };
    for (const auto& l : lines) {
        PtAction a;
        std::string err;
        EXPECT_TRUE(PtParse_Action(l.text, a, err)) << "line: " << l.text;
        EXPECT_EQ(a.verb, l.verb) << "line: " << l.text;
    }
}

TEST(PtParse, Examples) {
    PtAction a; std::string err;

    // "gather tree 4" -> verb gather a=tree n=4
    EXPECT_TRUE(PtParse_Action("gather tree 4", a, err));
    EXPECT_EQ(a.verb, "gather"); EXPECT_EQ(a.a, "tree"); EXPECT_EQ(a.n, 4); EXPECT_EQ(a.b, "");

    // "ACT: gather tree 4" same
    EXPECT_TRUE(PtParse_Action("ACT: gather tree 4", a, err));
    EXPECT_EQ(a.verb, "gather"); EXPECT_EQ(a.a, "tree"); EXPECT_EQ(a.n, 4); EXPECT_EQ(a.b, "");

    // "GATHER Tree" -> verb gather a=tree n=1
    EXPECT_TRUE(PtParse_Action("GATHER Tree", a, err));
    EXPECT_EQ(a.verb, "gather"); EXPECT_EQ(a.a, "tree"); EXPECT_EQ(a.n, 1); EXPECT_EQ(a.b, "");

    // "craft stone_pickaxe 2" -> a=stone_pickaxe n=2
    EXPECT_TRUE(PtParse_Action("craft stone_pickaxe 2", a, err));
    EXPECT_EQ(a.verb, "craft"); EXPECT_EQ(a.a, "stone_pickaxe"); EXPECT_EQ(a.n, 2); EXPECT_EQ(a.b, "");

    // "insert campfire any_log 3" -> a=campfire b=any_log n=3
    EXPECT_TRUE(PtParse_Action("insert campfire any_log 3", a, err));
    EXPECT_EQ(a.verb, "insert"); EXPECT_EQ(a.a, "campfire"); EXPECT_EQ(a.b, "any_log"); EXPECT_EQ(a.n, 3);

    // "goto machine campfire" -> a=machine b=campfire
    EXPECT_TRUE(PtParse_Action("goto machine campfire", a, err));
    EXPECT_EQ(a.verb, "goto"); EXPECT_EQ(a.a, "machine"); EXPECT_EQ(a.b, "campfire"); EXPECT_EQ(a.n, 1);

    // "use campfire strike" -> a=campfire b=strike
    EXPECT_TRUE(PtParse_Action("use campfire strike", a, err));
    EXPECT_EQ(a.verb, "use"); EXPECT_EQ(a.a, "campfire"); EXPECT_EQ(a.b, "strike"); EXPECT_EQ(a.n, 1);

    // "use campfire pick copper_ore" -> a=campfire b="pick copper_ore"
    EXPECT_TRUE(PtParse_Action("use campfire pick copper_ore", a, err));
    EXPECT_EQ(a.verb, "use"); EXPECT_EQ(a.a, "campfire"); EXPECT_EQ(a.b, "pick copper_ore"); EXPECT_EQ(a.n, 1);

    // "mine any_stone 8" -> a=any_stone n=8
    EXPECT_TRUE(PtParse_Action("mine any_stone 8", a, err));
    EXPECT_EQ(a.verb, "mine"); EXPECT_EQ(a.a, "any_stone"); EXPECT_EQ(a.n, 8); EXPECT_EQ(a.b, "");

    // "note Clay is south of home." -> a="Clay is south of home."
    EXPECT_TRUE(PtParse_Action("note Clay is south of home.", a, err));
    EXPECT_EQ(a.verb, "note"); EXPECT_EQ(a.a, "Clay is south of home."); EXPECT_EQ(a.n, 1); EXPECT_EQ(a.b, "");

    // "fly moon" -> unknown_verb
    EXPECT_FALSE(PtParse_Action("fly moon", a, err));
    EXPECT_EQ(err, "unknown_verb");

    // "craft" -> missing_arg
    EXPECT_FALSE(PtParse_Action("craft", a, err));
    EXPECT_EQ(err, "missing_arg");

    // "gather tree 5000" -> n=999
    EXPECT_TRUE(PtParse_Action("gather tree 5000", a, err));
    EXPECT_EQ(a.verb, "gather"); EXPECT_EQ(a.a, "tree"); EXPECT_EQ(a.n, 999);

    // wait 300 -> n=300, a empty
    EXPECT_TRUE(PtParse_Action("wait 300", a, err));
    EXPECT_EQ(a.verb, "wait"); EXPECT_EQ(a.n, 300); EXPECT_EQ(a.a, "");

    // wait 300 campfire -> n=300, a="campfire"
    EXPECT_TRUE(PtParse_Action("wait 300 campfire", a, err));
    EXPECT_EQ(a.verb, "wait"); EXPECT_EQ(a.n, 300); EXPECT_EQ(a.a, "campfire");

    // wait campfire -> n=1, a="campfire"
    EXPECT_TRUE(PtParse_Action("wait campfire", a, err));
    EXPECT_EQ(a.verb, "wait"); EXPECT_EQ(a.n, 1); EXPECT_EQ(a.a, "campfire");

    // wait alone -> n=60
    EXPECT_TRUE(PtParse_Action("wait", a, err));
    EXPECT_EQ(a.verb, "wait"); EXPECT_EQ(a.n, 60); EXPECT_EQ(a.a, "");

    // read recipe campfire: a="recipe", b="campfire"
    EXPECT_TRUE(PtParse_Action("read recipe campfire", a, err));
    EXPECT_EQ(a.verb, "read"); EXPECT_EQ(a.a, "recipe"); EXPECT_EQ(a.b, "campfire"); EXPECT_EQ(a.n, 1);

    // read quests -> fine with b empty
    EXPECT_TRUE(PtParse_Action("read quests", a, err));
    EXPECT_EQ(a.verb, "read"); EXPECT_EQ(a.a, "quests"); EXPECT_EQ(a.b, ""); EXPECT_EQ(a.n, 1);
}

TEST(PtParse, HugeCount) {
    PtAction a; std::string err;
    ASSERT_TRUE(PtParse_Action("gather tree 99999999999999999999", a, err));
    EXPECT_EQ(a.n, 999); EXPECT_EQ(a.a, "tree");
    ASSERT_TRUE(PtParse_Action("wait 99999999999999999999", a, err));
    EXPECT_EQ(a.n, 300);
    ASSERT_TRUE(PtParse_Action("gather tree 0000000000000000000005", a, err));
    EXPECT_EQ(a.n, 5);
    ASSERT_TRUE(PtParse_Action("gather tree 0", a, err));
    EXPECT_EQ(a.n, 1);
}

TEST(PtParse, Errors) {
    PtAction a; std::string err;

    // fly moon -> unknown_verb
    EXPECT_FALSE(PtParse_Action("fly moon", a, err));
    EXPECT_EQ(err, "unknown_verb");

    // craft -> missing_arg
    EXPECT_FALSE(PtParse_Action("craft", a, err));
    EXPECT_EQ(err, "missing_arg");

    // empty string
    EXPECT_FALSE(PtParse_Action("", a, err));
    EXPECT_EQ(err, "empty");

    // "   "
    EXPECT_FALSE(PtParse_Action("   ", a, err));
    EXPECT_EQ(err, "empty");

    // "insert campfire" -> missing_arg (needs a and b)
    EXPECT_FALSE(PtParse_Action("insert campfire", a, err));
    EXPECT_EQ(err, "missing_arg");
}
#endif
