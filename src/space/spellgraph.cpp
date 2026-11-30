#include "spellgraph.h"
#include "spelltokens.h"

#include <algorithm>
#include <cstdlib>

namespace {
bool Fail(std::string* error, const char* what) { if (error) *error = what; return false; }

std::vector<std::string> Split(const std::string& s, char sep) {
    std::vector<std::string> out;
    size_t a = 0;
    for (;;) {
        const size_t b = s.find(sep, a);
        out.push_back(s.substr(a, b == std::string::npos ? std::string::npos : b - a));
        if (b == std::string::npos) return out;
        a = b + 1;
    }
}

// Reads 1-3 decimal digits at s[i], advancing i. False when there are none or more than three.
bool Digits(const std::string& s, size_t& i, int& v) {
    const size_t a = i;
    v = 0;
    while (i < s.size() && s[i] >= '0' && s[i] <= '9') { v = v * 10 + (s[i] - '0'); ++i; if (i - a > 3) return false; }
    return i > a;
}

bool ParseNode(const std::string& s, GraphNode& n, std::string* error) {
    if (s.size() < 2) return Fail(error, "BadFormat");
    n.token = SpellTokens_FindCode(s.substr(0, 2));
    if (n.token < 0) return Fail(error, "UnknownToken");
    size_t i = 2;
    if (i < s.size() && s[i] == ':') {
        ++i;
        if (!Digits(s, i, n.param) || n.param < 1 || n.param > 999) return Fail(error, "BadFormat");
    }
    if (i < s.size() && s[i] == '@') {
        ++i;
        if (!Digits(s, i, n.x) || i >= s.size() || s[i] != '_') return Fail(error, "BadFormat");
        ++i;
        if (!Digits(s, i, n.y)) return Fail(error, "BadFormat");
        if (n.x > kGraphMaxCell || n.y > kGraphMaxCell) return Fail(error, "BadFormat");
    }
    return i == s.size() ? true : Fail(error, "BadFormat");
}

bool ParseWire(const std::string& s, GraphWire& w, std::string* error) {
    size_t i = 0;
    if (!Digits(s, i, w.from) || i >= s.size() || s[i] != '.') return Fail(error, "BadFormat");
    ++i;
    if (!Digits(s, i, w.pin) || i >= s.size() || s[i] != '-') return Fail(error, "BadFormat");
    ++i;
    if (!Digits(s, i, w.to) || i != s.size()) return Fail(error, "BadFormat");
    return w.pin < kGraphMaxPins ? true : Fail(error, "BadFormat");
}
}

bool SpellGraph_Parse(const std::string& text, SpellGraph& out, std::string* error) {
    if ((int)text.size() > kGraphMaxChars) return Fail(error, "TooLong");
    const std::vector<std::string> parts = Split(text, '/');
    if (parts.size() != 3) return Fail(error, "BadFormat");
    if (parts[0] != "g1") return Fail(error, parts[0].size() >= 2 && parts[0][0] == 'g' ? "UnknownVersion" : "BadFormat");
    SpellGraph g;
    if (parts[1].empty()) return Fail(error, "BadFormat");
    const std::vector<std::string> nodes = Split(parts[1], ',');
    if ((int)nodes.size() > kGraphMaxNodes) return Fail(error, "TooLong");
    for (const std::string& s : nodes) {
        GraphNode n;
        if (!ParseNode(s, n, error)) return false;
        g.nodes.push_back(n);
    }
    if (SpellTokens_All()[g.nodes[0].token].cls != TokenClass::Root) return Fail(error, "BadFormat");
    if (!parts[2].empty()) {
        const std::vector<std::string> wires = Split(parts[2], ',');
        if ((int)wires.size() > kGraphMaxWires) return Fail(error, "TooLong");
        for (const std::string& s : wires) {
            GraphWire w;
            if (!ParseWire(s, w, error)) return false;
            if (w.from >= (int)g.nodes.size() || w.to >= (int)g.nodes.size()) return Fail(error, "BadFormat");
            g.wires.push_back(w);
        }
    }
    out = std::move(g);
    return true;
}

std::string SpellGraph_Text(const SpellGraph& g) {
    std::string s = "g1/";
    for (size_t i = 0; i < g.nodes.size(); ++i) {
        const GraphNode& n = g.nodes[i];
        if (i) s += ',';
        s += SpellTokens_All()[n.token].code;
        if (n.param > 0) s += ":" + std::to_string(n.param);
        if (n.x >= 0) s += "@" + std::to_string(n.x) + "_" + std::to_string(n.y);
    }
    s += '/';
    std::vector<GraphWire> w = g.wires;
    std::stable_sort(w.begin(), w.end(), [](const GraphWire& a, const GraphWire& b) { return a.from != b.from ? a.from < b.from : a.pin < b.pin; });
    for (size_t i = 0; i < w.size(); ++i) {
        if (i) s += ',';
        s += std::to_string(w[i].from) + "." + std::to_string(w[i].pin) + "-" + std::to_string(w[i].to);
    }
    return s;
}

bool SpellGraph_FromLegacy(const std::string& text, SpellGraph& out) {
    const std::vector<std::string> parts = Split(text, ':');
    if (parts.empty() || parts.size() > 3) return false;
    const int root = SpellTokens_Root();
    const int shape = SpellTokens_Find(parts[0]);
    if (root < 0 || shape < 0 || SpellTokens_All()[shape].cls != TokenClass::Carrier) return false;
    std::vector<int> effects, mods;
    for (size_t p = 1; p < parts.size(); ++p) {
        for (const std::string& id : Split(parts[p], '+')) {
            const int t = SpellTokens_Find(id);
            if (t < 0) return false;
            const TokenClass c = SpellTokens_All()[t].cls;
            if (p == 1 && c == TokenClass::Effect) effects.push_back(t);
            else if (p == 2 && c == TokenClass::Modifier) mods.push_back(t);
            else return false;
        }
    }
    SpellGraph g;
    int x = 1;
    auto add = [&](int token, int y) { GraphNode n; n.token = token; n.x = x; n.y = y; g.nodes.push_back(n); return (int)g.nodes.size() - 1; };
    int prev = add(root, 4);
    for (int m : mods) { x += 7; const int n = add(m, 4); g.wires.push_back({ prev, 0, n }); prev = n; }
    x += 7;
    const int carrier = add(shape, 4);
    g.wires.push_back({ prev, 0, carrier });
    x += 7;
    int y = 4;
    for (int e : effects) { const int n = add(e, y); g.wires.push_back({ carrier, 0, n }); y += 4; }
    out = std::move(g);
    return true;
}

SpellGraph SpellGraph_Starter() {
    SpellGraph g;
    SpellGraph_FromLegacy("touch:burn", g);
    return g;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2591): the text form parses and prints canonically, and refuses what is not well formed ----
#include "mana.h"
#include <gtest/gtest.h>

namespace {
void Load() {
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
}
const char* const kPlaytest = "g1/rt@1_4,pw@6_4,to@11_4,bu@16_2,oh@16_6,se@21_6,he@26_6/0.0-1,1.0-2,2.0-3,2.1-4,4.0-5,5.0-6";
std::string ErrorOf(const std::string& text) {
    SpellGraph g; std::string e;
    EXPECT_FALSE(SpellGraph_Parse(text, g, &e)) << text;
    return e;
}
}

TEST(SpellGraph, ParsesThePlaytestSpell) {
    Load();
    SpellGraph g; std::string e;
    ASSERT_TRUE(SpellGraph_Parse(kPlaytest, g, &e)) << e;
    EXPECT_EQ(g.nodes.size(), 7u);
    EXPECT_EQ(g.wires.size(), 6u);
    EXPECT_EQ(g.nodes[3].x, 16);
    EXPECT_EQ(g.nodes[3].y, 2);
    EXPECT_EQ(SpellGraph_Text(g), kPlaytest);
    EXPECT_EQ(std::string(kPlaytest).size(), 92u);
}

TEST(SpellGraph, TextIsCanonicalAndIdempotent) {
    Load();
    SpellGraph g;
    ASSERT_TRUE(SpellGraph_Parse("g1/rt,to,bu,li/2.0-3,0.0-1,1.0-2", g));
    const std::string t = SpellGraph_Text(g);
    EXPECT_EQ(t, "g1/rt,to,bu,li/0.0-1,1.0-2,2.0-3") << "wires sort by (from, pin)";
    SpellGraph again;
    ASSERT_TRUE(SpellGraph_Parse(t, again));
    EXPECT_EQ(SpellGraph_Text(again), t);
    ASSERT_TRUE(SpellGraph_Parse(t, g));
    EXPECT_TRUE(g == again);
}

TEST(SpellGraph, ParametersAndAGraphWithoutWiresRoundTrip) {
    Load();
    SpellGraph g;
    ASSERT_TRUE(SpellGraph_Parse("g1/rt/", g));
    EXPECT_EQ(SpellGraph_Text(g), "g1/rt/");
    ASSERT_TRUE(SpellGraph_Parse("g1/rt,rp:3@4_5/0.0-1", g));
    EXPECT_EQ(g.nodes[1].param, 3);
    EXPECT_EQ(SpellGraph_Text(g), "g1/rt,rp:3@4_5/0.0-1");
}

TEST(SpellGraph, StarterTextIsExact) {
    Load();
    EXPECT_EQ(SpellGraph_Text(SpellGraph_Starter()), "g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2");
}

TEST(SpellGraph, RejectsUnknownVersion) {
    Load();
    EXPECT_EQ(ErrorOf("g2/rt/"), "UnknownVersion");
    EXPECT_EQ(ErrorOf("x1/rt/"), "BadFormat");
}

TEST(SpellGraph, RejectsTooLongBeforeAnythingElse) {
    Load();
    EXPECT_EQ(ErrorOf(std::string("zz") + std::string(399, 'q')), "TooLong") << "401 characters, whatever they say";
}

TEST(SpellGraph, RejectsMoreThan32NodesAnd64Wires) {
    Load();
    std::string nodes = "rt";
    for (int i = 0; i < 32; ++i) nodes += ",bu";   // 33 nodes, 98 characters
    EXPECT_EQ(ErrorOf("g1/" + nodes + "/"), "TooLong");
    std::string wires = "0.0-1";
    for (int i = 0; i < 64; ++i) wires += ",0.0-1";   // 65 wires, 389 characters
    EXPECT_EQ(ErrorOf("g1/rt,bu/" + wires), "TooLong");
}

TEST(SpellGraph, RejectsMalformedPieces) {
    Load();
    EXPECT_EQ(ErrorOf("g1/rt,bu/0.0-5"), "BadFormat") << "a wire to a node that is not there";
    EXPECT_EQ(ErrorOf("g1/rt,bu/9.0-1"), "BadFormat");
    EXPECT_EQ(ErrorOf("g1/rt@256_4/"), "BadFormat") << "position over 255";
    EXPECT_EQ(ErrorOf("g1/rt:1000/"), "BadFormat") << "parameter over 999";
    EXPECT_EQ(ErrorOf("g1/rt,zz/0.0-1"), "UnknownToken");
    EXPECT_EQ(ErrorOf("g1//"), "BadFormat") << "no nodes";
    EXPECT_EQ(ErrorOf("g1/rt/0.0"), "BadFormat");
    EXPECT_EQ(ErrorOf("g1/rt"), "BadFormat") << "no wire part";
}

TEST(SpellGraph, RejectsAFirstNodeThatIsNotTheRoot) {
    Load();
    EXPECT_EQ(ErrorOf("g1/to,bu/0.0-1"), "BadFormat");
}

TEST(SpellGraph, FromLegacyMakesTheSameGraphAsTheStarter) {
    Load();
    SpellGraph g;
    ASSERT_TRUE(SpellGraph_FromLegacy("touch:burn", g));
    EXPECT_TRUE(g == SpellGraph_Starter());
    ASSERT_EQ(g.nodes.size(), 3u);
    EXPECT_EQ(g.wires.size(), 2u);
}

TEST(SpellGraph, FromLegacyKeepsModifiersInOrderAndEffectsInWireOrder) {
    Load();
    SpellGraph g;
    ASSERT_TRUE(SpellGraph_FromLegacy("touch:burn+light:power+range", g));
    // root, power, range, touch, burn, light
    ASSERT_EQ(g.nodes.size(), 6u);
    EXPECT_EQ(g.nodes[1].token, SpellTokens_Find("power"));
    EXPECT_EQ(g.nodes[2].token, SpellTokens_Find("range"));
    EXPECT_EQ(g.nodes[3].token, SpellTokens_Find("touch"));
    EXPECT_EQ(g.nodes[4].token, SpellTokens_Find("burn"));
    EXPECT_EQ(g.nodes[5].token, SpellTokens_Find("light"));
    EXPECT_EQ(SpellGraph_Text(g), "g1/rt@1_4,pw@8_4,rg@15_4,to@22_4,bu@29_4,li@29_8/0.0-1,1.0-2,2.0-3,3.0-4,3.0-5");
    SpellGraph back;
    ASSERT_TRUE(SpellGraph_Parse(SpellGraph_Text(g), back));
    EXPECT_TRUE(g == back);
}

TEST(SpellGraph, FromLegacyRefusesWhatTheGrammarDoesNotHaveYet) {
    Load();
    SpellGraph g = SpellGraph_Starter();
    const SpellGraph before = g;
    EXPECT_FALSE(SpellGraph_FromLegacy("projectile:burn", g)) << "no projectile carrier in phase 1";
    EXPECT_FALSE(SpellGraph_FromLegacy("touch:nonsense", g));
    EXPECT_FALSE(SpellGraph_FromLegacy("touch:burn:burn", g)) << "an effect where a modifier belongs";
    EXPECT_FALSE(SpellGraph_FromLegacy("burn:burn", g)) << "an effect is not a shape";
    EXPECT_TRUE(g == before) << "a failed conversion leaves out alone";
}

TEST(SpellGraph, FailedParseLeavesOutUnchanged) {
    Load();
    SpellGraph g = SpellGraph_Starter();
    const SpellGraph before = g;
    EXPECT_FALSE(SpellGraph_Parse("g1/rt,bu/0.0-7", g));
    EXPECT_TRUE(g == before);
}
#endif
