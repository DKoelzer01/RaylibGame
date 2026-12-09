// Grammar for constrained decoding of trade_reply_v1 and goal_lines_v1.
#include "llm/aigrammar.h"
#include <algorithm>
#include <map>
#include <set>
#include <string>
#include <vector>

namespace {
bool ValidItemId(const std::string& s) {
    if (s.empty()) return false;
    for (char c : s) {
        if (!((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_' || c == '-'))
            return false;
    }
    return true;
}

bool ValidInt(const AiJson& j) {
    return j.IsInt() && j.n >= 1 && j.n <= 999999999;
}

std::vector<std::string> UniqueStringArray(const AiJson& ctx, const char* key) {
    std::vector<std::string> result;
    const AiJson* arr = ctx.Get(key);
    if (!arr || arr->kind != AiJson::Arr) return result;
    std::set<std::string> seen;
    for (const AiJson& item : arr->arr) {
        if (item.kind != AiJson::Str) continue;
        if (!ValidItemId(item.s)) continue;
        if (seen.insert(item.s).second) result.push_back(item.s);
    }
    return result;
}

std::string GoalRangeText(long long lo, long long hi) {
    return "<" + std::to_string(lo) + "-" + std::to_string(hi) + ">";
}

std::string GoalRuleName(int n, int c, int i) {
    return "g" + std::to_string(n) + "_" + std::to_string(c) + "_" + std::to_string(i);
}

std::string GoalLiteralText(const std::string& text) {
    std::string result = "\"";
    for (char c : text) {
        if (c == '\n') result += "\\n";
        else if (c == '"') result += "\\\"";
        else if (c == '\\') result += "\\\\";
        else result += c;
    }
    result += "\"";
    return result;
}

std::string GoalRangeAlternatives(const std::vector<std::pair<long long, long long>>& ranges) {
    std::string result;
    for (const auto& range : ranges) {
        if (!result.empty()) result += " | ";
        result += GoalRangeText(range.first, range.second);
    }
    return result;
}

long long GoalCurrentWeight(const AiJson& ctx, const std::string& kind, const std::string& target) {
    const AiJson* current = ctx.Get("current");
    if (!current || current->kind != AiJson::Arr) return 0;
    for (const AiJson& item : current->arr) {
        if (item.kind != AiJson::Obj) continue;
        const AiJson* k = item.Get("kind");
        const AiJson* t = item.Get("target");
        const AiJson* w = item.Get("weight");
        if (!k || !t || !w) continue;
        if (k->kind != AiJson::Str || k->s != kind) continue;
        if (t->kind != AiJson::Str || t->s != target) continue;
        if (!w->IsInt()) continue;
        return static_cast<long long>(w->n);
    }
    return 0;
}

bool GoalWeightRange(long long cur, long long* lo, long long* hi) {
    *lo = std::max(0LL, cur - 30);
    *hi = std::min(100LL, cur + 30);
    return *lo <= *hi;
}

std::string GoalRuleBody(
    int n,
    int c,
    int i,
    const std::vector<std::string>& kinds,
    const std::vector<std::string>& targets,
    const AiJson& ctx) {
    std::vector<std::string> alts;
    alts.push_back("\"\"");
    std::string sep = n > 0 ? "\"\\n\" " : "";
    alts.push_back(sep + "\"say \" st");
    if (n < 3) {
        for (int j = i; j < static_cast<int>(kinds.size()); ++j) {
            for (const std::string& target : targets) {
                long long cur = GoalCurrentWeight(ctx, kinds[j], target);
                long long lo = 0, hi = 0;
                if (!GoalWeightRange(cur, &lo, &hi)) continue;
                std::vector<std::pair<long long, long long>> same;
                std::vector<std::pair<long long, long long>> changed;
                if (lo <= cur && cur <= hi) same.push_back({cur, cur});
                if (lo <= cur - 1) changed.push_back({lo, cur - 1});
                if (cur + 1 <= hi) changed.push_back({cur + 1, hi});

                const std::string prefix = "goal " + kinds[j] + " " + target + " ";
                if (!same.empty()) {
                    int c2 = c;
                    if (c2 <= 2) {
                        alts.push_back(sep + GoalLiteralText(prefix) + " (" + GoalRangeAlternatives(same) +
                                       ") \" \" days " + GoalRuleName(n + 1, c2, j + 1));
                    }
                }
                if (!changed.empty()) {
                    int c2 = c + 1;
                    if (c2 <= 2) {
                        alts.push_back(sep + GoalLiteralText(prefix) + " (" + GoalRangeAlternatives(changed) +
                                       ") \" \" days " + GoalRuleName(n + 1, c2, j + 1));
                    }
                }
            }
        }
    }

    std::string result;
    for (const std::string& alt : alts) {
        if (!result.empty()) result += " | ";
        result += alt;
    }
    return result;
}

void GoalCollectRefs(const std::string& body, std::set<std::string>* refs) {
    size_t pos = 0;
    while (pos < body.size()) {
        size_t g = body.find(" days g", pos);
        if (g == std::string::npos) break;
        g += 6;  // at the 'g' of the rule name (" days " is 6 bytes)
        size_t numEnd = g + 1;
        while (numEnd < body.size() && body[numEnd] >= '0' && body[numEnd] <= '9') ++numEnd;
        if (numEnd < body.size() && body[numEnd] == '_') {
            ++numEnd;
            while (numEnd < body.size() && body[numEnd] >= '0' && body[numEnd] <= '9') ++numEnd;
            if (numEnd < body.size() && body[numEnd] == '_') {
                ++numEnd;
                while (numEnd < body.size() && body[numEnd] >= '0' && body[numEnd] <= '9') ++numEnd;
                refs->insert(body.substr(g, numEnd - g));
            }
        }
        pos = numEnd;
    }
}

void GoalWalk(const std::string& name, const std::map<std::string, std::string>& bodies, std::set<std::string>* visited, std::vector<std::string>* order) {
    if (!visited->insert(name).second) return;
    order->push_back(name);
    auto it = bodies.find(name);
    if (it == bodies.end()) return;
    std::set<std::string> refs;
    GoalCollectRefs(it->second, &refs);
    for (const std::string& ref : refs) GoalWalk(ref, bodies, visited, order);
}

}  // namespace

bool AiGrammar_TradeText(const AiJson& ctx, std::string* text, std::string* err) {
    if (err) err->clear();
    if (!text) {
        if (err) *err = "null text pointer";
        return false;
    }

    const AiJson* items = ctx.Get("items");
    std::vector<const AiJson*> usable;
    if (items && items->kind == AiJson::Arr) {
        for (const AiJson& entry : items->arr) {
            if (entry.kind != AiJson::Obj) continue;
            const AiJson* id = entry.Get("id");
            const AiJson* side = entry.Get("side");
            const AiJson* qty = entry.Get("qty");
            const AiJson* lo = entry.Get("lo");
            const AiJson* hi = entry.Get("hi");
            if (!id || id->kind != AiJson::Str) continue;
            if (!ValidItemId(id->s)) continue;
            if (!side || side->kind != AiJson::Str) continue;
            if (side->s != "sell" && side->s != "buy") continue;
            if (!qty || !ValidInt(*qty)) continue;
            if (!lo || !lo->IsInt() || lo->n < 1 || lo->n > 999999999) continue;
            if (!hi || !hi->IsInt() || hi->n < 1 || hi->n > 999999999) continue;
            if (lo->n > hi->n) continue;
            usable.push_back(&entry);
        }
    }

    bool hasUsable = !usable.empty();

    // Build grammar text line by line, separated by "\n".
    std::string g;

    // root: drop accept alternative when no usable entries.
    if (hasUsable) {
        g += "root ::= \"{\\\"act\\\":\\\"\" ( \"accept\\\"\" restd | acts \"\\\"\" rest ) \"}\"";
    } else {
        g += "root ::= \"{\\\"act\\\":\\\"\" acts \"\\\"\" rest \"}\"";
    }

    g += "\nacts ::= \"greet\"|\"offer\"|\"counter\"|\"refuse\"|\"inform\"|\"warn\"|\"ask\"|\"chat\"|\"deflect\"|\"end\"";

    g += "\nhead ::= \",\\\"mood\\\":\\\"\" (\"warm\"|\"flat\"|\"wry\"|\"stern\"|\"wary\"|\"glad\") \"\\\",\\\"say\\\":[\" clause (\",\" clause)? \"],\\\"deal\\\":\"";

    if (hasUsable) {
        g += "\nrest ::= head (\"null\" | dealnn)";
        g += "\nrestd ::= head dealnn";
    } else {
        g += "\nrest ::= head \"null\"";
    }

    g += "\nclause ::= \"\\\"\" n p{0,59} \"\\\"\"";
    g += "\nn ::= [!#-\\x5b\\x5d-\\x7b\\x7d-~]";
    g += "\np ::= [ !#-\\x5b\\x5d-\\x7b\\x7d-~]";

    if (hasUsable) {
        g += "\ndealnn ::=";
        for (size_t i = 0; i < usable.size(); ++i) {
            const AiJson* entry = usable[i];
            const AiJson* id = entry->Get("id");
            const AiJson* side = entry->Get("side");
            const AiJson* qty = entry->Get("qty");
            const AiJson* lo = entry->Get("lo");
            const AiJson* hi = entry->Get("hi");

            std::string sideStr = side->s;
            std::string idStr = id->s;
            long long qtyVal = static_cast<long long>(qty->n);
            long long loVal = static_cast<long long>(lo->n);
            long long hiVal = static_cast<long long>(hi->n);

            std::string range = "<" + std::to_string(loVal) + "-" + std::to_string(hiVal) + ">";
            if (i > 0) {
                g += " |";
            }
            g += " ( \"{\\\"side\\\":\\\"" + sideStr + "\\\",\\\"item\\\":\\\"" + idStr
                 + "\\\",\\\"qty\\\":\" <1-" + std::to_string(qtyVal) + "> \",\\\"price\\\":\" " + range + " \"}\" )";
        }
    }

    *text = g;
    return true;
}

bool AiGrammar_GoalText(const AiJson& ctx, std::string* text, std::string* err) {
    if (err) err->clear();
    if (!text) {
        if (err) *err = "null text pointer";
        return false;
    }

    std::vector<std::string> kinds = UniqueStringArray(ctx, "kinds");
    std::vector<std::string> targets = UniqueStringArray(ctx, "targets");
    if (kinds.size() > 8) {
        if (err) *err = "too many kinds";
        return false;
    }
    if (targets.size() > 8) {
        if (err) *err = "too many targets";
        return false;
    }

    std::map<std::string, std::string> bodies;
    for (int n = 0; n <= 3; ++n) {
        for (int c = 0; c <= 2; ++c) {
            for (int i = 0; i <= static_cast<int>(kinds.size()); ++i) {
                std::string name = GoalRuleName(n, c, i);
                bodies[name] = GoalRuleBody(n, c, i, kinds, targets, ctx);
            }
        }
    }

    std::set<std::string> visited;
    std::vector<std::string> order;
    GoalWalk("g0_0_0", bodies, &visited, &order);

    std::string g;
    for (const std::string& name : order) {
        if (!g.empty()) g += "\n";
        g += name + " ::= " + bodies[name];
    }
    if (!g.empty()) g += "\n";
    g += "st ::= [ -~]{1,120}\ndays ::= <1-3650>\nroot ::= g0_0_0";
    *text = g;
    return true;
}

// Dispatch by grammar id: the two builders above, else false ("unknown grammar <id>").
bool AiGrammar_Text(const AiSchema& s, const AiJson& ctx, std::string* text, std::string* err) {
    if (err) err->clear();
    if (s.grammar == "trade_reply_v1") return AiGrammar_TradeText(ctx, text, err);
    if (s.grammar == "goal_lines_v1") return AiGrammar_GoalText(ctx, text, err);
    if (err) *err = "unknown grammar " + s.grammar;
    return false;
}

// Text then compile, rule `root`; a compile failure names the grammar the text came from.
bool AiGrammar_Compile(const AiSchema& s, const AiJson& ctx, LlmGrammar* out, std::string* err) {
    std::string text;
    if (!AiGrammar_Text(s, ctx, &text, err)) return false;
    if (!Gram_CompileText(text, "root", out, err)) {
        if (err) *err = "grammar " + s.grammar + ": " + *err;
        return false;
    }
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(AiGrammarTrade, MatchesValidTrade) {
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse(R"({"items":[{"id":"egg","side":"sell","qty":32,"lo":99,"hi":134},{"id":"shears","side":"buy","qty":4,"lo":148,"hi":229}]})", &ctx, &err)) << err;

    std::string text;
    ASSERT_TRUE(AiGrammar_TradeText(ctx, &text, &err)) << err;

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText(text, "root", &g, &err)) << err;

    EXPECT_TRUE(Gram_Matches(g, R"({"act":"offer","mood":"warm","say":["Two eggs, one silver twenty."],"deal":{"side":"sell","item":"egg","qty":2,"price":120}})"));
    EXPECT_TRUE(Gram_Matches(g, R"({"act":"chat","mood":"warm","say":["Two eggs, one silver twenty."],"deal":null})"));
}

TEST(AiGrammarTrade, RejectsInvalidTrade) {
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse(R"({"items":[{"id":"egg","side":"sell","qty":32,"lo":99,"hi":134},{"id":"shears","side":"buy","qty":4,"lo":148,"hi":229}]})", &ctx, &err)) << err;

    std::string text;
    ASSERT_TRUE(AiGrammar_TradeText(ctx, &text, &err)) << err;

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText(text, "root", &g, &err)) << err;

    EXPECT_FALSE(Gram_Matches(g, R"({"act":"offer","mood":"warm","say":["Two eggs"],"deal":{"side":"sell","item":"egg","qty":2,"price":135}})"));
    EXPECT_FALSE(Gram_Matches(g, R"({"act":"offer","mood":"warm","say":["Two eggs"],"deal":{"side":"sell","item":"egg","qty":33,"price":120}})"));
    EXPECT_FALSE(Gram_Matches(g, R"({"act":"offer","mood":"warm","say":["Two eggs"],"deal":{"side":"sell","item":"dragon","qty":2,"price":120}})"));
    EXPECT_FALSE(Gram_Matches(g, R"({"act":"offer","mood":"warm","say":["Two eggs"],"deal":{"side":"buy","item":"egg","qty":2,"price":120}})"));
    EXPECT_FALSE(Gram_Matches(g, R"({"act":"accept","mood":"warm","say":["Two eggs"],"deal":null})"));
    EXPECT_FALSE(Gram_Matches(g, R"({"deal":{"side":"sell","item":"egg","qty":2,"price":120},"act":"offer","mood":"warm","say":["Two eggs"]})"));
    EXPECT_FALSE(Gram_Matches(g, R"({"act":"offer","mood":"warm","say":["Two | eggs"],"deal":{"side":"sell","item":"egg","qty":2,"price":120}})"));
    EXPECT_FALSE(Gram_Matches(g, R"({"act":"offer","mood":"warm","say":[""],"deal":{"side":"sell","item":"egg","qty":2,"price":120}})"));
    std::string longClause(61, 'x');
    EXPECT_FALSE(Gram_Matches(g, R"({"act":"offer","mood":"warm","say":[")" + longClause + R"("],"deal":{"side":"sell","item":"egg","qty":2,"price":120}})"));
    EXPECT_FALSE(Gram_Matches(g, R"({"act":"offer","mood":"warm","say":["a","b","c"],"deal":{"side":"sell","item":"egg","qty":2,"price":120}})"));
}

TEST(AiGrammarTrade, EmptyContext) {
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse("{}", &ctx, &err)) << err;

    std::string text;
    ASSERT_TRUE(AiGrammar_TradeText(ctx, &text, &err)) << err;

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText(text, "root", &g, &err)) << err;

    EXPECT_TRUE(Gram_Matches(g, R"({"act":"chat","mood":"warm","say":["Two eggs"],"deal":null})"));
    EXPECT_FALSE(Gram_Matches(g, R"({"act":"accept","mood":"warm","say":["Two eggs"],"deal":null})"));
    EXPECT_FALSE(Gram_Matches(g, R"({"act":"chat","mood":"warm","say":["Two eggs"],"deal":{"side":"sell","item":"egg","qty":2,"price":120}})"));
}
TEST(AiGrammarGoal, MatchesSpecifiedGoalLines) {
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse(R"({"kinds":["stock_food","expand","avenge"],"targets":["Saltford","Dunpit","grain"],"current":[{"kind":"expand","target":"Dunpit","weight":40}]})", &ctx, &err)) << err;

    std::string text;
    ASSERT_TRUE(AiGrammar_GoalText(ctx, &text, &err)) << err;

    LlmGrammar g;
    ASSERT_TRUE(Gram_CompileText(text, "root", &g, &err)) << err;

    EXPECT_TRUE(Gram_Matches(g, ""));
    EXPECT_TRUE(Gram_Matches(g, "say Hold the line."));
    EXPECT_TRUE(Gram_Matches(g, "goal stock_food grain 30 10\ngoal expand Dunpit 60 5\nsay Hold the line."));
    EXPECT_TRUE(Gram_Matches(g, "goal expand Dunpit 70 5"));
    EXPECT_TRUE(Gram_Matches(g, "goal expand Dunpit 40 5"));
    EXPECT_FALSE(Gram_Matches(g, "goal expand Dunpit 71 5"));
    EXPECT_FALSE(Gram_Matches(g, "goal avenge Dunpit 10 10\ngoal expand Dunpit 40 5"));
    EXPECT_FALSE(Gram_Matches(g, "goal stock_food grain 5 5\ngoal expand Saltford 5 5\ngoal avenge Dunpit 5 5"));
    EXPECT_FALSE(Gram_Matches(g, "goal stock_food grain 5 5\ngoal expand Dunpit 5 5\ngoal avenge Dunpit 5 5\ngoal expand Saltford 5 5"));
    EXPECT_FALSE(Gram_Matches(g, "say a\nsay b"));
    EXPECT_FALSE(Gram_Matches(g, "goal conquer Dunpit 5 5"));
    EXPECT_FALSE(Gram_Matches(g, "goal expand Atlantis 5 5"));
    EXPECT_FALSE(Gram_Matches(g, "goal stock_food grain 5 0"));
    EXPECT_FALSE(Gram_Matches(g, "goal stock_food grain 5 3651"));
    EXPECT_FALSE(Gram_Matches(g, "goal stock_food grain 05 5"));
    EXPECT_FALSE(Gram_Matches(g, "say " + std::string(121, 'a')));
    EXPECT_FALSE(Gram_Matches(g, "say"));
    EXPECT_FALSE(Gram_Matches(g, "say \n"));
}

TEST(AiGrammarGoal, RejectsTooManyKinds) {
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse(R"({"kinds":["k1","k2","k3","k4","k5","k6","k7","k8","k9"],"targets":["Saltford"]})", &ctx, &err)) << err;

    std::string text;
    EXPECT_FALSE(AiGrammar_GoalText(ctx, &text, &err));
    EXPECT_NE(err.find("too many"), std::string::npos) << err;
}

TEST(AiGrammarDispatch, CompilesKnownIds) {
    const char* const ids[] = {"trade_reply", "goal_lines"};
    for (const char* id : ids) {
        AiSchema s;
        std::string err;
        ASSERT_TRUE(AiSchema_Load(id, &s, &err)) << id << ": " << err;
        AiJson ctx;
        ASSERT_TRUE(AiJson_Parse("{}", &ctx, &err)) << err;

        LlmGrammar g;
        ASSERT_TRUE(AiGrammar_Compile(s, ctx, &g, &err)) << id << ": " << err;
        // goal_lines' fallback is the empty string, so the grammar must accept it.
        if (s.id == "goal_lines") EXPECT_TRUE(Gram_Matches(g, "")) << id;
        if (s.id == "trade_reply")
            EXPECT_TRUE(Gram_Matches(g, R"({"act":"chat","mood":"flat","say":["Not today, friend."],"deal":null})")) << id;
    }
}

TEST(AiGrammarDispatch, UnknownGrammarId) {
    AiSchema s;
    s.grammar = "nope";
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse("{}", &ctx, &err)) << err;

    LlmGrammar g;
    EXPECT_FALSE(AiGrammar_Compile(s, ctx, &g, &err));
    EXPECT_NE(err.find("unknown grammar"), std::string::npos) << err;
}
#endif  // RAYLIBGAME_UNIT_TESTS
