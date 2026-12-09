// Grammar for constrained decoding of trade_reply_v1 and goal_lines_v1.
#include "llm/aigrammar.h"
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
#endif  // RAYLIBGAME_UNIT_TESTS
