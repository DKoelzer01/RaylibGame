#include "llm/aischema.h"

namespace {
// Short reason for *reason (it may be null: callers that only branch on the bool pass nullptr).
void Fail(std::string* reason, const char* text) { if (reason) *reason = text; }
const char* const kActs[] = {"greet","offer","counter","accept","refuse","inform","warn","ask","chat","deflect","end"};
const char* const kMoods[] = {"warm","flat","wry","stern","wary","glad"};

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
bool InArr(const std::string& v, const char* const* list, int n) {
    for (int i = 0; i < n; ++i) if (v == list[i]) return true;
    return false;
}
// item: 2..32 chars, first [a-z], rest [a-z0-9_].
bool ItemOk(const std::string& s) {
    if (s.size() < 2 || s.size() > 32) return false;
    if (s[0] < 'a' || s[0] > 'z') return false;
    for (size_t i = 1; i < s.size(); ++i) {
        char c = s[i];
        if ((c < 'a' || c > 'z') && (c < '0' || c > '9') && c != '_') return false;
    }
    return true;
}
// DigitsOk: 1..maxDigits digits, first 1-9.
bool DigitsOk(const std::string& s, int maxDigits) {
    if (s.empty() || static_cast<int>(s.size()) > maxDigits) return false;
    if (s[0] < '1' || s[0] > '9') return false;
    for (size_t i = 1; i < s.size(); ++i) if (s[i] < '0' || s[i] > '9') return false;
    return true;
}
// One speech clause: 2..70 chars, first [A-Za-z'], rest [A-Za-z ,.;!?'-].
bool ClauseOk(const std::string& s) {
    if (s.size() < 2 || s.size() > 70) return false;
    if (!((s[0] >= 'A' && s[0] <= 'Z') || (s[0] >= 'a' && s[0] <= 'z') || s[0] == '\'')) return false;
    for (size_t i = 1; i < s.size(); ++i) {
        char c = s[i];
        if (!((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == ' ' || c == ',' || c == '.' ||
              c == ';' || c == '!' || c == '?' || c == '\'' || c == '-')) return false;
    }
    return true;
}
enum EntryHit { EntryMissing, EntryWrongSide, EntryFound };
// Looks the deal's item up in ctx.items: {id:string, side:'sell'|'buy', qty:int, lo:int, hi:int} (lo..hi = price band, copper).
// sell = the trader sells (its [stock]), buy = its [wants].
EntryHit FindEntry(const AiJson& ctx, const std::string& id, const std::string& side, const AiJson** out) {
    const AiJson* items = ctx.Get("items");
    if (!items || items->kind != AiJson::Arr || items->arr.empty()) return EntryMissing;
    bool seenId = false;
    for (const AiJson& e : items->arr) {
        if (e.kind != AiJson::Obj) continue;
        const AiJson* eid = e.Get("id"); const AiJson* eside = e.Get("side");
        if (!eid || eid->kind != AiJson::Str || eid->s != id) continue;
        seenId = true;
        if (eside && eside->kind == AiJson::Str && eside->s == side) { *out = &e; return EntryFound; }
    }
    return seenId ? EntryWrongSide : EntryMissing;
}
}  // namespace

// Parse the 3-line reply text into {act,mood,deal,say}; false + *reason on any break.
bool Ai_ParseTradeText(const std::string& text, AiJson* out, std::string* reason) {
    if (text.empty() || text.back() != '\n') { Fail(reason, "no final newline"); return false; }
    std::string body = text.substr(0, text.size() - 1);
    std::vector<std::string> lines = Split(body, '\n');
    if (lines.size() != 3) { Fail(reason, "need 3 lines"); return false; }

    std::vector<std::string> header = Split(lines[0], ' ');
    if (header.size() != 2) { Fail(reason, "bad header"); return false; }
    if (!InArr(header[0], kActs, 11)) { Fail(reason, "bad act"); return false; }
    if (!InArr(header[1], kMoods, 6)) { Fail(reason, "bad mood"); return false; }

    const bool dealAct = header[0] == "offer" || header[0] == "counter" || header[0] == "accept";
    AiJson deal;
    if (dealAct) {
        std::vector<std::string> d = Split(lines[2], ' ');
        if (d.size() != 4 || (d[0] != "sell" && d[0] != "buy") || !ItemOk(d[1]) ||
            !DigitsOk(d[2], 3) || !DigitsOk(d[3], 5)) {
            Fail(reason, "bad deal line");
            return false;
        }
        deal.kind = AiJson::Obj;
        deal.keys = {"side", "item", "qty", "price"};
        deal.arr = {AiJson(), AiJson(), AiJson(), AiJson()};
        deal.arr[0].kind = AiJson::Str; deal.arr[0].s = d[0];
        deal.arr[1].kind = AiJson::Str; deal.arr[1].s = d[1];
        deal.arr[2].kind = AiJson::Num; deal.arr[2].n = std::stoll(d[2]);
        deal.arr[3].kind = AiJson::Num; deal.arr[3].n = std::stoll(d[3]);
    } else if (lines[2] != "-") {
        Fail(reason, "deal on a non-deal act");
        return false;
    }

    std::vector<std::string> clauses = Split(lines[1], '|');
    if (clauses.size() > 3) { Fail(reason, "too many clauses"); return false; }
    AiJson say;
    say.kind = AiJson::Arr;
    for (const std::string& c : clauses) {
        if (!ClauseOk(c)) { Fail(reason, "bad clause"); return false; }
        AiJson v;
        v.kind = AiJson::Str;
        v.s = c;
        say.arr.push_back(v);
    }

    if (out) {
        out->kind = AiJson::Obj;
        out->keys = {"act", "mood", "deal", "say"};
        out->arr = {AiJson(), AiJson(), deal, say};
        out->arr[0].kind = AiJson::Str; out->arr[0].s = header[0];
        out->arr[1].kind = AiJson::Str; out->arr[1].s = header[1];
    }
    return true;
}

// Render an object of the parsed shape; "" when a field is missing or of the wrong kind.
std::string Ai_RenderTradeText(const AiJson& obj) {
    const AiJson* act = obj.Get("act");
    const AiJson* mood = obj.Get("mood");
    const AiJson* deal = obj.Get("deal");
    const AiJson* say = obj.Get("say");
    if (!act || act->kind != AiJson::Str || !mood || mood->kind != AiJson::Str || !deal || !say ||
        say->kind != AiJson::Arr) return "";

    std::string text = act->s + " " + mood->s + "\n";
    for (size_t i = 0; i < say->arr.size(); ++i) {
        if (say->arr[i].kind != AiJson::Str) return "";
        if (i) text += "|";
        text += say->arr[i].s;
    }
    text += "\n";

    if (deal->kind == AiJson::Null) {
        text += "-\n";
        return text;
    }
    if (deal->kind != AiJson::Obj) return "";
    const AiJson* side = deal->Get("side");
    const AiJson* item = deal->Get("item");
    const AiJson* qty = deal->Get("qty");
    const AiJson* price = deal->Get("price");
    if (!side || side->kind != AiJson::Str || !item || item->kind != AiJson::Str ||
        !qty || qty->kind != AiJson::Num || !price || price->kind != AiJson::Num) return "";
    text += side->s + " " + item->s + " " + std::to_string((long long)qty->n) + " " +
            std::to_string((long long)price->n) + "\n";
    return text;
}

// trade_reply_v1 (#3327): the trader's reply text. Parse it, then for a deal check that the numbers fit the
// trader's own table (ctx.items) so the sim can settle it without further checks.
bool Ai_ValidateTradeReply(const AiJson& out, const AiJson& ctx, std::string* reason) {
    if (out.kind != AiJson::Str) { Fail(reason, "not a string"); return false; }
    AiJson obj;
    if (!Ai_ParseTradeText(out.s, &obj, reason)) return false;
    const AiJson* deal = obj.Get("deal");
    if (deal->kind == AiJson::Null) return true;
    const AiJson* item = deal->Get("item"); const AiJson* side = deal->Get("side");
    const AiJson* qty = deal->Get("qty"); const AiJson* price = deal->Get("price");
    const AiJson* e = nullptr;
    EntryHit hit = FindEntry(ctx, item->s, side->s, &e);
    if (hit == EntryMissing) { Fail(reason, "item not in table"); return false; }
    if (hit == EntryWrongSide) { Fail(reason, "side not offered"); return false; }
    const AiJson* eqty = e->Get("qty"); const AiJson* lo = e->Get("lo"); const AiJson* hi = e->Get("hi");
    if (!eqty || !lo || !hi || !eqty->IsInt() || !lo->IsInt() || !hi->IsInt()) { Fail(reason, "bad item entry"); return false; }
    if (qty->n > eqty->n) { Fail(reason, "qty over stock"); return false; }
    if (price->n < lo->n || price->n > hi->n) { Fail(reason, "price outside band"); return false; }
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

// The trader's table: egg sells at 99..134 copper (stock 32), shears are wanted at 148..229 (wants 4).
const char* const kCtx =
    R"({"items":[{"id":"shears","side":"buy","qty":4,"lo":148,"hi":229},{"id":"egg","side":"sell","qty":32,"lo":99,"hi":134}]})";
// The base reply: sell 2 eggs at 120 copper (inside the band, under the stock), one speech clause.
const char* const kOut = "offer warm\nTwo eggs, one silver twenty.\nsell egg 2 120\n";

// The name cannot be Run: inside a TEST body it would hide ::testing::Test::Run().
static bool RunReply(const char* text, const char* ctxJson, std::string* why) {
    AiJson out;
    out.kind = AiJson::Str;
    out.s = text;
    AiJson ctx;
    std::string err;
    if (!AiJson_Parse(ctxJson, &ctx, &err)) { *why = "ctx does not parse"; return false; }
    return Ai_ValidateTradeReply(out, ctx, why);
}

// Fails on the table check, and *why names the reason (the caller has already required a failure).
static void ExpectReason(const std::string& why, const char* needle) {
    EXPECT_NE(why.find(needle), std::string::npos) << why;
}

TEST(AiTradeReply, Base) {
    std::string why;
    ASSERT_TRUE(RunReply(kOut, kCtx, &why)) << why;
}

TEST(AiTradeReply, NullDealChatNeedsNoCtx) {
    std::string why;
    ASSERT_TRUE(RunReply("chat flat\nHm.\n-\n", "{}", &why)) << why;
}

TEST(AiTradeReply, PriceOverBand) {
    std::string why;
    EXPECT_FALSE(RunReply("offer warm\nHm.\nsell egg 2 135\n", kCtx, &why));
    ExpectReason(why, "band");
}

TEST(AiTradeReply, PriceAtBandEdges) {
    std::string why;
    ASSERT_TRUE(RunReply("offer warm\nHm.\nsell egg 2 99\n", kCtx, &why)) << why;
    ASSERT_TRUE(RunReply("offer warm\nHm.\nsell egg 2 134\n", kCtx, &why)) << why;
}

TEST(AiTradeReply, ItemNotInTable) {
    std::string why;
    EXPECT_FALSE(RunReply("offer warm\nHm.\nsell dragon 2 120\n", kCtx, &why));
    ExpectReason(why, "table");
}

TEST(AiTradeReply, SideNotOffered) {
    std::string why;
    // egg is only sold by the trader: buying it from him is not on his table.
    EXPECT_FALSE(RunReply("offer warm\nHm.\nbuy egg 2 120\n", kCtx, &why));
}

TEST(AiTradeReply, QtyOverStock) {
    std::string why;
    EXPECT_FALSE(RunReply("offer warm\nHm.\nsell egg 33 120\n", kCtx, &why));
}

TEST(AiTradeReply, AcceptNeedsDeal) {
    std::string why;
    EXPECT_FALSE(RunReply("accept flat\nHm.\n-\n", kCtx, &why));
}

TEST(AiTradeReply, BadAct) {
    std::string why;
    EXPECT_FALSE(RunReply("shout warm\nHm.\n-\n", kCtx, &why));
}

TEST(AiTradeReply, BadMood) {
    std::string why;
    EXPECT_FALSE(RunReply("offer angry\nHm.\nsell egg 2 120\n", kCtx, &why));
}

TEST(AiTradeReply, NotAString) {
    std::string why;
    AiJson out;
    out.kind = AiJson::Obj;
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse(kCtx, &ctx, &err));
    EXPECT_FALSE(Ai_ValidateTradeReply(out, ctx, &why));
    ExpectReason(why, "not a string");
}

// Helper: "" when Ai_ParseTradeText succeeds, else the reason string.
static std::string ParseWhy(const std::string& text) {
    AiJson obj;
    std::string reason;
    Ai_ParseTradeText(text, &obj, &reason);
    return reason;
}

TEST(AiTradeText, RoundTrip) {
    const char* texts[] = {
        "offer warm\nTwo eggs, one silver twenty.\nsell egg 2 120\n",
        "chat flat\nHm.\n-\n",
        "counter stern\nNo.|Maybe, maybe not.|Fine!\nbuy shears 4 148\n",
        "accept glad\nDone.\nsell egg 999 99999\n"
    };
    for (const char* text : texts) {
        AiJson obj;
        std::string reason;
        ASSERT_TRUE(Ai_ParseTradeText(text, &obj, &reason)) << reason;
        EXPECT_EQ(Ai_RenderTradeText(obj), text) << "text: " << text;
    }
    // Extra checks on the first text.
    AiJson obj;
    std::string reason;
    ASSERT_TRUE(Ai_ParseTradeText(texts[0], &obj, &reason));
    const AiJson* act = obj.Get("act");
    ASSERT_NE(act, nullptr);
    EXPECT_EQ(act->s, "offer");
    const AiJson* mood = obj.Get("mood");
    ASSERT_NE(mood, nullptr);
    EXPECT_EQ(mood->s, "warm");
    const AiJson* deal = obj.Get("deal");
    ASSERT_NE(deal, nullptr);
    const AiJson* qty = deal->Get("qty");
    ASSERT_NE(qty, nullptr);
    EXPECT_EQ(qty->n, 2.0);
    const AiJson* price = deal->Get("price");
    ASSERT_NE(price, nullptr);
    EXPECT_EQ(price->n, 120.0);
    const AiJson* say = obj.Get("say");
    ASSERT_NE(say, nullptr);
    EXPECT_EQ(say->arr.size(), 1u);
}

TEST(AiTradeText, Accepts) {
    // A clause of exactly 70 chars ("A" + 69 'a').
    std::string clause70 = "A" + std::string(69, 'a');
    EXPECT_EQ(ParseWhy("offer warm\n" + clause70 + "\nsell egg 2 120\n"), "");
    // 3 clauses.
    EXPECT_EQ(ParseWhy("offer warm\nHm.|Ha.|Hi.\nsell egg 2 120\n"), "");
    // item "ab" and a 32-char id ("a" + 31 'b').
    EXPECT_EQ(ParseWhy("offer warm\nHm.\nsell ab 2 120\n"), "");
    std::string id32 = "a" + std::string(31, 'b');
    EXPECT_EQ(ParseWhy("offer warm\nHm.\nsell " + id32 + " 2 120\n"), "");
    // qty 1 price 1.
    EXPECT_EQ(ParseWhy("offer warm\nHm.\nsell egg 1 1\n"), "");
    // qty 999 price 99999.
    EXPECT_EQ(ParseWhy("offer warm\nHm.\nsell egg 999 99999\n"), "");
}

TEST(AiTradeText, Rejects) {
    // No final newline.
    EXPECT_NE(ParseWhy("chat flat\nHm.\n-").find("no final newline"), std::string::npos);
    // Need 3 lines.
    EXPECT_NE(ParseWhy("chat flat\nHm.\n-\n-\n").find("need 3 lines"), std::string::npos);
    // 0 clauses (empty clause after split).
    EXPECT_NE(ParseWhy("chat flat\n\n-\n").find("bad clause"), std::string::npos);
    // Too many clauses.
    EXPECT_NE(ParseWhy("chat flat\nOne.|Two.|Three.|Four.\n-\n").find("too many clauses"), std::string::npos);
    // Clause of 71 chars ("A" + 70 'a').
    std::string clause71 = "A" + std::string(70, 'a');
    EXPECT_NE(ParseWhy("chat flat\n" + clause71 + "\n-\n").find("bad clause"), std::string::npos);
    // Clause with digit.
    EXPECT_NE(ParseWhy("chat flat\nTwo eggs for 5.\n-\n").find("bad clause"), std::string::npos);
    // Clauses starting with space, period, or containing quote.
    EXPECT_NE(ParseWhy("chat flat\n Hm.\n-\n").find("bad clause"), std::string::npos);
    EXPECT_NE(ParseWhy("chat flat\n.Hm\n-\n").find("bad clause"), std::string::npos);
    EXPECT_NE(ParseWhy("chat flat\nHm\"\n-\n").find("bad clause"), std::string::npos);
    // Non-deal act with deal line.
    EXPECT_NE(ParseWhy("chat flat\nHm.\nsell egg 2 120\n").find("non-deal"), std::string::npos);
    // Deal act with bad deal line "Hm.".
    EXPECT_NE(ParseWhy("offer warm\nHm.\n-\n").find("bad deal line"), std::string::npos);
    // Various bad deal lines for act offer.
    EXPECT_NE(ParseWhy("offer warm\nHm.\nsell egg 0 120\n").find("bad deal line"), std::string::npos);
    EXPECT_NE(ParseWhy("offer warm\nHm.\nsell egg 1000 120\n").find("bad deal line"), std::string::npos);
    EXPECT_NE(ParseWhy("offer warm\nHm.\nsell egg 2 100000\n").find("bad deal line"), std::string::npos);
    EXPECT_NE(ParseWhy("offer warm\nHm.\nsell egg 2 0\n").find("bad deal line"), std::string::npos);
    EXPECT_NE(ParseWhy("offer warm\nHm.\nsell egg 02 120\n").find("bad deal line"), std::string::npos);
    EXPECT_NE(ParseWhy("offer warm\nHm.\nsell e 2 120\n").find("bad deal line"), std::string::npos);
    EXPECT_NE(ParseWhy("offer warm\nHm.\nsell Egg 2 120\n").find("bad deal line"), std::string::npos);
    EXPECT_NE(ParseWhy("offer warm\nHm.\ntrade egg 2 120\n").find("bad deal line"), std::string::npos);
    EXPECT_NE(ParseWhy("offer warm\nHm.\nsell egg 2  120\n").find("bad deal line"), std::string::npos);
    // Bad act.
    EXPECT_NE(ParseWhy("Offer warm\nHm.\n-\n").find("bad act"), std::string::npos);
    // Bad mood.
    EXPECT_NE(ParseWhy("offer angry\nHm.\nsell egg 2 120\n").find("bad mood"), std::string::npos);
    // Bad header (two spaces).
    EXPECT_NE(ParseWhy("offer  warm\nHm.\nsell egg 2 120\n").find("bad header"), std::string::npos);
}
#endif // RAYLIBGAME_UNIT_TESTS
