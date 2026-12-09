#include "llm/aischema.h"

namespace {
// Short reason for *reason (it may be null: callers that only branch on the bool pass nullptr).
void Fail(std::string* reason, const char* text) { if (reason) *reason = text; }
bool InList(const char* v, const char* const* list, int n) {
    for (int i = 0; i < n; ++i) if (v == std::string(list[i])) return true;
    return false;
}
const char* const kActs[] = {"greet","offer","counter","accept","refuse","inform","warn","ask","chat","deflect","end"};
const char* const kMoods[] = {"warm","flat","wry","stern","wary","glad"};
const char* const kSides[] = {"sell","buy"};
// Trim of the spaces a speech clause may be padded with; the result is what the byte budget counts.
size_t TrimLen(const std::string& s) {
    size_t b = 0, e = s.size();
    while (b < e && (s[b]==' '||s[b]=='\t')) ++b;
    while (e > b && (s[e-1]==' '||s[e-1]=='\t')) --e;
    return e - b;
}
// One speech clause: non-empty after trim, no '|' (the clause separator) and no control char (<0x20).
bool ClauseOk(const std::string& s) {
    if (TrimLen(s) == 0) return false;
    for (unsigned char c : s) if (c=='|' || c<0x20) return false;
    return true;
}
// say: 1..4 clauses, <=120 bytes in total (the dataset's longest speech bucket is 90-120).
bool SayOk(const AiJson& say) {
    if (say.kind != AiJson::Arr || say.arr.size() < 1 || say.arr.size() > 4) return false;
    size_t bytes = 0;
    for (const AiJson& c : say.arr) {
        if (c.kind != AiJson::Str || !ClauseOk(c.s)) return false;
        bytes += TrimLen(c.s);
    }
    return bytes <= 120;
}
// deal: null, or an object with exactly side, item, qty, price (side in {sell,buy}, item a string, qty/price int >= 1).
bool DealOk(const AiJson& d) {
    if (d.kind == AiJson::Null) return true;
    if (d.kind != AiJson::Obj || d.arr.size() != 4) return false;
    const AiJson* side = d.Get("side"); const AiJson* item = d.Get("item");
    const AiJson* qty = d.Get("qty"); const AiJson* price = d.Get("price");
    if (!side || !item || !qty || !price) return false;
    if (side->kind != AiJson::Str || !InList(side->s.c_str(), kSides, 2)) return false;
    if (item->kind != AiJson::Str) return false;
    if (!qty->IsInt() || qty->n < 1) return false;
    if (!price->IsInt() || price->n < 1) return false;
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

// trade_reply_v1 (#3204): the trader's reply. Checks the shape the grammar allows and, for a deal, that the numbers
// fit the trader's own table (ctx.items) so the sim can settle it without further checks.
bool Ai_ValidateTradeReply(const AiJson& out, const AiJson& ctx, std::string* reason) {
    if (out.kind != AiJson::Obj) { Fail(reason, "not an object"); return false; }
    for (const std::string& k : out.keys)  // exactly the four keys: no extras, none missing
        if (k != "act" && k != "mood" && k != "deal" && k != "say") { Fail(reason, ("unknown key " + k).c_str()); return false; }
    const AiJson* act = out.Get("act"); const AiJson* mood = out.Get("mood");
    const AiJson* deal = out.Get("deal"); const AiJson* say = out.Get("say");
    if (!act) { Fail(reason, "missing act"); return false; }
    if (!mood) { Fail(reason, "missing mood"); return false; }
    if (!deal) { Fail(reason, "missing deal"); return false; }
    if (!say) { Fail(reason, "missing say"); return false; }
    if (act->kind != AiJson::Str || !InList(act->s.c_str(), kActs, 11)) { Fail(reason, "bad act"); return false; }
    if (mood->kind != AiJson::Str || !InList(mood->s.c_str(), kMoods, 6)) { Fail(reason, "bad mood"); return false; }
    if (!SayOk(*say)) { Fail(reason, "bad say"); return false; }
    if (!DealOk(*deal)) { Fail(reason, "bad deal"); return false; }
    if (act->s == "accept" && deal->kind == AiJson::Null) { Fail(reason, "accept needs a deal"); return false; }
    if (deal->kind == AiJson::Null) return true;  // a null deal needs no ctx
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
const char* const kOut =
    R"({"act":"offer","mood":"warm","deal":{"side":"sell","item":"egg","qty":2,"price":120},"say":["Two eggs, one silver twenty."]})";

// Parse both texts and run the validator on them; false + *why on failure (a bad test input is a failure too).
// The name cannot be Run: inside a TEST body it would hide ::testing::Test::Run().
static bool RunReply(const char* outJson, const char* ctxJson, std::string* why) {
    AiJson out, ctx;
    std::string err;
    if (!AiJson_Parse(outJson, &out, &err)) { *why = "out does not parse: " + err; return false; }
    if (!AiJson_Parse(ctxJson, &ctx, &err)) { *why = "ctx does not parse: " + err; return false; }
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
    ASSERT_TRUE(RunReply(R"({"act":"chat","mood":"flat","deal":null,"say":["Hm."]})", "{}", &why)) << why;
}

TEST(AiTradeReply, PriceOverBand) {
    std::string why;
    EXPECT_FALSE(RunReply(R"({"act":"offer","mood":"warm","deal":{"side":"sell","item":"egg","qty":2,"price":135},"say":["Hm."]})",
                     kCtx, &why));
    ExpectReason(why, "band");
}

TEST(AiTradeReply, PriceAtBandEdges) {
    std::string why;
    ASSERT_TRUE(RunReply(R"({"act":"offer","mood":"warm","deal":{"side":"sell","item":"egg","qty":2,"price":99},"say":["Hm."]})",
                    kCtx, &why)) << why;
    ASSERT_TRUE(RunReply(R"({"act":"offer","mood":"warm","deal":{"side":"sell","item":"egg","qty":2,"price":134},"say":["Hm."]})",
                    kCtx, &why)) << why;
}

TEST(AiTradeReply, ItemNotInTable) {
    std::string why;
    EXPECT_FALSE(RunReply(R"({"act":"offer","mood":"warm","deal":{"side":"sell","item":"dragon","qty":2,"price":120},"say":["Hm."]})",
                     kCtx, &why));
    ExpectReason(why, "table");
}

TEST(AiTradeReply, SideNotOffered) {
    std::string why;
    // egg is only sold by the trader: buying it from him is not on his table.
    EXPECT_FALSE(RunReply(R"({"act":"offer","mood":"warm","deal":{"side":"buy","item":"egg","qty":2,"price":120},"say":["Hm."]})",
                     kCtx, &why));
}

TEST(AiTradeReply, QtyOverStock) {
    std::string why;
    EXPECT_FALSE(RunReply(R"({"act":"offer","mood":"warm","deal":{"side":"sell","item":"egg","qty":33,"price":120},"say":["Hm."]})",
                     kCtx, &why));
}

TEST(AiTradeReply, AcceptNeedsDeal) {
    std::string why;
    EXPECT_FALSE(RunReply(R"({"act":"accept","mood":"flat","deal":null,"say":["Hm."]})", kCtx, &why));
}

TEST(AiTradeReply, BadAct) {
    std::string why;
    EXPECT_FALSE(RunReply(R"({"act":"shout","mood":"warm","deal":{"side":"sell","item":"egg","qty":2,"price":120},"say":["Hm."]})",
                     kCtx, &why));
}

TEST(AiTradeReply, BadMood) {
    std::string why;
    EXPECT_FALSE(RunReply(R"({"act":"offer","mood":"angry","deal":{"side":"sell","item":"egg","qty":2,"price":120},"say":["Hm."]})",
                     kCtx, &why));
}

TEST(AiTradeReply, SayClauseWithPipe) {
    std::string why;
    EXPECT_FALSE(RunReply(R"({"act":"chat","mood":"flat","deal":null,"say":["Hm|hm."]})", "{}", &why));
}

TEST(AiTradeReply, SayTooManyClauses) {
    std::string why;
    EXPECT_FALSE(RunReply(R"({"act":"chat","mood":"flat","deal":null,"say":["a","b","c","d","e"]})", "{}", &why));
}

TEST(AiTradeReply, SayOverByteBudget) {
    std::string why;
    // Four clauses of 31 'a' bytes each: 124 bytes in total, over the 120-byte budget; 30 each (120) passes.
    const std::string c31 = "\"" + std::string(31, 'a') + "\"";
    const std::string c30 = "\"" + std::string(30, 'a') + "\"";
    const std::string head = R"({"act":"chat","mood":"flat","deal":null,"say":[)";
    const std::string over = head + c31 + "," + c31 + "," + c31 + "," + c31 + "]}";
    const std::string fits = head + c30 + "," + c30 + "," + c30 + "," + c30 + "]}";
    EXPECT_FALSE(RunReply(over.c_str(), "{}", &why));
    EXPECT_TRUE(RunReply(fits.c_str(), "{}", &why)) << why;
}

TEST(AiTradeReply, ExtraKey) {
    std::string why;
    EXPECT_FALSE(RunReply(R"({"act":"offer","mood":"warm","deal":{"side":"sell","item":"egg","qty":2,"price":120},"say":["Hm."],"note":"x"})",
                     kCtx, &why));
}

TEST(AiTradeReply, NotAnObject) {
    std::string why;
    EXPECT_FALSE(RunReply("\"just words\"", kCtx, &why));
}

TEST(AiTradeReply, PriceNotAnInteger) {
    std::string why;
    EXPECT_FALSE(RunReply(R"({"act":"offer","mood":"warm","deal":{"side":"sell","item":"egg","qty":2,"price":120.5},"say":["Hm."]})",
                     kCtx, &why));
}
#endif // RAYLIBGAME_UNIT_TESTS
