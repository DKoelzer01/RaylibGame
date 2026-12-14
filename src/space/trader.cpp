#include "trader.h"
#include <chrono>
#include <fstream>
#include <sstream>
#include <thread>
#include "llm.h"
#include "llm/aischema.h"
#include "llm/aigrammar.h"
#include "envflag.h"

bool Trader_LoadStock(const std::string& path, TraderRecord* out, std::string* err) {
    std::ifstream f(path);
    if (!f) { if (err) *err = "cannot open"; return false; }
    TraderRecord rec;
    bool haveName = false;
    std::string line;
    while (std::getline(f, line)) {
        std::istringstream ls(line);
        std::string first;
        if (!(ls >> first)) continue; // blank line
        if (first[0] == '#') continue; // comment
        if (first == "trader") {
            if (haveName) { if (err) *err = "duplicate trader"; return false; }
            if (!(ls >> rec.name)) { if (err) *err = "missing name"; return false; }
            if (rec.name.empty()) { if (err) *err = "empty name"; return false; }
            std::string extra;
            if (ls >> extra) { if (err) *err = "extra token"; return false; }
            haveName = true;
        } else if (first == "item") {
            std::string id, priceS, qtyS;
            if (!(ls >> id >> priceS >> qtyS)) { if (err) *err = "bad item line"; return false; }
            std::string extra;
            if (ls >> extra) { if (err) *err = "extra token"; return false; }
            int64_t price = 0, qty = 0;
            try { price = std::stoll(priceS); } catch (...) { if (err) *err = "bad price"; return false; }
            try { qty = std::stoll(qtyS); } catch (...) { if (err) *err = "bad qty"; return false; }
            if (price < 1 || price > 99999) { if (err) *err = "price out of range"; return false; }
            if (qty < 1 || qty > 999) { if (err) *err = "qty out of range"; return false; }
            if (rec.Find(id)) { if (err) *err = "duplicate item"; return false; }
            rec.stock.push_back({ id, price, qty });
        } else {
            if (err) *err = "unknown line";
            return false;
        }
    }
    if (!haveName) { if (err) *err = "missing trader"; return false; }
    *out = rec;
    return true;
}

// JSON string: item ids are [a-z0-9_] (Trader_LoadStock), so no escape is needed.
std::string Trader_BuildCtxJson(const TraderRecord& trader) {
    std::string json = "{\"items\":[";
    for (size_t i = 0; i < trader.stock.size(); ++i) {
        const TraderStockEntry& e = trader.stock[i];
        const int64_t lo = e.priceCopper / 2 < 1 ? 1 : e.priceCopper / 2;
        const int64_t hi = e.priceCopper + e.priceCopper / 2;
        if (i) json += ",";
        json += "{\"id\":\"" + e.item + "\",\"side\":\"sell\",\"qty\":" + std::to_string(e.stock) +
                ",\"lo\":" + std::to_string(lo) + ",\"hi\":" + std::to_string(hi) + "}";
    }
    json += "]}";
    return json;
}

TraderTradeResult Trader_ApplyTrade(TraderRecord& trader, int64_t* playerCopper,
                                    std::map<std::string, int64_t>* playerItems,
                                    const std::string& replyText) {
    TraderTradeResult result;
    AiJson parsed;
    std::string parseReason;
    if (!Ai_ParseTradeText(replyText, &parsed, &parseReason)) {
        result.reason = parseReason.empty() ? "no deal" : parseReason;
        return result;
    }
    const AiJson* dealJson = parsed.Get("deal");
    if (!dealJson || dealJson->kind == AiJson::Null) {
        result.reason = "no deal";
        return result;
    }
    if (dealJson->kind != AiJson::Obj) {
        result.reason = "bad deal";
        return result;
    }
    const AiJson* sideJson = dealJson->Get("side");
    const AiJson* itemJson = dealJson->Get("item");
    const AiJson* qtyJson = dealJson->Get("qty");
    const AiJson* priceJson = dealJson->Get("price");
    if (!sideJson || sideJson->kind != AiJson::Str || !itemJson || itemJson->kind != AiJson::Str ||
        !qtyJson || !qtyJson->IsInt() || !priceJson || !priceJson->IsInt()) {
        result.reason = "bad deal";
        return result;
    }

    const std::string side = sideJson->s;
    const std::string item = itemJson->s;
    const int64_t qty = static_cast<int64_t>(qtyJson->n);
    const int64_t price = static_cast<int64_t>(priceJson->n);

    const TradeDeal deal{ side, item, qty, price };
    const TraderTradeResult valid = Trader_ValidateDeal(trader, deal, playerItems, playerCopper);
    if (!valid.ok) {
        return valid;
    }

    TraderStockEntry* entry = nullptr;
    for (TraderStockEntry& e : trader.stock) {
        if (e.item == deal.item) { entry = &e; break; }
    }

    // The parse guarantees the deal-level checks passed, so no need to repeat them here.
    if (playerCopper) {
        if (side == "sell") *playerCopper -= deal.price * deal.qty;
        else *playerCopper += deal.price * deal.qty;
    }
    if (playerItems) {
        auto it = playerItems->find(item);
        if (side == "sell") {
            (*playerItems)[item] += qty;
        } else {
            it->second -= qty;
            if (it->second == 0) playerItems->erase(it);
        }
    }
    if (side == "sell") entry->stock -= qty;
    else entry->stock += qty;

    result.ok = true;
    result.price = price;
    result.qty = qty;
    return result;
}

TraderTradeResult Trader_ValidateDeal(const TraderRecord& trader, const TradeDeal& deal,
                                      const std::map<std::string, int64_t>* playerItems, int64_t* playerCopper) {
    TraderTradeResult result;

    const TraderStockEntry* entry = nullptr;
    for (const TraderStockEntry& e : trader.stock) {
        if (e.item == deal.item) { entry = &e; break; }
    }
    if (!entry) {
        result.reason = "item not in stock";
        return result;
    }
    if (deal.side != "sell" && deal.side != "buy") {
        result.reason = "bad deal";
        return result;
    }
    if (deal.qty <= 0 || deal.price <= 0) {
        result.reason = "bad deal";
        return result;
    }

    const int64_t total = deal.price * deal.qty;
    if (deal.side == "sell") {
        if (deal.qty > entry->stock) {
            result.reason = "not enough stock";
            return result;
        }
        if (deal.price < entry->priceCopper / 2 || deal.price > entry->priceCopper + entry->priceCopper / 2) {
            result.reason = "price outside band";
            return result;
        }
        if (playerCopper && total > *playerCopper) {
            result.reason = "not enough copper";
            return result;
        }
    }

    if (deal.side == "buy" && playerItems) {
        auto it = playerItems->find(deal.item);
        if (it == playerItems->end() || it->second < deal.qty) {
            result.reason = "item not in stock";
            return result;
        }
    }

    // Buy pays the player: the same lo..hi band caps the payout, checked before any mutation.
    if (deal.side == "buy" &&
        (deal.price < entry->priceCopper / 2 || deal.price > entry->priceCopper + entry->priceCopper / 2)) {
        result.reason = "price outside band";
        return result;
    }

    result.ok = true;
    return result;
}

bool Trader_LlmEnabled() {
    return EnvFlagOr("RAYLIBGAME_TRADER_LLM", false);
}

namespace {
// The reply the schema names for a rejected or missing model answer; the literal is what an unwritable
// resources/ tree gives back, so the trader always has something to say.
const char* const kTraderReplyFallback = "deflect flat\nNot today, friend.\n-\n";

std::string Trader_FallbackText() {
    AiSchema schema;
    std::string err;
    if (!AiSchema_Load("trade_reply", &schema, &err)) return kTraderReplyFallback;
    // The fallback is stored as JSON text: the reply itself is that string value.
    AiJson parsed;
    std::string jsonErr;
    if (AiJson_Parse(schema.fallback, &parsed, &jsonErr) && parsed.kind == AiJson::Str) return parsed.s;
    return kTraderReplyFallback;
}
// One trade ask's LlmRequest (#3104). A failed ctx or grammar build leaves the grammar
// empty: the engine rejects grammar-less requests and the scripted fallback answers.
LlmRequest Trader_BuildRequest(const TraderRecord& trader, const std::string& playerLine) {
    LlmRequest request;
    request.persona = "trader " + trader.name;
    request.messages.push_back({"user", playerLine});
    request.maxTokens = 128;
    request.adapterClass = "trader";
    AiJson ctx;
    std::string err;
    std::string grammar;
    if (AiJson_Parse(Trader_BuildCtxJson(trader), &ctx, &err)
        && AiGrammar_TradeText(ctx, &grammar, &err)) request.grammar = grammar;
    // deadlineSec: absolute steady_clock-seconds mark, now + 2.0 s.
    const auto t0 = std::chrono::steady_clock::now();
    request.deadlineSec = std::chrono::duration<double>(t0.time_since_epoch()).count() + 2.0;
    return request;
}
}  // namespace

TraderReply Trader_RequestTrade(const TraderRecord& trader, const std::string& playerLine) {
    TraderReply reply;
    if (!Trader_LlmEnabled()) {
        reply.text = Trader_FallbackText();
        reply.usedFallback = true;
        return reply;
    }

    const LlmRequest request = Trader_BuildRequest(trader, playerLine);

    bool done = false;
    LlmStatus status = LlmStatus::Failed;
    std::string text;
    const LlmRequestId id = Llm_Submit(request, [&](const LlmResult& result) {
        done = true;
        status = result.status;
        text = result.text;
    });
    // The scripted backend delivers on the pump; 1 ms keeps the main loop responsive while waiting.
    const auto t0 = std::chrono::steady_clock::now();
    const auto deadline = t0 + std::chrono::duration<double>(2.0);
    while (!done && std::chrono::steady_clock::now() < deadline) {
        Llm_Pump();
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    if (!done) Llm_Cancel(id);

    if (!done || status != LlmStatus::Ok) {
        reply.text = Trader_FallbackText();
        reply.usedFallback = true;
        return reply;
    }

    AiJson out;
    out.kind = AiJson::Str;
    out.s = text;
    AiJson ctx;
    std::string ctxErr;
    if (!AiJson_Parse(Trader_BuildCtxJson(trader), &ctx, &ctxErr)) {
        reply.reason = ctxErr;
        reply.text = Trader_FallbackText();
        reply.usedFallback = true;
        return reply;
    }
    std::string reason;
    if (!Ai_ValidateTradeReply(out, ctx, &reason)) {
        reply.reason = reason;
        reply.text = Trader_FallbackText();
        reply.usedFallback = true;
        return reply;
    }

    reply.text = text;
    return reply;
}

TraderTradeResult Trader_Converse(TraderRecord& trader, int64_t* playerCopper,
                                  std::map<std::string, int64_t>* playerItems,
                                  const std::string& playerLine, TraderReply* reply) {
    const TraderReply request = Trader_RequestTrade(trader, playerLine);
    if (reply) *reply = request;
    // A fallback is the trader stalling: nothing was offered, so nothing may move.
    if (request.usedFallback) return {false, "trader refused", 0, 0};
    return Trader_ApplyTrade(trader, playerCopper, playerItems, request.text);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"
#include <fstream>
#ifdef _WIN32
// _putenv_s / _putenv are the native MSVC names; setenv/unsetenv come from <stdlib.h> on POSIX.
#include <stdlib.h>
#else
#include <unistd.h>
#endif

TEST(TraderStock, LoadsDataFile) {
    TraderRecord rec;
    std::string err;
    ASSERT_TRUE(Trader_LoadStock("resources/data/trader_stock.txt", &rec, &err)) << err;
    EXPECT_TRUE(err.empty());
    EXPECT_EQ(rec.name, "Otto");
    ASSERT_EQ(rec.stock.size(), 2u);
    const TraderStockEntry* egg = rec.Find("egg");
    ASSERT_NE(egg, nullptr);
    EXPECT_EQ(egg->priceCopper, 120);
    EXPECT_EQ(egg->stock, 32);
    const TraderStockEntry* shears = rec.Find("shears");
    ASSERT_NE(shears, nullptr);
    EXPECT_EQ(shears->priceCopper, 180);
    EXPECT_EQ(rec.Find("grain"), nullptr);
}

TEST(TraderStock, MissingFile) {
    TraderRecord rec;
    std::string err;
    EXPECT_FALSE(Trader_LoadStock("resources/data/no_such_trader_file.txt", &rec, &err));
    EXPECT_FALSE(err.empty());
}

TEST(TraderStock, BadLines) {
    const std::string cases[] = {
        "trader Otto\nitem egg abc 5\n",
        "trader Otto\nitem egg 120 0\n",
        "trader Otto\ntrader Bo\nitem egg 5 5\n",
        "trader Otto\nitem egg 120 5\nitem egg 9 1\n",
    };
    for (const std::string& text : cases) {
        SCOPED_TRACE(text);
        const std::string path = UnitTest::ScratchDir() + "/bad.txt";
        { std::ofstream f(path); f << text; }
        TraderRecord rec;
        std::string err;
        EXPECT_FALSE(Trader_LoadStock(path, &rec, &err)) << text;
        EXPECT_FALSE(err.empty());
    }
}

static TraderRecord MakeRecord() {
    TraderRecord rec;
    rec.name = "Otto";
    rec.stock = { {"egg", 120, 32}, {"shears", 180, 4} };
    return rec;
}

TEST(TraderCtx, ItemsTable) {
    AiJson ctx;
    std::string err;
    ASSERT_TRUE(AiJson_Parse(Trader_BuildCtxJson(MakeRecord()), &ctx, &err)) << err;
    const AiJson* items = ctx.Get("items");
    ASSERT_NE(items, nullptr);
    ASSERT_EQ(items->kind, AiJson::Arr);
    ASSERT_EQ(items->arr.size(), 2u);

    const AiJson* egg = nullptr;
    const AiJson* shears = nullptr;
    for (const AiJson& entry : items->arr) {
        const AiJson* id = entry.Get("id");
        ASSERT_NE(id, nullptr);
        ASSERT_EQ(id->kind, AiJson::Str);
        if (id->s == "egg") egg = &entry;
        else if (id->s == "shears") shears = &entry;
    }
    ASSERT_NE(egg, nullptr);
    ASSERT_NE(shears, nullptr);

    const AiJson* eggSide = egg->Get("side");
    const AiJson* eggQty = egg->Get("qty");
    const AiJson* eggLo = egg->Get("lo");
    const AiJson* eggHi = egg->Get("hi");
    ASSERT_NE(eggSide, nullptr);
    ASSERT_EQ(eggSide->kind, AiJson::Str);
    EXPECT_EQ(eggSide->s, "sell");
    ASSERT_TRUE(eggQty && eggLo && eggHi);
    ASSERT_TRUE(eggQty->IsInt() && eggLo->IsInt() && eggHi->IsInt());
    EXPECT_EQ(static_cast<long long>(eggQty->n), 32);
    EXPECT_EQ(static_cast<long long>(eggLo->n), 60);
    EXPECT_EQ(static_cast<long long>(eggHi->n), 180);

    const AiJson* shearsSide = shears->Get("side");
    const AiJson* shearsLo = shears->Get("lo");
    const AiJson* shearsHi = shears->Get("hi");
    ASSERT_NE(shearsSide, nullptr);
    ASSERT_EQ(shearsSide->kind, AiJson::Str);
    EXPECT_EQ(shearsSide->s, "sell");
    ASSERT_TRUE(shearsLo && shearsHi);
    ASSERT_TRUE(shearsLo->IsInt() && shearsHi->IsInt());
    EXPECT_EQ(static_cast<long long>(shearsLo->n), 90);
    EXPECT_EQ(static_cast<long long>(shearsHi->n), 270);
}

TEST(TraderApply, SellTrade) {
    TraderRecord trader = MakeRecord();
    int64_t copper = 5000;
    std::map<std::string, int64_t> items = { {"egg", 2} };
    TraderTradeResult result = Trader_ApplyTrade(trader, &copper, &items, "offer warm\nTwo eggs for you.\nsell egg 2 120\n");
    EXPECT_TRUE(result.ok) << result.reason;
    EXPECT_EQ(copper, 4760);
    EXPECT_EQ(items["egg"], 4);
    EXPECT_EQ(trader.Find("egg")->stock, 30);
}

TEST(TraderApply, BuyTrade) {
    TraderRecord trader = MakeRecord();
    int64_t copper = 0;
    std::map<std::string, int64_t> items = { {"egg", 5} };
    TraderTradeResult result = Trader_ApplyTrade(trader, &copper, &items, "counter wry\nEggs are cheap from you.\nbuy egg 3 100\n");
    EXPECT_TRUE(result.ok) << result.reason;
    EXPECT_EQ(copper, 300);
    EXPECT_EQ(items["egg"], 2);
    EXPECT_EQ(trader.Find("egg")->stock, 35);
}

TEST(TraderApply, RejectsUnknownItem) {
    TraderRecord trader = MakeRecord();
    int64_t copper = 5000;
    std::map<std::string, int64_t> items = { {"egg", 2} };
    TraderTradeResult result = Trader_ApplyTrade(trader, &copper, &items, "offer warm\nNo grain today.\nsell grain 1 10\n");
    EXPECT_FALSE(result.ok);
    EXPECT_NE(result.reason.find("item"), std::string::npos) << result.reason;
    EXPECT_EQ(copper, 5000);
    EXPECT_EQ(items["egg"], 2);
    EXPECT_EQ(trader.Find("egg")->stock, 32);
}

TEST(TraderApply, RejectsPriceOutsideBand) {
    TraderRecord trader = MakeRecord();
    int64_t copper = 5000;
    std::map<std::string, int64_t> items = { {"egg", 2} };
    TraderTradeResult result = Trader_ApplyTrade(trader, &copper, &items, "offer warm\nEggs cost more.\nsell egg 1 200\n");
    EXPECT_FALSE(result.ok);
    EXPECT_NE(result.reason.find("band"), std::string::npos) << result.reason;
    EXPECT_EQ(copper, 5000);
    EXPECT_EQ(items["egg"], 2);
    EXPECT_EQ(trader.Find("egg")->stock, 32);

    result = Trader_ApplyTrade(trader, &copper, &items, "offer warm\nEggs cost less.\nsell egg 1 50\n");
    EXPECT_FALSE(result.ok);
    EXPECT_NE(result.reason.find("band"), std::string::npos) << result.reason;
    EXPECT_EQ(copper, 5000);
    EXPECT_EQ(items["egg"], 2);
    EXPECT_EQ(trader.Find("egg")->stock, 32);
}

TEST(TraderApply, RejectsOverStock) {
    TraderRecord trader = MakeRecord();
    int64_t copper = 5000;
    std::map<std::string, int64_t> items = { {"egg", 2} };
    TraderTradeResult result = Trader_ApplyTrade(trader, &copper, &items, "offer warm\nToo many eggs.\nsell egg 33 120\n");
    EXPECT_FALSE(result.ok);
    EXPECT_NE(result.reason.find("stock"), std::string::npos) << result.reason;
    EXPECT_EQ(copper, 5000);
    EXPECT_EQ(items["egg"], 2);
    EXPECT_EQ(trader.Find("egg")->stock, 32);
}

TEST(TraderApply, RejectsNoDeal) {
    TraderRecord trader = MakeRecord();
    int64_t copper = 5000;
    std::map<std::string, int64_t> items = { {"egg", 2} };
    TraderTradeResult result = Trader_ApplyTrade(trader, &copper, &items, "inform warm\nJust looking around.\n-\n");
    EXPECT_FALSE(result.ok);
    EXPECT_NE(result.reason.find("deal"), std::string::npos) << result.reason;
    EXPECT_EQ(copper, 5000);
    EXPECT_EQ(items["egg"], 2);
    EXPECT_EQ(trader.Find("egg")->stock, 32);
}

TEST(TraderApply, BuyRejectsPriceOutsideBand) {
    TraderRecord trader = MakeRecord();  // egg: price 120, band lo 60 hi 180, stock 32
    int64_t copper = 0;
    std::map<std::string, int64_t> items = { {"egg", 5} };  // items check passes: 5 >= 3
    TraderTradeResult result = Trader_ApplyTrade(trader, &copper, &items, "counter wry\nEggs run high today.\nbuy egg 3 99999\n");
    EXPECT_FALSE(result.ok);
    EXPECT_EQ(result.reason, "price outside band");
    EXPECT_EQ(copper, 0);
    EXPECT_EQ(items["egg"], 5);
    ASSERT_NE(trader.Find("egg"), nullptr);
    EXPECT_EQ(trader.Find("egg")->stock, 32);
    result = Trader_ApplyTrade(trader, &copper, &items, "counter wry\nEggs run cheap today.\nbuy egg 3 10\n");
    EXPECT_FALSE(result.ok);
    EXPECT_EQ(result.reason, "price outside band");
    EXPECT_EQ(copper, 0);
    EXPECT_EQ(items["egg"], 5);
    ASSERT_NE(trader.Find("egg"), nullptr);
    EXPECT_EQ(trader.Find("egg")->stock, 32);
}

namespace {
void SetEnvVar(const std::string& name, const std::string& value) {
#ifdef _WIN32
    _putenv_s(name.c_str(), value.c_str());
#else
    setenv(name.c_str(), value.c_str(), 1);
#endif
}
void UnsetEnvVar(const std::string& name) {
#ifdef _WIN32
    _putenv((name + "=").c_str());
#else
    unsetenv(name.c_str());
#endif
}

static TraderRecord MakeRec2() {
    TraderRecord rec;
    rec.name = "Otto";
    rec.stock = { {"egg", 120, 32}, {"shears", 180, 4} };
    return rec;
}
const char* const F = "deflect flat\nNot today, friend.\n-\n";
void SetDevBackend(const std::string& cmd) {
    SetEnvVar("RAYLIBGAME_TRADER_LLM", "1");
    SetEnvVar("RAYLIBGAME_LLM_DEV_BACKEND", "http://127.0.0.1:1/v1/chat/completions");
    SetEnvVar("RAYLIBGAME_PLAYTEST_LLM_CMD", cmd);
}
void ClearDevBackend() {
    UnsetEnvVar("RAYLIBGAME_TRADER_LLM");
    UnsetEnvVar("RAYLIBGAME_LLM_DEV_BACKEND");
    UnsetEnvVar("RAYLIBGAME_PLAYTEST_LLM_CMD");
}
void RunRefusalCase(const std::string& cmd) {
    SetDevBackend(cmd);
    TraderRecord trader = MakeRec2();  // egg stock 32
    int64_t copper = 100;
    std::map<std::string, int64_t> items = { {"egg", 1} };
    TraderReply reply;
    const TraderTradeResult result = Trader_Converse(trader, &copper, &items, "Hello", &reply);
    ClearDevBackend();
    EXPECT_TRUE(reply.usedFallback);
    EXPECT_EQ(reply.text, F);
    EXPECT_TRUE(reply.reason.empty());
    EXPECT_FALSE(result.ok);
    EXPECT_EQ(result.reason, "trader refused");
    EXPECT_EQ(copper, 100);
    EXPECT_EQ(items.at("egg"), 1);
    ASSERT_NE(trader.Find("egg"), nullptr);
    EXPECT_EQ(trader.Find("egg")->stock, 32);
}
}  // namespace

TEST(TraderRequest, DisabledByDefault) {
    UnsetEnvVar("RAYLIBGAME_TRADER_LLM");
    UnsetEnvVar("RAYLIBGAME_LLM_SCRIPTED_FILE");
    ASSERT_FALSE(Trader_LlmEnabled());

    const TraderReply reply = Trader_RequestTrade(MakeRec2(), "Hello");
    UnsetEnvVar("RAYLIBGAME_TRADER_LLM");
    UnsetEnvVar("RAYLIBGAME_LLM_SCRIPTED_FILE");

    EXPECT_TRUE(reply.usedFallback);
    EXPECT_EQ(reply.text, F);
}

TEST(TraderRequest, FlagOnReadsEnv) {
    UnsetEnvVar("RAYLIBGAME_TRADER_LLM");
    ASSERT_FALSE(Trader_LlmEnabled());

    SetEnvVar("RAYLIBGAME_TRADER_LLM", "1");
    ASSERT_TRUE(Trader_LlmEnabled());
    UnsetEnvVar("RAYLIBGAME_TRADER_LLM");

    EXPECT_FALSE(Trader_LlmEnabled());
}

TEST(TraderRequest, InvalidReplyFallsBack) {
    UnsetEnvVar("RAYLIBGAME_TRADER_LLM");
    UnsetEnvVar("RAYLIBGAME_LLM_SCRIPTED_FILE");
    const std::string path = UnitTest::ScratchDir() + "/scripted.txt";
    { std::ofstream f(path); ASSERT_TRUE(f.good()); f << "hello there\n"; }

    SetEnvVar("RAYLIBGAME_TRADER_LLM", "1");
    SetEnvVar("RAYLIBGAME_LLM_SCRIPTED_FILE", path);
    const TraderReply reply = Trader_RequestTrade(MakeRec2(), "Hello");
    UnsetEnvVar("RAYLIBGAME_TRADER_LLM");
    UnsetEnvVar("RAYLIBGAME_LLM_SCRIPTED_FILE");

    EXPECT_TRUE(reply.usedFallback);
    EXPECT_FALSE(reply.reason.empty());
    EXPECT_EQ(reply.text, F);
}

TEST(TraderRequest, CarriesTradeGrammar) {
    const LlmRequest r = Trader_BuildRequest(MakeRec2(), "Hello");
    EXPECT_EQ(r.persona, "trader Otto");
    ASSERT_EQ(r.messages.size(), 1u);
    EXPECT_EQ(r.messages[0].role, "user");
    EXPECT_EQ(r.messages[0].content, "Hello");
    EXPECT_EQ(r.maxTokens, 128);
    EXPECT_EQ(r.adapterClass, "trader");
    EXPECT_GT(r.deadlineSec, 0.0);
    EXPECT_NE(r.grammar.find("root ::= nodeal | dealt"), std::string::npos) << r.grammar;
    EXPECT_NE(r.grammar.find("( \"sell egg \" <1-32> \" \" <60-180> )"), std::string::npos) << r.grammar;
    EXPECT_NE(r.grammar.find("( \"sell shears \" <1-4> \" \" <90-270> )"), std::string::npos) << r.grammar;
}

TEST(TraderRequest, ConverseRefusalNoStateChange) {
    UnsetEnvVar("RAYLIBGAME_TRADER_LLM");
    UnsetEnvVar("RAYLIBGAME_LLM_SCRIPTED_FILE");
    const std::string path = UnitTest::ScratchDir() + "/scripted.txt";
    { std::ofstream f(path); ASSERT_TRUE(f.good()); f << "hello there\n"; }

    TraderRecord trader = MakeRec2();
    int64_t copper = 100;
    std::map<std::string, int64_t> items;

    SetEnvVar("RAYLIBGAME_TRADER_LLM", "1");
    SetEnvVar("RAYLIBGAME_LLM_SCRIPTED_FILE", path);
    TraderReply reply;
    const TraderTradeResult result = Trader_Converse(trader, &copper, &items, "Hello", &reply);
    UnsetEnvVar("RAYLIBGAME_TRADER_LLM");
    UnsetEnvVar("RAYLIBGAME_LLM_SCRIPTED_FILE");

    EXPECT_FALSE(result.ok);
    EXPECT_EQ(result.reason, "trader refused");
    EXPECT_EQ(copper, 100);
    EXPECT_TRUE(items.empty());
    ASSERT_NE(trader.Find("egg"), nullptr);
    EXPECT_EQ(trader.Find("egg")->stock, 32);
    EXPECT_TRUE(reply.usedFallback);
}

TEST(TraderConverse, ValidReplySettles) {
#ifdef _WIN32
    const std::string cmd = "echo {\"content\":\"offer warm\\nTwo eggs for you.\\nsell egg 2 120\\n\"}";
#else
    const std::string cmd = "printf '%s' '{\"content\":\"offer warm\\nTwo eggs for you.\\nsell egg 2 120\\n\"}'";
#endif
    TraderRecord trader = MakeRec2();  // egg: price 120, band lo 60 hi 180, stock 32
    int64_t copper = 5000;
    std::map<std::string, int64_t> items = { {"egg", 2} };
    SetDevBackend(cmd);
    TraderReply reply;
    const TraderTradeResult result = Trader_Converse(trader, &copper, &items, "Hello", &reply);
    ClearDevBackend();
    EXPECT_FALSE(reply.usedFallback);
    EXPECT_TRUE(reply.reason.empty());
    EXPECT_EQ(reply.text, "offer warm\nTwo eggs for you.\nsell egg 2 120\n");
    EXPECT_TRUE(result.ok) << result.reason;
    EXPECT_EQ(result.price, 120);
    EXPECT_EQ(result.qty, 2);
    EXPECT_EQ(copper, 4760);
    EXPECT_EQ(items["egg"], 4);
    ASSERT_NE(trader.Find("egg"), nullptr);
    EXPECT_EQ(trader.Find("egg")->stock, 30);
}

TEST(TraderConverse, FailedStatusFallsBack) {
    RunRefusalCase("exit 7");  // transport fails -> LlmStatus::Failed
}

TEST(TraderConverse, TimeoutFallsBack) {
#ifdef _WIN32
    RunRefusalCase("ping -n 6 127.0.0.1 >nul");  // ~5 s: outlives the trader's 2 s window
#else
    RunRefusalCase("sleep 5");
#endif
}

TEST(TraderDeal, ValidateMatchesApplyTradeOnEveryRefusal) {
    const struct {
        const char* text;
        std::string side;
        std::string item;
        int64_t qty;
        int64_t price;
        int64_t copper;
        std::map<std::string, int64_t> items;
        const char* reason;
    } cases[] = {
        { "offer warm\nTwo eggs for you.\nsell egg 2 120\n", "sell", "egg", 2, 120, 1000, { {"egg", 0} }, "" },
        { "counter wry\nEggs for me.\nbuy egg 2 120\n", "buy", "egg", 2, 120, 0, { {"egg", 5} }, "" },
        { "inform warm\nJust looking.\n-\n", "sell", "egg", 0, 0, 1000, {}, "no deal" },
        { "offer warm\nToo many eggs.\nsell egg 40 120\n", "sell", "egg", 40, 120, 1000, { {"egg", 0} }, "not enough stock" },
        { "offer warm\nEggs cost more.\nsell egg 1 300\n", "sell", "egg", 1, 300, 1000, { {"egg", 0} }, "price outside band" },
        { "offer warm\nEggs cost less.\nsell egg 1 30\n", "sell", "egg", 1, 30, 1000, { {"egg", 0} }, "price outside band" },
        { "counter wry\nNo shears.\nbuy shears 5 180\n", "buy", "shears", 5, 180, 1000, {}, "item not in stock" },
        { "counter wry\nEggs cost more.\nbuy egg 3 300\n", "buy", "egg", 3, 300, 0, { {"egg", 5} }, "price outside band" },
        { "offer warm\nOnly a few.\nsell egg 2 120\n", "sell", "egg", 2, 120, 100, { {"egg", 0} }, "not enough copper" },
        { "offer warm\nNo grain.\nsell grain 1 10\n", "sell", "grain", 1, 10, 1000, { {"egg", 0} }, "item not in stock" },
        { "offer warm\nWeird.\nsell egg 0 0\n", "x", "egg", 0, 0, 1000, { {"egg", 0} }, "bad deal line" }
    };

    for (const auto& c : cases) {
        SCOPED_TRACE(c.text);

        TraderRecord validateTrader = MakeRecord();
        int64_t validateCopper = c.copper;
        const TradeDeal deal{ c.side, c.item, c.qty, c.price };
        const TraderTradeResult validateResult = Trader_ValidateDeal(validateTrader, deal, &c.items, &validateCopper);

        TraderRecord applyTrader = MakeRecord();
        int64_t applyCopper = c.copper;
        std::map<std::string, int64_t> applyItems = c.items;
        const TraderTradeResult applyResult = Trader_ApplyTrade(applyTrader, &applyCopper, &applyItems, c.text);

        if (c.reason && (std::string(c.reason) == "no deal" || std::string(c.reason) == "bad deal line")) {
            ASSERT_FALSE(applyResult.ok) << c.text;
            EXPECT_EQ(applyResult.reason, c.reason) << c.text;
            continue;
        }

        EXPECT_EQ(applyResult.ok, validateResult.ok) << c.text;
        EXPECT_EQ(applyResult.reason, validateResult.reason) << c.text;

        if (c.reason[0] == '\0') {
            EXPECT_TRUE(applyResult.ok) << c.text;
        } else {
            ASSERT_FALSE(applyResult.ok) << c.text;
            EXPECT_EQ(applyResult.reason, c.reason) << c.text;
        }
    }
}

TEST(TraderDeal, NullCopperSkipsTheCopperCheck) {
    const TraderRecord trader = MakeRecord();  // egg: price 120, band lo 60 hi 180, stock 32
    const TradeDeal deal{ "sell", "egg", 2, 120 };

    {
        int64_t copper = 100;
        TraderTradeResult res = Trader_ValidateDeal(trader, deal, nullptr, &copper);
        EXPECT_FALSE(res.ok);
        EXPECT_EQ(res.reason, "not enough copper");
        EXPECT_EQ(copper, 100);
    }

    {
        int64_t copper = 100;
        TraderTradeResult res = Trader_ValidateDeal(trader, deal, nullptr, nullptr);
        EXPECT_TRUE(res.ok) << res.reason;
        EXPECT_EQ(res.reason, "");
        EXPECT_EQ(copper, 100);
    }
}
#endif
