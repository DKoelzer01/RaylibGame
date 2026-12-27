#pragma once
#include <cstdint>
#include <cstdio>
#include <functional>
#include <map>
#include <string>
#include <vector>
#include "trader_purse.h"
#include "trader_rel.h"
#include "llm/trader_prompt.h"
class Scene;
class Inventory;
// Stand-in trader (#3212): data record and pure trade logic. No GL. Money is int64 copper.
// Model band per item (#5643), of the list price shown: what he sells 100..150 %, what he buys 50..90 %. A deal settles
// only inside the relationship's limits (trader_rel.h).
struct TraderStockEntry {
    std::string item;         // id as in resources/data/items.txt
    int64_t priceCopper = 0;  // base price per unit, 1..99999
    int64_t stock = 0;        // units carried; of a wanted good, the most he takes in one deal
    bool wanted = false;      // (#5757) a good he only buys: never sold, and a sale to him leaves `stock` alone
};
struct TraderRecord {
    std::string name;
    std::vector<TraderStockEntry> stock;  // the goods he sells, then those he wants; unique item ids
    const TraderStockEntry* Find(const std::string& item) const {
        for (const TraderStockEntry& e : stock) if (e.item == item) return &e;
        return nullptr;
    }
};
// One earlier exchange of a wire2 history (#3104): d = user turn, reply = assistant reply.
struct TraderTurn { std::string d; std::string reply; };
// (#4032) One deal of an accepted trade. side "sell": the trader sells (the player pays price*qty copper,
// gets qty of item, stock -= qty). "buy": the trader buys (the player hands over qty of item, gets
// price*qty copper, stock += qty).
struct TradeDeal { std::string side; std::string item; int64_t qty = 0; int64_t price = 0; };
struct TraderCarriedOffer { bool active = false; TradeDeal deal; bool traderOffered = false; };
// An in-progress trade conversation (#3104): the wire2 history so far, completed player turns and
// the current deal. round counts completed player turns, capped at 3 (the wire2 "round: r/3" max).
struct Trader_Conversation {
    std::vector<TraderTurn> history;
    int round = 0;
    std::string deal = "none";
    // The [here] time and place of the first turn built with a world (#3123): later turns reuse them, so the system
    // text stays byte-equal for KV reuse. Empty: not read yet. Stock is not frozen, it is read on every turn.
    std::string time, place;
    unsigned id = 0;   // LlmRequest::conversationId (#3123), given by the first request built for it
    TraderCarriedOffer carried;  // last offer, in-memory only; not serialised
};
// Append one exchange: push {d, reply} onto history keeping only the last 3 turns (drop the
// oldest), then round = min(round + 1, 3).
void Trader_Conversation_AddTurn(Trader_Conversation& c, const std::string& d, const std::string& reply);
// Parses the stock file: skip blank lines and lines starting with '#'. "trader <name>" exactly once,
// name non-empty. "item <id> <price> <qty>" (sold) and "want <id> <price> <qty>" (bought) exactly 4 tokens,
// price 1..99999, qty 1..999, no duplicate item id across both. false + *err (short reason) on any violation or unreadable file.
bool Trader_LoadStock(const std::string& path, TraderRecord* out, std::string* err);

// Ctx table in stock order: {"items":[{"id":..,"side":"sell"|"buy","qty":<stock>,"lo":<lo>,"hi":<hi>},...]}
// side "buy" for a wanted good. Bands: sell price..ceil(1.5 price), buy max(1, price/2)..floor(0.9 price).
std::string Trader_BuildCtxJson(const TraderRecord& trader);

struct TraderTradeResult {
    bool ok = false;
    std::string reason;   // rejection reason when !ok
    int64_t price = 0;
    int64_t qty = 0;
    std::string side, item;  // set by Trader_ApplyTrade when ok
};
// (#4032) Every deal-level check Trader_ApplyTrade makes, in one place, with no mutation. Same reasons,
// in the same order, with the same strings as the checks they replace. A null pointer skips that check.
// The price must lie between the best price `rel` allows and the outer limit (pay up to 150%, receive down to 50%).
// (#5643) `purse`: the trader buys only as many as it can pay for; result.qty is that number (deal.qty otherwise).
TraderTradeResult Trader_ValidateDeal(const TraderRecord& trader, const TradeDeal& deal,
                                      const std::map<std::string, int64_t>* playerItems, int64_t* playerCopper,
                                      const TradeRel& rel = TradeRel_Outer(), const TradePurse* purse = nullptr);
// Validates and applies one deal: copper, items, stock and the purse move together, or nothing does. result.qty is what
// moved. A player's payment goes into the purse up to its maximum.
TraderTradeResult Trader_ApplyDeal(TraderRecord& trader, int64_t* playerCopper, std::map<std::string, int64_t>* playerItems,
                                   const TradeDeal& deal, const TradeRel& rel, TradePurse* purse);
// (#5643) The same on a real inventory and wallet: the local player's and, on a host, a joined player's. Refused with
// "no room" when what is bought does not fit. A settled deal counts towards `player`'s relationship.
TraderTradeResult Trader_Settle(TraderRecord& trader, Inventory& inv, int64_t& copper, const TradeDeal& deal,
                                const std::string& player);
// The deal line of an accepted reply; false when it offers none.
bool Trader_ReplyDeal(const std::string& replyText, TradeDeal* out);
// The stand-in trader of resources/data/trader_stock.txt, loaded once: one stock record for the host and its panel.
// nullptr when the file does not load.
TraderRecord* Trader_Stock();
// (#5643) The units it carries go with the world, like its purse: a world without "tstock <trader> <item> <units>"
// lines has the file's stock.
void Trader_StockReset();
void Trader_StockSave(FILE* f);
bool Trader_StockLoadLine(const char* tok, FILE* f);
// Parses replyText (3-line trade text) via Ai_ParseTradeText ("llm/aischema.h"), applies the deal:
// sell: copper -= price*qty, items[item] += qty, stock -= qty. buy: items[item] -= qty (erase at 0),
// copper += price*qty, stock += qty. Reject, no state change, reason: parse fails or no deal
// ("no deal"); item not in stock ("item not in stock"); sell qty > stock ("not enough stock");
// buy qty over player items ("item not in stock"); price outside lo..hi on either side
// ("price outside band"); sell total > copper ("not enough copper"); sell with null playerCopper
// ("player copper unknown").
// AiJson numbers are doubles: check IsInt(), cast static_cast<int64_t>.
TraderTradeResult Trader_ApplyTrade(TraderRecord& trader, int64_t* playerCopper,
                                    std::map<std::string, int64_t>* playerItems,
                                    const std::string& replyText, const TradeRel& rel = TradeRel_Outer(),
                                    TradePurse* purse = nullptr);

// True when RAYLIBGAME_TRADER_LLM is set, or, when it is unset/empty, when settings.txt has `llm 1` (LlmModeOn; EnvFlagOr's default). The env var overrides the stored switch both ways.
// Off (default): no Llm_Submit call at all; the trader answers with the schema fallback.
bool Trader_LlmEnabled();
// RAYLIBGAME_TRADER_HISTORY (EnvFlag, default off): the talk request carries conv's last 3 turns. Off: byte-identical to no history.
bool Trader_HistoryEnabled();

struct TraderReply {
    std::string text;          // model reply or fallback
    bool usedFallback = false;
    std::string reason;        // validator reason when the model reply was rejected
};
// One request. LlmRequest: persona = Trader_BuildSystem(Trader_PromptCtxFor(trader, round, deal))
// (placeholder defaults); messages = history entries {user d, assistant reply} then
// {user Trader_BuildTurn(ctx, playerLine)}. maxTokens 44,
// grammar = AiGrammar_TradeText over Trader_BuildCtxJson (empty when either fails to build),
// deadlineSec 4.0. Llm_Submit, then Llm_Pump loop (1 ms sleep) until the callback or 4.0 s elapsed
// (Llm_Cancel). Fallback = AiSchema_Load("trade_reply", ...).fallback, the literal
// "deflect flat\nNot today, friend.\n-\n" on load failure. Return the fallback, usedFallback true, when:
// flag off; status != LlmStatus::Ok; or Ai_ValidateTradeReply (out = AiJson Str of the text,
// ctx = parsed Trader_BuildCtxJson(trader)) fails.
// An accepted reply is then price-checked (trader_price.h): disagreeing speech clauses are replaced and the deal line
// gets the rule price (the local player's opening price with this trader), so the deal settles and shows at it.
// onPartial is forwarded to LlmRequest.onPartial; partials are unvalidated, not price-checked text: never show them
// to the player (Trader_TalkSpeech is the checked view), replace do not append;
// the final reply or fallback text arrives as before.
TraderReply Trader_RequestTrade(const TraderRecord& trader, const std::string& playerLine,
                                std::function<void(const std::string&)> onPartial = nullptr);

// Request then apply: usedFallback -> return {false, "trader refused", 0, 0}, no state change; else
// Trader_ApplyTrade on the reply text. *reply gets the TraderReply.
TraderTradeResult Trader_Converse(TraderRecord& trader, int64_t* playerCopper,
                                  std::map<std::string, int64_t>* playerItems,
                                  const std::string& playerLine, TraderReply* reply,
                                  std::function<void(const std::string&)> onPartial = nullptr);

// Conversation overload (#3104): the request carries conv's history, round and deal; after a
// non-fallback reply the exchange (sent sanitized turn d, model reply) is recorded in conv.
// A fallback or refusal records nothing.
TraderTradeResult Trader_Converse(TraderRecord& trader, const std::string& playerLine,
                                  Trader_Conversation& conv, int64_t* playerCopper,
                                  std::map<std::string, int64_t>* playerItems, TraderReply* reply,
                                  std::function<void(const std::string&)> onPartial = nullptr);

// The SPEECH line of a partial wire2 reply: text after the first '\n' up to the next '\n' or end; "" if no second line yet.
std::string Trader_PartialSpeech(const std::string& partial);

// Async talk seam (#3104): Begin submits, Pump drives (calls Llm_Pump itself), Cancel drops.
// (#3087) With the trader switched on, Begin decides the deal from the player's line (trader_talk.h) and asks the model
// for the words only: the talk ends Done with code's deal and lines even when the model gives nothing (reply.reason
// says why). Only "accept" is applied at once, to `copper` / `items`, through validation.
enum class TraderTalkState { Idle, Waiting, Streaming, Done, Failed };
struct TraderTalk {
    TraderTalkState state = TraderTalkState::Idle;
    unsigned id = 0;              // LlmRequestId
    double deadlineSec = 0.0;     // absolute steady_clock seconds, begin + 4.0
    std::string partial;          // whole filtered reply so far; engine backend only
    TraderReply reply;            // final or fallback; valid on Done and Failed
    TraderTradeResult trade;      // valid on Done when !reply.usedFallback
    TraderRecord* trader = nullptr;
    int64_t* copper = nullptr;
    std::map<std::string, int64_t>* items = nullptr;
    Trader_Conversation* conv = nullptr;
    std::string sentTurn;
    std::string playerLine;         // sanitized; names the item for the price check
    // (#3087) Code decided the deal before the request; the model only words it. Such a talk always ends Done.
    bool decided = false;
    TraderTalkResult result;       // that decision, as the prompt takes it
};
void Trader_TalkBegin(TraderTalk& t, TraderRecord& trader, const std::string& line,
                      Trader_Conversation* conv, int64_t* copper,
                      std::map<std::string, int64_t>* items, const Scene* world = nullptr);
// #3123: reads what is known of conv's next request ahead, in the background (Llm_Prepare). world as for TalkBegin.
void Trader_TalkPrepare(const TraderRecord& trader, Trader_Conversation& conv, const Scene* world);
void Trader_TalkPump(TraderTalk& t);
void Trader_TalkCancel(TraderTalk& t);
bool Trader_TalkBusy(const TraderTalk& t);
std::string Trader_TalkSpeech(const TraderTalk& t);
std::vector<std::string> Trader_TalkSpeechClauses(const TraderTalk& t);
// The text the engine warm-up pre-builds: every request's sharedPrefix (the fixed system text and its newline).
std::string Trader_WarmPrefixText(bool adapter = false);
// Test-only override of the TalkBegin wall deadline (s); default 4.0.
void Trader_TalkSetDeadlineForTests(double seconds);
