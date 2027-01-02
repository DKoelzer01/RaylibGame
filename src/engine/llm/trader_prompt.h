#pragma once
#include <cstdint>
#include <string>
#include <vector>
struct LlmTokenizer;
// Serving-prompt builder (#3104): the fixed system text lives in resources/ai/prompts/trader_system.txt
// (read cwd-relative in binary, every '\r' erased); kTraderSystemFixed in trader_prompt.cpp is the
// inline fallback when the file cannot be read.
struct TraderPromptItem { std::string item; int qty; int lo; int hi; };
struct TraderPromptCtx { std::string name, trade, temper, honesty, haggle, speech, of; std::vector<std::string> memory; std::string place, time, them; std::vector<TraderPromptItem> stock, wants; std::vector<std::string> news; int round = 0; int maxRounds = 3; std::string deal = "none"; };
std::string Trader_BuildSystem(const TraderPromptCtx& ctx);
std::string Trader_BuildTurn(const TraderPromptCtx& ctx, const std::string& playerLine);
// The player line as the game puts it into Trader_BuildTurn: text-safe, guillemet-free, spaces collapsed (#3105).
std::string Trader_SanitizePlayerLine(const std::string& line);
std::string Trader_SharedPrefixText(); // #3598: the trader's fixed system text (the prompt file, else the inline fallback), identical for every trader and call; the leading sharedPrefix of every trader request

// "Code decides, model talks" prompt (#3087): the deal is already decided; the model writes only a mood line and a speech
// line. One builder for the game, the eval and the data generator.
struct TraderTalkResult {
    std::string action = "talk";  // offer, accept, counter, refuse or talk
    std::string good;             // item id; "" when the action names none
    int count = 0;
    int price = 0;                // copper each. Never in the prompt: code writes the price sentence.
    std::vector<std::pair<std::string, int>> prices;  // price questions naming two or more goods: (item id, rule price copper each), in order named.
    bool traderBuys = false;      // the trader buys `good` from the customer
    std::string tier = "neutral", tone = "plain";
    std::string name = "Otto", trade = "trader", temper = "calm", speech = "plain";
    std::string place, time;
    std::vector<std::string> sells, buys;  // talk only: the goods he sells and buys
};
struct TraderTalkPrompt { std::string system, user; };
// `playerLine` is sanitised here (Trader_SanitizePlayerLine). The goods lists go in only when it asks about goods.
// Two variants, chosen by whether the trader adapter is loaded: with it the fixed text carries no example.
TraderTalkPrompt Trader_BuildTalk(const TraderTalkResult& r, const std::string& playerLine, bool adapter = false,
                                  const char* exampleText = nullptr);
// Post-check: true when `speech` reuses 4 or more words in a row of the prompt (the player line included). The words
// of `goods` (item ids; plurals too) count on neither side, so naming the goods on sale is no copy; a run touching
// one of `names` (place, trader), said whole, does not count either.
bool Trader_TalkCopiesPrompt(const TraderTalkPrompt& prompt, const std::string& speech,
                             const std::vector<std::string>& goods = {}, const std::vector<std::string>& names = {});
// True when `speech` is the player's line said back (case and punctuation aside): for lines too short for the run test.
bool Trader_TalkRepeatsLine(const std::string& speech, const std::string& playerLine);
// The one switch for how the prompt ends: true appends Qwen3's empty think block, in the game and in the eval.
// Off since the 60-case measurement (#3087): 38 replies passed the checks without the block, 8 with it.
constexpr bool kTraderTalkThinkBlock = false;
bool Trader_AppendEmptyThink(const LlmTokenizer& tok, std::vector<int32_t>* ids, std::string* err);
// The fixed leading text of every talk system message (the engine's shared KV prefix).
std::string Trader_TalkSharedPrefix(bool adapter = false);
constexpr size_t kTraderTalkHistoryTurns = 3;  // last turns a talk prompt carries, as Trader_BuildTalkRequest does
// ChatML ids with the generation prompt; thinkBlock appends Qwen3's empty think block (false + *err without those tokens).
// history (oldest first, {d, reply}) renders as user/assistant pairs before the user turn, capped at the last
// kTraderTalkHistoryTurns; empty history is exactly system + user ids.
bool Trader_TalkPromptIds(const LlmTokenizer& tok, const TraderTalkResult& r, const std::string& playerLine, bool thinkBlock,
                          std::vector<int32_t>* ids, std::string* err, bool adapter = false,
                          const char* exampleText = nullptr,
                          const std::vector<std::pair<std::string, std::string>>& history = {});
const uint32_t kTraderTalkMaxTokens = 44;  // the game's reply budget (#3104)
