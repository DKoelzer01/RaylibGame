#pragma once
#include <functional>
#include <string>
#include <vector>
#include "llm.h"
#include "trader.h"
#include "trader_lines.h"
// "Code decides, model talks" (#3087): the decision for a player line, the model request, the checks on the model's
// speech and the lines code writes. No GL.

// The deal of one line: Trader_ReadLine + Trader_Decide under `rel`. Action accept (read in full and inside the
// limits: it settles), offer, counter (his price was outside the limits), refuse (wrong side, or sold out) or talk.
// Name, place and time are left for the caller.
TraderTalkResult Trader_PlanTalk(const TraderRecord& trader, const std::string& playerLine, const TradeRel& rel,
                                 const TraderCarriedOffer* carried = nullptr);

struct TraderTalkButton { std::string good; bool traderBuys = false; };  // traderBuys: "Sell <good>", else "Buy <good>"
std::vector<TraderTalkButton> Trader_TalkButtons(const TraderRecord& trader, const std::string& playerLine, const TradeRel& rel, const std::function<bool(const std::string&)>& carries);
std::string Trader_TalkButtonLine(const TraderTalkButton& b);

 // The request the game sends for a decided result. The prompt is Trader_BuildTalk's. history (oldest first)
 // is pushed as user/assistant pairs before the current user message, capped at the last 3 turns.
LlmRequest Trader_BuildTalkRequest(const TraderTalkResult& r, const std::string& playerLine,
                                   const std::vector<TraderTurn>& history = {});

// The whole reply in the 3-line trade form ("act mood", speech, deal or "-"): the model's clauses that pass the
// checks, then code's own sentence. A talk with none left gets a neutral line. *why is set when any of the model's
// speech was not used (and is left as given otherwise).
std::string Trader_TalkReply(const TraderRecord& trader, const TraderTalkResult& r, const std::string& playerLine,
                             const std::string& modelText, std::string* why);

// The written-sentence case for a decided result, or "" when no written case applies. An insult-class line is
// "insult" only when it is a genuine insult, else "junk" (command/noise/injection).
std::string Trader_WrittenCase(const TraderRecord& trader, const TraderTalkResult& r, const std::string& playerLine);

// True when some non-trade sentence of the line names something outside the game world.
bool Trader_TalkIsOffworld(const std::string& playerLine);

// The whole reply in the 3-line trade form built from a written sentence (mood "flat") plus, for offer/counter/accept,
// code's own price sentence. "" when no case applies or no line is picked. *conv remembers the last pick per case.
std::string Trader_WrittenReply(const TraderRecord& trader, const TraderTalkResult& r, const std::string& playerLine,
                                Trader_Conversation* conv, const TraderLineSet& set, uint32_t random);

// Streaming: the finished clauses of a partial model reply that pass the checks.
std::string Trader_TalkPartial(const TraderRecord& trader, const TraderTalkResult& r, const std::string& playerLine,
                               const std::string& partial);
