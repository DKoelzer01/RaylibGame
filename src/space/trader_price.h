#pragma once
#include <string>
#include "trader.h"
// Price check on the trader model's speech (#3212, user ruling 12-22: the economy is rule-based, the model only talks).
// The rule price is the stock record's unit price. A price in a clause is: a number or number word not followed by a
// counted thing ("two eggs", "three days", "one of"), any amount with a coin word, "free", "half", "double", "twice",
// "for nothing", and any digit. A clause is judged alone for its numbers; earlier text only says which item is meant.
// Money of other worlds ("penny") and listed foreign number words fail. A coin word with no number, a lone "one", and
// "a grand" / "a quarter" are prices only in price talk. Limit: a number word in no list, outside "<item> ... each.",
// passes. Every doubt about a read amount fails.

// Code's own price line, "For bread, thirty copper each." (#3087). copper in 1..999999.
std::string Trader_PriceSentence(std::string item, int64_t copper);

// True when every price in `clause` agrees with the rule price. `context` is earlier text that may name the item;
// dealQty > 0 lets "both" / "total" amounts be dealQty * price.
bool Trader_ClauseAgrees(const TraderRecord& trader, const std::string& clause, const std::string& context,
                         int64_t dealQty = 0);

// The '|' separated speech with every disagreeing clause replaced by a template line built from the rule price
// (letters only, so it still parses as a trade reply). *replaced (optional) gets the number of clauses replaced.
// other (optional, side unknown): a clause may agree with its prices instead; templates still use `trader`'s.
std::string Trader_CheckSpeech(const TraderRecord& trader, const std::string& speech, const std::string& context,
                               int64_t dealQty, int* replaced = nullptr, const TraderRecord* other = nullptr);

// Streaming: the leading complete clauses that agree. An unfinished clause (`closed` false for the last one) and
// everything from the first disagreeing clause on are held back until the final reply.
std::string Trader_CheckedPartial(const TraderRecord& trader, const std::string& speech, const std::string& context,
                                  bool closed, const TraderRecord* other = nullptr);

// Final replies checked since process start, for the replacement rate.
struct TraderPriceStats { long long clauses = 0; long long replaced = 0; };
TraderPriceStats Trader_PriceStats();
