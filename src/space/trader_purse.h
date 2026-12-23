#pragma once
#include <cstdint>
#include <cstdio>
#include <string>
// Each trader's money (#5643, user ruling 12-22): a fixed purse, shared by all players and owned by the host, saved
// with the world, full again after 7 trade days (TradeRel_Day). Sizes: resources/data/trader_purse.txt.
constexpr const char* kCaravanPurseId = "caravan"; // one caravan per world: a new visit is the same trader

struct TradePurse {
    int64_t left = 0, max = 0;
    long long day = 0; // the trade day `left` was last refilled to
};

// Adds the share of each day since p.day, up to max: any 7 days add exactly max. A day not past p.day adds nothing.
void TradePurse_Refill(TradePurse& p, long long day);
// The purse of trader `id`, refilled to `day`; full when never used. An id the data does not name has no money.
TradePurse& TradePurse_Get(const std::string& id, long long day);
void TradePurse_Reset();                          // a new world, and before a load
void TradePurse_Save(FILE* f);                    // "purse <id> <left> <day>"
bool TradePurse_LoadLine(const char* tok, FILE* f);
