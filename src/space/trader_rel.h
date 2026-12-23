#pragma once
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>
// Trader relationship (#3212): a small host-owned table (player, trader) -> points, saved with the world, and the one
// limits table (resources/data/trader_relationship.txt) that turns points into prices. No GL, no model.
// Percentages are of the stock record's list price; "pay" is the player buying, "receive" the player selling.
// Open = the trader's first price (the rule price today), best = the furthest the player can get him.

struct TradeRel {
    int points = 0;         // -100..100
    std::string tier;       // hostile, wary, neutral, liked, trusted
    int payOpenPct = 100;
    int payBestPct = 100;
    int receiveOpenPct = 90;
    int receiveBestPct = 90;
};
struct TradeRelTier {
    std::string name;
    int minPoints = -100;
    int payOpenPct = 100, payBestPct = 100, receiveOpenPct = 90, receiveBestPct = 90;
};

// "tier <name> <minPoints> <payOpen> <payBest> <receiveOpen> <receiveBest>" lines, lowest tier first; '#' comments.
// false + *err: unreadable, a bad line, the first tier not at -100, points not rising, pay outside 100..150, receive
// outside 50..90, or an opening price better for the player than the best one.
bool TradeRel_LoadTable(const std::string& path, std::vector<TradeRelTier>* out, std::string* err);

// The one read. A pair never seen has 0 points. (A faction offset can be added in here.)
TradeRel TradeRel_Read(const std::string& player, const std::string& trader);
// The outer limits (pays 100..150, receives 50..90): what no deal may pass, whoever the player is.
TradeRel TradeRel_Outer();

// Unit prices in copper: what the player pays rounds up, what he receives rounds down.
int64_t TradeRel_PayCopper(int64_t listCopper, int pct);
int64_t TradeRel_ReceiveCopper(int64_t listCopper, int pct);

// The day trade gains count by: one length world-wide, so travel between bodies does not start a new day.
constexpr double kTradeDaySeconds = 1200.0; // GUESS
long long TradeRel_Day(double worldSeconds);

// Moves every trader's entry for `from` to `to` (a world opened on another PC continues as its owner).
void TradeRel_ReplacePlayer(const std::string& from, const std::string& to);

// A settled trade. listValue is units * list price, positive when the player bought and negative when he sold, so a
// buy-back cancels. +1 point per 500 copper of net value per item per game day, the remainder carried; at most +5 a
// day; trade alone stops at 40.
void TradeRel_RecordTrade(const std::string& player, const std::string& trader, const std::string& item,
                          int64_t listValue, long long day);

// World file lines "traderel ..." and "traderel_net ...". LoadLine returns false for any other token.
void TradeRel_Reset();
void TradeRel_Save(FILE* f);
bool TradeRel_LoadLine(const char* tok, FILE* f);
