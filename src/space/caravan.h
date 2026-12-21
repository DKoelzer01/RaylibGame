#ifndef CARAVAN_H
#define CARAVAN_H

// Trader v0 part 2 (#3781): the stand-in trader itself. The authority visits one player with a caravan: a visit comes
// 1-2 hours of world time after the last one (rolled on the gameplay RNG), lasts five minutes and stands on the first
// build plot of the player's nearest body. While it is up, a player within kCaravanNearMeters of the stand may open
// its barter window and trade against the goods the caravan carries (tradegoods.h). No drawing, no net message yet.

#include <cstdint>
#include <cstdio>
#include <map>
#include <string>
#include <vector>
#include "dvec3.h"
#include "tradegoods.h"

// Tuning (user, #3781): the gap between two visits, how long one lasts, and how close the player must be to trade.
constexpr double kCaravanVisitMinGapSeconds = 3600.0, kCaravanVisitMaxGapSeconds = 7200.0, kCaravanVisitSeconds = 300.0, kCaravanNearMeters = 12.0;

class Scene;
struct MsgCaravanState;

void Caravan_Update(Scene& world, float dt);   // the authority's visit timer
void Caravan_Reset();
void Caravan_Save(FILE* f);
bool Caravan_LoadLine(const char* tok, FILE* f);
bool Caravan_VisitActive();
double Caravan_VisitEnd();
uint32_t Caravan_VisitId();
double Caravan_NextVisit();
uint64_t Caravan_StandBody();                  // Planetoid::id, 0 = none
DVec3 Caravan_StandPoint();                    // body-local (first plot's Plot::origin)
bool Caravan_BarterAvailable();
bool Caravan_NearStand(uint64_t bodyId, DVec3 local); // a visit is up and body-local `local` on that body is within kCaravanNearMeters (the host asks it of a joined player)
bool Caravan_RequestBarter();                  // true if it opened
bool Caravan_BarterOpen();
void Caravan_CloseBarter();
int64_t Caravan_TradesCompleted();
int64_t Caravan_StockOf(const std::string& item); // 0 if not carried
std::vector<TradeGoodsEntry> Caravan_Goods();
TradeGoodsResult Caravan_Deal(int64_t* playerCopper, std::map<std::string, int64_t>* playerItems,
                              const std::string& side, const std::string& item, int64_t qty);
// (#3781) The caravan over the net: the host sends Caravan_StateMsg() to joined clients when Caravan_StateRev() changes (a visit
// starts, a deal moves the stock) and at join; a client feeds what it hears to Caravan_ApplyMirror, after which
// Caravan_VisitActive/NearStand/Goods/StockOf answer from the mirror (a client never rolls visits of its own).
uint32_t Caravan_StateRev();                   // rises with every change the clients must hear (starts at 1)
MsgCaravanState Caravan_StateMsg();            // the visit, stand and stock as they are now
bool Caravan_ApplyMirror(const MsgCaravanState& m); // false (nothing changed) for a stale seq; true when applied
void Caravan_ResetMirror();                    // a client forgets the mirrored visit and its seq (a join, a disconnect)
void Caravan_ForceVisit();                     // tests/debug: a visit starts on the next Update
void Caravan_SetVisitForTests(double start, double end, uint32_t id, double next);
void Caravan_SetStandForTests(uint64_t bodyId, DVec3 local);

#endif
