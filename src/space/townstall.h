#pragma once
#include <cstdint>
#include <string>
#include <vector>
#include "tradegoods.h"
// Town stall: pure, deterministic stock and pricing from a seed and region key. No UI/world/save/net.
std::vector<std::string> TownStall_Stock(uint64_t seed, const char* regionKey, const TradeGoodsTable& table);
int64_t TownStall_SellUnitPrice(uint64_t seed, const char* regionKey, const TradeGoodsTable& table, const std::string& item);
int64_t TownStall_BuyUnitPrice(uint64_t seed, const char* regionKey, const TradeGoodsTable& table, const std::string& item);
