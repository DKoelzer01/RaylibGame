#pragma once
#include <cstdint>
#include <string>
#include <vector>
class Inventory; // townmarket.cpp includes "inventory.h"
// Town market stall (#3818 sub-step 2a): fixed buy/sell prices per region;
// pure host-authoritative logic, no mutable market state (nothing to save or
// replicate). The deterministic market (#3079) replaces these prices later.
struct TownMarketPrice { std::string item; int64_t baseCopper = 0; };
struct TownMarketRegion { // biome = lower-case biome name, e.g. "forest"
    std::string biome; std::vector<TownMarketPrice> prices;
    const TownMarketPrice* Find(const std::string& item) const;
};
struct TownMarket {
    std::vector<TownMarketRegion> regions;
    const TownMarketRegion* FindRegion(const std::string& biome) const;
};
bool TownMarket_Load(const std::string& path, TownMarket* out, std::string* err);
struct TownMarketResult { bool ok = false; std::string reason; int64_t unitPrice = 0; int64_t total = 0; int qty = 0; };
int64_t TownMarket_SellUnitPrice(const TownMarket& m, const std::string& biome, const std::string& item);
int64_t TownMarket_BuyUnitPrice(const TownMarket& m, const std::string& biome, const std::string& item);
TownMarketResult TownMarket_SellItem(const TownMarket& m, const std::string& biome, Inventory& inv, int64_t& copper, const std::string& item, int qty);
TownMarketResult TownMarket_BuyItem(const TownMarket& m, const std::string& biome, Inventory& inv, int64_t& copper, const std::string& item, int qty);
