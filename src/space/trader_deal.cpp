#include "trader.h"

TraderTradeResult Trader_ValidateDeal(const TraderRecord& trader, const TradeDeal& deal,
                                      const std::map<std::string, int64_t>* playerItems, int64_t* playerCopper,
                                      const TradeRel& rel, const TradePurse* purse) {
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
        if (entry->wanted) {
            result.reason = "item not for sale";
            return result;
        }
        if (deal.qty > entry->stock) {
            result.reason = "not enough stock";
            return result;
        }
        if (deal.price < TradeRel_PayCopper(entry->priceCopper, rel.payBestPct) ||
            deal.price > TradeRel_PayCopper(entry->priceCopper, 150)) {
            result.reason = "price outside band";
            return result;
        }
        if (playerCopper && total > *playerCopper) {
            result.reason = "not enough copper";
            return result;
        }
    }

    if (deal.side == "buy") {
        if (entry->wanted && deal.qty > entry->stock) {
            result.reason = "wants only " + std::to_string(entry->stock);
            return result;
        }
        // A buy pays the player: without the player's item map we cannot
        // check they hold the item, so nothing may move.
        if (!playerItems) {
            result.reason = "player items unknown";
            return result;
        }
        auto it = playerItems->find(deal.item);
        if (it == playerItems->end() || it->second < deal.qty) {
            result.reason = "player lacks item";
            return result;
        }
    }

    // Buy pays the player: the relationship caps the payout, checked before any mutation.
    if (deal.side == "buy" &&
        (deal.price < TradeRel_ReceiveCopper(entry->priceCopper, 50) ||
         deal.price > TradeRel_ReceiveCopper(entry->priceCopper, rel.receiveBestPct))) {
        result.reason = "price outside band";
        return result;
    }

    result.qty = deal.qty;
    if (deal.side == "buy" && purse) {
        result.qty = std::min<int64_t>(deal.qty, purse->left / deal.price);
        if (result.qty <= 0) {
            result.reason = "trader has only " + std::to_string(purse->left) + " copper left";
            return result;
        }
    }

    result.ok = true;
    return result;
}
