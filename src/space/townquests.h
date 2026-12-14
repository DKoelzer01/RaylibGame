#pragma once

// The town quest board: a few deterministic offers per town and tier, rolled from the templates in
// resources/data/townquests.txt. Pure logic: no raylib, no GL, no world queries.

#include <cstdint>
#include <functional>
#include <string>
#include <vector>

struct TownQuest {
    std::string id, kind, title, target; // kind: fetch, craft, ruin, explore, escort
    int count = 1;                       // how many of `target`
    std::string item;                    // reward item ("" when none)
    int itemCount = 0;                   // how many of `item`
    int64_t copper = 0;                  // copper coins
    int tier = 1;                        // the tier the offer was rolled at
};
struct TownQuestOffer {
    TownQuest quest;
    bool deferred = false;      // eligible but not offerable now (escort: no escortable body)
    std::string deferReason;
};
enum class TownQuestState { None = 0, Accepted = 1, Completed = 2 };

int TownQuests_TemplateCount(); // how many templates loaded (tests run from the repo root)
std::vector<TownQuestOffer> TownQuests_Offers(const std::string& town, int tier,
    const std::string& region, uint64_t seed, bool escortAvailable);
