#pragma once

// The town quest board: a few deterministic offers per town and tier, rolled from the templates in
// resources/data/townquests.txt. Pure logic: no raylib, no GL, no world queries.

#include <cstdint>
#include <cstdio>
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

// Per-player in-memory quest state (host-authoritative; nothing is saved yet).
TownQuestState TownQuests_State(const std::string& uuid, const std::string& questId);
int TownQuests_Progress(const std::string& uuid, const std::string& questId);
bool TownQuests_Accept(const std::string& uuid, const TownQuest& q);
void TownQuests_ProgressAdd(const std::string& uuid, const TownQuest& q, int n);
bool TownQuests_Complete(const std::string& uuid, const TownQuest& q,
    const std::function<void(const TownQuest&)>& pay);
void TownQuests_Reset();

// (#3818) The world file's extras, one "townquest <uuid> <questId> <state> <progress>" line per quest that is not None:
// a None is the state a load starts in, so it is never written.
void TownQuests_Save(FILE* f);
// One extras line: true when it was this token's (its fields read or skipped, so the caller must not try the next token).
bool TownQuests_LoadLine(const char* tok, FILE* f);
