#pragma once

// Research (#1030; the factory and progression doc, section 7.6): from tier 3 a tree of nodes researched in labs with packs.
// This is the data model: the nodes (resources/data/research.txt), a team's research state (done, queue, progress, insight)
// kept as save lines in the team record, the join rule and what a player may see. Labs, packs, the Research tab, tier
// milestones and the recipe gating come in their own steps (doc section 8); nothing is gated by research yet.

#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <set>
#include <string>
#include <vector>

struct ResearchNode {
    std::string id, name;
    int tier = 3;                      // 3 Steam .. 7 Rocketry
    bool core = true;                  // required for its tier's milestone; else a branch on `line`
    std::string line;                  // a branch's line: combat, logistics, efficiency, magic, mining, exploration
    int units = 1;                     // research units; each takes one of every pack in `packs` and unitSeconds in one lab
    float unitSeconds = 10.0f;
    std::vector<std::string> packs;    // pack items consumed per unit
    std::vector<std::string> needs;    // prerequisite nodes
    std::vector<std::string> unlocks;  // "recipe:<output>", "machine:<part>"
    std::string tome;                  // a magic cross link: the tome page it needs ("" none)
};

// The node table: loaded once from resources/data/research.txt (or a test's text).
bool Research_LoadText(const std::string& text, std::string& error);
bool Research_Load(const char* path = "resources/data/research.txt");
const std::vector<ResearchNode>& Research_Nodes();
const ResearchNode* Research_Find(const std::string& id);
// Checks: unique ids, every prerequisite exists, no cycles, a node needs nothing of a later tier, its packs are its tier's
// kind and earlier ones, no core node needs a tome page. The problems, one a line ("" none).
std::string Research_Validate();
const char* Research_PackOfTier(int tier); // "steam_pack" (3) .. "rocket_pack" (7); "" outside

inline std::function<std::string(int tier, int line)> gMilestoneSaveFields; // (#3770) a milestone line's trailing save fields, installed by ResearchGate_LoadMilestonesText; "" the line is unknown

// A team's research.
struct ResearchState {
    std::set<std::string> done;
    std::vector<std::string> queue;          // in order; labs take the first they have the packs for
    std::map<std::string, int> progress;     // units finished of a node not yet done (kept when it leaves the queue)
    double insight = 0.0;                    // (#3666) activity insight in units, waiting for a queued node (at most kInsightPoolMax)
    std::map<std::string, int> boosted;      // (#3666) units boosts have given a node not yet done; all boosts share one cap
    std::set<std::pair<int, int>> milestoneDone; // (#1271) tier milestone lines met: (tier, line index in tiers.txt order)
    std::map<std::string, int> killCounts; // (#3770) credited kills by species id, plus "any" for hostile kills
    bool ladderMigrated = false;             // (#1272) an old save's tiers and research were mapped to the new ladder (once)
    std::string Text() const;                // as save lines
    bool FromText(const std::string& text);  // false: nothing parsed
    bool Done(const std::string& node) const { return done.count(node) > 0; }
};
bool Research_CanStart(const ResearchState& s, const ResearchNode& n); // not done, and every prerequisite done
// What the team may see of a node (decided): its current tier in full, the next tier's names only (no costs), later hidden.
// Done nodes are always shown.
enum class ResearchSight { Hidden, NameOnly, Full };
ResearchSight Research_Sight(const ResearchState& s, const ResearchNode& n, int teamTier);
// A player joining a team: the team gets what the joiner had (decided: the team's research, and leaving keeps yours):
// done is the union, progress and boosted the larger, insight the larger; the team's queue stays.
void Research_Merge(const ResearchState& from, ResearchState& into);
// (#1193) Labs: the first queued node a lab of `maxTier` can run (startable, its tier at most the lab's; nullptr none), and
// `units` research units of `tier` added to the first such queued node of that tier. A node with all its units is done
// and leaves the queue; the names of the nodes done are returned.
const ResearchNode* Research_HeadFor(const ResearchState& s, int maxTier);
std::vector<std::string> Research_AddUnits(ResearchState& s, int tier, int units);

// (#3666, decisions.md Cross-route rules 3) Research boosts (activity insight, cache boosts): together they give a node at
// most kResearchBoostShare of its units (floor of the preset-scaled cost), so they never research a node by themselves.
// Labs are exempt. Research_Boost: `units` onto the named node (need not be queued) under that cap, the node done when its
// progress reaches its cost; returns the units applied (the rest is dropped).
constexpr double kResearchBoostShare = 0.25;  // GUESS
constexpr double kInsightPoolMax = 10.0;      // units stored while nothing queued can take them (GUESS)
constexpr double kInsightPerKillTier = 0.25;  // a kill: this many units a creature tier (GUESS)
constexpr double kInsightPerStudy = 1.0;      // a magic study, times what the study was worth: 1 first, then less (GUESS)
int Research_Boost(ResearchState& s, const std::string& node, int units);
// Activity insight: added to the pool, whose whole units then go to the queued nodes that can start, in queue order, under
// the boost cap. Returns the names of the nodes this finished.
std::vector<std::string> Research_AddInsight(ResearchState& s, double units);

// (#1614) A research note: `units` toward the named node's progress (need not be queued). Notes contribute
// at most 25% of a core node's units, 50% of a branch node's (floor of the preset-scaled cost, #4284), so
// notes alone never finish a node. Returns the units applied (0: unknown or done node, units <= 0, or
// progress at or past the cap).
int Research_GrantNote(ResearchState& s, const std::string& node, int units);

// (#1614) A research note item "<nodeId>_note" names a node; reading it grants units via Research_GrantNote (caps apply).
std::string ResearchNote_NodeFor(const std::string& item); // the node id the item names, "" if not a note
int ResearchNote_Units(const std::string& node);           // one note's units: 10% of the node's, at least 2; 0 if unknown
int Research_GrantNoteItem(ResearchState& s, const std::string& item); // parse the item id and grant: units applied

// (#1886) A change to the queue, as the research tab makes it: Add a node the team sees in full (not done, not queued; at
// most kResearchQueueMax), Remove it, or move it Up one place. The tab applies it here offline; a joined client sends it
// to the host (MsgResearchQueue), which applies it to the team's state with the team's tier. False: refused or no change.
enum class ResearchQueueOp : uint8_t { Add = 1, Remove = 2, Up = 3 };
constexpr size_t kResearchQueueMax = 32;
bool Research_QueueAction(ResearchState& s, ResearchQueueOp op, const std::string& node, int teamTier);

// The team record's block (saved with the world as team_research <id> ... team_research_end).
ResearchState& Research_Team(int team);
void Research_Reset();
std::string Research_TeamText(int team);       // what the team record keeps
void Research_SetTeamText(int team, const std::string& text);
