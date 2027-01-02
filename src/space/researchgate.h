#pragma once

// Research gating and tier milestones (#1271, ladder step L1; the factory and progression doc, section 7.6).
//
// ON since ladder step L6b (RAYLIBGAME_LADDER=0 or ResearchGate_SetOn(false): off). Creative mode and scripted placements are free.
// Step L6 switches it on, in the same series as the tier rewrite and the save migration (L7), so no build gates recipes
// without migrating saves.
//
// Gating: a recipe or a machine that a research node unlocks (research.txt "unlocks recipe:<output> machine:<item>") is
// allowed once the team has that node done. Things no node names are not gated here (tiers 0-2 unlock with their tier's
// milestone: step L5). Hooks: RecipeBook_Unlocked (the crafting screens and the server's craft check) and BuildTool_Place.
//
// Tier milestones (tiers 3-7) come from tiers.txt, as indented lines under a tier:
//     milestone | deliver <item> <n>            | text     (consumed at a lab)
//     milestone | build lab_node                | text     (a boiler and steam engine feeding a lab that completes a node)
//     milestone | build throughput <item> <per minute> <minutes> [or throughput ...] | text   (sustained, from the statistics)
//     milestone | build rocket_on_pad           | text
//     milestone | find <find id>                | text     (coal_seam, crystal_sample, vent_sample, seafloor_survey,
//                                                           moon_survey, sounding_rocket; a ruin schematic replaces a find
//                                                           whose feature the world lacks: step L6)
//     milestone | core                                | text     (#3770) the tier's core research done; takes no argument
// Every line but a CIV one is required (#3782); " or " separates alternatives within a line. A tier's milestone is met when all of its core nodes
// are done and every non-CIV line is (the team's research state records the lines done, in any order).

#include "plots.h"
#include "research.h"
#include <string>
#include <vector>

class Inventory; // (#3907) the requester's inventory: the host runs the hand-in on it

bool ResearchGate_On();
void ResearchGate_SetOn(bool on);

// The node whose unlocks name it, or nullptr (not gated by research).
const ResearchNode* ResearchGate_NodeForRecipe(const std::string& output);
const ResearchNode* ResearchGate_NodeForPart(PartType t); // by its item (PartCostItem) or its machine name
const ResearchNode* ResearchGate_NodeForMachineItem(const std::string& item); // (#1271 L6b) "machine:<item>"
// (#1271 L6b) Main thread, every frame (twice a second): the machine recipes (machine_recipes.txt) whose outputs the team's
// research has not unlocked go to the factory, which never starts them (Factory::SetLockedOutputs); the gate off: none.
void ResearchGate_Update();
// (#1271 L6b) For a machine's panel: "2 recipes locked: research Steelmaking (tier 3)", or "" (none locked).
std::string ResearchGate_MachineLockNote(PartType t);
// Allowed: the gate is off, no node names it, or its node is done.
bool ResearchGate_RecipeAllowed(const ResearchState& team, const std::string& output);
bool ResearchGate_PartAllowed(const ResearchState& team, PartType t);
// The research that gates now: a selected team's (a server checking a player's craft), else the local player's team.
void ResearchGate_SelectTeam(int team); // 0: the local player's again
int ResearchGate_SelectedTeam(); // the pinned team, 0: the local player's again
const ResearchState& ResearchGate_Team();
// (#1348) The tome gates the magic machines and recipes a page lists (tome.txt "unlocks machine:<item> recipe:<output>"):
// true when RAYLIBGAME_MAGIC is on, not creative, a page lists it and the gating team (as ResearchGate_Team) hasn't written it.
bool ResearchGate_TomeBlocksPart(PartType t);
bool ResearchGate_TomeBlocksRecipe(const std::string& output);

// ---- Tier milestones ----
// Tiers 3-7 each have one; tier 8 (Luna, Plan 13 / #1276) may have one too (optional: a tiers.txt without it stays valid, and
// a tier without a milestone never gates). Tiers 0-2 end on tasks.
constexpr int kFirstMilestoneTier = 3, kLastMilestoneTier = 8, kRequiredMilestoneTier = 7;
struct MilestoneOption {
    std::string kind;          // deliver, build, find, core (#3770: the tier's core research done; no argument)
    std::string what;          // deliver: the item; build: lab_node | throughput | rocket_on_pad; find: the find id
    std::string item;          // build throughput: the item made
    int count = 0;             // deliver: how many; build throughput: per minute
    int minutes = 0;           // build throughput: the window
};
struct MilestoneLine { std::vector<MilestoneOption> options; std::string text; std::string track = "TEC"; bool persistent = false; }; // any one option meets the line; (#3770) track: TEC, MAG, EXP or CIV -- no column: TEC; persistent: the reserved latch flag -- parsed, never read in step 1
struct TierMilestone { int tier = 0; std::vector<MilestoneLine> lines; };

bool ResearchGate_LoadMilestonesText(const std::string& text, std::string& error);
bool ResearchGate_LoadMilestones(const char* path = "resources/data/tiers.txt");
void ResearchGate_InstallTierGate(); // (#1271 L6b-2) the game: tiers 3-7 close on their milestone too (gQuestTierGate)
void ResearchGate_InstallDisassembly(); // (#1427 L7c) the game: items' ladder tiers and food excluded, for the disassembly index (before the factory loads)
const TierMilestone* ResearchGate_Milestone(int tier); // nullptr: none (tiers 0-2 end on tasks; 1-2 may hold CIV lines)
// (#3770) The tier's switch, from tiers.txt: a "gate | milestones" line indented under the tier (default "gate | tasks").
bool ResearchGate_TierGatesOnMilestones(int tier);
int ResearchGate_MilestoneNeed(int tier);
// Checks: tiers 3-7 each have a milestone with at least one delivery, one build and one find; known build kinds and find
// ids; counts, rates and windows over zero; no milestone outside tiers 3-8,
// except switched tiers and all-CIV tiers below 3. The problems, one a line ("" none).
std::string ResearchGate_ValidateMilestones();
std::string ResearchGate_LineLabel(const MilestoneLine& l);   // (#1271 L6b-2) "deliver 50 steel_plate" when a line has no text
// (#1271 L6b-2) At a lab: hand in what the team's current milestone (its tier, 3-7) still wants and the inventory holds -
// every delivery in full, and a find (its sample, or a ruin's schematic standing in) - consumed. How many lines it completed.
int ResearchGate_HandIn();
// (#3770/#3907) The same hand-in on a given inventory (the host: a joined player's, with that team selected by
// ResearchGate_SelectTeam); a non-null doneLines receives each completed line's text instead of a toast.
int ResearchGate_HandIn(Inventory& inv, std::vector<std::string>* doneLines = nullptr);
// (#1271 L6b-2) A working build happened (lab_node: a lab on a steam engine's shaft completed a node; rocket_on_pad): every
// milestone line of tiers 3-7 with that build is marked done.
void ResearchGate_MarkBuild(const std::string& what);
// (#3782) A civ milestone happened: every line of tiers 1-8 whose option matches the kind, its what, a count at least
// count and a window at least days is marked done (the settled defaults: no what, no counts).
void ResearchGate_MarkCiv(const std::string& kind, const std::string& what = "", int count = 0, int days = 0, bool silent = false);
// (#4312) A find happened outside a lab hand-in (the rocket flight reached its altitude): every milestone line of
// tiers 3-7 with that find id is marked done, like ResearchGate_MarkBuild.
void ResearchGate_MarkFind(const std::string& what);
void ResearchGate_MarkRite(const std::string& id);
void ResearchGate_MarkSiteEnter(const std::string& kind);
void ResearchGate_MarkKill(const std::string& species, bool hostile, std::vector<std::string>* doneLines = nullptr);
bool ResearchGate_HasKillLine(); // any loaded milestone option has kind == "kill"
std::string ResearchGate_KillProgress(const MilestoneLine& l, const ResearchState& s);
constexpr float kDepthSurfaceM = 5.0f; // "back at the surface" = depth under this (m)
void ResearchGate_MarkDepth(int metres); // (dormant) go that deep and return: every depth line with count <= metres is marked done
bool ResearchGate_HasDepthLine(); // any loaded milestone option has kind == "depth"
bool ResearchGate_HasSiteLine(); // any loaded milestone option has kind == "site"
std::vector<int> ResearchGate_DepthTargets(); // the distinct depth counts of all loaded depth options, sorted ascending
bool ResearchGate_DepthReturn(bool& wasDeep, float depth, float target); // pure tracker: reached target, then back under kDepthSurfaceM
// (#3770) One player's depth milestone, in memory only. Step(dead, flying, key, hasDepth, depth, target) clears on
// death, flight, or a key change (player.spawns: respawn, teleport, placeAt), then tracks depth >= target; returns
// the peak (floor m) when back under kDepthSurfaceM, else -1. A load that sets position directly is reset by the caller.
struct DepthTracker {
    void Reset() { deep = false; peak = 0; } // keeps the key: a death or flight in the same life
    int Step(bool dead, bool flying, int key, bool hasDepth, float depth, float target);
private:
    bool deep = false; int peak = 0; int key = -1;
};
// (#1271 L6b-2) A throughput target: over the last `minutes` per-minute buckets of what machines made, the mean at least
// perMinute and no minute under 80% of it (decided).
bool ResearchGate_ThroughputMet(const std::vector<float>& perMinuteOldestFirst, int perMinute, int minutes);
bool ResearchGate_CoreDone(const ResearchState& s, int tier);     // every core node of the tier done
bool ResearchGate_MilestoneMet(const ResearchState& s, int tier); // (#3770) tasks tier: core done and every non-CIV line done; a milestones-switched tier: N of its lines (ResearchGate_MilestoneNeed)
