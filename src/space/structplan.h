#pragma once
// Structure plans (#3159 phase A): a .sp plan text -> StructPlan; checks in structplan_check.cpp,
// layout/build in structplan_layout.cpp / structplan_build.cpp, validators in structplan_validate.cpp.
// Sizes in cells (kCellSize 0.5 m); room sizes are outer (include walls).
#include <cstdint>
#include <string>
#include <utility>
#include <vector>
#include "plots.h" // Part, Int3, BuildMaterialCount, GetBuildMaterial

enum class SpLinkType : uint8_t { Door, Open, Gate, Ladder };

struct SpRoom { std::string id; int floor = 0; int w = 0, h = 0; std::string tag; };
struct SpLink { std::string a, b; SpLinkType type = SpLinkType::Door; }; // a or b may be "outside"
struct SpDamage { std::string room, kind, fact; float f = 0.f; }; // kind collapsed|burnt|looted; fact "@slot" or ""
struct SpLoot { std::string room, table; }; // table = a name from resources/data/loot.txt
struct SpGuard { std::string species; int count = 1; }; // species from resources/data/animals.txt
struct SpHook { std::string room, journal, slot; };
struct SpIssue { std::string validator, message; }; // validator "V0" "V1" "V1b" ...

struct StructPlan {
    int version = 1;
    std::string name, kind;            // kind "ruin" | "camp"
    std::vector<std::string> biomes;
    std::string wallMat, floorMat;     // the style line
    int footW = 0, footH = 0, floors = 1;
    std::string roof, purpose, story;  // roof "none" | "flat"; story text without its quotes
    float decay = 0.f, bury = 0.f;
    std::vector<SpRoom> rooms;
    std::vector<SpLink> links;
    std::vector<SpDamage> damages;
    std::vector<SpLoot> loots;
    std::string cacheRoom, cacheKind;  // "" = no cache; cacheKind "small" | "vault"
    std::vector<SpGuard> guards;
    std::vector<SpHook> hooks;
};
bool operator==(const StructPlan& a, const StructPlan& b); // defined in structplan.cpp (C2)

struct SpLimits {
    int maxRooms = 12, maxLinks = 20, maxDamage = 4, maxLoot = 3;
    int maxCache = 1, maxGuard = 2, maxHooks = 2;
    int minFloors = 1, maxFloors = 3, minRoom = 8, maxRoom = 24; // room outer, cells
    int maxName = 60, minStory = 10, maxStory = 160;
};

struct SpRect { int x = 0, y = 0, w = 0, h = 0; };                   // layout rect, block units (bu = 2 cells)
struct SpDoor { int room = 0; int x = 0, y = 0; };                   // shell: gap cell on a shared wall
struct SpLadder { int room = 0; int x = 0, y = 0, z = 0; int y0 = 0, y1 = 0; }; // column y0..y1 (cells)
struct SpLayout { std::vector<SpRect> rooms; };                      // same order as StructPlan::rooms

struct SpBuilt {
    std::vector<Part> parts;                         // built parts (material = BuildMaterial index)
    std::vector<std::pair<std::string, Int3>> loots; // (table, cell) per chest/cache
    Int3 size = { 0, 0, 0 };                         // footprint (x, y, z), cells
    float bury = 0.f;
    std::vector<std::pair<std::string, int>> guards; // (species, count)
    std::string story;                               // slots resolved
    int repaired = 0;                                // parts removed by support repair (V3)
    std::vector<SpDoor> doors;     // shell: door/gate gaps (room index, bu coords)
    std::vector<SpLadder> ladders; // shell: ladder columns (cells)
};

struct SiteBrief {
    std::string kind, culture, era, purpose, builder, age, biome;
    int partBudget = 0;
    std::vector<std::pair<std::string, std::string>> facts; // (@slot, text)
};

struct SpVocab { // structplan_check.cpp, built lazily once
    std::vector<std::string> materials, lootTables, species;
};

// C2 structplan.cpp
bool StructPlan_Parse(const std::string& text, StructPlan& out, std::string& err);
std::string StructPlan_Write(const StructPlan& p);
SpLimits StructPlan_Limits(const std::string& kind);
// C3 structplan_check.cpp
const SpVocab& StructPlan_Vocab();
void StructPlan_CheckPlan(const StructPlan& p, std::vector<SpIssue>& out);
// C4-C9: later chunks; declared here only.
SpLayout StructPlan_Layout(const StructPlan& p, unsigned seed, const SpLimits& L, std::vector<SpIssue>& issues);
std::string StructPlan_Ascii(const StructPlan& p, const SpLayout& L, int floor);
bool StructPlan_BuildShell(const StructPlan& p, const SpLayout& L, SpBuilt& out);
bool StructPlan_BuildDetail(const StructPlan& p, const SpLayout& L, unsigned seed, const SiteBrief& brief, SpBuilt& out);
bool StructPlan_Build(const std::string& text, const SiteBrief& brief, unsigned seed, SpBuilt& out, std::vector<SpIssue>& issues);
bool StructPlan_Validate(const SpBuilt& b, const SiteBrief& brief, const std::string& kind, std::vector<SpIssue>& out);
bool StructPlan_ValidateSeeds(const std::string& text, std::vector<SpIssue>& out);
bool StructPlan_ValidateParts(const std::vector<Part>& parts, const std::vector<std::pair<std::string, Int3>>& loots, const std::string& kind, std::vector<SpIssue>& out);
SiteBrief StructPlan_PlaceholderBrief(const std::string& kind, const std::string& biome, unsigned seed);
std::string StructPlan_RuleWrite(const SiteBrief& brief, unsigned seed);
std::string StructPlan_Grammar(const std::string& kind);
