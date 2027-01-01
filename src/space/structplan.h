#pragma once
// Structure plans (#3159 phase A): a .sp plan text -> StructPlan; checks in structplan_check.cpp,
// layout/build in structplan_layout.cpp / structplan_build.cpp, validators in structplan_validate.cpp.
// Sizes in cells (kCellSize 0.5 m); room sizes are outer (include walls).
#include <array>
#include <cstdint>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include "plots.h" // Part, Int3, BuildMaterialCount, GetBuildMaterial

enum class SpLinkType : uint8_t { Door, Open, Gate, Ladder };
enum class SpRole : uint8_t { Wall, Plinth, Trim, Window, Door, Floor, Roof, Column, Prop, Rubble };

struct SpRoom { std::string id; int floor = 0; int w = 0, h = 0; std::string tag; char sizeClass = 0; }; // 0 = a v1 room, 'S' 'M' 'L' = a v2 room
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
    std::string building, culture, size, form, roofV2;  // v2 only; roofV2 holds the style's roof name
    int storeys = 1;                                   // v2 storey count (v1 uses floors)
    std::vector<std::string> features;                 // v2, 0..4 names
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
struct SpMass { std::vector<SpRect> volumes; int w = 0, h = 0; std::string form; std::vector<std::string> kinds; std::vector<int> storeys; }; // bu; volumes cover the footprint, no overlap; w,h = bounding box; kinds/storeys parallel to volumes: "main" vol 0, "wing" others, storeys per volume

struct SpBuilt {
    std::vector<Part> parts;                         // built parts (material = BuildMaterial index)
    std::vector<SpRole> roles; // parallel to parts, filled by the v2 shell only
    std::vector<std::pair<std::string, Int3>> loots; // (table, cell) per chest/cache
    Int3 size = { 0, 0, 0 };                         // footprint (x, y, z), cells
    float bury = 0.f;
    std::vector<std::pair<std::string, int>> guards; // (species, count)
    std::string story;                               // slots resolved
    int floorMat = -1;                               // (#3979) ground-floor BuildMaterial, set by the shells; -1: none
    std::string culture, sizeClass;                  // (#3979) set by StructPlan_BuildV2: picks the foundation rule
    int repaired = 0;                                // parts removed by support repair (V3)
    std::vector<SpDoor> doors;     // shell: door/gate gaps (room index, bu coords)
    std::vector<SpLadder> ladders; // shell: ladder columns (cells)
    std::vector<std::pair<Int3, float>> mounds; // terrain fills: (cell, radius in metres), cell like parts' origins
};

struct SiteBrief {
    std::string kind, culture, era, purpose, builder, age, biome, building, size;
    std::string roof, windows, decor;
    int partBudget = 0;
    int storeys = 1;
    float wear = 0.f;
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
void StructPlan_PropsV2(const StructPlan& p, const SpLayout& L, unsigned seed, const SiteBrief& brief, SpBuilt& out);
bool StructPlan_Build(const std::string& text, const SiteBrief& brief, unsigned seed, SpBuilt& out, std::vector<SpIssue>& issues);
bool StructPlan_Validate(const SpBuilt& b, const SiteBrief& brief, const std::string& kind, std::vector<SpIssue>& out);
bool StructPlan_ValidateSeeds(const std::string& text, std::vector<SpIssue>& out);
bool StructPlan_ValidateParts(const std::vector<Part>& parts, const std::vector<std::pair<std::string, Int3>>& loots, const std::string& kind, std::vector<SpIssue>& out,
                              const std::string& sizeClass = ""); // a v2 size class for the V5 budget, "" for v1
SiteBrief StructPlan_PlaceholderBrief(const std::string& kind, const std::string& biome, unsigned seed);
std::string StructPlan_RuleWrite(const SiteBrief& brief, unsigned seed);
std::string StructPlan_RuleWriteV2(const SiteBrief& brief, unsigned seed);
std::string StructPlan_Grammar(const std::string& kind);
// C15-C17 structplan_mass.cpp (#3244 E6): plan v2 massing, BSP room layout, doors.
SpMass StructPlan_Mass(const StructPlan& p, unsigned seed);
SpLayout StructPlan_LayoutV2(const StructPlan& p, const SpMass& m, unsigned seed);
int StructPlan_DoorsV2(const StructPlan& p, const SpMass& m, const SpLayout& L, std::vector<SpDoor>& doors, std::vector<SpIssue>& issues); // returns repairs made
// C18-C20 structplan_shell.cpp (#3244 E7): the v2 shell builder.
bool StructPlan_BuildShellV2(const StructPlan& p, const SpMass& m, const SpLayout& L, const std::vector<SpDoor>& doors, SpBuilt& out, const SiteBrief* brief = nullptr);
// (#3244 E15) The whole v2 chain from a brief: rule text -> parse -> massing -> layout -> doors -> shell with roofs.
bool StructPlan_BuildV2(const SiteBrief& brief, unsigned seed, SpBuilt& out, std::vector<SpIssue>& issues);
// (#3728) Diagnostic only: indices into built.parts with no support, per resources/data/support.txt
// (load it first with Support_LoadTable). Ground is the lowest footprint cell of the building.
std::vector<int> StructPlan_UnsupportedParts(const SpBuilt& built);

// Building generator styles (#3244 E2 C4-C6); loaded by structstyle.cpp.
struct SpPalette { std::string plinth, wall, trim, floor, roof, glass, accent; }; // build-material item names
struct BuildingStyle {
    std::string culture, era, ancestry, construction; // era A|B|C; ancestry native|colony|mixed; construction mass|timber_frame|prefab|log|palisade|tent
    SpPalette palette;
    bool localStone = false;
    int storeyCells = 6;   // cells per storey (1 cell = 0.5 m)
    int grid = 2; // (#3563) cells per building unit bu: 1 = 0.5 m cell, 2 = 1 m (default)
    int plinthCourses = 1;
    std::vector<std::pair<std::string, float>> roofs; // name, weight; weights sum to 1
    float pitch = 0.6f;    // rise per run
    float overhang = 1.f;  // cells
    std::string band = "none", corner = "none", winTrim = "none"; int framePosts = 0; // (#3244 D2) facade swaps: band/corner/win_trim = trim|plinth|none (corner also column); frame_posts = a post every N bu (0 = none)
    std::vector<std::pair<std::string, float>> roofSpan; // roof kind -> widest span in bu (m) one roof of that kind covers
    int roofRidges = 1;                 // at most this many parallel pieces when a gable or hip is split
    std::string roofWide = "flat";      // what a volume wider than the caps gets: flat | sawtooth | dome_on_flat
    int roofLow = 0;  // (#3244 R4) gables on a span of at least this many bu (a multiple of 4) use the low pitch; 0 = never (GUESS values)
    std::string windowFrame;
    int windowW = 2, windowH = 2, windowSill = 1, windowSpacing = 3;
    bool windowShutters = false;
    bool windowSillOut = false; // (#3244 D3) a projecting Slab sill outside under each window
    bool windowRecess = false; // (#3244 P1) glass is a Pane2 set into the wall (the outer cell layer is a reveal), not a solid WindowFrame cube
    std::vector<std::pair<std::string, int>> relief; // (#3244 P0) relief steps: name:param, e.g. plinth:1,posts:3
    int Relief(const char* name) const { for (const auto& r : relief) if (r.first == name) return r.second; return -1; } // -1: absent
    int doorW = 2, doorH = 3;
    std::string doorTop = "flat", doorTrim; // doorTop flat|arched|round
    int columns = 0;
    bool stairs = false; // v2 shell: emit a Stair flight up to the stairwell hole; false = ladder instead
    std::vector<std::pair<std::string, float>> features, forms; // name, weight
    std::vector<std::pair<std::string, float>> extras; // module name, chance per building
    std::vector<std::string> kinds, decor;
    float durabilityBias = 0.f;
    float clearAbove = -1.f; // (#3980) clear_above: m cleared above a surface roof; 0 off, -1 the roof type's default (structsite.h)
};
const BuildingStyle* StructStyle_Get(const std::string& culture); // nullptr if unknown
int StructStyle_ParseGrid(const char* culture, const std::string& val); // "1" -> 1, "2" -> 2, else warn, 2
#ifdef RAYLIBGAME_UNIT_TESTS
// (#3563 R3) Test-only: set a culture's style grid for the scope, restore the old value on destruction.
// Defined in structstyle.cpp (the registry is a const map there; the override const_casts it).
struct StructStyleGridOverride {
    StructStyleGridOverride(const std::string& culture, int grid);
    ~StructStyleGridOverride();
    BuildingStyle* style = nullptr; // null when the culture is unknown: nothing to restore
    int oldGrid = 2;
};
#endif
int SpUnit(const StructPlan& p); // cells per bu of p's culture's style; 2 if none
PartType SpUnitPart(int u);      // u == 1 -> PartType::Cube, else PartType::Block
void StructPlan_BuildRoofV2(const StructPlan& p, const SpMass& m, const BuildingStyle& st, unsigned seed, SpBuilt& out); // (#3244 E9) appends roof parts (role Roof) on each volume
void StructPlan_EavesV2(const StructPlan& p, const SpMass& m, const BuildingStyle& st, SpBuilt& out); // (#3244 D1) eaves (role Roof), overhang cells deep, outside the pitched roofs
void StructPlan_VergesV2(const StructPlan& p, const SpMass& m, const BuildingStyle& st, SpBuilt& out); // (#3244 P6) slope rows carried one cell past the gable ends
void StructPlan_FeaturesV2(const StructPlan& p, const SpMass& m, const BuildingStyle& st, SpBuilt& out); // (#3244 D4) chimney / smokestack from p.features (role Column)
// (#3244 P0) Relief infrastructure: the steps, plinths and posts around a building, run between props and wear.
uint8_t SpOrientXY(Int3 lx, Int3 ly); // first o in 0..23 whose Orientation(o) column 0 equals lx and column 1 equals ly (column k = {m[k], m[3+k], m[6+k]}, as SlopeOrientFacing reads columns 1 and 2); 255 if none
struct SpOcc { std::set<std::array<int, 3>> cells; };
bool SpTryAdd(SpBuilt& out, SpOcc& occ, const SpMass& m, Part part, SpRole role, bool outside, int u); // false and nothing added if any Plot::Footprint cell of part is in occ, or (outside true) any cell's bu (floor(x/u), floor(z/u)) is inside a volume rect of m; else push_back part and role and insert its cells
void StructPlan_ReliefV2(const StructPlan& p, const SpMass& m, const BuildingStyle& st, const SiteBrief& brief, SpBuilt& out); // relief steps, run between props and wear
void StructPlan_LogTrimToPlanks(SpBuilt& out); // (#3244 part 11) small trim shapes of oak_log become oak_planks (no end grain)

// Building kinds (#3244 E2 C5); loaded by structstyle.cpp.
struct SpSizeClass { std::string name; float minSide = 0.f, maxSide = 0.f; }; // footprint side length in metres (longer side)
struct StructKind {
    std::string name;
    std::vector<std::string> cultures;
    std::vector<SpSizeClass> sizes; // file order
    int storeysMin = 1, storeysMax = 1;
    std::vector<std::string> forms;
};
const StructKind* StructKind_Get(const std::string& kind); // nullptr if unknown
bool StructKind_SizeEnabled(const std::string& sizeClass);  // from the enabled_sizes line

// Building wear (#3244 E2 C6); loaded by structstyle.cpp.
float StructWear_Durability(const std::string& material, const std::string& culture);
void StructPlan_Wear(SpBuilt& out, const SiteBrief& brief, unsigned seed);

// Shade variants (#3726, structplan_shade.cpp): the tint of a part by role, and the pass that sets it on a built shell.
uint8_t StructShade_Tint(SpRole role, bool shaded, bool midCluster); // shaded: base, corner, opening, eaves or roof edge
void StructPlan_Shade(SpBuilt& out, unsigned seed);
