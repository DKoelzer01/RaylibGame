#include "profiler.h"
#include "structures.h"
#include "town.h"
#include "researchgate.h"
#include "yards.h"
#include "arcangle.h"
#include "structplan.h" // (#3159) plan pools
#include "ruincache.h" // (#2072) cache lines
#include "cacheopeners.h"
#include "magicdiscovery.h" // (#1250) First Sight pages only in chests near a ley line
#include "buildtool.h"
#include "contraption.h" // (#3859 tests) a drive beside a stump
#include "claims.h" // (#3861) the gate keeps out of claims
#ifdef RAYLIBGAME_UNIT_TESTS
#include "explosives.h"
#endif
#include "hostserver.h" // (#5621) a hosted world's structures reach its clients
#include "factory.h"
#include "inventory.h"
#include "player.h"
#include "plots.h"
#include "decor.h" // (#3244 E11 C31) the decor catalog a placed wreck or crate breaks open into
#include "scene.h"
#include "trees.h"
#include "undergroundsites.h"
#include "animals.h"
#include "navigation.h"
#include "net.h"
#include "gameui.h"
#include "telescope.h"
#include "voxel.h"
#include "envflag.h" // (#3159) RAYLIBGAME_STRUCTURE_PLANS
#include "world.h"
#include "worldtypes.h"

#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio> // (#3563) snprintf sizes the gallery's save-bytes count
#include <cstring>
#include <filesystem>
#include <functional>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <thread>
#include <tuple>
#include <utility>
#include <unordered_map>
#include <unordered_set>

namespace fs = std::filesystem;

namespace {

struct LootEntry { std::string item; int lo = 1, hi = 1; float chance = 1.0f; };
std::map<std::string, std::vector<LootEntry>> lootTables;

struct Loot { Int3 cell; std::string table; };
struct Set {
    std::string name, kind;
    std::vector<int> biomes;       // empty: any
    float weight = 1.0f, bury = 0.0f, decay = 0.0f;
    std::vector<Part> parts;       // structure cells (x east, y up, z north before turning), lowest corner 0
    std::vector<Loot> loots;       // chests (also in parts)
    Int3 size{ 1, 1, 1 };          // cells
    std::vector<std::pair<Vector3, float>> carves; // wonders: spheres cut from the ground (metres from the site centre at ground level; radius)
    int yOffset = 0;               // the lowest part cell before normalising (parts may sit underground: wonders)
    struct Guard { std::string species; int count = 1; float radius = 6.0f; };
    std::vector<Guard> guards;     // animals set down round the site when it is built ("guard <species> <n> [radius m]")
    Int3 keystone{ -1, -1, -1 };   // (#3859) rift sets: the cell filled last ("keystone x y z"); none: -1
    int plant = -1;                // (#164) a giant tree at the site centre ("plant <species>": WoodSpecies); the ground stays unshaped
    float dungeon = 0.0f;          // the odds of a dungeon under it (#719: "dungeon <chance>"; RAYLIBGAME_DUNGEONS=0 off)
    // (#1641) Dungeon room templates (resources/structures/dungeon/*.st, "kind room"): the theme it belongs to ("theme crypt",
    // "bunker" or "any") and the room's floor in cells ("room <x> <z>"); its parts are props in room cells from the floor's
    // low corner (y 0: the floor), kept where written (not moved to a 0 corner).
    std::string theme;
    Int3 room{ 0, 0, 0 };
    std::vector<std::pair<Int3, std::string>> breakLoot; // (#1641 slice 2c) props that break open for a loot table ("part ... <material> loot <table>"): by the part's origin
    std::vector<std::pair<Int3, float>> mounds; // (#3244 E13 C36b) terrain fills from a worn v2 build: (cell before turning, radius m)
    std::string pool;            // (#3159) plan pool kind: "ruin" | "camp" (plans <kind>); empty = a literal set
    int floorMat = -1;           // (#3979) a built plan's ground-floor material
    std::string culture, sizeClass; // (#3979) a v2 plan's, for its foundation rule; empty: the set's kind
    int plan = -1;               // (#3159) plan this set's site builds (-2: none, RuleWrite); unused for literal sets
    bool precursor = false;      // (#3822) from resources/structures/precursor/: only precursor ruin sites pick it
};
std::vector<Set> sets;
std::vector<Set> roomSets; // (#1641) dungeon room templates
std::once_flag loadOnce; // (#5829) Ensure is asked by every footprint query: once loaded it takes no lock
std::vector<std::string> planTexts[2]; // (#3159) .sp plan texts by kind: 0 ruin, 1 camp, sorted by file name

// Sites: one per 512 m tile at most (#164). Near the start (design 2026-11-17): none within kSpawnKeepOut, and two
// guaranteed sites - a camp and a ruin - between kRingNear and kRingFar (the "ring" sites, tiles kRingTile + 0/1).
constexpr float kTile = 512.0f, kBuildRange = 250.0f, kLootRange = 60.0f, kSiteOdds = 0.35f;
constexpr float kFragmentUnderRange = 1000.0f; // m: the underground scan of a fragment read stops here (about 8^3 cells of 256 m; a wider one hitched the main thread)
constexpr float kSpawnKeepOut = 150.0f, kRingNear = 300.0f, kRingFar = 800.0f, kFoundRange = 60.0f;
constexpr float kWaterMargin = 8.0f, kMaxRise = 2.5f; // m: clear of water this far round the footprint; rise over it
constexpr uint64_t kRingTile = 7ull << 48;             // past the six cube faces
constexpr uint64_t kRiftTile = 6ull << 48; // (#3804) rift-end tiles kRiftTile + 0/1
constexpr float kRiftApart = 6000.0f; // m: min distance between ends
constexpr int kRiftTries = 96; // draws per end before giving up
constexpr int kSpotTries = 4;                          // spots tried in a tile before it is left empty
// (#3861) The ancient ruin gate: one per Terra, from the seed. All four numbers are GUESSES.
constexpr uint64_t kGateTile = 9ull << 48;             // its tile id: past the precursor tiles (checked first in SiteOf)
constexpr float kGateNear = 5000.0f, kGateFar = 20000.0f; // m of ground from the start (farther only if no spot fits)
constexpr float kGateClear = 300.0f;                   // m: no other surface site this close to it
constexpr int kGateTries = 1500;                       // draws per pass
constexpr float kPrecursorApart = 4000.0f; // m: min ground distance between two precursor ruin sites (#3822)
constexpr int kPrecursorTries = 96;        // draws per site before it is left out (#3822)
constexpr uint64_t kPrecursorTile = 8ull << 48; // (#3822) precursor tiles kPrecursorTile + k; past rift (6<<48) and ring (7<<48)
constexpr uint64_t kTownTile = 10ull << 48; // town tiles kTownTile + biome (0..11); past gate (9<<48)
std::unordered_map<std::string, int> precursorCounts; // (#3822) body -> precursor sites; absent or 0 = off
int PrecursorCount(const std::string& body) { auto it = precursorCounts.find(body); return it == precursorCounts.end() ? 0 : it->second; }
// (#3822) The tiles TileOf never returns (ring, rift ends, the body's precursor sites, the gate): a scan adds them itself.
std::vector<uint64_t> ReservedTiles(const std::string& body) {
    std::vector<uint64_t> tiles = { kRingTile, kRingTile + 1, kRiftTile, kRiftTile + 1 };
    for (int k = 0, n = PrecursorCount(body); k < n; ++k) tiles.push_back(kPrecursorTile + (uint64_t)k);
    for (int k = 0; k < 12; ++k) tiles.push_back(kTownTile + (uint64_t)k); // one per biome
    if (body == "terra") tiles.push_back(kGateTile); // (#3861)
    return tiles;
}
std::unordered_map<std::string, std::unordered_set<uint64_t>> builtTiles;   // body name -> tiles decided (built or skipped)
// (#1468) The underground sites of the cells looked at this session, by body (a cell's site is a pure function of the
// seed; finding it reads the cave graph, and a cell whose site is out of range or native is looked at again every second).
std::unordered_map<std::string, std::unordered_map<uint64_t, UndergroundSite>> underSites;
// Built sites (#164 discovery): where they are and whether the player has found them (a waypoint then).
struct BuiltSite { std::string body; uint64_t tile = 0; Vector3 dir{}; std::string name, kind; bool found = false; };
std::vector<BuiltSite> builtSites;
std::unordered_set<std::string> blockedMarks; // (#3861) body + marker name: placed this run
std::unordered_map<std::string, std::unordered_set<uint64_t>> foundTiles; // body name -> tiles whose site was found (saved)
std::unordered_map<std::string, std::unordered_set<uint64_t>> underFound; // (#1692) body name -> UnderKey cells whose underground site a fragment revealed (saved: under_found)
std::set<std::string> foundKinds; // kinds of site found (saved): the Help tab lists only these with "Discovered only"
struct PendingLoot { std::string body; uint32_t plot; int part; std::string table; uint32_t seed; };
std::vector<PendingLoot> pending;
// (#1641 slice 2c) Breakable props (urns, crates): a part of a dungeon room that drops a loot table when it is broken. Keyed by the
// part's slot (parts are never reused: a removed slot stays), with its origin and type to tell it from another part there.
struct Breakable { std::string body; uint32_t plot; int part; Int3 origin; PartType type; std::string table; uint32_t seed; };
std::vector<Breakable> breakables;
std::vector<std::pair<std::string, int>> relicPieces; // (#3859) relic pieces that repair each rift end: gate_relics.txt, "piece <item> <count>"
std::vector<std::pair<std::string, int>> firstPieces; // (#3859) more for the end repaired first: "first <item> <count>"
std::vector<std::string> chargeItems; // (#3860) items that power one gate jump: gate_relics.txt, "charge <item>"
std::unordered_map<std::string, std::unordered_set<int>> repairedEnds; // (#3859) body name -> which ends (0/1) of that body's rift pair are repaired: the saved truth; RiftPair.repaired derives from it
std::vector<std::pair<uint32_t, int>> testFilled; // tests: the chests Structures_Test built (plot, part)
double lastCheck = -10.0;
const char* lastSkip = "";  // why the last site was not built (tests)
int sitesBuilt = 0;
const SpBuilt* forcedBuilt = nullptr; // (#3244 E15) a prebuilt v2 building the pool branch uses instead of StructPlan_Build; null everywhere else (the gallery only)


uint32_t Hash(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdull; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ull; x ^= x >> 33;
    return (uint32_t)x;
}
float Unit(uint32_t& s) { s = Hash(s + 0x9e3779b97f4a7c15ull); return (s >> 8) * (1.0f / 16777216.0f); }
// (#5681) One entry's draws: chance first, then count only if it passes. Callers draw for every entry and skip
// unknown items afterwards, so an unknown (magic-off) entry still consumes its draws and later entries roll as with magic on.
bool LootRoll(uint32_t& h, const LootEntry& e, int& n) {
    if (Unit(h) > e.chance) return false;
    n = e.lo + (int)(Unit(h) * (e.hi - e.lo + 1));
    return true;
}

PartType TypeNamed(const std::string& n) {
    static const std::pair<const char*, PartType> kNames[] = {
        { "cube", PartType::Cube }, { "block", PartType::Block }, { "slope", PartType::Slope }, { "corner", PartType::Corner },
        { "slab", PartType::Slab }, { "panel", PartType::Panel }, { "pane", PartType::Pane }, { "post", PartType::Post },
        { "chest", PartType::Chest }, { "fence", PartType::Fence }, { "gate", PartType::Gate }, { "campfire", PartType::Campfire },
        { "fuel_tank", PartType::FuelTank }, { "rocket_engine", PartType::RocketEngine }, { "cabin", PartType::Cabin },
        { "landing_leg", PartType::LandingLeg }, { "torch", PartType::Torch },
        { "farmland", PartType::Farmland }, { "generator", PartType::Generator }, { "battery", PartType::Battery }, // (#720: salvage)
        { "meteorite", PartType::Meteorite }, // (#164) appended: the sites' .st names it; the order is the save's
    };
    for (auto& k : kNames) if (n == k.first) return k.second;
    return PartType::Count;
}
int CellsOf(PartType t) { return t == PartType::Block ? 2 : 1; } // the step for fill/walls

void Footprint(const Part& p, std::vector<std::pair<Int3, CellShape>>& fp) { Plot::Footprint(p, fp); }

void LoadLoot() {
    FILE* f = fopen("resources/data/loot.txt", "r");
    if (!f) return;
    char line[1024];
    while (fgets(line, sizeof line, f)) {
        line[strcspn(line, "\r\n")] = 0; // CRLF checkouts: a trailing CR would spoil the last word
        if (line[0] == '#' || line[0] == 0) continue;
        std::stringstream ss(line);
        std::string cell, table;
        bool first = true;
        while (std::getline(ss, cell, '|')) {
            std::stringstream cs(cell);
            if (first) { cs >> table; first = false; continue; }
            LootEntry e;
            std::string range;
            if (!(cs >> e.item >> range)) continue;
            if (sscanf(range.c_str(), "%d-%d", &e.lo, &e.hi) < 1) continue;
            e.hi = std::max(e.hi, e.lo);
            cs >> e.chance;
            lootTables[table].push_back(e); // (#5681) keep unknown items too: the roll sites draw for them and skip the insert, so later entries keep their draws
        }
    }
    fclose(f);
}

void LoadRelics() {
    FILE* f = fopen("resources/data/gate_relics.txt", "r");
    if (!f) return;
    char line[512];
    while (fgets(line, sizeof line, f)) {
        line[strcspn(line, "\r\n")] = 0;
        if (line[0] == '#' || line[0] == 0) continue;
        std::stringstream ss(line);
        std::string cmd, item;
        int n = 0;
        if ((ss >> cmd)) {
            if (cmd == "piece" && (ss >> item) && (ss >> n) && n > 0) relicPieces.push_back({ item, n });
            else if (cmd == "first" && (ss >> item) && (ss >> n) && n > 0) firstPieces.push_back({ item, n });
            else if (cmd == "charge" && (ss >> item)) chargeItems.push_back(item);
        }
    }
    fclose(f);
}

bool LoadSet(const std::string& path, Set& s) {
    FILE* f = fopen(path.c_str(), "r");
    if (!f) return false;
    s.name = fs::path(path).stem().string();
    char line[512];
    auto add = [&](PartType t, Int3 o, int orient, int mat) { s.parts.push_back({ t, o, (uint8_t)orient, (uint8_t)std::max(0, mat) }); };
    auto matOf = [](const std::string& m) { return IsShape(PartType::Cube) ? BuildMaterialForItem(m.c_str()) : 0; };
    while (fgets(line, sizeof line, f)) {
        line[strcspn(line, "\r\n")] = 0; // CRLF checkouts: a trailing CR would spoil the last word ("stone\r" is no material)
        if (line[0] == '#') continue;
        std::stringstream ss(line);
        std::string cmd;
        if (!(ss >> cmd)) continue;
        if (cmd == "name") { std::getline(ss >> std::ws, s.name); while (!s.name.empty() && (s.name.back() == '\r' || s.name.back() == '\n')) s.name.pop_back(); }
        else if (cmd == "kind") ss >> s.kind;
        else if (cmd == "weight") ss >> s.weight;
        else if (cmd == "keystone") ss >> s.keystone.x >> s.keystone.y >> s.keystone.z; // (#3859)
        else if (cmd == "bury") ss >> s.bury;
        else if (cmd == "decay") ss >> s.decay;
        else if (cmd == "plans") { std::string k; ss >> k; if (k == "ruin" || k == "camp") s.pool = k; } // (#3159)
        else if (cmd == "biomes") {
            std::string b;
            static const char* kBiomes[] = { "Ocean", "Jungle", "Savanna", "Desert", "Badlands", "Forest", "Meadow", "Swamp", "Taiga", "Tundra", "Alpine", "Polar" };
            while (ss >> b) { if (b == "any") { s.biomes.clear(); break; } for (int i = 0; i < 12; ++i) if (b == kBiomes[i]) s.biomes.push_back(i); }
        } else if (cmd == "part") {
            std::string t, m; int x, y, z, o;
            if (ss >> t >> x >> y >> z >> o >> m && TypeNamed(t) != PartType::Count) {
                add(TypeNamed(t), { x, y, z }, o, IsShape(TypeNamed(t)) ? matOf(m) : 0);
                std::string kw, table; // an optional trailing "loot <table>": the part breaks open for it (#1641 slice 2c)
                if (ss >> kw >> table && kw == "loot") s.breakLoot.push_back({ { x, y, z }, table });
            }
        } else if (cmd == "cache") { // (#2072) "cache small|vault|deep_vault x y z [opener <id>]": a sealed ruin cache (never decayed)
            std::string k; int x, y, z;
            if (!(ss >> k >> x >> y >> z)) continue;
            const int kind = k == "vault" ? (int)CacheKind::Vault : k == "deep_vault" ? (int)CacheKind::DeepVault : (int)CacheKind::Small;
            int opener = 0; // the kind's default (cache_openers.txt)
            std::string kw, id;
            if (ss >> kw >> id && kw == "opener") {
                if (const CacheOpener* o = CacheOpener_Find(id)) opener = o->index;
                else fprintf(stderr, "structures: %s: no cache opener %s (cache_openers.txt): the kind's default\n", path.c_str(), id.c_str());
            }
            add(PartType::RuinCache, { x, y, z }, 0, kind | CacheOpenerBits(opener));
        } else if (cmd == "fill" || cmd == "walls") {
            std::string t, m; int x0, y0, z0, x1, y1, z1;
            if (!(ss >> t >> x0 >> y0 >> z0 >> x1 >> y1 >> z1 >> m) || TypeNamed(t) == PartType::Count) continue;
            const PartType pt = TypeNamed(t);
            const int st = CellsOf(pt);
            for (int y = y0; y + st - 1 <= y1; y += st)
                for (int z = z0; z + st - 1 <= z1; z += st)
                    for (int x = x0; x + st - 1 <= x1; x += st) {
                        if (cmd == "walls" && !(x == x0 || x + st - 1 == x1 || z == z0 || z + st - 1 == z1)) continue;
                        add(pt, { x, y, z }, 0, IsShape(pt) ? matOf(m) : 0);
                    }
        } else if (cmd == "clear") {
            int x0, y0, z0, x1, y1, z1;
            if (!(ss >> x0 >> y0 >> z0 >> x1 >> y1 >> z1)) continue;
            std::vector<std::pair<Int3, CellShape>> fp;
            s.parts.erase(std::remove_if(s.parts.begin(), s.parts.end(), [&](const Part& p) {
                Footprint(p, fp);
                for (auto& c : fp) if (c.first.x >= x0 && c.first.x <= x1 && c.first.y >= y0 && c.first.y <= y1 && c.first.z >= z0 && c.first.z <= z1) return true;
                return false;
            }), s.parts.end());
        } else if (cmd == "plant") {
            std::string k; ss >> k; s.plant = WoodSpeciesByName(k.c_str());
            if (s.plant < 0) fprintf(stderr, "structures: %s: no wood species %s (woodspecies.h): nothing planted\n", path.c_str(), k.c_str());
        } else if (cmd == "dungeon") {
            ss >> s.dungeon;
        } else if (cmd == "theme") { // (#1641) a dungeon room template's theme
            ss >> s.theme;
        } else if (cmd == "room") {  // (#1641) its floor, cells
            ss >> s.room.x >> s.room.z;
        } else if (cmd == "guard") {
            Set::Guard g; if (ss >> g.species >> g.count) { float r; if (ss >> r) g.radius = r; s.guards.push_back(g); }
        } else if (cmd == "carve") {
            Vector3 c; float r;
            if (ss >> c.x >> c.y >> c.z >> r) s.carves.push_back({ c, r });
        } else if (cmd == "loot") {
            Loot L; if (!(ss >> L.cell.x >> L.cell.y >> L.cell.z >> L.table)) continue;
            s.loots.push_back(L);
            add(PartType::Chest, L.cell, 0, 0);
        }
    }
    fclose(f);
    if (s.kind == "room") return s.room.x >= 4 && s.room.z >= 4; // (#1641) a room template: its props stay where written
    if (s.parts.empty()) { if (s.pool.empty()) return false; return true; } // (#3159) a pool set has no parts
    // Size and lowest corner 0 (footprints, so turned parts count).
    std::vector<std::pair<Int3, CellShape>> fp;
    Int3 lo{ 1 << 20, 1 << 20, 1 << 20 }, hi{ -(1 << 20), -(1 << 20), -(1 << 20) };
    for (const Part& p : s.parts) { Footprint(p, fp); for (auto& c : fp) { lo = { std::min(lo.x, c.first.x), std::min(lo.y, c.first.y), std::min(lo.z, c.first.z) }; hi = { std::max(hi.x, c.first.x), std::max(hi.y, c.first.y), std::max(hi.z, c.first.z) }; } }
    for (Part& p : s.parts) p.origin = { p.origin.x - lo.x, p.origin.y - lo.y, p.origin.z - lo.z };
    for (Loot& L : s.loots) L.cell = { L.cell.x - lo.x, L.cell.y - lo.y, L.cell.z - lo.z };
    if (s.keystone.y >= 0) s.keystone = { s.keystone.x - lo.x, s.keystone.y - lo.y, s.keystone.z - lo.z };
    s.size = { hi.x - lo.x + 1, hi.y - lo.y + 1, hi.z - lo.z + 1 };
    s.yOffset = lo.y;
    return true;
}

// (#3979) Foundations by building age and size: resources/data/foundations.txt, first match wins.
struct FootRule { std::string who, size, style = "extend", material = "same"; float maxRise = 0.0f; int pierEvery = 0; };
std::vector<FootRule> footRules;
int footMaxDrop = 16;    // cells: the furthest a footing runs down
bool noFootings = false; // tests: the site as built without footings
void LoadFootings() {
    FILE* f = fopen("resources/data/foundations.txt", "r");
    if (!f) return;
    char line[256];
    while (fgets(line, sizeof line, f)) {
        line[strcspn(line, "\r\n")] = 0;
        std::stringstream ss(line);
        std::string cmd;
        FootRule r;
        if (!(ss >> cmd)) continue;
        if (cmd == "max_drop") ss >> footMaxDrop;
        else if (cmd == "rule" && ss >> r.who >> r.size >> r.style >> r.material >> r.maxRise >> r.pierEvery) footRules.push_back(r);
    }
    fclose(f);
}
const FootRule& FootRuleFor(const Set& S) {
    static const FootRule plain;
    const std::string& who = S.culture.empty() ? S.kind : S.culture;
    for (const FootRule& r : footRules)
        if ((r.who == "*" || r.who == who) && (r.size == "*" || r.size == S.sizeClass)) return r;
    return plain;
}

// Which foot columns get a footing. piers: per connected run of columns, one wherever no pier of that run stands within
// `every` cells, its posts, ends and corners (neighbours on both axes) considered first; any other style: all of them.
std::set<std::pair<int, int>> FootingColumns(const std::map<std::pair<int, int>, uint8_t>& foot, int every) {
    std::set<std::pair<int, int>> out;
    if (every <= 0) { for (const auto& c : foot) out.insert(c.first); return out; }
    static const int kStep[4][2] = { { 1, 0 }, { -1, 0 }, { 0, 1 }, { 0, -1 } };
    std::set<std::pair<int, int>> seen;
    for (const auto& start : foot) {
        if (!seen.insert(start.first).second) continue;
        std::vector<std::pair<int, int>> run{ start.first };
        std::vector<std::pair<int, std::pair<int, int>>> order; // (0: post, end or corner; 1: the rest, column)
        for (size_t i = 0; i < run.size(); ++i) {
            int near = 0;
            bool onX = false, onZ = false;
            for (const auto& d : kStep) {
                const std::pair<int, int> n{ run[i].first + d[0], run[i].second + d[1] };
                if (!foot.count(n)) continue;
                ++near;
                (d[0] != 0 ? onX : onZ) = true;
                if (seen.insert(n).second) run.push_back(n);
            }
            order.push_back({ near <= 1 || (onX && onZ) ? 0 : 1, run[i] });
        }
        std::sort(order.begin(), order.end());
        std::vector<std::pair<int, int>> piers;
        for (const auto& [rank, c] : order)
            if (std::none_of(piers.begin(), piers.end(), [&](const std::pair<int, int>& q) { return std::max(abs(q.first - c.first), abs(q.second - c.second)) < every; }))
                piers.push_back(c);
        out.insert(piers.begin(), piers.end());
    }
    return out;
}

bool structuresOn = true; // tests that count every part on the planet turn world structures off (Structures_SetEnabled)
std::mutex siteMutex; // (#5829) the site caches (mesh workers ask for footprints too): held for a lookup or an insert, never while computing
// A cached value of the seed-derived sites; `make` must be pure (two threads may both run it: the first insert is kept).
template <class K, class V, class F> V SiteCached(std::map<K, V>& cache, const K& key, F make) {
    {
        const std::lock_guard<std::mutex> lock(siteMutex);
        if (const auto it = cache.find(key); it != cache.end()) return it->second;
    }
    const V v = make();
    const std::lock_guard<std::mutex> lock(siteMutex);
    return cache.emplace(key, v).first->second;
}

void LoadAll() {
    LoadLoot();
    LoadRelics();
    LoadFootings();
    std::error_code ec;
    std::vector<std::string> files;
    if (fs::exists("resources/structures", ec))
        for (const auto& e : fs::directory_iterator("resources/structures", ec))
            if (e.is_regular_file() && e.path().extension() == ".st") files.push_back(e.path().string());
    std::sort(files.begin(), files.end());
    for (const std::string& f : files) { Set s; if (LoadSet(f, s)) sets.push_back(std::move(s)); }
    // (#1641) The dungeon room templates, apart from the sites.
    files.clear();
    if (fs::exists("resources/structures/dungeon", ec))
        for (const auto& e : fs::directory_iterator("resources/structures/dungeon", ec))
            if (e.is_regular_file() && e.path().extension() == ".st") files.push_back(e.path().string());
    std::sort(files.begin(), files.end());
    for (const std::string& f : files) { Set s; if (LoadSet(f, s) && s.kind == "room") roomSets.push_back(std::move(s)); }
    // (#3822) The precursor ruin sets, after every surface set (their indices stay).
    files.clear();
    if (fs::exists("resources/structures/precursor", ec))
        for (const auto& e : fs::directory_iterator("resources/structures/precursor", ec))
            if (e.is_regular_file() && e.path().extension() == ".st") files.push_back(e.path().string());
    std::sort(files.begin(), files.end());
    for (const std::string& f : files) { Set s; if (LoadSet(f, s)) { s.precursor = true; sets.push_back(std::move(s)); } }
    // (#3159) The plan pools: each kind's .sp texts, sorted by file name.
    static const char* kPlanKinds[2] = { "ruin", "camp" };
    for (int k = 0; k < 2; ++k) {
        files.clear();
        const std::string dir = std::string("resources/structures/plans/") + kPlanKinds[k];
        if (fs::exists(dir, ec))
            for (const auto& e : fs::directory_iterator(dir, ec))
                if (e.is_regular_file() && e.path().extension() == ".sp") files.push_back(e.path().string());
        std::sort(files.begin(), files.end());
        for (const std::string& f : files) {
            FILE* fp = fopen(f.c_str(), "rb");
            if (!fp) continue;
            std::string text; char buf[4096]; size_t n;
            while ((n = fread(buf, 1, sizeof buf, fp)) > 0) text.append(buf, n);
            fclose(fp);
            planTexts[k].push_back(std::move(text));
        }
    }
}
void Ensure() { std::call_once(loadOnce, LoadAll); }

// Turning a part a quarter turn about up (plot y): the origin cell turns as a vector (x, y, z) -> (z, y, -x) and the
// orientation picks up the same turn (RotateOrientation pre-multiplies), so every footprint cell turns rigidly.
Part Turned(Part p, int quarters) {
    for (int k = 0; k < (quarters & 3); ++k) {
        p.origin = { p.origin.z, p.origin.y, -p.origin.x };
        p.orient = (uint8_t)RotateOrientation(p.orient, 1);
    }
    return p;
}
Int3 TurnedCell(Int3 c, int quarters) { for (int k = 0; k < (quarters & 3); ++k) c = { c.z, c.y, -c.x }; return c; }
// (#3732) A point in plot metres turned as the parts are: cells turn about the centre of cell 0, not the grid vertex.
static Vector3 TurnedPoint(Vector3 p, int quarters) {
    const float h = 0.5f * kCellSize;
    for (int k = 0; k < (quarters & 3); ++k) p = { p.z, p.y, h - (p.x - h) };
    return p;
}

// (#3244 part 12) The inside of a building's plan as rectangles of columns. wall[x + z * w] != 0: column (x, z) holds a wall. A column is inside when a wall column exists anywhere on each of its four sides in its own row / line (a wall column can itself be inside; the grid edge is not a wall). Per z, each maximal run x0..x1 of inside columns is a rectangle; a run with the same x0 and x1 as a rectangle ending on row z - 1 extends that one.
struct SiteRect { int x0 = 0, x1 = 0, z0 = 0, z1 = 0; }; // inclusive
std::vector<SiteRect> SiteInteriorRects(const std::vector<uint8_t>& wall, int w, int h) {
    auto at = [&](int x, int z) { return wall[x + z * w] != 0; };
    auto inside = [&](int x, int z) {
        bool a = false, b = false, c = false, d = false;
        for (int i = 0; i < x; ++i) a = a || at(i, z);
        for (int i = x + 1; i < w; ++i) b = b || at(i, z);
        for (int j = 0; j < z; ++j) c = c || at(x, j);
        for (int j = z + 1; j < h; ++j) d = d || at(x, j);
        return a && b && c && d;
    };
    std::vector<SiteRect> out;
    for (int z = 0; z < h; ++z) {
        int x = 0;
        while (x < w) {
            if (!inside(x, z)) { ++x; continue; }
            const int x0 = x;
            while (x < w && inside(x, z)) ++x;
            const int x1 = x - 1;
            bool merged = false;
            for (SiteRect& r : out)
                if (r.z1 == z - 1 && r.x0 == x0 && r.x1 == x1) { r.z1 = z; merged = true; break; }
            if (!merged) out.push_back({ x0, x1, z, z });
        }
    }
    return out;
}

// (#3979) The ground floor: upper-half slabs (turned over) one cell under the floor level over the inside rectangles, so
// their tops are flush with it and the cells above stay free for props. 2 x 2 where it fits, single cells at odd edges.
// Cells are in the wall grid's frame, y -1.
std::vector<Part> SiteFloorParts(const std::vector<SiteRect>& inside, uint8_t mat) {
    const uint8_t over = (uint8_t)RotateOrientation(RotateOrientation(0, 0), 0); // half a turn about x
    std::vector<std::pair<Int3, CellShape>> fp;
    std::vector<Part> out;
    auto lay = [&](PartType type, int x, int z) {
        Plot::Footprint(Part{ type, { 0, 0, 0 }, over, mat }, fp);
        Int3 mn = fp[0].first;
        for (const auto& c : fp) mn = { std::min(mn.x, c.first.x), std::min(mn.y, c.first.y), std::min(mn.z, c.first.z) };
        out.push_back({ type, { x - mn.x, -1 - mn.y, z - mn.z }, over, mat });
    };
    std::set<std::pair<int, int>> open; // (z, x): tiled over the rects' union, so a plan of one-row rects still gets 2 x 2s
    for (const SiteRect& r : inside)
        for (int z = r.z0; z <= r.z1; ++z)
            for (int x = r.x0; x <= r.x1; ++x) open.insert({ z, x });
    while (!open.empty()) {
        const auto [z, x] = *open.begin();
        if (open.count({ z, x + 1 }) && open.count({ z + 1, x }) && open.count({ z + 1, x + 1 })) {
            lay(PartType::Slab2, x, z);
            open.erase({ z, x + 1 }); open.erase({ z + 1, x }); open.erase({ z + 1, x + 1 });
        } else lay(PartType::Slab, x, z);
        open.erase({ z, x });
    }
    return out;
}

// (#3244 part 12) Where a hill stands over a building's level floor it is cut back as a batter, not a pit wall: within
// 1 m of the walls the ground may stand 0.25 m over the floor, then 0.5 m higher per metre further out. Wall columns
// are cut too (their own parts clear their cells): the grid also marks trim at a wall's foot. Columns are
// cells (0.5 m) in the wall grid's frame (x and z may be negative or past w, h: the margin). ground(x, z): the natural
// ground's height over the floor at that column, metres.
struct SiteCut { int x0 = 0, x1 = 0, z = 0; float yTo = 0.0f, yTop = 0.0f; }; // columns x0..x1 of row z: cut from yTo up to yTop (metres over the floor)
std::vector<SiteCut> SiteBatterCuts(const std::vector<uint8_t>& wall, int w, int h, const std::vector<SiteRect>& inside, int margin, const std::function<float(int, int)>& ground) {
    std::vector<SiteCut> cuts;
    std::vector<Int3> wallCols;
    for (int z = 0; z < h; ++z)
        for (int x = 0; x < w; ++x)
            if (wall[x + z * w] != 0) wallCols.push_back({ x, 0, z });
    if (wallCols.empty()) return cuts;
    auto isInside = [&](int x, int z) {
        for (const SiteRect& r : inside)
            if (x >= r.x0 && x <= r.x1 && z >= r.z0 && z <= r.z1) return true;
        return false;
    };
    SiteCut* last = nullptr; // the previous cut column of the row being scanned, for merging
    for (int z = -margin; z <= h + margin - 1; ++z) {
        last = nullptr;
        for (int x = -margin; x <= w + margin - 1; ++x) {
            if (isInside(x, z)) continue;
            const float g = ground(x, z);
            if (g <= 0.375f) continue; // at or below the floor's allowance: no batter
            float best = 1e30f;
            for (const Int3& c : wallCols) best = std::min(best, sqrtf((float)((x - c.x) * (x - c.x) + (z - c.z) * (z - c.z))));
            const float d = 0.5f * best; // metres from the column to the nearest wall
            float t = 0.25f + 0.5f * std::max(0.0f, d - 1.0f);
            t = floorf(t * 4.0f) / 4.0f;
            if (g <= t + 0.125f) continue;
            const float yTop = g + 0.5f;
            if (last != nullptr && last->z == z && x == last->x1 + 1 && last->yTo == t) {
                last->x1 = x;
                last->yTop = std::max(last->yTop, yTop);
            } else {
                cuts.push_back({ x, x, z, t, yTop });
                last = &cuts.back();
            }
        }
    }
    return cuts;
}

// The biome's stone (#164: biome materials): sandstone in the dry south, granite in the cold, limestone in the wet.
int BiomeStone(int mat, Biome b) {
    static const int stone = BuildMaterialForItem("stone_brick");
    if (mat != stone) return mat;
    const char* m = nullptr;
    switch (b) {
        case Biome::Desert: case Biome::Badlands: case Biome::Savanna: m = "sandstone_brick"; break;
        case Biome::Tundra: case Biome::Alpine: case Biome::Taiga: case Biome::Polar: m = "granite_brick"; break;
        case Biome::Jungle: case Biome::Swamp: m = "limestone_brick"; break;
        default: break;
    }
    const int r = m ? BuildMaterialForItem(m) : -1;
    return r >= 0 ? r : mat;
}

// Tiles: the cube-sphere face of the direction, then a grid of ~kTile metres on it.
uint64_t TileOf(Vector3 dir, float radius, Vector3* centre) {
    const Vector3 a = { fabsf(dir.x), fabsf(dir.y), fabsf(dir.z) };
    int face; float u, v, m;
    if (a.x >= a.y && a.x >= a.z) { face = dir.x > 0 ? 0 : 1; m = a.x; u = dir.y / m; v = dir.z / m; }
    else if (a.y >= a.z) { face = dir.y > 0 ? 2 : 3; m = a.y; u = dir.x / m; v = dir.z / m; }
    else { face = dir.z > 0 ? 4 : 5; m = a.z; u = dir.x / m; v = dir.y / m; }
    const int n = std::max(1, (int)ceilf(0.5f * PI * radius / kTile));
    const int i = std::clamp((int)floorf((u + 1.0f) * 0.5f * n), 0, n - 1), j = std::clamp((int)floorf((v + 1.0f) * 0.5f * n), 0, n - 1);
    if (centre) {
        const float cu = (i + 0.5f) / n * 2.0f - 1.0f, cv = (j + 0.5f) / n * 2.0f - 1.0f;
        Vector3 c;
        switch (face) {
            case 0: c = { 1, cu, cv }; break; case 1: c = { -1, cu, cv }; break;
            case 2: c = { cu, 1, cv }; break; case 3: c = { cu, -1, cv }; break;
            case 4: c = { cu, cv, 1 }; break; default: c = { cu, cv, -1 }; break;
        }
        *centre = Vector3Normalize(c);
    }
    return ((uint64_t)face << 48) | ((uint64_t)i << 24) | (uint64_t)j;
}

struct Site { bool any = false; int set = -1; int plan = -1; Vector3 dir{}; int quarters = 0; uint32_t seed = 0; }; // plan (#3159): pool set's plan index, -2 = none (RuleWrite), -1 = not a pool

// Metres along the ground between two directions on a body of this radius.
float GroundDistance(Vector3 a, Vector3 b, float radius) { return (float)(ArcAngle(a, b) * radius); }
// Tangent axes at a direction (the same everywhere this file needs them).
void TangentAxes(Vector3 dir, Vector3& t1, Vector3& t2) {
    t1 = Vector3Normalize(Vector3CrossProduct(dir, fabsf(dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    t2 = Vector3CrossProduct(t1, dir);
}
bool Wet(const PlanetField& pf, Vector3 d) { // the sea, or a river or lake at the surface there
    const float e = pf.elevation(d);
    if (e < 1.0f) return true;
    if (!pf.inlandWaterNear(d, 0.0f)) return false;
    const float w = pf.waterElevation(d);
    return w != PlanetField::kNoWater && w > e - 0.5f;
}
// (#6764) Pure river-vs-footprint tests: dist is a river centreline's distance from a point (RiverNetwork::nearest).
bool RiverReachesFootprint(float half, float dist, float halfWidth) { return dist <= half + halfWidth; }
bool RiverCoversPoint(float dist, float halfWidth) { return dist <= halfWidth; }
// Whether a set's footprint suits a spot (#164 design): dry at the centre, the corners and the edge midpoints of the
// footprint grown by kWaterMargin, and at most kMaxRise between the lowest and highest of the footprint's own points.
bool SpotOk(const PlanetField& pf, Vector3 dir, Int3 size, const char** why, float maxRise = 0.0f) {
    Vector3 t1, t2; TangentAxes(dir, t1, t2);
    const float half = 0.5f * kCellSize * std::max(size.x, size.z);
    auto at = [&](float u, float v) { return Vector3Normalize(Vector3Add(dir, Vector3Add(Vector3Scale(t1, u / pf.radius), Vector3Scale(t2, v / pf.radius)))); };
    float lo = 1e9f, hi = -1e9f;
    for (int k = 0; k < 9; ++k) {
        const float u = (float)(k % 3 - 1), v = (float)(k / 3 - 1);
        if (Wet(pf, at(u * (half + kWaterMargin), v * (half + kWaterMargin)))) { if (why) *why = "water nearby"; return false; }
        const float e = pf.elevation(at(u * half, v * half));
        lo = std::min(lo, e); hi = std::max(hi, e);
    }
    // (#6764) A river narrower than the 9 points' spacing can cross between them: one centre query, and only if it
    // finds a river that could reach the grown footprint, a 1 m grid over it (rare: 2 of 159 generated buildings).
    if (const RiverNetwork* net = pf.rivers()) {
        const float grown = half + kWaterMargin;
        const RiverNetwork::Hit h = net->nearest(dir, grown + 46.0f); // 45 m: the widest half width nearest() reports
        if (h.found && RiverReachesFootprint(grown, h.dist, h.halfWidth)) {
            const int n = std::max(1, (int)ceilf(2.0f * grown));
            for (int i = 0; i <= n; ++i) for (int j = 0; j <= n; ++j) {
                const Vector3 d = at(-grown + i * (2.0f * grown / n), -grown + j * (2.0f * grown / n));
                const RiverNetwork::Hit hs = net->nearest(d, 60.0f);
                if (hs.found && RiverCoversPoint(hs.dist, hs.halfWidth) && hs.level > pf.elevation(d) - 0.5f) { if (why) *why = "water nearby"; return false; }
            }
        }
    }
    if (hi - lo > (maxRise > 0.0f ? maxRise : kMaxRise)) { if (why) *why = "too steep"; return false; }
    return true;
}
// (#3159) A pool set's footprint before it builds: a fixed guess per kind (56 cells = 28 m for a ruin, 48 = 24 m, the
// plan validators' caps); a literal set keeps its own size.
Int3 SiteSize(const Set& S) {
    if (S.pool == "ruin") return { 56, 56, 56 };
    if (S.pool == "camp") return { 48, 48, 48 };
    return S.size;
}
// The body's start (where a new game spawns): the keep-out and the ring sites are measured from it.
Vector3 StartOf(const PlanetField& pf, unsigned int bodySeed) {
    // (#5829) caveEpoch: unique per field and land (radius, gen params, sandbox).
    static std::map<std::tuple<uint32_t, bool, unsigned int, unsigned int, unsigned int>, Vector3> cache;
    return SiteCached(cache, std::make_tuple(pf.caveEpoch, pf.caveBaked(), pf.foliageSeed, pf.oreSeed, bodySeed), [&] { return pf.findSpawnDir(bodySeed); });
}
bool Allows(const Set& st, int biome, const char* kind, bool unguarded = false, bool precursor = false) {
    if (st.precursor != precursor) return false; // (#3822)
    if (!st.pool.empty() && !EnvFlagOr("RAYLIBGAME_STRUCTURE_PLANS", true)) return false; // (#3159) =0 turns plan pools off
    return (!kind || st.kind == kind) && (!unguarded || st.guards.empty()) && (st.biomes.empty() || std::find(st.biomes.begin(), st.biomes.end(), biome) != st.biomes.end());
}
// (#3159) The plan a pool set's site builds: one of its kind's .sp texts by the site hash, or -2 (none shipped: the
// rule-written plan); -1 for a literal set.
int PickPlan(const Set& st, uint32_t h) {
    if (st.pool.empty()) return -1;
    const size_t n = planTexts[st.pool == "ruin" ? 0 : 1].size();
    return n ? (int)(h % (uint32_t)n) : -2;
}
// Rifts (#3804) and the ancient gate (#3861) are placed by their own seed rules, never drawn for a tile.
bool PickedByTile(const Set& st) { return st.kind != "rift" && st.kind != "gate"; }
// A set the biome allows (of `kind` if given), by weight; -1 none.
int PickSet(int biome, const char* kind, uint32_t& h, bool unguarded = false, bool precursor = false) {
    float total = 0.0f;
    for (const Set& st : sets) if ((kind || PickedByTile(st)) && Allows(st, biome, kind, unguarded, precursor)) total += st.weight;
    if (total <= 0.0f) return -1;
    float pick = Unit(h) * total;
    for (int i = 0; i < (int)sets.size(); ++i)
        if ((kind || PickedByTile(sets[i])) && Allows(sets[i], biome, kind, unguarded, precursor) && (pick -= sets[i].weight) <= 0.0f) return i;
    return -1;
}
// The two ring sites near the start (#164): a camp (k 0) and a ruin (k 1) somewhere between kRingNear and kRingFar on
// suitable ground, the bearing and distance drawn from the seed (tries until one suits; none: no ring site).
Site RingSiteFind(const PlanetField& pf, Vector3 start, int k);
Site RingSite(const PlanetField& pf, Vector3 start, int k) {
    // Cached per field, land and start: every tile's check asks for both ring sites.
    static std::map<std::tuple<uint32_t, bool, unsigned int, float, float, float, int>, Site> cache;
    return SiteCached(cache, std::make_tuple(pf.caveEpoch, pf.caveBaked(), pf.foliageSeed, start.x, start.y, start.z, k), [&] { return RingSiteFind(pf, start, k); });
}
Site RingSiteFind(const PlanetField& pf, Vector3 start, int k) {
    Site s;
    static const char* kKinds[2] = { "camp", "ruin" };
    uint32_t h = Hash(((uint64_t)pf.foliageSeed << 8) ^ 0x51e5u ^ (uint64_t)(k + 1) * 0x9e3779b97f4a7c15ull);
    Vector3 t1, t2; TangentAxes(start, t1, t2);
    for (int tries = 0; tries < 24; ++tries) {
        const float ang = Unit(h) * 2.0f * PI, dist = kRingNear + Unit(h) * (kRingFar - kRingNear);
        const Vector3 d = Vector3Normalize(Vector3Add(start, Vector3Add(Vector3Scale(t1, cosf(ang) * dist / pf.radius), Vector3Scale(t2, sinf(ang) * dist / pf.radius))));
        if (Wet(pf, d)) continue;
        const int set = PickSet((int)pf.biomeAt(d, pf.elevation(d)), kKinds[k], h, true); // no guards this near the start
        if (set < 0 || !SpotOk(pf, d, SiteSize(sets[set]), nullptr)) continue; // the site check's own limit: a tighter one would move the camp on a saved world (#3979)
        if (k == 1) { const Site camp = RingSite(pf, start, 0); if (camp.any && GroundDistance(camp.dir, d, pf.radius) < kSpawnKeepOut) continue; }
        s.any = true; s.set = set; s.plan = PickPlan(sets[set], h); s.dir = d; s.quarters = (int)(Unit(h) * 4.0f) & 3; s.seed = h;
        return s;
    }
    return s;
}
// (#3859) The gate is fixed when both ends of the pair are repaired (GUESS: a jump needs the
// destination arch standing too; a repaired gate stays repaired for good).
bool RiftRepaired(const std::string& body) { auto it = repairedEnds.find(body); return it != repairedEnds.end() && it->second.count(0) != 0 && it->second.count(1) != 0; }
// The seed-derived rift pair (#3804): the two ends of the rift, a "rift" set each, at least kRiftApart from each other.
struct RiftPair { Site ends[2]; bool repaired = false; }; // (#3804) repaired: the gate is fixed; false = broken (default). (#3859) derived from repairedEnds: both ends repaired.
RiftPair RiftPairFind(const PlanetField& pf, Vector3 start);
RiftPair RiftPairSites(const PlanetField& pf, Vector3 start) { // the two ends; `repaired` is left false
    // Cached per field, land and start: every tile's check asks for the pair. Not foliageSeed: the pair is part of the
    // planet, and foliageSeed changes with the trees.
    static std::map<std::tuple<uint32_t, bool, float, float, float>, RiftPair> cache;
    return SiteCached(cache, std::make_tuple(pf.caveEpoch, pf.caveBaked(), start.x, start.y, start.z), [&] { return RiftPairFind(pf, start); });
}
RiftPair RiftPairFind(const PlanetField& pf, Vector3 start) {
    RiftPair pair;
    int set = -1;
    for (int i = 0; i < (int)sets.size(); ++i) if (sets[i].kind == "rift") { set = i; break; }
    if (set < 0) return pair; // no rift set loaded: no pair
    Vector3 t1, t2; TangentAxes(start, t1, t2);
    for (int k = 0; k < 2; ++k) {
        uint32_t h = Hash(((uint64_t)pf.terrainSeed() << 8) ^ 0x721fu ^ (uint64_t)(k + 1) * 0x9e3779b97f4a7c15ull);
        Site s;
        Vector3 d{};
        for (int tries = 0; tries < kRiftTries; ++tries) {
            const float z = Unit(h) * 2.0f - 1.0f, phi = Unit(h) * 2.0f * PI, r = sqrtf(std::max(0.0f, 1.0f - z * z));
            d = Vector3Normalize(Vector3Add(start, Vector3Add(Vector3Scale(t1, cosf(phi) * r), Vector3Scale(t2, sinf(phi) * r))));
            if (Wet(pf, d)) continue;
            if (GroundDistance(d, start, pf.radius) < kSpawnKeepOut) continue;
            if (!SpotOk(pf, d, SiteSize(sets[set]), nullptr, FootRuleFor(sets[set]).maxRise)) continue;
            if (k == 1 && GroundDistance(pair.ends[0].dir, d, pf.radius) < kRiftApart) continue;
            s.any = true; s.set = set; s.dir = d; s.quarters = (int)(Unit(h) * 4.0f) & 3; s.seed = h;
            // End 1's soft biome preference: a draw whose biome differs from end 0's replaces it and stops.
            if (k == 1 && pf.biomeAt(d, pf.elevation(d)) != pf.biomeAt(pair.ends[0].dir, pf.elevation(pair.ends[0].dir))) break;
        }
        if (s.any) pair.ends[k] = s;
    }
    return pair;
}
RiftPair RiftPairFor(const PlanetField& pf, Vector3 start, const std::string& body) {
    RiftPair pair = RiftPairSites(pf, start);
    pair.repaired = RiftRepaired(body); // (#3859) derived, not the cached value
    return pair;
}
// (#3861) The gate and the rift ends move off changed ground (PlaceOnly): once built, they are where they were built.
Site AsBuilt(Site s, const std::string& body, uint64_t tile) {
    for (const BuiltSite& b : builtSites) if (b.body == body && b.tile == tile) { s.dir = b.dir; break; }
    return s;
}
// (#3859) A joined client's ends as the host told them (body, k -> its plot's direction, zero: not held). A client has no
// builtSites, so AsBuilt cannot move an end for it.
std::map<std::pair<std::string, int>, Vector3> hostEnds;
Site RiftEnd(const PlanetField& pf, Vector3 start, int k, const std::string& body) {
    Site s = AsBuilt(RiftPairFor(pf, start, body).ends[k], body, kRiftTile + (uint64_t)k);
    if (!Net_IsAuthority())
        if (const auto it = hostEnds.find({ body, k }); it != hostEnds.end() && Vector3LengthSqr(it->second) > 0.5f) s.dir = it->second;
    return s;
}
// (#3861) The ancient ruin gate of a body (Terra only): a pure function of the terrain seed and the start. Dry, on ground
// fitting its footprint, in one of its set's (remote) biomes, clear of both rift ends so the rift's repair and travel
// never reach it. First kGateNear..kGateFar from the start, then anywhere beyond kGateNear.
Site FindGateSite(const PlanetField& pf, Vector3 start, const std::string& body) {
    Site s;
    int set = -1;
    for (int i = 0; i < (int)sets.size(); ++i) if (sets[i].kind == "gate") { set = i; break; }
    if (set < 0 || body != "terra") return s;
    const RiftPair rifts = RiftPairFor(pf, start, body);
    Vector3 t1, t2; TangentAxes(start, t1, t2);
    uint32_t h = Hash(((uint64_t)pf.terrainSeed() << 8) ^ 0x6a7eu);
    for (int pass = 0; pass < 2; ++pass) {
        const float farthest = pass == 0 ? kGateFar : PI * pf.radius - kGateNear;
        for (int tries = 0; tries < kGateTries; ++tries) {
            const float a = (kGateNear + Unit(h) * (farthest - kGateNear)) / pf.radius, b = Unit(h) * 2.0f * PI;
            const Vector3 side = Vector3Add(Vector3Scale(t1, cosf(b)), Vector3Scale(t2, sinf(b)));
            const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(start, cosf(a)), Vector3Scale(side, sinf(a))));
            if (Wet(pf, d) || !Allows(sets[set], (int)pf.biomeAt(d, pf.elevation(d)), nullptr) || !SpotOk(pf, d, SiteSize(sets[set]), nullptr)) continue;
            bool near = false;
            for (const Site& r : rifts.ends) near = near || (r.any && GroundDistance(r.dir, d, pf.radius) < kGateClear);
            if (near) continue;
            s.any = true; s.set = set; s.dir = d; s.quarters = (int)(Unit(h) * 4.0f) & 3; s.seed = h;
            return s;
        }
    }
    return s;
}
Site GateSite(const PlanetField& pf, Vector3 start, const std::string& body) {
    if (body != "terra" || sets.empty()) return Site{};
    // Every tile's check asks for it. Per field, land and bake (#5842: a later world with the same seed and start read
    // the first one's site), as RiftPairSites.
    static std::map<std::tuple<uint32_t, bool, float, float, float>, Site> cache;
    return AsBuilt(SiteCached(cache, std::make_tuple(pf.caveEpoch, pf.caveBaked(), start.x, start.y, start.z), [&] { return FindGateSite(pf, start, body); }), body, kGateTile);
}
// (#3822 slice 1) The precursor ruin sites of one body, from the seed: at most `count` sites, each of a precursor set
// (structures/precursor/, kind "ruin", guarded), on dry ground fitting its footprint, at least kPrecursorApart apart and at least kSpawnKeepOut from
// `start`. Pure: a function of the terrain seed and the start (like RiftPairFor), no cache, no save, no scene.
std::vector<Site> PrecursorRuinSites(const PlanetField& pf, Vector3 start, int count) {
    std::vector<Site> out;
    if (count <= 0 || sets.empty()) return out;
    Vector3 t1, t2; TangentAxes(start, t1, t2);
    for (int k = 0; k < count; ++k) {
        // (#1859 L19) floats to integers through int32_t: a negative float cast straight to uint32_t is undefined.
        uint32_t h = Hash(((uint64_t)pf.terrainSeed() << 8) ^ 0x3C27u ^ (uint64_t)(k + 1) * 0x9e3779b97f4a7c15ull);
        Site s;
        for (int tries = 0; tries < kPrecursorTries; ++tries) {
            const float z = Unit(h) * 2.0f - 1.0f, phi = Unit(h) * 2.0f * PI, r = sqrtf(std::max(0.0f, 1.0f - z * z));
            const Vector3 d = Vector3Normalize(Vector3Add(start, Vector3Add(Vector3Scale(t1, cosf(phi) * r), Vector3Scale(t2, sinf(phi) * r))));
            if (Wet(pf, d)) continue;
            if (GroundDistance(d, start, pf.radius) < kSpawnKeepOut) continue;
            bool near = false;
            for (const Site& o : out) if (GroundDistance(o.dir, d, pf.radius) < kPrecursorApart) { near = true; break; }
            if (near) continue;
            const int set = PickSet((int)pf.biomeAt(d, pf.elevation(d)), "ruin", h, false, true);
            if (set < 0 || !SpotOk(pf, d, SiteSize(sets[set]), nullptr, FootRuleFor(sets[set]).maxRise)) continue;
            s.any = true; s.set = set; s.dir = d; s.quarters = (int)(Unit(h) * 4.0f) & 3; s.seed = h;
            break;
        }
        if (s.any) out.push_back(s);
    }
    return out;
}
std::mutex precursorCacheMutex; // (#3822) guards precursorCache
std::map<std::string, std::vector<Site>> precursorCache; // (#3822) body, seed, caveEpoch (the field and its land: radius, gen params), count, start -> list; cleared by Structures_Reset
// (#3822) PrecursorRuinSites, computed once per field and land; returns a copy.
std::vector<Site> PrecursorSitesCached(const PlanetField& pf, Vector3 start, int count, const std::string& body) {
    std::string key = body + ":" + std::to_string((uint64_t)pf.terrainSeed()) + ":" + std::to_string(pf.caveEpoch) + ":" + std::to_string(count) + ":";
    key.append(reinterpret_cast<const char*>(&start), sizeof start);
    std::lock_guard<std::mutex> lock(precursorCacheMutex);
    const auto it = precursorCache.find(key);
    if (it != precursorCache.end()) return it->second;
    return precursorCache.emplace(key, PrecursorRuinSites(pf, start, count)).first->second;
}
int TownBiomeAtPlanet(Vector3 dir, const void* ctx) { const PlanetField* pf = static_cast<const PlanetField*>(ctx); return (int)pf->biomeAt(dir, pf->elevation(dir)); }

// (#3818) Towns are derived from the seed only (never saved or sent): host and client both build them from the same
// PlanetField, and TownBiomeAtPlanet reads only its seeded noise fields, so both agree. Cached once per world in a
// static local, which survives Structures_Reset (keyed by the field's identity, so a new world recomputes).
std::vector<TownSite> TownSites(const PlanetField& pf, Vector3 start) {
    static std::map<std::tuple<uint32_t, bool, unsigned int, float, float, float, float>, std::vector<TownSite>> cache;
    return SiteCached(cache, std::make_tuple(pf.caveEpoch, pf.caveBaked(), pf.terrainSeed(), start.x, start.y, start.z, pf.radius), [&] {
        std::vector<TownSite> towns;
        for (int biome = 0; biome < 12; ++biome) {
            TownSite t;
            if (Town_Place((uint64_t)pf.terrainSeed(), start, pf.radius, biome, TownBiomeAtPlanet, &pf, &t)) towns.push_back(t);
        }
        return towns;
    });
}

// The tile's site (if it has one): a set the biome there allows, chosen by weight, on a spot in the tile's middle 60%
// that suits its footprint (up to kSpotTries spots). Nothing within kSpawnKeepOut of the start or of a ring site.
// Ring tiles (kRingTile + k) are the ring sites.
Site SiteOf(const PlanetField& pf, uint64_t tile, Vector3 centreDir, float radius, Vector3 start, const std::string& body) {
    if (tile == kGateTile) return GateSite(pf, start, body); // (#3861)
    if (tile >= kTownTile) return Site{}; // (#3818) town tiles are reserved markers, not sites; before the precursor branch (kTownTile - kPrecursorTile wraps to 0 as int)
    if (tile >= kPrecursorTile) { // (#3822) precursor ruin sites: the k-th of the body's seed-pure list
        const int k = (int)(tile - kPrecursorTile);
        const int n = PrecursorCount(body);
        if (k >= n) return Site{};
        const std::vector<Site> list = PrecursorSitesCached(pf, start, n, body);
        return k < (int)list.size() ? list[k] : Site{};
    }
    if (tile >= kRingTile) return RingSite(pf, start, (int)(tile - kRingTile));
    if (tile >= kRiftTile) return RiftEnd(pf, start, (int)(tile - kRiftTile), body);
    Site s;
    uint32_t h = Hash(tile * 0x9e3779b97f4a7c15ull ^ (uint64_t)pf.foliageSeed * 0x632be59bd9b4e019ull ^ 0x5717c7u);
    if (Unit(h) > kSiteOdds || sets.empty()) return s;
    Vector3 t1, t2; TangentAxes(centreDir, t1, t2);
    for (int tries = 0; tries < kSpotTries; ++tries) {
        const float a = (Unit(h) - 0.5f) * 0.6f * kTile, b = (Unit(h) - 0.5f) * 0.6f * kTile;
        const Vector3 d = Vector3Normalize(Vector3Add(centreDir, Vector3Add(Vector3Scale(t1, a / radius), Vector3Scale(t2, b / radius))));
        if (Wet(pf, d) || GroundDistance(d, start, radius) < kSpawnKeepOut) continue;
        bool nearRing = false;
        for (int k = 0; k < 2 && !nearRing; ++k) { const Site r = RingSite(pf, start, k); nearRing = r.any && GroundDistance(r.dir, d, radius) < kSpawnKeepOut; }
        if (nearRing) continue;
        bool nearTown = false;
        for (const TownSite& t : TownSites(pf, start)) if (GroundDistance(t.dir, d, radius) < kTownKeepOutMeters) { nearTown = true; break; }
        if (nearTown) continue;
        if (const Site g = GateSite(pf, start, body); g.any && GroundDistance(g.dir, d, radius) < kGateClear) continue; // (#3861)
        const int set = PickSet((int)pf.biomeAt(d, pf.elevation(d)), nullptr, h);
        if (set < 0 || !SpotOk(pf, d, SiteSize(sets[set]), nullptr, FootRuleFor(sets[set]).maxRise)) continue;
        s.any = true; s.set = set; s.plan = PickPlan(sets[set], h); s.dir = d; s.quarters = (int)(Unit(h) * 4.0f) & 3; s.seed = h;
        return s;
    }
    return s;
}

// A site's parts still to place (#164: a few a frame, so building a site is no hitch): the plot is made when the site is
// decided; RunJob shapes the ground (all the site's cuts in one fold), then places parts and their foundations until done
// or out of time, and queues each chest's loot as it goes down.
struct BuildJob {
    uint64_t body = 0; uint32_t plot = 0; uint32_t seed = 0;
    std::vector<std::pair<Part, std::string>> parts; // the part, and its loot table for a chest ("" none)
    size_t next = 0;
    std::vector<TerrainEdit> edits;                  // in order: the site's pad, interior and doorways, a dungeon's rooms and corridors (#719)
    enum class Ground { Todo, Folding, In } ground = Ground::Todo; // the edits: not started, on a worker, in the body's snapshot
    std::shared_ptr<TerrainFold> fold;               // (#1791) on a worker: the edits, then the placed parts' foundations
    std::vector<TerrainEdit> foundations;            // placed parts' foundations waiting for the fold in flight
};
std::vector<BuildJob> jobs;
int lastPlaced = 0; // parts the last RunJob placed (all of them, for a forced build)
int foundationPasses = 0; // counts RunJob's foundation dispatches, for the tests
// (#3859) Is `q` the piece `p`: the same type and material in the same cells. Orientation does not count: a post the player
// puts back stands in the corner their facing gave it.
bool SamePiece(const Part& p, const Part& q) {
    if (q.type != p.type || q.material != p.material) return false;
    std::vector<std::pair<Int3, CellShape>> want, have;
    Plot::Footprint(p, want);
    Plot::Footprint(q, have);
    return std::equal(want.begin(), want.end(), have.begin(), have.end(), [](const auto& a, const auto& b) { return a.first == b.first; });
}

// (#3859) The parts of the arch a fallen rift end lacks: the lintel, the posts' tops and the amethyst heart (GUESS which).
bool RiftFallenPart(const Part& p) { return p.origin.y >= 2 || p.material == (uint8_t)BuildMaterialForItem("amethyst_block"); }

// (#3859) Is `p` there already, on the plot or still waiting in the site's build job.
bool RiftPartStands(const Plot& plot, uint64_t body, const Part& p) {
    auto same = [&](const Part& q) { return SamePiece(p, q); };
    if (std::any_of(plot.parts.begin(), plot.parts.end(), same)) return true;
    for (const BuildJob& j : jobs)
        if (j.body == body && j.plot == plot.id)
            for (size_t i = j.next; i < j.parts.size(); ++i)
                if (same(j.parts[i].first)) return true;
    return false;
}

// async (#1791): terrain folds on a worker and is swapped in a later frame - the site's cuts first (150-420 ms on the main
// thread), the parts waiting for them as before; then each frame's parts' foundations in one fold (one at a time they were
// up to 40 ms each). Otherwise (a save, a forced test build) everything is done now, a fold in flight included.
bool RunJob(Planetoid& body, BuildJob& job, double budgetMs, bool async = false) { // true when the job is done
    Plot* plot = body.plots ? body.plots->byId(job.plot) : nullptr;
    if (!plot) return true; // the plot is gone (a reload, a world change): nothing to finish
    const auto t0 = std::chrono::steady_clock::now();
    auto spent = [&]() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); };
    lastPlaced = 0;
    if (job.fold) { // in once done; folded again from the new snapshot if an edit landed meanwhile (rare)
        if (!async) {
            if (!PublishTerrainFold(body, *job.fold)) ApplyTerrainEdits(body, job.fold->edits.data(), job.fold->edits.size(), EditCause::Structure);
            Host_BroadcastTerrainEdits(body, job.fold->edits);
            job.fold.reset();
        } else if (job.fold->done.load(std::memory_order_acquire)) {
            if (PublishTerrainFold(body, *job.fold)) { Host_BroadcastTerrainEdits(body, job.fold->edits); job.fold.reset(); }
            else job.fold = FoldTerrainEditsAsync(body, job.fold->edits, EditCause::Structure);
        }
        if (!job.fold && job.ground == BuildJob::Ground::Folding) job.ground = BuildJob::Ground::In;
    }
    if (job.ground == BuildJob::Ground::Todo) {
        Host_WireTerrainEdits(job.edits); // (#5621)
        if (job.edits.empty()) job.ground = BuildJob::Ground::In;
        else if (!async) { ApplyTerrainEdits(body, job.edits.data(), job.edits.size(), EditCause::Structure); Host_BroadcastTerrainEdits(body, job.edits); job.ground = BuildJob::Ground::In; }
        else { job.fold = FoldTerrainEditsAsync(body, job.edits, EditCause::Structure); job.ground = BuildJob::Ground::Folding; }
    }
    if (job.ground != BuildJob::Ground::In) return false; // the parts wait for the ground
    const bool hosting = Host_Listening(), batch = async || hosting; // (#5621: a host always batches, to have the foundations to round and send)
    if (batch) BuildTool_BeginFoundationBatch(hosting);
    while (job.next < job.parts.size()) {
        const auto& [p, table] = job.parts[job.next++];
        const int idx = plot->place(p);
        if (idx >= 0) {
            const bool floor = table == "floor" || table == "footing"; // (#3979) set into the ground or the interior cut: no foundation
            Host_BroadcastBuiltPart(body, *plot, p, plot->partCount() == 1); // (#5621)
            if (!floor) BuildTool_LayFoundation(body, *plot, p);
            ++lastPlaced;
            if (table.compare(0, 6, "break:") == 0) breakables.push_back({ body.name, plot->id, idx, p.origin, p.type, table.substr(6), Hash(job.seed + idx) }); // a prop that breaks open (#1641 slice 2c)
            else if (!floor && !table.empty()) pending.push_back({ body.name, plot->id, idx, table, Hash(job.seed + idx) });
        }
        if (spent() > budgetMs) break;
    }
    if (batch) BuildTool_TakeFoundationBatch(job.foundations);
    Host_WireTerrainEdits(job.foundations);
    if (!job.foundations.empty() && job.next >= job.parts.size()) { // (#3319) one pass, once every part is down
        if (!async) { ApplyTerrainEdits(body, job.foundations.data(), job.foundations.size(), EditCause::Structure); Host_BroadcastTerrainEdits(body, job.foundations); ++foundationPasses; job.foundations.clear(); }
        else if (!job.fold) { job.fold = FoldTerrainEditsAsync(body, std::move(job.foundations), EditCause::Structure); ++foundationPasses; job.foundations.clear(); }
    }
    return job.next >= job.parts.size() && !job.fold && job.foundations.empty();
}
// Each frame: the oldest job gets a little time (kJobBudgetMs).
constexpr double kJobBudgetMs = 1.5;
void PlaceJobs() {
    while (!jobs.empty()) {
        Planetoid* b = Planetoid::find(jobs.front().body);
        if (b && !RunJob(*b, jobs.front(), kJobBudgetMs, true)) return; // out of time: more next frame
        jobs.erase(jobs.begin());
        return;
    }
}

// Dungeons (#719, per the #164 design): under some ruins, a ramp beside the ruin goes down 8 m to the first of 2-3 floors
// 10 m apart (the deepest ~29 m down), joined by stairs. Each floor is 2-4 rooms joined in a tree by corridors that leave
// the rooms square through doorways with a door (two stacked gates). Rooms come in four shapes: plain, a pillared hall, a
// vaulted room (a high middle) and a crypt (alcoves in the walls). Each room has a torch; the last room of a floor a chest
// (the deepest a dungeon_rare one, with the dungeon-only relic now and then), the others now and then a common chest. Traps
// (slice 2): pressure plates in some corridors (a falling block or darts) and gas vents in some rooms (dungeontraps.cpp).
// Everything is terrain carves and plot parts on the site's plot (saved as edits and parts, nothing new).
// RAYLIBGAME_DUNGEONS=0 turns them off.
bool DungeonsOn() { static const bool on = !(getenv("RAYLIBGAME_DUNGEONS") && atoi(getenv("RAYLIBGAME_DUNGEONS")) == 0); return on; }
struct DungeonPlan {
    int rooms = 0, floors = 0, doors = 0, plates = 0, darts = 0, vents = 0, shapes = 0; // shapes: a bit per room shape used
    int templateParts = 0, templateRooms = 0;        // (#1641 slice 2) props placed from room templates; rooms that use one
    int theme = 0, lining = 0;                     // (#1641) 0 crypt, 1 colony bunker; the lining's blocks
    int lockedGates = 0, keyChests = 0, secretRooms = 0; // (#1641 slice 2b) the vault door's locked gates, chests holding its key, secret side rooms
    Vector3 secretCentre{}, secretWall{};          // the side room (1 m over its floor) and a point in the lining block between it and its room
    int secretWallMat = -1;                        // that block's material (differs from the room's lining)
    // (#1641 slice 2c) a portcullis on a side branch: link `portLink` (parent, child) has its child-side doorway's gates (material 2),
    // the lever stands in leverRoom (on the parent's side); breakProps: template props that break open for loot
    int portcullisGates = 0, levers = 0, breakProps = 0, portLink = -1, leverRoom = -1, vaultRoom = -1, keyRoomIdx = -1;
    std::vector<int> roomFloor;                    // each room's floor (stairs join a floor's last room to the next floor's first)
    Vector3 firstHalf{};                           // the first room's half sizes (x, z) for the picture
    Vector3 entrance{}; float floorY = 0.0f, deepest = 0.0f;
    std::vector<Vector3> roomCentres;               // 1 m over each room's floor
    std::vector<std::pair<int, int>> links;
    std::vector<Vector3> corridorMids, stairPoints, rampPoints; // 1 m over the floor: must be open
};
DungeonPlan lastDungeon; // tests: the last dungeon planned (plot metres)
bool forceDungeon = false; // tests: every ruin with a dungeon chance gets one
bool noDungeons = false;   // tests: none (--test-structures checks the surface sets and their chests)
bool forceYard = false;    // tests: a forced site gets its yard too (#3732; the plan and gallery tools measure the building alone)
float lastClearRadius = 0; // tests: the last site's tree clearing
// (#3732) The yard set of a pool building; "": none. GUESS: which biome's ruin gets which yard.
const char* YardName(const std::string& pool, Biome b) {
    if (pool == "camp") return "camp";
    return b == Biome::Desert ? "desert_shrine" : b == Biome::Forest || b == Biome::Meadow ? "forest_farmstead" : "";
}
// (#3732) A boulder, tor or big stone at yard height over dir's ground, or within a quarter metre of it. They are part
// of the terrain's density (no tree clearing removes them), so the yard leaves those cells out.
bool YardRock(const PlanetField& pf, Vector3 dir) {
    const float surface = pf.radius + pf.elevation(dir), d = surface + 0.5f;
    const Vector3 p = Vector3Scale(dir, d);
    return std::max(pf.rockFeature(p, d, surface, 1.0f), pf.stoneField(p, d, surface, 1.0f)) > -0.25f;
}
uint32_t lastSitePlot = 0; // tests (#1637): the plot the last site was built on
int lastSiteFloorY = 0;   // tests (#3979): its floor level's cell; slabs under it are the ground floor
bool IsSiteFloorPart(const Part& p) { // by its cell, not its origin: a slab turned over keeps its origin at the floor level
    if (p.type != PartType::Slab && p.type != PartType::Slab2) return false;
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(p, fp);
    return fp[0].first.y == lastSiteFloorY - 1;
}
struct DungeonArgs { float floorY = 0.0f, half = 0.0f; int stone = 0; };
DungeonArgs lastDungeonArgs; // tests: what the last site would plan its dungeon with (built with noDungeons, then planned by hand)
void PlanDungeon(BuildJob& job, Planetoid& body, const PlanetField& pf, const Plot& plot, float floorY, float ruinHalfX, uint32_t seed, int stoneMat) {
    // Rock over every room and corridor (at least kCover): where the ground falls away from the ruin a room came up
    // under a thin crust and trees showed through its ceiling. A floor that fits fewer than 2 rooms ends the dungeon there,
    // and a dungeon whose first floor fits none is dropped.
    constexpr float kCover = 3.0f, kDepth = 8.0f, kFloorGap = 10.0f, kRoomH = 3.0f, kCorrHalfW = 0.75f, kCorrH = 2.4f;
    constexpr float kStepDown = 0.35f, kStepRun = 0.5f, kStub = 1.2f; // stairs at 35 deg; a doorway's passage out of the wall
    auto cover = [&](Vector3 plotTop) { const Vector3 t = plot.toBody(plotTop); return pf.radius + pf.elevation(Vector3Normalize(t)) - Vector3Length(t); };
    auto snap = [](float y) { return floorf(y / kCellSize) * kCellSize; };
    auto cellOf = [](float x, float y, float z) { return Int3{ (int)floorf(x / kCellSize), (int)floorf(y / kCellSize), (int)floorf(z / kCellSize) }; };
    std::vector<TerrainEdit> cuts;
    std::vector<std::pair<Part, std::string>> parts;
    struct Room { Vector3 c; float hx, hz; int shape; int floor; uint8_t walls = 0; int tmpl = -1; }; // tmpl: a roomSets index (#1641); walls: a bit per wall with a door or stairs (+x, -x, +z, -z)
    static const Vector2 kTemplates[] = { { 3.0f, 3.0f }, { 5.0f, 2.5f }, { 2.5f, 2.5f }, { 4.0f, 4.0f }, { 2.5f, 4.5f }, { 4.5f, 3.5f } }; // half sizes (m)
    constexpr int kTemplateCount = 6;
    uint32_t h = Hash((uint64_t)seed * 0x9e3779b97f4a7c15ull ^ 0xd06e0ull);
    std::vector<Room> rooms;
    std::vector<std::pair<int, size_t>> doorGates; // (room index, parts index) of every doorway gate: the deepest room's are locked (#1641)
    std::vector<size_t> linkGate;                  // per link: where in doorGates its child-side doorway's two gates start (#1641 slice 2c)
    std::vector<std::pair<Vector3, Vector3>> cutBoxes; // (#1641) every cut in plot metres (centre, half): the lining leaves them open
    auto box = [&](Vector3 c, Vector3 half) {
        cutBoxes.push_back({ c, half });
        TerrainEdit e{};
        e.carve = true; e.box = true;
        e.center = plot.toBody(c);
        e.half = half; e.ax = plot.east; e.ay = plot.up; e.az = plot.north;
        e.radius = Vector3Length(half);
        cuts.push_back(e);
    };
    auto covered = [&](const Room& r, float flr) { // the ceiling's middle and corners under kCover of rock
        const float top = flr + kRoomH + 1.5f;     // (a vaulted room's middle is higher)
        for (int k = 0; k < 5; ++k) {
            const float u = k == 0 ? 0.0f : (k & 1 ? 1.0f : -1.0f), v = k == 0 ? 0.0f : (k & 2 ? 1.0f : -1.0f);
            if (cover({ r.c.x + u * (r.hx + 1.0f), top, r.c.z + v * (r.hz + 1.0f) }) < kCover) return false; // +1 m: alcoves
        }
        return true;
    };
    // A part whose footprint's lowest cell lands on `lo` (gates turn about their origin cell, so place by the footprint).
    auto placeAt = [&](PartType t, uint8_t orient, Int3 lo, uint8_t material, const std::string& table) {
        Part p{ t, { 0, 0, 0 }, orient, material };
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(p, fp);
        Int3 mn = fp.empty() ? Int3{ 0, 0, 0 } : fp[0].first;
        for (const auto& [c, s] : fp) { mn.x = std::min(mn.x, c.x); mn.y = std::min(mn.y, c.y); mn.z = std::min(mn.z, c.z); }
        p.origin = { lo.x - mn.x, lo.y - mn.y, lo.z - mn.z };
        parts.push_back({ p, table });
    };
    // A doorway in room r's wall `wall` (0 +x, 1 -x, 2 +z, 3 -z) at lateral `at`: a 1 x 2 m passage kStub out of the wall,
    // a door in it. Returns the point kStub out, where the corridor starts.
    auto doorway = [&](Room& r, int wall, float at, float flr) {
        r.walls |= (uint8_t)(1 << wall);
        const bool xWall = wall < 2;
        const float sign = (wall & 1) ? -1.0f : 1.0f;
        const float wallPos = xWall ? r.c.x + sign * r.hx : r.c.z + sign * r.hz;
        const float lim = (xWall ? r.hz : r.hx) - 0.8f;
        const float lat0 = floorf((std::clamp(at, (xWall ? r.c.z : r.c.x) - lim, (xWall ? r.c.z : r.c.x) + lim) - 0.5f) / kCellSize + 0.5f) * kCellSize; // the door's low edge, on a cell
        const float mid = wallPos + sign * (kStub - 0.3f) * 0.5f, depth = (kStub + 0.3f) * 0.5f;
        if (xWall) box({ mid, flr + 1.0f, lat0 + 0.5f }, { depth, 1.0f, 0.5f });
        else box({ lat0 + 0.5f, flr + 1.0f, mid }, { 0.5f, 1.0f, depth });
        // The door: two gates, one over the other, in the wall's plane.
        const uint8_t orient = xWall ? 0 : (uint8_t)RotateOrientation(0, 1);
        const Int3 lo = xWall ? cellOf(wallPos, flr + 0.1f, lat0 + 0.01f) : cellOf(lat0 + 0.01f, flr + 0.1f, wallPos);
        for (int k = 0; k < 2; ++k) { doorGates.push_back({ (int)(&r - rooms.data()), parts.size() }); placeAt(PartType::Gate, orient, { lo.x, lo.y + 2 * k, lo.z }, 0, ""); }
        ++lastDungeon.doors;
        const float out = wallPos + sign * kStub;
        return xWall ? Vector3{ out, flr, lat0 + 0.5f } : Vector3{ lat0 + 0.5f, flr, out };
    };
    // The ramp: from just outside the ruin (+x), 0.5 m forward and 0.35 m down a step (35 deg), 2.4 m of headroom.
    lastDungeon = DungeonPlan{};
    // The theme (#1641): 0 crypt, 1 colony bunker; picks the room templates and the lining.
    lastDungeon.theme = Unit(h) < 0.5f ? 0 : 1;
    if (const char* t = getenv("RAYLIBGAME_DUNGEON_THEME")) lastDungeon.theme = atoi(t) == 1 ? 1 : 0; // (tests, pictures)
    // A room's size from a data template of this theme (weighted by Set::weight), else one of kTemplates. One Unit(h) either way.
    std::vector<int> themed;
    for (int i = 0; i < (int)roomSets.size(); ++i)
        if (roomSets[i].theme == "any" || roomSets[i].theme == (lastDungeon.theme == 0 ? "crypt" : "bunker")) themed.push_back(i);
    auto pickSize = [&](int& tmpl) {
        const float u = Unit(h);
        tmpl = -1;
        if (themed.empty()) return kTemplates[(int)(u * kTemplateCount) % kTemplateCount];
        float total = 0.0f;
        for (int i : themed) total += std::max(0.0f, roomSets[i].weight);
        float at = u * total;
        tmpl = themed.back();
        for (int i : themed) { at -= std::max(0.0f, roomSets[i].weight); if (at < 0.0f) { tmpl = i; break; } }
        return Vector2{ roomSets[tmpl].room.x * kCellSize * 0.5f, roomSets[tmpl].room.z * kCellSize * 0.5f };
    };
    const float x0 = ruinHalfX + 2.0f;
    const int steps = (int)ceilf(kDepth / kStepDown);
    for (int i = 0; i <= steps; ++i) {
        const float y = floorY - kStepDown * i;
        box({ x0 + kStepRun * i, y + 1.2f, 0.0f }, { 0.4f, 1.2f, kCorrHalfW });
        if (i > 1 && i < steps - 1 && i % 4 == 0) lastDungeon.rampPoints.push_back({ x0 + kStepRun * i, y + 1.0f, 0.0f });
    }
    float flr = snap(floorY - kStepDown * steps);
    Vector3 foot = { x0 + kStepRun * steps, flr, 0.0f }; // where this floor's first room starts
    Vector3 footDir = { 1, 0, 0 };
    std::vector<std::pair<int, int>> links;
    const int floors = 2 + (Unit(h) < 0.4f ? 1 : 0);
    int floorsBuilt = 0;
    // (#1859 L18) The stairwell just cut down to this floor, undone if the floor's first room does not fit (it led nowhere).
    struct StairMark { bool on = false; size_t cuts = 0, cutBoxes = 0, parts = 0, points = 0; int wall = 0; } stairMark;
    for (int fl = 0; fl < floors; ++fl) {
        const size_t first = rooms.size();
        // The first room at the foot of the ramp or stairs, along their direction.
        {
            int tm = -1;
            const Vector2 t = pickSize(tm);
            const float reach = fabsf(footDir.x) > 0.5f ? t.x : t.y;
            Room r{ Vector3Add(foot, Vector3Scale(footDir, reach)), t.x, t.y, (int)(Unit(h) * 4.0f) & 3, fl };
            if (tm >= 0) r.shape = 0; // a template room is plain: its props are the furnishing
            r.tmpl = tm;
            r.c.y = flr;
            if (!covered(r, flr)) { // the ground falls away here: no (deeper) floor, and no stairs down to it
                if (stairMark.on) {
                    cuts.resize(stairMark.cuts); cutBoxes.resize(stairMark.cutBoxes); parts.resize(stairMark.parts);
                    lastDungeon.stairPoints.resize(stairMark.points);
                    rooms.back().walls &= (uint8_t)~(1 << stairMark.wall);
                }
                break;
            }
            rooms.push_back(r);
        }
        stairMark.on = false;
        const int n = 2 + (int)(Unit(h) * 3.0f) % 3;
        for (int tries = 0; (int)(rooms.size() - first) < n && tries < 60; ++tries) {
            const size_t fi = first + (size_t)(Unit(h) * (rooms.size() - first)) % (rooms.size() - first);
            int tm = -1;
            const Vector2 t = pickSize(tm);
            const int wall = (int)(Unit(h) * 4.0f) & 3;
            if (rooms[fi].walls & (1 << wall)) continue;
            const Room& from = rooms[fi];
            // Off one of its walls: square out, shifted sideways a little (the corridor turns once).
            const float gap = 4.0f + Unit(h) * 5.0f, side = (Unit(h) - 0.5f) * 6.0f, sign = (wall & 1) ? -1.0f : 1.0f;
            Vector3 c = from.c;
            if (wall < 2) { c.x += sign * (from.hx + gap + t.x); c.z += side; } else { c.z += sign * (from.hz + gap + t.y); c.x += side; }
            Room r{ c, t.x, t.y, (int)(Unit(h) * 4.0f) & 3, fl };
            if (tm >= 0) r.shape = 0;
            r.tmpl = tm;
            bool clear = fl > 0 || fabsf(r.c.x) > ruinHalfX + 4.0f + r.hx || fabsf(r.c.z) > ruinHalfX + 4.0f + r.hz; // not under the ruin (or its ramp's top)
            for (size_t k = first; k < rooms.size(); ++k) { const Room& o = rooms[k]; clear = clear && (fabsf(o.c.x - r.c.x) > o.hx + r.hx + 3.0f || fabsf(o.c.z - r.c.z) > o.hz + r.hz + 3.0f); }
            if (fl == 0) clear = clear && (fabsf(r.c.z) > r.hz + 2.0f || r.c.x - r.hx > foot.x + 1.0f || r.c.x + r.hx < x0 - 1.0f); // off the ramp
            if (!clear || !covered(r, flr) || cover({ 0.5f * (from.c.x + r.c.x), flr + kCorrH, 0.5f * (from.c.z + r.c.z) }) < kCover) continue;
            // The corridor: out of a doorway in `from`, into one in `r` (the wall facing back), boxes every 0.6 m between.
            const int back = wall ^ 1;
            const size_t ri = rooms.size();
            rooms.push_back(r);
            const Vector3 a = doorway(rooms[fi], wall, wall < 2 ? r.c.z : r.c.x, flr);
            linkGate.push_back(doorGates.size()); // (#1641 slice 2c) the child side's two gates go down next
            const Vector3 b = doorway(rooms[ri], back, wall < 2 ? rooms[fi].c.z : rooms[fi].c.x, flr);
            const float len = Vector2Length({ b.x - a.x, b.z - a.z });
            for (float s = 0.0f; s <= len + 0.01f; s += 0.6f) { const float k = len > 0.0f ? s / len : 0.0f; box({ a.x + (b.x - a.x) * k, flr + kCorrH * 0.5f, a.z + (b.z - a.z) * k }, { kCorrHalfW, kCorrH * 0.5f, kCorrHalfW }); }
            const Vector3 m = { 0.5f * (a.x + b.x), flr + 1.0f, 0.5f * (a.z + b.z) };
            lastDungeon.corridorMids.push_back(m);
            links.push_back({ (int)fi, (int)ri });
            // A pressure plate in the middle of some corridors: a falling block or darts.
            if (len > 2.5f && Unit(h) < 0.45f) {
                const uint8_t kind = Unit(h) < 0.55f ? 0 : 1;
                placeAt(PartType::PressurePlate, 0, cellOf(m.x, flr + 0.1f, m.z), kind, "");
                ++lastDungeon.plates; lastDungeon.darts += kind;
            }
        }
        if (rooms.size() - first < 2 && fl == 0) { lastDungeon = DungeonPlan{}; return; } // too little room under good cover
        ++floorsBuilt;
        lastDungeon.deepest = flr;
        if (fl + 1 == floors || rooms.size() - first < 2) break; // (a lone room deeper down: the stairs end in it)
        // Stairs down from a wall of this floor's last room without a door, 10 m to the next floor.
        bool stairs = false;
        for (int k = 0; k < 4 && !stairs; ++k) {
            Room& r = rooms.back();
            if (r.walls & (1 << k)) continue;
            const float sign = (k & 1) ? -1.0f : 1.0f;
            const Vector3 dir = k < 2 ? Vector3{ sign, 0, 0 } : Vector3{ 0, 0, sign };
            const Vector3 start = { r.c.x + dir.x * r.hx, flr, r.c.z + dir.z * r.hz };
            const int n2 = (int)ceilf(kFloorGap / kStepDown);
            // The stairwell's first 4 m (above the room floors under it) must miss this floor's rooms.
            bool clear = true;
            for (size_t q = first; q + 1 < rooms.size(); ++q) {
                const Room& o = rooms[q];
                const Vector3 e = Vector3Add(start, Vector3Scale(dir, 4.0f));
                const float lox = std::min(start.x, e.x) - kCorrHalfW, hix = std::max(start.x, e.x) + kCorrHalfW, loz = std::min(start.z, e.z) - kCorrHalfW, hiz = std::max(start.z, e.z) + kCorrHalfW;
                clear = clear && (hix < o.c.x - o.hx - 1.0f || lox > o.c.x + o.hx + 1.0f || hiz < o.c.z - o.hz - 1.0f || loz > o.c.z + o.hz + 1.0f);
            }
            const Vector3 end = Vector3Add(start, Vector3Scale(dir, kStepRun * n2));
            if (!clear || cover({ end.x, flr - kFloorGap + kCorrH, end.z }) < kCover) continue;
            stairMark = { true, cuts.size(), cutBoxes.size(), parts.size(), lastDungeon.stairPoints.size(), k };
            r.walls |= (uint8_t)(1 << k);
            for (int i = 0; i <= n2; ++i) {
                const Vector3 p = Vector3Add(start, Vector3Scale(dir, kStepRun * i + 0.25f));
                const float y = flr - kStepDown * i;
                box({ p.x, y + 1.2f, p.z }, k < 2 ? Vector3{ 0.4f, 1.2f, kCorrHalfW } : Vector3{ kCorrHalfW, 1.2f, 0.4f });
                if (i > 1 && i < n2 - 1 && i % 5 == 0) lastDungeon.stairPoints.push_back({ p.x, y + 1.0f, p.z });
            }
            { // a torch on the 10th step (3.5 m down: a whole number of cells), at the stairwell's side
                const Vector3 p = Vector3Add(start, Vector3Scale(dir, kStepRun * 10 + 0.25f));
                parts.push_back({ Part{ PartType::Torch, cellOf(p.x - dir.z * 0.5f, flr - 10 * kStepDown + 0.1f, p.z + dir.x * 0.5f), 0, 0 }, "" });
            }
            foot = end; footDir = dir;
            flr = snap(flr - kStepDown * n2);
            stairs = true;
        }
        if (!stairs) break;
    }
    if (floorsBuilt == 0) { lastDungeon = DungeonPlan{}; return; }
    lastDungeon.rooms = (int)rooms.size(); lastDungeon.floors = floorsBuilt;
    lastDungeon.entrance = { x0, floorY, 0.0f }; lastDungeon.floorY = rooms[0].c.y; lastDungeon.links = links;
    lastDungeon.firstHalf = { rooms[0].hx, 0.0f, rooms[0].hz };
    // The vault (#1641 slice 2b): the deepest room's own doorway is locked (its two gates, material 1: solid until a dungeon_key
    // opens them). A lone deepest room reached by stairs alone has no doorway: no vault then. The key room: see keyHere below.
    const int deepestRoom = (int)rooms.size() - 1;
    for (const auto& [ri, pi] : doorGates)
        if (ri == deepestRoom) { parts[pi].first.material = 1; ++lastDungeon.lockedGates; }
    int keyRoom = lastDungeon.lockedGates > 0 ? 0 : -1; // the last room of the floor above the deepest's (room 0 on one floor)
    if (lastDungeon.lockedGates > 0 && rooms.back().floor > 0)
        for (int k = deepestRoom - 1; k >= 0; --k) if (rooms[k].floor == rooms.back().floor - 1) { keyRoom = k; break; }
    // A portcullis on a side branch (#1641 slice 2c, seeded on its own stream): one link's child-side doorway gets portcullis gates
    // (material 2), a lever stands in a room on the entrance's side. Only a link whose far side (the child's rooms, and the floors
    // below it by the stairs) holds neither the vault nor the key chest: the portcullis never blocks the way to either.
    int leverRoom = -1, leverWall = 0;
    lastDungeon.roomFloor.clear();
    for (const Room& r : rooms) lastDungeon.roomFloor.push_back(r.floor);
    lastDungeon.vaultRoom = lastDungeon.lockedGates > 0 ? deepestRoom : -1;
    lastDungeon.keyRoomIdx = keyRoom;
    if (lastDungeon.lockedGates > 0 && !links.empty() && linkGate.size() == links.size()) {
        uint32_t hp = Hash((uint64_t)seed * 0x9e3779b97f4a7c15ull ^ 0x90c7c1ull);
        const size_t nl = links.size(), from = (size_t)(Unit(hp) * nl) % nl;
        const int nr = (int)rooms.size();
        std::vector<std::pair<int, int>> stairEdges; // a floor's last room to the next floor's first
        for (int r = 0; r + 1 < nr; ++r) if (rooms[r + 1].floor != rooms[r].floor) stairEdges.push_back({ r, r + 1 });
        for (size_t a = 0; a < nl && leverRoom < 0; ++a) {
            const size_t li = (from + a) % nl;
            if (linkGate[li] + 1 >= doorGates.size()) continue;
            std::vector<char> beyond(nr, 0);
            beyond[links[li].second] = 1;
            for (bool grew = true; grew;) { // the rooms past the doorway: across the other links and the stairs
                grew = false;
                auto spread = [&](int u, int v) { if (beyond[u] != beyond[v]) { beyond[u] = beyond[v] = 1; grew = true; } };
                for (size_t k = 0; k < nl; ++k) if (k != li) spread(links[k].first, links[k].second);
                for (const auto& e : stairEdges) spread(e.first, e.second);
            }
            if (beyond[deepestRoom] || beyond[keyRoom]) continue;
            // The lever's room: on this side, a wall free of doors; another than the portcullis's own room when there is one.
            int best = -1;
            const int off = (int)(Unit(hp) * nr) % nr;
            for (int pass = 0; pass < 2 && best < 0; ++pass)
                for (int k = 0; k < nr && best < 0; ++k) {
                    const int rk = (k + off) % nr;
                    if (beyond[rk] || rk == deepestRoom || (rooms[rk].walls & 15) == 15) continue;
                    if (pass == 0 && rk == links[li].first) continue;
                    best = rk;
                }
            if (best < 0) continue;
            leverRoom = best;
            const int w0 = (int)(Unit(hp) * 4.0f) & 3;
            for (int k = 0; k < 4; ++k) if (!(rooms[leverRoom].walls & (1 << ((w0 + k) & 3)))) { leverWall = (w0 + k) & 3; break; }
            lastDungeon.portLink = (int)li;
            for (int k = 0; k < 2; ++k) { parts[doorGates[linkGate[li] + k].second].first.material = 2; ++lastDungeon.portcullisGates; }
        }
    }
    lastDungeon.leverRoom = leverRoom;
    // The rooms: carved by shape, a torch each, chests and gas.
    for (size_t i = 0; i < rooms.size(); ++i) {
        const Room& r = rooms[i];
        const float rf = r.c.y;
        box({ r.c.x, rf + kRoomH * 0.5f, r.c.z }, { r.hx, kRoomH * 0.5f, r.hz });
        lastDungeon.shapes |= 1 << r.shape;
        if (r.shape == 1 && r.hx >= 2.5f && r.hz >= 2.5f) { // a pillared hall: four stone pillars, floor to ceiling
            for (int k = 0; k < 4; ++k) {
                const float px = r.c.x + (k & 1 ? 0.5f : -0.5f) * r.hx, pz = r.c.z + (k & 2 ? 0.5f : -0.5f) * r.hz;
                const Int3 c = cellOf(px, rf + 0.1f, pz);
                for (int y = 0; y < (int)(kRoomH / kCellSize); ++y) parts.push_back({ Part{ PartType::Cube, { c.x, c.y + y, c.z }, 0, (uint8_t)stoneMat }, "" });
            }
        } else if (r.shape == 2) { // vaulted: the middle 1.5 m higher
            box({ r.c.x, rf + kRoomH + 0.75f, r.c.z }, { r.hx * 0.6f, 0.75f, r.hz * 0.6f });
        } else if (r.shape == 3) { // a crypt: an alcove 1 m deep in each wall, off its middle (doors take the middle)
            for (int k = 0; k < 4; ++k) {
                const float s = (k & 1) ? -1.0f : 1.0f;
                if (k < 2) box({ r.c.x + s * (r.hx + 0.5f), rf + 1.0f, r.c.z - 0.5f * r.hz }, { 0.5f, 1.0f, 0.6f });
                else box({ r.c.x + 0.5f * r.hx, rf + 1.0f, r.c.z + s * (r.hz + 0.5f) }, { 0.6f, 1.0f, 0.5f });
            }
        }
        lastDungeon.roomCentres.push_back({ r.c.x, rf + 1.0f, r.c.z });
        if (body.trees) body.trees->addClearing(plot.toBody({ r.c.x, rf + kRoomH, r.c.z }), std::max(r.hx, r.hz) + 2.0f); // (roots)
        // A torch in a corner (light: rooms 8 m down are black), and a chest against the far wall now and then: always in
        // a floor's last room, of rare loot in the deepest.
        const size_t roomPartsFrom = parts.size(); // the torch, chest and vent go first: template props never take their cells
        parts.push_back({ Part{ PartType::Torch, cellOf(r.c.x + r.hx - 0.4f, rf + 0.1f, r.c.z + r.hz - 0.4f), 0, 0 }, "" });
        const bool deepest = i + 1 == rooms.size(), lastOfFloor = deepest || rooms[i + 1].floor != r.floor;
        // The vault key (#1641): in the last chest of the floor above the deepest room's, or the first room's chest on a one-floor
        // dungeon (always there then). Its table is ruin_common's items plus the key.
        const bool keyHere = (int)i == keyRoom;
        if (keyHere || lastOfFloor || Unit(h) < 0.4f)
            parts.push_back({ Part{ PartType::Chest, cellOf(r.c.x - r.hx + 0.6f, rf + 0.1f, r.c.z - 0.5f), 0, 0 }, keyHere ? "dungeon_key" : deepest ? "dungeon_rare" : lastOfFloor ? "ruin_rare" : "ruin_common" });
        lastDungeon.keyChests += keyHere;
        // Gas in some rooms past the first (more of them deeper); never the deepest, its chest is reward enough.
        if (i > 0 && !deepest && Unit(h) < (r.floor == 0 ? 0.2f : 0.35f)) {
            parts.push_back({ Part{ PartType::GasVent, cellOf(r.c.x + 0.25f, rf + 0.1f, r.c.z + 0.25f), 0, 0 }, "" });
            ++lastDungeon.vents;
        }
        if ((int)i == leverRoom) { // (#1641 slice 2c) the portcullis's lever: a floor lever a cell off a wall without a door, a metre off the middle
            const bool xWall = leverWall < 2;
            const float sign = (leverWall & 1) ? -1.0f : 1.0f;
            const float depthAt = (xWall ? r.c.x + sign * r.hx : r.c.z + sign * r.hz) - sign * 0.3f;
            const float latAt = (xWall ? r.c.z : r.c.x) + (leverWall == 1 ? 1.0f : -1.0f);
            parts.push_back({ Part{ PartType::Lever, xWall ? cellOf(depthAt, rf + 0.1f, latAt) : cellOf(latAt, rf + 0.1f, depthAt), 0, 0 }, "" });
            ++lastDungeon.levers;
        }
        if (r.tmpl >= 0) { // (#1641) a data template's props, from the room's low corner; none within 2 cells of a wall with a door
            const Set& T = roomSets[r.tmpl];
            const Int3 base = cellOf(r.c.x - r.hx, rf + 0.01f, r.c.z - r.hz);
            std::vector<std::pair<Int3, CellShape>> fp;
            std::unordered_set<Int3> taken; // the cells of this room's torch, chest and vent
            for (size_t k = roomPartsFrom; k < parts.size(); ++k) { Plot::Footprint(parts[k].first, fp); for (const auto& c : fp) taken.insert(c.first); }
            ++lastDungeon.templateRooms;
            for (const Part& tp : T.parts) {
                Part p = tp;
                p.origin = { base.x + tp.origin.x, base.y + tp.origin.y, base.z + tp.origin.z };
                bool tooClose = false;
                Plot::Footprint(tp, fp);
                for (const auto& c : fp) {
                    const int cx = c.first.x, cz = c.first.z; // (footprint cells include the part's origin: the template's frame)
                    if ((r.walls & 1) && cx >= T.room.x - 2) tooClose = true;
                    if ((r.walls & 2) && cx < 2) tooClose = true;
                    if ((r.walls & 4) && cz >= T.room.z - 2) tooClose = true;
                    if ((r.walls & 8) && cz < 2) tooClose = true;
                }
                Plot::Footprint(p, fp);
                for (const auto& c : fp) if (taken.count(c.first)) tooClose = true;
                if (tooClose) continue;
                std::string table;
                for (const auto& [at, tbl] : T.breakLoot) if (at == tp.origin && lootTables.count(tbl)) table = "break:" + tbl; // an urn or crate (#1641 slice 2c)
                parts.push_back({ p, table });
                ++lastDungeon.templateParts;
                lastDungeon.breakProps += !table.empty();
            }
        }
    }
    // A secret side room (#1641 slice 2b): in one room that is neither the first nor the deepest (seeded), a 2 x 2 x 2.5 m
    // room behind a wall without a door, 1 m of lining between. There is no doorway: the lining blocks in that wall stay (no
    // decay) in another material than the room's, and the player breaks through. Its cut is not in cutBoxes, or the lining's
    // skip rule would open that wall. A chest of ruin_rare loot waits inside.
    struct Secret { bool on = false; int wall = 0; float rf = 0.0f, wallPos = 0.0f, latLow = 0.0f; } sec;
    if (rooms.size() >= 3) {
        uint32_t hs = Hash((uint64_t)seed * 0x9e3779b97f4a7c15ull ^ 0x5ec2e7ull); // its own stream: the rest of the plan is unchanged
        const size_t nCand = rooms.size() - 2; // rooms 1 .. size-2
        const size_t from = (size_t)(Unit(hs) * nCand) % nCand;
        const int wFrom = (int)(Unit(hs) * 4.0f) & 3;
        for (size_t a = 0; a < nCand && !sec.on; ++a) {
            const Room& r = rooms[1 + (from + a) % nCand];
            for (int w4 = 0; w4 < 4 && !sec.on; ++w4) {
                const int wall = (wFrom + w4) & 3;
                if (r.walls & (1 << wall)) continue; // a door or the stairs
                const bool xWall = wall < 2;
                const float sign = (wall & 1) ? -1.0f : 1.0f, span = xWall ? r.hz : r.hx;
                const float wallPos = xWall ? r.c.x + sign * r.hx : r.c.z + sign * r.hz;
                const float latLow = (xWall ? r.c.z : r.c.x) - span + floorf(span - 1.0f); // two lining blocks wide, on the lining's grid
                const float latC = latLow + 1.0f, depthC = wallPos + sign * 2.0f, rf = r.c.y;
                const Vector3 c = xWall ? Vector3{ depthC, rf + 1.25f, latC } : Vector3{ latC, rf + 1.25f, depthC };
                bool clear = cover({ c.x, rf + kRoomH + 0.5f, c.z }) >= kCover;
                for (const auto& [cc, hf] : cutBoxes) // 1 m of rock all round (the lining's thickness)
                    if (fabsf(cc.x - c.x) < hf.x + 2.0f - 0.01f && fabsf(cc.y - c.y) < hf.y + 2.25f - 0.01f && fabsf(cc.z - c.z) < hf.z + 2.0f - 0.01f) clear = false;
                if (!clear) continue;
                box(c, { 1.0f, 1.25f, 1.0f });
                cutBoxes.pop_back();
                const Int3 chestLo = cellOf(c.x - 0.5f, rf + 0.1f, c.z - 0.5f);
                placeAt(PartType::Chest, 0, chestLo, 0, "ruin_rare");
                sec = { true, wall, rf, wallPos, latLow };
                lastDungeon.secretRooms = 1;
                lastDungeon.secretCentre = { c.x, rf + 1.0f, c.z };
            }
        }
    }
    // (#1641 slice 1, the user: "just rooms carved out of the stone") A built lining, by theme: each room walled, floored and
    // roofed with 1 m blocks just outside its cut - a crypt of the biome's stone brick, marble underfoot and plank beams over,
    // or a colony bunker of iron plate under white plaster. A block that would stand in another cut (a doorway, a corridor,
    // the stairs, a vault, an alcove) is left out, so every way through stays open; about a fifth are missing (decay), so
    // the rock shows through. Placed in the rock, a block shows its face to the room only.
    {
        const bool crypt = lastDungeon.theme == 0;
        const uint8_t wallM = crypt ? (uint8_t)stoneMat : (uint8_t)std::max(0, BuildMaterialForItem("iron_plate"));
        const uint8_t floorM = (uint8_t)std::max(0, BuildMaterialForItem(crypt ? "marble_brick" : "iron_plate"));
        const uint8_t roofM = (uint8_t)std::max(0, BuildMaterialForItem(crypt ? "oak_planks" : "white_plaster"));
        auto inCut = [&](Vector3 p) {
            for (const auto& [c, hf] : cutBoxes)
                if (fabsf(p.x - c.x) < hf.x && fabsf(p.y - c.y) < hf.y && fabsf(p.z - c.z) < hf.z) return true;
            return false;
        };
        std::unordered_set<Int3> secretLo; // the side room's wall blocks (below)
        auto lay = [&](float x, float y, float z, uint8_t m) { // a 1 m block whose low corner is near (x, y, z), off any cut
            const Int3 lo = cellOf(x, y, z);
            const Vector3 mid = { (lo.x + 1) * kCellSize, (lo.y + 1) * kCellSize, (lo.z + 1) * kCellSize };
            bool open = false;
            for (int k = 0; k < 8 && !open; ++k) open = inCut({ mid.x + (k & 1 ? 0.25f : -0.25f), mid.y + (k & 2 ? 0.25f : -0.25f), mid.z + (k & 4 ? 0.25f : -0.25f) });
            if (secretLo.count(lo)) return; // the hidden wall's blocks are already down
            if (open || Unit(h) < 0.2f) return;
            parts.push_back({ Part{ PartType::Block, lo, 0, m }, "" });
            ++lastDungeon.lining;
        };
        if (sec.on) { // the side room's wall: 2 blocks wide, 3 high, whole (no decay), of a different stone than the lining
            const int alt = std::max(0, BuildMaterialForItem(crypt ? "limestone_brick" : "white_plaster"));
            const uint8_t m = alt == (int)wallM ? (uint8_t)std::max(0, BuildMaterialForItem("white_plaster")) : (uint8_t)alt; // (a limestone biome's own brick)
            const bool xWall = sec.wall < 2;
            const float sign = (sec.wall & 1) ? -1.0f : 1.0f, lowPos = sign > 0.0f ? sec.wallPos : sec.wallPos - 1.0f;
            for (int row = 0; row < 3; ++row)
                for (int k = 0; k < 2; ++k) {
                    const float lat = sec.latLow + (float)k, y = sec.rf + (float)row;
                    const Int3 lo = xWall ? cellOf(lowPos, y, lat) : cellOf(lat, y, lowPos);
                    secretLo.insert(lo);
                    parts.push_back({ Part{ PartType::Block, lo, 0, m }, "" });
                }
            lastDungeon.secretWallMat = m;
            lastDungeon.secretWall = xWall ? Vector3{ sec.wallPos + sign * 0.5f, sec.rf + 0.5f, sec.latLow + 1.0f - 0.25f } : Vector3{ sec.latLow + 1.0f - 0.25f, sec.rf + 0.5f, sec.wallPos + sign * 0.5f };
        }
        for (const Room& r : rooms) {
            const float rf = r.c.y, x0 = r.c.x - r.hx, x1 = r.c.x + r.hx, z0 = r.c.z - r.hz, z1 = r.c.z + r.hz;
            for (float x = x0; x < x1 - 0.01f; x += 1.0f)
                for (float z = z0; z < z1 - 0.01f; z += 1.0f) { lay(x, rf - 1.0f, z, floorM); lay(x, rf + kRoomH, z, roofM); }
            for (float y = rf; y < rf + kRoomH - 0.01f; y += 1.0f) {
                for (float x = x0 - 1.0f; x < x1 + 0.99f; x += 1.0f) { lay(x, y, z0 - 1.0f, wallM); lay(x, y, z1, wallM); }
                for (float z = z0; z < z1 - 0.01f; z += 1.0f) { lay(x0 - 1.0f, y, z, wallM); lay(x1, y, z, wallM); }
            }
        }
    }
    job.edits.insert(job.edits.end(), cuts.begin(), cuts.end());
    job.parts.insert(job.parts.end(), parts.begin(), parts.end());
}

// (#3861) A site is not built into a claim over its ground, parts, belts or microblocks within 40 m, or ground dug or
// filled within its reach (its footprint and the 8 m a building's ground is cut back).
float SiteHalf(const Set& S) { return 0.5f * kCellSize * std::max(S.size.x, S.size.z); }
// (#5698) A joined player has the claims as the map's list (NetMsg 41), not as claims.
bool Claimed(const std::string& body, Vector3 local) {
    if (Claims_At(body, local)) return true;
    if (Net_IsAuthority()) return false;
    for (const ClaimView& v : Claims_Mirror()) {
        Claim c; c.centre = v.centre; c.radius = v.radius;
        if (v.body == body && Claims_Contains(c, local)) return true;
    }
    return false;
}
// The claim or build in the way, nullptr: none. playersOnly: generated plots don't count (the gate and rift ends).
const char* SiteHeld(Planetoid& body, Vector3 ground, const Set& S, bool playersOnly) {
    const float half = SiteHalf(S);
    Vector3 t1, t2; TangentAxes(Vector3Normalize(ground), t1, t2);
    for (int k = 0; k < 5; ++k) { // the middle and four corners
        const float u = k == 0 ? 0.0f : (k & 1 ? half : -half), v = k == 0 ? 0.0f : (k < 3 ? half : -half);
        if (Claimed(body.name, Vector3Add(ground, Vector3Add(Vector3Scale(t1, u), Vector3Scale(t2, v))))) return "a claim";
    }
    if (!body.plots) return nullptr;
    for (const auto& p : body.plots->plots) {
        if (playersOnly && p->founded == 0) continue; // (#5422)
        if ((!p->belts.empty() || !p->micro.empty()) && Vector3Distance(p->toBody({ 0, 0, 0 }), ground) < 40.0f) return "a build nearby";
        const Int3 c = p->cellAt(p->toPlot(ground));
        for (const auto& kv : p->cells)
            if ((float)std::max({ abs(kv.first.x - c.x), abs(kv.first.y - c.y), abs(kv.first.z - c.z) }) * kCellSize < 40.0f) return "a build nearby";
    }
    return nullptr;
}
// Terrain edits don't record who made them: a player's digging, a crater and a seep's basin look alike.
bool GroundChanged(const Planetoid& body, Vector3 ground, const Set& S) {
    if (!body.edits) return false;
    float reach = SiteHalf(S) * 1.415f + 8.0f;
    for (const auto& c : S.carves) reach = std::max(reach, Vector3Length(c.first) * kCellSize + c.second);
    std::vector<std::pair<TerrainDeltas::Key, const DeltaChunk*>> near;
    body.edits->chunksIn(Vector3AddValue(ground, -reach), Vector3AddValue(ground, reach), near);
    for (const auto& [key, chunk] : near) {
        int cx, cy, cz;
        TerrainDeltas::Unpack(key, cx, cy, cz);
        for (int i = 0; i < DeltaChunk::kN; ++i) {
            if (!chunk->get(i)) continue;
            const Vector3 at = { (float)(cx * kDeltaChunk + i % kDeltaChunk), (float)(cy * kDeltaChunk + i / kDeltaChunk % kDeltaChunk), (float)(cz * kDeltaChunk + i / (kDeltaChunk * kDeltaChunk)) };
            if (Vector3Distance(Vector3Scale(at, kVoxelSize), ground) < reach) return true;
        }
    }
    return false;
}
// (#3861) The k-th place a held-off site tries: ring 1 + k / 8 of rings 40 m apart round the seed's place, 8 a ring.
constexpr int kMoveSpots = 50 * 8; // out to 2 km
Vector3 MoveSpot(Vector3 home, float radius, int k) {
    Vector3 t1, t2; TangentAxes(home, t1, t2);
    const float a = 40.0f * (1 + k / 8) / radius, b = (k % 8) * PI / 4.0f;
    return Vector3Normalize(Vector3Add(home, Vector3Scale(Vector3Add(Vector3Scale(t1, cosf(b)), Vector3Scale(t2, sinf(b))), a)));
}
// (#3861) The gate and the rift ends are one of a kind, so nothing in nature may hold them back: on changed ground they
// move to the first unchanged, free spot round the seed's place (a fixed order: up to 240 m, then on out to 2 km). A
// player's claim or build on the seed's place holds them there instead. false: held, or no spot (lastSkip says why, and
// the caller marks the map).
bool PlaceOnly(Planetoid& body, const PlanetField& pf, const Set& S, Site& site) {
    const Vector3 home = site.dir, ground = Vector3Scale(home, pf.radius + pf.elevation(home));
    if (const char* why = SiteHeld(body, ground, S, Net_IsAuthority())) { lastSkip = why; return false; } // (#5698) a joined player's plots carry no founding mark
    if (!GroundChanged(body, ground, S)) return true;
    for (int k = 0; k < kMoveSpots; ++k) {
        const Vector3 d = MoveSpot(home, pf.radius, k);
        const Vector3 at = Vector3Scale(d, pf.radius + pf.elevation(d));
        if (Wet(pf, d) || !SpotOk(pf, d, SiteSize(S), nullptr) || SiteHeld(body, at, S, true) || GroundChanged(body, at, S)) continue;
        site.dir = d;
        return true;
    }
    lastSkip = "dug or levelled ground";
    return false;
}

// (#3861) The map's marker on a held gate or rift end: placed once, gone when the place is free.
void MarkHeld(const std::string& body, const Set& S, uint64_t tile, Vector3 dir, bool held) {
    const std::string mark = S.name + (tile == kRiftTile + 1 ? " (second end)" : "") + ": something stands there";
    if (!held) { Nav_RemoveWaypoint(body, mark); blockedMarks.erase(body + mark); }
    else if (blockedMarks.insert(body + mark).second) { Nav_RemoveWaypoint(body, mark); Nav_AddWaypoint(body, dir, mark, false); }
}

// (#5698) The plot a gate or rift end was built on: its origin is exactly the ground at the seed's place or at one of the
// places it can move to. nullptr: none (not built, or its plot has not reached us).
const Plot* MovedSitePlot(const Planetoid& body, const PlanetField& pf, Vector3 home) {
    if (!body.plots) return nullptr;
    constexpr float kSame = 0.5f; // m: the places are 40 m apart
    for (const auto& p : body.plots->plots) {
        const Vector3 origin = p->origin.toFloat(), d = Vector3Normalize(origin);
        if (GroundDistance(d, home, pf.radius) > 40.0f * (kMoveSpots / 8) + 1.0f) continue;
        if (fabsf(Vector3Length(origin) - pf.radius - pf.elevation(d)) > kSame) continue; // (not on the ground: a dungeon, a build in the air)
        for (int k = -1; k < kMoveSpots; ++k)
            if (Vector3Distance(k < 0 ? home : MoveSpot(home, pf.radius, k), d) * pf.radius < kSame) return p.get();
    }
    return nullptr;
}

// (#5698) A joined player gets no structure state. Where the gate and the rift ends stand is read from the plots the
// host built (so every site query follows), and the marker for a held one from the same claims, plots and ground edits.
void MirrorUniqueSites(Planetoid& body, Vector3 me, bool onFoot) {
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf) return;
    const Vector3 start = StartOf(*pf, body.seed);
    for (const uint64_t tile : { kRiftTile, kRiftTile + 1, kGateTile }) {
        if (std::any_of(builtSites.begin(), builtSites.end(), [&](const BuiltSite& b) { return b.body == body.name && b.tile == tile; })) continue;
        Site site = SiteOf(*pf, tile, start, pf->radius, start, body.name); // not recorded: the seed's place
        if (!site.any) continue;
        const Set& S = sets[site.set];
        const Vector3 home = site.dir;
        if (const Plot* p = MovedSitePlot(body, *pf, home)) {
            builtSites.push_back({ body.name, tile, Vector3Normalize(p->origin.toFloat()), S.name, S.kind, false });
            MarkHeld(body.name, S, tile, home, false);
        } else if (onFoot && Vector3Distance(Vector3Scale(home, pf->radius + pf->elevation(home)), me) <= kBuildRange) {
            MarkHeld(body.name, S, tile, home, !PlaceOnly(body, *pf, S, site));
        }
    }
}

// The set a site builds from: its own, or for a pool set its plan built into `poolSet` (else the first literal set of the
// same kind; null: none). Pure in the field, the site and the set files.
const Set* SiteBuiltSet(const PlanetField& pf, const Site& site, float e, Set& poolSet) {
    const Set& S0 = sets[site.set];
    // (#3159) A pool set builds one plan: its .sp text, or the rule-written text when the site has no plan or the
    // folder is empty. The built set feeds the rest of this function unchanged; a plan that fails to build falls back
    // to the first literal set of the same kind.
    if (!S0.pool.empty()) {
        const int biome = (int)pf.biomeAt(site.dir, e);
        const int k = S0.pool == "ruin" ? 0 : 1;
        SpBuilt out;
        std::vector<SpIssue> issues;
        bool built;
        if (forcedBuilt != nullptr) { // (#3244 E15) the gallery's prebuilt v2 building, in place of a plan build
            out.parts = forcedBuilt->parts; out.loots = forcedBuilt->loots; out.size = forcedBuilt->size;
            out.bury = forcedBuilt->bury; out.guards = forcedBuilt->guards;
            out.mounds = forcedBuilt->mounds;
            out.floorMat = forcedBuilt->floorMat;
            out.culture = forcedBuilt->culture; out.sizeClass = forcedBuilt->sizeClass;
            built = true;
        } else {
            const SiteBrief brief = StructPlan_PlaceholderBrief(S0.kind, BiomeName((Biome)biome), site.seed);
            std::string text = (site.plan >= 0 && site.plan < (int)planTexts[k].size())
                ? planTexts[k][site.plan] : StructPlan_RuleWrite(brief, site.seed);
            built = StructPlan_Build(text, brief, site.seed, out, issues);
        }
        if (built && !out.parts.empty()) { // (#3244) no parts: the footprint maths below needs one, so fall back
            poolSet = S0;
            poolSet.decay = 0.0f; // BuildSite's decay step removes nothing: a plan's decay is applied inside StructPlan_Build (#3159)
            poolSet.parts = std::move(out.parts);
            for (const auto& t : out.loots) poolSet.loots.push_back({ { t.second.x, t.second.y, t.second.z }, t.first });
            poolSet.size = out.size;
            poolSet.bury = out.bury;
            poolSet.yOffset = 0; // StructPlan_BuildDetail's Normalise step already put the parts at a 0 corner
            poolSet.guards.clear();
            poolSet.mounds = out.mounds;
            poolSet.floorMat = out.floorMat;
            poolSet.culture = out.culture; poolSet.sizeClass = out.sizeClass;
            for (const auto& g : out.guards) poolSet.guards.push_back({ g.first, g.second });
            return &poolSet;
        }
        for (const Set& L : sets)
            if (L.kind == S0.kind && L.pool.empty()) return &L;
        return nullptr;
    }
    return &S0;
}

// (#3732) A pool building's yard, planned round its footprint (lo..hi: its turned cells, centred on the site); empty: none.
YardPlan SiteYard(const Set& S, Biome biome, const Site& site, Int3 lo, Int3 hi) {
    if (!Yards_Count()) Yards_Load();
    const YardSet* yard = S.pool.empty() ? nullptr : Yards_Find(YardName(S.pool, biome));
    if (!yard) return {};
    const Int3 a = TurnedCell(lo, 4 - (site.quarters & 3)), b = TurnedCell(hi, 4 - (site.quarters & 3)); // (the yard is planned unturned)
    return Yards_Plan(Yards_Fit(*yard, { std::min(a.x, b.x), 0, std::min(a.z, b.z) }, { std::max(a.x, b.x), 0, std::max(a.z, b.z) }), site.seed);
}

// The radius of a site's tree clearing: its set's, or (#3732) its yard's farthest planned cell, so no tree grows through
// the fence or garden. From the plan, not the parts put down (a rock or water leaves some out): a client and a loaded
// game derive it too (#5697).
float SiteClearRadius(const Set& S, Biome biome, const Site& site) {
    float reach = 0.5f * kCellSize * std::max(S.size.x, S.size.z) * 1.42f;
    if (S.pool.empty()) return reach + 2.0f;
    std::vector<std::pair<Int3, CellShape>> fp;
    Int3 mn{ 1 << 20, 0, 1 << 20 }, mx{ -(1 << 20), 0, -(1 << 20) };
    for (const Part& p : S.parts) { Footprint(Turned(p, site.quarters), fp); for (const auto& c : fp) { mn.x = std::min(mn.x, c.first.x); mn.z = std::min(mn.z, c.first.z); mx.x = std::max(mx.x, c.first.x); mx.z = std::max(mx.z, c.first.z); } }
    const Int3 shift{ -(mn.x + mx.x + 1) / 2, 0, -(mn.z + mx.z + 1) / 2 }; // (as BuildSite centres it)
    for (const Part& p : SiteYard(S, biome, site, { mn.x + shift.x, 0, mn.z + shift.z }, { mx.x + shift.x, 0, mx.z + shift.z }).parts) {
        Footprint(Turned(p, site.quarters), fp);
        for (const auto& c : fp)
            reach = std::max(reach, kCellSize * hypotf((float)std::max(std::abs(c.first.x), std::abs(c.first.x + 1)), (float)std::max(std::abs(c.first.z), std::abs(c.first.z + 1))));
    }
    return reach + 2.0f;
}

// The lowest ground at the site's centre and the corners of its footprint (`e`: at the centre): the structure stands on it.
float LowestGround(const PlanetField& pf, Vector3 dir, Int3 size, float e) {
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(dir, fabsf(dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, dir);
    const float half = 0.5f * kCellSize * std::max(size.x, size.z);
    float lo = e;
    for (int k = 0; k < 4; ++k) {
        const Vector3 d = Vector3Normalize(Vector3Add(dir, Vector3Add(Vector3Scale(t1, (k & 1 ? half : -half) / pf.radius), Vector3Scale(t2, (k & 2 ? half : -half) / pf.radius))));
        lo = std::min(lo, pf.elevation(d));
    }
    return lo;
}

// A set's parts turned for a site, and where its plot puts them: centred on the plot's origin, the floor on the ground
// `lo` (the lowest under the footprint; `e`: at the centre), then sunk `bury`. A part's cell is its origin plus `shift`.
struct SiteLayout { std::vector<Part> parts; Int3 mn{}, mx{}; int dyGround = 0, dy = 0; Int3 shift{}; };
SiteLayout LayOut(const Set& S, int quarters, float e, float lo) {
    SiteLayout L;
    for (const Part& p : S.parts) L.parts.push_back(Turned(p, quarters));
    std::vector<std::pair<Int3, CellShape>> fp;
    L.mn = { 1 << 20, 0, 1 << 20 }; L.mx = { -(1 << 20), 0, -(1 << 20) };
    for (const Part& p : L.parts) { Plot::Footprint(p, fp); for (auto& c : fp) { L.mn.x = std::min(L.mn.x, c.first.x); L.mn.z = std::min(L.mn.z, c.first.z); L.mx.x = std::max(L.mx.x, c.first.x); L.mx.z = std::max(L.mx.z, c.first.z); } }
    L.dyGround = (int)floorf((lo - e) / kCellSize) - (int)lroundf(S.bury / kCellSize);
    L.dy = L.dyGround + S.yOffset; // parts below the ground (wonders) keep their depth
    L.shift = { -(L.mn.x + L.mx.x + 1) / 2, L.dy, -(L.mn.z + L.mx.z + 1) / 2 };
    return L;
}

// Build one site (its tile id for the discovery record; world for its guards, null: none): -1 if the spot doesn't
// suit (water, too steep, someone's plot nearby), else the parts placed.
int BuildSite(Scene* world, Planetoid& body, const PlanetField& pf, uint64_t tile, const Site& site, bool force) {
    const Set& S0 = sets[site.set];
    const float e = pf.elevation(site.dir);
    if (e < 1.0f) { lastSkip = "the sea"; return -1; }
    if (pf.inlandWaterNear(site.dir, 0.0f)) {
        const float w = pf.waterElevation(site.dir);
        if (w != PlanetField::kNoWater && w > e - 0.5f) { lastSkip = "a river or lake"; return -1; }
    }
    Set poolSet;
    const Set* Sp = SiteBuiltSet(pf, site, e, poolSet);
    if (!Sp) { lastSkip = "the plan did not build"; return -1; }
    const Set& S = *Sp;
    const Vector3 ground = Vector3Scale(site.dir, pf.radius + e);
    // Steepness over the footprint's corners; the structure stands on the lowest of them.
    const float half = 0.5f * kCellSize * std::max(S.size.x, S.size.z);
    const float lo = LowestGround(pf, site.dir, S.size, e); // (the footprint's rise is SpotOk's)
    // (#3979) A ring site is not retested: RingSite chose it on the guessed footprint and the map points at it.
    const bool ringSite = tile >= kRingTile && tile < kPrecursorTile;
    if (const char* why = ""; !force && !ringSite && !SpotOk(pf, site.dir, S.size, &why, FootRuleFor(S).maxRise)) { lastSkip = why; return -1; }
    const bool only = tile == kGateTile || tile == kRiftTile || tile == kRiftTile + 1; // (#3861)
    const char* held = force ? nullptr : SiteHeld(body, ground, S, only);
    if (!held && !force && GroundChanged(body, ground, S)) held = "dug or levelled ground";
    if (held) { lastSkip = held; return -1; }
    if (!body.plots) body.plots = std::make_unique<PlotSet>();
    // (#3859) A rift end stands fallen (the posts' stumps) until repaired; players fill the rest of the arch on the plot
    // the fallen one made (its origin is the site's ground point). Forced (tests): whole.
    const bool rift = tile == kRiftTile || tile == kRiftTile + 1;
    const auto mended = repairedEnds.find(body.name); // find: operator[] would add an empty entry, and the save a line for it
    const bool fallen = rift && !force && (mended == repairedEnds.end() || !mended->second.count((int)(tile - kRiftTile)));
    // (#3859) "Built before" comes from the saved site list, not the plot: a plot with no parts left is not saved.
    const bool again = std::any_of(builtSites.begin(), builtSites.end(), [&](const BuiltSite& b) { return b.body == body.name && b.tile == tile; });
    Plot* plot = body.plots->plotFor(ground, 0.0f, true);
    if (plot) lastSitePlot = plot->id;
    if (!plot) return -1;
    const Biome biome = pf.biomeAt(site.dir, e);
    // Turned, centred on the site, its floor on the lowest corner's ground, then sunk `bury`.
    const SiteLayout layout = LayOut(S, site.quarters, e, lo);
    const std::vector<Part>& parts = layout.parts;
    const Int3 mn = layout.mn, mx = layout.mx;
    const int dyGround = layout.dyGround, dy = layout.dy;
    std::vector<std::pair<Int3, CellShape>> fp;
    // (#1778) The site's ground edits (carves, the pad, the interior, the doorways) go in as one snapshot: one at a time,
    // each copied the edit map and queued its remesh (a site took 410 ms on the sandbox).
    std::vector<TerrainEdit> siteEdits;
    std::vector<SiteCut> batter; // the hill cut back round a pool build: the yard stands on it
    std::vector<Part> floorParts; // (#3979) pool builds: the ground floor, in placed cells
    std::vector<SiteRect> insideRects; // pool builds: the inside, in the wall grid's frame
    static const bool footingsOff = getenv("RAYLIBGAME_STRUCTURE_FOOTINGS") && getenv("RAYLIBGAME_STRUCTURE_FOOTINGS")[0] == '0'; // (A/B captures)
    const bool footings = !noFootings && !footingsOff;
    // Wonders shape the ground first (#164): each carve turned with the site, from the site's centre at ground level.
    for (const auto& c : S.carves) {
        Vector3 o = c.first;
        for (int k = 0; k < (site.quarters & 3); ++k) o = { o.z, o.y, -o.x };
        TerrainEdit ce{};
        ce.center = plot->toBody({ o.x, o.y + dyGround * kCellSize, o.z });
        ce.radius = c.second;
        ce.carve = true;
        siteEdits.push_back(ce);
    }
    const Int3 shift = layout.shift;
    lastSiteFloorY = dy;
    // The ground pad (#164 design): over the footprint and a metre round it, ground more than 0.5 m above the floor is
    // cut away (up to 2 m: a structure on a slope stands in a level cut, not half inside the hill). Flat ground is left
    // alone (cutting down to the floor sank flat sites into a pit); the parts clear their own cells, and the ground under
    // them comes from their foundations. Wonders keep their shaped ground, buried sets the ground over their sunk base.
    if (S.carves.empty() && S.yOffset == 0 && S.plant < 0) { // (a giant keeps its ground: a cut under its root fells it)
        const float floorY = (float)(dyGround + (int)lroundf(S.bury / kCellSize)) * kCellSize; // the ground's floor, before burying
        const float x0 = (mn.x + shift.x) * kCellSize - 1.0f, x1 = (mx.x + 1 + shift.x) * kCellSize + 1.0f;
        const float z0 = (mn.z + shift.z) * kCellSize - 1.0f, z1 = (mx.z + 1 + shift.z) * kCellSize + 1.0f;
        TerrainEdit pad{};
        pad.carve = true; pad.box = true;
        pad.center = plot->toBody({ 0.5f * (x0 + x1), floorY + 1.25f, 0.5f * (z0 + z1) }); // floor + 0.5 .. floor + 2 m
        pad.half = { 0.5f * (x1 - x0), 0.75f, 0.5f * (z1 - z0) };
        pad.ax = plot->east; pad.ay = plot->up; pad.az = plot->north;
        pad.radius = Vector3Length(pad.half);
        if (S.pool.empty()) siteEdits.push_back(pad); // (pool builds: the batter below)
        // (#1637, the user: structures kept terrain inside their rooms) The pad stops 2 m up: on a slope the hill stood inside
        // taller rooms. The whole interior is air - the footprint inset a cell from its walls, from the floor row to the top -
        // and each doorway (a gap at the foot of a wall with wall beside it) is cut 2 m out, so the way in is open. The
        // outside may still meet the hill. Saved as edits like the pad, so the same every load.
        std::unordered_set<Int3> solidCell;
        for (const Part& p : parts) { Footprint(p, fp); for (auto& c : fp) solidCell.insert({ c.first.x, c.first.y, c.first.z }); }
        auto box = [&](float ax0, float ax1, float ay0, float ay1, float az0, float az1) {
            TerrainEdit cut{};
            cut.carve = true; cut.box = true;
            cut.center = plot->toBody({ 0.5f * (ax0 + ax1), 0.5f * (ay0 + ay1), 0.5f * (az0 + az1) });
            cut.half = { 0.5f * (ax1 - ax0), 0.5f * (ay1 - ay0), 0.5f * (az1 - az0) };
            cut.ax = plot->east; cut.ay = plot->up; cut.az = plot->north;
            cut.radius = Vector3Length(cut.half);
            siteEdits.push_back(cut);
        };
        const float cs = kCellSize, yb = (float)dy * cs, yt = (float)(dy + S.size.y) * cs;
        static const bool interiors = !(getenv("RAYLIBGAME_STRUCTURE_INTERIORS") && getenv("RAYLIBGAME_STRUCTURE_INTERIORS")[0] == '0'); // (A/B: 0 = the pad only)
        // (#3244 part 12) pool (v2) builds: the wall columns (foot rows) and the inside, as rectangles; the old box cut the whole bounding box (eaves, an L plan's empty corner) down to the floor: a moat
        const int gridW = mx.x - mn.x + 1, gridH = mx.z - mn.z + 1;
        std::vector<uint8_t> wallGrid;
        if (!S.pool.empty()) {
            wallGrid.assign((size_t)gridW * (size_t)gridH, 0);
            for (const Int3& c : solidCell) if (c.y == 0 || c.y == 1) wallGrid[(c.x - mn.x) + (c.z - mn.z) * gridW] = 1;
            insideRects = SiteInteriorRects(wallGrid, gridW, gridH);
        }
        if (interiors && S.floorMat >= 0) {
            floorParts = SiteFloorParts(insideRects, (uint8_t)S.floorMat);
            for (Part& p : floorParts) p.origin = { p.origin.x + mn.x + shift.x, p.origin.y + shift.y, p.origin.z + mn.z + shift.z };
        }
        if (interiors && S.pool.empty() && mx.x - mn.x >= 2 && mx.z - mn.z >= 2)
            box((mn.x + 1 + shift.x) * cs, (mx.x + shift.x) * cs, yb, yt, (mn.z + 1 + shift.z) * cs, (mx.z + shift.z) * cs);
        const float insideBase = floorParts.empty() ? yb : yb - cs; // (#3979) the floor's row is cut with the inside: no foundation carve per floor cell
        for (const SiteRect& r : insideRects)
            if (interiors) box((mn.x + r.x0 + shift.x) * cs, (mn.x + r.x1 + 1 + shift.x) * cs, insideBase, yt, (mn.z + r.z0 + shift.z) * cs, (mn.z + r.z1 + 1 + shift.z) * cs);
        // (#3244 part 12) pool builds: the hill over the floor is cut back as a batter (SiteBatterCuts) and turfed, in place of the pad's pit walls
        if (!S.pool.empty() && !wallGrid.empty()) {
            const int margin = 16, step = 4; // cells: 8 m round the walls; the ground sampled every 2 m
            const int gw = (gridW + 2 * margin) / step + 2, gh = (gridH + 2 * margin) / step + 2;
            std::vector<float> gnd((size_t)gw * (size_t)gh);
            for (int j = 0; j < gh; ++j)
                for (int i = 0; i < gw; ++i) {
                    const Vector3 P = plot->toBody({ (mn.x - margin + i * step + shift.x + 0.5f) * cs, floorY, (mn.z - margin + j * step + shift.z + 0.5f) * cs });
                    gnd[(size_t)i + (size_t)j * gw] = pf.radius + pf.elevation(Vector3Normalize(P)) - Vector3Length(P);
                }
            auto groundAt = [&](int x, int z) { // bilinear in the 2 m samples
                const float fx = (float)(x + margin) / step, fz = (float)(z + margin) / step;
                const int i = std::clamp((int)fx, 0, gw - 2), j = std::clamp((int)fz, 0, gh - 2);
                const float u = fx - i, v = fz - j;
                auto G = [&](int a, int b) { return gnd[(size_t)a + (size_t)b * gw]; };
                return (G(i, j) * (1 - u) + G(i + 1, j) * u) * (1 - v) + (G(i, j + 1) * (1 - u) + G(i + 1, j + 1) * u) * v;
            };
            const bool turf = biome == Biome::Forest || biome == Biome::Meadow; // GUESS: the biomes whose ground is grass
            batter = SiteBatterCuts(wallGrid, gridW, gridH, insideRects, margin, groundAt);
            for (const SiteCut& c : batter) {
                const float bx0 = (mn.x + c.x0 + shift.x) * cs, bx1 = (mn.x + c.x1 + 1 + shift.x) * cs, bz0 = (mn.z + c.z + shift.z) * cs, bz1 = bz0 + cs;
                const float sod = turf ? 0.5f : 0.0f; // (manual visual tuning: 0.25 m, one lattice step, left bare arcs where no lattice point fell in the sod)
                box(bx0, bx1, floorY + c.yTo - sod, floorY + c.yTop, bz0, bz1);
                if (!turf) continue;
                TerrainEdit t{}; // the sod relaid on the cut: placed grass
                t.fill = true; t.box = true; t.paint = (int)VoxelMaterial::Grass;
                t.center = plot->toBody({ 0.5f * (bx0 + bx1), floorY + c.yTo - 0.5f * sod, 0.5f * (bz0 + bz1) });
                t.half = { 0.5f * (bx1 - bx0), 0.5f * sod, 0.5f * (bz1 - bz0) };
                t.ax = plot->east; t.ay = plot->up; t.az = plot->north;
                t.radius = Vector3Length(t.half);
                siteEdits.push_back(t);
            }
        }
        // Doorways: an empty cell at the foot of the boundary (set cells, before turning's shift) with wall on both sides of it.
        auto solid = [&](int x, int y, int z) { return solidCell.count({ x, y, z }) > 0; };
        const float out = 2.0f;
        for (int x = mn.x; interiors && x <= mx.x; ++x)
            for (int z = mn.z; z <= mx.z; ++z) {
                const bool ex = x == mn.x || x == mx.x, ez = z == mn.z || z == mx.z;
                if (ex == ez || solid(x, 0, z) || solid(x, 1, z)) continue; // an edge cell (not a corner), open at the foot
                const bool gapX = ez && (solid(x - 1, 1, z) || solid(x - 2, 1, z)) && (solid(x + 1, 1, z) || solid(x + 2, 1, z));
                const bool gapZ = ex && (solid(x, 1, z - 1) || solid(x, 1, z - 2)) && (solid(x, 1, z + 1) || solid(x, 1, z + 2));
                if (!gapX && !gapZ) continue;
                const float cx0 = (x + shift.x) * cs, cx1 = cx0 + cs, cz0 = (z + shift.z) * cs, cz1 = cz0 + cs;
                const float y1 = yb + std::min(2.0f, (float)S.size.y * cs);
                if (ez) box(cx0, cx1, yb, y1, z == mn.z ? cz0 - out : cz0, z == mn.z ? cz1 : cz1 + out);
                else box(x == mn.x ? cx0 - out : cx0, x == mn.x ? cx1 : cx1 + out, yb, y1, cz0, cz1);
            }
        // (#3244 E13 C36b) The worn plan's earth mounds: soil filled over the footprint the building stood on.
        for (const auto& m : S.mounds) {
            const Int3 c = TurnedCell(m.first, site.quarters);
            TerrainEdit e{};
            e.fill = true;
            e.center = plot->toBody({ (c.x + shift.x + 0.5f) * cs, yb + (c.y + 0.5f) * cs, (c.z + shift.z + 0.5f) * cs });
            e.radius = m.second;
            siteEdits.push_back(e);
        }
    }
    // The parts to place (decayed, moved, in the biome's stone), each chest with its loot table. They go down in a build
    // job, a few a frame (PlaceJobs): placing a site's 60-180 parts with their foundations at once was a 0.4 s frame. The
    // job shapes the ground first, folded on a worker (#1791).
    BuildJob job;
    job.body = body.id; job.plot = plot->id; job.seed = site.seed;
    if (!again) job.edits = std::move(siteEdits); // (a dungeon's cuts go after them)
    uint32_t h = site.seed ^ 0xdecaf;
    const float topY = (float)std::max(1, S.size.y);
    for (Part p : parts) {
        if (fallen && RiftFallenPart(p)) continue;
        const bool chest = p.type == PartType::Chest;
        const float rise = (p.origin.y + 0.5f) / topY;
        // (#3244 E11 C31) A wreck or crate that breaks open for its table is placed whole: it never decays away first.
        const bool keep = chest || p.type == PartType::RuinCache || !Decor_PartBreakTable(p).empty();
        if (!keep && Unit(h) < S.decay * (0.35f + 1.3f * rise)) continue;   // decay: more near the top
        p.origin = { p.origin.x + shift.x, p.origin.y + shift.y, p.origin.z + shift.z };
        if (IsShape(p.type)) p.material = (uint8_t)BiomeStone(p.material, biome);
        std::string table;
        if (chest)
            for (const Loot& L : S.loots) {
                const Int3 c = TurnedCell(L.cell, site.quarters);
                const Int3 at = { c.x + shift.x, c.y + shift.y, c.z + shift.z };
                // The chest's origin is its cell after turning (Turned moved the origin the same way).
                if (at.x == p.origin.x && at.y == p.origin.y && at.z == p.origin.z) { table = L.table; break; }
            }
        if (!chest) if (const std::string bt = Decor_PartBreakTable(p); !bt.empty() && lootTables.count(bt)) table = "break:" + bt; // (#3244 E11 C31) a wreck or crate breaks open for its table
        job.parts.push_back({ p, table });
    }
    for (Part p : floorParts) { p.material = (uint8_t)BiomeStone(p.material, biome); job.parts.push_back({ p, "floor" }); } // (#3979) after the decay step: a floor never decays away
    // (#3979) On broken ground the floor (level, from the footprint's corners) stands over dips: footings run from the
    // foot row down to the ground, as the set's rule says. Probed before the site's edits, which cut nothing that low.
    if (S.carves.empty() && S.yOffset == 0 && footings) {
        const FootRule& rule = FootRuleFor(S);
        std::map<std::pair<int, int>, uint8_t> foot; // (x, z) -> the material of the part standing there
        for (const auto& [p, table] : job.parts) {
            if (table == "floor") continue;
            Footprint(p, fp);
            for (const auto& c : fp)
                if (c.first.y == dy) foot[{ c.first.x, c.first.z }] = IsShape(p.type) ? p.material : (uint8_t)std::max(0, BuildMaterialForItem("stone_brick"));
        }
        for (const auto& [p, table] : job.parts) // what stands on the ground floor's slabs is carried by the floor
            if (table == "floor") { Footprint(p, fp); for (const auto& c : fp) foot.erase({ c.first.x, c.first.z }); }
        const int item = rule.material == "same" ? -1 : BuildMaterialForItem(rule.material.c_str());
        int deepest = 0;
        for (const auto& col : FootingColumns(foot, rule.style == "piers" ? rule.pierEvery : 0)) {
            const uint8_t mat = item >= 0 ? (uint8_t)BiomeStone(item, biome) : foot[col];
            int drop = 0; // cells down to the ground; no ground within reach: no footing (it would hang)
            // Probed just under each cell's top face: ground anywhere lower in the cell still leaves a slit under the part above.
            auto air = [&](int d) { return body.densityAt(plot->toBody({ (col.first + 0.5f) * kCellSize, (dy - d + 0.9f) * kCellSize, (col.second + 0.5f) * kCellSize })) < ISO_LEVEL; };
            while (drop <= footMaxDrop && air(drop + 1)) ++drop;
            if (drop > footMaxDrop) continue;
            for (int d = 1; d <= drop; ++d) job.parts.push_back({ Part{ PartType::Cube, { col.first, dy - d, col.second }, 0, mat }, "footing" });
            deepest = std::max(deepest, drop);
        }
        if (rule.style == "embank" && deepest > 0) // the ground filled in behind the retaining footings, under the floor's row
            for (const SiteRect& r : insideRects) {
                const float x0 = (mn.x + r.x0 + shift.x) * kCellSize, x1 = (mn.x + r.x1 + 1 + shift.x) * kCellSize;
                const float z0 = (mn.z + r.z0 + shift.z) * kCellSize, z1 = (mn.z + r.z1 + 1 + shift.z) * kCellSize;
                const float y0 = (dy - deepest) * kCellSize, y1 = (dy - 1) * kCellSize;
                if (y1 <= y0) continue;
                TerrainEdit t{};
                t.fill = true; t.box = true;
                t.center = plot->toBody({ 0.5f * (x0 + x1), 0.5f * (y0 + y1), 0.5f * (z0 + z1) });
                t.half = { 0.5f * (x1 - x0), 0.5f * (y1 - y0), 0.5f * (z1 - z0) };
                t.ax = plot->east; t.ay = plot->up; t.az = plot->north;
                t.radius = Vector3Length(t.half);
                job.edits.push_back(t);
            }
    }
    lastDungeonArgs = { (float)(dyGround + (int)lroundf(S.bury / kCellSize)) * kCellSize, half, BiomeStone(BuildMaterialForItem("stone_brick"), biome) };
    uint32_t dh = Hash((uint64_t)site.seed ^ 0xd0d0ull);
    bool dug = false;
    if (S.dungeon > 0.0f && DungeonsOn() && !noDungeons && (forceDungeon || Unit(dh) < S.dungeon)) // a dungeon under it (#719)
        { PROFILE_SCOPE("st: PlanDungeon"); PlanDungeon(job, body, pf, *plot, lastDungeonArgs.floorY, lastDungeonArgs.half, site.seed, lastDungeonArgs.stone); dug = lastDungeon.rooms > 0; }
    // (#3732) A generated (pool) building's yard: its set from yards.txt, pushed out past the footprint, each part on its column's ground.
    if (!force || forceYard) {
        const Int3 lo{ mn.x + shift.x, 0, mn.z + shift.z }, hi{ mx.x + shift.x, 0, mx.z + shift.z };
        const YardPlan plan = SiteYard(S, biome, site, lo, hi);
        const float floorY = (float)(dyGround + (int)lroundf(S.bury / kCellSize)) * kCellSize;
        // The ground's height over the floor at (x, z) metres on the plot; false: water there.
        auto ground = [&](float x, float z, float& y) {
            const Vector3 P = plot->toBody({ x, floorY, z }), d = Vector3Normalize(P);
            y = pf.radius + pf.elevation(d) - Vector3Length(P);
            const int gx = (int)floorf(x / kCellSize) - mn.x - shift.x, gz = (int)floorf(z / kCellSize) - mn.z - shift.z;
            for (const SiteCut& c : batter) if (gz == c.z && gx >= c.x0 && gx <= c.x1) y = std::min(y, c.yTo);
            return !Wet(pf, d);
        };
        for (Part p : plan.parts) {
            p = Turned(p, site.quarters);
            Footprint(p, fp);
            bool skip = fp.empty();
            for (const auto& c : fp) {
                const Int3 q = c.first;
                if (q.x >= lo.x && q.x <= hi.x && q.z >= lo.z && q.z <= hi.z) skip = true; // the building's own ground
                if (dug && q.x > hi.x && std::abs(q.z) <= 4) skip = true; // the dungeon's ramp leaves by +x
                if (!skip && YardRock(pf, Vector3Normalize(plot->toBody({ (q.x + 0.5f) * kCellSize, floorY, (q.z + 0.5f) * kCellSize })))) skip = true;
            }
            float y = 0.0f;
            if (skip || !ground((fp[0].first.x + 0.5f) * kCellSize, (fp[0].first.z + 0.5f) * kCellSize, y)) continue;
            p.origin.y += dyGround + (int)lroundf(S.bury / kCellSize) + (int)floorf(y / kCellSize + 0.5f);
            job.parts.push_back({ p, "" });
        }
        for (TerrainEdit ed : plan.edits) { // the garden's till, turned like the parts
            const Vector3 o = TurnedPoint(ed.center, site.quarters);
            float y = 0.0f;
            if (!ground(o.x, o.z, y)) continue;
            ed.center = plot->toBody({ o.x, floorY + y, o.z });
            job.edits.push_back(ed);
        }
    }
    const int planned = (int)job.parts.size();
    jobs.push_back(std::move(job));
    if (force) { RunJob(body, jobs.back(), 1e9); jobs.pop_back(); } // tests (forced sites): all at once
    lastClearRadius = SiteClearRadius(S, biome, site);
    if (body.trees) body.trees->addClearing(ground, lastClearRadius);
    // (#164) The giant: a planted record (saved and sent to clients like a sapling; the clearing leaves it). Refused where
    // another planted tree holds the spot: the site then stands without it.
    if (S.plant >= 0) Trees_PlantGiant(body.netId, pf, *body.edits, ground, (WoodSpecies)S.plant);
    // Guards (#164: "guard <species> <n> [radius]"): ordinary animals set down round the site, saved like any other.
    if (world) for (const Set::Guard& g : S.guards) Animals_Spawn(*world, body, g.species, ground, g.count, false, g.radius);
    if (!again) builtSites.push_back({ body.name, tile, site.dir, S.name, S.kind, false });
    return force ? lastPlaced : planned;
}

void FillLoot(Planetoid& body, const PendingLoot& L) {
    auto it = lootTables.find(L.table);
    if (it == lootTables.end()) return;
    uint32_t h = L.seed;
    for (const LootEntry& e : it->second) {
        int n = 0;
        if (!LootRoll(h, e, n)) continue;
        if (!itemDB.find(e.item)) continue; // (#5681) unknown (magic off): draws already consumed, so later entries roll as with magic on
        if (n > 0 && MagicDiscovery_IsPage(e.item)) { // (#1250) a First Sight page only lies near a ley line (magic items come last: the rolls before stay)
            Vector3 at{};
            bool placed = false;
            if (body.plots) for (auto& p : body.plots->plots)
                if (p->id == L.plot && L.part >= 0 && L.part < (int)p->parts.size()) {
                    const Int3 o = p->parts[L.part].origin;
                    at = p->toBody({ (o.x + 1) * kCellSize, (o.y + 1) * kCellSize, (o.z + 1) * kCellSize });
                    placed = true;
                }
            if (!placed || !MagicDiscovery_LootAllowed(body, at, e.item)) continue;
        }
        if (n > 0) Factory::Insert(body.id, L.plot, L.part, e.item, std::min(n, e.hi));
    }
}

// (#3480) The pending loot of every chest on this body within kLootRange of `at` (body-local) is filled and left;
// the rest stays queued. Called for the local player and, on the authority, for every interest centre.
void FillNear(Planetoid& body, const Vector3& at) {
    for (size_t i = 0; i < pending.size();) {
        const PendingLoot& L = pending[i];
        Plot* pl = nullptr;
        if (L.body == body.name && body.plots) for (auto& p : body.plots->plots) if (p->id == L.plot) { pl = p.get(); break; }
        if (!pl || L.part < 0 || L.part >= (int)pl->parts.size() || pl->parts[L.part].type != PartType::Chest) {
            if (L.body == body.name) { pending.erase(pending.begin() + i); continue; } // broken before it was filled
            ++i; continue;
        }
        const Int3 o = pl->parts[L.part].origin;
        if (Vector3Distance(pl->toBody({ (o.x + 1) * kCellSize, (o.y + 1) * kCellSize, (o.z + 1) * kCellSize }), at) > kLootRange) { ++i; continue; }
        FillLoot(body, L);
        pending.erase(pending.begin() + i);
    }
}

// (#5697) Clearings are neither saved nor sent: every machine (a joined client, a loaded game) derives a built site's from
// the plot that stands on the site's spot. 0: the plot at `origin` (body-local) is no site's.
float SiteClearingAt(const Planetoid& body, const PlanetField& pf, Vector3 origin) {
    const float r = Vector3Length(origin);
    if (r < 1.0f) return 0.0f;
    const Vector3 up = Vector3Scale(origin, 1.0f / r);
    const Vector3 start = StartOf(pf, body.seed);
    Vector3 t1, t2; TangentAxes(up, t1, t2);
    std::vector<std::pair<uint64_t, Vector3>> tiles; // (a site's spot may lie nearer a neighbour's centre than its own)
    for (int k = 0; k < 9; ++k) {
        const float a = (k % 3 - 1) * 0.5f * kBuildRange / pf.radius, b = (k / 3 - 1) * 0.5f * kBuildRange / pf.radius;
        Vector3 centre;
        const uint64_t tile = TileOf(Vector3Normalize(Vector3Add(up, Vector3Add(Vector3Scale(t1, a), Vector3Scale(t2, b)))), pf.radius, &centre);
        if (std::none_of(tiles.begin(), tiles.end(), [&](const auto& t) { return t.first == tile; })) tiles.push_back({ tile, centre });
    }
    for (uint64_t t : ReservedTiles(body.name)) tiles.push_back({ t, start }); // ring, rift ends, precursor sites, gate (#3861)
    for (const auto& [tile, centre] : tiles) {
        const Site site = SiteOf(pf, tile, centre, pf.radius, start, body.name);
        if (!site.any) continue;
        const float e = pf.elevation(site.dir);
        if (Vector3Distance(Vector3Scale(site.dir, pf.radius + e), origin) > 1.0f) continue;
        Set poolSet;
        const Set* S = SiteBuiltSet(pf, site, e, poolSet);
        return S ? SiteClearRadius(*S, pf.biomeAt(site.dir, e), site) : 0.0f;
    }
    return 0.0f;
}

struct PlotClearing { Vector3 origin{}; float radius = 0.0f; };
std::map<std::pair<std::string, uint32_t>, PlotClearing> plotClearings; // (body, plot id): derived once
// `me` (body-local): the plots not yet derived are taken nearest first, 4 a call. A site's plot with nothing left on it
// loses its clearing: it is neither saved nor sent, so a late joiner and a reload derive none.
void ClearSitePlots(Planetoid& body, Vector3 me) {
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf || !body.trees || !body.plots) return;
    std::vector<std::pair<float, const Plot*>> fresh;
    for (const auto& p : body.plots->plots) {
        const Vector3 origin = p->origin.toFloat();
        const auto it = plotClearings.find({ body.name, p->id });
        if (it == plotClearings.end() || Vector3Distance(it->second.origin, origin) > 1.0f) fresh.push_back({ Vector3Distance(origin, me), p.get() });
    }
    std::sort(fresh.begin(), fresh.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    for (size_t i = 0; i < fresh.size() && i < 4; ++i) { // the rest next second
        const Plot& p = *fresh[i].second;
        const Vector3 origin = p.origin.toFloat();
        plotClearings.insert_or_assign({ body.name, p.id }, PlotClearing{ origin, SiteClearingAt(body, *pf, origin) });
    }
    for (const auto& p : body.plots->plots) {
        const auto it = plotClearings.find({ body.name, p->id });
        if (it == plotClearings.end() || it->second.radius <= 0.0f) continue;
        const Vector3 origin = p->origin.toFloat();
        const bool building = std::any_of(jobs.begin(), jobs.end(), [&](const BuildJob& j) { return j.body == body.id && j.plot == p->id; });
        if (building || p->partCount() > 0 || !p->belts.empty() || !p->micro.empty()) body.trees->addClearing(origin, it->second.radius); // (one it has: nothing)
        else body.trees->removeClearing(origin, it->second.radius);
    }
}

// (#5829) Rock keeps clear of building footprints: every seed site's (tile, ring and rift ends), built yet or not, so
// existing worlds get it too and every machine gets the same ground from the seed and the shipped sets alone. (Precursor
// sites have none: no body asks for any yet.) A disc round the footprint's square (SiteSize: a pool set's cap), 1 m more.
struct Clearing { Vector3 dir{}; float radius = -1.0f; }; // radius < 0: the tile has no site
Clearing SiteClearing(const PlanetField& pf, uint64_t tile, Vector3 centre) {
    static std::mutex m;
    static std::map<std::tuple<uint32_t, bool, unsigned int, uint64_t>, Clearing> cache; // field and land, bake, tree seed, tile
    const auto key = std::make_tuple(pf.caveEpoch, pf.caveBaked(), pf.foliageSeed, tile);
    {
        const std::lock_guard<std::mutex> lock(m);
        if (const auto it = cache.find(key); it != cache.end()) return it->second;
    }
    const PlanetField::RawRocks raw; // (the search itself never asks for clearings)
    const Vector3 start = StartOf(pf, pf.terrainSeed());
    const Site s = tile == kRiftTile || tile == kRiftTile + 1 ? RiftPairSites(pf, start).ends[tile - kRiftTile] // (no saved state read)
                                                               : SiteOf(pf, tile, centre, pf.radius, start, "");
    Clearing c;
    if (s.any) {
        const Int3 n = SiteSize(sets[s.set]);
        c = { s.dir, 0.5f * kCellSize * std::max(n.x, n.z) * 1.4143f + 1.0f };
    }
    const std::lock_guard<std::mutex> lock(m);
    return cache.emplace(key, c).first->second;
}
// Every clearing that can lie within `extent` m of dir: the ring and rift sites, and the tiles sampled every 160 m (a
// tile is wider than that) out to the extent plus the farthest a site's edge stands from its tile (240 m).
std::vector<Clearing> ClearingsNear(const PlanetField& pf, Vector3 dir, float extent) {
    std::vector<Clearing> out;
    for (uint64_t tile : { kRingTile, kRingTile + 1, kRiftTile, kRiftTile + 1 })
        if (const Clearing c = SiteClearing(pf, tile, dir); c.radius > 0.0f) out.push_back(c);
    Vector3 t1, t2; TangentAxes(dir, t1, t2);
    const int n = (int)ceilf((extent + 240.0f) / 160.0f);
    std::vector<uint64_t> seen;
    for (int j = -n; j <= n; ++j)
        for (int i = -n; i <= n; ++i) {
            Vector3 centre;
            const uint64_t tile = TileOf(Vector3Normalize(Vector3Add(dir, Vector3Add(Vector3Scale(t1, 160.0f * i / pf.radius), Vector3Scale(t2, 160.0f * j / pf.radius)))), pf.radius, &centre);
            if (std::find(seen.begin(), seen.end(), tile) != seen.end()) continue;
            seen.push_back(tile);
            if (const Clearing c = SiteClearing(pf, tile, centre); c.radius > 0.0f) out.push_back(c);
        }
    return out;
}
float GapTo(const std::vector<Clearing>& list, Vector3 dir, float radius) {
    float gap = 1e9f;
    for (const Clearing& c : list) gap = std::min(gap, Vector3Distance(dir, c.dir) * radius - c.radius);
    return gap;
}
// PlanetField::ClearHook. A point query (reach 0) happens only inside a tor, boulder or stone; its list is kept per thread
// for the point's 64 m cell, so the usual cost is one key compare and a few distances.
float SiteClearGap(const PlanetField& pf, Vector3 dir, float reach) {
    if (!structuresOn) return 1e9f;
    Ensure();
    if (reach > 0.0f) return GapTo(ClearingsNear(pf, dir, reach + 32.0f), dir, pf.radius);
    constexpr float kCell = 64.0f;
    const int x = (int)floorf(dir.x * pf.radius / kCell), y = (int)floorf(dir.y * pf.radius / kCell), z = (int)floorf(dir.z * pf.radius / kCell);
    struct Entry { uint32_t epoch = 0; bool baked = false; unsigned int trees = 0; int x = 0, y = 0, z = 0; std::vector<Clearing> list; };
    thread_local Entry* cache = nullptr; if (!cache) cache = new Entry[64](); // (never destroyed: MinGW, #485)
    Entry& e = cache[Hash(((uint64_t)(uint32_t)x * 73856093u) ^ ((uint64_t)(uint32_t)y * 19349663u) ^ ((uint64_t)(uint32_t)z * 83492791u)) & 63u];
    if (e.epoch != pf.caveEpoch || e.baked != pf.caveBaked() || e.trees != pf.foliageSeed || e.x != x || e.y != y || e.z != z) // (epochs start at 1)
        e = { pf.caveEpoch, pf.caveBaked(), pf.foliageSeed, x, y, z,
              ClearingsNear(pf, Vector3Normalize({ x + 0.5f, y + 0.5f, z + 0.5f }), kCell) };
    return GapTo(e.list, dir, pf.radius);
}
struct ClearHookRegistrar {
    ClearHookRegistrar() { PlanetField::SetDefaultClearHook(SiteClearGap); }
} clearHookRegistrar;
} // namespace

// Bench (#3244 E8): the cost of placing a big building - a synthetic site near the spawn, through the real site path.
void Structures_BenchPlace(Planetoid& body, int nParts) {
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf) { printf("bench: structure-place: no planet\n"); return; }
    if (nParts < 1) nParts = 1;
    if (!body.plots) body.plots = std::make_unique<PlotSet>();
    const Vector3 home = pf->findSpawnDir(body.seed);
    Plot* plot = body.plots->plotFor(Vector3Scale(home, pf->radius + pf->elevation(home)), 0.0f, true);
    if (!plot) { printf("bench: structure-place: no plot\n"); return; }
    BuildJob job; job.body = body.id; job.plot = plot->id; job.seed = 4242u;
    // The grid: 50% Block walls, 30% Slab2 floors, 20% Slope2 roof; 2 cells per part, 2 apart, so no footprints overlap.
    const int nBlock = nParts / 2, nSlab = nParts * 3 / 10, nSlope = nParts - nBlock - nSlab, cols = 32;
    int slot = 0;
    auto add = [&](PartType t) { job.parts.push_back({ Part{ t, { 2 * (slot % cols), 0, 2 * (slot / cols) }, 0, 0 }, "" }); ++slot; };
    for (int i = 0; i < nBlock; ++i) add(PartType::Block);
    for (int i = 0; i < nSlab; ++i) add(PartType::Slab2);
    for (int i = 0; i < nSlope; ++i) add(PartType::Slope2);
    // The real path: one RunJob call per simulated 60 Hz frame with the site's own budget, until done (the cap guards a stuck fold).
    // Sleep the rest of each 16.667 ms frame so the async terrain folds' workers get real time to finish.
    double totalMs = 0; std::vector<double> callMs; int frames = 0; int foldFrames = 0; bool done = false;
    const double kFrameMs = 1000.0 / 60.0;
    while (!done && frames < 7200) {
        const auto frameStart = std::chrono::steady_clock::now();
        const auto t0 = std::chrono::steady_clock::now();
        done = RunJob(body, job, kJobBudgetMs, true);
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        totalMs += ms; callMs.push_back(ms); ++frames;
        if (!done && lastPlaced == 0) ++foldFrames;
        const double frameMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - frameStart).count();
        if (frameMs < kFrameMs) std::this_thread::sleep_for(std::chrono::duration<double, std::milli>(kFrameMs - frameMs));
    }
    std::sort(callMs.begin(), callMs.end());
    const double p95 = callMs[std::min<size_t>(callMs.size() - 1, (size_t)(callMs.size() * 0.95))];
    // The remesh after the last part: rebuildNow is the synchronous mesh pass every dirty section gets at its next draw.
    // The first pass is a warm-up (section models, parts_tiles.png) so it is not timed; the timed one includes the mesh pass.
    plot->remeshAll(); plot->rebuildNow(pf);
    plot->remeshAll();
    const auto r0 = std::chrono::steady_clock::now();
    plot->rebuildNow(pf);
    const auto r1 = std::chrono::steady_clock::now();
    const double remeshMs = std::chrono::duration<double, std::milli>(r1 - r0).count();
    // The save bytes: Structures_Save + the plot set's save for this site. Windows' tmpfile() wants the drive root and
    // returns null without admin rights, so fall back to a named file in the working directory.
    const char* kSaveTmp = "structure_bench_save.tmp";
    FILE* tf = tmpfile();
    const bool named = !tf;
    if (named) tf = fopen(kSaveTmp, "w+b");
    long saveBytes = -1;
    if (tf) { Structures_Save(tf); body.plots->save(tf); fflush(tf); saveBytes = ftell(tf); fclose(tf); }
    if (named) remove(kSaveTmp);
    printf("bench: structure-place parts=%d frames=%d runjob_ms_per_100=%.3f runjob_p95_ms=%.3f remesh_ms=%.3f save_bytes=%ld fold_wait_frames=%d done=%d\n",
           nParts, frames, totalMs * 100.0 / nParts, p95, remeshMs, saveBytes, foldFrames, done ? 1 : 0);
}

bool Structures_BreakLoot(Planetoid& body, uint32_t plotId, int part, const Part& removed, std::vector<std::pair<std::string, int>>& out) {
    for (size_t i = 0; i < breakables.size(); ++i) {
        const Breakable& b = breakables[i];
        if (b.body != body.name || b.plot != plotId || b.part != part) continue;
        const Breakable e = b;
        breakables.erase(breakables.begin() + i);
        if (e.type != removed.type || !(e.origin == removed.origin)) return false; // another part took that slot
        Vector3 at{};
        if (const Plot* pl = body.plots ? body.plots->byId(plotId) : nullptr) at = pl->toBody({ (removed.origin.x + 0.5f) * kCellSize, (removed.origin.y + 0.5f) * kCellSize, (removed.origin.z + 0.5f) * kCellSize });
        auto it = lootTables.find(e.table);
        if (it == lootTables.end()) return false;
        uint32_t h = e.seed;
        for (const LootEntry& le : it->second) { // (FillLoot's rolls, handed to the breaker instead of a chest)
            int n = 0;
            if (!LootRoll(h, le, n)) continue;
            if (!itemDB.find(le.item)) continue; // (#5681) same draw-then-skip as FillLoot
            if (n <= 0) continue;
            if (MagicDiscovery_IsPage(le.item) && !MagicDiscovery_LootAllowed(body, at, le.item)) continue;
            out.push_back({ le.item, std::min(n, le.hi) });
        }
        return true;
    }
    return false;
}

int Structures_SetCount() { Ensure(); return (int)sets.size(); }
int Structures_ChestSetCount() { // gates (#3861) and rift ends (#3804) hold no chest
    Ensure();
    return (int)std::count_if(sets.begin(), sets.end(), [](const Set& st) { return PickedByTile(st); });
}

void Structures_Reset() { builtTiles.clear(); underSites.clear(); pending.clear(); breakables.clear(); builtSites.clear(); foundTiles.clear(); underFound.clear(); foundKinds.clear(); repairedEnds.clear(); blockedMarks.clear(); jobs.clear(); plotClearings.clear(); hostEnds.clear(); lastCheck = -10.0; std::lock_guard<std::mutex> lock(precursorCacheMutex); precursorCache.clear(); }

void RiftArchAt(const Planetoid& body, const PlanetField& pf, const Site& end, RiftArch& out); // (#3859, below)

namespace {
// (#3859) A save made while stumps could still be mined may hold an unrepaired end with none left, and a plot with no parts
// is neither saved nor sent: the pieces would have nowhere to go. The stumps are put back.
void RiftRestoreStumps(Planetoid& body, const PlanetField& pf, Vector3 start, int k, Vector3 me) {
    if (Structures_RiftEndRepaired(body.name, k) || !Structures_RiftEndBuilt(body.name, k)) return;
    const Site end = RiftEnd(pf, start, k, body.name);
    if (!end.any) return;
    RiftArch arch;
    RiftArchAt(body, pf, end, arch);
    if (Vector3Distance(arch.ground, me) > kBuildRange) return;
    for (const RiftPiece& rp : arch.pieces) {
        if (!rp.stump || rp.state != RiftCell::Missing) continue;
        if (!body.plots) body.plots = std::make_unique<PlotSet>();
        Plot* plot = arch.plot ? body.plots->byId(arch.plot) : body.plots->plotFor(arch.ground, 0.0f, true);
        if (!plot || plot->place(rp.part) < 0) continue;
        arch.plot = plot->id;
        Host_BroadcastBuiltPart(body, *plot, rp.part, plot->partCount() == 1);
    }
}

// Sites round one interest centre (a body-local point near the ground): every tile within build range, and the two
// ring sites near the start, built once each.
void BuildAround(Scene& world, Planetoid& body, Vector3 me) {
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf) return;
    const float r = Vector3Length(me);
    if (r < 1.0f) return;
    const Vector3 up = Vector3Scale(me, 1.0f / r);
    if (r - pf->radius - pf->elevation(up) > 400.0f) return; // above the ground there, not the radius: mountains reach past 850 m
    const Vector3 start = StartOf(*pf, body.seed);
    Vector3 t1, t2; TangentAxes(up, t1, t2);
    auto& done = builtTiles[body.name];
    auto consider = [&](uint64_t tile, Vector3 centre) {
        if (done.count(tile)) return;
        Site site;
        { PROFILE_SCOPE("st: SiteOf"); site = SiteOf(*pf, tile, centre, pf->radius, start, body.name); }
        if (!site.any) { done.insert(tile); return; }
        const Vector3 ground = Vector3Scale(site.dir, pf->radius + pf->elevation(site.dir));
        if (Vector3Distance(ground, me) > kBuildRange) return; // not yet
        // (#3861) The gate and the rift ends wait when held (their tile not marked done), and the map says so.
        if (tile == kGateTile || tile == kRiftTile || tile == kRiftTile + 1) {
            const bool placed = PlaceOnly(body, *pf, sets[site.set], site); // (false leaves site.dir at the seed's place)
            MarkHeld(body.name, sets[site.set], tile, site.dir, !placed);
            if (!placed) return;
        }
        done.insert(tile);
        PROFILE_SCOPE("st: BuildSite");
        if (BuildSite(&world, body, *pf, tile, site, false) >= 0) ++sitesBuilt;
    };
    for (int k = 0; k < 25; ++k) { // a 5 x 5 grid 125 m apart: every 512 m tile within build range gets a sample
        const float a = (k % 5 - 2) * 0.5f * kBuildRange / pf->radius, b = (k / 5 - 2) * 0.5f * kBuildRange / pf->radius;
        Vector3 centre;
        const uint64_t tile = TileOf(Vector3Normalize(Vector3Add(up, Vector3Add(Vector3Scale(t1, a), Vector3Scale(t2, b)))), pf->radius, &centre);
        consider(tile, centre);
    }
    if (GroundDistance(up, start, pf->radius) < kRingFar + kBuildRange)
        for (int k = 0; k < 2; ++k) consider(kRingTile + (uint64_t)k, start);
    for (int k = 0; k < 2; ++k) consider(kRiftTile + (uint64_t)k, start); // the two rift ends (#3804)
    for (int k = 0; k < 2; ++k) RiftRestoreStumps(body, *pf, start, k, me); // (#3859)
    if (body.name == "terra") consider(kGateTile, start); // the ancient gate (#3861)
    const int pc = PrecursorCount(body.name);
    for (int k = 0; k < pc; ++k) consider(kPrecursorTile + (uint64_t)k, start); // precursor ruin sites (#3822)
}

// Underground sites (#1468 step 2): the lost colony's mineshafts. The site layer (undergroundsites.h) gives a room box in
// solid rock beside a cave passage; the mine is cut inside it, in the box's own frame (x along the entrance direction,
// y up, z to the side; the origin is the box's centre): a drift from the passage's wall, level with the passage's
// floor, two or three cross-cuts off it, and a stope at its end with a chest (loot table mine_cache) and torches.
// Terrain cuts and parts on a plot of its own, as a dungeon is: saved as edits and parts. The plot's grid keeps the
// ground's axes (a client derives them from the plot's origin), so the chest and torches stand turned to the walls.
// Native sites are a later step: they are left unbuilt. All sizes are GUESSES. RAYLIBGAME_MINESHAFTS=0 turns them off.
bool MinesOn() { static const bool on = !(getenv("RAYLIBGAME_MINESHAFTS") && atoi(getenv("RAYLIBGAME_MINESHAFTS")) == 0); return on; }
constexpr uint64_t kUnderTile = 1ull << 63; // builtTiles keys of underground cells (surface tiles stay below kPrecursorTile, 8 << 48)
uint64_t UnderKey(int cx, int cy, int cz) {
    return kUnderTile | ((uint64_t)(cx + (1 << 19)) << 40) | ((uint64_t)(cy + (1 << 19)) << 20) | (uint64_t)(cz + (1 << 19));
}
struct MinePlan {                 // tests: the last mineshaft planned (body-local)
    uint64_t key = 0;             // its cell (UnderKey)
    uint32_t plot = 0;
    Vector3 stope{};              // the stope's middle, 1.5 m over its floor
    std::vector<Vector3> open;    // 1 m over the floor along the entrance, the drift, each cross-cut and the stope: must be open
    int crossCuts = 0, torches = 0, chests = 0;
    float floorDrop = 0.0f;       // m: the floor under the passage's axis
};
MinePlan lastMine;
// Plans the mineshaft of a colony site and queues its build job: the parts planned, or -1.
int BuildMineshaft(Planetoid& body, const PlanetField& pf, const UndergroundSite& site) {
    constexpr float kHalfW = 1.0f, kDriftH = 2.4f, kCutHalfW = 0.8f, kCutH = 2.2f;
    lastMine = MinePlan{};
    lastMine.key = UnderKey(site.cx, site.cy, site.cz);
    uint32_t h = Hash((uint64_t)site.seed ^ 0x319e5ull);
    // The floor: the passage's under the anchor (0.25 m steps down its axis), kept inside the room box.
    float drop = 1.5f;
    while (drop < kUndergroundSiteHalfUp - 0.5f && pf.baseDensity(Vector3Subtract(site.anchor, Vector3Scale(site.up, drop + 0.25f))) < ISO_LEVEL) drop += 0.25f;
    const float fy = -drop;
    lastMine.floorDrop = drop;
    auto at = [&](float x, float y, float z) {
        return Vector3Add(site.centre, Vector3Add(Vector3Scale(site.dir, x), Vector3Add(Vector3Scale(site.up, y), Vector3Scale(site.side, z))));
    };
    std::vector<TerrainEdit> cuts;
    auto box = [&](float x0, float x1, float y0, float y1, float z0, float z1) {
        TerrainEdit e{};
        e.carve = true; e.box = true;
        e.center = at(0.5f * (x0 + x1), 0.5f * (y0 + y1), 0.5f * (z0 + z1));
        e.half = { 0.5f * (x1 - x0), 0.5f * (y1 - y0), 0.5f * (z1 - z0) };
        e.ax = site.dir; e.ay = site.up; e.az = site.side;
        e.radius = Vector3Length(e.half);
        cuts.push_back(e);
    };
    const float xIn = -kUndergroundSiteHalfLong;                                        // the box's face toward the passage
    const float xAnchor = xIn - kUndergroundSiteEntry - site.anchorRadius;              // the passage's axis
    const float xEnd = xIn + 17.0f + 3.0f * Unit(h);                                    // the drift's end: the stope's mouth
    const float stopeLong = 3.5f, stopeSide = 3.0f + 1.5f * Unit(h), stopeH = 3.5f + Unit(h);
    box(xAnchor, xIn + 1.0f, fy, fy + kDriftH, -kHalfW, kHalfW);                        // the entrance, from the passage's axis
    box(xIn, xEnd, fy, fy + kDriftH, -kHalfW, kHalfW);                                  // the drift
    box(xEnd, xEnd + 2.0f * stopeLong, fy, fy + stopeH, -stopeSide, stopeSide);         // the stope
    for (float x = xAnchor + site.anchorRadius + 1.0f; x < xEnd; x += 4.0f) lastMine.open.push_back(at(x, fy + 1.0f, 0.0f));
    lastMine.stope = at(xEnd + stopeLong, fy + 1.5f, 0.0f);
    lastMine.open.push_back(at(xEnd + stopeLong, fy + 1.0f, 0.0f));
    const int nCuts = 2 + (Unit(h) < 0.5f ? 1 : 0);
    float sign = Unit(h) < 0.5f ? 1.0f : -1.0f;
    std::vector<Vector3> torchAt; // on the floor
    torchAt.push_back(at(xIn + 1.0f, fy, 0.6f));
    for (int i = 0; i < nCuts; ++i, sign = -sign) {
        const float x = xIn + 4.0f + (xEnd - xIn - 7.0f) * i / std::max(1, nCuts - 1) + Unit(h);
        const float len = 4.0f + 4.0f * Unit(h);
        box(x - kCutHalfW, x + kCutHalfW, fy, fy + kCutH, sign > 0.0f ? kHalfW - 0.2f : -kHalfW - len, sign > 0.0f ? kHalfW + len : -kHalfW + 0.2f);
        lastMine.open.push_back(at(x, fy + 1.0f, sign * (kHalfW + len - 1.0f)));
        if (i == 1) torchAt.push_back(at(x, fy, sign * (kHalfW + 1.0f)));
        ++lastMine.crossCuts;
    }
    torchAt.push_back(at(xEnd + 1.0f, fy, stopeSide - 0.8f));
    torchAt.push_back(at(xEnd + 2.0f * stopeLong - 1.0f, fy, -stopeSide + 0.8f));

    if (!body.plots) body.plots = std::make_unique<PlotSet>();
    Plot* plot = body.plots->plotFor(at(xEnd + stopeLong, fy, 0.0f), 0.0f, true);
    if (!plot) return -1;
    lastMine.plot = plot->id;
    BuildJob job;
    job.body = body.id; job.plot = plot->id; job.seed = site.seed;
    job.edits = std::move(cuts);
    // The parts, in the cells their spots fall in (0.1 m over the floor: the plot's up is the stope's, not the anchor's).
    auto cellOf = [&](Vector3 bodyLocal) { return plot->cellAt(plot->toPlot(Vector3Add(bodyLocal, Vector3Scale(site.up, 0.1f)))); };
    job.parts.push_back({ Part{ PartType::Chest, cellOf(at(xEnd + stopeLong + 1.0f, fy, 0.0f)), 0, 0 }, "mine_cache" });
    ++lastMine.chests;
    for (const Vector3& t : torchAt) { job.parts.push_back({ Part{ PartType::Torch, cellOf(t), 0, 0 }, "" }); ++lastMine.torches; }
    const int planned = (int)job.parts.size();
    jobs.push_back(std::move(job));
    return planned;
}
// The colony sites round one interest centre, each built once when its room box comes within build range.
void BuildUnderground(Planetoid& body, Vector3 me) {
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf || pf->moon || !MinesOn()) return;
    auto& done = builtTiles[body.name];
    auto& seen = underSites[body.name];
    constexpr int kFreshCells = 4; // cells looked at for the first time per call (once a second)
    int lo[3], hi[3], fresh = 0;
    const float m[3] = { me.x, me.y, me.z };
    for (int a = 0; a < 3; ++a) { lo[a] = (int)floorf((m[a] - kBuildRange) / kUndergroundSiteCell); hi[a] = (int)floorf((m[a] + kBuildRange) / kUndergroundSiteCell); }
    for (int x = lo[0]; x <= hi[0]; ++x)
        for (int y = lo[1]; y <= hi[1]; ++y)
            for (int z = lo[2]; z <= hi[2]; ++z) {
                const uint64_t key = UnderKey(x, y, z);
                if (done.count(key)) continue;
                auto it = seen.find(key);
                if (it == seen.end()) {
                    if (fresh++ >= kFreshCells) continue; // the rest next second (a cell's site reads the cave graph)
                    PROFILE_SCOPE("st: UndergroundSite");
                    it = seen.emplace(key, UndergroundSites_Of(*pf, x, y, z)).first;
                }
                const UndergroundSite& s = it->second;
                if (!s.exists) { done.insert(key); continue; }
                if (s.era != UndergroundEra::Colony || Vector3Distance(s.centre, me) > kBuildRange) continue; // native: a later step; far: not yet
                done.insert(key);
                PROFILE_SCOPE("st: BuildMineshaft");
                BuildMineshaft(body, *pf, s);
            }
}

// Discovery (#164): a site is found by coming within kFoundRange of it, or by centring it in the telescope (the ground
// the view rests on within 60 m of a site, up to 3 km out). Found sites get a waypoint; undiscovered ones stay hidden.
void Discover(Planetoid& body, uint64_t tile, Vector3 dir, const std::string& name, const std::string& kind) {
    if (!foundTiles[body.name].insert(tile).second) return;
    if (!kind.empty()) foundKinds.insert(kind); // the Help tab's Places (#164)
    Nav_AddWaypoint(body.name, dir, name, false);
    GameUI_Toast(TextFormat("Found: %s (marked on the map and compass)", name.c_str()));
}
void DiscoverNear(Scene& world, Planetoid& body, Vector3 me) {
    for (const BuiltSite& b : builtSites)
        if (b.body == body.name && !foundTiles[body.name].count(b.tile)) {
            const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
            const Vector3 at = Vector3Scale(b.dir, (pf ? pf->radius + pf->elevation(b.dir) : Vector3Length(me)));
            if (Vector3Distance(at, me) < kFoundRange) Discover(body, b.tile, b.dir, b.name, b.kind);
        }
    if (!telescope.active) return;
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf) return;
    const Vector3 dir = Vector3Normalize(Vector3Subtract(world.camera.target, world.camera.position));
    TerrainHit th;
    if (!RaycastTerrain(world, Ray{ world.camera.position, dir }, 3000.0f, th) || th.planetoid != &body) return;
    const Vector3 hd = Vector3Normalize(th.local);
    Vector3 centre;
    const uint64_t tile = TileOf(hd, pf->radius, &centre);
    const Vector3 start = StartOf(*pf, body.seed);
    std::vector<uint64_t> tiles = ReservedTiles(body.name);
    tiles.insert(tiles.begin(), tile);
    for (uint64_t t : tiles) {
        const Site s = SiteOf(*pf, t, centre, pf->radius, start, body.name);
        if (s.any && GroundDistance(s.dir, hd, pf->radius) < kFoundRange) Discover(body, t, s.dir, sets[s.set].name, sets[s.set].kind);
    }
}
}

void Structures_SetEnabled(bool on) { structuresOn = on; }

std::string SiteEnterKind(const std::vector<UndergroundSite>& under, Vector3 local) {
    for (const UndergroundSite& s : under) {
        if (!s.exists) continue;
        if (UndergroundSites_BoxDistance(s, local) == 0.0f)
            return s.era == UndergroundEra::Colony ? "mine" : (s.era == UndergroundEra::Native ? "ruin" : "");
    }
    return "";
}

double lastUpdateMs = 0.0; // tests (#1791): main-thread time of the last Structures_Update
Scene* gStructuresWorld = nullptr; // (#1692) the world Structures_Update last ran in: Structures_ReadFragment's renderOrigin
void Structures_Update(Scene& world) {
    struct Timed { std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
        ~Timed() { lastUpdateMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); } } timed;
    gStructuresWorld = &world;
    if (!structuresOn) return;
    { PROFILE_SCOPE("st: PlaceJobs"); PlaceJobs(); } // every frame: a site's parts go down a few at a time
    if (GetTime() - lastCheck < 1.0) return;
    lastCheck = GetTime();
    { PROFILE_SCOPE("st: Ensure"); Ensure(); }
    if (sets.empty()) return;
    Planetoid* body = player.nearest;
    const bool onFoot = body && !player.flyMode;
    const Vector3 me = body ? body->toLocalOf(player.position, world.renderOrigin) : Vector3{};
    // Only the authority generates (#164 design, MP): a client gets the structures as plot and terrain edits. It builds
    // round the local player and every interest centre (#318: a server's players).
    if (Net_IsAuthority()) {
        if (onFoot) { PROFILE_SCOPE("st: BuildAround"); BuildAround(world, *body, me); BuildUnderground(*body, me);
            if (const auto* pf = dynamic_cast<const PlanetField*>(body->field.get())) {
                std::vector<UndergroundSite> under; UndergroundSites_Near(*pf, me, 32.0f, under); // 32 m covers the box half-diagonal ~18 m
                if (const std::string kind = SiteEnterKind(under, me); !kind.empty()) ResearchGate_MarkSiteEnter(kind);
            } }
        for (const InterestCentre& ic : gInterestCentres)
            if (Planetoid* b = Planetoid::find(ic.body)) { BuildAround(world, *b, ic.local); BuildUnderground(*b, ic.local); FillNear(*b, ic.local); } // (#3480) loot round every player, not only the local one
    } else if (body) MirrorUniqueSites(*body, me, onFoot); // (#5698)
    if (body) { PROFILE_SCOPE("st: ClearSitePlots"); ClearSitePlots(*body, me); } // (#5697) a client's and a loaded game's too; after the mirror, which places a moved gate
    if (!onFoot) return;
    { PROFILE_SCOPE("st: DiscoverNear"); DiscoverNear(world, *body, me); }
    // Chests near the player get their loot (the factory knows the chest by now: it was built at least a second ago).
    FillNear(*body, me);
}

void Structures_Save(FILE* f) {
    // Sites still going down are finished first: a half-built site would never be resumed after a load.
    for (BuildJob& j : jobs) if (Planetoid* b = Planetoid::find(j.body)) RunJob(*b, j, 1e9);
    jobs.clear();
    for (const auto& kv : builtTiles) {
        fprintf(f, "structure_tiles %s %zu", kv.first.c_str(), kv.second.size());
        for (uint64_t k : kv.second) fprintf(f, " %llu", (unsigned long long)k);
        fprintf(f, "\n");
    }
    for (const PendingLoot& L : pending) fprintf(f, "structure_loot %s %u %d %s %u\n", L.body.c_str(), L.plot, L.part, L.table.c_str(), L.seed);
    for (const Breakable& b : breakables) fprintf(f, "structure_break %s %u %d %d %d %d %d %s %u\n", b.body.c_str(), b.plot, b.part, b.origin.x, b.origin.y, b.origin.z, (int)b.type, b.table.c_str(), b.seed); // (#1641 slice 2c)
    if (!foundKinds.empty()) { fprintf(f, "structure_kinds %zu", foundKinds.size()); for (const auto& k : foundKinds) fprintf(f, " %s", k.c_str()); fprintf(f, "\n"); }
    for (const auto& rv : repairedEnds) { fprintf(f, "structure_rifts %s %zu", rv.first.c_str(), rv.second.size()); for (int k = 0; k < 2; ++k) if (rv.second.count(k)) fprintf(f, " %d", k); fprintf(f, "\n"); } // (#3859) per body: the repaired ends (0/1) of its rift pair
    // Built sites (where, which set) and the ones found (#164 discovery); the name is last (it has spaces).
    for (const BuiltSite& b : builtSites)
        fprintf(f, "structure_site %s %llu %.7f %.7f %.7f %s %s\n", b.body.c_str(), (unsigned long long)b.tile, b.dir.x, b.dir.y, b.dir.z, b.kind.empty() ? "-" : b.kind.c_str(), b.name.c_str());
    for (const auto& kv : foundTiles) {
        fprintf(f, "structure_found %s %zu", kv.first.c_str(), kv.second.size());
        for (uint64_t k : kv.second) fprintf(f, " %llu", (unsigned long long)k);
        fprintf(f, "\n");
    }
    for (const auto& kv : underFound) { // (#1692) "under_found <body> <n> <cell key>..."; old saves have none
        if (kv.second.empty()) continue;
        fprintf(f, "under_found %s %zu", kv.first.c_str(), kv.second.size());
        for (uint64_t k : kv.second) fprintf(f, " %llu", (unsigned long long)k);
        fprintf(f, "\n");
    }
}

bool Structures_LoadLine(const char* tok, FILE* f) {
    if (strcmp(tok, "structure_tiles") == 0) {
        char name[128]; size_t n = 0;
        if (fscanf(f, " %127s %zu", name, &n) != 2) return true;
        auto& s = builtTiles[name];
        for (size_t i = 0; i < n; ++i) { unsigned long long k; if (fscanf(f, " %llu", &k) != 1) break; s.insert(k); }
        return true;
    }
    if (strcmp(tok, "structure_site") == 0) {
        char name[128], kind[32], title[128] = {}; unsigned long long t = 0; Vector3 d{};
        if (fscanf(f, " %127s %llu %f %f %f %31s %127[^\n]", name, &t, &d.x, &d.y, &d.z, kind, title) == 7) {
            std::string tt = title; while (!tt.empty() && (tt.back() == '\r' || tt.back() == ' ')) tt.pop_back();
            builtSites.push_back({ name, (uint64_t)t, d, tt, strcmp(kind, "-") ? kind : "", false });
        }
        return true;
    }
    if (strcmp(tok, "structure_kinds") == 0) {
        size_t n = 0; char k[32];
        if (fscanf(f, " %zu", &n) == 1) for (size_t i = 0; i < n; ++i) { if (fscanf(f, " %31s", k) != 1) break; foundKinds.insert(k); }
        return true;
    }
    if (strcmp(tok, "structure_rifts") == 0) { // (#3859) "structure_rifts <body> <n> <k>..."; the slice-1 form "<n> <k>..." (never shipped) loads as body ""
        char first[128];
        if (fscanf(f, " %127s", first) != 1) return true;
        std::string body; size_t n = 0;
        bool allDigits = first[0] != '\0';
        for (int i = 0; first[i]; ++i) if (!isdigit((unsigned char)first[i])) { allDigits = false; break; }
        if (allDigits) { n = (size_t)strtoull(first, nullptr, 10); body = ""; }
        else { body = first; if (fscanf(f, " %zu", &n) != 1) return true; }
        for (size_t i = 0; i < n; ++i) { int k = -1; if (fscanf(f, " %d", &k) != 1) break; if (k == 0 || k == 1) repairedEnds[body].insert(k); }
        return true;
    }
    if (strcmp(tok, "structure_found") == 0) {
        char name[128]; size_t n = 0;
        if (fscanf(f, " %127s %zu", name, &n) != 2) return true;
        auto& s = foundTiles[name];
        for (size_t i = 0; i < n; ++i) { unsigned long long k; if (fscanf(f, " %llu", &k) != 1) break; s.insert(k); }
        return true;
    }
    if (strcmp(tok, "under_found") == 0) {
        char name[128]; size_t n = 0;
        if (fscanf(f, " %127s %zu", name, &n) != 2) return true;
        auto& s = underFound[name];
        if (n > 100000) return true; // not a sane count: a corrupt line must not spin the load
        for (size_t i = 0; i < n; ++i) { unsigned long long k; if (fscanf(f, " %llu", &k) != 1) break; s.insert(k); }
        return true;
    }
    if (strcmp(tok, "structure_break") == 0) { // (#1641 slice 2c) a prop that breaks open
        char name[128], table[64]; unsigned plot = 0, seed = 0; int part = 0, x = 0, y = 0, z = 0, type = 0;
        if (fscanf(f, " %127s %u %d %d %d %d %d %63s %u", name, &plot, &part, &x, &y, &z, &type, table, &seed) == 9 && PartPalette_Map(type) != PartType::Count) // (#1881) by the save's palette
            breakables.push_back({ name, plot, part, { x, y, z }, PartPalette_Map(type), table, seed });
        return true;
    }
    if (strcmp(tok, "structure_loot") == 0) {
        char name[128], table[64]; unsigned plot = 0, seed = 0; int part = 0;
        if (fscanf(f, " %127s %u %d %63s %u", name, &plot, &part, table, &seed) == 5) pending.push_back({ name, plot, part, table, seed });
        return true;
    }
    return false;
}

bool Structures_NearestSite(const Planetoid& body, Vector3 local, float range, Vector3& at, std::string& set) {
    Ensure();
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf) return false;
    const Vector3 up = Vector3Normalize(local);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, up);
    float best = range; bool found = false;
    std::unordered_set<uint64_t> seen;
    const int R = (int)ceilf(range / (kTile * 0.5f)) + 1; // (#1854) samples are half a tile apart: by whole tiles it saw half the range
    for (int a = -R; a <= R; ++a)
        for (int b = -R; b <= R; ++b) {
            Vector3 centre;
            const uint64_t tile = TileOf(Vector3Normalize(Vector3Add(up, Vector3Add(Vector3Scale(t1, a * kTile * 0.5f / pf->radius), Vector3Scale(t2, b * kTile * 0.5f / pf->radius)))), pf->radius, &centre);
            if (!seen.insert(tile).second) continue;
            const Site s = SiteOf(*pf, tile, centre, pf->radius, StartOf(*pf, body.seed), body.name);
            if (!s.any) continue;
            const Vector3 p = Vector3Scale(s.dir, pf->radius + pf->elevation(s.dir));
            const float d = Vector3Distance(p, local);
            if (d < best) { best = d; at = p; set = sets[s.set].name; found = true; }
        }
    for (int k = 0; k < 2; ++k) { // and the ring sites near the start
        const Site s = RingSite(*pf, StartOf(*pf, body.seed), k);
        if (!s.any) continue;
        const Vector3 p = Vector3Scale(s.dir, pf->radius + pf->elevation(s.dir));
        const float d = Vector3Distance(p, local);
        if (d < best) { best = d; at = p; set = sets[s.set].name; found = true; }
    }
    for (int k = 0; k < 2; ++k) { // and the two rift ends (#3804)
        const Site s = RiftEnd(*pf, StartOf(*pf, body.seed), k, body.name);
        if (!s.any) continue;
        const Vector3 p = Vector3Scale(s.dir, pf->radius + pf->elevation(s.dir));
        const float d = Vector3Distance(p, local);
        if (d < best) { best = d; at = p; set = sets[s.set].name; found = true; }
    }
    if (const Site s = GateSite(*pf, StartOf(*pf, body.seed), body.name); s.any) { // and the ancient gate (#3861)
        const Vector3 p = Vector3Scale(s.dir, pf->radius + pf->elevation(s.dir));
        const float d = Vector3Distance(p, local);
        if (d < best) { best = d; at = p; set = sets[s.set].name; found = true; }
    }
    for (int k = 0, n = PrecursorCount(body.name); k < n; ++k) { // (#3822) and the precursor sites
        const Site s = SiteOf(*pf, kPrecursorTile + (uint64_t)k, up, pf->radius, StartOf(*pf, body.seed), body.name);
        if (!s.any) continue;
        const Vector3 p = Vector3Scale(s.dir, pf->radius + pf->elevation(s.dir));
        const float d = Vector3Distance(p, local);
        if (d < best) { best = d; at = p; set = sets[s.set].name; found = true; }
    }
    return found;
}

// (#1692) The map fragment reveal: the nearest site (any set) within `range` m of body-local `local` that is not
// discovered yet - the grid scan of Structures_NearestSite, skipping the tiles already found on this body. The site is
// discovered as usual (waypoint, toast, saved); false: none undiscovered in range.
bool Structures_RevealFragment(Planetoid& body, Vector3 local, float range, std::string& set) {
    Ensure();
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf) return false;
    const Vector3 up = Vector3Normalize(local);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, up);
    float best = range; bool hit = false; uint64_t bestTile = 0; Vector3 bestDir{}; int bestSet = -1;
    std::unordered_set<uint64_t> seen;
    const int R = (int)ceilf(range / (kTile * 0.5f)) + 1; // (#1854) samples are half a tile apart: by whole tiles it saw half the range
    for (int a = -R; a <= R; ++a)
        for (int b = -R; b <= R; ++b) {
            Vector3 centre;
            const uint64_t tile = TileOf(Vector3Normalize(Vector3Add(up, Vector3Add(Vector3Scale(t1, a * kTile * 0.5f / pf->radius), Vector3Scale(t2, b * kTile * 0.5f / pf->radius)))), pf->radius, &centre);
            if (!seen.insert(tile).second || foundTiles[body.name].count(tile)) continue; // (#1692) one look per tile; the found ones stay hidden
            const Site s = SiteOf(*pf, tile, centre, pf->radius, StartOf(*pf, body.seed), body.name);
            if (!s.any) continue;
            const Vector3 p = Vector3Scale(s.dir, pf->radius + pf->elevation(s.dir));
            const float d = Vector3Distance(p, local);
            if (d < best) { best = d; hit = true; bestTile = tile; bestDir = s.dir; bestSet = s.set; }
        }
    for (uint64_t t : ReservedTiles(body.name)) { // and the ring sites, rift ends, precursor sites and the gate
        if (foundTiles[body.name].count(t)) continue;
        const Site s = SiteOf(*pf, t, Vector3{ 0, 1, 0 }, pf->radius, StartOf(*pf, body.seed), body.name);
        if (!s.any) continue;
        const Vector3 p = Vector3Scale(s.dir, pf->radius + pf->elevation(s.dir));
        const float d = Vector3Distance(p, local);
        if (d < best) { best = d; hit = true; bestTile = t; bestDir = s.dir; bestSet = s.set; }
    }
    // (#1692 slice 2) The nearest undiscovered underground site: it wins when closer than the surface site, or when none is in range.
    std::vector<UndergroundSite> under;
    UndergroundSites_Near(*pf, local, std::min(best, kFragmentUnderRange), under); // only those closer than the surface best, and within the capped scan
    const UndergroundSite* bestUnder = nullptr; float underD = best;
    const auto foundIt = underFound.find(body.name);
    for (const UndergroundSite& u : under) {
        if (foundIt != underFound.end() && foundIt->second.count(UnderKey(u.cx, u.cy, u.cz))) continue;
        const float d = Vector3Distance(u.centre, local);
        if (d < underD) { underD = d; bestUnder = &u; }
    }
    if (bestUnder) {
        underFound[body.name].insert(UnderKey(bestUnder->cx, bestUnder->cy, bestUnder->cz));
        const char* name = bestUnder->era == UndergroundEra::Colony ? "Underground mine" : "Underground ruin";
        Nav_AddWaypoint(body.name, Vector3Normalize(bestUnder->centre), name, false);
        GameUI_Toast(TextFormat("Found: %s (marked on the map and compass)", name));
        set = name;
        return true;
    }
    if (!hit) return false;
    Discover(body, bestTile, bestDir, sets[bestSet].name, sets[bestSet].kind);
    set = sets[bestSet].name;
    return true;
}

// (#1692) Structures_ReadFragment: the reveal within 3000 m of the player's nearest body (survival.cpp).
bool Structures_ReadFragment() {
    if (!gStructuresWorld || !player.nearest) return false;
    Planetoid* body = player.nearest;
    const Vector3 local = body->toLocalOf(player.position, gStructuresWorld->renderOrigin);
    std::string set;
    return Structures_RevealFragment(*body, local, 3000.0f, set);
}

// (#3859) The relic pieces the next repair on this body takes: each end's, and the first end's while neither is repaired.
std::vector<std::pair<std::string, int>> RiftPieces(const std::string& body) {
    auto pieces = relicPieces;
    const auto it = repairedEnds.find(body);
    if (it == repairedEnds.end() || it->second.empty()) pieces.insert(pieces.begin(), firstPieces.begin(), firstPieces.end());
    return pieces;
}

// (#3859) The puzzle: the players place the arch's pieces; once every cell is right the relics are taken, once, and the end is
// repaired. Nothing is placed here.
RiftRepairResult Structures_RepairRift(Planetoid& body, const PlanetField& pf, Vector3 start, int k, Inventory& inv) {
    Ensure();
    if (k < 0 || k > 1) return RiftRepairResult::NotNear;
    const Site end = RiftEnd(pf, start, k, body.name);
    if (!end.any) return RiftRepairResult::NotNear;
    if (Structures_RiftEndRepaired(body.name, k)) return RiftRepairResult::AlreadyRepaired;
    RiftArch arch;
    RiftArchAt(body, pf, end, arch);
    for (const RiftPiece& rp : arch.pieces) if (rp.state != RiftCell::Right) return RiftRepairResult::Unfilled;
    const auto pieces = RiftPieces(body.name);
    for (const auto& rp : pieces) if (inv.count(rp.first) < rp.second) return RiftRepairResult::MissingPieces;
    for (const auto& rp : pieces) inv.remove(rp.first, rp.second);
    repairedEnds[body.name].insert(k);
    builtTiles[body.name].insert(kRiftTile + (uint64_t)k); // (#3861) built: never placed a second time
    return RiftRepairResult::Repaired;
}

// (#3859) The built rift end whose arch stands on `plot`, laid out into `arch`; -1: the plot is no rift end's.
int RiftEndOfPlot(const Planetoid& body, const Plot& plot, RiftArch& arch) {
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf) return -1;
    for (int k = 0; k < 2; ++k) {
        if (!Structures_RiftEndBuilt(body.name, k) || !Structures_RiftArch(body, StartOf(*pf, body.seed), k, arch)) continue;
        if (arch.plot == plot.id) return k;
    }
    return -1;
}

bool Structures_RiftStump(const Planetoid& body, const Plot& plot, int part) {
    RiftArch arch;
    if (part < 0 || part >= (int)plot.parts.size() || RiftEndOfPlot(body, plot, arch) < 0) return false;
    return std::any_of(arch.pieces.begin(), arch.pieces.end(), [&](const RiftPiece& rp) { return rp.stump && SamePiece(rp.part, plot.parts[part]); });
}

bool Structures_RiftKeystoneEarly(const Planetoid& body, const Plot& plot, const Part& part) {
    RiftArch arch;
    const int k = RiftEndOfPlot(body, plot, arch);
    if (k < 0 || Structures_RiftEndRepaired(body.name, k)) return false;
    std::vector<Part> placed{ part };
    if (IsBeam(part.type)) Plot::SplitBeam(part, placed); // (a beam is placed as cubes: it must not slip the keystone in)
    bool keystone = false, rest = true;
    for (const RiftPiece& rp : arch.pieces) {
        if (rp.keystone) keystone = std::any_of(placed.begin(), placed.end(), [&](const Part& q) { return SamePiece(rp.part, q); });
        else rest = rest && rp.state == RiftCell::Right;
    }
    return keystone && !rest;
}

int Structures_RiftKeystoneLoose(const Planetoid& body, const Plot& plot) {
    RiftArch arch;
    const int k = RiftEndOfPlot(body, plot, arch);
    if (k < 0 || Structures_RiftEndRepaired(body.name, k)) return -1;
    const RiftPiece* key = nullptr;
    bool rest = true;
    for (const RiftPiece& rp : arch.pieces) {
        if (rp.keystone) key = &rp;
        else rest = rest && rp.state == RiftCell::Right;
    }
    if (!key || rest || key->state != RiftCell::Right) return -1;
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(key->part, fp);
    return plot.partAt(fp.front().first);
}

RiftRepairResult Structures_RiftAfterPlace(Planetoid& body, const Plot& plot, Inventory& inv, int* end) {
    RiftArch arch;
    const int k = RiftEndOfPlot(body, plot, arch);
    if (end) *end = k;
    if (k < 0) return RiftRepairResult::NotNear;
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    return Structures_RepairRift(body, *pf, StartOf(*pf, body.seed), k, inv);
}

int Structures_TestFillRift(Planetoid& body, Vector3 start, int k) {
    RiftArch arch;
    if (!Structures_RiftArch(body, start, k, arch) || !arch.plot) return 0;
    Plot* plot = body.plots->byId(arch.plot);
    int placed = 0;
    for (const RiftPiece& rp : arch.pieces)
        if (rp.state == RiftCell::Missing && plot->place(rp.part) >= 0) { Host_BroadcastBuiltPart(body, *plot, rp.part, false); ++placed; }
    return placed;
}

Vector3 Structures_BodyStart(const Planetoid& body) {
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    return pf ? StartOf(*pf, body.seed) : Vector3{ 0, 1, 0 };
}

int Structures_RiftEndAt(const Planetoid& body, Vector3 start, Vector3 local, float range) {
    Ensure();
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf) return -1;
    int k = -1; float best = range;
    for (int i = 0; i < 2; ++i) {
        const Site s = RiftEnd(*pf, start, i, body.name);
        if (!s.any) continue;
        const float d = Vector3Distance(Vector3Scale(s.dir, pf->radius + pf->elevation(s.dir)), local);
        if (d < best) { best = d; k = i; }
    }
    return k;
}

std::string Structures_RiftMissing(const Planetoid& body, Vector3 start, int k, const Inventory& inv) {
    Ensure();
    std::string missing;
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf || k < 0 || k > 1) return missing;
    auto lack = [&](const std::string& item, int want) { const int n = want - inv.count(item); if (n > 0) { missing += std::string(missing.empty() ? "" : ", ") + TextFormat("%s x%d", item.c_str(), n); } };
    for (const auto& rp : RiftPieces(body.name)) lack(rp.first, rp.second);
    return missing;
}

bool Structures_RiftEndRepaired(const std::string& body, int k) {
    const auto it = repairedEnds.find(body);
    return it != repairedEnds.end() && it->second.count(k) != 0;
}
void Structures_SetRiftEndRepaired(const std::string& body, int k, bool repaired) {
    if (repaired) repairedEnds[body].insert(k);
    else if (const auto it = repairedEnds.find(body); it != repairedEnds.end()) { it->second.erase(k); if (it->second.empty()) repairedEnds.erase(it); }
}
void Structures_ClearRiftRepaired() { repairedEnds.clear(); hostEnds.clear(); }
void Structures_SetRiftHostEnd(const std::string& body, int k, Vector3 dir) { hostEnds[{ body, k }] = dir; }

bool Structures_RiftEndBuilt(const std::string& body, int k) {
    if (Structures_RiftEndRepaired(body, k)) return true;
    if (!Net_IsAuthority()) return hostEnds.count({ body, k }) != 0;
    return std::any_of(builtSites.begin(), builtSites.end(), [&](const BuiltSite& b) { return b.tile == kRiftTile + (uint64_t)k && b.body == body; });
}

// The arch as `end` places it (turned, shifted, in the biome's stone, as BuildSite), against the plot at its ground.
void RiftArchAt(const Planetoid& body, const PlanetField& pf, const Site& end, RiftArch& out) {
    out = RiftArch{};
    const Set& S = sets[end.set];
    const float e = pf.elevation(end.dir);
    out.ground = Vector3Scale(end.dir, pf.radius + e);
    const Plot* plot = nullptr;
    if (body.plots)
        for (const auto& p : body.plots->plots)
            if (Vector3Distance(p->origin.toFloat(), out.ground) < 0.5f) { plot = p.get(); break; }
    if (plot) out.plot = plot->id;
    const SiteLayout layout = LayOut(S, end.quarters, e, LowestGround(pf, end.dir, S.size, e));
    const Biome biome = pf.biomeAt(end.dir, e);
    for (size_t i = 0; i < layout.parts.size(); ++i) {
        Part p = layout.parts[i];
        const Int3 cell = S.parts[i].origin; // (as written: before turning)
        const bool stump = !RiftFallenPart(S.parts[i]);
        p.origin = { p.origin.x + layout.shift.x, p.origin.y + layout.shift.y, p.origin.z + layout.shift.z };
        if (IsShape(p.type)) p.material = (uint8_t)BiomeStone(p.material, biome);
        RiftCell state = RiftCell::Missing;
        if (plot && RiftPartStands(*plot, body.id, p)) state = RiftCell::Right;
        else if (plot && !plot->canPlace(p)) state = RiftCell::Wrong;
        out.pieces.push_back({ p, state, cell == S.keystone, stump });
    }
}

bool Structures_RiftArch(const Planetoid& body, Vector3 start, int k, RiftArch& out) {
    Ensure();
    out = RiftArch{};
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf || k < 0 || k > 1) return false;
    const Site end = RiftEnd(*pf, start, k, body.name);
    if (!end.any) return false;
    RiftArchAt(body, *pf, end, out);
    return true;
}

void Structures_RiftStates(Scene& world, std::vector<RiftEndState>& out) {
    out.clear();
    if (builtSites.empty() && repairedEnds.empty()) return;
    for (auto& o : world.objects) {
        auto* body = dynamic_cast<Planetoid*>(o.get());
        const auto* pf = body ? dynamic_cast<const PlanetField*>(body->field.get()) : nullptr;
        if (!pf) continue;
        for (int k = 0; k < 2; ++k) {
            const bool repaired = Structures_RiftEndRepaired(body->name, k);
            const bool built = std::any_of(builtSites.begin(), builtSites.end(), [&](const BuiltSite& b) { return b.tile == kRiftTile + (uint64_t)k && b.body == body->name; });
            if (!repaired && !built) continue;
            Ensure();
            const Site s = RiftEnd(*pf, StartOf(*pf, body->seed), k, body->name);
            uint32_t plot = 0;
            if (s.any && body->plots) {
                const Vector3 ground = Vector3Scale(s.dir, pf->radius + pf->elevation(s.dir));
                for (const auto& p : body->plots->plots)
                    if (Vector3Distance(p->origin.toFloat(), ground) < 0.5f) { plot = p->id; break; }
            }
            out.push_back({ body->netId, k, plot, repaired });
        }
    }
}

RiftRepairResult Structures_InteractRift(Planetoid& body, Vector3 start, Vector3 local, float range, Inventory& inv, std::string& missing) {
    missing.clear();
    // (#3859) A joined client changes nothing itself: it asks the server (RiftRequest).
    if (!Net_IsAuthority()) return Structures_RiftEndAt(body, start, local, range) < 0 ? RiftRepairResult::NotNear : RiftRepairResult::HostOnly;
    const int k = Structures_RiftEndAt(body, start, local, range);
    if (k < 0) return RiftRepairResult::NotNear;
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    const RiftRepairResult r = Structures_RepairRift(body, *pf, start, k, inv);
    if (r == RiftRepairResult::MissingPieces) missing = Structures_RiftMissing(body, start, k, inv);
    return r;
}

RiftTravelResult Structures_TravelRift(Planetoid& body, Vector3 start, Vector3 local, float range, Inventory& inv, RiftTravel& out) {
    const int k = Structures_RiftEndAt(body, start, local, range);
    if (k < 0) return RiftTravelResult::NotNear;
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!RiftRepaired(body.name)) return RiftTravelResult::NotRepaired;
    const Site dst = RiftEnd(*pf, start, 1 - k, body.name);
    if (!dst.any) return RiftTravelResult::NotNear;
    const auto charge = std::find_if(chargeItems.begin(), chargeItems.end(), [&inv](const std::string& c) { return inv.count(c) > 0; });
    if (charge == chargeItems.end()) return RiftTravelResult::NoCharge;
    inv.remove(*charge, 1);
    out.destDir = dst.dir;
    out.destLocal = Vector3Scale(dst.dir, pf->radius + pf->elevation(dst.dir));
    return RiftTravelResult::Travelled;
}

SiteEntry Structures_EntryFor(bool ruin, bool dungeon, float groundDistance, float depth) {
    if (dungeon && groundDistance < 40.0f && depth > 4.0f) return SiteEntry::Dungeon;
    if (ruin && groundDistance < 8.0f && fabsf(depth) < 8.0f) return SiteEntry::Ruin;
    return SiteEntry::None;
}

SiteEntry Structures_EntryAt(const Planetoid& body, Vector3 local) {
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf || Vector3Length(local) < 1.0f) return SiteEntry::None;
    const Vector3 up = Vector3Normalize(local);
    const float depth = pf->radius + pf->elevation(up) - Vector3Length(local);
    std::vector<SiteInfo> near;
    Structures_SitesNear(body, local, 80.0f, near); // from the seed: a joined client has no built-site list
    for (const SiteInfo& s : near) {
        const Vector3 dir = Vector3Normalize(s.at);
        const float ground = GroundDistance(dir, up, pf->radius);
        const SiteEntry e = Structures_EntryFor(s.kind == "ruin", s.dungeon, ground, depth);
        if (e != SiteEntry::None) return e;
    }
    return SiteEntry::None;
}

int Structures_SitesNear(const Planetoid& body, Vector3 local, float range, std::vector<SiteInfo>& out) {
    out.clear();
    Ensure();
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf) return 0;
    const Vector3 up = Vector3Normalize(local);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, up);
    std::unordered_set<uint64_t> seen;
    auto add = [&](const Site& s) {
        if (!s.any) return;
        const Vector3 p = Vector3Scale(s.dir, pf->radius + pf->elevation(s.dir));
        const float d = Vector3Distance(p, local);
        if (d > range) return;
        const Set& S = sets[s.set];
        uint32_t dh = Hash((uint64_t)s.seed ^ 0xd0d0ull);
        const bool dungeon = S.dungeon > 0.0f && DungeonsOn() && Unit(dh) < S.dungeon; // (as Build's roll)
        out.push_back({ p, S.name, S.kind, dungeon, d });
    };
    const int R = (int)ceilf(range / (kTile * 0.5f)) + 1; // (#1854) half-tile samples, as NearestSite
    for (int a = -R; a <= R; ++a)
        for (int b = -R; b <= R; ++b) {
            Vector3 centre;
            const uint64_t tile = TileOf(Vector3Normalize(Vector3Add(up, Vector3Add(Vector3Scale(t1, a * kTile * 0.5f / pf->radius), Vector3Scale(t2, b * kTile * 0.5f / pf->radius)))), pf->radius, &centre);
            if (!seen.insert(tile).second) continue;
            add(SiteOf(*pf, tile, centre, pf->radius, StartOf(*pf, body.seed), body.name));
        }
    for (int k = 0; k < 2; ++k) add(RingSite(*pf, StartOf(*pf, body.seed), k)); // and the ring sites near the start
    for (int k = 0; k < 2; ++k) add(RiftEnd(*pf, StartOf(*pf, body.seed), k, body.name)); // and the rift ends (#3804)
    add(GateSite(*pf, StartOf(*pf, body.seed), body.name)); // and the ancient gate (#3861)
    for (int k = 0, n = PrecursorCount(body.name); k < n; ++k) // (#3822) and the precursor sites
        add(SiteOf(*pf, kPrecursorTile + (uint64_t)k, up, pf->radius, StartOf(*pf, body.seed), body.name));
    std::sort(out.begin(), out.end(), [](const SiteInfo& x, const SiteInfo& y) { return x.distance < y.distance; });
    out.erase(std::unique(out.begin(), out.end(), [](const SiteInfo& x, const SiteInfo& y) { return Vector3Distance(x.at, y.at) < 1.0f; }), out.end());
    return (int)out.size();
}

bool Structures_Test(Scene& world, Planetoid& body, Vector3 nearLocal) {
    // Every set built 30 m from the player on each side (forced: slope and nearby plots ignored), each turned a
    // different way; then the loot filled (the chests are within reach). Checks: parts placed (allowing for decay),
    // one chest each with pending loot, turned footprints the same shape.
    Ensure();
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf || sets.empty()) { printf("bench: structures: no sets or no planet -> FAIL\n"); return false; }
    const Vector3 up = Vector3Normalize(nearLocal);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    noDungeons = true; // the surface sets only (--test-dungeon builds one)
    bool ok = true;
    const size_t pending0 = pending.size();
    for (int i = 0; i < (int)sets.size(); ++i) {
        Site s; s.any = true; s.set = i; s.quarters = i & 3; s.seed = 1234u + i;
        const Vector3 t2 = Vector3CrossProduct(t1, up); // four sides of the player, 30 m out (chests report only near the player)
        const Vector3 side = i % 4 == 0 ? t1 : i % 4 == 1 ? Vector3Negate(t1) : i % 4 == 2 ? t2 : Vector3Negate(t2); // (was i == 0.. 3: sets 5 on all went to one side, on top of each other)
        s.dir = Vector3Normalize(Vector3Add(up, Vector3Scale(side, (30.0f + 22.0f * (i / 4)) / pf->radius))); // 22 m apart: the camps and the farmstead are ~12 m across
        const int placed = BuildSite(&world, body, *pf, kRingTile + 100 + (uint64_t)i, s, true); // (a test tile id: never a real one)
        // Turning keeps the shape: the footprint cells of the turned set are the turned cells of the set.
        std::vector<std::pair<Int3, CellShape>> fp;
        std::unordered_set<Int3> a, b;
        // Cells turn about the corner, (x, y, z) -> (z, y, -x-1); origins turn as vectors (Turned).
        for (const Part& p : sets[i].parts) {
            Footprint(p, fp);
            for (auto& c : fp) { Int3 q = c.first; for (int k = 0; k < s.quarters; ++k) q = { q.z, q.y, -q.x - 1 }; a.insert(q); }
            Footprint(Turned(p, s.quarters), fp);
            for (auto& c : fp) b.insert(c.first);
        }
        const bool rigid = a == b;
        const int expect = (int)sets[i].parts.size();
        const bool good = placed >= expect * (1.0f - sets[i].decay * 1.7f) - 1 && rigid;
        printf("bench: structures: %s (%s): %d of %d parts placed (decay %.2f), turned %d quarters, rigid %d\n", sets[i].name.c_str(), sets[i].kind.c_str(), placed, expect, sets[i].decay, s.quarters, (int)rigid);
        ok = ok && good;
    }
    noDungeons = false;
    for (size_t k = pending0; k < pending.size(); ++k) testFilled.push_back({ pending[k].plot, pending[k].part });
    const int chests = (int)(pending.size() - pending0);
    int lootCount = 0;
    for (size_t k = pending0; k < pending.size(); ++k) lootCount += (int)lootTables[pending[k].table].size();
    printf("bench: structures: %d sets, %d chests with loot waiting (%d table entries), %zu loot tables\n", (int)sets.size(), chests, lootCount, lootTables.size());
    (void)world;
    return ok && chests == Structures_ChestSetCount() && lootCount > 0;
}


void Structures_TestFill(Planetoid& body) { // fill every pending chest on this body now (the test's approach)
    Ensure();
    for (size_t i = 0; i < pending.size();) {
        if (pending[i].body != body.name) { ++i; continue; }
        FillLoot(body, pending[i]);

        pending.erase(pending.begin() + i);
    }
}
int Structures_TestCheck(Planetoid& body, int& items) { // chests filled by the test that hold something now
    int n = 0; items = 0;
    for (auto& c : testFilled) {
        const auto contents = Factory::ChestContents(body.id, c.first, c.second);
        int k = 0; for (auto& s : contents) k += s.second;
        if (k > 0) ++n;
        printf("bench: structures: chest plot %u part %d holds %d (%zu kinds)\n", c.first, c.second, k, contents.size());
        items += k;
    }
    return n;
}
std::string Structures_PlacesText(bool discoveredOnly) {
    // The Help tab's Places (#164): one paragraph per kind of site, only the kinds found when "Discovered only" is on.
    static const std::pair<const char*, const char*> kKinds[] = {
        { "camp", "Camps: lean-tos round a cold fire, left by whoever passed before. A chest of supplies; at a hunter's camp, hides and meat, and the thornbacks that drove the hunters off." },
        { "ruin", "Ruins: what is left of an earlier people - watchtowers, house walls, farmsteads, desert shrines. Built in the stone of their biome, half fallen, with a chest inside. Their stone and planks can be broken for materials." },
        { "wreck", "Crash sites: wreckage of a lander, scattered over a scorched patch. Tech parts in its chest: plates, wire, circuits, sometimes a power cell." },
        { "wonder", "Wonders: stone circles, crystal geodes, sinkholes. Odd places where the ground holds something - gems, quartz, a long fall." },
        { "gate", "Ancient gates: a broken frame of black stone, left by whoever built here long before. It is dormant: it does not work, and there is nothing to repair." },
    };
    Ensure();
    std::string out;
    int shown = 0;
    for (const auto& k : kKinds) {
        if (discoveredOnly && !foundKinds.count(k.first)) continue;
        out += k.second; out += "\n\n"; ++shown;
    }
    if (discoveredOnly && shown < (int)(sizeof kKinds / sizeof kKinds[0])) out += TextFormat("(%d kinds of place not found yet.)", (int)(sizeof kKinds / sizeof kKinds[0]) - shown);
    return out;
}

const char* Structures_LastSkip() { return lastSkip; }

bool Structures_TestRuinGate(const Planetoid& body, bool fresh, RuinGateInfo& out) {
    out = RuinGateInfo{};
    Ensure();
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf) return false;
    const Vector3 start = StartOf(*pf, body.seed);
    const Site s = fresh ? FindGateSite(*pf, start, body.name) : GateSite(*pf, start, body.name); // fresh: recomputed, not the cache
    if (!s.any) return false;
    out.dir = s.dir; out.quarters = s.quarters; out.name = sets[s.set].name; out.start = start;
    out.at = Vector3Scale(s.dir, pf->radius + pf->elevation(s.dir));
    out.biome = BiomeName(pf->biomeAt(s.dir, pf->elevation(s.dir)));
    out.fromStart = GroundDistance(s.dir, start, pf->radius);
    for (int k = 0; k < 2; ++k)
        if (const Site r = RiftEnd(*pf, start, k, body.name); r.any) out.fromRiftEnd = std::min(out.fromRiftEnd, GroundDistance(r.dir, s.dir, pf->radius));
    Vector3 t1, t2; TangentAxes(s.dir, t1, t2);
    const float reach = 0.5f * kCellSize * std::max(sets[s.set].size.x, sets[s.set].size.z) + kWaterMargin;
    for (int i = 0; i < 25; ++i) { // the footprint and its water margin
        const float u = (float)(i % 5 - 2) * 0.5f * reach / pf->radius, v = (float)(i / 5 - 2) * 0.5f * reach / pf->radius;
        out.wet += Wet(*pf, Vector3Normalize(Vector3Add(s.dir, Vector3Add(Vector3Scale(t1, u), Vector3Scale(t2, v))))) ? 1 : 0;
    }
    for (const BuiltSite& b : builtSites) out.built = out.built || (b.body == body.name && b.tile == kGateTile);
    out.held = blockedMarks.count(body.name + out.name + ": something stands there") != 0;
    out.found = foundTiles[body.name].count(kGateTile) != 0;
    return true;
}

std::vector<StructureInterior> Structures_TestInteriors(Scene& world, Planetoid& body, Vector3 nearLocal) {
    // (#1637) Each set that stands on the ground (not the wonders, which shape their own) built forced 40 m apart round the
    // player, each on the side of a hill raised beside it (a sphere of ground 9 m across, its centre 7 m to one side and a
    // metre down): the hill reaches into the rooms. Then every cell inside the walls (the parts' bounds inset a cell) with no
    // part in it must be air. (#5414) A planned (pool) build's bounds are not its walls (eaves, an L plan's empty corner,
    // the ground battered up to the walls): inside is SiteInteriorRects of the placed foot rows, as BuildSite cuts it.
    std::vector<StructureInterior> out;
    Ensure();
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf) return out;
    const Vector3 up = Vector3Normalize(nearLocal);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, up);
    noDungeons = true;
    int k = 0;
    for (int i = 0; i < (int)sets.size(); ++i) {
        if (!sets[i].carves.empty() || sets[i].yOffset != 0) continue;
        const float ang = 0.9f * (float)k, dist = 40.0f + 30.0f * (float)(k / 7);
        ++k;
        const Vector3 side = Vector3Add(Vector3Scale(t1, cosf(ang)), Vector3Scale(t2, sinf(ang)));
        Site s; s.any = true; s.set = i; s.quarters = i & 3; s.seed = 4321u + i;
        s.dir = Vector3Normalize(Vector3Add(up, Vector3Scale(side, dist / pf->radius)));
        const Vector3 ground = Vector3Scale(s.dir, pf->radius + pf->elevation(s.dir));
        const Vector3 hillAt = Vector3Add(ground, Vector3Add(Vector3Scale(Vector3Normalize(Vector3CrossProduct(side, s.dir)), 7.0f), Vector3Scale(s.dir, -1.0f)));
        TerrainEdit hill{ hillAt, 4.5f, 0.0f };
        hill.fill = true;
        ApplyTerrainEdit(body, hill, EditCause::Structure);
        StructureInterior r; r.set = sets[i].name;
        if (BuildSite(&world, body, *pf, kRingTile + 300 + (uint64_t)i, s, true) < 0 || !body.plots) { r.cells = -1; r.skip = lastSkip; out.push_back(r); continue; }
        Plot* plot = body.plots->byId(lastSitePlot); // (the plot it was built on)
        if (!plot || plot->parts.empty()) { r.cells = -1; r.skip = "no plot or parts there"; out.push_back(r); continue; }
        Int3 lo{ 1 << 20, 1 << 20, 1 << 20 }, hi{ -(1 << 20), -(1 << 20), -(1 << 20) };
        std::vector<std::pair<Int3, CellShape>> fp;
        for (const Part& p : plot->parts) { Footprint(p, fp); for (auto& c : fp) { if (c.first.y < lastSiteFloorY) continue; lo = { std::min(lo.x, c.first.x), std::min(lo.y, c.first.y), std::min(lo.z, c.first.z) }; hi = { std::max(hi.x, c.first.x), std::max(hi.y, c.first.y), std::max(hi.z, c.first.z) }; } }
        const bool planned = !sets[i].pool.empty();
        r.planned = planned;
        std::vector<SiteRect> walls;
        if (planned) {
            const int w = hi.x - lo.x + 1, h = hi.z - lo.z + 1;
            std::vector<uint8_t> wall((size_t)w * (size_t)h, 0);
            for (const Part& p : plot->parts) { Footprint(p, fp); for (auto& c : fp) if (c.first.y >= lo.y && c.first.y <= lo.y + 1) wall[(c.first.x - lo.x) + (c.first.z - lo.z) * w] = 1; }
            walls = SiteInteriorRects(wall, w, h);
        }
        for (int x = lo.x + 1; x < hi.x; ++x)
            for (int z = lo.z + 1; z < hi.z; ++z) {
                const bool inside = !planned || std::any_of(walls.begin(), walls.end(), [&](const SiteRect& a) { return x - lo.x >= a.x0 && x - lo.x <= a.x1 && z - lo.z >= a.z0 && z - lo.z <= a.z1; });
                for (int y = lo.y; y <= hi.y; ++y) {
                    if (plot->partAt({ x, y, z }) >= 0) continue;
                    const Vector3 c = plot->toBody({ (x + 0.5f) * kCellSize, (y + 0.5f) * kCellSize, (z + 0.5f) * kCellSize });
                    const bool solid = body.densityAt(c) >= ISO_LEVEL;
                    if (!inside) { if (solid) ++r.outside; continue; }
                    ++r.cells;
                    if (solid) ++r.solid;
                }
            }
        out.push_back(r);
    }
    noDungeons = false;
    return out;
}

std::vector<StructurePlanResult> Structures_TestPlans(Scene& world, Planetoid& body, Vector3 nearLocal, int maxPlans) {
    // (#3159) Up to maxPlans pool-set plans (planned_ruin, planned_camp) built forced round a point; per plan:
    // parts placed, interior cells that are solid ground, chests filled, validator issues ("V3: ...").
    std::vector<StructurePlanResult> out;
    Ensure();
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf || maxPlans <= 0) return out;
    int ruinSet = -1, campSet = -1;
    for (int i = 0; i < (int)sets.size(); ++i) {
        if (sets[i].pool == "ruin") ruinSet = i;
        else if (sets[i].pool == "camp") campSet = i;
    }
    if (ruinSet < 0 && campSet < 0) return out;
    const Vector3 up = Vector3Normalize(nearLocal);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, up);
    noDungeons = true;
    int k = 0;
    for (int i = 0; i < maxPlans; ++i) {
        int si = (i & 1) ? campSet : ruinSet;
        if (si < 0) si = (i & 1) ? ruinSet : campSet;
        if (si < 0) continue;
        const Set& S = sets[si];
        const uint32_t h = Hash((uint64_t)(i + 1));
        const int plan = PickPlan(S, h);
        const float ang = 0.9f * (float)k, dist = 40.0f + 30.0f * (float)(k / 7);
        ++k;
        const Vector3 side = Vector3Add(Vector3Scale(t1, cosf(ang)), Vector3Scale(t2, sinf(ang)));
        Site s; s.any = true; s.set = si; s.plan = plan; s.quarters = i & 3; s.seed = h;
        s.dir = Vector3Normalize(Vector3Add(up, Vector3Scale(side, dist / pf->radius)));
        const Vector3 ground = Vector3Scale(s.dir, pf->radius + pf->elevation(s.dir));
        const Vector3 hillAt = Vector3Add(ground, Vector3Add(Vector3Scale(Vector3Normalize(Vector3CrossProduct(side, s.dir)), 7.0f), Vector3Scale(s.dir, -1.0f)));
        TerrainEdit hill{ hillAt, 4.5f, 0.0f };
        hill.fill = true;
        ApplyTerrainEdit(body, hill);
        const size_t p0 = pending.size();
        const int placed = BuildSite(&world, body, *pf, kRingTile + 400 + (uint64_t)i, s, true);
        Plot* plot = placed >= 0 && body.plots ? body.plots->byId(lastSitePlot) : nullptr;
        if (placed < 0 || !plot || plot->parts.empty()) continue;
        StructurePlanResult r;
        r.set = S.name;
        r.plan = plan;
        r.parts = placed;
        Int3 lo{ 1 << 20, 1 << 20, 1 << 20 }, hi{ -(1 << 20), -(1 << 20), -(1 << 20) };
        std::vector<std::pair<Int3, CellShape>> fp;
        for (const Part& p : plot->parts) { Footprint(p, fp); for (auto& c : fp) { if (c.first.y < lastSiteFloorY) { if (IsSiteFloorPart(p)) ++r.floorCells; continue; } lo = { std::min(lo.x, c.first.x), std::min(lo.y, c.first.y), std::min(lo.z, c.first.z) }; hi = { std::max(hi.x, c.first.x), std::max(hi.y, c.first.y), std::max(hi.z, c.first.z) }; } }
        r.plot = plot->id;
        r.centerLocal = plot->toBody({ (lo.x + hi.x + 1) * 0.5f * kCellSize, (float)lo.y * kCellSize, (lo.z + hi.z + 1) * 0.5f * kCellSize });
        // Inside the walls only, as BuildSite cuts a pool build (SiteInteriorRects): elsewhere in the parts' bounds (under the
        // eaves, an L plan's empty corner) the hill is left as a batter.
        const int roomW = hi.x - lo.x + 1, roomD = hi.z - lo.z + 1;
        std::vector<uint8_t> wall((size_t)roomW * (size_t)roomD, 0);
        for (const Part& p : plot->parts) { Footprint(p, fp); for (auto& c : fp) if (c.first.y == lo.y || c.first.y == lo.y + 1) wall[(size_t)(c.first.x - lo.x) + (size_t)(c.first.z - lo.z) * roomW] = 1; }
        const std::vector<SiteRect> rooms = SiteInteriorRects(wall, roomW, roomD);
        for (const SiteRect& q : rooms)
            for (int x = lo.x + q.x0; x <= lo.x + q.x1; ++x)
                for (int z = lo.z + q.z0; z <= lo.z + q.z1; ++z)
                    for (int y = lo.y; y <= hi.y; ++y) {
                        if (plot->partAt({ x, y, z }) >= 0) continue;
                        const Vector3 c = plot->toBody({ (x + 0.5f) * kCellSize, (y + 0.5f) * kCellSize, (z + 0.5f) * kCellSize });
                        if (body.densityAt(c) >= ISO_LEVEL) ++r.groundInside;
                    }
        if (rooms.empty()) r.groundInside = -1; // no enclosed column: the check must not pass on nothing
        std::vector<std::pair<std::string, Int3>> loots;
        for (size_t j = p0; j < pending.size(); ++j) loots.push_back({ pending[j].table, plot->parts[pending[j].part].origin });
        for (size_t j = p0; j < pending.size(); ++j) {
            FillLoot(body, pending[j]);
            r.chests.push_back(pending[j].part);
        }
        pending.erase(pending.begin() + (long)p0, pending.end());
        std::vector<Part> local = plot->parts; // (plan space: the floor at y 0, the corner at 0, as the validator wants it)
        local.erase(std::remove_if(local.begin(), local.end(), [](const Part& p) { std::vector<std::pair<Int3, CellShape>> c; Plot::Footprint(p, c); return IsSiteFloorPart(p) || c[0].first.y < lastSiteFloorY; }), local.end()); // (#3979)
        for (Part& p : local) p.origin = { p.origin.x - lo.x, p.origin.y - lo.y, p.origin.z - lo.z };
        for (auto& l : loots) l.second = { l.second.x - lo.x, l.second.y - lo.y, l.second.z - lo.z };
        std::vector<SpIssue> iss;
        StructPlan_ValidateParts(local, loots, S.kind, iss);
        for (const SpIssue& q : iss) r.issues.push_back(q.validator + ": " + q.message);
        out.push_back(r);
    }
    noDungeons = false;
    return out;
}

std::vector<StructurePlanResult> Structures_TestGalleryV2(Scene& world, Planetoid& body, Vector3 nearLocal, int n) {
    // (#3244 E15) Up to n v2 buildings round a point (one per kind, cultures cycling), each built with StructPlan_BuildV2
    // and forced into BuildSite; per building the fields of Structures_TestPlans except chests.
    std::vector<StructurePlanResult> out;
    Ensure();
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf || n <= 0) return out;
    int ruinSet = -1;
    for (int i = 0; i < (int)sets.size(); ++i) {
        if (sets[i].pool == "ruin") { ruinSet = i; break; }
    }
    if (ruinSet < 0) return out;
    const Vector3 up = Vector3Normalize(nearLocal);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, up);
    noDungeons = true;
    static const char* kGalleryKinds[] = { "cottage", "hall", "hab", "depot", "temple", "workshop" };
    int k = 0;
    for (int i = 0; i < n; ++i) {
        const bool twoStorey = i >= 12; // (#3244, manual edit, gallery) 12: a 2-storey medieval cottage, 13: a 2-storey steampunk hall
        const char* kindName = twoStorey ? (i == 12 ? "cottage" : "hall") : kGalleryKinds[i % 6];
        const StructKind* kd = StructKind_Get(kindName);
        if (kd == nullptr) continue;
        std::vector<std::string> cultures;
        for (const std::string& c : kd->cultures) if (StructStyle_Get(c) != nullptr) cultures.push_back(c);
        if (cultures.empty()) continue;
        SiteBrief brief;
        brief.building = kindName; brief.culture = cultures[(i / 6) % (int)cultures.size()];
        if (twoStorey) brief.culture = i == 12 ? "medieval" : "steampunk";
        brief.size = i < 6 ? "small" : "medium"; brief.storeys = twoStorey ? 2 : kd->storeysMin;
        static const float kGalleryWear[] = { 0.f, 0.4f, 0.85f }; // (#3244 E12) design R6: wear 0 / 0.4 / 0.85, every kind shown at two
        brief.wear = i >= 6 ? 0.f : kGalleryWear[1 + i % 2]; // (#3244 D6) the medium row is unworn so the detail shows; the small row wears 0.4 / 0.85 (manual edit, gallery tuning)
        uint32_t h = Hash((uint64_t)(i + 1));
        SpBuilt built; std::vector<SpIssue> iss;
        // (#3244 D4, manual edit, gallery tuning) the unworn medium medieval / steampunk buildings take the first seed
        // (of 60) whose plan holds a chimney or smokestack that was built (Column blocks), so one shows on camera.
        const bool wantStack = i >= 6 && (brief.culture == "medieval" || brief.culture == "steampunk");
        bool okBuilt = false;
        for (int t = 0; t < (wantStack || twoStorey ? 60 : 1) && !okBuilt; ++t) {
            const uint32_t ht = Hash((uint64_t)(i + 1) + 1000ull * (uint64_t)t);
            // (#3244 part 11) 12 wants a plan with feature jetty, 13 one with feature gantry, so both show on camera
            const char* wantFeature = i == 12 ? "jetty" : i == 13 ? "gantry" : nullptr;
            if (wantFeature && t + 1 < 60) {
                StructPlan fp0; std::string ferr;
                if (!StructPlan_Parse(StructPlan_RuleWriteV2(brief, ht), fp0, ferr)) continue;
                if (std::find(fp0.features.begin(), fp0.features.end(), std::string(wantFeature)) == fp0.features.end()) continue;
            }
            SpBuilt tb; std::vector<SpIssue> ti;
            if (!StructPlan_BuildV2(brief, ht, tb, ti)) continue;
            int stackN = 0, deckN = 0;
            for (size_t bi = 0; bi < tb.parts.size() && bi < tb.roles.size(); ++bi) {
                if ((tb.parts[bi].type == PartType::Block || tb.parts[bi].type == PartType::Cube) && tb.roles[bi] == SpRole::Column) ++stackN;
                if (tb.parts[bi].type == PartType::Slab2 && tb.roles[bi] == SpRole::Trim) ++deckN; // (a balcony deck)
            }
            if (twoStorey && deckN == 0 && t + 1 < 60) continue;
            if (wantStack && stackN == 0 && t + 1 < 60) continue;
            built = tb; iss = ti; h = ht; okBuilt = true;
        }
        if (!okBuilt) continue;
        // (#3244 part 12) RAYLIBGAME_GALLERY_DUMP=<index>: print that building's parts (plan cells, before turning), to name what a frame shows
        if (const char* dumpEnv = getenv("RAYLIBGAME_GALLERY_DUMP"); dumpEnv && *dumpEnv && atoi(dumpEnv) == i)
            for (size_t bi = 0; bi < built.parts.size(); ++bi) {
                const Part& bp = built.parts[bi];
                printf("gdump %d type=%s at=%d,%d,%d orient=%d material=%d role=%d\n", i, PartName(bp.type), bp.origin.x, bp.origin.y, bp.origin.z,
                       (int)bp.orient, (int)bp.material, bi < built.roles.size() ? (int)built.roles[bi] : -1);
            }
        const float ang = 0.9f * (float)k, dist = 40.0f + 30.0f * (float)(k / 7);
        ++k;
        const Vector3 side = Vector3Add(Vector3Scale(t1, cosf(ang)), Vector3Scale(t2, sinf(ang)));
        Site s; s.any = true; s.set = ruinSet; s.plan = -1; s.quarters = i & 3; s.seed = h;
        s.dir = Vector3Normalize(Vector3Add(up, Vector3Scale(side, dist / pf->radius)));
        const size_t p0 = pending.size();
        if (getenv("RAYLIBGAME_GALLERY_HOLE")) { // (#3979) broken ground under the side the close frames look from
            const Vector3 at = Vector3Scale(s.dir, pf->radius + pf->elevation(s.dir) - 1.0f);
            TerrainEdit hole{ Vector3Add(at, Vector3Scale(Vector3Normalize(Vector3CrossProduct(s.dir, Vector3{ 0, 1, 0 })), 4.0f)), 5.0f, 0.0f };
            hole.carve = true;
            ApplyTerrainEdit(body, hole, EditCause::Structure);
        }
        forcedBuilt = &built;
        const int placed = BuildSite(&world, body, *pf, kRingTile + 500 + (uint64_t)i, s, true);
        forcedBuilt = nullptr;
        if (pending.size() > p0) pending.erase(pending.begin() + (long)p0, pending.end()); // the gallery's chests stay empty: no FillLoot (#3244 E15)
        Plot* plot = placed >= 0 && body.plots ? body.plots->byId(lastSitePlot) : nullptr;
        if (placed < 0 || !plot || plot->parts.empty()) continue;
        StructurePlanResult r;
        r.set = std::string(kindName) + "/" + brief.culture + TextFormat(" w%.2f", brief.wear);
        { int low = 0; for (const Part& bp : built.parts) if (bp.type == PartType::SlopeLow) ++low; // (#3244) low-pitch roof wedges in the building
          r.set += TextFormat(" low-roof-wedges=%d", low);
          int stack = 0; for (size_t bi = 0; bi < built.parts.size() && bi < built.roles.size(); ++bi) if ((built.parts[bi].type == PartType::Block || built.parts[bi].type == PartType::Cube) && built.roles[bi] == SpRole::Column) ++stack;
          r.set += TextFormat(" column-blocks=%d", stack); } // (manual edit, gallery log: chimney / smokestack check)
        r.plan = i;
        r.parts = placed;
        Int3 lo{ 1 << 20, 1 << 20, 1 << 20 }, hi{ -(1 << 20), -(1 << 20), -(1 << 20) };
        std::vector<std::pair<Int3, CellShape>> fp;
        for (const Part& p : plot->parts) { Footprint(p, fp); for (auto& c : fp) { if (c.first.y < lastSiteFloorY) { if (IsSiteFloorPart(p)) ++r.floorCells; continue; } lo = { std::min(lo.x, c.first.x), std::min(lo.y, c.first.y), std::min(lo.z, c.first.z) }; hi = { std::max(hi.x, c.first.x), std::max(hi.y, c.first.y), std::max(hi.z, c.first.z) }; } }
        r.plot = plot->id;
        r.centerLocal = plot->toBody({ (lo.x + hi.x + 1) * 0.5f * kCellSize, (float)lo.y * kCellSize, (lo.z + hi.z + 1) * 0.5f * kCellSize });
        r.halfSpan = 0.5f * (float)std::max(hi.x - lo.x + 1, hi.z - lo.z + 1) * kCellSize;
        { // (#3563) gallery log: this building's size class, its part box in metres, one full mesh rebuild of its plot in ms, and the bytes its parts take in a save (PlotSet::save's line per part)
            double meshMs = -1.0;
            if (IsWindowReady()) {
                plot->remeshAll();
                const double t0 = GetTime();
                plot->rebuildNow(pf);
                meshMs = (GetTime() - t0) * 1000.0;
            }
            int saveBytes = 0;
            for (const Part& sp : plot->parts)
                saveBytes += sp.type == PartType::Count ? 3 : snprintf(nullptr, 0, "%d %d %d %d %d %d\n", (int)sp.type, sp.origin.x, sp.origin.y, sp.origin.z, (int)sp.orient, (int)sp.material);
            r.set += TextFormat(" size=%s box=%.1fx%.1fx%.1fm mesh-ms=%.1f save-bytes=%d", brief.size.c_str(), (float)(hi.x - lo.x + 1) * kCellSize,
                                (float)(hi.z - lo.z + 1) * kCellSize, (float)(hi.y - lo.y + 1) * kCellSize, meshMs, saveBytes);
        }
        // (#3244 part 11) the first door arch and ground-floor window on an outside wall (nothing 2-2.5 m in front of them), with the outward side, for the close-ups
        auto axisOf = [&](Int3 c) -> Int3 {
            const float dx = (c.x + 0.5f - (lo.x + hi.x + 1) * 0.5f) / (float)(hi.x - lo.x + 1);
            const float dz = (c.z + 0.5f - (lo.z + hi.z + 1) * 0.5f) / (float)(hi.z - lo.z + 1);
            return fabsf(dx) > fabsf(dz) ? Int3{ dx > 0 ? 1 : -1, 0, 0 } : Int3{ 0, 0, dz > 0 ? 1 : -1 };
        };
        auto outward = [&](Int3 c) {
            const Int3 a = axisOf(c);
            const Vector3 p0 = plot->toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize });
            const Vector3 p1 = plot->toBody({ (c.x + a.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + a.z + 0.5f) * kCellSize });
            return std::make_pair(p0, Vector3Normalize(Vector3Subtract(p1, p0)));
        };
        int bestDoor = -1000, doorClear = -1, doorArches = 0;
        for (const Part& p : plot->parts) {
            Footprint(p, fp);
            if (fp.empty()) continue;
            if (fp[0].first.y - lo.y >= 6) continue; // (ground floor only)
            const Int3 a = axisOf(fp[0].first), c = fp[0].first;
            const bool outside = plot->partAt({ c.x + 4 * a.x, c.y, c.z + 4 * a.z }) < 0 && plot->partAt({ c.x + 5 * a.x, c.y, c.z + 5 * a.z }) < 0; // (nothing 2-2.5 m out: an outside wall)
            if (p.type == PartType::Arch) {
                ++doorArches;
                // c is the arch's first cell (the door head row). Try the four horizontal directions: the way out is the one
                // with the most free space in front (a lane 5 cells wide) and nothing overhead (inside, the roof and floors are overhead).
                static const Int3 kDirs[4] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
                bool gap = true; // a door: nothing in the three cells under the arch (a window has its panes there)
                for (int dy = 1; dy <= 3; ++dy) if (plot->partAt({ c.x, c.y - dy, c.z }) >= 0) gap = false;
                if (gap) for (const Int3& d : kDirs) {
                    const Int3 s{ d.z, 0, d.x }; // sideways
                    bool indoors = false; // the other side of the door is a room: something overhead 2-3 m behind the arch
                    for (int k = 4; k <= 6 && !indoors; ++k)
                        for (int dy = 1; dy <= 14 && !indoors; ++dy)
                            if (plot->partAt({ c.x - k * d.x, c.y + dy, c.z - k * d.z }) >= 0) indoors = true;
                    if (!indoors) continue;
                    bool through = true; // a doorway is open through the wall's two cell layers (a window has its panes in one of them)
                    for (int dy = 1; dy <= 2 && through; ++dy)
                        for (int j = -1; j <= 1 && through; ++j)
                            if (plot->partAt({ c.x + j * d.x, c.y - dy, c.z + j * d.z }) >= 0) through = false;
                    if (!through) continue;
                    auto freeCell = [&](Int3 q) {
                        if (plot->partAt(q) >= 0) return false;
                        return body.densityAt(plot->toBody({ (q.x + 0.5f) * kCellSize, (q.y + 0.5f) * kCellSize, (q.z + 0.5f) * kCellSize })) < ISO_LEVEL; // (no bank)
                    };
                    int clear = 0; // cells of free space straight out, in the band from 1 m under the door head to the head
                    for (int k = 1; k <= 12; ++k) {
                        bool blocked = false;
                        for (int dy = -2; dy <= 0 && !blocked; ++dy)
                            for (int w = (k >= 3 ? -2 : 0); w <= (k >= 3 ? 2 : 0) && !blocked; ++w) // (the lane widens 1 m out from the wall)
                                if (!freeCell({ c.x + k * d.x + w * s.x, c.y + dy, c.z + k * d.z + w * s.z })) blocked = true;
                        if (blocked) break;
                        clear = k;
                    }
                    bool overhead = false; // a part over the way out (a roof, a gantry, a balcony): the wall's own thickness and its eave are overhead out to 1.5 m
                    for (int k = 4; k <= clear && !overhead; ++k)
                        for (int dy = 1; dy <= 14 && !overhead; ++dy)
                            if (plot->partAt({ c.x + k * d.x, c.y + dy, c.z + k * d.z }) >= 0) overhead = true;
                    const int score = clear - (overhead ? 20 : 0);
                    if (score > bestDoor) {
                        bestDoor = score;
                        doorClear = clear;
                        const Vector3 p0 = plot->toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize });
                        const Vector3 p1 = plot->toBody({ (c.x + d.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + d.z + 0.5f) * kCellSize });
                        r.hasDoor = true; r.doorLocal = p0; r.doorOut = Vector3Normalize(Vector3Subtract(p1, p0));
                        r.doorDist = std::clamp(0.5f * (float)clear - 0.5f, 2.0f, 6.0f);
                    }
                }
            }
            if (!r.hasWindow && p.type == PartType::Pane2 && outside) { auto o = outward(fp[0].first); r.hasWindow = true; r.windowLocal = o.first; r.windowOut = o.second; }
        }
        r.set += TextFormat(" door-arches=%d door-clear=%d", doorArches, doorClear); // (gallery log: -1 = no doorway found)
        for (int x = lo.x + 1; x < hi.x; ++x)
            for (int z = lo.z + 1; z < hi.z; ++z)
                for (int y = lo.y; y <= hi.y; ++y) {
                    if (plot->partAt({ x, y, z }) >= 0) continue;
                    const Vector3 c = plot->toBody({ (x + 0.5f) * kCellSize, (y + 0.5f) * kCellSize, (z + 0.5f) * kCellSize });
                    if (body.densityAt(c) >= ISO_LEVEL) ++r.groundInside;
                }
        std::vector<std::pair<std::string, Int3>> loots;
        std::vector<Part> local = plot->parts; // (plan space: the floor at y 0, the corner at 0, as the validator wants it)
        local.erase(std::remove_if(local.begin(), local.end(), [](const Part& p) { std::vector<std::pair<Int3, CellShape>> c; Plot::Footprint(p, c); return IsSiteFloorPart(p) || c[0].first.y < lastSiteFloorY; }), local.end()); // (#3979)
        for (Part& p : local) p.origin = { p.origin.x - lo.x, p.origin.y - lo.y, p.origin.z - lo.z };
        std::vector<SpIssue> vissues;
        StructPlan_ValidateParts(local, loots, kd->name, vissues, brief.size);
        for (const SpIssue& q : vissues) r.issues.push_back(q.validator + ": " + q.message);
        out.push_back(r);
    }
    noDungeons = false;
    return out;
}

int Structures_TestPlanChests(Planetoid& body, const StructurePlanResult& r) {
    int n = 0;
    for (int part : r.chests) {
        int k = 0;
        for (const auto& sv : Factory::ChestContents(body.id, r.plot, part)) k += sv.second;
        if (k > 0) ++n;
    }
    return n;
}

bool Structures_TestDungeon(Scene& world, Planetoid& body, Vector3 nearLocal, Vector3& eye, Vector3& target) {
    // A ruined watchtower with its dungeon forced, 40 m from the player (#719), built at once. Checks: 2-3 floors down to
    // ~30 m, 4-12 rooms; the air (density under ISO) at every room's middle, every corridor's middle, along the ramp and the
    // stairs; a door (two gates) in every doorway, all placed; the traps planned all placed; one dungeon_rare chest waiting.
    // Tries a few seeds for one with both kinds of trap. eye/target (body-local): a view across the first room by its torch.
    Ensure();
    if (!DungeonsOn()) { printf("bench: dungeon: RAYLIBGAME_DUNGEONS=0: off -> SKIP\n"); return true; }
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    int set = -1;
    for (int i = 0; i < (int)sets.size(); ++i) if (sets[i].name == "Ruined watchtower") set = i;
    if (!pf || set < 0) { printf("bench: dungeon: no watchtower set -> FAIL\n"); return false; }
    const Vector3 up = Vector3Normalize(nearLocal);
    Vector3 t1, t2; TangentAxes(up, t1, t2);
    Site s; s.any = true; s.set = set; s.quarters = 0;
    s.dir = Vector3Normalize(Vector3Add(up, Vector3Scale(t1, 40.0f / pf->radius)));
    // The ruin first (no dungeon), then the first dungeon seed (of a few, planned dry: cheap) with a falling block, darts
    // and gas, built under it.
    s.seed = 4242u;
    noDungeons = true;
    const size_t pending0 = pending.size();
    const int placed = BuildSite(&world, body, *pf, kRingTile + 200, s, true);
    noDungeons = false;
    Plot* plot = body.plots ? body.plots->plotFor(Vector3Scale(s.dir, pf->radius + pf->elevation(s.dir)), 15.0f, false) : nullptr;
    if (placed < 0 || !plot) { printf("bench: dungeon: the ruin not built (%s) -> FAIL\n", lastSkip); return false; }
    const DungeonArgs A = lastDungeonArgs;
    // (#1859 L18) No stairwell leads nowhere: each one's 5 open points belong to a floor below it (a next floor whose first
    // room failed its cover kept its stairs, a dead end).
    int deadEnds = 0, planned = 0;
    for (uint32_t k = 0; k < 200; ++k) {
        BuildJob dry;
        PlanDungeon(dry, body, *pf, *plot, A.floorY, A.half, 9001u + 7919u * k, A.stone);
        if (lastDungeon.rooms == 0) continue;
        ++planned;
        if ((int)lastDungeon.stairPoints.size() != 5 * (lastDungeon.floors - 1)) ++deadEnds;
    }
    printf("bench: dungeon: stairwells: %d of %d plans with one leading nowhere%s\n", deadEnds, planned, deadEnds ? " -> FAIL" : "");
    if (deadEnds) return false;
    uint32_t pick = 4242u;
    bool picked = false;
    for (int pass = 0; pass < 2 && !picked; ++pass) // pass 0: a seed with a side branch for the portcullis (#1641 slice 2c); pass 1: any
        for (uint32_t k = 0; k < 40 && !picked; ++k) {
            const uint32_t sd = 4242u + 7919u * k;
            BuildJob dry;
            PlanDungeon(dry, body, *pf, *plot, A.floorY, A.half, sd, A.stone);
            if (lastDungeon.rooms > 0 && lastDungeon.vents > 0 && lastDungeon.darts > 0 && lastDungeon.darts < lastDungeon.plates && lastDungeon.lockedGates == 2 && lastDungeon.secretRooms == 1 &&
                (pass == 1 || (lastDungeon.portcullisGates == 2 && lastDungeon.levers == 1 && lastDungeon.breakProps > 0))) { pick = sd; picked = true; }
        }
    BuildJob job;
    job.body = body.id; job.plot = plot->id; job.seed = pick;
    PlanDungeon(job, body, *pf, *plot, A.floorY, A.half, pick, A.stone);
    if (lastDungeon.rooms == 0) { printf("bench: dungeon: none fits under the ruin -> FAIL\n"); return false; }
    RunJob(body, job, 1e9);
    auto air = [&](Vector3 plotPos) { return body.densityAt(plot->toBody(plotPos)) < ISO_LEVEL; };
    const DungeonPlan& D = lastDungeon;
    int roomsOpen = 0, linksOpen = 0, rampOpen = 0, stairsOpen = 0;
    for (const Vector3& c : D.roomCentres) roomsOpen += air(c);
    for (const Vector3& m : D.corridorMids) linksOpen += air(m);
    for (const Vector3& p : D.rampPoints) rampOpen += air(p);
    for (const Vector3& p : D.stairPoints) stairsOpen += air(p);
    int gates = 0, plates = 0, vents = 0, blocks = 0;
    for (const Part& p : plot->parts) { gates += p.type == PartType::Gate; plates += p.type == PartType::PressurePlate; vents += p.type == PartType::GasVent; blocks += p.type == PartType::Block; }
    int rare = 0;
    int keyChests = 0;
    for (size_t k = pending0; k < pending.size(); ++k) rare += pending[k].table == "dungeon_rare";
    for (size_t k = pending0; k < pending.size(); ++k) keyChests += pending[k].table == "dungeon_key";
    // (#1641 slice 2b) the vault: exactly one locked door pair (2 locked gates); the key chest planned; the secret room planned with its
    // chest, its middle air, and the lining cell between it and its room a part of the other material.
    int locked = 0;
    for (const Part& p : plot->parts) locked += GateLocked(p);
    const bool secretAir = D.secretRooms == 1 && air(D.secretCentre);
    const int wallPart = D.secretRooms == 1 ? plot->partAt(plot->cellAt(D.secretWall)) : -1;
    const bool secretWallOk = wallPart >= 0 && plot->parts[wallPart].type == PartType::Block && (int)plot->parts[wallPart].material == D.secretWallMat;
    const int chestPart = D.secretRooms == 1 ? plot->partAt(plot->cellAt({ D.secretCentre.x, D.secretCentre.y - 0.6f, D.secretCentre.z })) : -1;
    const bool secretChest = chestPart >= 0 && plot->parts[chestPart].type == PartType::Chest;
    const bool vaultOk = D.lockedGates == 2 && locked == 2 && keyChests == 1 && D.keyChests == 1 && D.secretRooms == 1 && secretAir && secretWallOk && secretChest;
    const float depth = D.entrance.y - D.deepest;
    bool ok = D.floors >= 2 && D.floors <= 3 && depth > 18.0f && depth < 31.0f && D.rooms >= 4 && D.rooms <= 12 && roomsOpen == D.rooms &&
                    linksOpen == (int)D.corridorMids.size() && rampOpen == (int)D.rampPoints.size() && !D.stairPoints.empty() && stairsOpen == (int)D.stairPoints.size() &&
                    D.doors == 2 * (int)D.links.size() && gates == 2 * D.doors && plates == D.plates && vents == D.vents && rare == 1 &&
                    D.lining >= 20 * D.rooms && blocks >= D.lining * 0.9f && vaultOk; // (#1641) lined: ~20+ blocks a room, nearly all placed (overlaps drop a few)
    bool haveTemplates = false; // (#1641 slice 2) data templates for this theme: every room uses one, with props
    for (const Set& T : roomSets) haveTemplates = haveTemplates || T.theme == "any" || T.theme == (D.theme == 0 ? "crypt" : "bunker");
    const bool templatesOk = !haveTemplates || (D.templateRooms == D.rooms && D.templateParts > 0);
    // (#1641 slice 2c) the portcullis and its lever: with a side branch, exactly 2 portcullis gates and one lever placed; the vault and the
    // key chest's room still reachable from the entrance (room 0) with the portcullis's link cut (by the links and the stairs between
    // floors, walked here from the entrance side), and the lever's room too. Breakable props: planned, registered with their loot, and one
    // broken here gives items. The picture: the first room's longest clear sight line from the eye is at least 3 m.
    int portcullis = 0, levers = 0;
    for (const Part& p : plot->parts) { portcullis += GatePortcullis(p); levers += p.type == PartType::Lever; }
    const bool sideBranch = D.portLink >= 0;
    bool pathOk = true;
    if (sideBranch) {
        const int nr = (int)D.roomFloor.size();
        std::vector<char> seen(nr, 0);
        std::vector<int> todo{ 0 };
        seen[0] = 1;
        while (!todo.empty()) {
            const int u = todo.back(); todo.pop_back();
            auto visit = [&](int v) { if (v >= 0 && v < nr && !seen[v]) { seen[v] = 1; todo.push_back(v); } };
            for (size_t k = 0; k < D.links.size(); ++k) {
                if ((int)k == D.portLink) continue; // the portcullis's own corridor is shut
                if (D.links[k].first == u) visit(D.links[k].second);
                if (D.links[k].second == u) visit(D.links[k].first);
            }
            if (u + 1 < nr && D.roomFloor[u + 1] != D.roomFloor[u]) visit(u + 1); // the stairs down from a floor's last room
            if (u > 0 && D.roomFloor[u - 1] != D.roomFloor[u]) visit(u - 1);
        }
        pathOk = D.vaultRoom >= 0 && D.keyRoomIdx >= 0 && seen[D.vaultRoom] && seen[D.keyRoomIdx] && D.leverRoom >= 0 && seen[D.leverRoom];
    }
    const bool portOk = sideBranch ? (D.portcullisGates == 2 && portcullis == 2 && D.levers == 1 && levers == 1 && pathOk) : (portcullis == 0 && levers == 0);
    int registered = 0, brokeItems = 0;
    {
        std::vector<Breakable> mine;
        for (const Breakable& b : breakables) if (b.plot == plot->id && b.body == body.name) mine.push_back(b);
        for (const Breakable& b : mine) registered += b.part >= 0 && b.part < (int)plot->parts.size() && plot->parts[b.part].type == b.type && plot->parts[b.part].origin == b.origin;
        if (!mine.empty() && mine[0].part >= 0 && mine[0].part < (int)plot->parts.size()) { // break one: its table's items come back, once
            const Part removed = plot->parts[mine[0].part];
            std::vector<std::pair<std::string, int>> drops, again;
            if (plot->remove(mine[0].part) && Structures_BreakLoot(body, plot->id, mine[0].part, removed, drops)) for (const auto& d : drops) brokeItems += d.second;
            if (Structures_BreakLoot(body, plot->id, mine[0].part, removed, again)) brokeItems = -1; // (an entry is used up)
        }
    }
    const bool breakOk = D.breakProps > 0 && registered > 0 && registered <= D.breakProps && brokeItems > 0;
    // The picture: 16 directions from the first room's middle at the eye's height, each walked in 0.25 m steps up to the room's
    // half-diagonal until a part or rock is met; the longest wins, the target 1 m over the floor at that distance. (A part in the
    // eye's cell moves it half a metre at a time.)
    const Vector3 c0 = D.roomCentres[0];
    Vector3 eyeP = { c0.x, c0.y - 1.0f + 1.6f, c0.z };
    for (int k = 0; k < 25 && plot->partAt(plot->cellAt(eyeP)) >= 0; ++k) eyeP = { c0.x + 0.5f * (float)(k % 5 - 2), eyeP.y, c0.z + 0.5f * (float)(k / 5 - 2) };
    float viewClear = 0.0f; Vector3 viewDir{ 1, 0, 0 };
    const float reach = sqrtf(D.firstHalf.x * D.firstHalf.x + D.firstHalf.z * D.firstHalf.z);
    for (int k = 0; k < 16; ++k) {
        const float ang = (float)k * (2.0f * PI / 16.0f);
        const Vector3 dir = { cosf(ang), 0.0f, sinf(ang) };
        float clear = 0.0f;
        for (float d = 0.25f; d <= reach; d += 0.25f) {
            const Vector3 q = { eyeP.x + dir.x * d, eyeP.y, eyeP.z + dir.z * d };
            if (plot->partAt(plot->cellAt(q)) >= 0 || !air(q)) break;
            clear = d;
        }
        if (clear > viewClear) { viewClear = clear; viewDir = dir; }
    }
    const bool viewOk = viewClear >= 3.0f;
    ok = ok && templatesOk && portOk && breakOk && viewOk;
    printf("bench: dungeon: slice 2c: portcullis %s (%d gates placed, %d levers, vault, key and lever reachable with it shut: %d); breakable props %d planned / %d registered, one broken gave %d items; picture clear %.2f m -> %s\n",
           sideBranch ? "on a side branch" : "no side branch", portcullis, levers, (int)pathOk, D.breakProps, registered, brokeItems, viewClear, portOk && breakOk && viewOk ? "ok" : "WRONG");
    printf("bench: dungeon: seed %u: %d floors, %.1f m down at the deepest; %d rooms (%d open, shapes 0x%x), %d corridors (%d open at the middle), ramp open %d/%d, stairs open %d/%d; "
           "%d doors (%d gates placed); %d plates (%d darts; %d placed), %d gas vents (%d placed); %d dungeon_rare chest; %s, lining %d blocks (%d placed), templates %d rooms / %d parts; vault: %d locked gates, %d key chest, secret room %d (air %d, wall block %d, chest %d) -> %s\n",
           pick, D.floors, depth, D.rooms, roomsOpen, D.shapes, (int)D.corridorMids.size(), linksOpen, rampOpen, (int)D.rampPoints.size(), stairsOpen, (int)D.stairPoints.size(),
           D.doors, gates, D.plates, D.darts, plates, D.vents, vents, rare, D.theme == 0 ? "a crypt" : "a colony bunker", D.lining, blocks, D.templateRooms, D.templateParts, locked, keyChests, D.secretRooms, (int)secretAir, (int)secretWallOk, (int)secretChest, ok ? "PASS" : "FAIL");
    eye = plot->toBody(eyeP);
    target = plot->toBody({ eyeP.x + viewDir.x * viewClear, c0.y, eyeP.z + viewDir.z * viewClear });
    return ok;
}

bool Structures_TestPlacement(const Planetoid& body, float range, uint64_t& hash) {
    const auto clk0 = std::chrono::steady_clock::now();
    // The world's own placement round the start (#164 design), checked independently of SpotOk: every site within
    // `range` on dry ground (25 samples over its footprint grown by the water margin) with at most 3 m of rise over 25
    // samples of the footprint, none within the keep-out of the start, and the ring's camp and ruin between kRingNear
    // and kRingFar. `hash` folds every site's tile, set and position (run twice: placement is deterministic).
    Ensure();
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf || sets.empty()) return false;
    const Vector3 start = StartOf(*pf, body.seed);
    Vector3 t1, t2; TangentAxes(start, t1, t2);
    std::unordered_set<uint64_t> seen;
    std::vector<std::pair<uint64_t, Site>> found;
    const int R = (int)ceilf(range / (kTile * 0.5f)) + 1;
    for (int a = -R; a <= R; ++a)
        for (int b = -R; b <= R; ++b) {
            Vector3 centre;
            const uint64_t tile = TileOf(Vector3Normalize(Vector3Add(start, Vector3Add(Vector3Scale(t1, a * kTile * 0.5f / pf->radius), Vector3Scale(t2, b * kTile * 0.5f / pf->radius)))), pf->radius, &centre);
            if (!seen.insert(tile).second) continue;
            const Site s = SiteOf(*pf, tile, centre, pf->radius, start, body.name);
            if (s.any && GroundDistance(s.dir, start, pf->radius) <= range) found.push_back({ tile, s });
        }
    for (int k = 0; k < 2; ++k) { const Site s = RingSite(*pf, start, k); if (s.any) found.push_back({ kRingTile + (uint64_t)k, s }); }
    bool ok = true;
    hash = 1469598103934665603ull;
    int wet = 0, steep = 0, close = 0;
    for (const auto& [tile, s] : found) {
        const Set& S = sets[s.set];
        Vector3 u1, u2; TangentAxes(s.dir, u1, u2);
        const float half = 0.5f * kCellSize * std::max(SiteSize(S).x, SiteSize(S).z);
        float lo = 1e9f, hi = -1e9f; bool dry = true;
        for (int i = 0; i < 25; ++i) {
            const float u = (float)(i % 5 - 2) * 0.5f, v = (float)(i / 5 - 2) * 0.5f;
            auto at = [&](float r) { return Vector3Normalize(Vector3Add(s.dir, Vector3Add(Vector3Scale(u1, u * r / pf->radius), Vector3Scale(u2, v * r / pf->radius)))); };
            dry = dry && !Wet(*pf, at(half + kWaterMargin));
            const float e = pf->elevation(at(half));
            lo = std::min(lo, e); hi = std::max(hi, e);
        }
        const float d = GroundDistance(s.dir, start, pf->radius);
        if (!dry) ++wet;
        if (hi - lo > 3.0f) ++steep;
        if (d < kSpawnKeepOut) ++close;
        if (!dry || hi - lo > 3.0f || d < kSpawnKeepOut)
            printf("bench: structures: placement: %s %.0f m from the start: %s%s%s\n", S.name.c_str(), d, dry ? "" : "wet ", hi - lo > 3.0f ? TextFormat("rise %.1f m ", hi - lo) : "", d < kSpawnKeepOut ? "too close" : "");
        for (uint64_t x : { tile, (uint64_t)s.set, (uint64_t)(uint32_t)(int32_t)(s.dir.x * 1e6f), (uint64_t)(uint32_t)(int32_t)(s.dir.z * 1e6f) }) hash = (hash ^ x) * 1099511628211ull;
    }
    ok = wet == 0 && steep == 0 && close == 0;
    const Site camp = RingSite(*pf, start, 0), ruin = RingSite(*pf, start, 1);
    const float dc = camp.any ? GroundDistance(camp.dir, start, pf->radius) : -1.0f, dr = ruin.any ? GroundDistance(ruin.dir, start, pf->radius) : -1.0f;
    const bool ring = camp.any && ruin.any && sets[camp.set].kind == "camp" && sets[ruin.set].kind == "ruin" &&
                      dc >= kRingNear - 1.0f && dc <= kRingFar + 1.0f && dr >= kRingNear - 1.0f && dr <= kRingFar + 1.0f;
    printf("bench: structures: placement: scanned in %.0f ms\n", std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - clk0).count());
    printf("bench: structures: placement: %d sites within %.0f m of the start (%d wet, %d steep, %d inside %.0f m); near the start a %s at %.0f m and a %s at %.0f m; layout hash %016llx -> %s\n",
           (int)found.size(), range, wet, steep, close, kSpawnKeepOut, camp.any ? sets[camp.set].name.c_str() : "(no camp)", dc,
           ruin.any ? sets[ruin.set].name.c_str() : "(no ruin)", dr, (unsigned long long)hash, ok && ring ? "ok" : "WRONG");
    return ok && ring;
}
RiverFootprintCount Structures_RiverFootprintCount(const Planetoid& body, float range) {
    RiverFootprintCount r;
    // Count only (#6764): scan as Structures_TestPlacement, then sample both edges of each site's footprint
    // (spacing <= 2 m, both ends hit) and count a site once if river or lake water (never sea or ponds) is there.
    Ensure();
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf || sets.empty()) return r;
    const Vector3 start = StartOf(*pf, body.seed);
    Vector3 t1, t2; TangentAxes(start, t1, t2);
    std::unordered_set<uint64_t> seen;
    std::vector<Site> found;
    const int R = (int)ceilf(range / (kTile * 0.5f)) + 1;
    for (int a = -R; a <= R; ++a)
        for (int b = -R; b <= R; ++b) {
            Vector3 centre;
            const uint64_t tile = TileOf(Vector3Normalize(Vector3Add(start, Vector3Add(Vector3Scale(t1, a * kTile * 0.5f / pf->radius), Vector3Scale(t2, b * kTile * 0.5f / pf->radius)))), pf->radius, &centre);
            if (!seen.insert(tile).second) continue;
            const Site s = SiteOf(*pf, tile, centre, pf->radius, start, body.name);
            if (s.any && GroundDistance(s.dir, start, pf->radius) <= range) found.push_back(s);
        }
    for (int k = 0; k < 2; ++k) { const Site s = RingSite(*pf, start, k); if (s.any) found.push_back(s); }
    for (const Site& s : found) {
        ++r.total;
        const Set& S = sets[s.set];
        Vector3 u1, u2; TangentAxes(s.dir, u1, u2);
        const float half = 0.5f * kCellSize * std::max(SiteSize(S).x, SiteSize(S).z);
        const int n = std::max(1, (int)ceilf(2.0f * half / 2.0f));
        bool touching = false;
        for (int i = 0; i <= n && !touching; ++i)
            for (int j = 0; j <= n && !touching; ++j) {
                const float u = -half + i * (2.0f * half / n), v = -half + j * (2.0f * half / n);
                const Vector3 d = Vector3Normalize(Vector3Add(s.dir, Vector3Add(Vector3Scale(u1, u / pf->radius), Vector3Scale(u2, v / pf->radius))));
                if (const RiverNetwork* net = pf->rivers()) {
                    float lv = 0.0f, out = 0.0f;
                    touching = (net->lakeAt(d, lv, out) && out < RiverNetwork::kLakeMargin && lv > pf->elevation(d) - 0.5f) ||
                               [&] { RiverNetwork::Hit h = net->nearest(d, 60.0f); return h.found && h.dist <= h.halfWidth && h.level > pf->elevation(d) - 0.5f; }();
                } else {
                    const PlanetField::WaterSource ws = pf->waterSourceAt(d);
                    touching = (ws.kind == 1 || ws.kind == 2) && ws.level > pf->elevation(d) - 0.5f;
                }
            }
        if (touching) ++r.touching;
    }
    printf("river-footprint-count: %d of %d generated buildings touch river or lake water (range %.0f m)\n", r.touching, r.total, range);
    return r;
}

bool Structures_TestMineshaft(Planetoid& body, Vector3 nearLocal, float range, MineshaftInfo& out) {
    out = MineshaftInfo{};
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf) return false;
    std::vector<UndergroundSite> sites;
    UndergroundSites_Near(*pf, nearLocal, range, sites);
    const UndergroundSite* best = nullptr;
    for (const UndergroundSite& s : sites) {
        out.colony += s.era == UndergroundEra::Colony; out.native += s.era == UndergroundEra::Native;
        if (s.era == UndergroundEra::Colony && (!best || Vector3Distance(s.centre, nearLocal) < Vector3Distance(best->centre, nearLocal))) best = &s;
    }
    if (!best) return false;
    // Built as the world builds it: the underground pass from the site's middle (a few new cells a call), then its job at once.
    const size_t pending0 = pending.size(), jobs0 = jobs.size();
    const uint64_t key = UnderKey(best->cx, best->cy, best->cz);
    auto& done = builtTiles[body.name];
    for (int k = 0; k < 64 && !done.count(key); ++k) BuildUnderground(body, best->centre);
    if (!done.count(key) || lastMine.key != key) return false; // off (RAYLIBGAME_MINESHAFTS=0), or another site was built after it
    while (jobs.size() > jobs0) {
        const bool mine = jobs.back().plot == lastMine.plot;
        RunJob(body, jobs.back(), 1e9);
        if (mine) out.parts = lastPlaced;
        jobs.pop_back();
    }
    out.built = out.parts > 0;
    out.anchor = best->anchor; out.dir = best->dir; out.up = best->up; out.side = best->side; out.stope = lastMine.stope;
    out.depth = best->depth; out.distance = Vector3Distance(best->centre, nearLocal); out.floorDrop = lastMine.floorDrop;
    out.crossCuts = lastMine.crossCuts; out.torches = lastMine.torches;
    out.openPoints = (int)lastMine.open.size();
    for (const Vector3& p : lastMine.open) out.openAir += body.densityAt(p) < ISO_LEVEL;
    for (size_t k = pending0; k < pending.size(); ++k) out.chests += pending[k].table == "mine_cache";
    // Rock round the mine still: 1.5 m past the room box's far face, sides, top and bottom.
    for (int k = 0; k < 5; ++k) {
        const Vector3 axis = k < 1 ? best->dir : k < 3 ? best->side : best->up;
        const float half = (k < 1 ? kUndergroundSiteHalfLong : k < 3 ? kUndergroundSiteHalfSide : kUndergroundSiteHalfUp) + 1.5f;
        out.rockRound += body.densityAt(Vector3Add(best->centre, Vector3Scale(axis, (k == 0 || (k & 1)) ? half : -half))) >= ISO_LEVEL;
    }
    return out.built;
}
bool Structures_TestRiftEnd(const Planetoid& body, int k, Vector3& at, Vector3& start) {
    Ensure();
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf || k < 0 || k > 1) return false;
    start = pf->findSpawnDir(body.seed); // as MachineInteract takes it
    const Site s = RiftEnd(*pf, start, k, body.name);
    if (s.any) at = Vector3Scale(s.dir, pf->radius + pf->elevation(s.dir));
    return s.any;
}
int Structures_SitesBuilt() { return sitesBuilt; }
int Structures_JobsPending() { return (int)jobs.size(); }
double Structures_LastUpdateMs() { return lastUpdateMs; }
int Structures_FoundationFoldDispatches() { return foundationPasses; } // (#3319) tests

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#include <gtest/gtest.h>

TEST(StructurePlans, PoolSetLoads) {
    const char* path = "structure_plans_pool_test.st";
    if (FILE* f = fopen(path, "w")) { fputs("name Test pool\nkind ruin\nbiomes any\nweight 1.0\nplans ruin\n", f); fclose(f); }
    Set s;
    EXPECT_TRUE(LoadSet(path, s)) << "a 'plans ruin' set with no parts must load";
    EXPECT_EQ(s.pool, "ruin");
    EXPECT_TRUE(s.parts.empty());
    EXPECT_EQ(s.size.x, 1); EXPECT_EQ(s.size.y, 1); EXPECT_EQ(s.size.z, 1);
    std::remove(path);
}

TEST(StructurePlans, RuleFallbackBuilds) {
    Set pool; pool.pool = "camp"; pool.kind = "camp";
    Set literal;
    EXPECT_EQ(PickPlan(literal, 7u), -1);
    if (planTexts[1].empty()) {
        EXPECT_EQ(PickPlan(pool, 7u), -2); // no camp plans shipped: the rule-written plan
        const SiteBrief brief = StructPlan_PlaceholderBrief("camp", "Meadow", 7u);
        SpBuilt out; std::vector<SpIssue> issues;
        EXPECT_TRUE(StructPlan_Build(StructPlan_RuleWrite(brief, 7u), brief, 7u, out, issues));
        EXPECT_GT(out.parts.size(), 0u);
    } else {
        EXPECT_GE(PickPlan(pool, 7u), 0);
    }
}

TEST(StructurePlans, SiteSizeGuess) {
    Set ruin; ruin.pool = "ruin";
    EXPECT_EQ(SiteSize(ruin).x, 56); EXPECT_EQ(SiteSize(ruin).z, 56);
    Set camp; camp.pool = "camp";
    EXPECT_EQ(SiteSize(camp).x, 48); EXPECT_EQ(SiteSize(camp).z, 48);
    Set literal; literal.size = { 7, 3, 5 };
    EXPECT_EQ(SiteSize(literal).x, 7); EXPECT_EQ(SiteSize(literal).y, 3); EXPECT_EQ(SiteSize(literal).z, 5);
}

TEST(Structures, RiverFootprintMiddle) { // (#6764) a narrow river through the middle: centreline at the centre
    EXPECT_TRUE(RiverReachesFootprint(10.0f, 0.0f, 1.0f));
    EXPECT_TRUE(RiverCoversPoint(0.0f, 1.0f));
}
TEST(Structures, RiverFootprintCorner) { // (#6764) a narrow river through a corner: centreline half from the centre
    EXPECT_TRUE(RiverReachesFootprint(10.0f, 10.0f, 1.0f));
    EXPECT_TRUE(RiverCoversPoint(1.0f, 1.0f));
}
TEST(Structures, RiverBesideFootprintAllowed) { // (#6764) a river clear of the grown footprint stays allowed
    EXPECT_FALSE(RiverReachesFootprint(10.0f, 14.0f, 1.0f));
    EXPECT_FALSE(RiverCoversPoint(2.0f, 1.0f));
}
// (#6764) A real river spot for SpotOk: dry on its nine grown samples, so only the river grid can refuse it.
static bool FindSpotOkRiverSpot(const PlanetField& pf, bool crossing, Vector3& out) {
    const Int3 size{ 40, 40, 40 };
    const float half = 10.0f; // m: 0.5 * kCellSize * max(40, 40)
    const float grown = half + kWaterMargin; // 18.0f m
    auto nineDry = [&](const Vector3& c) {
        Vector3 t1, t2; TangentAxes(c, t1, t2);
        auto at = [&](float u, float v) { return Vector3Normalize(Vector3Add(c, Vector3Add(Vector3Scale(t1, u / pf.radius), Vector3Scale(t2, v / pf.radius)))); };
        for (int iu = -1; iu <= 1; ++iu)
            for (int iv = -1; iv <= 1; ++iv)
                if (Wet(pf, at((float)iu * grown, (float)iv * grown))) return false;
        return true;
    };
    const RiverNetwork* net = pf.rivers(); if (!net) return false;
    bool found = false;
    net->forEachCentrePoint(20.0f, [&](Vector3 d, float, float) {
        if (found) return; // first accepted spot wins
        const RiverNetwork::Hit h = net->nearest(d, 60.0f);
        if (!h.found) return;
        if (h.halfWidth > 6.0f) return; // narrowest reaches only: no river here is narrower than ~5.5 m
        if (!(h.level > pf.elevation(d) - 0.5f)) return;
        const Vector3 down = Vector3Normalize(Vector3Subtract(h.down, Vector3Scale(d, Vector3DotProduct(h.down, d))));
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(d, down));
        auto candidate = [&](float p, float a) {
            return Vector3Normalize(Vector3Add(d, Vector3Add(Vector3Scale(side, p / pf.radius), Vector3Scale(down, a / pf.radius))));
        };
        if (crossing) {
            for (float p : { 4.0f, 5.0f, 6.0f, -4.0f, -5.0f, -6.0f }) // m across the river, inside the grown footprint
                for (float a : { -5.0f, 0.0f, 5.0f }) { // m along the river
                    const Vector3 c = candidate(p, a);
                    if (!nineDry(c)) continue; // the river must fall between the nine samples
                    const char* why = nullptr;
                    if (SpotOk(pf, c, size, &why, 100.0f) == false && why && std::strcmp(why, "water nearby") == 0) { out = c; found = true; return; }
                }
        } else {
            for (float p : { grown + h.halfWidth + 3.0f, -(grown + h.halfWidth + 3.0f) }) { // m: clear of the grown footprint
                const Vector3 c = candidate(p, 0.0f);
                if (!nineDry(c)) continue;
                const RiverNetwork::Hit hc = net->nearest(c, 60.0f);
                if (hc.found && hc.dist > grown + h.halfWidth && SpotOk(pf, c, size, nullptr, 100.0f) == true) { out = c; found = true; return; }
            }
        }
    });
    return found;
}
TEST(Structures, SpotOkRefusesNarrowRiverBetweenSamples) { // (#6764) a narrow river crossing between the nine samples still refuses
    bool found = false; Vector3 dir{};
    for (unsigned int seed : { 42u, 1234u, 7u, 99u }) {
        PlanetField pf(seed, 60000.0f, false);
        if (FindSpotOkRiverSpot(pf, true, dir)) { found = true; break; }
    }
    ASSERT_TRUE(found) << "no narrow-river crossing spot on seeds 42, 1234, 7, 99";
}
TEST(Structures, SpotOkAllowsBesideRiver) { // (#6764) a river beside the grown footprint stays allowed
    bool found = false; Vector3 dir{};
    for (unsigned int seed : { 42u, 1234u, 7u, 99u }) {
        PlanetField pf(seed, 60000.0f, false);
        if (FindSpotOkRiverSpot(pf, false, dir)) { found = true; break; }
    }
    ASSERT_TRUE(found) << "no beside-river spot on seeds 42, 1234, 7, 99";
}
TEST(StructurePlans, ForcedBuiltNullByDefault) {
    // (#3244 E15) The gallery hook is off for every normal build: without the gallery nothing forces a prebuilt
    // SpBuilt into BuildSite.
    EXPECT_EQ(forcedBuilt, nullptr);
}

TEST(Structures, EmptyPoolBuildFallsBackToTheLiteralSet) { // (#3244)
    Ensure();
    Planetoid body("emptyfix", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    const size_t realSets = sets.size();
    Set pool; pool.name = "Empty pool"; pool.kind = "emptytest"; pool.pool = "ruin";
    Set literal; literal.name = "Literal"; literal.kind = "emptytest"; literal.parts = { Part{ PartType::Block, { 0, 0, 0 }, 0, 0 } };
    sets.push_back(pool);
    sets.push_back(literal);
    Site site; site.any = true; site.set = (int)realSets; site.plan = -2; site.seed = 7u;
    site.dir = pf->findSpawnDir(7u);
    const SpBuilt empty;
    Structures_Reset();
    forcedBuilt = &empty;
    noFootings = true; // (#3979) count the literal's one block, not a footing under it
    const int placed = BuildSite(&UnitTest::FieldOnlyScene(), body, *pf, kRingTile + 900, site, true);
    forcedBuilt = nullptr;
    noFootings = false;
    EXPECT_EQ(placed, 1) << lastSkip;
    Structures_Reset();
    sets.resize(realSets);
}

// (#3732) A forced pool build of a 10 x 6 cell slab with its yard. The slab is 2 cells up: no wall columns, so no batter cuts.
static std::vector<Part> BuildYardFixture(Planetoid& body, const PlanetField& pf, const Site& site, uint64_t tile) {
    SpBuilt building;
    for (int x = 0; x < 10; ++x)
        for (int z = 0; z < 6; ++z) building.parts.push_back({ PartType::Cube, { x, 2, z }, 0, 0 });
    building.size = { 10, 3, 6 };
    Structures_Reset();
    body.plots.reset();
    forcedBuilt = &building; forceYard = true;
    const int placed = BuildSite(&UnitTest::FieldOnlyScene(), body, pf, tile, site, true);
    forcedBuilt = nullptr; forceYard = false;
    EXPECT_GE(placed, 0) << lastSkip;
    const Plot* plot = body.plots ? body.plots->byId(lastSitePlot) : nullptr;
    return plot ? plot->parts : std::vector<Part>{};
}

TEST(Structures, GeneratedBuildingGetsItsYard) { // (#3732)
    Ensure();
    Planetoid body("yardfix", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    Set pool; pool.name = "Yard pool"; pool.kind = "yardtest"; pool.pool = "camp";
    sets.push_back(pool);
    Site site; site.any = true; site.set = (int)sets.size() - 1; site.plan = -2; site.seed = 7u; site.quarters = 1;
    // Sloping ground, so the yard's columns stand at different heights.
    const Vector3 spawn = pf->findSpawnDir(7u);
    Vector3 t1, t2; TangentAxes(spawn, t1, t2);
    bool sloped = false;
    for (int k = 0; k < 400 && !sloped; ++k) {
        site.dir = Vector3Normalize(Vector3Add(spawn, Vector3Scale(t1, 25.0f * k / pf->radius)));
        const float e = pf->elevation(site.dir);
        const float e1 = pf->elevation(Vector3Normalize(Vector3Add(site.dir, Vector3Scale(t2, 7.0f / pf->radius))));
        sloped = e > 3.0f && !Wet(*pf, site.dir) && fabsf(e1 - e) > 1.0f && fabsf(e1 - e) < 4.0f;
    }
    ASSERT_TRUE(sloped);
    const std::vector<Part> a = BuildYardFixture(body, *pf, site, kRingTile + 901);
    const float clear = lastClearRadius;
    const Plot* plot = body.plots->byId(lastSitePlot);
    ASSERT_NE(plot, nullptr);
    std::vector<std::pair<Int3, CellShape>> fp;
    // The building turned a quarter and centred: 6 x 10 cells, x -3..2, z -5..4.
    auto underBuilding = [](Int3 c) { return c.x >= -3 && c.x <= 2 && c.z >= -5 && c.z <= 4; };
    int floorCells = 0, fences = 0, gates = 0, inside = 0, offFloor = 0;
    for (const Part& p : a) { Footprint(p, fp); if (underBuilding(fp[0].first)) floorCells = fp[0].first.y - 2; }
    for (const Part& p : a) {
        fences += p.type == PartType::Fence;
        gates += p.type == PartType::Gate;
        Footprint(p, fp); // (cells, not origins: a turned part's cell is not its origin)
        if (underBuilding(fp[0].first)) { inside += (int)fp.size(); continue; }
        for (const auto& c : fp) {
            EXPECT_FALSE(underBuilding(c.first));
            EXPECT_GE(clear, kCellSize * hypotf((float)c.first.x + 0.5f, (float)c.first.z + 0.5f)); // no tree through the yard
        }
        const Vector3 P = plot->toBody({ (fp[0].first.x + 0.5f) * kCellSize, floorCells * kCellSize, (fp[0].first.z + 0.5f) * kCellSize });
        const int rise = (int)floorf((pf->radius + pf->elevation(Vector3Normalize(P)) - Vector3Length(P)) / kCellSize + 0.5f);
        EXPECT_EQ(p.origin.y, floorCells + rise); // on its own column's ground
        offFloor += rise != 0;
    }
    EXPECT_GT(fences, 20);
    EXPECT_EQ(gates, 1);
    EXPECT_EQ(inside, 60); // the slab and nothing else
    EXPECT_GT(offFloor, 0);
    const std::vector<Part> b = BuildYardFixture(body, *pf, site, kRingTile + 902);
    ASSERT_EQ(a.size(), b.size()); // the same seed, the same yard
    for (size_t i = 0; i < a.size(); ++i) {
        EXPECT_EQ((int)a[i].type, (int)b[i].type); EXPECT_TRUE(a[i].origin == b[i].origin);
        EXPECT_EQ((int)a[i].orient, (int)b[i].orient); EXPECT_EQ((int)a[i].material, (int)b[i].material);
    }
    Structures_Reset();
    sets.pop_back();
}

TEST(Structures, YardLeavesOutTheCellsABoulderStandsOn) { // (#3732)
    Ensure();
    Planetoid body("yardrock", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    Set pool; pool.name = "Yard pool"; pool.kind = "yardtest"; pool.pool = "camp";
    sets.push_back(pool);
    Site site; site.any = true; site.set = (int)sets.size() - 1; site.plan = -2; site.seed = 7u;
    const Vector3 spawn = pf->findSpawnDir(7u);
    Vector3 t1, t2; TangentAxes(spawn, t1, t2);
    std::vector<std::pair<Int3, CellShape>> fp;
    std::vector<Int3> fence; // the yard's fence cells: the same plot cells at every site
    int blocked = 0, built = 0;
    for (int k = 0; k < 4000 && built < 40 && !blocked; ++k) {
        site.dir = Vector3Normalize(Vector3Add(spawn, Vector3Add(Vector3Scale(t1, 9.0f * (k % 60) / pf->radius), Vector3Scale(t2, 9.0f * (k / 60) / pf->radius))));
        if (pf->elevation(site.dir) < 6.0f || Wet(*pf, site.dir)) continue;
        if (!fence.empty()) { // only sites with rock about where the fence runs
            Vector3 a, b; TangentAxes(site.dir, a, b);
            bool near = false;
            for (int i = 0; i < 32 && !near; ++i)
                near = YardRock(*pf, Vector3Normalize(Vector3Add(site.dir, Vector3Add(Vector3Scale(a, 4.5f * cosf(i * PI / 16) / pf->radius), Vector3Scale(b, 4.5f * sinf(i * PI / 16) / pf->radius)))));
            if (!near) continue;
        }
        const std::vector<Part> parts = BuildYardFixture(body, *pf, site, kRingTile + 904);
        ++built;
        const Plot* plot = body.plots->byId(lastSitePlot);
        ASSERT_NE(plot, nullptr);
        auto rock = [&](Int3 c) { return YardRock(*pf, Vector3Normalize(plot->toBody({ (c.x + 0.5f) * kCellSize, lastSiteFloorY * kCellSize, (c.z + 0.5f) * kCellSize }))); };
        std::unordered_set<Int3> standing;
        for (const Part& p : parts) {
            if (p.type != PartType::Fence) continue;
            Footprint(p, fp);
            for (const auto& c : fp) { EXPECT_FALSE(rock(c.first)); standing.insert({ c.first.x, 0, c.first.z }); }
        }
        if (fence.empty()) fence.assign(standing.begin(), standing.end());
        else for (const Int3& c : fence) if (rock(c)) { ++blocked; EXPECT_EQ(standing.count(c), 0u); }
    }
    EXPECT_GT(blocked, 0) << built << " sites built";
    Structures_Reset();
    sets.pop_back();
}

TEST(Structures, YardTillTurnsWithTheCells) { // (#3732)
    const Int3 c{ 5, 0, -3 };
    for (int q = 0; q < 4; ++q) {
        const Vector3 p = TurnedPoint({ (c.x + 0.5f) * kCellSize, 0.0f, (c.z + 0.5f) * kCellSize }, q);
        const Int3 t = TurnedCell(c, q);
        EXPECT_NEAR(p.x, (t.x + 0.5f) * kCellSize, 1e-5f) << q;
        EXPECT_NEAR(p.z, (t.z + 0.5f) * kCellSize, 1e-5f) << q;
    }
}

TEST(Structures, ForestRuinYardTillsAndLeavesTheRampClear) { // (#3732)
    Ensure();
    EXPECT_STREQ(YardName("camp", Biome::Desert), "camp");
    EXPECT_STREQ(YardName("ruin", Biome::Desert), "desert_shrine");
    EXPECT_STREQ(YardName("ruin", Biome::Meadow), "forest_farmstead");
    EXPECT_STREQ(YardName("ruin", Biome::Tundra), "");
    Planetoid body("yardruin", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    Set pool; pool.name = "Yard ruin"; pool.kind = "yardtest"; pool.pool = "ruin"; pool.dungeon = 1.0f;
    sets.push_back(pool);
    Site site; site.any = true; site.set = (int)sets.size() - 1; site.plan = -2; site.seed = 7u;
    gSpawnBiome = (int)Biome::Forest;
    site.dir = pf->findSpawnDir(7u);
    gSpawnBiome = -1;
    // A forest spot and seed where a dungeon fits (it needs rock over its rooms).
    const Vector3 forest = site.dir;
    Vector3 t1, t2; TangentAxes(forest, t1, t2);
    std::vector<Part> parts;
    bool fits = false;
    for (int k = 0; k < 40 && !fits; ++k) {
        site.dir = Vector3Normalize(Vector3Add(forest, Vector3Scale(t1, 20.0f * k / pf->radius)));
        site.seed = 7u;
        if (pf->biomeAt(site.dir, pf->elevation(site.dir)) != Biome::Forest) continue;
        BuildYardFixture(body, *pf, site, kRingTile + 903); // (no dungeon: for its plot and floor)
        const DungeonArgs A = lastDungeonArgs;
        for (uint32_t sd = 7u; sd < 47u && !fits; ++sd) { // planned dry: cheap
            BuildJob dry;
            PlanDungeon(dry, body, *pf, *body.plots->byId(lastSitePlot), A.floorY, A.half, sd, A.stone);
            if (lastDungeon.rooms > 0) { site.seed = sd; fits = true; }
        }
    }
    ASSERT_TRUE(fits);
    forceDungeon = true;
    parts = BuildYardFixture(body, *pf, site, kRingTile + 903);
    forceDungeon = false;
    ASSERT_GT(lastDungeon.rooms, 0);
    const Plot* plot = body.plots->byId(lastSitePlot);
    ASSERT_NE(plot, nullptr);
    std::vector<std::pair<Int3, CellShape>> fp;
    int beds = 0, fences = 0;
    float gx = 0.0f, gz = 0.0f;
    for (const Part& p : parts) {
        Footprint(p, fp);
        const Int3 c = fp[0].first;
        if (p.type == PartType::Farmland) { ++beds; gx += (c.x + 0.5f) * kCellSize; gz += (c.z + 0.5f) * kCellSize; }
        if (p.type == PartType::Fence && c.y > -6) { ++fences; EXPECT_FALSE(c.x > 4 && std::abs(c.z) <= 4) << "fence over the ramp"; } // (slab x -5..4)
    }
    EXPECT_GT(fences, 20);
    ASSERT_GT(beds, 0);
    // The garden is tilled: farmland ground within the brush (not under the beds: their foundations carve that soil away).
    int tilled = 0;
    for (int i = -8; i <= 8; ++i)
        for (int j = -8; j <= 8; ++j) {
            const Vector3 d = Vector3Normalize(plot->toBody({ gx / beds + 0.2f * i, 0.0f, gz / beds + 0.2f * j }));
            tilled += body.materialAt(Vector3Scale(d, pf->radius + pf->elevation(d)), d) == VoxelMaterial::Farmland;
        }
    EXPECT_GT(tilled, 0);
    Structures_Reset();
    sets.pop_back();
}

// (#5697) A built site's clearing follows from its plot alone, as a joined client holds it; a plot elsewhere has none.
TEST(Structures, SiteClearingFollowsFromItsPlot) {
    Ensure();
    Planetoid body("clearfix", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    Structures_Reset();
    const Vector3 start = StartOf(*pf, body.seed);
    const Site site = SiteOf(*pf, kRingTile, start, pf->radius, start, body.name);
    ASSERT_TRUE(site.any);
    ASSERT_GE(BuildSite(&UnitTest::FieldOnlyScene(), body, *pf, kRingTile, site, true), 1) << lastSkip;
    ASSERT_TRUE(body.plots != nullptr);
    ASSERT_EQ(body.plots->plots.size(), 1u);
    const Vector3 origin = body.plots->plots[0]->origin.toFloat();
    Set poolSet; // (the ring site may be a pool set: the size is its plan's, as BuildSite's)
    const Set* built = SiteBuiltSet(*pf, site, pf->elevation(site.dir), poolSet);
    ASSERT_TRUE(built != nullptr);
    EXPECT_FLOAT_EQ(SiteClearingAt(body, *pf, origin), SiteClearRadius(*built, pf->biomeAt(site.dir, pf->elevation(site.dir)), site));
    const Vector3 elsewhere = Vector3Add(origin, Vector3Scale(Vector3Normalize(Vector3CrossProduct(origin, { 0, 1, 0 })), 30.0f));
    EXPECT_EQ(SiteClearingAt(body, *pf, elsewhere), 0.0f);
    Structures_Reset();
}

// (#5697) The pass over a body's plots: nearest first, 4 a call, each clearing once, gone when the site's plot is emptied.
TEST(Structures, ClearSitePlotsAddsOnceAndDropsAnEmptiedSite) {
    Ensure();
    Planetoid body("clearpass", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    Structures_Reset();
    const Vector3 start = StartOf(*pf, body.seed);
    const Site site = SiteOf(*pf, kRingTile, start, pf->radius, start, body.name);
    ASSERT_TRUE(site.any);
    ASSERT_GE(BuildSite(&UnitTest::FieldOnlyScene(), body, *pf, kRingTile, site, true), 1) << lastSkip;
    Plot* built = body.plots->plots[0].get();
    const Vector3 origin = built->origin.toFloat();
    const Vector3 east = Vector3Normalize(Vector3CrossProduct(origin, { 0, 1, 0 }));
    for (int k = 1; k <= 4; ++k) body.plots->plotFor(Vector3Add(origin, Vector3Scale(east, 100.0f * k)), 0.0f, true); // no site's
    body.trees = std::make_unique<TreeSystem>(pf, pf->foliageSeed); // as after a load: no clearing yet
    ClearSitePlots(body, Vector3Add(origin, Vector3Scale(east, 500.0f))); // from the far end: the site's plot is the fifth
    EXPECT_EQ(plotClearings.size(), 4u);
    EXPECT_TRUE(body.trees->clearingList().empty());
    ClearSitePlots(body, origin);
    ClearSitePlots(body, origin);
    EXPECT_EQ(plotClearings.size(), 5u);
    EXPECT_EQ(body.trees->clearingList().size(), 1u);
    for (int i = 0; i < (int)built->parts.size(); ++i)
        if (built->parts[i].type != PartType::Count) built->remove(i);
    ASSERT_EQ(built->partCount(), 0);
    built->belts.clear();
    built->micro.clear();
    ClearSitePlots(body, origin);
    EXPECT_TRUE(body.trees->clearingList().empty());
    Structures_Reset();
}

TEST(Structures, HighGroundSitesBuild) { // (#164) ground over 400 m was never built: the height test was over the radius
    Ensure();
    const float radius = 60000.0f;
    Planetoid body("highfix", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 42u, radius);
    auto pf = std::make_shared<PlanetField>(42u, radius, false);
    body.field = pf;
    const Vector3 start = StartOf(*pf, body.seed);
    Vector3 ground{};
    bool found = false;
    for (int i = 0; i < 200000 && !found; ++i) { // a spiral over the sphere
        const float y = 1.0f - 2.0f * (i + 0.5f) / 200000.0f, a = 2.399963f * i, w = sqrtf(1.0f - y * y);
        const Vector3 d{ w * cosf(a), y, w * sinf(a) };
        if (pf->elevation(d) < 420.0f) continue;
        Vector3 centre;
        const uint64_t tile = TileOf(d, radius, &centre);
        const Site site = SiteOf(*pf, tile, centre, radius, start, body.name);
        const char* why = "";
        if (!site.any || pf->elevation(site.dir) < 420.0f || !SpotOk(*pf, site.dir, sets[site.set].size, &why)) continue;
        ground = Vector3Scale(site.dir, radius + pf->elevation(site.dir));
        found = true;
    }
    ASSERT_TRUE(found) << "no site on high ground";
    const Vector3 up = Vector3Normalize(ground);
    Structures_Reset();
    BuildAround(UnitTest::FieldOnlyScene(), body, Vector3Add(ground, Vector3Scale(up, 1000.0f))); // far over it: nothing
    EXPECT_TRUE(builtSites.empty());
    BuildAround(UnitTest::FieldOnlyScene(), body, Vector3Add(ground, Vector3Scale(up, 2.0f))); // standing on it
    EXPECT_FALSE(builtSites.empty()) << lastSkip;
    Structures_Reset();
    TreePlants_Reset();
}

TEST(StructuresSite, InteriorRects) {
    auto mark = [&](std::vector<uint8_t>& wall, int w, int x0, int x1, int z0, int z1) {
        for (int x = x0; x <= x1; ++x) { wall[x + z0 * w] = 1; wall[x + z1 * w] = 1; }
        for (int z = z0; z <= z1; ++z) { wall[x0 + z * w] = 1; wall[x1 + z * w] = 1; }
    };
    auto covers = [&](const std::vector<SiteRect>& rects, int w, int x, int z) {
        for (const SiteRect& r : rects) if (x >= r.x0 && x <= r.x1 && z >= r.z0 && z <= r.z1) return true;
        return false;
    };
    { // Case 1: a rectangular ring
        const int w = 10, h = 8;
        std::vector<uint8_t> wall((size_t)w * h, 0);
        mark(wall, w, 1, 6, 1, 5);
        const std::vector<SiteRect> rects = SiteInteriorRects(wall, w, h);
        EXPECT_TRUE(covers(rects, w, 2, 2)); EXPECT_TRUE(covers(rects, w, 5, 4)); EXPECT_TRUE(covers(rects, w, 3, 3));
        EXPECT_FALSE(covers(rects, w, 1, 1)); EXPECT_FALSE(covers(rects, w, 6, 5)); EXPECT_FALSE(covers(rects, w, 0, 0));
        EXPECT_FALSE(covers(rects, w, 7, 3)); EXPECT_FALSE(covers(rects, w, 1, 3)); EXPECT_FALSE(covers(rects, w, 3, 1));
        int covered = 0;
        for (int z = 0; z < h; ++z) for (int x = 0; x < w; ++x) if (covers(rects, w, x, z)) ++covered;
        EXPECT_EQ(covered, 12);
        EXPECT_EQ(rects.size(), 1u);
    }
    { // Case 2: an L plan
        const int w = 10, h = 8;
        std::vector<uint8_t> wall((size_t)w * h, 0);
        mark(wall, w, 0, 5, 0, 7);
        mark(wall, w, 5, 9, 0, 3);
        const std::vector<SiteRect> rects = SiteInteriorRects(wall, w, h);
        std::vector<int> grid((size_t)w * h, 0);
        for (const SiteRect& r : rects)
            for (int z = r.z0; z <= r.z1; ++z) for (int x = r.x0; x <= r.x1; ++x) ++grid[x + z * w];
        for (int i = 0; i < (int)grid.size(); ++i) EXPECT_LE(grid[i], 1) << "a column covered twice at " << i % w << ", " << i / w;
        int covered = 0;
        for (int i : grid) if (i > 0) ++covered;
        EXPECT_EQ(covered, 33);
        EXPECT_TRUE(covers(rects, w, 1, 1)); EXPECT_TRUE(covers(rects, w, 8, 2)); EXPECT_TRUE(covers(rects, w, 5, 1));
        EXPECT_TRUE(covers(rects, w, 4, 6)); EXPECT_TRUE(covers(rects, w, 5, 3));
        EXPECT_FALSE(covers(rects, w, 7, 5)); EXPECT_FALSE(covers(rects, w, 0, 0)); EXPECT_FALSE(covers(rects, w, 9, 1));
        EXPECT_FALSE(covers(rects, w, 5, 4)); EXPECT_FALSE(covers(rects, w, 6, 3));
        EXPECT_LE(rects.size(), 4u);
    }
    { // Case 3: no walls, no inside
        std::vector<uint8_t> wall((size_t)4 * 4, 0);
        EXPECT_TRUE(SiteInteriorRects(wall, 4, 4).empty());
    }
}

TEST(StructuresSite, FloorPartsCoverTheInsideFlushWithTheFloor) { // (#3979) dirt floors
    const std::vector<SiteRect> inside = { { 1, 5, 1, 3 }, { 7, 7, 2, 2 } }; // odd sizes: single slabs at the edges
    std::set<std::pair<int, int>> cells;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (const Part& p : SiteFloorParts(inside, 3)) {
        EXPECT_EQ(p.material, 3);
        Plot::Footprint(p, fp);
        for (const auto& c : fp) {
            EXPECT_EQ(c.first.y, -1);
            ASSERT_EQ(c.second.planes, 1);
            EXPECT_LT(c.second.n[0].y, -0.5f); // the upper half: its top face is the floor level
            EXPECT_TRUE(cells.insert({ c.first.x, c.first.z }).second) << "covered twice";
        }
    }
    std::set<std::pair<int, int>> want;
    for (const SiteRect& r : inside)
        for (int x = r.x0; x <= r.x1; ++x)
            for (int z = r.z0; z <= r.z1; ++z) want.insert({ x, z });
    EXPECT_EQ(cells, want);
}

TEST(StructuresSite, FloorCostOfACottage) { // (#3979) parts and terrain edits the ground floor adds to a small house
    Ensure();
    SiteBrief brief;
    brief.building = "cottage"; brief.culture = "medieval"; brief.size = "small"; brief.storeys = 1;
    SpBuilt house; std::vector<SpIssue> issues;
    ASSERT_TRUE(StructPlan_BuildV2(brief, 1u, house, issues));
    ASSERT_GE(house.floorMat, 0);
    house.floorMat = BuildMaterialForItem("stone_brick");
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    const size_t realSets = sets.size();
    Set pool; pool.name = "Cost pool"; pool.kind = "costtest"; pool.pool = "ruin";
    sets.push_back(pool);
    Site site; site.any = true; site.set = (int)realSets; site.plan = -1; site.seed = 7u;
    site.dir = pf->findSpawnDir(7u);
    const Biome biome = pf->biomeAt(site.dir, pf->elevation(site.dir));
    int parts[2] = {}, strokes[2] = {}, floorParts = 0;
    const bool wasNoDungeons = noDungeons;
    noDungeons = true;
    noFootings = true; // (the floor's cost alone)
    for (int withFloor = 0; withFloor < 2; ++withFloor) {
        Planetoid body("floorcost", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
        body.field = pf;
        SpBuilt built = house;
        if (!withFloor) built.floorMat = -1; // the build as it was before the floor
        Structures_Reset();
        forcedBuilt = &built;
        parts[withFloor] = BuildSite(&UnitTest::FieldOnlyScene(), body, *pf, kRingTile + 901, site, true);
        forcedBuilt = nullptr;
        EditCursor cursor = body.editLog.tail();
        body.editLog.read(cursor, [&](const EditRecord& r) { strokes[withFloor] += (int)r.strokes; return true; });
        Plot* plot = body.plots ? body.plots->byId(lastSitePlot) : nullptr;
        if (withFloor && plot)
            for (const Part& p : plot->parts)
                if (IsSiteFloorPart(p)) {
                    ++floorParts;
                    EXPECT_EQ((int)p.material, BiomeStone(house.floorMat, biome));
                }
    }
    noDungeons = wasNoDungeons;
    noFootings = false;
    Structures_Reset();
    sets.resize(realSets);
    printf("floor cost, small medieval cottage: parts %d -> %d (%d floor parts), terrain edits %d -> %d\n",
           parts[0], parts[1], floorParts, strokes[0], strokes[1]);
    EXPECT_GT(floorParts, 0);
    EXPECT_EQ(parts[1] - parts[0], floorParts);
    EXPECT_LE(strokes[1] - strokes[0], 0); // the floor cuts no foundations of its own
}

// (#3979) Foot columns with no footed column (ground `below` cells under its bottom) within `reach` cells: what would be left over air.
int UnsupportedColumns(Planetoid& body, const Plot& plot, int reach, int& columns, float below) {
    std::set<std::pair<int, int>> foot, grounded;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (const Part& p : plot.parts) {
        Plot::Footprint(p, fp);
        for (const auto& c : fp)
            if (c.first.y == lastSiteFloorY && !IsSiteFloorPart(p)) foot.insert({ c.first.x, c.first.z });
    }
    for (const Part& p : plot.parts) // what stands on the ground floor's slabs is carried by the floor
        if (IsSiteFloorPart(p)) { Plot::Footprint(p, fp); for (const auto& c : fp) foot.erase({ c.first.x, c.first.z }); }
    for (const auto& col : foot) {
        int y = lastSiteFloorY;
        while (plot.partAt({ col.first, y - 1, col.second }) >= 0 && !IsSiteFloorPart(plot.parts[plot.partAt({ col.first, y - 1, col.second })])) --y;
        const Vector3 under = plot.toBody({ (col.first + 0.5f) * kCellSize, (y - below) * kCellSize, (col.second + 0.5f) * kCellSize });
        if (body.densityAt(under) >= ISO_LEVEL) grounded.insert(col);
    }
    columns = (int)foot.size();
    return (int)std::count_if(foot.begin(), foot.end(), [&](const std::pair<int, int>& c) {
        return std::none_of(grounded.begin(), grounded.end(), [&](const std::pair<int, int>& g) { return std::max(abs(g.first - c.first), abs(g.second - c.second)) <= reach; });
    });
}

TEST(StructuresSite, NoColumnOverAirOnBrokenGround) {
    Ensure();
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    const Vector3 spawn = pf->findSpawnDir(7u);
    Vector3 t1, t2; TangentAxes(spawn, t1, t2);
    const size_t realSets = sets.size();
    Set pool; pool.name = "Footing pool"; pool.kind = "foottest"; pool.pool = "ruin";
    sets.push_back(pool);
    const bool wasNoDungeons = noDungeons;
    noDungeons = true;
    const struct { const char* culture; const char* building; const char* size; const char* style; } kCases[] = {
        { "medieval", "cottage", "small", "avoid" }, { "medieval", "hall", "medium", "embank" }, { "colony", "hab", "medium", "piers" } };
    int natural = 0; // cases whose natural site failed without footings
    for (const auto& kc : kCases) {
        SiteBrief brief;
        brief.building = kc.building; brief.culture = kc.culture; brief.size = kc.size; brief.storeys = 1;
        SpBuilt house; std::vector<SpIssue> issues;
        ASSERT_TRUE(StructPlan_BuildV2(brief, 1u, house, issues)) << kc.building;
        sets.back().culture = house.culture; sets.back().sizeClass = house.sizeClass;
        const FootRule rule = FootRuleFor(sets.back());
        EXPECT_EQ(rule.style, kc.style);
        // A natural site, unedited: of those the site check accepts, the one whose ground falls furthest under the floor
        // (BuildSite's: the lowest of four corners) along the wall line, 1 m inside the pad.
        Vector3 slope = spawn;
        float dip = 0.0f;
        {
            Planetoid scratch("footscratch", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
            scratch.field = pf;
            scratch.plots = std::make_unique<PlotSet>();
            const float half = 0.5f * kCellSize * std::max(house.size.x, house.size.z);
            const float wx = 0.5f * kCellSize * house.size.x - 1.0f, wz = 0.5f * kCellSize * house.size.z - 1.0f;
            auto elev = [&](Vector3 p) { return pf->elevation(Vector3Normalize(p)); };
            for (int k = 1; k < 6000; ++k) {
                const float a = 2.4f * k, d = 200.0f + 2.0f * k;
                const Vector3 dir = Vector3Normalize(Vector3Add(spawn, Vector3Scale(Vector3Add(Vector3Scale(t1, cosf(a)), Vector3Scale(t2, sinf(a))), d / pf->radius)));
                const float e = pf->elevation(dir);
                const Vector3 u = Vector3Normalize(Vector3CrossProduct(dir, fabsf(dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
                const Vector3 v = Vector3CrossProduct(u, dir);
                const Vector3 ground = Vector3Scale(dir, pf->radius + e);
                float lo = e;
                for (int c = 0; c < 4; ++c) lo = std::min(lo, elev(Vector3Add(ground, Vector3Add(Vector3Scale(u, c & 1 ? half : -half), Vector3Scale(v, c & 2 ? half : -half)))));
                const float floorAt = e + floorf((lo - e) / kCellSize) * kCellSize - house.bury;
                float low = 1e9f; // along the walls, in the tangent frame (close to the plot's)
                for (int n = -6; n <= 6; ++n) {
                    const float f = n / 6.0f;
                    for (const Vector3& q : { Vector3{ f * wx, -wz, 0 }, Vector3{ f * wx, wz, 0 }, Vector3{ -wx, f * wz, 0 }, Vector3{ wx, f * wz, 0 } })
                        low = std::min(low, elev(Vector3Add(ground, Vector3Add(Vector3Scale(u, q.x), Vector3Scale(v, q.y)))));
                }
                if (floorAt - low > dip && SpotOk(*pf, dir, house.size, nullptr)) { dip = floorAt - low; slope = dir; }
            }
        }
        printf("footings, %s %s %s: natural site's wall line falls %.2f m under the floor\n", kc.culture, kc.size, kc.building, dip);
        for (int broken = 0; broken < 2; ++broken) {
            int left[2] = {}, slits[2] = {}, columns = 0, parts[2] = {};
            for (int footed = 0; footed < 2; ++footed) {
                Planetoid body("footing", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
                body.field = pf;
                Site site; site.any = true; site.set = (int)realSets; site.plan = -1; site.seed = 7u;
                site.dir = broken ? spawn : slope;
                if (broken) { // a hole beside the centre, below the floor level
                    const Vector3 at = Vector3Add(Vector3Scale(spawn, pf->radius + pf->elevation(spawn) - 1.0f), Vector3Scale(t1, 4.0f));
                    TerrainEdit hole{ at, 5.0f, 0.0f };
                    hole.carve = true;
                    ApplyTerrainEdit(body, hole, EditCause::Structure);
                }
                Structures_Reset();
                forcedBuilt = &house;
                noFootings = footed == 0;
                parts[footed] = BuildSite(&UnitTest::FieldOnlyScene(), body, *pf, kRingTile + 902, site, true);
                noFootings = false;
                forcedBuilt = nullptr;
                Plot* plot = body.plots ? body.plots->byId(lastSitePlot) : nullptr;
                ASSERT_NE(plot, nullptr);
                left[footed] = UnsupportedColumns(body, *plot, rule.pierEvery, columns, 0.5f); // half a cell under
                slits[footed] = UnsupportedColumns(body, *plot, rule.pierEvery, columns, 0.1f); // 5 cm under
            }
            printf("footings, %s %s %s, %s: %d foot columns, over air %d -> %d, over a slit %d -> %d, parts %d -> %d\n", kc.culture, kc.size, kc.building,
                   broken ? "hole" : "natural slope", columns, left[0], left[1], slits[0], slits[1], parts[0], parts[1]);
            // A natural dip shallower than a cell leaves no column over air (the small cottage's footprint finds none deeper).
            if (broken || dip > kCellSize) { EXPECT_GT(left[0], 0); natural += broken ? 0 : 1; }
            EXPECT_EQ(left[1], 0);
            // The foot row's own foundation carve runs after the footings' probe and can nibble the ground under a part: a few stay.
            EXPECT_LE(slits[1], columns / 10);
        }
    }
    EXPECT_GE(natural, 2); // the medium builds' footprints do find one
    noDungeons = wasNoDungeons;
    Structures_Reset();
    sets.resize(realSets);
}

TEST(StructuresSite, BatterCuts) {
    auto mark = [&](std::vector<uint8_t>& wall, int w, int x0, int x1, int z0, int z1) {
        for (int x = x0; x <= x1; ++x) { wall[x + z0 * w] = 1; wall[x + z1 * w] = 1; }
        for (int z = z0; z <= z1; ++z) { wall[x0 + z * w] = 1; wall[x1 + z * w] = 1; }
    };
    // The cut that covers column (x, z) of row z, or null if none does.
    auto coversCut = [&](const std::vector<SiteCut>& cuts, int x, int z) {
        for (const SiteCut& c : cuts) if (c.z == z && x >= c.x0 && x <= c.x1) return &c;
        return (const SiteCut*)nullptr;
    };
    { // Case 1: the border of x 10..19, z 10..19; the ground rises 0.2 m per column east of x 10
        const int w = 30, h = 30, margin = 4;
        std::vector<uint8_t> wall((size_t)w * h, 0);
        mark(wall, w, 10, 19, 10, 19);
        const std::vector<SiteRect> inside = SiteInteriorRects(wall, w, h);
        auto ground = [](int x, int z) { return 0.2f * (float)(x - 10); };
        const std::vector<SiteCut> cuts = SiteBatterCuts(wall, w, h, inside, margin, ground);
        EXPECT_GT(cuts.size(), 0u) << "a hill over the floor must be cut back";
        for (const SiteCut& c : cuts) {
            EXPECT_LE(c.x0, c.x1);
            EXPECT_GT(c.yTop, c.yTo);
            EXPECT_NEAR((double)c.yTo * 4.0, std::floor((double)c.yTo * 4.0), 1e-4) << "yTo must be a quarter metre";
            EXPECT_GE(c.x0, -margin); EXPECT_LE(c.x1, w + margin - 1);
            EXPECT_GE(c.z, -margin); EXPECT_LE(c.z, h + margin - 1);
            for (int x = c.x0; x <= c.x1; ++x) {
                EXPECT_FALSE(std::any_of(inside.begin(), inside.end(), [&](const SiteRect& r) {
                    return x >= r.x0 && x <= r.x1 && c.z >= r.z0 && c.z <= r.z1;
                })) << "a cut covers an inside column " << x << ", " << c.z;
                EXPECT_GE(x, 12) << "a cut covers a column inside the site";
            }
        }
        const SiteCut* c19 = coversCut(cuts, 19, 15); // a wall column with trim at its foot: d = 0, T = 0.25 m
        ASSERT_NE(c19, nullptr) << "no cut covers the wall column (19, 15)";
        EXPECT_NEAR(c19->yTo, 0.25f, 0.01f);
        EXPECT_EQ(coversCut(cuts, 10, 15), nullptr) << "the wall column (10, 15) at ground level is not cut";
        const SiteCut* c21 = coversCut(cuts, 21, 15); // one column past the wall: d = 1 m, T = 0.25 m
        ASSERT_NE(c21, nullptr) << "no cut covers (21, 15)";
        EXPECT_EQ(c21->x0, 19);
        EXPECT_NEAR(c21->yTo, 0.25f, 0.01f);
        EXPECT_NEAR(c21->yTop, 2.7f, 0.01f); // g = 2.2 m at x = 21, cut to half a metre over it
        const SiteCut* c27 = coversCut(cuts, 27, 15); // d = 4 m: T = 1.75 m
        ASSERT_NE(c27, nullptr) << "no cut covers (27, 15)";
        EXPECT_NEAR(c27->yTo, 1.75f, 0.01f);
        const SiteCut* c33 = coversCut(cuts, 33, 15); // d = 7 m: T = 3.25 m, g = 4.6 m
        ASSERT_NE(c33, nullptr) << "no cut covers (33, 15)";
        EXPECT_NEAR(c33->yTo, 3.25f, 0.01f);
    }
    { // Case 2: flat ground over the floor cuts nothing
        const int w = 30, h = 30, margin = 4;
        std::vector<uint8_t> wall((size_t)w * h, 0);
        mark(wall, w, 10, 19, 10, 19);
        const std::vector<SiteRect> inside = SiteInteriorRects(wall, w, h);
        auto ground = [](int x, int z) { (void)x; (void)z; return 0.0f; };
        EXPECT_TRUE(SiteBatterCuts(wall, w, h, inside, margin, ground).empty());
    }
    { // Case 3: an all-zero wall grid has no walls to batter from
        std::vector<uint8_t> wall((size_t)30 * 30, 0);
        auto ground = [](int x, int z) { return 0.2f * (float)(x - 10); };
        EXPECT_TRUE(SiteBatterCuts(wall, 30, 30, {}, 4, ground).empty());
    }
}

// (#3804 step 1) The rift arch set loads from its file: the pair placement needs it.
TEST(Structures, RiftArchSetLoads) {
    Set s;
    ASSERT_TRUE(LoadSet("resources/structures/rift_arch.st", s));
    EXPECT_EQ(s.name, "Rift arch");
    EXPECT_EQ(s.kind, "rift");
    EXPECT_TRUE(s.biomes.empty()); // "biomes any"
    ASSERT_FALSE(s.parts.empty());
    const int quartz = BuildMaterialForItem("quartz_block"), amethyst = BuildMaterialForItem("amethyst_block");
    int q = 0, am = 0;
    for (const Part& p : s.parts) { if (p.material == (uint8_t)quartz) ++q; else if (p.material == (uint8_t)amethyst) ++am; }
    EXPECT_GT(q, 0);
    EXPECT_GT(am, 0);
}

// (#3859) A fallen rift end on a test body, built, and the pieces a player places into it.
struct RiftBench {
    Planetoid body;
    std::shared_ptr<PlanetField> pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    Vector3 start{};
    Site end{};
    RiftBench(const char* name, int quarters = -1) : body(name, DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f) {
        Ensure();
        Structures_Reset();
        pf->foliageSeed = 4242u;
        body.field = pf;
        start = pf->findSpawnDir(7u);
        end = RiftEnd(*pf, start, 0, name);
        if (quarters >= 0) end.quarters = quarters;
        BuildSite(&UnitTest::FieldOnlyScene(), body, *pf, kRiftTile, end, false);
        for (BuildJob& j : jobs) RunJob(body, j, 1e9);
        jobs.clear();
    }
    ~RiftBench() { Structures_Reset(); }
    Plot& plot() { return *body.plots->plots.at(0); }
    RiftArch arch() { RiftArch a; RiftArchAt(body, *pf, end, a); return a; }
    // The missing pieces (keystone: that one, else the others).
    std::vector<Part> missing(bool keystone = false) {
        std::vector<Part> out;
        for (const RiftPiece& rp : arch().pieces) if (rp.state == RiftCell::Missing && rp.keystone == keystone) out.push_back(rp.part);
        return out;
    }
    void fill() { for (const Part& p : missing()) plot().place(p); }
    int at(const Part& p) { std::vector<std::pair<Int3, CellShape>> fp; Plot::Footprint(p, fp); return plot().partAt(fp.at(0).first); }
    Inventory relics() { Inventory inv; for (const auto& rp : RiftPieces(body.name)) inv.add(rp.first, rp.second); return inv; }
};

TEST(Structures, RiftCellStatesAtEveryTurn) {
    for (int q = 0; q < 4; ++q) {
        RiftBench b("riftturns", q);
        const RiftArch a = b.arch();
        int right = 0, missing = 0, keys = 0, stumps = 0, amethyst = 0;
        for (const RiftPiece& rp : a.pieces) {
            right += rp.state == RiftCell::Right; missing += rp.state == RiftCell::Missing; keys += rp.keystone; stumps += rp.stump;
            amethyst += rp.part.material == (uint8_t)BuildMaterialForItem("amethyst_block");
            EXPECT_EQ(rp.stump, rp.state == RiftCell::Right) << "turn " << q;
        }
        EXPECT_EQ(right, 4) << "turn " << q;
        EXPECT_EQ(missing, 9) << "turn " << q;
        EXPECT_EQ(keys, 1) << "turn " << q;
        EXPECT_EQ(stumps, 4) << "turn " << q;
        EXPECT_EQ(amethyst, 2) << "turn " << q;
        b.fill();
        for (const Part& p : b.missing(true)) b.plot().place(p);
        for (const RiftPiece& rp : b.arch().pieces) EXPECT_EQ(rp.state, RiftCell::Right) << "turn " << q;
    }
}

// A post stands in any orientation; another material, another shape or a microblock there is wrong.
TEST(Structures, RiftCellTakesAPostAnyWayAndNothingElse) {
    RiftBench b("riftposts");
    Part post{};
    for (const Part& p : b.missing()) if (p.type == PartType::Post) { post = p; break; }
    ASSERT_EQ(post.type, PartType::Post);
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(post, fp);
    const Int3 cell = fp.at(0).first;
    auto state = [&]() {
        for (const RiftPiece& rp : b.arch().pieces)
            if (SamePiece(rp.part, post)) return rp.state;
        return RiftCell::Wrong;
    };
    for (int o = 0; o < 24; ++o) {
        Part q = post;
        q.orient = (uint8_t)o;
        q.origin = Plot::SingleCellOrigin(q, cell);
        const int put = b.plot().place(q);
        ASSERT_GE(put, 0) << o;
        EXPECT_EQ(state(), RiftCell::Right) << o;
        ASSERT_TRUE(b.plot().remove(put));
    }
    Part stone = post, cube = post;
    stone.material = (uint8_t)BuildMaterialForItem("stone_brick");
    cube.type = PartType::Cube;
    cube.orient = 0;
    cube.origin = Plot::SingleCellOrigin(cube, cell);
    for (const Part& wrong : { stone, cube }) {
        const int put = b.plot().place(wrong);
        ASSERT_GE(put, 0);
        EXPECT_EQ(state(), RiftCell::Wrong);
        ASSERT_TRUE(b.plot().remove(put));
    }
    const Int3 lo{ cell.x * kMicroBits, cell.y * kMicroBits, cell.z * kMicroBits };
    b.plot().microApply({ lo, { lo.x + kMicroBits, lo.y + kMicroBits, lo.z + kMicroBits }, post.material }); // a whole cell of quartz microblocks
    EXPECT_EQ(state(), RiftCell::Wrong);
}

TEST(Structures, RiftKeystoneEarlyIsRefusedAndLastCompletes) {
    RiftBench b("riftkey");
    ASSERT_EQ(b.missing(true).size(), 1u);
    const Part key = b.missing(true)[0];
    EXPECT_TRUE(Structures_RiftKeystoneEarly(b.body, b.plot(), key));
    std::vector<Part> rest = b.missing();
    ASSERT_EQ(rest.size(), 8u);
    EXPECT_FALSE(Structures_RiftKeystoneEarly(b.body, b.plot(), rest[0]));
    Inventory inv = b.relics();
    for (size_t i = 0; i + 1 < rest.size(); ++i) b.plot().place(rest[i]);
    EXPECT_TRUE(Structures_RiftKeystoneEarly(b.body, b.plot(), key)); // one cell still open
    b.plot().place(rest.back());
    EXPECT_FALSE(Structures_RiftKeystoneEarly(b.body, b.plot(), key));
    int end = -1;
    EXPECT_EQ(Structures_RiftAfterPlace(b.body, b.plot(), inv, &end), RiftRepairResult::Unfilled);
    b.plot().place(key);
    EXPECT_EQ(Structures_RiftAfterPlace(b.body, b.plot(), inv, &end), RiftRepairResult::Repaired);
    EXPECT_EQ(end, 0);
    for (const auto& rp : RiftPieces(b.body.name)) EXPECT_EQ(inv.count(rp.first), 0) << rp.first;
    // once only
    Inventory again = b.relics();
    EXPECT_EQ(Structures_RiftAfterPlace(b.body, b.plot(), again, &end), RiftRepairResult::AlreadyRepaired);
    for (const auto& rp : RiftPieces(b.body.name)) EXPECT_EQ(again.count(rp.first), rp.second) << rp.first;
    // rebuilding a repaired end costs no relics and drops no keystone
    ASSERT_TRUE(b.plot().remove(b.at(rest[0])));
    EXPECT_EQ(Structures_RiftKeystoneLoose(b.body, b.plot()), -1);
    ASSERT_GE(b.plot().place(rest[0]), 0);
    EXPECT_EQ(Structures_RiftAfterPlace(b.body, b.plot(), again, &end), RiftRepairResult::AlreadyRepaired);
    EXPECT_EQ(repairedEnds.at(b.body.name).size(), 1u);
}

// Without the relics the filled arch stays unlit; E with them completes it. A break drops the keystone.
TEST(Structures, RiftFilledArchWaitsForRelicsAndABreakDropsTheKeystone) {
    RiftBench b("riftwait");
    const Part key = b.missing(true).at(0);
    const std::vector<Part> rest = b.missing();
    b.fill();
    b.plot().place(key);
    Inventory none;
    EXPECT_EQ(Structures_RiftAfterPlace(b.body, b.plot(), none), RiftRepairResult::MissingPieces);
    EXPECT_TRUE(repairedEnds.empty());
    EXPECT_EQ(Structures_RiftKeystoneLoose(b.body, b.plot()), -1); // nothing broken
    ASSERT_TRUE(b.plot().remove(b.at(rest[0])));
    const int loose = Structures_RiftKeystoneLoose(b.body, b.plot());
    ASSERT_EQ(loose, b.at(key));
    ASSERT_TRUE(b.plot().remove(loose));
    b.plot().place(rest[0]);
    b.plot().place(key);
    Inventory inv = b.relics();
    EXPECT_EQ(Structures_RepairRift(b.body, *b.pf, b.start, 0, inv), RiftRepairResult::Repaired);
}

TEST(Structures, RiftStumpsAreTheOnlyUnbreakableParts) {
    RiftBench b("riftstumps");
    ASSERT_EQ(b.plot().partCount(), 4);
    for (int i = 0; i < 4; ++i) EXPECT_TRUE(Structures_RiftStump(b.body, b.plot(), i)) << i;
    for (const Part& p : b.missing()) {
        const int put = b.plot().place(p);
        ASSERT_GE(put, 0);
        EXPECT_FALSE(Structures_RiftStump(b.body, b.plot(), put));
    }
}

// A drive cannot take a stump along, so it cannot be moved off and put back by RiftRestoreStumps: posts are no full
// cells, and the walk stops at them.
TEST(Structures, RiftStumpsAreNotPartOfAContraptionLoad) {
    RiftBench b("riftdrive", 0);
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(b.plot().parts[0], fp);
    const Int3 s = fp.at(0).first;
    std::vector<int> load;
    const char* why = "";
    const int drive = b.plot().place(Part{ PartType::Bearing, { s.x, s.y, s.z - 1 }, 0, 0 });
    ASSERT_GE(drive, 0);
    EXPECT_FALSE(Contraption_BodyParts(b.plot(), b.body.netId, drive, 0, load, &why));
    EXPECT_STREQ(why, "Nothing to move");
    ASSERT_TRUE(b.plot().remove(drive));
    const int block = b.plot().place(Part{ PartType::Cube, { s.x, s.y, s.z - 1 }, 0, (uint8_t)BuildMaterialForItem("stone_brick") });
    const int behind = b.plot().place(Part{ PartType::Bearing, { s.x, s.y, s.z - 2 }, 0, 0 });
    ASSERT_TRUE(block >= 0 && behind >= 0);
    ASSERT_TRUE(Contraption_BodyParts(b.plot(), b.body.netId, behind, 0, load, &why)) << why;
    EXPECT_EQ(load, std::vector<int>{ block }); // the stump beside the block stays
}

// An old whole arch: E takes the relics only.
TEST(Structures, RiftOldWholeArchTakesRelicsOnly) {
    RiftBench b("riftwhole");
    b.fill();
    b.plot().place(b.missing(true).at(0));
    Inventory inv = b.relics();
    inv.add("quartz_block", 5);
    EXPECT_EQ(Structures_RepairRift(b.body, *b.pf, b.start, 0, inv), RiftRepairResult::Repaired);
    EXPECT_EQ(inv.count("quartz_block"), 5);
}

// A save that lost every stump (a plot with no parts is not saved) gets them back, on one plot, the site listed once.
TEST(Structures, RiftLostStumpsArePutBack) {
    RiftBench b("riftmined");
    b.body.plots->plots.clear();
    RiftRestoreStumps(b.body, *b.pf, b.start, 0, b.arch().ground);
    ASSERT_EQ(b.body.plots->plots.size(), 1u);
    EXPECT_EQ(b.plot().partCount(), 4);
    RiftRestoreStumps(b.body, *b.pf, b.start, 0, b.arch().ground);
    EXPECT_EQ(b.plot().partCount(), 4);
    EXPECT_EQ(builtSites.size(), 1u);
}

// A half-filled arch is the same after save and reload of the structures.
TEST(Structures, RiftHalfFilledArchSurvivesSaveAndReload) {
    RiftBench b("riftsave");
    const std::vector<Part> rest = b.missing();
    for (size_t i = 0; i < 4; ++i) b.plot().place(rest[i]);
    FILE* plots = tmpfile(), *f = tmpfile();
    ASSERT_TRUE(plots && f);
    b.body.plots->save(plots); Structures_Save(f);
    fflush(plots); rewind(plots); fflush(f); rewind(f);
    Structures_Reset();
    char tok[64] = {};
    while (fscanf(f, " %63s", tok) == 1) Structures_LoadLine(tok, f);
    b.body.plots = std::make_unique<PlotSet>();
    ASSERT_TRUE(b.body.plots->load(plots));
    fclose(plots); fclose(f);
    int missing = 0;
    for (const RiftPiece& rp : b.arch().pieces) { missing += rp.state == RiftCell::Missing; EXPECT_NE(rp.state, RiftCell::Wrong); }
    EXPECT_EQ(missing, 5);
}

// (#3804 step 2) The rift pair comes from the seed: both ends exist, far apart, the same on a repeat call,
// elsewhere on another world seed, and SiteOf finds them through their tiles.
TEST(Structures, RiftPairComesFromTheSeed) {
    Ensure();
    PlanetField pf(7u, 60000.0f, false);
    pf.foliageSeed = 4242u; // bare defaults to 0
    // The start is pinned so the test does not move with the spawn scorer (#1883). Restore before any assertion.
    const char* savedSpawnScore = getenv("RAYLIBGAME_SPAWN_SCORE");
    struct RestoreSpawnScore {
        const char* value;
        ~RestoreSpawnScore() {
#ifdef _WIN32
            _putenv_s("RAYLIBGAME_SPAWN_SCORE", value ? value : "");
#else
            if (value) setenv("RAYLIBGAME_SPAWN_SCORE", value, 1);
            else unsetenv("RAYLIBGAME_SPAWN_SCORE");
#endif
        }
    } restoreSpawnScore{savedSpawnScore};
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_SPAWN_SCORE", "0");
#else
    setenv("RAYLIBGAME_SPAWN_SCORE", "0", 1);
#endif
    const Vector3 start = pf.findSpawnDir(7u);
    const Site a = RiftEnd(pf, start, 0, "seedtest"), b = RiftEnd(pf, start, 1, "seedtest");
    ASSERT_TRUE(a.any);
    ASSERT_TRUE(b.any);
    EXPECT_GE(GroundDistance(a.dir, b.dir, pf.radius), kRiftApart);
    EXPECT_GT(GroundDistance(a.dir, start, pf.radius), kSpawnKeepOut);
    EXPECT_GT(GroundDistance(b.dir, start, pf.radius), kSpawnKeepOut);
    EXPECT_FALSE(Wet(pf, a.dir)); // (#3804) neither end is in water
    EXPECT_FALSE(Wet(pf, b.dir));
    const Site again = RiftEnd(pf, start, 0, "seedtest"); // a repeat call: the same start gives the same end
    EXPECT_EQ(Vector3Distance(again.dir, a.dir), 0.0f);
    PlanetField pf2(8u, 60000.0f, false); // another world seed: the pair follows terrainSeed()
    pf2.foliageSeed = 4242u;
    const Site c = RiftEnd(pf2, pf2.findSpawnDir(8u), 0, "seedtest");
    ASSERT_TRUE(c.any);
    EXPECT_GT(GroundDistance(c.dir, a.dir, pf.radius), 1.0f);
    const Site sa = SiteOf(pf, kRiftTile, Vector3{ 0, 1, 0 }, pf.radius, start, "seedtest");
    const Site sb = SiteOf(pf, kRiftTile + 1, Vector3{ 0, 1, 0 }, pf.radius, start, "seedtest");
    EXPECT_EQ(Vector3Distance(sa.dir, a.dir), 0.0f);
    EXPECT_EQ(Vector3Distance(sb.dir, b.dir), 0.0f);
}

// (#3804 step 1) NearestSite sees the rift ends: at one end the query finds the end itself, "Rift arch".
TEST(Structures, NearestSiteSeesTheRiftEnd) {
    Ensure();
    Planetoid body("rifttest", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u; // a bare PlanetField defaults foliageSeed to 0
    body.field = pf;
    const Site b = RiftEnd(*pf, pf->findSpawnDir(7u), 1, "rifttest");
    ASSERT_TRUE(b.any);
    const Vector3 local = Vector3Scale(b.dir, pf->radius + pf->elevation(b.dir));
    Vector3 at;
    std::string set;
    ASSERT_TRUE(Structures_NearestSite(body, local, 100.0f, at, set));
    EXPECT_EQ(set, "Rift arch");
    EXPECT_LT(Vector3Distance(at, local), 1.0f);
}

TEST(Structures, EnteringARuinOrADungeon) {
    EXPECT_EQ(Structures_EntryFor(true, false, 3.0f, 0.0f), SiteEntry::Ruin);
    EXPECT_EQ(Structures_EntryFor(true, false, 20.0f, 0.0f), SiteEntry::None);
    EXPECT_EQ(Structures_EntryFor(false, false, 3.0f, 0.0f), SiteEntry::None);  // a camp
    EXPECT_EQ(Structures_EntryFor(true, false, 3.0f, 30.0f), SiteEntry::None);  // a cave far below a ruin
    EXPECT_EQ(Structures_EntryFor(true, true, 15.0f, 6.0f), SiteEntry::Dungeon);
    EXPECT_EQ(Structures_EntryFor(true, true, 3.0f, 0.0f), SiteEntry::Ruin);    // above a dungeon
}

// (#5256) Entry is judged from the seed alone: nothing is built here (as on a joined client).
TEST(Structures, EnteringARuinNeedsNoBuiltSites) {
    Ensure();
    Planetoid body("entrytest", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u; // a bare PlanetField defaults foliageSeed to 0
    body.field = pf;
    const Site ruin = RingSite(*pf, StartOf(*pf, body.seed), 1); // the start Structures_EntryAt uses
    ASSERT_TRUE(ruin.any);
    const float ground = pf->radius + pf->elevation(ruin.dir);
    EXPECT_EQ(Structures_EntryAt(body, Vector3Scale(ruin.dir, ground)), SiteEntry::Ruin);
    EXPECT_EQ(Structures_EntryAt(body, Vector3Scale(ruin.dir, ground + 100.0f)), SiteEntry::None);
}

// (#5256) The 8 m ruin limit holds on a 60 km body, where a float acos of the dot reads 0 or 21 m and nothing between.
TEST(Structures, RuinEntryDistanceHoldsOn60kmBody) {
    Ensure();
    Planetoid body("entrytest", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    const Site ruin = RingSite(*pf, StartOf(*pf, body.seed), 1);
    ASSERT_TRUE(ruin.any);
    Vector3 t1, t2; TangentAxes(ruin.dir, t1, t2);
    int missedInside = 0, enteredOutside = 0;
    for (int bearing = 0; bearing < 16; ++bearing)
        for (int metres = 0; metres <= 16; ++metres) {
            if (metres > 6 && metres < 10) continue; // clear of the limit itself
            const float a = bearing * PI / 8.0f, r = metres / pf->radius;
            const Vector3 d = Vector3Normalize(Vector3Add(ruin.dir, Vector3Add(Vector3Scale(t1, cosf(a) * r), Vector3Scale(t2, sinf(a) * r))));
            const SiteEntry e = Structures_EntryAt(body, Vector3Scale(d, pf->radius + pf->elevation(d)));
            if (metres <= 6 && e != SiteEntry::Ruin) ++missedInside;
            if (metres >= 10 && e != SiteEntry::None) ++enteredOutside;
        }
    EXPECT_EQ(missedInside, 0);
    EXPECT_EQ(enteredOutside, 0);
}

// (#5799) Short ground distances are exact on a 60 km body (a float acos of the dot read 0 or 21 m), and long ones still hold.
TEST(Structures, GroundDistanceHoldsAtShortRange) {
    const float R = 60000.0f;
    const Vector3 a = Vector3Normalize({ 0.3f, 0.8f, -0.5f });
    Vector3 t1, t2; TangentAxes(a, t1, t2);
    float worst = 0.0f;
    for (int bearing = 0; bearing < 16; ++bearing)
        for (int metres = 0; metres <= 200; ++metres) {
            const float h = bearing * PI / 8.0f, r = metres / R;
            const Vector3 b = Vector3Normalize(Vector3Add(a, Vector3Add(Vector3Scale(t1, cosf(h) * r), Vector3Scale(t2, sinf(h) * r))));
            worst = std::max(worst, fabsf(GroundDistance(a, b, R) - metres));
        }
    EXPECT_LT(worst, 0.05f);
    EXPECT_NEAR(GroundDistance(a, t1, R), PI * 0.5f * R, 0.1f);
    EXPECT_NEAR(GroundDistance(a, Vector3Negate(a), R), PI * R, 0.1f);
}

// (#3822) The site scans see an UNBUILT precursor site: its tile is reserved, so no grid sample returns it.
TEST(Structures, SiteScansSeeUnbuiltPrecursorSites) {
    Ensure();
    Planetoid body("precscan", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    precursorCounts["precscan"] = 1;
    const Site site = SiteOf(*pf, kPrecursorTile, Vector3{ 0, 1, 0 }, pf->radius, StartOf(*pf, body.seed), body.name);
    const Vector3 local = Vector3Scale(site.dir, pf->radius + pf->elevation(site.dir));
    Vector3 at{};
    std::string set, revealed;
    const bool nearest = Structures_NearestSite(body, local, 100.0f, at, set);
    std::vector<SiteInfo> near;
    Structures_SitesNear(body, local, 100.0f, near);
    const bool hit = Structures_RevealFragment(body, local, 100.0f, revealed);
    const size_t marked = foundTiles["precscan"].count(kPrecursorTile);
    precursorCounts.erase("precscan"); // leave no mark for later tests
    foundTiles.erase("precscan");
    ASSERT_TRUE(site.any);
    EXPECT_TRUE(nearest);
    EXPECT_LT(Vector3Distance(at, local), 1.0f);
    EXPECT_EQ(near.size(), 1u);
    if (!near.empty()) EXPECT_LT(near[0].distance, 1.0f);
    EXPECT_TRUE(hit);
    EXPECT_EQ(marked, 1u);
}

// (#1692) The fragment reveal finds the nearest undiscovered site round a point, skips the tiles already revealed,
// and is deterministic (the same point gives the same set again).
TEST(Structures, FragmentRevealsNearestUndiscoveredSite) {
    Ensure();
    Planetoid body("fragmenttest", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u; // a bare PlanetField defaults foliageSeed to 0
    body.field = pf;
    // The start is pinned so the test does not move with the spawn scorer (#1883). Restore before any assertion.
    const char* savedSpawnScore = getenv("RAYLIBGAME_SPAWN_SCORE");
    struct RestoreSpawnScore {
        const char* value;
        ~RestoreSpawnScore() {
#ifdef _WIN32
            _putenv_s("RAYLIBGAME_SPAWN_SCORE", value ? value : "");
#else
            if (value) setenv("RAYLIBGAME_SPAWN_SCORE", value, 1);
            else unsetenv("RAYLIBGAME_SPAWN_SCORE");
#endif
        }
    } restoreSpawnScore{savedSpawnScore};
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_SPAWN_SCORE", "0");
#else
    setenv("RAYLIBGAME_SPAWN_SCORE", "0", 1);
#endif
    const Vector3 start = pf->findSpawnDir(7u);
    foundTiles["fragmenttest"].clear();
    const Vector3 local = Vector3Scale(start, pf->radius); // the spawn point
    std::string set1, set2, set3;
    const std::unordered_set<uint64_t> foundBefore = foundTiles["fragmenttest"];
    { // (#1692 slice 2) this test is the surface reveal: mark every underground site the capped scan sees as found
        std::vector<UndergroundSite> under;
        UndergroundSites_Near(*pf, local, kFragmentUnderRange, under);
        for (const UndergroundSite& u : under) underFound["fragmenttest"].insert(UnderKey(u.cx, u.cy, u.cz));
    }
    ASSERT_TRUE(Structures_RevealFragment(body, local, 3000.0f, set1));
    ASSERT_EQ(foundTiles["fragmenttest"].size(), 1u);
    { // (#1692) nearest-ness by independent brute-force scan
        const Vector3 up = Vector3Normalize(local);
        const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const Vector3 t2 = Vector3CrossProduct(t1, up);
        const float range = 3000.0f;
        std::unordered_set<uint64_t> seen;
        uint64_t nearestTile = 0; float nearestD = range; bool any = false;
        auto consider = [&](uint64_t tile, const Site& s) {
            if (!s.any || seen.count(tile) || foundBefore.count(tile)) return;
            const Vector3 p = Vector3Scale(s.dir, pf->radius + pf->elevation(s.dir));
            const float d = Vector3Distance(p, local);
            if (d < nearestD) { nearestD = d; nearestTile = tile; any = true; }
        };
        const int R = (int)ceilf(range / (kTile * 0.5f)) + 1;
        for (int a = -R; a <= R; ++a)
            for (int b = -R; b <= R; ++b) {
                Vector3 centre;
                const uint64_t tile = TileOf(Vector3Normalize(Vector3Add(up, Vector3Add(Vector3Scale(t1, a * kTile * 0.5f / pf->radius), Vector3Scale(t2, b * kTile * 0.5f / pf->radius)))), pf->radius, &centre);
                consider(tile, SiteOf(*pf, tile, centre, pf->radius, StartOf(*pf, body.seed), body.name));
            }
        for (uint64_t t : { kRingTile, kRingTile + 1, kRiftTile, kRiftTile + 1 })
            consider(t, SiteOf(*pf, t, Vector3{ 0, 1, 0 }, pf->radius, StartOf(*pf, body.seed), body.name));
        ASSERT_TRUE(any);
        EXPECT_EQ(*foundTiles["fragmenttest"].begin(), nearestTile);
    }
    ASSERT_TRUE(Structures_RevealFragment(body, local, 3000.0f, set2)); // the revealed tile is skipped
    EXPECT_EQ(foundTiles["fragmenttest"].size(), 2u);
    foundTiles["fragmenttest"].clear();
    ASSERT_TRUE(Structures_RevealFragment(body, local, 3000.0f, set3));
    EXPECT_EQ(set3, set1); // deterministic
    foundTiles["fragmenttest"].clear(); // leave no mark for later tests
    underFound["fragmenttest"].clear();
}

// (#1692 slice 2) A fragment also reveals the nearest undiscovered underground site when it is nearer than the surface
// site (or no surface site is in range); the found cells survive the save token under_found, and a read with every
// nearby underground site found is the surface reveal again.
TEST(Structures, FragmentRevealsUndergroundSites) {
    Ensure();
    Planetoid body("undertest", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    Structures_Reset();
    const Vector3 spawn = Vector3Scale(pf->findSpawnDir(7u), pf->radius);
    std::vector<UndergroundSite> near;
    UndergroundSites_Near(*pf, spawn, kFragmentUnderRange, near);
    ASSERT_GE(near.size(), 2u) << "precondition: seed 7 has at least 2 underground sites within kFragmentUnderRange of the spawn; if the generator changed, pick another seed here";
    // Standing at a site's centre, that site is the nearest thing in range: it is revealed, and only it.
    const UndergroundSite& a = near[0];
    std::string set;
    ASSERT_TRUE(Structures_RevealFragment(body, a.centre, kFragmentUnderRange, set));
    EXPECT_EQ(underFound["undertest"].size(), 1u);
    EXPECT_EQ(underFound["undertest"].count(UnderKey(a.cx, a.cy, a.cz)), 1u);
    EXPECT_TRUE(set == "Underground mine" || set == "Underground ruin");
    EXPECT_TRUE(foundTiles["undertest"].empty());
    // A re-read points at the next undiscovered one, the nearest of the rest.
    uint64_t nextKey = 0; float nextD = kFragmentUnderRange;
    std::vector<UndergroundSite> aroundA;
    UndergroundSites_Near(*pf, a.centre, kFragmentUnderRange, aroundA); // the reveal's own candidates (round a, not round the spawn)
    for (const UndergroundSite& u : aroundA) {
        if (UnderKey(u.cx, u.cy, u.cz) == UnderKey(a.cx, a.cy, a.cz)) continue;
        const float d = Vector3Distance(u.centre, a.centre);
        if (d < nextD) { nextD = d; nextKey = UnderKey(u.cx, u.cy, u.cz); }
    }
    std::string set2;
    ASSERT_TRUE(Structures_RevealFragment(body, a.centre, kFragmentUnderRange, set2));
    EXPECT_EQ(underFound["undertest"].size() + foundTiles["undertest"].size(), 2u);
    ASSERT_LT(nextD, kFragmentUnderRange) << "precondition: a second underground site within range of the first";
    // The second read is the nearer of that site and any surface site; when it is the underground one it is the nearest.
    if (underFound["undertest"].size() == 2u) EXPECT_EQ(underFound["undertest"].count(nextKey), 1u);
    // Round-trip through the save: old saves have no token (the empty set), a new one restores the ids.
    FILE* f = tmpfile();
    ASSERT_TRUE(f != nullptr);
    Structures_Save(f);
    fflush(f);
    rewind(f);
    const std::unordered_set<uint64_t> saved = underFound["undertest"];
    Structures_Reset();
    EXPECT_TRUE(underFound.empty());
    char tok[64] = {};
    while (fscanf(f, " %63s", tok) == 1) Structures_LoadLine(tok, f);
    fclose(f);
    EXPECT_EQ(underFound["undertest"], saved);
    FILE* old = tmpfile();
    ASSERT_TRUE(old != nullptr);
    fprintf(old, "structure_found undertest 0\n");
    fflush(old); rewind(old);
    Structures_Reset();
    while (fscanf(old, " %63s", tok) == 1) Structures_LoadLine(tok, old);
    fclose(old);
    EXPECT_TRUE(underFound.empty()) << "an old save loads with no underground sites found";
    // Every underground site in range found: the read is the surface behaviour (or false), never an underground site.
    for (const UndergroundSite& u : near) underFound["undertest"].insert(UnderKey(u.cx, u.cy, u.cz));
    const size_t underBefore = underFound["undertest"].size();
    std::vector<UndergroundSite> all;
    UndergroundSites_Near(*pf, spawn, kFragmentUnderRange, all);
    for (const UndergroundSite& u : all) underFound["undertest"].insert(UnderKey(u.cx, u.cy, u.cz));
    const size_t allBefore = underFound["undertest"].size();
    std::string set3;
    Structures_RevealFragment(body, spawn, kFragmentUnderRange, set3);
    EXPECT_EQ(underFound["undertest"].size(), allBefore) << "no underground site was newly revealed";
    EXPECT_GE(allBefore, underBefore);
    EXPECT_NE(set3, "Underground mine");
    EXPECT_NE(set3, "Underground ruin");
    // A truncated under_found line and a huge count return promptly and leave the set consistent.
    Structures_Reset();
    char tok2[64] = {};
    FILE* bad = tmpfile();
    ASSERT_TRUE(bad != nullptr);
    fprintf(bad, "under_found undertest 5 11 22\nunder_found undertest 18446744073709551615 33\nunder_found other 3\n");
    fflush(bad); rewind(bad);
    while (fscanf(bad, " %63s", tok2) == 1) Structures_LoadLine(tok2, bad);
    fclose(bad);
    EXPECT_EQ(underFound["undertest"], (std::unordered_set<uint64_t>{ 11u, 22u })) << "the truncated line keeps what it read; the huge count is rejected";
    EXPECT_TRUE(underFound["other"].empty());
    Structures_Reset(); // leave no mark for later tests
}

// (#5166) A corrupt huge count with a truncated list stops at the first failed read instead of spinning the load.
TEST(Structures, TruncatedCountedLinesLoadPromptly) {
    Structures_Reset();
    FILE* f = tmpfile();
    ASSERT_TRUE(f != nullptr);
    fputs("structure_tiles cut 18446744073709551615 11\n"
          "structure_found cut 18446744073709551615 22\n"
          "structure_rifts cut 18446744073709551615 1\n"
          "structure_kinds 18446744073709551615 ruin\n", f); // kinds last: any word reads as a kind
    rewind(f);
    char tok[64] = {};
    while (fscanf(f, " %63s", tok) == 1) Structures_LoadLine(tok, f);
    fclose(f);
    EXPECT_EQ(builtTiles["cut"], (std::unordered_set<uint64_t>{ 11u }));
    EXPECT_EQ(foundTiles["cut"], (std::unordered_set<uint64_t>{ 22u }));
    EXPECT_EQ(repairedEnds["cut"].size(), 1u);
    EXPECT_EQ(foundKinds.count("ruin"), 1u);
    Structures_Reset(); // leave no mark for later tests
}

// (#3859 step 2) The relic pieces parse from their file; the repaired ends survive a save/load
// round-trip and RiftPair.repaired derives from both ends (GUESS: one end is not fixed).
TEST(Structures, RiftRepairStateSavesAndLoads) {
    Ensure();
    ASSERT_EQ(relicPieces.size(), 2u); // the GUESS list in resources/data/gate_relics.txt
    ASSERT_EQ(relicPieces[0].first, "relic_shard"); EXPECT_EQ(relicPieces[0].second, 1);
    ASSERT_EQ(relicPieces[1].first, "relic_dust"); EXPECT_EQ(relicPieces[1].second, 2);
    ASSERT_EQ(firstPieces.size(), 1u);
    ASSERT_EQ(firstPieces[0].first, "ancient_relic"); EXPECT_EQ(firstPieces[0].second, 1);
    PlanetField pf(7u, 60000.0f, false);
    const Vector3 start = Vector3{ 1.0f, 0.0f, 0.0f }; // any start: only the repaired flag is read
    Structures_Reset(); // a clean world: the round-trip below saves this test's state alone
    repairedEnds["riftsave"].insert(1);
    EXPECT_FALSE(RiftPairFor(pf, start, "riftsave").repaired); // one end: the gate is not fixed
    repairedEnds["riftsave"].insert(0);
    EXPECT_TRUE(RiftPairFor(pf, start, "riftsave").repaired); // both ends (GUESS)
    FILE* f = tmpfile();
    ASSERT_TRUE(f != nullptr);
    Structures_Save(f);
    fflush(f);
    rewind(f);
    Structures_Reset(); // the load path's reset: the saved ends are gone before the lines come back
    EXPECT_TRUE(repairedEnds.empty());
    char tok[64] = {};
    while (fscanf(f, " %63s", tok) == 1) Structures_LoadLine(tok, f);
    fclose(f);
    EXPECT_EQ(repairedEnds.size(), 1u);
    EXPECT_TRUE(repairedEnds.count("riftsave") == 1);
    EXPECT_EQ(repairedEnds["riftsave"].size(), 2u);
    EXPECT_TRUE(RiftPairFor(pf, start, "riftsave").repaired); // derived again after the load
    repairedEnds.clear(); // leave no mark for later tests
    // Second round-trip: slice-1 form "structure_rifts 1 1\n" loads as body ""
    FILE* f2 = tmpfile();
    ASSERT_TRUE(f2 != nullptr);
    fprintf(f2, "structure_rifts 1 1\n");
    fflush(f2);
    rewind(f2);
    Structures_Reset();
    char tok2[64] = {};
    while (fscanf(f2, " %63s", tok2) == 1) Structures_LoadLine(tok2, f2);
    fclose(f2);
    ASSERT_EQ(repairedEnds.size(), 1u);
    EXPECT_TRUE(repairedEnds.count("") == 1);
    EXPECT_TRUE(repairedEnds[""].count(1) == 1);
    repairedEnds.clear();
}

TEST(Structures, RiftRepairConsumesPiecesAndSaves) {
    Ensure();
    Planetoid body("riftfix", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    // The start is pinned so the test does not move with the spawn scorer (#1883). Restore before any assertion.
    const char* savedSpawnScore = getenv("RAYLIBGAME_SPAWN_SCORE");
    struct RestoreSpawnScore {
        const char* value;
        ~RestoreSpawnScore() {
#ifdef _WIN32
            _putenv_s("RAYLIBGAME_SPAWN_SCORE", value ? value : "");
#else
            if (value) setenv("RAYLIBGAME_SPAWN_SCORE", value, 1);
            else unsetenv("RAYLIBGAME_SPAWN_SCORE");
#endif
        }
    } restoreSpawnScore{savedSpawnScore};
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_SPAWN_SCORE", "0");
#else
    setenv("RAYLIBGAME_SPAWN_SCORE", "0", 1);
#endif
    const Vector3 start = pf->findSpawnDir(7u);
    Structures_Reset();
    Scene& world = UnitTest::FieldOnlyScene(); // BuildSite uses the Scene only for set guards; rift_arch.st has none
    auto build = [&](int k) {
        ASSERT_GE(BuildSite(&world, body, *pf, kRiftTile + (uint64_t)k, RiftEnd(*pf, start, k, body.name), false), 0);
        RunJob(body, jobs.back(), 1e9);
        jobs.clear();
    };
    Inventory inv;
    build(0);
    EXPECT_EQ(Structures_RepairRift(body, *pf, start, 0, inv), RiftRepairResult::Unfilled);
    EXPECT_EQ(Structures_TestFillRift(body, start, 0), 9);
    EXPECT_EQ(Structures_RepairRift(body, *pf, start, 0, inv), RiftRepairResult::MissingPieces);
    for (const auto& rp : RiftPieces(body.name)) inv.add(rp.first, rp.second);
    EXPECT_EQ(Structures_RepairRift(body, *pf, start, 0, inv), RiftRepairResult::Repaired);
    EXPECT_EQ(inv.count("ancient_relic"), 0); // the pieces went with it
    EXPECT_TRUE(repairedEnds.count("riftfix") == 1);
    EXPECT_FALSE(RiftPairFor(*pf, start, "riftfix").repaired); // one end is not the gate
    EXPECT_EQ(Structures_RepairRift(body, *pf, start, 0, inv), RiftRepairResult::AlreadyRepaired);
    for (const auto& rp : RiftPieces(body.name)) inv.add(rp.first, rp.second);
    EXPECT_EQ(inv.count("ancient_relic"), 0); // the far end takes shards and dust only
    build(1);
    EXPECT_EQ(Structures_TestFillRift(body, start, 1), 9);
    EXPECT_EQ(Structures_RepairRift(body, *pf, start, 1, inv), RiftRepairResult::Repaired);
    EXPECT_EQ(inv.count("relic_shard") + inv.count("relic_dust"), 0);
    EXPECT_TRUE(RiftPairFor(*pf, start, "riftfix").repaired); // both ends: the gate is fixed
    FILE* f = tmpfile();
    ASSERT_TRUE(f != nullptr);
    Structures_Save(f); fflush(f); rewind(f);
    Structures_Reset();
    EXPECT_TRUE(repairedEnds.empty());
    char tok[64] = {};
    while (fscanf(f, " %63s", tok) == 1) Structures_LoadLine(tok, f);
    fclose(f);
    EXPECT_EQ(repairedEnds.size(), 1u);
    EXPECT_EQ(repairedEnds["riftfix"].size(), 2u);
    repairedEnds.clear();
}

// (#3859) The outline's cell states agree with what BuildSite builds, at all four turns: the fallen arch has 4 pieces
// right and 9 missing, the whole one 13 right; a post turned another way is right, another material is wrong.
TEST(Structures, RiftArchCellStates) {
    Ensure();
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    Scene& world = UnitTest::FieldOnlyScene();
    for (int q = 0; q < 4; ++q) {
        Structures_Reset();
        Planetoid body("riftcells", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
        body.field = pf;
        Site end = RiftEnd(*pf, pf->findSpawnDir(7u), 0, body.name);
        ASSERT_TRUE(end.any);
        end.quarters = q;
        auto count = [&](RiftCell state) {
            RiftArch arch;
            RiftArchAt(body, *pf, end, arch);
            return (int)std::count_if(arch.pieces.begin(), arch.pieces.end(), [&](const RiftPiece& p) { return p.state == state; });
        };
        EXPECT_EQ(count(RiftCell::Missing), 13) << q; // no plot yet
        ASSERT_GE(BuildSite(&world, body, *pf, kRiftTile, end, false), 0);
        RunJob(body, jobs.back(), 1e9);
        jobs.clear();
        EXPECT_EQ(count(RiftCell::Right), 4) << q;
        EXPECT_EQ(count(RiftCell::Missing), 9) << q;
        RiftArch arch;
        RiftArchAt(body, *pf, end, arch);
        EXPECT_EQ(arch.plot, body.plots->plots[0]->id) << q;
        std::vector<Part> posts;
        for (const RiftPiece& p : arch.pieces)
            if (p.state == RiftCell::Missing && p.part.type == PartType::Post) posts.push_back(p.part);
        ASSERT_GE(posts.size(), 2u) << q;
        Plot& plot = *body.plots->plots[0];
        Part other = posts[0];
        other.material = (uint8_t)BuildMaterialForItem("amethyst_block");
        ASSERT_GE(plot.place(other), 0) << q;
        EXPECT_EQ(count(RiftCell::Wrong), 1) << q;
        ASSERT_GE(plot.place(posts[1]), 0) << q;
        EXPECT_EQ(count(RiftCell::Right), 5) << q;
        body.plots.reset(); // and the whole arch, forced
        builtSites.clear();
        body.edits = std::make_shared<TerrainDeltas>();
        ASSERT_GE(BuildSite(&world, body, *pf, kRiftTile, end, true), 0);
        EXPECT_EQ(count(RiftCell::Right), 13) << q;
    }
    Structures_Reset();
}

// (#3859) A joined client takes the end the host moved (off changed ground) from the plot the host named, not the seed.
TEST(Structures, RiftEndOnAClientIsWhereTheHostSays) {
    Ensure();
    Structures_Reset();
    Planetoid body("riftmoved", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    const Vector3 start = pf->findSpawnDir(7u);
    const Site seeded = RiftEnd(*pf, start, 0, body.name);
    ASSERT_TRUE(seeded.any);
    auto at = [&](Vector3 dir) { return Vector3Scale(dir, pf->radius + pf->elevation(dir)); };
    const Vector3 moved = Vector3Normalize(Vector3Add(seeded.dir, Vector3Scale(Vector3Normalize(Vector3CrossProduct(seeded.dir, { 0, 1, 0 })), 200.0f / pf->radius)));
    struct Joined { const NetRole was = gNetRole; Joined() { gNetRole = NetRole::Client; } ~Joined() { gNetRole = was; } };
    {
        Joined joined;
        EXPECT_FALSE(Structures_RiftEndBuilt(body.name, 0)); // not told of it
        Structures_SetRiftHostEnd(body.name, 0, moved);
        EXPECT_TRUE(Structures_RiftEndBuilt(body.name, 0));
        EXPECT_EQ(Structures_RiftEndAt(body, start, at(moved), 30.0f), 0);
        EXPECT_EQ(Structures_RiftEndAt(body, start, at(seeded.dir), 30.0f), -1);
        RiftArch arch;
        ASSERT_TRUE(Structures_RiftArch(body, start, 0, arch));
        EXPECT_LT(Vector3Distance(arch.ground, at(moved)), 0.5f);
        Structures_SetRiftHostEnd(body.name, 0, { 0, 0, 0 }); // a plot we do not hold: the seed's spot
        EXPECT_EQ(Structures_RiftEndAt(body, start, at(seeded.dir), 30.0f), 0);
        Structures_SetRiftHostEnd(body.name, 0, moved);
    }
    EXPECT_EQ(Structures_RiftEndAt(body, start, at(seeded.dir), 30.0f), 0); // the authority never reads the client's copy
    Structures_Reset();
}

// (#3859 slice 3) The interact path finds the near end of the pair within range, costs it and reports what is short.
TEST(Structures, RiftInteractFindsTheNearEnd) {
    Ensure();
    Planetoid body("riftinteract", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    // The start is pinned so the test does not move with the spawn scorer (#1883). Restore before any assertion.
    const char* savedSpawnScore = getenv("RAYLIBGAME_SPAWN_SCORE");
    struct RestoreSpawnScore {
        const char* value;
        ~RestoreSpawnScore() {
#ifdef _WIN32
            _putenv_s("RAYLIBGAME_SPAWN_SCORE", value ? value : "");
#else
            if (value) setenv("RAYLIBGAME_SPAWN_SCORE", value, 1);
            else unsetenv("RAYLIBGAME_SPAWN_SCORE");
#endif
        }
    } restoreSpawnScore{savedSpawnScore};
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_SPAWN_SCORE", "0");
#else
    setenv("RAYLIBGAME_SPAWN_SCORE", "0", 1);
#endif
    const Vector3 start = pf->findSpawnDir(7u);
    Structures_Reset();
    Scene& world = UnitTest::FieldOnlyScene(); // BuildSite uses the Scene only for set guards; rift_arch.st has none
    Inventory inv;
    std::string missing;
    const Site e0 = RiftEnd(*pf, start, 0, "riftinteract");
    ASSERT_TRUE(e0.any);
    const Vector3 p0 = Vector3Scale(e0.dir, pf->radius + pf->elevation(e0.dir));
    EXPECT_EQ(Structures_InteractRift(body, start, Vector3Scale(start, pf->radius + pf->elevation(start)), 30.0f, inv, missing), RiftRepairResult::NotNear);
    EXPECT_EQ(Structures_InteractRift(body, start, p0, 30.0f, inv, missing), RiftRepairResult::Unfilled);
    ASSERT_GE(BuildSite(&world, body, *pf, kRiftTile, e0, false), 0);
    RunJob(body, jobs.back(), 1e9);
    jobs.clear();
    EXPECT_EQ(Structures_TestFillRift(body, start, 0), 9);
    EXPECT_EQ(Structures_InteractRift(body, start, p0, 30.0f, inv, missing), RiftRepairResult::MissingPieces);
    EXPECT_TRUE(missing.find("ancient_relic") != std::string::npos) << missing;
    for (const auto& rp : RiftPieces(body.name)) inv.add(rp.first, rp.second);
    EXPECT_EQ(Structures_InteractRift(body, start, p0, 30.0f, inv, missing), RiftRepairResult::Repaired);
    EXPECT_EQ(inv.count("ancient_relic"), 0); // the pieces went with it
    EXPECT_EQ(Structures_InteractRift(body, start, p0, 30.0f, inv, missing), RiftRepairResult::AlreadyRepaired);
    repairedEnds.clear();
}

// (#3859) A joined client's press at a rift end changes nothing on its side: no parts, no pieces or blocks taken.
TEST(Structures, RiftInteractOnAJoinedClientChangesNothing) {
    Ensure();
    Planetoid body("riftclient", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    const Vector3 start = pf->findSpawnDir(7u);
    Structures_Reset();
    Scene& world = UnitTest::FieldOnlyScene();
    const Site end = RiftEnd(*pf, start, 0, body.name);
    ASSERT_TRUE(end.any);
    const Vector3 at = Vector3Scale(end.dir, pf->radius + pf->elevation(end.dir));
    Inventory inv;
    for (const auto& rp : relicPieces) inv.add(rp.first, rp.second);
    inv.add("quartz_block", 99);
    inv.add("amethyst_block", 99);
    std::string missing;
    struct Joined { const NetRole was = gNetRole; Joined() { gNetRole = NetRole::Client; } ~Joined() { gNetRole = was; } };
    {
        Joined joined;
        EXPECT_EQ(Structures_InteractRift(body, start, at, 30.0f, inv, missing), RiftRepairResult::HostOnly);
    }
    for (const auto& rp : relicPieces) EXPECT_EQ(inv.count(rp.first), rp.second);
    EXPECT_EQ(inv.count("quartz_block"), 99);
    EXPECT_EQ(inv.count("amethyst_block"), 99);
    EXPECT_TRUE(jobs.empty());
    EXPECT_TRUE(!body.plots || body.plots->plots.empty());
    EXPECT_TRUE(repairedEnds.empty());
    Structures_Reset();
}

// (#3860) Travel: unrepaired refuses; repaired without charge refuses; with charge it moves to the
// paired end, consuming exactly one.
TEST(Structures, RiftTravelThroughRepairedGate) {
    Ensure();
    Planetoid body("rifttravel", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    const char* savedSpawnScore = getenv("RAYLIBGAME_SPAWN_SCORE");
    struct RestoreSpawnScore {
        const char* value;
        ~RestoreSpawnScore() {
#ifdef _WIN32
            _putenv_s("RAYLIBGAME_SPAWN_SCORE", value ? value : "");
#else
            if (value) setenv("RAYLIBGAME_SPAWN_SCORE", value, 1);
            else unsetenv("RAYLIBGAME_SPAWN_SCORE");
#endif
        }
    } restoreSpawnScore{savedSpawnScore};
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_SPAWN_SCORE", "0");
#else
    setenv("RAYLIBGAME_SPAWN_SCORE", "0", 1);
#endif
    const Vector3 start = pf->findSpawnDir(7u);
    Structures_Reset();
    Inventory inv;
    RiftTravel out;
    const Site e0 = RiftEnd(*pf, start, 0, "rifttravel");
    const Site e1 = RiftEnd(*pf, start, 1, "rifttravel");
    ASSERT_TRUE(e0.any);
    ASSERT_TRUE(e1.any);
    const Vector3 p0 = Vector3Scale(e0.dir, pf->radius + pf->elevation(e0.dir));
    EXPECT_EQ(Structures_TravelRift(body, start, p0, 30.0f, inv, out), RiftTravelResult::NotRepaired);
    repairedEnds["rifttravel"].insert(0);
    repairedEnds["rifttravel"].insert(1);
    EXPECT_EQ(Structures_TravelRift(body, start, p0, 30.0f, inv, out), RiftTravelResult::NoCharge);
    inv.add("quartz", 3);
    EXPECT_EQ(Structures_TravelRift(body, start, p0, 30.0f, inv, out), RiftTravelResult::Travelled);
    EXPECT_EQ(inv.count("quartz"), 2);
    EXPECT_LT(Vector3Distance(out.destLocal, Vector3Scale(e1.dir, pf->radius + pf->elevation(e1.dir))), 0.01f);
    repairedEnds.clear();
}

// (#3860) gate_relics.txt "charge" lines load.
TEST(Structures, RiftChargeListLoaded) {
    Ensure();
    EXPECT_EQ(chargeItems.size(), 2u);
    EXPECT_EQ(chargeItems[0], "relic_dust");
    EXPECT_EQ(chargeItems[1], "quartz");
}

// (#3822 slice 1) The precursor ruin list comes from the seed: dry, spread out, the same on a repeat call,
// elsewhere on another world seed.
TEST(Structures, PrecursorRuinSitesComeFromTheSeed) {
    Ensure();
    PlanetField pf(7u, 60000.0f, false);
    pf.foliageSeed = 4242u;
    const Vector3 start = Vector3{ 1.0f, 0.0f, 0.0f }; // any start: the list is a function of it, not of the spawn
    const std::vector<Site> a = PrecursorRuinSites(pf, start, 4);
    ASSERT_FALSE(a.empty());
    for (const Site& s : a) {
        EXPECT_FALSE(Wet(pf, s.dir));
        EXPECT_GT(GroundDistance(s.dir, start, pf.radius), kSpawnKeepOut);
        EXPECT_EQ(sets[s.set].kind, "ruin");
        EXPECT_TRUE(sets[s.set].precursor);
    }
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = i + 1; j < a.size(); ++j)
            EXPECT_GE(GroundDistance(a[i].dir, a[j].dir, pf.radius), kPrecursorApart);
    const std::vector<Site> again = PrecursorRuinSites(pf, start, 4); // a repeat call: the same list
    ASSERT_EQ(again.size(), a.size());
    for (size_t i = 0; i < a.size(); ++i) {
        EXPECT_EQ(Vector3Distance(again[i].dir, a[i].dir), 0.0f);
        EXPECT_EQ(again[i].set, a[i].set);
    }
    PlanetField pf2(8u, 60000.0f, false); // another world seed: the list follows terrainSeed()
    pf2.foliageSeed = 4242u;
    const std::vector<Site> b = PrecursorRuinSites(pf2, start, 4);
    ASSERT_FALSE(b.empty());
    EXPECT_GT(GroundDistance(b[0].dir, a[0].dir, pf.radius), 1.0f);
    EXPECT_TRUE(PrecursorRuinSites(pf, start, 0).empty()); // count 0: nothing
}

TEST(Structures, PrecursorTilesDispatch) {
    Ensure();
    PlanetField pf(7u, 60000.0f, false);
    pf.foliageSeed = 4242u;
    const Vector3 start = Vector3{ 1, 0, 0 }, centre = Vector3{ 0, 0, 1 };
    const std::vector<Site> list = PrecursorRuinSites(pf, start, 3);
    ASSERT_FALSE(list.empty());
    precursorCounts["prec-test"] = 3;
    for (size_t k = 0; k < 3; ++k) {
        const Site s = SiteOf(pf, kPrecursorTile + (uint64_t)k, centre, pf.radius, start, "prec-test");
        EXPECT_EQ(s.any, k < list.size());
        if (k < list.size()) {
            EXPECT_EQ(s.set, list[k].set);
            EXPECT_EQ(s.seed, list[k].seed);
            EXPECT_EQ(Vector3Distance(s.dir, list[k].dir), 0.0f);
        }
    }
    precursorCounts.erase("prec-test");
}

// (#3822) The cached list equals a fresh one, follows the start, the field and its gen params; Structures_Reset drops it.
TEST(Structures, PrecursorCacheClearedByReset) {
    Ensure();
    Structures_Reset();
    PlanetField pf(7u, 60000.0f, false), other(7u, 40000.0f, false); // same seed, another radius
    const Vector3 start = Vector3{ 1, 0, 0 }, start2 = Vector3{ 0, 1, 0 };
    const auto same = [](const std::vector<Site>& a, const std::vector<Site>& b) {
        return std::equal(a.begin(), a.end(), b.begin(), b.end(), [](const Site& x, const Site& y) {
            return x.set == y.set && x.seed == y.seed && Vector3Distance(x.dir, y.dir) == 0.0f;
        });
    };
    const std::vector<Site> first = PrecursorRuinSites(pf, start, 4), second = PrecursorRuinSites(other, start, 4);
    ASSERT_FALSE(same(first, second));
    EXPECT_TRUE(same(PrecursorSitesCached(pf, start, 4, "cache-test"), first));
    EXPECT_TRUE(same(PrecursorSitesCached(pf, start2, 4, "cache-test"), PrecursorRuinSites(pf, start2, 4)));
    EXPECT_TRUE(same(PrecursorSitesCached(other, start, 4, "cache-test"), second)); // another field: not the first's list
    WorldGenParams gen;
    gen.ocean = 0.5f; gen.mountains = 2.0f;
    pf.setGenParams(gen); // the same field, new land
    const std::vector<Site> changed = PrecursorRuinSites(pf, start, 4);
    ASSERT_FALSE(same(first, changed));
    EXPECT_TRUE(same(PrecursorSitesCached(pf, start, 4, "cache-test"), changed));
    EXPECT_FALSE(precursorCache.empty());
    Structures_Reset();
    EXPECT_TRUE(precursorCache.empty());
}

TEST(Structures, PrecursorDefaultOffByteIdentical) {
    EXPECT_EQ(PrecursorCount("terra"), 0);
    Ensure();
    PlanetField pf(7u, 60000.0f, false);
    pf.foliageSeed = 4242u;
    const Vector3 start = Vector3{ 1, 0, 0 }, centre = Vector3{ 0, 0, 1 };
    {
        const Site s0 = SiteOf(pf, kPrecursorTile, centre, pf.radius, start, "terra");
        const Site s2 = SiteOf(pf, kPrecursorTile + 2, centre, pf.radius, start, "terra");
        EXPECT_FALSE(s0.any);
        EXPECT_FALSE(s2.any);
    }
    const uint64_t t = (5ull << 48) | (300ull << 24) | 400ull;
    Site empty;
    {
        empty = SiteOf(pf, t, centre, pf.radius, start, "terra");
    }
    Site filled;
    precursorCounts["other-body"] = 4;
    {
        filled = SiteOf(pf, t, centre, pf.radius, start, "terra");
        precursorCounts.erase("other-body");
    }
    EXPECT_EQ(filled.any, empty.any);
    EXPECT_EQ(filled.set, empty.set);
    EXPECT_EQ(filled.seed, empty.seed);
    EXPECT_EQ(Vector3Distance(filled.dir, empty.dir), 0.0f);
}

// (#3822) The precursor sets hold 2-4 sentinels and never enter the surface pool or the ring sites: on seed 42 every
// pick and every tile's site is the same with them loaded and without.
TEST(Structures, PrecursorSetsStayOutOfTheSurfacePool) {
    Ensure();
    const std::vector<Set> all = sets;
    const size_t first = std::find_if(all.begin(), all.end(), [](const Set& s) { return s.precursor; }) - all.begin();
    ASSERT_LT(first, all.size());
    for (size_t i = first; i < all.size(); ++i) {
        EXPECT_TRUE(all[i].precursor); // all of them last: the surface sets keep their indices
        EXPECT_EQ(all[i].kind, "ruin");
        ASSERT_EQ(all[i].guards.size(), 1u) << all[i].name;
        EXPECT_EQ(all[i].guards[0].species, "ruin_sentinel");
        EXPECT_GE(all[i].guards[0].count, 2);
        EXPECT_LE(all[i].guards[0].count, 4);
    }
    PlanetField pf(42u, 60000.0f, false);
    pf.foliageSeed = 42u;
    const Vector3 start = pf.findSpawnDir(42u);
    const auto picks = [&] {
        std::vector<std::pair<int, uint32_t>> out; // (set, the site's seed or hash state)
        for (int biome = 0; biome < 12; ++biome)
            for (const char* kind : { (const char*)nullptr, "camp", "ruin", "rift" })
                for (uint32_t i = 0; i < 64u; ++i)
                    for (bool unguarded : { false, true }) {
                        uint32_t h = Hash((uint64_t)i + 1u);
                        const int set = PickSet(biome, kind, h, unguarded);
                        out.push_back({ set, h });
                    }
        for (int i = 0; i < 3000; ++i) { // tiles spread evenly over the planet
            const float z = 1.0f - 2.0f * (i + 0.5f) / 3000.0f, phi = 2.39996323f * i, r = sqrtf(1.0f - z * z);
            Vector3 centre;
            const uint64_t tile = TileOf(Vector3{ r * cosf(phi), r * sinf(phi), z }, pf.radius, &centre);
            const Site s = SiteOf(pf, tile, centre, pf.radius, start, "terra");
            out.push_back({ s.any ? s.set : -1, s.seed });
        }
        return out;
    };
    sets.resize(first);
    const auto without = picks();
    sets = all;
    const auto with = picks();
    EXPECT_TRUE(with == without);
}

// (#3822) A precursor site sets down all its sentinels: the guard path is not held to creatures.txt's cap=2.
TEST(Structures, PrecursorSiteSpawnsItsSentinels) {
    Ensure();
    const auto it = std::find_if(sets.begin(), sets.end(), [](const Set& s) { return s.name == "Precursor hall"; });
    ASSERT_NE(it, sets.end());
    Planetoid body("precursorfix", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    body.field = pf;
    Site site; site.any = true; site.set = (int)(it - sets.begin()); site.seed = 7u;
    site.dir = pf->findSpawnDir(7u);
    Structures_Reset();
    Animals_Reset();
    ASSERT_GT(BuildSite(&UnitTest::FieldOnlyScene(), body, *pf, kRingTile + 901, site, true), 0) << lastSkip;
    int sentinels = 0;
    for (int i = 0; i < Animals_Count(); ++i) sentinels += Animals_SpeciesOf(i).first == "ruin_sentinel";
    EXPECT_EQ(sentinels, 4);
    Animals_Reset();
    Structures_Reset();
}

TEST(Structures, MeteorCraterSetLoads) { // (#164)
    Set s;
    ASSERT_TRUE(LoadSet("resources/structures/meteor_crater.st", s));
    EXPECT_EQ(s.kind, "wonder");
    EXPECT_TRUE(s.biomes.empty());
    EXPECT_FLOAT_EQ(s.weight, 0.3f);
    EXPECT_FALSE(s.carves.empty());
    int meteors = 0;
    for (const Part& p : s.parts) if (p.type == PartType::Meteorite) ++meteors;
    EXPECT_EQ(meteors, 2);
    bool gifts = false;
    for (const Loot& L : s.loots) if (L.table == "crater_gifts") gifts = true;
    EXPECT_TRUE(gifts);
}

// (#3861) No site of a tile is drawn within kGateClear of the gate. The control is the same tile on a body with no gate
// (only "terra" has one), which is what the draw gives without the rule.
TEST(Structures, GateKeepsOtherSitesAway) {
    Ensure();
    int crowded = 0; // tiles where the control has a site that close
    for (uint32_t seed = 1; seed <= 100 && crowded < 3; ++seed) {
        PlanetField pf(seed, 60000.0f, false);
        pf.foliageSeed = 4242u;
        const Vector3 start = StartOf(pf, seed);
        const Site g = GateSite(pf, start, "terra");
        if (!g.any) continue;
        Vector3 t1, t2; TangentAxes(g.dir, t1, t2);
        std::unordered_set<uint64_t> seen;
        for (int k = 0; k < 25; ++k) {
            const float a = (k % 5 - 2) * 0.5f * kGateClear / pf.radius, b = (k / 5 - 2) * 0.5f * kGateClear / pf.radius;
            Vector3 centre;
            const uint64_t tile = TileOf(Vector3Normalize(Vector3Add(g.dir, Vector3Add(Vector3Scale(t1, a), Vector3Scale(t2, b)))), pf.radius, &centre);
            if (!seen.insert(tile).second) continue;
            const Site with = SiteOf(pf, tile, centre, pf.radius, start, "terra");
            const Site without = SiteOf(pf, tile, centre, pf.radius, start, "nogate");
            if (with.any) EXPECT_GE(GroundDistance(with.dir, g.dir, pf.radius), kGateClear) << "seed " << seed;
            if (without.any && GroundDistance(without.dir, g.dir, pf.radius) < kGateClear) ++crowded;
        }
    }
    EXPECT_GT(crowded, 0); // else the checks above proved nothing
}

// (#3818) Towns are seed-derived and stable across Structures_Reset, their tiles are empty reserved markers, and no
// ordinary site is drawn within kTownKeepOutMeters of a town.
TEST(Structures, TownKeepOutAndStable) {
    Ensure();
    PlanetField pf(42u, 60000.0f, false);
    pf.foliageSeed = 4242u;
    const Vector3 start = StartOf(pf, 42u);
    const std::vector<TownSite> first = TownSites(pf, start);
    ASSERT_FALSE(first.empty());
    Structures_Reset();
    const std::vector<TownSite> again = TownSites(pf, start);
    ASSERT_EQ(again.size(), first.size());
    for (size_t i = 0; i < first.size(); ++i) {
        EXPECT_EQ(again[i].dir.x, first[i].dir.x);
        EXPECT_EQ(again[i].dir.y, first[i].dir.y);
        EXPECT_EQ(again[i].dir.z, first[i].dir.z);
        EXPECT_EQ(again[i].biome, first[i].biome);
        EXPECT_EQ(again[i].folkCount, first[i].folkCount);
    }
    const std::vector<uint64_t> reserved = ReservedTiles("terra");
    for (int biome = 0; biome < 12; ++biome) {
        EXPECT_NE(std::find(reserved.begin(), reserved.end(), kTownTile + (uint64_t)biome), reserved.end());
        EXPECT_FALSE(SiteOf(pf, kTownTile + (uint64_t)biome, start, pf.radius, start, "terra").any);
    }
    for (uint32_t seed = 1; seed <= 20; ++seed) {
        PlanetField p(seed, 60000.0f, false);
        p.foliageSeed = 4242u;
        const Vector3 s = StartOf(p, seed);
        for (const TownSite& town : TownSites(p, s)) {
            Vector3 t1, t2; TangentAxes(town.dir, t1, t2);
            std::unordered_set<uint64_t> seen;
            for (int k = 0; k < 25; ++k) {
                const float a = (k % 5 - 2) * 0.5f * kTownKeepOutMeters / p.radius, b = (k / 5 - 2) * 0.5f * kTownKeepOutMeters / p.radius;
                Vector3 centre;
                const uint64_t tile = TileOf(Vector3Normalize(Vector3Add(town.dir, Vector3Add(Vector3Scale(t1, a), Vector3Scale(t2, b)))), p.radius, &centre);
                if (!seen.insert(tile).second) continue;
                const Site site = SiteOf(p, tile, centre, p.radius, s, "terra");
                if (site.any) EXPECT_GE(GroundDistance(site.dir, town.dir, p.radius), kTownKeepOutMeters) << "seed " << seed << " biome " << town.biome;
            }
        }
    }
}

// (#3818) Town tiles stay empty even with precursor sites on (the town check runs before the precursor branch).
TEST(Structures, TownTilesEmptyWithPrecursors) {
    Ensure();
    PlanetField pf(7u, 60000.0f, false);
    pf.foliageSeed = 4242u;
    const Vector3 start = Vector3{ 1, 0, 0 }, centre = Vector3{ 0, 0, 1 };
    const std::vector<Site> list = PrecursorRuinSites(pf, start, 3);
    ASSERT_FALSE(list.empty());
    precursorCounts["town-prec"] = 3;
    for (size_t k = 0; k < 3; ++k) EXPECT_EQ(SiteOf(pf, kPrecursorTile + (uint64_t)k, centre, pf.radius, start, "town-prec").any, k < list.size());
    for (int biome = 0; biome < 12; ++biome)
        EXPECT_FALSE(SiteOf(pf, kTownTile + (uint64_t)biome, centre, pf.radius, start, "town-prec").any) << "biome " << biome;
    precursorCounts.erase("town-prec");
}

// (#3861) A claim or a build at the gate holds it back without using up its tile: it is built once the place is free.
TEST(Structures, GateWaitsForAFreePlace) {
    Ensure();
    Planetoid body("terra", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    const Site g = GateSite(*pf, StartOf(*pf, body.seed), body.name);
    ASSERT_TRUE(g.any);
    const Vector3 ground = Vector3Scale(g.dir, pf->radius + pf->elevation(g.dir));
    Scene& world = UnitTest::FieldOnlyScene(); // ruin_gate.st has no guards
    Structures_Reset();
    Claims_Reset();
    std::string why;
    ASSERT_NE(Claims_Make(1, 1, body.name, ground, 30.0f, 0, why), 0u) << why;
    BuildAround(world, body, ground);
    EXPECT_EQ(builtTiles[body.name].count(kGateTile), 0u) << "claimed";
    Claims_Reset();
    body.plots = std::make_unique<PlotSet>();
    Plot* mine = body.plots->found(ground); // a player's plot
    ASSERT_TRUE(mine != nullptr);
    ASSERT_GE(mine->place(Part{ PartType::Cube, mine->cellAt(mine->toPlot(ground)), 0, 0 }), 0); // (an empty plot is no build)
    BuildAround(world, body, ground);
    EXPECT_EQ(builtTiles[body.name].count(kGateTile), 0u) << "a build nearby";
    body.plots.reset();
    BuildAround(world, body, ground);
    EXPECT_EQ(builtTiles[body.name].count(kGateTile), 1u) << lastSkip;
    RuinGateInfo info;
    ASSERT_TRUE(Structures_TestRuinGate(body, false, info));
    EXPECT_TRUE(info.built) << lastSkip;
    Structures_Reset();
}

// (#3861) With every spot to 240 m changed the gate looks further out; with every spot changed the map says so.
TEST(Structures, GateLooksFurtherOrSaysSo) {
    Ensure();
    Planetoid body("terra", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    Structures_Reset();
    Claims_Reset();
    Nav_Reset();
    const Site g = GateSite(*pf, StartOf(*pf, body.seed), body.name);
    ASSERT_TRUE(g.any);
    auto groundOf = [&](Vector3 d) { return Vector3Scale(d, pf->radius + pf->elevation(d)); };
    Scene& world = UnitTest::FieldOnlyScene();
    auto crater = [&](Vector3 d) { ApplyTerrainEdit(body, Explosives_CraterEdit(groundOf(d), 3.5f), EditCause::Crater); };
    body.edits = std::make_shared<TerrainDeltas>();
    crater(g.dir);
    for (int k = 0; k < 6 * 8; ++k) crater(MoveSpot(g.dir, pf->radius, k));
    Site far = g;
    ASSERT_TRUE(PlaceOnly(body, *pf, sets[g.set], far)) << lastSkip;
    EXPECT_GT(GroundDistance(far.dir, g.dir, pf->radius), 250.0f);
    for (int k = 6 * 8; k < kMoveSpots; ++k) crater(MoveSpot(g.dir, pf->radius, k));
    BuildAround(world, body, groundOf(g.dir));
    BuildAround(world, body, groundOf(g.dir));
    EXPECT_EQ(builtTiles[body.name].count(kGateTile), 0u);
    EXPECT_EQ(Nav_WaypointCount(), 1);
    Structures_Reset();
}

// (#3861) Nature never holds the gate back: with a crater and a seep's basin on its place it builds beside them, at the
// same spot every time. A player's claim holds it there, marked on the map, until the claim is gone.
TEST(Structures, GateNotHeldBackByNature) {
    Ensure();
    Planetoid body("terra", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    Structures_Reset();
    Claims_Reset();
    Nav_Reset();
    const Vector3 start = StartOf(*pf, body.seed);
    const Site g = GateSite(*pf, start, body.name);
    ASSERT_TRUE(g.any);
    const Vector3 ground = Vector3Scale(g.dir, pf->radius + pf->elevation(g.dir));
    Vector3 t1, t2; TangentAxes(g.dir, t1, t2);
    Scene& world = UnitTest::FieldOnlyScene();
    auto nature = [&] {
        body.edits = std::make_shared<TerrainDeltas>();
        ApplyTerrainEdit(body, Explosives_CraterEdit(Vector3Add(ground, Vector3Scale(t1, 8.0f)), 3.5f), EditCause::Crater);
        TerrainEdit basin{}; // ambience.cpp's seep bowl
        basin.center = Vector3Add(ground, Vector3Add(Vector3Scale(t2, 8.0f), Vector3Scale(g.dir, 2.6f)));
        basin.radius = 3.6f; basin.carve = true;
        ApplyTerrainEdit(body, basin, EditCause::Ambience);
    };
    nature();
    std::string why;
    ASSERT_NE(Claims_Make(1, 1, body.name, ground, 30.0f, 0, why), 0u) << why;
    BuildAround(world, body, ground);
    BuildAround(world, body, ground);
    EXPECT_EQ(builtTiles[body.name].count(kGateTile), 0u);
    EXPECT_STREQ(lastSkip, "a claim");
    EXPECT_EQ(Nav_WaypointCount(), 1);
    Claims_Reset();
    BuildAround(world, body, ground);
    ASSERT_EQ(builtTiles[body.name].count(kGateTile), 1u) << lastSkip;
    EXPECT_EQ(Nav_WaypointCount(), 0);
    const Site moved = GateSite(*pf, start, body.name);
    const float off = GroundDistance(moved.dir, g.dir, pf->radius);
    EXPECT_GT(off, 20.0f);
    EXPECT_LT(off, 250.0f);
    Site again = g;
    nature();
    ASSERT_TRUE(PlaceOnly(body, *pf, sets[g.set], again = FindGateSite(*pf, start, body.name)));
    EXPECT_LT(Vector3Distance(again.dir, moved.dir), 1e-6f);
    Structures_Reset();
}

// (#5698) A joined player has the plots, claims and edits, not the host's structure state: a moved gate is read from its
// plot (after the plots' text round trip), and a claimed place is marked from the claim list.
TEST(Structures, JoinedPlayerSeesTheMovedGate) {
    Ensure();
    Planetoid body("terra", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    Structures_Reset();
    Claims_Reset();
    Nav_Reset();
    const Vector3 start = StartOf(*pf, body.seed);
    const Site g = GateSite(*pf, start, body.name);
    ASSERT_TRUE(g.any);
    const Vector3 ground = Vector3Scale(g.dir, pf->radius + pf->elevation(g.dir));
    Scene& world = UnitTest::FieldOnlyScene();
    body.edits = std::make_shared<TerrainDeltas>();
    ApplyTerrainEdit(body, Explosives_CraterEdit(ground, 3.5f), EditCause::Crater);
    BuildAround(world, body, ground); // the host
    for (BuildJob& j : jobs) RunJob(body, j, 1e9);
    jobs.clear();
    const Vector3 moved = GateSite(*pf, start, body.name).dir;
    ASSERT_GT(GroundDistance(moved, g.dir, pf->radius), 20.0f) << lastSkip;

    FILE* f = tmpfile();
    ASSERT_TRUE(f != nullptr);
    body.plots->save(f); // as Plots_Blob
    rewind(f);
    body.plots = std::make_unique<PlotSet>();
    ASSERT_TRUE(body.plots->load(f));
    fclose(f);
    Structures_Reset(); // the joiner: none of the host's structure state
    Nav_Reset();
    const NetRole savedRole = gNetRole;
    gNetRole = NetRole::Client;
    EXPECT_LT(Vector3Distance(GateSite(*pf, start, body.name).dir, g.dir), 1e-6f); // nothing read yet
    MirrorUniqueSites(body, ground, true);
    EXPECT_LT(Vector3Distance(GateSite(*pf, start, body.name).dir, moved) * pf->radius, 0.5f);
    EXPECT_EQ(Nav_WaypointCount(), 0);

    // Held: no gate plot, a claim on the place (only the list a client gets).
    Structures_Reset();
    body.plots.reset();
    ClaimView claim;
    claim.body = body.name; claim.centre = ground; claim.radius = 30.0f;
    Claims_SetMirror({ claim });
    MirrorUniqueSites(body, ground, true);
    MirrorUniqueSites(body, ground, true);
    EXPECT_EQ(Nav_WaypointCount(), 1);
    Claims_SetMirror({});
    MirrorUniqueSites(body, ground, true);
    EXPECT_EQ(Nav_WaypointCount(), 0);
    gNetRole = savedRole;
    Claims_Reset();
    Structures_Reset();
}

// (#3861) A site is not built into a claim or dug ground; the same spot builds when free.
TEST(Structures, SiteKeepsOffPlayerWork) {
    Ensure();
    Planetoid body("terra", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    pf->foliageSeed = 4242u;
    body.field = pf;
    body.edits = std::make_shared<TerrainDeltas>();
    const Site g = GateSite(*pf, StartOf(*pf, body.seed), body.name); // a spot that suits a site
    ASSERT_TRUE(g.any);
    const Vector3 ground = Vector3Scale(g.dir, pf->radius + pf->elevation(g.dir));
    Vector3 t1, t2; TangentAxes(g.dir, t1, t2);
    Scene& world = UnitTest::FieldOnlyScene();
    auto build = [&] { return BuildSite(&world, body, *pf, kRingTile + 900, g, false); };
    auto dig = [&](float away) { // a 1 m hole in the surface `away` m from the middle, no parts
        const Vector3 d = Vector3Normalize(Vector3Add(ground, Vector3Scale(t1, away)));
        TerrainEdit hole{};
        hole.center = Vector3Scale(d, pf->radius + pf->elevation(d));
        hole.radius = 1.0f;
        hole.carve = true;
        ApplyTerrainEdit(body, hole, EditCause::Test);
    };
    Structures_Reset();
    Claims_Reset();
    std::string why;
    ASSERT_NE(Claims_Make(1, 1, body.name, ground, 30.0f, 0, why), 0u) << why;
    EXPECT_LT(build(), 0);
    EXPECT_STREQ(lastSkip, "a claim");
    Claims_Reset();
    dig(6.0f);
    EXPECT_LT(build(), 0);
    EXPECT_STREQ(lastSkip, "dug or levelled ground");
    body.edits = std::make_shared<TerrainDeltas>();
    dig(60.0f); // well away
    EXPECT_GT(build(), 0) << lastSkip;
    Structures_Reset();
}

// (#3861) Sites build on high ground: "near the ground" is measured from the ground there, not from the radius.
TEST(Structures, GateBuildsOnAMountain) {
    Ensure();
    for (uint32_t seed = 1; seed <= 200; ++seed) {
        Planetoid body("terra", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, seed, 60000.0f);
        auto pf = std::make_shared<PlanetField>(seed, 60000.0f, false);
        pf->foliageSeed = 4242u;
        body.field = pf;
        const Site g = GateSite(*pf, StartOf(*pf, body.seed), body.name);
        if (!g.any || pf->elevation(g.dir) <= 400.0f) continue;
        Structures_Reset();
        Claims_Reset();
        BuildAround(UnitTest::FieldOnlyScene(), body, Vector3Scale(g.dir, pf->radius + pf->elevation(g.dir)));
        EXPECT_EQ(builtTiles[body.name].count(kGateTile), 1u) << "seed " << seed << ": " << lastSkip;
        Structures_Reset();
        return;
    }
    FAIL() << "no seed with the gate above 400 m";
}

TEST(Structures, GiantOakSitePlantsAGiant) { // (#164)
    Ensure();
    const auto it = std::find_if(sets.begin(), sets.end(), [](const Set& s) { return s.name == "Giant oak"; });
    ASSERT_NE(it, sets.end());
    EXPECT_EQ(it->kind, "wonder");
    EXPECT_EQ(it->biomes, (std::decay_t<decltype(it->biomes)>{ 5, 6 })); // Forest, Meadow
    Planetoid body("giantfix", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 60000.0f);
    auto pf = std::make_shared<PlanetField>(7u, 60000.0f, false);
    body.field = pf;
    Site site; site.any = true; site.set = (int)(it - sets.begin()); site.seed = 7u;
    site.dir = pf->findSpawnDir(7u);
    Structures_Reset();
    TreePlants_Reset();
    ASSERT_GT(BuildSite(&UnitTest::FieldOnlyScene(), body, *pf, kRingTile + 900, site, true), 0) << lastSkip;
    const std::vector<PlantedTree> recs = gTreePlants.OnBody(body.netId);
    ASSERT_EQ(recs.size(), 1u);
    EXPECT_TRUE(IsGiantVariant(recs[0].variant));
    EXPECT_EQ(recs[0].variant - kGiantVariantBase, (int)WoodSpecies::Oak);
    uint64_t id = 0; Vector3 ground{}; // at the site centre
    ASSERT_TRUE(PlantedLocate(*pf, *body.edits, Vector3Scale(site.dir, pf->radius + pf->elevation(site.dir)), id, ground));
    EXPECT_EQ(recs[0].id, id);
    // No pad, no interior cut: the ground at the centre is as generated (the stones' foundations are metres away).
    for (float h = -0.25f; h <= 2.0f; h += 0.25f)
        EXPECT_EQ(body.edits->sample(Vector3Add(ground, Vector3Scale(site.dir, h))), 0.0f) << "ground shaped " << h << " m over the centre";
    Structures_Reset();
    TreePlants_Reset();
}

TEST(Structures, GeyserSetLoads) { // (#164)
    Set s;
    ASSERT_TRUE(LoadSet("resources/structures/geyser.st", s));
    EXPECT_EQ(s.kind, "wonder");
    EXPECT_EQ(s.biomes, (std::decay_t<decltype(s.biomes)>{ 8, 9, 10 })); // Taiga, Tundra, Alpine
    EXPECT_FLOAT_EQ(s.weight, 0.3f);
    EXPECT_EQ(s.carves.size(), 2u);
    int rim = 0;
    for (const Part& p : s.parts) if (p.type == PartType::Block) ++rim;
    EXPECT_EQ(rim, 20); // a closed 6 x 6 ring of blocks
    ASSERT_EQ(s.loots.size(), 1u);
    EXPECT_EQ(s.loots[0].table, "wonder_gifts");
    EXPECT_EQ(s.yOffset, -8); // the chest at the vent's bottom, 4 m down
}

// (#5829) A seed site whose footprint the raw scatter puts rock in: none is left inside it, the ground away from every
// footprint is the raw ground bit for bit, and a second field on another thread reads the same.
TEST(Structures, RockKeepsClearOfSiteFootprints) {
    Ensure();
    auto make = [] {
        auto f = std::make_shared<PlanetField>(7u, 60000.0f, false);
        f->foliageSeed = 4242u;
        return f;
    };
    const auto pf = make();
    const float R = pf->radius;
    const Vector3 start = StartOf(*pf, 7u);
    auto at = [&](Vector3 dir, float east, float north) {
        Vector3 t1, t2; TangentAxes(dir, t1, t2);
        return Vector3Normalize(Vector3Add(dir, Vector3Add(Vector3Scale(t1, east / R), Vector3Scale(t2, north / R))));
    };
    auto rock = [&](Vector3 d, float h) {
        const float surf = R + pf->elevation(d);
        const Vector3 p = Vector3Scale(d, surf + h);
        return std::max(pf->rockFeature(p, surf + h, surf, 1.0f), pf->stoneField(p, surf + h, surf, 1.0f));
    };
    Clearing hit;
    Vector3 hitDir{};
    float hitH = 0.0f;
    { // tile sites outward from the start, until the raw scatter stands inside one's footprint
        const PlanetField::RawRocks raw;
        std::unordered_set<uint64_t> seen;
        for (int j = -40; j <= 40 && hit.radius < 0.0f; ++j)
            for (int i = -40; i <= 40 && hit.radius < 0.0f; ++i) {
                Vector3 centre;
                const uint64_t tile = TileOf(at(start, 256.0f * i, 256.0f * j), R, &centre);
                if (!seen.insert(tile).second) continue;
                const Clearing c = SiteClearing(*pf, tile, centre);
                for (float x = -c.radius; x <= c.radius && hit.radius < 0.0f; x += 1.0f)
                    for (float y = -c.radius; y <= c.radius && hit.radius < 0.0f; y += 1.0f)
                        if (x * x + y * y < (c.radius - 1.0f) * (c.radius - 1.0f) && rock(at(c.dir, x, y), 0.5f) > 0.3f) { hit = c; hitDir = at(c.dir, x, y); hitH = 0.5f; }
            }
    }
    ASSERT_GT(hit.radius, 0.0f) << "no site with rock in its footprint";
    EXPECT_LE(rock(hitDir, hitH), 0.0f) << "the rock found raw is still there";
    for (float x = -hit.radius; x <= hit.radius; x += 2.0f)
        for (float y = -hit.radius; y <= hit.radius; y += 2.0f)
            if (x * x + y * y < hit.radius * hit.radius)
                for (float h : { 0.5f, 2.0f, 5.0f }) EXPECT_LE(rock(at(hit.dir, x, y), h), 0.0f) << x << " " << y << " " << h;

    std::vector<Vector3> points;
    for (float a = 0.0f; a < 2.0f * PI; a += 0.05f)
        for (float out : { 14.0f, 30.0f, 60.0f }) {
            const Vector3 d = at(hit.dir, cosf(a) * (hit.radius + out), sinf(a) * (hit.radius + out));
            if (pf->rockClearance(d) > 13.0f) points.push_back(Vector3Scale(d, R + pf->elevation(d) + 0.5f)); // past a left-out boulder's reach
        }
    ASSERT_GT(points.size(), 100u);
    for (const Vector3& p : points) {
        const float cleared = pf->baseDensity(p);
        const PlanetField::RawRocks raw;
        EXPECT_EQ(cleared, pf->baseDensity(p));
    }

    // A second field has its own caveEpoch, so none of the site caches above answer for it, and its thread has no list of
    // its own yet: every site is computed again.
    float other = 1e9f;
    const float here = rock(hitDir, hitH);
    const std::vector<Clearing> near = ClearingsNear(*pf, hit.dir, 200.0f);
    std::thread([&] {
        const auto second = make();
        ASSERT_NE(second->caveEpoch, pf->caveEpoch);
        const std::vector<Clearing> again = ClearingsNear(*second, hit.dir, 200.0f);
        ASSERT_EQ(near.size(), again.size());
        for (size_t i = 0; i < near.size(); ++i) {
            EXPECT_EQ(near[i].radius, again[i].radius);
            EXPECT_EQ(Vector3Distance(near[i].dir, again[i].dir), 0.0f);
        }
        const float surf = R + second->elevation(hitDir);
        const Vector3 p = Vector3Scale(hitDir, surf + hitH);
        other = std::max(second->rockFeature(p, surf + hitH, surf, 1.0f), second->stoneField(p, surf + hitH, surf, 1.0f));
    }).join();
    EXPECT_EQ(here, other);

    // The GPU shader has no clearings: a block left to it (blockRocksCleared false) must be the raw block bit for bit.
    int onGpu = 0, onCpu = 0, changed = 0;
    for (float stride : { 1.0f, 4.0f })
        for (float x = -96.0f; x <= 96.0f; x += 24.0f)
            for (float y = -96.0f; y <= 96.0f; y += 24.0f) {
                constexpr int S = 17;
                const Vector3 d = at(hit.dir, x, y);
                const Vector3 origin = Vector3AddValue(Vector3Scale(d, R + pf->elevation(d)), -0.5f * stride * (S - 1));
                PlanetField::BlockGrid g;
                if (!pf->prepareBlock(origin, stride, S, stride, g)) continue;
                const bool routed = pf->blockRocksCleared(origin, stride, S, stride, g.h);
                std::vector<float> cleared(S * S * S), raw(S * S * S);
                pf->sampleBlock(origin, stride, S, stride, g, cleared.data());
                { const PlanetField::RawRocks scope; pf->sampleBlock(origin, stride, S, stride, g, raw.data()); }
                if (routed) { ++onCpu; changed += cleared != raw; }
                else { ++onGpu; EXPECT_TRUE(cleared == raw) << "stride " << stride << " at " << x << " " << y; }
            }
    EXPECT_GT(onGpu, 0);
    EXPECT_GT(onCpu, 0);
    EXPECT_GT(changed, 0) << "no routed block differs: the comparison sees no clearing";
}

TEST(Structures, LootRollUnknownKeepsLaterDraws) { // (#5681) an unknown entry present in the table consumes its draws, so the entry after it rolls as with magic on
    const LootEntry first{ "coal", 1, 3, 1.0f }, middle{ "first_sight_page", 1, 1, 1.0f }, tail{ "ruin_schematic", 1, 5, 1.0f };
    bool shifted = false;
    for (uint32_t seed = 1; seed <= 50 && !shifted; ++seed) {
        uint32_t h = seed; int n = 0;
        ASSERT_TRUE(LootRoll(h, first, n));
        EXPECT_GE(n, 1); EXPECT_LE(n, 3);
        ASSERT_TRUE(LootRoll(h, middle, n)); // drawn even though an unknown caller would skip the insert
        ASSERT_TRUE(LootRoll(h, tail, n));
        const int withMiddle = n;
        uint32_t dropped = seed; // the old load-time drop: middle consumes nothing
        ASSERT_TRUE(LootRoll(dropped, first, n));
        ASSERT_TRUE(LootRoll(dropped, tail, n));
        shifted = n != withMiddle;
    }
    EXPECT_TRUE(shifted) << "dropping the middle entry changed no tail draw in 50 seeds: its draws were not consumed";
}

TEST(Structures, LoadLootKeepsUnknownItems) { // (#5681) LoadLoot keeps entries for items not in itemDB: FillLoot draws for them and skips the insert, so later entries keep their draws
    ItemDB fresh; // base items only, no magic_items.txt: first_sight_page is unknown, ruin_schematic is known
    ASSERT_TRUE(fresh.load("resources/data/items.txt", "resources/data/recipes.txt"));
    ASSERT_EQ(fresh.find("first_sight_page"), nullptr) << "first_sight_page must be unknown for this test to discriminate";
    ASSERT_NE(fresh.find("ruin_schematic"), nullptr) << "ruin_schematic is a base item (items.txt)";
    struct Guard { // restore both globals even when an ASSERT below returns early
        ItemDB savedDB;
        decltype(lootTables) savedTables;
        ~Guard() { itemDB = savedDB; lootTables = savedTables; }
    };
    Guard guard{ itemDB, lootTables };
    itemDB = fresh;
    lootTables.clear();
    LoadLoot();
    const auto& common = lootTables["ruin_common"];
    ASSERT_EQ(common.size(), 14u) << "ruin_common: 12 entries on its line plus 2 from the later lv_motor line";
    for (const LootEntry& e : common) if (e.item != "first_sight_page") EXPECT_NE(itemDB.find(e.item), nullptr) << e.item << " must be known in the fresh base-only database";
    bool found = false;
    for (const LootEntry& e : common) if (e.item == "first_sight_page") { found = true; EXPECT_EQ(e.lo, 1); EXPECT_EQ(e.hi, 1); EXPECT_FLOAT_EQ(e.chance, 0.12f); }
    EXPECT_TRUE(found) << "first_sight_page (unknown item) was dropped at load time";
    bool inDungeon = false;
    for (const LootEntry& e : lootTables["dungeon_rare"]) if (e.item == "first_sight_page") { inDungeon = true; EXPECT_EQ(e.lo, 1); EXPECT_EQ(e.hi, 1); EXPECT_FLOAT_EQ(e.chance, 0.3f); }
    EXPECT_TRUE(inDungeon) << "first_sight_page was dropped from dungeon_rare at load time";
}

TEST(Structures, SiteEnterKind) {
    UndergroundSite colony; colony.exists = true; colony.era = UndergroundEra::Colony;
    colony.dir = {1, 0, 0}; colony.side = {0, 0, 1}; colony.up = {0, 1, 0}; colony.centre = {100, 200, 300};
    UndergroundSite native; native.exists = true; native.era = UndergroundEra::Native;
    native.dir = {1, 0, 0}; native.side = {0, 0, 1}; native.up = {0, 1, 0}; native.centre = {500, 200, 300};
    const std::vector<UndergroundSite> under{ colony, native };
    EXPECT_EQ(SiteEnterKind(under, {100, 200, 300}), "mine");
    EXPECT_EQ(SiteEnterKind(under, {500, 200, 300}), "ruin");
    EXPECT_EQ(SiteEnterKind(under, {0, 0, 0}), "");
}
#endif
