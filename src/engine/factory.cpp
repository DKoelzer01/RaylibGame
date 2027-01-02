#include "factory.h"
#include "cacheopeners.h"
#include "inventory.h"
#include "plots.h"
#include "machinetiers.h"
#include "ores.h"
#include "forms.h"
#include "disassembly.h"
#include "composed.h"
#include "forge.h"
#include "itemdata.h"
#include "rotationplot.h"
#include "rotationsources.h"
#include "beltsim.h"
#include "beltsync.h"
#include "tubesim.h"
#include "storagesim.h"
#include "conduitnet.h"
#include "multiblock.h"
#include "pipetanknet.h"
#include "deposits.h"
#include "oreveins.h"
#include "orefamilies.h"
#include "utils/logger.h"
#include "utils/cputhreads.h"
#include "worldtypes.h"
#include "simclock.h"
#include "scene.h"
#include "envflag.h"
#include "plantedfault.h"
#include "profiler.h"
#include <raymath.h>

#include <raylib.h>
#include <algorithm>
#include <array>
#include <cstdlib>
#include <atomic>
#include <charconv>
#include <climits>
#include <chrono>
#include <condition_variable>
#include <fstream>
#include <filesystem>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <sstream>
#include <set>
#include <thread>
#include <unordered_map>
#include <unordered_set>

const char* MachineStatusName(MachineStatus s) {
    switch (s) {
        case MachineStatus::Idle: return "idle";
        case MachineStatus::Working: return "working";
        case MachineStatus::NoPower: return "no power";
        case MachineStatus::Overvoltage: return "overvoltage: refuses power";
        case MachineStatus::OutputFull: return "output full";
        case MachineStatus::NoFuel: return "no fuel";
        case MachineStatus::NoLoad: return "no load (fire banked)";
        case MachineStatus::NoWater: return "no water";
        case MachineStatus::NoDeposit: return "no deposit in reach";
        case MachineStatus::Depleted: return "depleted";
        case MachineStatus::TooClose: return "too close to another drill";
        case MachineStatus::NoAnchor: return "no anchor in reach";
    }
    return "?";
}
// The stats' 8 status buckets (#1199): a drill's waits (#2071) count as idle.
static int StatusSlot(MachineStatus s) { return (int)s < 8 ? (int)s : 0; }

namespace {

// ---------------------------------------------------------------------------------------------
// Data
// ---------------------------------------------------------------------------------------------

// (#1102) centi: hundredths of one more item (0-99), the player inventory's resolution: chests keep fractions (0.4 dirt);
// a slot holding only a fraction is not empty. Machines craft and conveyors move whole items only.
struct Stack { int item = -1, count = 0, centi = 0; std::string data; int64_t freshLeft = -1; }; // (#1446 2b) data: one item's own record (a chest holds it, one a slot; automation never moves it)
inline bool Plain(const Stack& s) { return s.data.empty(); }
inline bool Empty(const Stack& s) { return s.count <= 0 && s.centi <= 0; }
// #580: results taken from a heating machine's output carry this bit on their item index: they reach the inventory hot.
constexpr int kHotItem = 1 << 30;
static bool HeatsItems(PartType t) {
    switch (t) {
        case PartType::Furnace: case PartType::Kiln: case PartType::CokeOven: case PartType::BlastFurnace:
        case PartType::AlloySmelter: case PartType::ArcFurnace: case PartType::Campfire: return true;
        default: return false;
    }
}
constexpr int kSlots = 4;
// A slot holds as much as a player inventory cell (#566: StackLimit: 8192 resources, 256 blocks, 1 tool), but conveyors and
// inserters keep only kFeedMax of an item in a machine's inputs (a buffer, not a store).
constexpr int kFeedMax = 64;
constexpr int kChestSlots = Inventory::kGrid; // as many cells as the player's main inventory (#495: 50, drawn 10 wide)

constexpr int kChanceUnit = 10000; // (#2211) a recipe's outputs by chance count in ten-thousandths of an item a craft
struct Recipe {
    PartType machine;
    std::vector<Stack> in, out;
    // (#1734) Outputs by chance ("iron_ore 8%", "ruby 0.25%" in machine_recipes.txt): count = kChanceUnit-ths of an item
    // per craft (#2211: ten-thousandths, so a rare byproduct can be a fraction of a percent). A machine carries the fractions
    // (Machine::chanceCarry, saved), so every machine gives exactly its share, deterministically: the 13th sieved gravel of
    // a machine always gives its first iron ore. Single machines only (a multiblock's jobs drop them).
    std::vector<Stack> chance;
    int ticks = 0, eu = 0;   // generators: ticks of burn per fuel item, EU per tick produced
    int alt = -1;            // (#2072) an alternate recipe (altIds index): a machine runs it only when it is chosen for it
    int tier = -1;           // (#1427 L7a) its voltage tier (machine_recipes.txt's sixth column; else its machine's first)
};
std::vector<std::string> altIds; // (#2072) the alternate recipes' ids, in file order (machine_recipes.txt "alt <id>")

struct Tables {
    std::vector<Recipe> recipes;
    Tables() { names.reset(new std::string[kMaxCapItems]); }
    // Item ids are interned from both threads (the main thread's inserts, the simulation's loaded
    // states) and names read on both: a new name grew the vector under a reader. Interning is locked;
    // names are read lock-free by reference.
    int item(const std::string& n) {
        std::lock_guard<std::mutex> lock(mutex);
        auto it = itemIds.find(n);
        if (it != itemIds.end()) return it->second;
        const int id = nameCount.load(std::memory_order_relaxed);
        if (id < kMaxCapItems) caps[id] = StackLimit(n); // written before the id is handed out (under the lock)
        if (id < kMaxCapItems) fluids[id] = FluidName(n); // (#1254)
        itemIds[n] = id;
        if (id >= kMaxCapItems) return -1; // (#4878) refuse past the fixed capacity
        names[id] = n; // written fully BEFORE the count is published (under the lock)
        nameCount.store(id + 1, std::memory_order_release);
        return id;
    }
    // (#1254) Fluid items (alchemy's essences): names with a registered prefix. Lock-free reads like cap().
    bool fluid(int id) const { return id >= 0 && id < kMaxCapItems && fluids[id]; }
    void addFluidPrefix(const std::string& prefix) {
        std::lock_guard<std::mutex> lock(mutex);
        if (prefix.empty() || std::find(fluidPrefixes.begin(), fluidPrefixes.end(), prefix) != fluidPrefixes.end()) return;
        fluidPrefixes.push_back(prefix);
        for (int id = 0; id < nameCount.load(std::memory_order_relaxed) && id < kMaxCapItems; ++id) fluids[id] = FluidName(names[id]);
    }
    // Whole units of the item a slot holds (#566: the player inventory's StackLimit). Lock-free: the sim thread asks
    // per stack move, and an id's cap never changes once it is interned.
    int cap(int id) const { return id >= 0 && id < kMaxCapItems ? caps[id] : 64; }
    int find(const std::string& n) { // -1 if never seen
        std::lock_guard<std::mutex> lock(mutex);
        auto it = itemIds.find(n);
        return it == itemIds.end() ? -1 : it->second;
    }
    // (#4878) Indices are fixed at construction; a slot is written fully before nameCount is
    // published past it, so acquire load plus slot read cannot race the writer.
    const std::string& name(int id) {
        const int n = nameCount.load(std::memory_order_acquire);
        return id >= 0 && id < n ? names[id] : emptyName();
    }
    static const std::string& emptyName() { static const std::string e; return e; }
private:
    static constexpr int kMaxCapItems = 4096;
    int caps[kMaxCapItems] = {};
    bool fluids[kMaxCapItems] = {};
    std::vector<std::string> fluidPrefixes;
    bool FluidName(const std::string& n) const { for (const std::string& p : fluidPrefixes) if (n.compare(0, p.size(), p) == 0) return true; return false; }
    std::mutex mutex;
    std::unique_ptr<std::string[]> names; // (#4878) fixed capacity; slot i written fully
                                          // before nameCount is published past i
    std::atomic<int> nameCount{0};        // published count, read lock-free
    std::unordered_map<std::string, int> itemIds;
} tables;

PartType MachineByName(const std::string& n) {
    for (int t = 0; t < (int)PartType::Count; ++t) {
        const char* m = PartMachineName((PartType)t);
        if (m && n == m) return (PartType)t;
    }
    return PartType::Count;
}

// machines.txt: how each machine is powered.
enum class Power : uint8_t { None, Fuel, Eu, Generator, Storage, Battery, Rotation, Steam, Engine, Dynamo, Motor, Manual, Turbine }; // Rotation (#1269): at its shaft's speed; Steam..Motor (#1271 L3): a boiler for engines, a steam engine, a dynamo, an electric motor; Manual (#1271 L2): worked by a player's strikes (the anvil); Turbine (#5966): fed steam through pipes
struct MachineDef {
    int volts = 0;
    Power power = Power::None;
    int euOut = 0;
    std::vector<int> fuels;  // item ids it burns
    int waterPerTick = 0;    // litres of water per tick of burning (boilers, #229); 0: no water tank
    std::vector<ConduitPortDef> ports; // (#2559) machines.txt's 7th column, else a default from the power kind (Conduit_MachinePorts); a declared list replaces the default
};
constexpr int kWaterTank = 4000;   // litres a boiler holds (four buckets)
constexpr int kBucketLitres = 1000;
constexpr int kHeatMax = 400;      // ticks of burning from cold to full steam (20 s)
MachineDef machineDefs[(int)PartType::Count];
std::unordered_map<int, int> fuelTicks; // item id -> burn ticks
const MachineDef& Def(PartType t) { return machineDefs[(int)t]; }

void LoadMachineDefs() {
    std::ifstream f("resources/data/machines.txt");
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        if (line.rfind("fuel ", 0) == 0) {
            std::stringstream ss(line.substr(5));
            std::string item; int ticks = 0;
            if (ss >> item >> ticks) fuelTicks[tables.item(item)] = ticks;
            continue;
        }
        std::vector<std::string> cols;
        std::stringstream ss(line);
        std::string c;
        while (std::getline(ss, c, '|')) {
            const size_t a = c.find_first_not_of(" \t"), b = c.find_last_not_of(" \t\r");
            cols.push_back(a == std::string::npos ? "" : c.substr(a, b - a + 1));
        }
        if (cols.size() < 4) continue;
        const PartType t = MachineByName(cols[0]);
        if (t == PartType::Count) continue;
        MachineDef& d = machineDefs[(int)t];
        d.volts = atoi(cols[1].c_str());
        const std::string& p = cols[2];
        d.power = p == "fuel" ? Power::Fuel : p == "eu" ? Power::Eu : p == "generator" ? Power::Generator
                : p == "storage" ? Power::Storage : p == "battery" ? Power::Battery : p == "rotation" ? Power::Rotation
                : p == "steam" ? Power::Steam : p == "engine" ? Power::Engine : p == "dynamo" ? Power::Dynamo : p == "motor" ? Power::Motor : p == "manual" ? Power::Manual : p == "turbine" ? Power::Turbine : Power::None;
        d.euOut = atoi(cols[3].c_str());
        if (cols.size() > 4) { std::stringstream fs(cols[4]); std::string fuel; while (fs >> fuel) d.fuels.push_back(tables.item(fuel)); }
        if (cols.size() > 5) d.waterPerTick = std::max(0, atoi(cols[5].c_str()));
        if (cols.size() > 6 && !cols[6].empty()) {
            std::string why;
            if (!Conduit_ParsePorts(cols[6], d.ports, &why)) { d.ports.clear(); fprintf(stderr, "machines.txt %s: ports: %s\n", cols[0].c_str(), why.c_str()); }
        }
        if (d.ports.empty()) {
            const bool pin  = d.power == Power::Eu || d.power == Power::Motor || d.power == Power::Battery;
            const bool pout = d.power == Power::Generator || d.power == Power::Dynamo || d.power == Power::Battery || d.power == Power::Steam;
            d.ports = Conduit_MachinePorts(pin, pout, d.waterPerTick > 0, t == PartType::WaterPump || t == PartType::RotaryPump);
        }
    }
}

// (#1207) built once by LoadRecipes
std::array<std::vector<int>, 256> recipesOf;      // by PartType: indices into tables.recipes
std::array<std::vector<uint8_t>, 256> wantsOf;   // by PartType, by item id: a recipe of it takes the item
std::vector<std::vector<uint8_t>> altWants;      // (#2072) by alternate (altIds index), by item id: its rows take the item
std::vector<uint8_t> disassemblable;              // (#1427 L7c) by item id: the disassembly index takes it apart
// (#1214) sleeping machines and networks: on unless RAYLIBGAME_FACTORY_SLEEP=0 (A/B; the unit test runs both)
bool sleepOn = [] { const char* e = getenv("RAYLIBGAME_FACTORY_SLEEP"); return !(e && e[0] == '0'); }();

// (#4876 step 0) RAYLIBGAME_FACTORY_TIMERS=1: where a factory tick's time goes, to the log. Wall clock only: the sim never
// reads it, and it is not hashed or saved. Off (the default): one bool test per site, no clock reads.
bool timersOn = EnvFlag("RAYLIBGAME_FACTORY_TIMERS");
enum TickPhase { kPhLock, kPhApply, kPhCmd, kPhSummary, kPhMb, kPhRotation, kPhPower, kPhMachines, kPhWake, kPhItems, kPhBelts, kPhTubes, kPhViews, kPhases };
using PhaseMs = std::array<float, kPhases>;
struct Lap { // adds the time since the last lap (or since it was made) to `into`
    std::chrono::steady_clock::time_point last;
    Lap() { if (timersOn) last = std::chrono::steady_clock::now(); }
    void operator()(float& into) {
        if (!timersOn) return;
        const auto now = std::chrono::steady_clock::now();
        into += std::chrono::duration<float, std::milli>(now - last).count();
        last = now;
    }
};

static void BuildDisassemblyIndex() {
    // (#1427 L7c) The disassembly index, from the forward recipes: hand recipes, then the assembler's (one output each)
    std::vector<DisassemblyRecipe> forward;
    for (const ::Recipe& h : itemDB.recipes()) if (!h.formShape && h.variant.empty()) forward.push_back({ h.output, h.outputCount, h.inputs, 0, 0 }); // (#1614: form shapes are raw material to disassembly; a blueprint variant is no second way to make it: the base's yield)
    for (const Recipe& r : tables.recipes) {
        if (r.machine != PartType::LvAssembler || r.out.size() != 1) continue;
        DisassemblyRecipe d{ tables.name(r.out[0].item), r.out[0].count, {}, r.ticks, r.eu };
        for (const Stack& s : r.in) d.in.push_back({ tables.name(s.item), s.count });
        forward.push_back(std::move(d));
    }
    Composed_Is(""); // (its tables load here, on the loading thread: the sim reads them)
    int slots[3];
    Composed_SlotCounts("", slots[0], slots[1], slots[2]); // (and the slot counts: the sim and UI threads read them)
    Disassembly_Build(forward, gDisassemblyLadderTier);
    std::vector<std::string> takes = Disassembly_Items();
    for (const ItemDef& d : itemDB.items()) if (Composed_Is(d.id)) takes.push_back(d.id); // (#5530) taken apart by their record: no recipe line needed
    for (const std::string& n : takes) { const int id = tables.item(n); if (id >= (int)disassemblable.size()) disassemblable.resize(id + 1, 0); disassemblable[id] = 1; }
}

void LoadRecipes() {
    if (!tables.recipes.empty()) return;
    LoadMachineDefs();
    std::ifstream f("resources/data/machine_recipes.txt");
    std::string line;
    auto parseStacks = [](const std::string& s, std::vector<Stack>& out, std::vector<Stack>* chance = nullptr) {
        std::stringstream ss(s);
        std::string part;
        while (std::getline(ss, part, ',')) {
            std::stringstream ps(part);
            std::string name, n;
            if (!(ps >> name >> n) || name == "-") continue;
            if (chance && n.back() == '%') { // (#1734, #2211) "8%", "0.25%": kChanceUnit-ths per craft
                const int units = (int)std::lround(atof(n.c_str()) * (kChanceUnit / 100));
                if (units > 0) chance->push_back({ tables.item(name), units });
            }
            else out.push_back({ tables.item(name), atoi(n.c_str()) });
        }
    };
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::vector<std::string> cols;
        std::stringstream ss(line);
        std::string c;
        while (std::getline(ss, c, '|')) {
            const size_t a = c.find_first_not_of(" \t"), b = c.find_last_not_of(" \t\r");
            cols.push_back(a == std::string::npos ? "" : c.substr(a, b - a + 1));
        }
        if (cols.size() < 5) continue;
        Recipe r;
        r.machine = MachineByName(cols[0]);
        if (r.machine == PartType::Count) continue;
        parseStacks(cols[1], r.out, &r.chance);
        parseStacks(cols[2], r.in);
        r.ticks = std::max(1, atoi(cols[3].c_str()));
        r.eu = std::max(0, atoi(cols[4].c_str()));
        if (cols.size() >= 6 && cols[5].rfind("alt ", 0) == 0) { // (#2072) an alternate recipe, from ruin caches
            const std::string id = cols[5].substr(4);
            auto at = std::find(altIds.begin(), altIds.end(), id);
            r.alt = (int)(at - altIds.begin());
            if (at == altIds.end()) altIds.push_back(id);
        }
        else if (cols.size() >= 6 && !cols[5].empty()) r.tier = MachineTiers_ByName(cols[5]); // (#1427 L7a)
        tables.recipes.push_back(r);
    }
    { // (#1614) The form table's machine recipes (forms.txt): every metal's plates in the press and the compressor, ...,
      // where machine_recipes.txt has none for that machine and output
        std::set<std::pair<int, int>> have;
        for (const Recipe& r : tables.recipes) for (const Stack& o : r.out) have.insert({ (int)r.machine, o.item });
        for (const FormRecipe& f : Forms_All()) {
            if (f.machine.empty()) continue;
            Recipe r;
            r.machine = MachineByName(f.machine);
            if (r.machine == PartType::Count) continue;
            const int out = tables.item(f.output);
            if (out < 0 || have.count({ (int)r.machine, out })) continue;
            r.out.push_back({ out, f.outCount });
            bool ok = true;
            for (const auto& [name, n] : f.inputs) {
                // tables.item() interns any name, so it cannot reject a misspelling: when itemDB is loaded,
                // require a known item first; when it is not loaded yet, keep interning so load order cannot drop good recipes.
                if (!itemDB.items().empty() && itemDB.find(name) == nullptr) { ok = false; continue; }
                const int id = tables.item(name); ok = ok && id >= 0; r.in.push_back({ id, n });
            }
            if (!ok) { LOG_WARN("Factory", "forms.txt:%d: form recipe for '%s' dropped: unknown input item\n", f.line, f.output.c_str()); continue; }
            r.ticks = std::max(1, f.ticks);
            r.eu = std::max(0, f.eu);
            tables.recipes.push_back(r);
            have.insert({ (int)r.machine, out });
        }
    }
    if (gFactoryExtraRecipes) { // (#1254) recipes the game makes from its own data (alchemy's distillery and cauldron)
        std::vector<Factory::RecipeInfo> extra;
        gFactoryExtraRecipes(extra);
        for (const Factory::RecipeInfo& e : extra) {
            if (e.machine >= PartType::Count || e.in.empty() || e.out.empty()) continue;
            Recipe r;
            r.machine = e.machine;
            for (const auto& [name, n] : e.in) if (n > 0) r.in.push_back({ tables.item(name), n });
            for (const auto& [name, n] : e.out) if (n > 0) r.out.push_back({ tables.item(name), n });
            r.ticks = std::max(1, e.ticks);
            r.eu = std::max(0, e.eu);
            tables.recipes.push_back(r);
        }
    }
    // (#1427 L7a) A recipe with no tier is its machine's first: a tiered family's first tier, else its machines.txt voltage's.
    for (Recipe& r : tables.recipes)
        if (r.tier < 0) r.tier = MachineTiers_Tiered(r.machine) ? MachineTiers_First(r.machine) : MachineTiers_ForVolts(Def(r.machine).volts);
    // (#1207) Per machine type: its recipes in file order, and which items they take (a recipe start and Accepts looked
    // through every recipe of every machine, each tick).
    for (size_t ri = 0; ri < tables.recipes.size(); ++ri) {
        const Recipe& r = tables.recipes[ri];
        recipesOf[(int)r.machine].push_back((int)ri);
        if (r.alt >= 0 && r.alt >= (int)altWants.size()) altWants.resize(r.alt + 1);
        std::vector<uint8_t>& w = r.alt >= 0 ? altWants[r.alt] : wantsOf[(int)r.machine]; // (#2072) an alternate's inputs: only where chosen
        for (const Stack& s : r.in) { if (s.item >= (int)w.size()) w.resize(s.item + 1, 0); w[s.item] = 1; }
    }
    BuildDisassemblyIndex();
    LOG_INFO("Factory", "%zu machine recipes, %zu items to take apart\n", tables.recipes.size(), Disassembly_Items().size());
}

// ---------------------------------------------------------------------------------------------
// Simulation state (owned by the simulation thread, guarded by simMutex)
// ---------------------------------------------------------------------------------------------

constexpr int kTierLV = 32;                 // volts
constexpr int kBatteryCapacity = 100000;    // EU
constexpr int kBatteryRate = 64;            // EU per tick in or out
constexpr int kConveyorItemsPerSecond = 8;
constexpr int kStrikeTicks = 40;          // (#1271 L2) one strike on an anvil: 2 s of its recipe's work (a bloom takes 3)

struct Machine {
    int part = -1;
    bool husk = false; // (#3839) carried off by a contraption: not saved, gone with the next layout
    // (#1214) asleep: its recipe search found nothing and its contents have not changed since; dirty: they changed (an insert,
    // a take, fuel taken, a craft, a variant, fire or layout change) - it wakes, and its conveyor network wakes
    bool asleep = false, dirty = true;
    // (#1261) the summary sim's measurement: crafts per recipe since the plot's window began, and the caps they gave when
    // the plot entered Summary (crafts per kCapTicks of each recipe it ran)
    std::map<int, int> crafts;
    std::map<int, int> capPerWindow;
    long long nearEuCur = 0, nearEuPrev = 0, nearEuCap = 0; // (#1261) a generator's EU in them
    std::map<int, int> nearCur, nearPrev, nearCap; // (#1261) crafts per recipe while near, in two 30 s buckets; caps from them on leaving
    // (#1403) the recipe and progress at the start of the measuring window and of each near bucket: a window's work is
    // its completions less what the first was already done before it, plus what the last unfinished one has done since
    int winRecipe = -1, winProgress = 0, nearCurRecipe = -1, nearCurProgress = 0, nearPrevRecipe = -1, nearPrevProgress = 0;
    int euCarry = 0;                            // (#1266) EU received and not yet a whole tick of its recipe
    long long euWindow = 0, euCap = 0;          // (#1261) a generator: EU it delivered in the window, and per kCapTicks
    std::map<int, long long> carry;             // (#1261) part-made crafts per recipe between advances (fixed point)
    PartType type = PartType::Count;
    std::vector<Int3> cells;
    std::vector<Stack> in;                  // InSlots(): kSlots inputs, or a chest's kChestSlots of storage (#495: only chests pay for 50)
    Stack out[kSlots];
    Stack fuel;                             // fuel-burning machines and generators: their own fuel slot (#194)
    // (#3361) Campfires, not saved (a load forgets the cook: no XP for it): who started the cook, how many hand-loaded
    // food ingredients are still to be cooked for them (0: nobody's; belt-fed food adds none), their speed (percent).
    uint32_t cook = 0;
    int cookLeft = 0, cookPct = 100, cookAcc = 0;
    int water = 0, heat = 0;                // boilers (#229): litres in the tank; heat 0..kHeatMax
    int pumpHeld = 0;                       // (#6371) a powered pump: water taken, not yet a whole unit (1/255 ml; saved)
    bool pumpDry = false;                   // (#6371) its last intake found nothing (not saved)
    uint8_t fire = kFireAuto;               // campfires (#1103): lit or put out by a player, else by itself
    uint8_t mode = 0;                       // (#1271 L6c) an assembler: 0 assembles, 1 disassembles (#1427; until then it idles)
    uint8_t anvilJob = 0;                   // (#1219) an anvil's job on a composed copy: 1 repair, 2 take a gem out (progress: its work)
    int pick = -1;                          // (#1271 L6c) the recipe output a player chose for a machine of several recipes (-1: any)
    int quality = 100;                      // (#1446 2c) the craft in progress' quality % for a composed output (T2: the anvil's bar sets it; back to 100 after)
    int recipe = -1, progress = 0;         // generators use progress as the banked-fire tick counter
    int energy = 0;                         // battery charge / generator fuel ticks left / a ruin cache's lock charge (EU)
    int fuelEU = 0;                         // generator: EU per tick of the current fuel
    int lockEU = 0, lockCap = 0, lockVolts = 0; // (#2072) a sealed ruin cache's power opener: EU to open, EU a tick at most, min volts
    std::string placer; // (#3361) uuid of the player who placed it (saved); empty: an old save or scripted placement
    int tier = 0;                           // (#1427 L7a) its voltage tier (machine_tiers.txt: 0 LV, 1 MV ...; -1 under LV), from its part
    int material = 0;                       // (#3794) its frame material (Part::material), from machineStep
    int variant = -1;                       // item id: a miner only makes the ore of the deposit under it
    int alt = -1;                           // (#2072) the alternate recipe chosen for it (altIds index), tried before the base ones
    // (#2071) A drill (deposits.txt): the deposit it works (Deposits_Id, 0: none in reach), the units granted from its pool
    // and not yet mined (one a craft), its grade (hundredths of ore a unit) and the fraction carried, where its head is
    // (body-local m) and how far apart heads on one deposit stand; too close: a nearer older drill works that deposit.
    bool drill = false, tooClose = false;
    uint64_t deposit = 0;
    long long depositPool = 0;              // the deposit's full pool (its first drill seeds what is left with it)
    int depBudget = 0, depGrade = 100, gradeCarry = 0;
    uint32_t leyGrant = 0; // (#3794) ley mana granted this tick from its body's stock (GrantLeyMana); spent in TickPlot, never a shared stock
    Vector3 drillHead{};
    float drillSpacing = 8.0f;
    MachineStatus status = MachineStatus::Idle;
    int powerNet = -1, itemNet = -1;
    int received = 0;                       // EU this tick (consumers)
    std::vector<int> powerNodes;            // (#1620 C2b) its nodes in the plot's power conduit graph (where cables touch it), BuildNets
    long long reach = -1, canSend = -1;     // (#1620 C2b) this step: what the cables can bring a consumer / take from a generator or dynamo; -1 = no cap
    int rotAcc = 0;                        // (#1269) rotation machines: permille of a tick of progress carried over
    int boiler = -1;                        // (#1271 L3) a steam engine: the boiler it draws steam from (one touching it), else -1
    int bellows = -1;                       // (#1271 L2) a bloomery or blast furnace: the bellows touching it (blowing while its shaft turns), else -1
    int strike = 0;                         // (#1271 L2) a manual machine (the anvil): ticks of work a player's strikes have put in, not yet used
    // (#1613) An anvil's forge session (not saved: a load starts it again): the head's pattern, the forge grid, the strokes a
    // strike plays (the solver's moves until the stroke UI lands) and how far they got; forgeJob is the recipe it is for (-2:
    // a re-forge); strokes are the strikes waiting to be played (two ahead, as strike); quick: the Quick forge (95, one strike).
    const ForgePattern* forgePat = nullptr;
    ForgeState forge;
    std::vector<ForgeMove> forgePlan;
    int forgePos = 0, forgeJob = -1, strokes = 0, anvilTier = 1;
    bool quick = false;
    // (#1613 slice 3) A player's strokes instead of the solver's: the moves waiting to be played, set by the first one; the piece
    // is done when the player finishes it. forgeT0 is the tick the session began, forgeTier its metal's tier (not saved).
    std::vector<ForgeMove> playMoves;
    bool playing = false, finish = false;
    long long forgeT0 = 0;
    int forgeTier = 1;
    int forgeCap = 0, forgeMoves = 0; // (#1613 slice 4) the skill cap a joined smith's request carried (0: the local one), the strokes sent so far (not saved)
    int smithRepair = 0, smithSave = 0; // (#3361) that joined smith's perks, read only while forgeCap > 0 (not saved)
    // (#1427 L7c) an assembler set to disassemble: the input slot it is taking apart (-1: none), that job's time and EU a
    // tick (overclocked), the raw parts' fractions carried (hundredths, by item id) and the chance rolls' state (both saved)
    int disSlot = -1, disTicks = 0, disEu = 0;
    int disItem = -1; std::string disData; // (#3489) the disSlot job's item id and record (a composed item's)
    std::map<int, int> disCarry;
    uint32_t disRng = 0;
    std::map<int, int> chanceCarry; // (#1734, #2211) outputs by chance: the fractions carried (kChanceUnit-ths, by item id; saved)
    // (#1429 PR 4) Multiblocks. A hatch (MbHatch) is a machine of its own: an item input hatch a buffer conveyors and hands fill
    // (its inputs), an item output hatch one they empty (its outputs), an energy hatch a consumer on its cables drawing what its
    // structures ask (hatchDemand, EU a tick) and passing them their share. Every block may be shared (the user, 2026-11-23).
    uint8_t hatch = 0;                      // kHatch*: its kind (0 not a hatch)
    uint8_t orient = 0;                     // the part's placed orient (0: identity facing)
    long long hatchDemand = 0;              // an energy hatch: its users' EU a tick this step
    std::map<int, int> reserved;            // an item output hatch: item -> count running recipes will put in it (their room is kept)
    // A controller (MbController): formed (the plot says so and it validates), the machine whose recipes it runs, its jobs
    // (parallel recipes: inputs claimed at their start, outputs' room reserved), its hatches (indices into the plot's machines)
    // res: hatch part, its reserved stack; lucky (#2253): the outputs by chance this job won when it started (saved)
    struct MbJob { int recipe = -1, progress = 0, euCarry = 0; std::vector<std::pair<int, Stack>> res; std::vector<Stack> lucky; };
    bool mbFormed = false;
    PartType mbMachine = PartType::Count;
    int mbParallel = 1;
    std::vector<int> mbHatches;
    std::vector<MbJob> jobs;
    long long mbEu = 0;                     // EU its energy hatches passed it this step
};
// other: rotation (not in the factory yet). (#2260) fluid_in: a water tank a large boiler draws from; fluid_out: a large
// boiler's steam, for the steam engines touching it.
constexpr uint8_t kHatchNone = 0, kHatchItemIn = 1, kHatchItemOut = 2, kHatchEnergy = 3, kHatchOther = 4, kHatchFluidIn = 5, kHatchFluidOut = 6;
uint8_t HatchOf(const std::string& kind) {
    return kind == "item_in" ? kHatchItemIn : kind == "item_out" ? kHatchItemOut : kind == "energy" ? kHatchEnergy
         : kind == "fluid_in" ? kHatchFluidIn : kind == "fluid_out" ? kHatchFluidOut : kHatchOther;
}
// (#3063) A hatch's conduit ports by kind: item hatches take belts on the four side faces, energy and fluid all six.
std::vector<ConduitPortDef> HatchPorts(uint8_t kind) {
    std::vector<ConduitPortDef> out;
    auto add = [&](int face, ConduitPortKind k) { ConduitPortDef d; d.face = face; d.kind = k; out.push_back(d); };
    switch (kind) {
        case kHatchItemIn: for (int f = 0; f < 4; ++f) add(f, ConduitPortKind::ItemIn); break;
        case kHatchItemOut: for (int f = 0; f < 4; ++f) add(f, ConduitPortKind::ItemOut); break;
        case kHatchEnergy: for (int f = 0; f < 6; ++f) add(f, ConduitPortKind::PowerIn); break;
        case kHatchFluidIn: for (int f = 0; f < 6; ++f) add(f, ConduitPortKind::FluidIn); break;
        case kHatchFluidOut: for (int f = 0; f < 6; ++f) add(f, ConduitPortKind::FluidOut); break;
        default: break;
    }
    return out;
}
// (#1427 L7a) A recipe in a machine: overclocked by the tiers it is under the machine (machine_tiers.txt), its time down
// and its EU a tick up; and the voltage a machine takes (a tiered variant's, else machines.txt's).
static int StepsOf(const Machine& m, const Recipe& r) { return std::max(0, MachineTiers_Steps(m.tier, r.tier)); }
static int TicksOf(const Machine& m, const Recipe& r) { return MachineTiers_Ticks(r.ticks, StepsOf(m, r)); }
static int EuOf(const Machine& m, const Recipe& r) { return MachineTiers_Eu(r.eu, StepsOf(m, r)); }
static int VoltsOf(const Machine& m) {
    if (m.hatch == kHatchEnergy) return MachineTiers_Volts(m.tier); // (#1429 PR 4) its voltage tier
    const int v = Def(m.type).volts; return MachineTiers_Tiered(m.type) ? std::max(v, MachineTiers_Volts(m.tier)) : v;
}
// (#1429 PR 4) How a machine is powered: an energy hatch draws from its cables (an EU consumer); else its type's.
static Power PowerOf(const Machine& m) { return m.hatch == kHatchEnergy ? Power::Eu : Def(m.type).power; }
// EU a tick its job (a recipe, or a disassembly: #1427 L7c) asks for; -1 with no job
static int JobEu(const Machine& m);

// (#3794) Grid-mana cost per completed job, from glyph_works.txt (machine, tier name, material, cost):
// the row for this machine and material, else its first row, else 100. Parsed once.
int GlyphCrusherManaCost(const Machine& m) {
    static const std::pair<std::map<std::pair<std::string, int>, int>, std::map<std::string, int>> rows = [] {
        std::map<std::pair<std::string, int>, int> byMaterial;
        std::map<std::string, int> first; // file order, so only the first row per machine is kept
        std::ifstream f("resources/data/glyph_works.txt");
        std::string line;
        while (std::getline(f, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::vector<std::string> cols;
            std::stringstream ss(line);
            std::string c;
            while (std::getline(ss, c, '|')) {
                const size_t a = c.find_first_not_of(" \t"), b = c.find_last_not_of(" \t\r");
                cols.push_back(a == std::string::npos ? "" : c.substr(a, b - a + 1));
            }
            if (cols.size() < 4) continue;
            byMaterial[{ cols[0], atoi(cols[2].c_str()) }] = atoi(cols[3].c_str());
            first.emplace(cols[0], atoi(cols[3].c_str()));
        }
        return std::make_pair(std::move(byMaterial), std::move(first));
    }();
    const std::string name = PartMachineName(m.type) ? PartMachineName(m.type) : "";
    if (auto it = rows.first.find({ name, m.material }); it != rows.first.end()) return it->second;
    if (auto it = rows.second.find(name); it != rows.second.end()) return it->second;
    return 100;
}

struct Net {
    std::vector<int> machines; int credit = 0, rr = 0, voltage = kTierLV;
    bool asleep = false; // (#1214) its last pass moved nothing and none of its machines changed since
    long long supply = 0, demand = 0; int ticks = 1; // the last step's EU made and wanted, over its ticks (cable tooltips, #570)
    long long carried = 0;                           // (#1620 C2b) of that demand, what the cables could carry ("carries X of Y")
    // (#4866) The last power flow solve: its inputs (dt, then each source's and sink's node and amount) and its results. The
    // solve is a pure function of them and the plot's graph (a rebuild of the nets drops this), so an identical tick reuses it.
    std::vector<int64_t> flowKey, flowReach, flowSrc;
    int flowSolves = 0;                              // full solves run (a test counter; not state)
    long long feedTries = 0;                         // (#4871) takes-it checks and feeds tried by item passes (a test counter; not state)
};

// (#1199) Production statistics: a count kept in Factorio's windows, rolled once a second of factory time: the last minute by
// seconds, the last hour by minutes, the last 10 hours by 10 minutes, and the total. Sim thread only (under simMutex).
constexpr int kStatBuckets = 60;
struct Series {
    std::array<int32_t, kStatBuckets> sec{}, min{};      // (a minute of a big HV plot is ~6e8 EU: fits)
    std::array<int64_t, kStatBuckets> ten{};             // (10 minutes of it does not)
    int32_t acc = 0, minAcc = 0;
    int64_t tenAcc = 0;
    long long total = 0;
    void add(long long n) { acc += (int32_t)n; }
};
struct ItemSeries { Series made, used, handIn, handOut; }; // machine crafts and fuel burnt; a player's inserts and takes
struct PlotStats {
    std::map<int, ItemSeries> items;                        // by item id (ordered: deterministic)
    std::map<int, Series> euMade, euUsed;                   // EU by machine kind (PartType)
    Series euDemand;                                        // EU the consumers asked for (satisfaction = used / demand)
    std::map<int, std::array<long long, 8>> statusTicks;    // ticks per status, by machine kind (the bottleneck finder)
};

// (#4876 step 1) Total order for region keys (Int3 has no operator<): x, then y, then z.
struct RegionKeyLess { bool operator()(const Int3& a, const Int3& b) const { return a.x != b.x ? a.x < b.x : (a.y != b.y ? a.y < b.y : a.z < b.z); } };

// (#5439) One cable network's conduit graph and what it was built from (its cable cells and the face slots of the ports on
// them, both in sorted cell order): the next layout reuses the graph when both are equal. Never saved or sent.
struct CablePort { CInt3 from, at; bool operator==(const CablePort& o) const { return from == o.from && at == o.at; } }; // cable cell centre, face slot
struct CableNetGraph { std::vector<Int3> cells; std::vector<CablePort> ports; ConduitGraph graph; };

// The graph of these cable cells (sorted, unique): each a centred 1x1 copper run to each neighbour and to each port slot.
// The ports' owners are not set; portNode follows `ports`.
static ConduitGraph CableGraph(const std::vector<Int3>& cells, const std::vector<CablePort>& ports) {
    std::unordered_set<Int3> cableCells(cells.begin(), cells.end());
    auto centre = [](const Int3& c) { return CInt3{ c.x * 8 + 4, c.y * 8 + 4, c.z * 8 + 4 }; };
    std::vector<ConduitRun> runs;
    auto addRun = [&](CInt3 a, CInt3 b) {
        ConduitRun r; r.id = (int)runs.size() + 1; r.kind = ConduitKind::Cable; r.material = "copper"; r.size = 1; r.points = { a, b };
        runs.push_back(std::move(r));
    };
    for (const Int3& c : cells) {
        if (cableCells.count({ c.x + 1, c.y, c.z })) addRun(centre(c), centre({ c.x + 1, c.y, c.z }));
        if (cableCells.count({ c.x, c.y + 1, c.z })) addRun(centre(c), centre({ c.x, c.y + 1, c.z }));
        if (cableCells.count({ c.x, c.y, c.z + 1 })) addRun(centre(c), centre({ c.x, c.y, c.z + 1 }));
    }
    std::vector<ConduitPortHit> hits;
    for (const auto& [from, at] : ports) { addRun(from, at); hits.push_back({ at, -1, 0 }); }
    return Conduit_BuildGraph(runs, Conduit_Materials(), hits);
}

// (#4876) What BuildNets learned of one machine, by part, for PatchNets: its cells then, the lowest item and cable network
// touching it, and its ports on that cable network (cable cell, side). Never saved, sent or hashed.
struct NetLinks { std::vector<Int3> cells; int item = -1, power = -1; std::vector<std::pair<Int3, uint8_t>> ports; };

// (#5966) Something drawing steam through pipes: a steam turbine (`machine`; -1: a unit test's own). `net` is from
// SteamNetFor (-1: none), `ask` the steam it wants a tick, `got` what the last step gave it (over the step's ticks).
struct SteamUser { int net = -1; long long ask = 0, got = 0; int machine = -1; };

struct PlotSim {
    // (#5966) Steam through pipes, rebuilt by BuildNets; a pipe holds nothing, so none of it is saved or hashed. steamNets:
    // per face-joined set of pipe cells (ascending lowest cell key) the boilers (machine indices, ascending) it draws from;
    // empty for a set that also touches a pump, outlet, essence vessel, mana mixer, infusion coil or fluid input hatch. SteamNetFor may append more.
    std::vector<std::vector<int>> steamNets;
    std::unordered_map<Int3, int> steamNetAt;    // pipe cell -> its set
    std::unordered_map<Int3, int> steamBoilerAt; // a boiler's or large boiler steam hatch's cell -> the boiler
    std::vector<SteamUser> steamUsers;
    uint64_t body = 0;
    uint32_t plot = 0, version = 0;
    bool nearPlayer = true;
    std::vector<Machine> machines;
    // (#4876 step 1) Derived region index: rebuilt in ApplyLayout, read-only otherwise.
    std::map<Int3, std::vector<int>, RegionKeyLess> regions;
    std::shared_ptr<const struct LayoutMsg> applied; // (#4870) the layout last applied in full, to recognise a repeat of it
    std::unordered_map<int, int> byPart;
    std::vector<Net> itemNets, powerNets;
    std::unordered_map<Int3, int> cableNet; // cable cell -> its power network (#570)
    ConduitGraph powerGraph;                // (#1620 C2b) the cables as 1x1 copper runs (capacity per cable path), empty without the copper material
    std::map<Int3, CableNetGraph, RegionKeyLess> cableGraphs; // (#5439) by each cable network's first cell; powerGraph is these in net order
    // (#4876) kept for PatchNets: valid while netsPatchable
    bool netsPatchable = false;
    std::unordered_map<int, NetLinks> netLinks;
    std::unordered_map<Int3, int> machineCells; // every cell a machine stands on (the value is not used)
    std::unordered_map<Int3, int> convNet;      // conveyor cell -> its item network
    std::vector<Int3> cableNetFirst;            // per cable network, its cableGraphs key
    int itemNetCount = 0, cableNetCount = 0;
    PlotStats stats;                        // (#1199)
    RotationPlot rot;                       // (#1269) its shaft networks (per plot: ticks on any worker)
    // (#1207) what this plot last put in the near-plot views (working machines, chests and a hash of their contents)
    struct Published { bool near = false; std::vector<int> working, chests, stalled, unpowered, rated; uint64_t chestHash = 0; std::vector<std::pair<int, int>> anvils; std::vector<std::tuple<int, Factory::ForgeHeights, int>> grids; } pub; // anvils (#1613): (part, workpiece item); grids (#5123): (part, forge heights, heat)
    // (#1261) the summary sim's state (doc 2.1): Near ticks every tick; Measuring takes today's 20-tick step for 60 s and
    // counts each machine's crafts; Summary is advanced by rates (S2) until the plot comes near again.
    enum class Mode : uint8_t { Near, Measuring, Summary } mode = Mode::Near;
    long long modeSince = 0; // the tick the current mode (and the measuring window) began
    long long lastAdvance = 0; // (Summary) the tick its buffers were last advanced to
    long long skippedSinceAdvance = 0; // skipped by Factory::SkipTicks since the last AdvanceSummary: production covers them, ageing does not
    bool hasCaches = false;     // (#2072) a sealed cache with a power lock among its machines (its charge is published)
    bool loadedSummary = false; // (#1302) loaded from a save while in the summary sim: far, it goes on there with its saved caps
    long long bucketSince = 0; bool bucketFull = false; // (#1261) the near crafts' current 30 s bucket began; a whole one before it
    std::vector<std::pair<uint32_t, int>> cooked;       // (#3361) (who, food made) since the last hand-over, as completed
    std::vector<std::pair<int, int>> completed;         // (#1728) (item, count) of recipes this plot really finished since the last hand-over (TickPlot only: never the summary sim); emptied under viewMutex
    bool hasStructures = false;                         // (#1429 PR 4) a formed multiblock: far, it re-measures instead of going on with a save's caps (#1763)
    int mbRR = 0;                                       // (#1429 PR 4) the controller (machine index) that tries to start a recipe first next
    // (#1735 PR 3) Thin belts: one line per belt run (in run id order, beltRuns parallel to it); the machines that load a line's
    // start ((line, machine), line order); per machine the lines that end in it (woken when it changes).
    std::vector<ConduitRun> beltRuns;
    std::vector<BeltLine> belts;
    std::vector<std::pair<int, int>> beltLoads;
    std::vector<char> beltLoaderIdle; // (#4877) runtime only (never saved, never hashed): per beltLoads entry, 1 when the loader's last scan loaded nothing
    std::vector<std::vector<int>> beltsInto;
    std::vector<int> drills;                            // (#2071) its drills (machine indices)
    // (#1735 PR 4) MP: the belt steps done, the layout's epoch (new lines: clients need a snapshot), and, while a client
    // watches the plot, each step's events (the wakes since the step before) for the sim thread to publish.
    int64_t beltStep = 0;
    uint32_t beltEpoch = 0;
    bool beltRecord = false;
    std::vector<int> beltWakes;
    std::vector<int> tubeWakes; // (#3814) the same record carries the tubes' events
    bool tubeSync = true, tubeSkipLogged = false; // (#3814) TubeSync_Fits of this layout; false: clients get belts only
    std::vector<std::tuple<int64_t, BeltSyncStep, uint32_t>> beltRec; // (step, events, checksum after it)
    // (#1695) Item tubes (tubesim.h): one line per tube run, tubeRuns and tubeSrcRR (the loader's destination cursor)
    // parallel to it; a line's sink and a packet's dest are PART indices (stable across layouts, unlike machine indices).
    std::vector<ConduitRun> tubeRuns;
    std::vector<TubeLine> tubes;
    std::vector<int> tubeSrcRR;
    std::vector<std::pair<int, int>> tubeLoads;  // (line, machine), line order
    std::vector<char> tubeLoaderIdle;            // runtime only, as beltLoaderIdle
    std::vector<std::vector<int>> tubesInto;     // per machine the lines that end in it
    // (#3815) Storage networks from Fiber runs, rebuilt by BuildStorage: per network its drives, the controller
    // machine index, the drive parts parallel to net.drives, and (network, machine) interfaces in part order.
    std::vector<StorageNetwork> storageNets;
    std::vector<int> storageCtrl;
    std::vector<int> storageCtrlParts; // per network the controller's part (stable across layouts, unlike storageCtrl's machine index)
    std::vector<std::vector<int>> storageDriveParts;
    std::vector<std::pair<int, int>> storageIfaces;
    std::vector<int> storagePartners; // parallel to storageIfaces: first face-adjacent non-storage machine, -1 if none
    std::map<int, StorageDrive> driveContents; // drive part -> its StorageDrive (capacity 65536, contents), kept across BuildStorage whether or not the drive is in a network
    PhaseMs phaseMs{};                           // (#4876 step 0) timers only: its last TickPlot's phases
};

// (#1261) The summary sim's plot states. RAYLIBGAME_FACTORY_SUMMARY=0: far plots keep today's 20-tick step (A/B).
constexpr long long kMeasureTicks = 60 * kTicksPerSecond; // 60 s of measuring (decided)
constexpr long long kCapTicks = 60 * kTicksPerSecond;     // a cap is crafts per this many ticks
bool summaryOn = [] { const char* e = getenv("RAYLIBGAME_FACTORY_SUMMARY"); return !(e && e[0] == '0'); }();
// RAYLIBGAME_FACTORY_SUMMARY_LOG=1: each plot's mode changes (with its caps) and each summary advance, to the log.
bool summaryLog = [] { const char* e = getenv("RAYLIBGAME_FACTORY_SUMMARY_LOG"); return e && e[0] == '1'; }();

void AdvanceSummary(PlotSim& ps, long long t0, long long t1); // (below)
void BeginMeasuring(PlotSim& ps, long long t) {
    if (summaryLog) LOG_INFO("Factory", "summary: plot %u measures from tick %lld (was mode %d)\n", ps.plot, t, (int)ps.mode);
    if (ps.mode == PlotSim::Mode::Summary) AdvanceSummary(ps, ps.lastAdvance, t); // (its buffers to now first)
    ps.mode = PlotSim::Mode::Measuring;
    ps.modeSince = t;
    for (Machine& m : ps.machines) { m.crafts.clear(); m.euWindow = 0; m.winRecipe = m.recipe; m.winProgress = m.progress; } // (#1403: where it stands)
}
// While near, crafts and EU go into 30 s buckets: the last whole bucket and the current one (30-60 s) are what the plot
// really did near the player.
constexpr long long kNearBucketTicks = 30 * kTicksPerSecond;
void RotateNearBuckets(PlotSim& ps, long long t) {
    if (t - ps.bucketSince < kNearBucketTicks) return;
    for (Machine& m : ps.machines) {
        m.nearPrev.swap(m.nearCur); m.nearCur.clear(); m.nearEuPrev = m.nearEuCur; m.nearEuCur = 0;
        m.nearPrevRecipe = m.nearCurRecipe; m.nearPrevProgress = m.nearCurProgress; m.nearCurRecipe = m.recipe; m.nearCurProgress = m.progress; // (#1403)
    }
    ps.bucketSince = t;
    ps.bucketFull = true;
}
// (#1403) A cap from a window: recipe r's work in it, in ticks of the recipe - n completions, less the progress the first
// already had when the window began (r0, p0), plus the progress of the one still going - per kCapTicks, rounded down.
// Counting whole completions made one craft more a window when crafts are long (a 15 s craft, 2-4 in a 30-60 s window): a
// craft nearly done before the window began counted whole, and the summary made more than the full sim.
int CapOf(const Machine& m, int r, int n, int r0, int p0, long long window) {
    if (r < 0 || r >= (int)tables.recipes.size() || window <= 0) return 0;
    const long long R = std::max(1, TicksOf(m, tables.recipes[r])); // (#1427 L7a) overclocked, as its progress counts
    long long work = (long long)n * R + (m.recipe == r ? m.progress : 0) - (r0 == r ? p0 : 0);
    if (work < 0) work = 0;
    return (int)(work * kCapTicks / (R * window));
}
// The player (or a server's players) came near or went away. Leaving after 30 s or more near, each machine keeps the caps
// of its last 30-60 s (what it really did near the player: the 20-tick measuring step loses part of a step at each craft, and a
// window right after a start-up is low); measuring then may only raise them.
void SetNear(PlotSim& ps, bool near, long long t) {
    if (summaryLog) LOG_INFO("Factory", "summary: plot %u near %d at tick %lld (mode %d)\n", ps.plot, near ? 1 : 0, t, (int)ps.mode);
    ps.nearPlayer = near;
    if (near) {
        if (ps.mode == PlotSim::Mode::Summary) AdvanceSummary(ps, ps.lastAdvance, t); // its buffers to now, then it ticks
        ps.mode = PlotSim::Mode::Near; ps.modeSince = t;
        ps.bucketSince = t; ps.bucketFull = false;
        for (Machine& m : ps.machines) { m.nearCur.clear(); m.nearPrev.clear(); m.nearEuCur = m.nearEuPrev = 0; m.nearCurRecipe = m.recipe; m.nearCurProgress = m.progress; m.nearPrevRecipe = -1; m.nearPrevProgress = 0; }
        return;
    }
    if (ps.mode != PlotSim::Mode::Near) return;
    // (#1302) Loaded from a save in the summary sim and far before 30 s near: it goes on in the summary with its saved caps.
    // (#1763) A formed structure re-measures: a controller's saved caps are always rejected on load.
    const bool loaded = ps.loadedSummary;
    ps.loadedSummary = false;
    if (loaded && !ps.bucketFull && summaryOn && !ps.hasStructures) {
        for (Machine& m : ps.machines) { m.capPerWindow = m.nearCap; m.euCap = m.nearEuCap; }
        ps.mode = PlotSim::Mode::Summary;
        ps.lastAdvance = ps.modeSince = t;
        if (summaryLog) LOG_INFO("Factory", "summary: plot %u goes on in Summary from the save at tick %lld\n", ps.plot, t);
        return;
    }
    const long long window = ps.bucketFull ? kNearBucketTicks + (t - ps.bucketSince) : 0;
    for (Machine& m : ps.machines) {
        m.nearCap.clear(); m.nearEuCap = 0;
        if (!ps.bucketFull) continue; // (under 30 s near: measuring alone; else the last 30-60 s near)
        std::map<int, int> sum = m.nearPrev;
        for (const auto& [r, n] : m.nearCur) sum[r] += n;
        for (const auto& [r, n] : sum) m.nearCap[r] = CapOf(m, r, n, m.nearPrevRecipe, m.nearPrevProgress, window); // (#1403)
        m.nearEuCap = (m.nearEuPrev + m.nearEuCur) * kCapTicks / window;
    }
    BeginMeasuring(ps, t);
}
// After 60 s of measuring, a far plot enters Summary with each machine's caps: its crafts per kCapTicks of each recipe it
// ran (in the measuring window, or the minute before it left near if that was more), rounded down (no margin, decided:
// the oracle test holds the summary at or under the full sim).
void UpdateMode(PlotSim& ps, long long t) {
    if (!summaryOn || ps.mode != PlotSim::Mode::Measuring || t - ps.modeSince < kMeasureTicks) return;
    const long long window = t - ps.modeSince;
    for (Machine& m : ps.machines) {
        m.capPerWindow = m.nearCap;
        for (const auto& [recipe, n] : m.crafts) { int& c = m.capPerWindow[recipe]; c = std::max(c, CapOf(m, recipe, n, m.winRecipe, m.winProgress, window)); } // (#1403)
        m.euCap = std::max(m.nearEuCap, m.euWindow * kCapTicks / window);
        if (summaryLog && (!m.capPerWindow.empty() || m.euCap > 0)) {
            std::string caps;
            for (const auto& [r, c] : m.capPerWindow) caps += TextFormat(" r%d:%d(near %d, measured %d)", r, c, m.nearCap.count(r) ? m.nearCap.at(r) : 0, m.crafts.count(r) ? (int)((long long)m.crafts.at(r) * kCapTicks / window) : 0);
            LOG_INFO("Factory", "summary: plot %u part %d caps per %lld ticks:%s eu %lld (near %lld)\n", ps.plot, m.part, kCapTicks, caps.c_str(), m.euCap, m.nearEuCap);
        }
    }
    if (summaryLog) LOG_INFO("Factory", "summary: plot %u enters Summary at tick %lld after %lld ticks of measuring\n", ps.plot, t, window);
    ps.mode = PlotSim::Mode::Summary;
    ps.lastAdvance = t;
    ps.modeSince = t;
}
// The step plot i takes at tick t: 1 near, 20 once a second while measuring (staggered by plot), 0 in Summary (S1: a
// summary plot stands still; S2 advances it by rates).
int StepOf(const PlotSim& ps, size_t i, long long t) {
    if (ps.nearPlayer) return 1;
    if (summaryOn && ps.mode == PlotSim::Mode::Summary) return 0;
    return (t + (long long)i) % kTicksPerSecond == 0 ? kTicksPerSecond : 0;
}
thread_local PlotStats* gCount = nullptr;  // the plot ticking now on this thread (BurnFuel counts the fuel it takes into it; thread_local: plots may tick on several threads later, #997)
long long statSeconds = 0;    // seconds rolled since the reset (how much of each window is filled)
// (#1207) The last minute of factory ticks' times (sim thread), for the mean, p99 and worst and the phase split.
struct TickTimes { float total = 0, cmd = 0, tick = 0, view = 0; };
constexpr size_t kTickRing = 1200;
std::array<TickTimes, kTickRing> tickRing{};
size_t tickRingAt = 0;
std::atomic<bool> tickRingClear{ false }; // ResetTickStats: a timed window starts (the scene's own setup ticks leave the ring)

// Once a second: each count's second into the rings, minutes and 10 minutes as they complete.
void RollSeries(Series& s) {
    const int slot = (int)(statSeconds % kStatBuckets);
    s.sec[slot] = s.acc; s.minAcc += s.acc; s.total += s.acc; s.acc = 0;
    if ((statSeconds + 1) % 60 == 0) { s.min[(statSeconds / 60) % kStatBuckets] = s.minAcc; s.tenAcc += s.minAcc; s.minAcc = 0; }
    if ((statSeconds + 1) % 600 == 0) { s.ten[(statSeconds / 600) % kStatBuckets] = s.tenAcc; s.tenAcc = 0; }
}
void RollStats(PlotStats& st) {
    for (auto& [id, is] : st.items) { RollSeries(is.made); RollSeries(is.used); RollSeries(is.handIn); RollSeries(is.handOut); }
    for (auto& [k, s] : st.euMade) RollSeries(s);
    for (auto& [k, s] : st.euUsed) RollSeries(s);
    RollSeries(st.euDemand);
}

struct LayoutMsg {
    uint64_t body; uint32_t plot, version;
    std::vector<std::pair<int, PartType>> machines;      // part index, type
    std::vector<std::vector<Int3>> machineCells;
    std::vector<std::string> machineVariant;              // per machine: its one output item ("" any)
    std::vector<int> machineTier;                          // (#1427 L7a) per machine: its voltage tier (a tiered machine's variant)
    // (#2071) per machine: a drill's deposit (empty for the rest)
    struct Drill { bool drill = false; uint64_t deposit = 0; long long pool = 0; int grade = 100; Vector3 head{}; float spacing = 8.0f; };
    std::vector<Drill> machineDrill;
    std::vector<Int3> conveyors, cables;
    std::vector<ConduitRun> belts;                        // (#1735 PR 3) the plot's belt runs
    uint32_t refundTo = 0;                                // (#854) who removed machines in this change (their contents go to that player)
    std::vector<RotationPartMsg> rotation;                // (#1269) shafts, cogs, cranks and rotation machines
    // (#1429 PR 4) per machine its hatch kind (kHatch*; empty: none); and the formed structures: controller part, the machine
    // whose recipes it runs, its parallel, its voltage tier, its hatches' parts
    std::vector<uint8_t> machineHatch;
    std::vector<uint8_t> machineOrient; // per machine: its part's orient (facing for its ports)
    std::vector<uint8_t> machineStep;                     // (#5043) per machine (may be shorter: 0): an anvil's placed step (0 bronze, 1 steel, 2 tungsten steel)
    std::vector<std::string> machinePlacer; // (#3361) per machine: placing player's uuid
    struct Structure { int controller = -1; PartType machine = PartType::Count; int parallel = 1, tier = -1; std::vector<int> hatches; };
    std::vector<Structure> structures;
    std::vector<Int3> pipes;    // (#5966) the plot's pipe cells
    std::vector<Int3> steamBar; // (#5966) cells of water parts that are no machines (outlets, hand pumps): a pipe touching one carries no steam
};
struct ItemMsg { int kind; uint64_t body; uint32_t plot; int part; int item; int count; int amount = 0; uint32_t to = 0; int centi = 0; std::string data; int64_t fresh = -1; }; // (#1446 2b) data: one item's record (kinds 0, 9: count 1) // (#1102) centi: a fraction (hundredths) more, for a chest // (#3802) fresh: ticks the sending stack carries; -1 = untracked // amount: kind 8, how many (0 = all); kind 9, the slot // 0 insert, 1 extract, 2 seed, 3 take (one item from a chest), 4 take slot (item = slot, count: 0 input, 1 output, 2 fuel), 5 drain outputs, 6 insert into the fuel slot, 7 water (count = litres), 8 slot to the cursor, 9 insert into one chest slot (#862)

std::mutex simMutex;                          // state (sim thread holds it for a tick)
std::vector<PlotSim> plots;
std::map<std::tuple<uint64_t, uint32_t, int>, std::vector<std::string>> pendingStates; // from a load
// (#3839 C1b) Machine state carried between plots, keyed by destination (body, plot, part);
// touched only on the sim thread, never in a plot tick.
std::map<std::tuple<uint64_t, uint32_t, int>, Machine> pendingMoved;
std::map<std::tuple<uint64_t, uint32_t, int>, StorageDrive> pendingDriveMoved; // a carried drive's contents, parked by destination until its layout arrives
// (#2071) What is left of each deposit a drill has touched, by (body, Deposits_Id): seeded with its pool by its first drill
// (or a save), then drawn by the drills' grants (GrantDeposits). Sim thread (under simMutex).
std::map<std::pair<uint64_t, uint64_t>, long long> depositLeft;
// (#3794) One ley stock per body, host-fed anchor counts (unsaved): sim thread only.
struct LeyBody { uint32_t mana = 0, anchors = 0; };
std::map<uint64_t, LeyBody> leyBodies;
MachineStatus DrillBlocked(uint64_t body, const Machine& m); // (below)
std::map<std::tuple<uint64_t, uint32_t, int>, std::vector<std::string>> pendingBelts;  // (#1735 PR 3) from a load: by belt run id, "item gap ..."
std::map<std::tuple<uint64_t, uint32_t, int>, std::vector<std::string>> pendingTubes;  // (#1695) by tube run id: "rr srcRR", then "item gap dest ..."
std::map<std::tuple<uint64_t,uint32_t,int>, std::vector<std::string>> pendingDrives; // from a load: "s" lines, name/count pairs by drive part
// (#1735 PR 4) MP belt sync, under viewMutex: the plots clients watch (their steps recorded), each one's recent steps, and
// snapshots asked for (empty until the sim thread fills one at a step boundary).
std::set<std::pair<uint64_t, uint32_t>> beltWatch;
std::map<std::pair<uint64_t, uint32_t>, BeltSyncRing> beltRings;
std::map<std::pair<uint64_t, uint32_t>, std::optional<BeltSyncSnapshot>> beltSnaps;
uint32_t beltEpochNext = 1; // sim thread: epochs unique across plots coming and going

std::mutex queueMutex;                        // main thread -> sim
std::vector<LayoutMsg> layoutQueue;
std::vector<ItemMsg> itemQueue;
std::vector<std::pair<uint64_t, std::pair<uint32_t, bool>>> nearQueue;
struct MoveMsg { uint64_t fromBody; uint32_t fromPlot; uint64_t toBody; uint32_t toPlot; };
std::vector<MoveMsg> moveQueue;               // plots that changed body / id (rocket launch, landing)
struct MoveMachinesMsg { uint64_t fromBody; uint32_t fromPlot; uint64_t toBody; uint32_t toPlot; std::vector<int> parts; std::vector<int> toParts = {}; size_t layoutsBefore = 0; }; // (#5426) toParts: the indices they arrive under (empty: the same). (#5485) layoutsBefore: queued layouts that predate the move
std::vector<MoveMachinesMsg> moveMachinesQueue; // (#3839 C1b) carried machines
std::vector<std::pair<uint64_t, uint32_t>> dropPlotQueue; // (#3839) landed moving plots, applied after the machine moves
bool resetRequested = false;
// (#1271 L6b) machine recipes the research has not unlocked (by output item): queued from the main thread, applied at the
// command phase (lockedSim is read by the plots' ticks, never written while they run)
std::vector<int> lockedQueue; bool lockedQueued = false;
std::unordered_set<int> lockedSim;
bool RecipeLocked(const Recipe& r) { if (lockedSim.empty()) return false; for (const Stack& s : r.out) if (lockedSim.count(s.item)) return true; return false; }
// (#6043) Research unlocked these outputs: an idle machine of a kind that makes one looks again (#1214). A far plot with
// such a machine measures again: the summary sim runs only the recipes it has measured. A busy one does not count (a
// measurement while it is momentarily blocked would cap it at 0); between crafts it has no recipe but is still Working.
void WakeUnlocked(const std::unordered_set<int>& freed, long long t) {
    if (freed.empty()) return;
    std::array<bool, 256> makes{};
    for (const Recipe& r : tables.recipes) for (const Stack& s : r.out) if (freed.count(s.item)) makes[(int)r.machine] = true;
    for (PlotSim& ps : plots) {
        bool any = false;
        for (Machine& m : ps.machines) {
            const bool mb = m.type == PartType::MbController;
            const bool idle = m.status != MachineStatus::Working && (mb ? m.jobs.empty() : m.recipe < 0 && m.disSlot < 0);
            if (idle && makes[(int)(mb ? m.mbMachine : m.type)]) { m.asleep = false; any = true; }
        }
        if (any && !ps.nearPlayer) BeginMeasuring(ps, t);
    }
}
struct ItemOut { int item = 0, count = 0; uint32_t to = 0; int centi = 0; std::string data; int64_t fresh = -1; bool circle = false; }; // (#5327) circle: a remote player's hand-take of a transmutation circle's output // (#1446 2b) data: one item's record (count 1) // (#1102) centi: a fraction more (from a chest) // (#332) to: the player it goes to (0: this game's own inventory) // (#3802) fresh: ticks the stack carries; -1 = untracked
std::vector<ItemOut> results;     // sim -> main: (item, count) back to the inventory
std::vector<ItemOut> cursorResults; // sim -> main: (item, count) onto the cursor (#192)
struct MadeOut { uint64_t body = 0; uint32_t plot = 0; int item = 0, count = 0; };
std::vector<std::pair<uint32_t, int>> cookedResults; // (#3361) sim -> main: (who, food made), for gFactoryCooked
std::mutex cookSpeedMutex;
std::map<uint32_t, int> cookSpeeds; // (#3361) player -> percent (cookSpeedMutex)
std::vector<MadeOut> madeResults; // (#1728) sim -> main: recipes machines finished, in plot order (a hand-over to gFactoryMade by Sync)
void (*cursorSink)(const std::string&, int, float, const std::string&, int64_t) = nullptr; // (#1446) data: one item's record // (#3802) fresh: ticks the stack carries, -1 = untracked
void (*spillSink)(const std::string&, double, float, int64_t) = nullptr; // (#6951) plain leftover from a `back` addAmount
std::vector<ItemOut> refunds;     // sim thread: contents of removed machines (to results)

std::mutex viewMutex;                         // snapshot for the HUD
std::tuple<uint64_t, uint32_t, int> watchKey{ 0, 0, -1 };
MachineView watchView;
std::tuple<uint64_t, uint32_t, int, int, int> cableKey{ 0, 0, 0, 0, 0 }; // body, plot, cell (#570)
CableView cableView;
std::map<std::tuple<uint64_t, uint32_t, int>, std::vector<std::pair<int, int>>> chestView; // chests of plots near the player: (item, count)
std::map<std::tuple<uint64_t, uint32_t, int>, int> pumpView;     // water pumps (every plot): water units in their outputs
// (#6371) a pump's queued drains, not yet in pumpView and pumpHeldView
struct PumpQueued { int units = 0, held = 0, messages = 0; };
std::map<std::tuple<uint64_t, uint32_t, int>, PumpQueued> pumpPending; // (viewMutex)
std::map<std::tuple<uint64_t, uint32_t, int>, int> pumpHeldView;       // (#6371) pumps with a remainder (viewMutex)
int64_t pumpHeldRemoved = 0; // (#6371) sim thread writes under viewMutex
std::map<std::tuple<uint64_t, uint32_t, int>, int> tankView;     // boilers (every plot): litres of room in their tanks (#229 review)
std::map<std::tuple<uint64_t, uint32_t, int>, int> tankPending;  // litres sent by AddWater but not yet in a tank (viewMutex)
// A 64-bit mix of (body, plot, part) (#180: the old XOR of shifted fields collided easily).
inline uint64_t WorkingKey(uint64_t body, uint32_t plot, int part) {
    auto mix = [](uint64_t x) { x += 0x9e3779b97f4a7c15ull; x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull; x = (x ^ (x >> 27)) * 0x94d049bb133111ebull; return x ^ (x >> 31); };
    return mix(mix(body) ^ (((uint64_t)plot << 32) | (uint32_t)part));
}
bool viewsRebuild = false; // (#1207) a moved plot: rebuild the near-plot views from scratch
std::unordered_set<uint64_t> workingView;                          // machines working on near plots (viewMutex)
std::map<std::tuple<uint64_t, uint32_t, int>, int> anvilView;     // (#1613) the workpiece on each anvil of a near plot (item; viewMutex)
std::map<std::tuple<uint64_t, uint32_t, int>, std::pair<Factory::ForgeHeights, int>> anvilGridView; // (#5123) the forge grid and heat of each near anvil with a session (viewMutex)
std::map<std::pair<uint64_t, uint32_t>, std::vector<int>> workingByPlot; // (#332) the same, by plot
std::map<std::pair<uint64_t, uint32_t>, std::vector<int>> stalledByPlot; // (#1243) machines stopped for a reason (no power, output full, no fuel, no water) on near plots (viewMutex)
std::map<std::pair<uint64_t, uint32_t>, std::vector<int>> unpoweredByPlot; // (#2773) those of them stopped for no power (viewMutex)
std::map<uint64_t, int> workRateByPart; // (#1356) slowed working machines of near plots: WorkingKey -> percent (viewMutex); absent: full speed
// (#1269) every rotation part of the plots near the player, as of the last tick (viewMutex): models, gauges, tooltips
struct RotPub { int part = -1; int64_t milli = 0; Rotation::Status status = Rotation::Status::Stopped; Rotation::NetResult net; };
std::map<std::pair<uint64_t, uint32_t>, std::vector<RotPub>> rotView;
// (#2053) every belt item of the plots near the player, as of the last tick (viewMutex): drawing
std::map<std::pair<uint64_t, uint32_t>, Factory::BeltPlotView> beltView;
std::vector<Factory::MachineKey> watchMany;                        // (#332) a server's open machines (viewMutex)
std::map<Factory::MachineKey, MachineView> watchManyViews;
std::vector<Vector3> nearPoints;                                    // (#332) main thread: a server's players
bool cameraNear = true;                                              // (#1302) main thread: the camera makes plots near (not on a dedicated server)
namespace { // (#1613 slice 4) a joined client's copy of the host's forge session (the one anvil it watches)
std::mutex remoteForgeMutex;
std::map<std::tuple<uint64_t, uint32_t, int>, Factory::ForgeSessionView> remoteForge;
}
bool remoteMode = false;                                            // (#332) a client: views from the server
std::map<Factory::MachineKey, MachineView> remoteViews;
std::unordered_set<uint64_t> remoteWorking;
std::map<std::pair<uint64_t, uint32_t>, std::vector<int>> remoteWorkingByPlot;
std::map<std::pair<uint64_t, uint32_t>, std::vector<std::pair<int, std::string>>> remoteAnvilsByPlot; // (#3913) a plot's anvil workpieces as the host sent them (viewMutex)
std::map<std::pair<uint64_t, uint32_t>, std::vector<int>> remoteStalledByPlot, remoteUnpoweredByPlot; // (#3914) a plot's stalled and unpowered parts as the host sent them (viewMutex)
std::map<std::pair<uint64_t, uint32_t>, std::vector<std::pair<int, float>>> remoteSpeedsByPlot; // (#1311) the host's turning parts (viewMutex)
std::map<std::pair<uint64_t, uint32_t>, std::vector<uint8_t>> remoteWorkRatesByPlot; // (#4211) working parts' rate percents, parallel to remoteWorkingByPlot (viewMutex)
FactoryStats stats;
// (#5118) What StatsView reads: copied by the sim thread at each 1 s RollStats (and a reset), then only swapped and shared
// under viewMutex, so a reader never waits for a tick. Never changed once published.
struct StatsSnap {
    struct Plot {
        uint64_t body = 0;
        uint32_t plot = 0;
        bool summary = false;
        PlotStats stats;
        std::map<int, StatKind> kinds; // machines now, by kind: type, count and now[] only
        long long batteryEnergy = 0, batteryCapacity = 0;
    };
    long long seconds = 0, tick = 0;
    std::vector<Plot> plots;
};
std::shared_ptr<const StatsSnap> statsSnap; // (viewMutex) null until the first roll

std::thread simThread;
std::atomic<bool> running{ false };
std::atomic<long long> tickCount{ 0 };
std::atomic<int> simSpeed{ 1 };
std::condition_variable tickCv;
std::mutex tickCvMutex;
// The sim clock (#315): the main thread grants ticks from its simulation steps (Factory::Advance) and WaitTicks; the
// thread runs one per credit, so the factory pauses with the game and keeps its pace at any frame rate.
std::atomic<long long> tickCredit{ 0 };
std::condition_variable creditCv;
std::mutex creditMutex;
double creditAccum = 0.0; // main thread: fractional ticks owed
// (#1015) Lockstep (RAYLIBGAME_FACTORY_LOCKSTEP, set by scenarios that hash state): Advance waits until the ticks it
// granted have run, uncapped, so every tick falls in a known frame and a command sent in a frame lands on the same tick in
// every run. Off, the thread takes its credit whenever it gets to it, which is fine for play but not for a golden hash.
std::atomic<long long> ticksTaken{ 0 }; // credits the sim thread has taken (a tick started); tickCount counts them done
bool Lockstep() { static const bool on = EnvFlag("RAYLIBGAME_FACTORY_LOCKSTEP"); return on; }
void GrantTicks(long long n, long long cap) {
    {
        std::lock_guard<std::mutex> lk(creditMutex);
        long long c = tickCredit.load() + n;
        if (cap > 0 && c > cap) c = std::max(tickCredit.load(), cap); // don't race to catch up after a stall (never drops WaitTicks credit)
        tickCredit = c;
    }
    creditCv.notify_all();
}

// (#4864) main thread: the layout each (body, plot) was last sent with - its version, and (#1429 PR 4) a hash of its formed
// list. One integer-keyed entry, one lookup per plot per frame: no key string is built (Factory::Sync ran this per plot, per frame).
struct SentLedger {
    struct Key { uint64_t body; uint32_t plot; bool operator==(const Key& o) const { return body == o.body && plot == o.plot; } };
    struct KeyHash { size_t operator()(const Key& k) const { return (size_t)((k.body ^ ((uint64_t)k.plot * 0x9E3779B97F4A7C15ull)) * 0xFF51AFD7ED558CCDull >> 17); } };
    struct Sent { uint32_t version; uint64_t formed; };
    std::unordered_map<Key, Sent, KeyHash> map;
    bool NeedsSend(uint64_t body, uint32_t plot, uint32_t version, uint64_t formed) {
        auto it = map.find({ body, plot });
        return it == map.end() || it->second.version != version || it->second.formed != formed;
    }
    void Record(uint64_t body, uint32_t plot, uint32_t version, uint64_t formed) { map[{ body, plot }] = { version, formed }; }
    void clear() { map.clear(); }
};
SentLedger sentLedger;

// (#1207) FindPlot through a hash of (body, plot) -> index, rebuilt when the plot list changes (a new plot, a reset, a
// moved plot: plotIndexDirty); every hit is checked against the plot itself. Sim thread (and callers under simMutex).
std::unordered_map<uint64_t, size_t> plotIndex;
bool plotIndexDirty = true;
void ForgetCacheCharges(uint64_t body, uint32_t plot); // (#2072, with TickPlot)
uint64_t PlotHash(uint64_t body, uint32_t plot) { return body * 0x9E3779B97F4A7C15ull ^ (uint64_t)plot; }
PlotSim* FindPlot(uint64_t body, uint32_t plot) {
    if (plotIndexDirty) {
        plotIndex.clear();
        for (size_t i = 0; i < plots.size(); ++i) plotIndex[PlotHash(plots[i].body, plots[i].plot)] = i;
        plotIndexDirty = false;
    }
    auto it = plotIndex.find(PlotHash(body, plot));
    if (it != plotIndex.end() && it->second < plots.size() && plots[it->second].body == body && plots[it->second].plot == plot) return &plots[it->second];
    for (auto& p : plots) if (p.body == body && p.plot == plot) return &p; // (a hash collision: never in practice)
    return nullptr;
}

// Adds items to a stack array; returns the count that did not fit.
int AddItems(Stack* s, int n, int item, int count, int64_t fresh = -1) { // (#3802) fresh: ticks the sending stack carries, -1 = untracked
    const int cap = tables.cap(item);
    for (int i = 0; i < n && count > 0; ++i)
        if (s[i].item == item && Plain(s[i]) && s[i].count < cap) { const int k = std::min(count, cap - s[i].count); // (#3802) a merge averages freshness by amount, never takes the younger stack's (before count grows)
            const int64_t had = s[i].count; s[i].count += k; count -= k;
            if (fresh >= 0) s[i].freshLeft = s[i].freshLeft < 0 ? fresh : (s[i].freshLeft * had + fresh * k) / (had + k); }
    for (int i = 0; i < n && count > 0; ++i)
        if (Empty(s[i])) { s[i] = Stack{}; s[i].item = item; const int k = std::min(count, cap); s[i].count = k; count -= k;
            if (fresh >= 0) s[i].freshLeft = fresh; }
    return count;
}
// (#1102) A fraction of an item (hundredths, 0-99) into these slots: onto a stack of it with room (100 hundredths make one
// more), else an empty slot. Returns the hundredths that did not fit.
int AddCenti(Stack* s, int n, int item, int centi, int64_t fresh = -1) {
    if (centi <= 0) return 0;
    const int cap = tables.cap(item);
    for (int i = 0; i < n; ++i)
        if (s[i].item == item && Plain(s[i]) && !Empty(s[i]) && s[i].count < cap) {
            const int64_t oldCenti = (int64_t)s[i].count * 100 + s[i].centi;
            s[i].centi += centi;
            if (s[i].centi >= 100) { s[i].centi -= 100; ++s[i].count; }
            if (fresh >= 0) s[i].freshLeft = s[i].freshLeft < 0 || oldCenti == 0 ? fresh : (s[i].freshLeft * oldCenti + fresh * centi) / (oldCenti + centi);
            return 0;
        }
    for (int i = 0; i < n; ++i)
        if (Empty(s[i])) { s[i] = Stack{}; s[i].item = item; s[i].centi = centi; if (fresh >= 0) s[i].freshLeft = fresh; return 0; }
    return centi;
}
bool RoomFor(const Stack* s, int n, int item) { for (int i = 0; i < n; ++i) if (Empty(s[i]) || (s[i].item == item && Plain(s[i]) && s[i].count < tables.cap(item))) return true; return false; }
int CountItems(const Stack* s, int n, int item) { int c = 0; for (int i = 0; i < n; ++i) if (s[i].item == item && Plain(s[i])) c += s[i].count; return c; }
void TakeItems(Stack* s, int n, int item, int count) {
    for (int i = 0; i < n && count > 0; ++i)
        if (s[i].item == item && Plain(s[i])) { const int k = std::min(count, s[i].count); s[i].count -= k; count -= k; if (Empty(s[i])) s[i] = Stack{}; } // (#1102: a fraction keeps its item)
}
int InSlots(const Machine& m) { return m.type == PartType::Chest ? kChestSlots : kSlots; }

bool IsFuel(const MachineDef& def, int item) { for (int f : def.fuels) if (f == item) return true; return false; }
bool RecipeWants(PartType type, int item) {
    const std::vector<uint8_t>& w = wantsOf[(int)type]; // (#1207)
    return item >= 0 && item < (int)w.size() && w[item];
}
// (#2072) The same for one machine: its base recipes, or the alternate chosen for it.
bool RecipeWants(const Machine& m, int item) {
    if (RecipeWants(m.type, item)) return true;
    if (m.alt < 0 || m.alt >= (int)altWants.size()) return false;
    const std::vector<uint8_t>& w = altWants[m.alt];
    return item >= 0 && item < (int)w.size() && w[item];
}
bool HasFuelSlot(PartType type) { return !Def(type).fuels.empty(); }
int WaterBucketItem() { static const int id = tables.item("water_bucket"); return id; }
int BucketItem() { static const int id = tables.item("bucket"); return id; }

// (#1219) A unit an anvil repairs some composed copy with: any stone, or a part material's ingot (bronze_ingot, iron_ingot...).
bool IsRepairMaterial(int item) {
    if (item < 0) return false;
    const std::string n = tables.name(item);
    if (ItemMatches("any_stone", n)) return true;
    const size_t at = n.rfind("_ingot");
    return at != std::string::npos && at + 6 == n.size() && Composed_Material(n.substr(0, at)) != nullptr;
}
bool Accepts(PartType type, int item) {
    if (tables.fluid(item)) return false; // (#1254) fluid moves only through pipes and phials (MoveFluids), never as items
    if (Def(type).power == Power::Storage) return true;
    if (Def(type).waterPerTick > 0 && item == WaterBucketItem()) return true;
    if (type == PartType::Anvil && IsRepairMaterial(item)) return true; // (#1219) a unit to repair a composed copy with
    return IsFuel(Def(type), item) || RecipeWants(type, item);
}
bool Accepts(const Machine& m, int item) { return Accepts(m.type, item) || (!tables.fluid(item) && RecipeWants(m, item)); } // (#2072)
// (#1427 L7c) An assembler set to disassemble takes what it can take apart (`disassemblable`), and nothing else.
bool Disassembles(int item) { return item >= 0 && item < (int)disassemblable.size() && disassemblable[item] && !tables.fluid(item); }
bool AcceptsIn(const Machine& m, int item) {
    if (m.type == PartType::MbHatch) return m.hatch == kHatchItemIn && item >= 0 && !tables.fluid(item); // (#1429 PR 4) anything a structure might use
    if (m.type == PartType::MbController) return false;
    return m.mode == 1 && m.type == PartType::LvAssembler ? Disassembles(item) : Accepts(m, item); // (Accepts(m, ...): #2072, the chosen alternate's inputs too)
}

// (#2260) A large boiler: a formed structure running the boiler (its `parallel` = how many boilers in one). It heats up over
// twice a boiler's time (GUESS: the user tunes it).
constexpr int kMbBoilerHeatMax = 2 * kHeatMax;
bool MbBoiler(const Machine& m) { return m.type == PartType::MbController && m.mbFormed && Def(m.mbMachine).waterPerTick > 0; }
// The litres of water a machine holds (0: none): a boiler's tank, a fluid input hatch's (one boiler's), a large boiler's
// (one per boiler in it).
int WaterTankOf(const Machine& m) {
    if (Def(m.type).waterPerTick > 0) return kWaterTank;
    if (m.type == PartType::MbHatch && m.hatch == kHatchFluidIn) return kWaterTank;
    if (MbBoiler(m)) return kWaterTank * m.mbParallel;
    return 0;
}

// Puts items into a machine: water buckets empty into a boiler's tank (the empty bucket comes back), fuel that no
// recipe of the machine wants goes to its fuel slot, the rest to its inputs (toFuel: the fuel slot whatever, e.g. logs
// for a kiln that also takes them as an input). Returns how many did not fit; `buckets` counts empties given back.
int InsertInto(Machine& m, int item, int count, bool toFuel, int& buckets, int64_t fresh = -1) { // (#3802) fresh: ticks the sending stack carries, -1 = untracked
    const MachineDef& def = Def(m.type);
    buckets = 0;
    if ((def.waterPerTick > 0 || m.hatch == kHatchFluidIn) && item == WaterBucketItem()) { // (#2260) a fluid input hatch too
        while (count > 0 && m.water + kBucketLitres <= WaterTankOf(m)) { m.water += kBucketLitres; --count; ++buckets; }
        return count;
    }
    // Fuel goes to the fuel slot. An item that is also a recipe input (logs in a campfire, which chars them) lights an
    // empty fuel slot first and goes to the inputs after that, unless toFuel (Shift+click) asks for the fuel slot.
    const bool dual = RecipeWants(m, item);
    if (HasFuelSlot(m.type) && IsFuel(def, item) && (toFuel || !dual || m.fuel.count == 0)) {
        int k = 0;
        if (m.fuel.count == 0 || m.fuel.item == item) { // one kind of fuel at a time
            k = std::min(count, tables.cap(item) - m.fuel.count);
            if (k > 0) { m.fuel.item = item; m.fuel.count += k; }
        }
        count -= k;
        if (count <= 0 || toFuel || !dual) return count;
    }
    if (toFuel || !AcceptsIn(m, item)) return count;
    const int left = AddItems(m.in.data(), InSlots(m), item, count, fresh);
    if (left < count && m.fire == kFireOut) m.fire = kFireAuto; // (#1103) something to cook: a put-out campfire lights by itself again
    return left;
}

// Burns up to maxTicks of fuel (taking new fuel items from the fuel slot as needed); returns the
// ticks actually burnt. m.energy holds the ticks left on the current item.
// (#3361) Cooking: a recipe that makes food, the ingredients of such recipes in a machine's inputs, a new cook's start.
bool MakesFood(const Recipe& r) { return !r.out.empty() && gFoodShelfDays && gFoodShelfDays(tables.name(r.out[0].item)) > 0; }
int CookableCount(const Machine& m) {
    int n = 0;
    for (int i = 0; i < InSlots(m); ++i) {
        if (m.in[i].count <= 0) continue;
        bool food = false;
        for (const Recipe& r : tables.recipes)
            if (r.machine == m.type && MakesFood(r))
                for (const Stack& s : r.in) food |= s.item == m.in[i].item;
        if (food) n += m.in[i].count;
    }
    return n;
}
void StartCook(Machine& m, uint32_t who) {
    m.cook = who; m.cookAcc = 0;
    std::lock_guard<std::mutex> l(cookSpeedMutex);
    auto it = cookSpeeds.find(who);
    m.cookPct = it == cookSpeeds.end() ? 100 : it->second;
}

int BurnFuel(Machine& m, const MachineDef& def, int maxTicks) {
    int burnt = 0;
    while (burnt < maxTicks) {
        if (m.energy <= 0) {
            if (m.fuel.count <= 0 || !IsFuel(def, m.fuel.item)) break;
            const int f = m.fuel.item;
            if (--m.fuel.count == 0) m.fuel.item = -1;
            m.dirty = true; // (#1214) room in its fuel slot: its conveyor network may move more
            if (gCount) gCount->items[f].used.add(1); // (#1199) fuel burnt is used
            auto it = fuelTicks.find(f);
            m.energy = it != fuelTicks.end() ? it->second : 200;
        }
        const int k = std::min(maxTicks - burnt, m.energy);
        m.energy -= k;
        burnt += k;
    }
    return burnt;
}

// A generator's step (#229): it burns only for the EU wanted of it (needEU over these dt ticks: its network's
// consumers and battery room), not every tick whatever the load. A boiler also needs water (litres per tick of
// burning) and heats up: from cold it burns flat out until hot (with or without a cable), making steam in proportion
// to its heat; hot with nothing to power it banks the fire (one tick in eight keeps the heat). Without fuel or water
// it cools. Returns the EU made. (#1205) A fuel generator keeps the EU of a burnt tick that nothing drew (m.fuelEU, at most
// one tick's output) and serves the next demand from it first: fuel burns in proportion to the EU drawn (a whole tick per
// tick under a 4 EU/t load wasted 88% of it).
// (#2260) A large boiler is `boilers` boilers in one (their steam, water and fuel a tick) that heats up over heatMax ticks.
long long GeneratorStep(Machine& m, const MachineDef& def, int dt, long long needEU, int boilers = 1, int heatMax = kHeatMax) {
    const bool steam = def.waterPerTick > 0;
    const int euOut = def.euOut * boilers, waterPerTick = def.waterPerTick * boilers;
    long long fromBuffer = 0;
    if (!steam) { fromBuffer = std::min<long long>(std::max(0, m.fuelEU), std::max(0LL, needEU)); m.fuelEU -= (int)fromBuffer; needEU -= fromBuffer; }
    int want;
    if (steam && m.heat < heatMax) want = dt;                                              // warming up
    else want = needEU > 0 ? (int)std::min<long long>(dt, (needEU + euOut - 1) / std::max(1, euOut)) : 0;
    bool banked = false;
    if (steam && want == 0) { m.progress += dt; want = m.progress / 8; m.progress %= 8; banked = true; }
    if (steam) want = std::min(want, m.water / waterPerTick);
    int burnt;
    if (boilers == 1) burnt = BurnFuel(m, def, want);
    else { // `boilers` ticks of fuel a tick; a part tick's fuel stays in the fire
        const int units = BurnFuel(m, def, want * boilers);
        burnt = units / boilers;
        if (burnt > 0 || m.fuel.count > 0) m.energy += units % boilers; // (out of fuel short of a whole tick: the fire goes out)
    }
    long long eu = 0;
    if (steam) {
        m.water -= burnt * waterPerTick;
        if (!banked) eu = (long long)burnt * euOut * std::min(m.heat + burnt, heatMax) / heatMax;
        m.heat = std::min(heatMax, m.heat + burnt);
    } else {
        const long long made = (long long)burnt * def.euOut;
        const long long drawn = std::min(made, std::max(0LL, needEU));
        m.fuelEU = (int)std::min<long long>(def.euOut, m.fuelEU + (made - drawn)); // (#1205) what was not drawn waits for the next demand
        eu = fromBuffer + drawn;
    }
    const bool noWater = steam && m.water < waterPerTick;
    const bool noFuel = m.energy <= 0 && m.fuel.count <= 0;
    if (steam && (noWater || noFuel)) m.heat = std::max(0, m.heat - dt);             // the fire is out: it cools
    m.status = noWater ? MachineStatus::NoWater : (noFuel && eu == 0) ? MachineStatus::NoFuel
             : eu > 0 || (steam && burnt > 0 && !banked) ? MachineStatus::Working : MachineStatus::NoLoad;
    return eu;
}

// (#5966) A machine that puts water or another fluid on the pipes it touches: steam never mixes with it.
static bool BarsSteam(const Machine& m) {
    return IsWaterPump(m.type) || m.type == PartType::Distillery || m.type == PartType::EssenceTank || m.type == PartType::Cauldron
        || m.type == PartType::ManaMixer || m.type == PartType::InfusionCoil || (m.type == PartType::MbHatch && m.hatch == kHatchFluidIn);
}

// (#5966) The pipe sets and the boilers each draws from (ps.steamBoilerAt must be filled).
static void BuildSteamNets(PlotSim& ps, const LayoutMsg& L) {
    ps.steamNets.clear();
    ps.steamNetAt.clear();
    ps.steamUsers.clear();
    if (L.pipes.empty() || ps.steamBoilerAt.empty()) return;
    std::vector<CInt3> cells;
    std::unordered_map<int64_t, Int3> cellOf;
    for (const Int3& c : L.pipes) {
        cells.push_back({ c.x, c.y, c.z });
        cellOf[PipeTankNet_CellKey({ c.x, c.y, c.z })] = c;
    }
    std::unordered_set<Int3> bars(L.steamBar.begin(), L.steamBar.end());
    for (const Machine& m : ps.machines)
        if (BarsSteam(m)) bars.insert(m.cells.begin(), m.cells.end());
    const Int3 dirs[6] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    for (const PipeTankNetwork& net : PipeTankNet_BuildCells(cells)) {
        std::set<int> boilers;
        bool barred = false;
        for (int64_t key : net.runIds) {
            const Int3 c = cellOf[key];
            ps.steamNetAt[c] = (int)ps.steamNets.size();
            for (const Int3& d : dirs) {
                const Int3 n = { c.x + d.x, c.y + d.y, c.z + d.z };
                barred |= bars.count(n) > 0;
                const auto b = ps.steamBoilerAt.find(n);
                if (b != ps.steamBoilerAt.end()) boilers.insert(b->second);
            }
        }
        if (barred) boilers.clear();
        ps.steamNets.emplace_back(boilers.begin(), boilers.end());
    }
}

// (#5966) The steam net a consumer on `cells` draws from, -1 for none. A boiler or steam hatch right against it is a pipe of
// length zero (the lowest-numbered boiler, as for an engine); else the lowest-numbered touching pipe set that has a boiler.
int SteamNetFor(PlotSim& ps, const std::vector<Int3>& cells) {
    const Int3 dirs[6] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    int direct = -1, net = -1;
    for (const Int3& c : cells)
        for (const Int3& d : dirs) {
            const Int3 n = { c.x + d.x, c.y + d.y, c.z + d.z };
            const auto b = ps.steamBoilerAt.find(n);
            if (b != ps.steamBoilerAt.end() && (direct < 0 || b->second < direct)) direct = b->second;
            const auto p = ps.steamNetAt.find(n);
            if (p != ps.steamNetAt.end() && !ps.steamNets[p->second].empty() && (net < 0 || p->second < net)) net = p->second;
        }
    if (direct < 0) return net;
    ps.steamNets.push_back({ direct });
    return (int)ps.steamNets.size() - 1;
}

// (#4876) timers only: the last ApplyLayout's time by part, ms. "cells" to "adjacent" are inside BuildNets or PatchNets.
enum ApplyPhase { kApSame, kApMachines, kApGone, kApCells, kApFlood, kApPorts, kApGraphs, kApAssemble, kApAdjacent, kApBelts, kApTubes, kApRotation, kApKeep, kApPhases };
constexpr const char* kApplyNames[kApPhases] = { "same", "machines", "gone", "cells", "flood", "ports", "graphs", "assemble", "adjacent", "belts", "tubes", "rotation", "keep" };
std::array<float, kApPhases> applyMs{};

// Each cable network's cells and ports (in net order) to its graph, and those into the plot's graph.
static void AssembleCableGraphs(PlotSim& ps, std::vector<CableNetGraph>& nets, const std::vector<std::vector<int>>& portMachine) {
    Lap lap;
    // A network with the same cells and ports as at the last layout keeps its graph; any other is built from nothing.
    std::map<Int3, CableNetGraph, RegionKeyLess> kept;
    for (size_t k = 0; k < nets.size(); ++k) {
        CableNetGraph& net = nets[k];
        if (net.cells.empty()) continue; // (a battery and its cache, no cable)
        const Int3 first = net.cells.front();
        const auto old = ps.cableGraphs.find(first);
        if (old != ps.cableGraphs.end() && old->second.cells == net.cells && old->second.ports == net.ports) {
            net.graph = std::move(old->second.graph);
            ++Factory_LayoutStats().netGraphsReused;
        } else {
            net.graph = CableGraph(net.cells, net.ports);
            ++Factory_LayoutStats().netGraphsBuilt;
        }
        lap(applyMs[kApGraphs]);
        const int base = (int)ps.powerGraph.nodes.size();
        ps.powerGraph.nodes.insert(ps.powerGraph.nodes.end(), net.graph.nodes.begin(), net.graph.nodes.end());
        for (ConduitEdge e : net.graph.edges) { e.a += base; e.b += base; ps.powerGraph.edges.push_back(e); }
        for (size_t i = 0; i < net.ports.size(); ++i) {
            const int n = net.graph.portNode[i];
            if (n < 0) continue;
            std::vector<int>& pn = ps.machines[portMachine[k][i]].powerNodes;
            if (std::find(pn.begin(), pn.end(), base + n) == pn.end()) pn.push_back(base + n);
        }
        kept.emplace(first, std::move(net));
        lap(applyMs[kApAssemble]);
    }
    ps.cableGraphs = std::move(kept);
    // A machine touching the cables at several places passes power inside itself.
    for (const Machine& m : ps.machines)
        for (size_t k = 1; k < m.powerNodes.size(); ++k) {
            ConduitEdge e; e.a = m.powerNodes[0]; e.b = m.powerNodes[k]; e.runId = 0; e.capacity = 1LL << 40; e.length = 0;
            ps.powerGraph.edges.push_back(e);
        }
    Conduit_IndexNetworks(ps.powerGraph); // (#5439) with the inside-machine edges
    lap(applyMs[kApAssemble]);
}

// What BuildNets and PatchNets share after membership: network voltages, and the machines that feed each other by touching.
static void FinishNets(PlotSim& ps, const LayoutMsg& L) {
    Lap lap;
    const Int3 dirs[6] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    // A network runs at the highest voltage of its generators and batteries (lower machines refuse it).
    for (Net& net : ps.powerNets) {
        net.voltage = 0;
        for (int m : net.machines) {
            const MachineDef& d = Def(ps.machines[m].type);
            if (d.power == Power::Generator || d.power == Power::Battery || d.power == Power::Dynamo) net.voltage = std::max(net.voltage, d.volts);
        }
    }
    // (#1271 L3) Each steam engine draws from a boiler touching it (the lowest-numbered one).
    std::unordered_map<Int3, int> boilerAt;
    for (size_t i = 0; i < ps.machines.size(); ++i)
        if (Def(ps.machines[i].type).power == Power::Steam) for (const Int3& c : ps.machines[i].cells) boilerAt[c] = (int)i;
    // (#2260) a large boiler's steam: its fluid output hatches' cells (a hatch two structures share: the lower-numbered)
    for (size_t i = 0; i < ps.machines.size(); ++i)
        if (MbBoiler(ps.machines[i]))
            for (int h : ps.machines[i].mbHatches)
                if (ps.machines[h].hatch == kHatchFluidOut)
                    for (const Int3& c : ps.machines[h].cells) { auto [it, fresh] = boilerAt.emplace(c, (int)i); if (!fresh) it->second = std::min(it->second, (int)i); }
    ps.steamBoilerAt = boilerAt;
    BuildSteamNets(ps, L); // (#5966)
    for (size_t i = 0; i < ps.machines.size(); ++i)
        if (Def(ps.machines[i].type).power == Power::Turbine) ps.steamUsers.push_back({ SteamNetFor(ps, ps.machines[i].cells), 0, 0, (int)i });
    for (Machine& m : ps.machines) {
        m.boiler = -1;
        if (Def(m.type).power != Power::Engine) continue;
        for (const Int3& c : m.cells)
            for (const Int3& d : dirs) {
                auto it = boilerAt.find({ c.x + d.x, c.y + d.y, c.z + d.z });
                if (it != boilerAt.end() && (m.boiler < 0 || it->second < m.boiler)) m.boiler = it->second;
            }
    }
    // (#1271 L2) Each bloomery and blast furnace takes air from bellows touching it (the lowest-numbered).
    std::unordered_map<Int3, int> bellowsAt;
    for (size_t i = 0; i < ps.machines.size(); ++i)
        if (ps.machines[i].type == PartType::Bellows) for (const Int3& c : ps.machines[i].cells) bellowsAt[c] = (int)i;
    for (Machine& m : ps.machines) {
        m.bellows = -1;
        if (m.type != PartType::Bloomery && m.type != PartType::BlastFurnace) continue;
        for (const Int3& c : m.cells)
            for (const Int3& d : dirs) {
                auto it = bellowsAt.find({ c.x + d.x, c.y + d.y, c.z + d.z });
                if (it != bellowsAt.end() && (m.bellows < 0 || it->second < m.bellows)) m.bellows = it->second;
            }
    }
    lap(applyMs[kApAdjacent]);
}

void BuildNets(PlotSim& ps, const LayoutMsg& L) {
    Lap lap;
    ps.itemNets.clear();
    ps.powerNets.clear();
    ps.cableNet.clear();
    ps.netsPatchable = false;
    ps.netLinks.clear();
    ps.convNet.clear();
    ps.cableNetFirst.clear();
    size_t cellCount = 0;
    bool ruinCache = false;
    std::unordered_map<Int3, int> machineAt;
    for (size_t i = 0; i < ps.machines.size(); ++i) {
        ps.machines[i].itemNet = ps.machines[i].powerNet = -1;
        ps.machines[i].received = 0; // (#3483) off every net a machine draws nothing: a stale received would keep powering its multiblock
        for (const Int3& c : ps.machines[i].cells) machineAt[c] = (int)i;
        cellCount += ps.machines[i].cells.size();
        ruinCache |= ps.machines[i].type == PartType::RuinCache;
    }
    lap(applyMs[kApCells]);
    auto flood = [&](const std::vector<Int3>& cellsIn, std::vector<Net>& nets, bool power) {
        std::unordered_set<Int3> cells(cellsIn.begin(), cellsIn.end()), seen;
        const Int3 dirs[6] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
        for (const Int3& start : cellsIn) {
            if (seen.count(start)) continue;
            Net net;
            std::vector<Int3> stack{ start };
            std::unordered_set<int> members;
            seen.insert(start);
            while (!stack.empty()) {
                const Int3 c = stack.back(); stack.pop_back();
                (power ? ps.cableNet : ps.convNet)[c] = (int)nets.size(); // this network's id (pushed below)
                for (const Int3& d : dirs) {
                    const Int3 n = { c.x + d.x, c.y + d.y, c.z + d.z };
                    if (cells.count(n) && !seen.count(n)) { seen.insert(n); stack.push_back(n); }
                    auto m = machineAt.find(n);
                    if (m != machineAt.end()) members.insert(m->second);
                }
            }
            std::vector<int> sorted(members.begin(), members.end());
            std::sort(sorted.begin(), sorted.end()); // fixed order: determinism
            const int id = (int)nets.size();
            for (int m : sorted) {
                int& slot = power ? ps.machines[m].powerNet : ps.machines[m].itemNet;
                if (slot < 0) { slot = id; net.machines.push_back(m); } // a machine joins one network of each kind
            }
            nets.push_back(std::move(net));
        }
    };
    flood(L.conveyors, ps.itemNets, false);
    flood(L.cables, ps.powerNets, true);
    ps.itemNetCount = (int)ps.itemNets.size();
    ps.cableNetCount = (int)ps.powerNets.size();
    for (const Machine& m : ps.machines) ps.netLinks[m.part] = { m.cells, m.itemNet, m.powerNet, {} };
    lap(applyMs[kApFlood]);
    // (#2072) A battery bank against a sealed cache charges it without a cable: the cache joins the battery's network (a
    // battery on no cable gets one of its own).
    const Int3 dirs[6] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    for (size_t i = 0; i < ps.machines.size(); ++i) {
        Machine& cache = ps.machines[i];
        if (cache.type != PartType::RuinCache || cache.powerNet >= 0) continue;
        for (const Int3& c : cache.cells) {
            for (const Int3& d : dirs) {
                auto at = machineAt.find({ c.x + d.x, c.y + d.y, c.z + d.z });
                if (at == machineAt.end() || Def(ps.machines[at->second].type).power != Power::Battery) continue;
                Machine& bat = ps.machines[at->second];
                if (bat.powerNet < 0) { bat.powerNet = (int)ps.powerNets.size(); ps.powerNets.push_back({}); ps.powerNets.back().machines.push_back(at->second); }
                cache.powerNet = bat.powerNet;
                ps.powerNets[bat.powerNet].machines.push_back((int)i);
                break;
            }
            if (cache.powerNet >= 0) break;
        }
    }
    // (#1620 C2b) The cables as a conduit graph: each cable cell is a centred 1x1 copper run (the design's conversion), so a
    // network's cables carry at most 32 EU/t a path. Runs join neighbouring cells; a machine's port is the face slot of a
    // cable cell touching it (only for the network the machine joined). Without the copper material: no graph, no capping.
    ps.powerGraph = ConduitGraph();
    for (Machine& m : ps.machines) m.powerNodes.clear();
    if (Conduit_Materials().find("copper")) {
        std::vector<Int3> cs = L.cables;
        std::sort(cs.begin(), cs.end(), RegionKeyLess{});
        cs.erase(std::unique(cs.begin(), cs.end()), cs.end());
        // (#5439) Each network's cells, port slots (both in sorted cell order) and the machine at each port.
        std::vector<CableNetGraph> nets(ps.powerNets.size());
        std::vector<std::vector<int>> portMachine(nets.size());
        for (const Int3& c : cs) {
            const auto cn = ps.cableNet.find(c);
            if (cn == ps.cableNet.end()) continue;
            nets[cn->second].cells.push_back(c);
            for (int di = 0; di < 6; ++di) {
                const Int3& d = dirs[di];
                const auto mt = machineAt.find({ c.x + d.x, c.y + d.y, c.z + d.z });
                if (mt == machineAt.end() || ps.machines[mt->second].powerNet != cn->second) continue;
                const CInt3 cc = { c.x * 8 + 4, c.y * 8 + 4, c.z * 8 + 4 };
                nets[cn->second].ports.push_back({ cc, { cc.x + d.x * 4, cc.y + d.y * 4, cc.z + d.z * 4 } });
                portMachine[cn->second].push_back(mt->second);
                ps.netLinks[ps.machines[mt->second].part].ports.push_back({ c, (uint8_t)di });
            }
        }
        for (const CableNetGraph& net : nets) if (!net.cells.empty()) ps.cableNetFirst.push_back(net.cells.front()); // (empty: a battery and its cache, never patched)
        lap(applyMs[kApPorts]);
        AssembleCableGraphs(ps, nets, portMachine);
    }
    FinishNets(ps, L);
    // A cell under two machines goes to one of them, and a cache's network depends on its neighbours: PatchNets leaves both alone.
    ps.netsPatchable = !ruinCache && machineAt.size() == cellCount && ps.netLinks.size() == ps.machines.size();
    ps.machineCells = std::move(machineAt);
}

bool netsAlwaysFull = false; // (#4876) tests: BuildNets every time, the reference PatchNets is compared against

// (#4876) BuildNets for a layout with the conveyors and cables of the last one: the cable and conveyor networks stand, so
// only the machines that came or went are looked up in them. False (ps as BuildNets may find it): that is not enough.
static bool PatchNets(PlotSim& ps, const LayoutMsg& L) {
    if (netsAlwaysFull || !ps.netsPatchable || !ps.applied || ps.applied->conveyors != L.conveyors || ps.applied->cables != L.cables) return false;
    for (const Machine& m : ps.machines) if (m.type == PartType::RuinCache) return false;
    Lap lap;
    const Int3 dirs[6] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    const bool copper = Conduit_Materials().find("copper") != nullptr;
    if (copper) for (const Int3& first : ps.cableNetFirst) if (!ps.cableGraphs.count(first)) return false; // (their cells are read from there)
    for (auto it = ps.netLinks.begin(); it != ps.netLinks.end();) { // gone or moved: their cells are free
        const auto at = ps.byPart.find(it->first);
        if (at != ps.byPart.end() && ps.machines[at->second].cells == it->second.cells) { ++it; continue; }
        for (const Int3& c : it->second.cells) ps.machineCells.erase(c);
        it = ps.netLinks.erase(it);
    }
    for (const Machine& m : ps.machines) {
        const auto [it, fresh] = ps.netLinks.try_emplace(m.part);
        if (!fresh) continue;
        NetLinks& links = it->second;
        links.cells = m.cells;
        for (const Int3& c : m.cells) {
            if (!ps.machineCells.emplace(c, 0).second) return false;
            for (const Int3& d : dirs) {
                const Int3 n = { c.x + d.x, c.y + d.y, c.z + d.z };
                if (const auto i = ps.convNet.find(n); i != ps.convNet.end() && (links.item < 0 || i->second < links.item)) links.item = i->second;
                if (const auto p = ps.cableNet.find(n); p != ps.cableNet.end() && (links.power < 0 || p->second < links.power)) links.power = p->second;
            }
        }
        if (!copper || links.power < 0) continue;
        for (const Int3& c : m.cells)
            for (int di = 0; di < 6; ++di) {
                const Int3 cable = { c.x - dirs[di].x, c.y - dirs[di].y, c.z - dirs[di].z };
                const auto p = ps.cableNet.find(cable);
                if (p != ps.cableNet.end() && p->second == links.power) links.ports.push_back({ cable, (uint8_t)di });
            }
    }
    if (ps.netLinks.size() != ps.machines.size()) return false; // a part listed twice
    lap(applyMs[kApCells]);
    ps.itemNets.clear(); ps.itemNets.resize(ps.itemNetCount);
    ps.powerNets.clear(); ps.powerNets.resize(ps.cableNetCount);
    struct Port { Int3 cable; uint8_t side; int machine; };
    std::vector<std::vector<Port>> ports(copper ? ps.cableNetCount : 0);
    for (int i = 0; i < (int)ps.machines.size(); ++i) { // ascending: each network's members in BuildNets' order
        Machine& m = ps.machines[i];
        const NetLinks& links = ps.netLinks.find(m.part)->second;
        m.itemNet = links.item; m.powerNet = links.power; m.received = 0;
        if (links.item >= 0) ps.itemNets[links.item].machines.push_back(i);
        if (links.power < 0) continue;
        ps.powerNets[links.power].machines.push_back(i);
        if (copper) for (const auto& [cable, side] : links.ports) ports[links.power].push_back({ cable, side, i });
    }
    lap(applyMs[kApFlood]);
    ps.powerGraph = ConduitGraph();
    for (Machine& m : ps.machines) m.powerNodes.clear();
    if (copper) {
        std::vector<CableNetGraph> nets(ps.cableNetCount);
        std::vector<std::vector<int>> portMachine(nets.size());
        for (size_t k = 0; k < nets.size(); ++k) {
            nets[k].cells = ps.cableGraphs.find(ps.cableNetFirst[k])->second.cells;
            std::sort(ports[k].begin(), ports[k].end(), [](const Port& a, const Port& b) { // cable cells in order, then sides
                return RegionKeyLess{}(a.cable, b.cable) || (!RegionKeyLess{}(b.cable, a.cable) && a.side < b.side);
            });
            for (const Port& q : ports[k]) {
                const Int3& d = dirs[q.side];
                const CInt3 cc = { q.cable.x * 8 + 4, q.cable.y * 8 + 4, q.cable.z * 8 + 4 };
                nets[k].ports.push_back({ cc, { cc.x + d.x * 4, cc.y + d.y * 4, cc.z + d.z * 4 } });
                portMachine[k].push_back(q.machine);
            }
        }
        lap(applyMs[kApPorts]);
        AssembleCableGraphs(ps, nets, portMachine);
    }
    FinishNets(ps, L);
    ++Factory_LayoutStats().netsPatched;
    return true;
}

// The machines' item ports, in machine, cell and face order (N E S W).
using MachinePorts = std::vector<std::pair<ConduitPortAt, int>>;
MachinePorts ItemPortsOf(const PlotSim& ps) {
    MachinePorts ports;
    for (size_t mi = 0; mi < ps.machines.size(); ++mi) {
        std::vector<CInt3> cells;
        for (const Int3& c : ps.machines[mi].cells) cells.push_back({ c.x, c.y, c.z });
        std::vector<ConduitPortDef> decl = HatchPorts(ps.machines[mi].hatch); // (#3063) hatch ports by kind
        if (decl.empty()) decl = Def(ps.machines[mi].type).ports;
        for (const ConduitPortAt& p : Conduit_CellPorts(cells, decl, PartFacing(ps.machines[mi].orient))) ports.push_back({ p, (int)mi });
    }
    return ports;
}
int MachineAtEnd(const MachinePorts& ports, const ConduitRun& run, CInt3 end, CInt3 next) {
    for (const auto& [p, mi] : ports) if (Conduit_EndAtPort(run, end, next, p)) return mi;
    return -1;
}

// (#1735 PR 3) The plot's belt lines from its runs. A run that is still there unchanged (same id and points) keeps its items;
// one that changed or went away gives its items back to the player who edited (as a removed machine's contents). A run seen
// for the first time takes the items a save left for it. Ends, checked in a fixed order: the last point on a machine's item
// port feeds that machine, else on another belt's centreline merges into it there; the first point on a machine's item port
// is loaded from that machine. Item ports: the machine's ItemIn/ItemOut ports (default: the centre of every outer side face of
// each machine cell, in and out alike (the belt's direction says which).
void BuildBelts(PlotSim& ps, const LayoutMsg& L) {
    std::map<int, std::pair<ConduitRun, BeltLine>> old;
    for (size_t i = 0; i < ps.belts.size() && i < ps.beltRuns.size(); ++i) old[ps.beltRuns[i].id] = { std::move(ps.beltRuns[i]), std::move(ps.belts[i]) };
    auto refund = [&](const BeltLine& line) {
        for (const BeltItem& it : line.items) { ItemOut r; r.item = it.item; r.count = 1; r.to = L.refundTo; refunds.push_back(r); }
    };
    ps.belts.clear(); ps.beltRuns.clear(); ps.beltLoads.clear(); ps.beltLoaderIdle.clear();
    ps.beltEpoch = beltEpochNext++; ps.beltWakes.clear(); ps.tubeWakes.clear(); ps.beltRec.clear(); // (#1735 PR 4) new lines: clients need a snapshot (#3814: tubes too, BuildTubes follows)
    std::vector<const ConduitRun*> runs;
    for (const ConduitRun& r : L.belts) if (r.kind == ConduitKind::Belt && r.points.size() >= 2) runs.push_back(&r);
    std::stable_sort(runs.begin(), runs.end(), [](const ConduitRun* a, const ConduitRun* b) { return a->id < b->id; });
    for (const ConduitRun* r : runs) {
        const ConduitMaterial* mat = Conduit_Materials().find(r->material);
        BeltLine line = Belt_MakeLine(*r, mat ? mat->speed : 0);
        const auto o = old.find(r->id);
        if (o != old.end()) {
            if (o->second.first.points == r->points) { line.items = std::move(o->second.second.items); line.tailPos = o->second.second.tailPos; }
            else refund(o->second.second);
            old.erase(o);
        } else if (const auto pend = pendingBelts.find({ L.body, L.plot, r->id }); pend != pendingBelts.end()) {
            // "item gap ...": front first; kept while the gaps fit the run (a run shortened since: the rest is dropped)
            const std::vector<std::string>& s = pend->second;
            int64_t pos = line.length;
            for (size_t k = 0; 2 * k + 1 < s.size(); ++k) {
                const int item = tables.item(s[2 * k]);
                const int64_t gap = atoll(s[2 * k + 1].c_str());
                if (item < 0 || gap < (k == 0 ? 0 : kBeltGap) || pos - gap < 0) break;
                pos -= gap;
                line.items.push_back({ item, gap });
            }
            line.tailPos = pos;
            pendingBelts.erase(pend);
        }
        ps.belts.push_back(std::move(line));
        ps.beltRuns.push_back(*r);
    }
    for (const auto& [id, gone] : old) refund(gone.second);
    const MachinePorts ports = ps.belts.empty() ? MachinePorts{} : ItemPortsOf(ps); // (#4876) every machine's: only for a plot with lines
    auto machineAt = [&](const ConduitRun& run, CInt3 end, CInt3 next) { return MachineAtEnd(ports, run, end, next); };
    ps.beltsInto.assign(ps.machines.size(), {});
    for (size_t li = 0; li < ps.belts.size(); ++li) {
        const std::vector<CInt3>& pts = ps.beltRuns[li].points;
        const size_t n = pts.size();
        BeltLine& line = ps.belts[li];
        line.end = BeltEnd::None; line.sink = -1; line.outLine = -1; line.outPos = 0; line.asleep = false;
        if (const int sink = machineAt(ps.beltRuns[li], pts[n - 1], pts[n - 2]); sink >= 0) {
            line.end = BeltEnd::Sink; line.sink = sink;
            ps.beltsInto[sink].push_back((int)li);
        } else {
            for (size_t lj = 0; lj < ps.belts.size(); ++lj) {
                if (lj == li) continue;
                const int64_t at = Belt_PosOf(ps.beltRuns[lj], pts[n - 1]);
                if (at < 0) continue;
                line.end = BeltEnd::Belt; line.outLine = (int)lj; line.outPos = at;
                break;
            }
        }
        if (const int src = machineAt(ps.beltRuns[li], pts[0], pts[1]); src >= 0) { ps.beltLoads.push_back({ (int)li, src }); ps.beltLoaderIdle.push_back(0); }
    }
}

// (#3815) Storage networks from Fiber runs: each run's endpoints are interpolated cell by cell (integer steps), the
// cells flood into 6-neighbour sets in first-seen order, and a set joins a network only when it touches a
// StorageController. The first controller by part order controls; later controllers, and drives/interfaces/terminals
// on a set without a controller, are inert. A drive's contents are keyed by drive part in driveContents and survive
// any controller/network change, not only when the drive stays in the same network.
void BuildStorage(PlotSim& ps, const LayoutMsg& L) {
    // Merge the previous networks' drives into driveContents, keyed by drive part (layout-stable), so contents
    // survive any controller change or a period with no network. Bounds-guard n/d as before; skip part < 0.
    for (size_t n = 0; n < ps.storageNets.size() && n < ps.storageDriveParts.size(); ++n)
        for (size_t d = 0; d < ps.storageNets[n].drives.size() && d < ps.storageDriveParts[n].size(); ++d) {
            const int part = ps.storageDriveParts[n][d];
            if (part < 0) continue;
            ps.driveContents[part] = ps.storageNets[n].drives[d];
        }
    // Loaded drive contents ("s" lines): consume pendingDrives for present StorageDrive parts; absent parts are refunded and erased by the second loop below, not kept pending.
    {
        std::set<int> presentDrives;
        for (const auto& [part, type] : L.machines) if (type == PartType::StorageDrive) presentDrives.insert(part);
        for (auto it = pendingDrives.lower_bound({ L.body, L.plot, INT_MIN }); it != pendingDrives.end() && std::get<0>(it->first) == L.body && std::get<1>(it->first) == L.plot;) {
            const int part = std::get<2>(it->first);
            if (!presentDrives.count(part)) { ++it; continue; }
            StorageDrive drive = Storage_MakeDrive(StorageTier::MV); // capacity 65536
            long long total = 0;
            const std::vector<std::string>& words = it->second;
            for (size_t k = 0; k + 1 < words.size(); k += 2) {
                const int item = tables.item(words[k]); // (#3815) intern, as the chest/m-line loaders do: find() loses a name never seen in this process
                if (item < 0) continue;
                long long count = 0;
                const auto [end, err] = std::from_chars(words[k + 1].data(), words[k + 1].data() + words[k + 1].size(), count);
                if (err != std::errc() || end != words[k + 1].data() + words[k + 1].size() || count <= 0) continue;
                const long long room = 65536 - total;
                const long long keep = std::min(count, room);
                if (keep > 0) { drive.contents[item] += (int)keep; total += keep; }
                if (count - keep > 0) { ItemOut r; r.item = item; r.count = (int)std::min<long long>(count - keep, INT_MAX); r.to = L.refundTo; refunds.push_back(r); } // one entry per item type, not one per unit
            }
            ps.driveContents[part] = std::move(drive);
            it = pendingDrives.erase(it);
        }
        // A loaded drive whose part is absent was removed, not merely deferred: refund its loaded contents
        // and erase it, so they cannot survive or resurrect on a later layout.
        for (auto it = pendingDrives.lower_bound({ L.body, L.plot, INT_MIN }); it != pendingDrives.end() && std::get<0>(it->first) == L.body && std::get<1>(it->first) == L.plot;) {
            if (presentDrives.count(std::get<2>(it->first))) { ++it; continue; }
            const std::vector<std::string>& words = it->second;
            for (size_t k = 0; k + 1 < words.size(); k += 2) {
                const int item = tables.item(words[k]); // (#3815) intern, as above: an unseen name must refund, not vanish
                if (item < 0) continue;
                long long count = 0;
                const auto [end, err] = std::from_chars(words[k + 1].data(), words[k + 1].data() + words[k + 1].size(), count);
                if (err != std::errc() || end != words[k + 1].data() + words[k + 1].size() || count <= 0) continue;
                ItemOut r; r.item = item; r.count = (int)std::min<long long>(count, INT_MAX); r.to = L.refundTo; refunds.push_back(r);
            }
            it = pendingDrives.erase(it);
        }
    }
    // A drive absent from the new layout was removed: refund its contents (one entry per item type, in
    // std::map order) to L.refundTo, then drop the entry. Present drives are kept. Runs before the flood/clear.
    {
        std::set<int> present;
        for (const auto& [part, type] : L.machines) if (type == PartType::StorageDrive) present.insert(part);
        for (auto it = ps.driveContents.begin(); it != ps.driveContents.end();) {
            if (present.count(it->first)) { ++it; continue; }
            for (const auto& [item, count] : it->second.contents) {
                ItemOut r; r.item = item; r.count = count; r.to = L.refundTo; refunds.push_back(r);
            }
            it = ps.driveContents.erase(it);
        }
    }
    // A drive carried in by a contraption is parked, not refunded: restore it before the flood.
    for (const auto& [part, type] : L.machines) {
        if (type != PartType::StorageDrive) continue;
        const auto key = std::make_tuple(L.body, L.plot, part);
        if (auto parked = pendingDriveMoved.find(key); parked != pendingDriveMoved.end()) {
            ps.driveContents[part] = parked->second;
            pendingDriveMoved.erase(parked);
        }
    }
    std::vector<Int3> cells; // Fiber cells, first-seen order
    std::unordered_set<Int3> seen;
    for (const ConduitRun& r : L.belts) {
        if (r.kind != ConduitKind::Fiber || r.points.size() < 2) continue;
        // Every consecutive pair, not just front/back: a bend's cells belong to the path, and a diagonal's
        // interpolation must not flood into cells off the run.
        for (size_t p = 0; p + 1 < r.points.size(); ++p) {
            const CInt3 ca0 = Conduit_CellOf(r.points[p]), cb0 = Conduit_CellOf(r.points[p + 1]);
            const Int3 ca{ ca0.x, ca0.y, ca0.z }, cb{ cb0.x, cb0.y, cb0.z };
            const int steps = std::max({ std::abs(cb.x - ca.x), std::abs(cb.y - ca.y), std::abs(cb.z - ca.z) });
            for (int s = 0; s <= steps; ++s) {
                const Int3 c{ steps ? ca.x + (cb.x - ca.x) * s / steps : ca.x, steps ? ca.y + (cb.y - ca.y) * s / steps : ca.y, steps ? ca.z + (cb.z - ca.z) * s / steps : ca.z };
                if (seen.insert(c).second) cells.push_back(c);
            }
        }
    }
    // Machine cells -> machine index, for face-adjacency lookups.
    std::unordered_map<Int3, std::vector<int>> cellMachines;
    for (size_t i = 0; i < ps.machines.size(); ++i)
        for (const Int3& c : ps.machines[i].cells) cellMachines[c].push_back((int)i);
    const int kDirs[6][3] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    ps.storageNets.clear(); ps.storageCtrl.clear(); ps.storageCtrlParts.clear(); ps.storageDriveParts.clear(); ps.storageIfaces.clear(); ps.storagePartners.clear();
    std::set<int> claimedDriveParts; // first fiber set (first-seen flood order) to claim a drive owns it
    std::unordered_set<Int3> visited;
    for (const Int3& start : cells) {
        if (!visited.insert(start).second) continue;
        std::vector<Int3> set, stack{ start }; // flood one 6-neighbour set
        while (!stack.empty()) {
            const Int3 c = stack.back(); stack.pop_back(); set.push_back(c);
            for (const auto& d : kDirs) {
                const Int3 n{ c.x + d[0], c.y + d[1], c.z + d[2] };
                if (seen.count(n) && visited.insert(n).second) stack.push_back(n);
            }
        }
        // Touching machines: face-adjacent to a set cell, ascending machine index (= part order).
        std::vector<int> touching;
        for (const Int3& c : set)
            for (const auto& d : kDirs) {
                const auto it = cellMachines.find({ c.x + d[0], c.y + d[1], c.z + d[2] });
                if (it != cellMachines.end()) for (int mi : it->second) touching.push_back(mi);
            }
        std::sort(touching.begin(), touching.end());
        touching.erase(std::unique(touching.begin(), touching.end()), touching.end());
        int ctrl = -1;
        for (int mi : touching) if (ps.machines[mi].type == PartType::StorageController) { ctrl = mi; break; }
        if (ctrl < 0) continue; // no controller: the whole set is inert
        StorageNetwork net; std::vector<int> driveParts;
        const size_t ni = ps.storageNets.size();
        for (int mi : touching) {
            switch (ps.machines[mi].type) {
                case PartType::StorageDrive: {
                    const int part = ps.machines[mi].part;
                    if (claimedDriveParts.count(part)) break; // already claimed by an earlier set: one network only
                    claimedDriveParts.insert(part);
                    Storage_AddDrive(net, StorageTier::MV); // capacity 65536 items
                    StorageDrive& saved = ps.driveContents[part]; // default-construct if absent
                    if (saved.capacity == 0) saved = Storage_MakeDrive(StorageTier::MV); // fresh/zero entry: capacity 65536
                    net.drives.back().contents = saved.contents;
                    driveParts.push_back(part);
                    break;
                }
                case PartType::StorageInterface: {
                    ps.storageIfaces.push_back({ (int)ni, mi });
                    // Precompute the partner once: first face-adjacent non-storage machine by ps.machines order.
                    int partner = -1;
                    for (int pi = 0; pi < (int)ps.machines.size() && partner < 0; ++pi) {
                        const PartType pt = ps.machines[pi].type;
                        if (pt == PartType::StorageController || pt == PartType::StorageDrive || pt == PartType::StorageInterface || pt == PartType::StorageTerminal) continue;
                        for (const Int3& c : ps.machines[mi].cells) {
                            for (const auto& d : kDirs)
                                for (const Int3& pc : ps.machines[pi].cells)
                                    if (pc.x == c.x + d[0] && pc.y == c.y + d[1] && pc.z == c.z + d[2]) { partner = pi; break; }
                            if (partner >= 0) break;
                        }
                    }
                    ps.storagePartners.push_back(partner);
                    break;
                }
                default: break; // controller (first one controls, later ones inert) and terminals: no entry, no state
            }
        }
        ps.storageNets.push_back(std::move(net));
        ps.storageCtrl.push_back(ctrl);
        ps.storageCtrlParts.push_back(ps.machines[ctrl].part);
        ps.storageDriveParts.push_back(std::move(driveParts));
    }
    // Drives on sets with no controller (or no set at all) got no network drive above; keep their entry so a
    // later rebuild can restore it. Existing entries are kept; new ones start empty at MV capacity.
    for (const Machine& m : ps.machines)
        if (m.type == PartType::StorageDrive && !ps.driveContents.count(m.part))
            ps.driveContents[m.part] = Storage_MakeDrive(StorageTier::MV);
}

// (#1695) The plot's tube lines from its runs, keeping items as BuildBelts does. A tube carries from its first point to its
// last. Its first point on a machine's item port is loaded from that machine; its last point on one feeds that machine,
// else it feeds every other tube whose centreline passes through that point (short of that tube's end), in run id order.
// So splits and merges are made at a tube's end. Packets come from the run kept, a tube save ("t" lines), or the "b" lines
// an older save wrote when tubes were belt lines.
void BuildTubes(PlotSim& ps, const LayoutMsg& L) {
    std::map<int, std::tuple<ConduitRun, TubeLine, int>> old;
    for (size_t i = 0; i < ps.tubes.size(); ++i) old[ps.tubeRuns[i].id] = { std::move(ps.tubeRuns[i]), std::move(ps.tubes[i]), ps.tubeSrcRR[i] };
    auto refund = [&](const TubeLine& line) {
        for (const TubePacket& it : line.packets) { ItemOut r; r.item = it.item; r.count = 1; r.to = L.refundTo; refunds.push_back(r); }
    };
    ps.tubes.clear(); ps.tubeRuns.clear(); ps.tubeSrcRR.clear(); ps.tubeLoads.clear(); ps.tubeLoaderIdle.clear();
    std::vector<const ConduitRun*> runs;
    for (const ConduitRun& r : L.belts) if (r.kind == ConduitKind::Tube && r.points.size() >= 2) runs.push_back(&r);
    std::stable_sort(runs.begin(), runs.end(), [](const ConduitRun* a, const ConduitRun* b) { return a->id < b->id; });
    for (const ConduitRun* r : runs) {
        const ConduitMaterial* mat = Conduit_Materials().find(r->material);
        TubeLine line = Tube_MakeLine(*r, mat ? mat->speed : 0);
        for (const std::string& name : r->filter) line.filter.push_back(tables.item(name));
        int srcRR = 0;
        // words[from...] in groups of `group` ("item gap" or "item gap dest"), front first; kept while the gaps fit the run
        auto read = [&](const std::vector<std::string>& s, size_t from, size_t group) {
            int64_t pos = line.length;
            for (size_t k = from; k + group <= s.size(); k += group) {
                const int item = tables.item(s[k]);
                const int64_t gap = atoll(s[k + 1].c_str());
                if (item < 0 || gap < (line.packets.empty() ? 0 : kTubeGap) || pos - gap < 0) break;
                pos -= gap;
                line.packets.push_back({ item, gap, group > 2 ? atoi(s[k + 2].c_str()) : -1 });
            }
            line.tailPos = pos;
        };
        const auto key = std::make_tuple(L.body, L.plot, r->id);
        const auto o = old.find(r->id);
        if (o != old.end()) {
            auto& [run, was, rr] = o->second;
            line.rr = was.rr; srcRR = rr;
            if (run.points == r->points) { line.packets = std::move(was.packets); line.tailPos = was.tailPos; line.wait = was.wait; }
            else refund(was);
            old.erase(o);
        } else if (const auto pend = pendingTubes.find(key); pend != pendingTubes.end()) {
            if (pend->second.size() >= 2) { line.rr = std::max(0, atoi(pend->second[0].c_str())); srcRR = std::max(0, atoi(pend->second[1].c_str())); } // they index the ties
            read(pend->second, 2, 3);
            // (#5789) a held junction's count follows rr as "rr:wait"
            if (const size_t at = pend->second.empty() ? std::string::npos : pend->second[0].find(':'); at != std::string::npos && !line.packets.empty())
                line.wait = std::clamp(atoi(pend->second[0].c_str() + at + 1), 0, kTubeRechooseTicks);
            pendingTubes.erase(pend);
        } else if (const auto belt = pendingBelts.find(key); belt != pendingBelts.end()) {
            read(belt->second, 0, 2);
            pendingBelts.erase(belt);
        }
        ps.tubes.push_back(std::move(line));
        ps.tubeRuns.push_back(*r);
        ps.tubeSrcRR.push_back(srcRR);
    }
    for (const auto& [id, gone] : old) refund(std::get<1>(gone));
    // Saved items of a run this plot no longer has come back out, as a removed run's.
    for (auto p = pendingTubes.lower_bound({ L.body, L.plot, INT_MIN }); p != pendingTubes.end() && std::get<0>(p->first) == L.body && std::get<1>(p->first) == L.plot; p = pendingTubes.erase(p))
        for (size_t k = 2; k + 3 <= p->second.size(); k += 3)
            if (const int item = tables.item(p->second[k]); item >= 0) { ItemOut r; r.item = item; r.count = 1; r.to = L.refundTo; refunds.push_back(r); }
    const MachinePorts ports = ps.tubes.empty() ? MachinePorts{} : ItemPortsOf(ps); // (#4876)
    ps.tubesInto.assign(ps.machines.size(), {});
    for (size_t li = 0; li < ps.tubes.size(); ++li) {
        const std::vector<CInt3>& pts = ps.tubeRuns[li].points;
        const size_t n = pts.size();
        TubeLine& line = ps.tubes[li];
        if (const int sink = MachineAtEnd(ports, ps.tubeRuns[li], pts[n - 1], pts[n - 2]); sink >= 0) {
            line.end = TubeEnd::Sink; line.sink = ps.machines[sink].part;
            ps.tubesInto[sink].push_back((int)li);
        } else {
            for (size_t lj = 0; lj < ps.tubes.size(); ++lj) {
                if (lj == li) continue;
                const int64_t at = Belt_PosOf(ps.tubeRuns[lj], pts[n - 1]);
                if (at < 0 || at >= ps.tubes[lj].length) continue;
                line.end = TubeEnd::Out; line.outs.push_back({ (int)lj, -1, at });
            }
        }
        if (const int src = MachineAtEnd(ports, ps.tubeRuns[li], pts[0], pts[1]); src >= 0) { ps.tubeLoads.push_back({ (int)li, src }); ps.tubeLoaderIdle.push_back(0); }
    }
    // A packet whose destination this layout no longer reaches gets another, backed up or not: it can wait for it, and
    // without one it could run into a dead end. A filter never strands it (Tube_Redirect).
    for (size_t li = 0; li < ps.tubes.size(); ++li)
        for (TubePacket& p : ps.tubes[li].packets) {
            if (p.dest >= 0 && Tube_Reaches(ps.tubes, (int)li, p.item, p.dest)) continue;
            p.dest = Tube_Redirect(ps.tubes, (int)li, p.item, p.dest);
        }
}

// (#1735 PR 4) Sim thread, under viewMutex, between ticks (a step boundary on every plot): the watched plots' recorded steps
// into their rings, the snapshots asked for, and which plots record next tick. A plot starts recording with the step after
// the publish that first sees it watched, the same boundary its first snapshot is taken at.
void PublishBelts() {
    for (PlotSim& ps : plots) {
        const std::pair<uint64_t, uint32_t> key{ ps.body, ps.plot };
        const bool watched = beltWatch.count(key) > 0;
        if (watched && ps.beltRecord) for (auto& [step, events, sum] : ps.beltRec) beltRings[key].add(ps.beltEpoch, step, std::move(events), sum);
        ps.beltRec.clear();
        if (!watched) {
            if (ps.beltRecord) beltRings.erase(key);
            ps.beltRecord = false; ps.beltWakes.clear(); ps.tubeWakes.clear();
            continue;
        }
        ps.beltRecord = true;
        const auto snap = beltSnaps.find(key);
        if (snap != beltSnaps.end() && !snap->second) {
            BeltSyncSnapshot s;
            s.epoch = ps.beltEpoch; s.step = ps.beltStep; s.runs = ps.beltRuns; s.lines = ps.belts;
            if (ps.tubeSync) { s.tubeRuns = ps.tubeRuns; s.tubes = ps.tubes; } // (#3814)
            else if (!ps.tubeSkipLogged) {
                ps.tubeSkipLogged = true;
                LOG_WARN("Factory", "plot %u: %zu tube lines are over the sync limits, clients get its belts only\n", ps.plot, ps.tubes.size());
            }
            snap->second = std::move(s);
        }
    }
}

// (#3839 C1b) Carry machines: park each part's Machine state under the destination (body, plot, part) in
// pendingMoved, empty the source to a husk (no refund). State still parked or loaded for a part whose layout never
// arrived (a lift and a landing in one tick, a lift right after a load) is re-keyed instead. Sim thread only, or under
// simMutex (Save), fixed order: determinism.
void ApplyMoveMachines(const std::vector<MoveMachinesMsg>& msgs) {
    for (const MoveMachinesMsg& mv : msgs) {
        PlotSim* from = FindPlot(mv.fromBody, mv.fromPlot); // may be null: parked state can still move
        for (size_t k = 0; k < mv.parts.size(); ++k) {
            const int part = mv.parts[k], to = mv.toParts.empty() ? part : mv.toParts[k];
            const std::tuple<uint64_t, uint32_t, int> src{ mv.fromBody, mv.fromPlot, part }, dst{ mv.toBody, mv.toPlot, to };
            bool rekeyed = false; // every parked entry for the part moves, not just the first found
            if (auto parked = pendingDriveMoved.find(src); parked != pendingDriveMoved.end()) {
                pendingDriveMoved[dst] = std::move(parked->second);
                pendingDriveMoved.erase(src);
                rekeyed = true;
            }
            if (auto parked = pendingMoved.find(src); parked != pendingMoved.end()) {
                pendingMoved[dst] = std::move(parked->second);
                pendingMoved.erase(src);
                rekeyed = true;
            }
            if (auto loaded = pendingStates.find(src); loaded != pendingStates.end()) {
                pendingStates[dst] = std::move(loaded->second);
                pendingStates.erase(src);
                rekeyed = true;
            }
            if (auto loaded = pendingDrives.find(src); loaded != pendingDrives.end()) {
                pendingDrives[dst] = std::move(loaded->second);
                pendingDrives.erase(src);
                rekeyed = true;
            }
            if (rekeyed) continue;
            if (!from) continue; // source plot gone: nothing to carry
            auto it = from->byPart.find(part);
            if (it == from->byPart.end() || from->machines[it->second].husk) continue;
            if (from->machines[it->second].type == PartType::StorageDrive) {
                // Live contents sit in storageNets until the next BuildStorage merges them: sync first, so parking
                // takes the inserted items, not a stale driveContents snapshot.
                for (size_t n = 0; n < from->storageNets.size() && n < from->storageDriveParts.size(); ++n)
                    for (size_t d = 0; d < from->storageNets[n].drives.size() && d < from->storageDriveParts[n].size(); ++d)
                        if (from->storageDriveParts[n][d] == part) {
                            from->driveContents[part] = from->storageNets[n].drives[d];
                            from->storageNets[n].drives[d].contents.clear(); // the next BuildStorage merge must not resurrect it
                            from->storageNets[n].drives[d].capacity = 0; // emptied drive must accept no inserts until the next BuildStorage rebuild discards it
                            from->storageDriveParts[n][d] = -1;
                        }
                if (auto dc = from->driveContents.find(part); dc != from->driveContents.end()) {
                    pendingDriveMoved[dst] = dc->second; // parked, not refunded: the source's next BuildStorage sees no entry
                    from->driveContents.erase(dc);
                }
            }
            Machine& m = from->machines[it->second];
            const Machine state = m;
            m = Machine{}; // emptied, not refunded: the machine rides the contraption now
            m.part = state.part; m.type = state.type; m.cells = state.cells;
            m.in.resize(InSlots(m)); // the husk keeps its slot shape: a refund loop later reads in[i]
            m.dirty = true;
            m.husk = true;
            pendingMoved[dst] = state;
        }
    }
}

// (#3839) Sim thread, after ApplyMoveMachines: the plot is gone (its machines were carried off first).
void ApplyDropPlots(const std::vector<std::pair<uint64_t, uint32_t>>& drops) {
    for (const auto& [body, plot] : drops)
        for (size_t i = 0; i < plots.size(); ++i)
            if (plots[i].body == body && plots[i].plot == plot) { plots.erase(plots.begin() + (ptrdiff_t)i); plotIndexDirty = true; viewsRebuild = true; break; }
}

// (#5966) Whether anything in the layout can make steam: without it pipes are nothing to the factory.
static bool HasBoiler(const LayoutMsg& L) {
    for (const auto& m : L.machines) if (Def(m.second).power == Power::Steam) return true;
    for (const LayoutMsg::Structure& s : L.structures) if (Def(s.machine).waterPerTick > 0) return true;
    return false;
}

// (#4870) Two layouts that describe the same plot (version and refundTo aside): applying the second changes nothing.
static bool SameLayout(const LayoutMsg& a, const LayoutMsg& b) {
    if (a.body != b.body || a.plot != b.plot || a.machines != b.machines || a.machineCells != b.machineCells || a.machineVariant != b.machineVariant
        || a.machineTier != b.machineTier || a.conveyors != b.conveyors || a.cables != b.cables || a.machineHatch != b.machineHatch || a.machineStep != b.machineStep
        || a.machineDrill.size() != b.machineDrill.size() || a.belts.size() != b.belts.size() || a.rotation.size() != b.rotation.size()
        || a.structures.size() != b.structures.size()) return false;
    // (#5966) pipe and water part edits matter only with a boiler (adding one changes the machines, so the pipes are read then)
    if (HasBoiler(a) && (a.pipes != b.pipes || a.steamBar != b.steamBar)) return false;
    for (size_t i = 0; i < a.machineDrill.size(); ++i) {
        const LayoutMsg::Drill &x = a.machineDrill[i], &y = b.machineDrill[i];
        if (x.drill != y.drill || x.deposit != y.deposit || x.pool != y.pool || x.grade != y.grade || x.head.x != y.head.x || x.head.y != y.head.y || x.head.z != y.head.z || x.spacing != y.spacing) return false;
    }
    for (size_t i = 0; i < a.belts.size(); ++i) {
        const ConduitRun &x = a.belts[i], &y = b.belts[i];
        if (x.id != y.id || x.kind != y.kind || x.material != y.material || x.size != y.size || x.points != y.points || x.filter != y.filter) return false;
    }
    for (size_t i = 0; i < a.structures.size(); ++i) {
        const LayoutMsg::Structure &x = a.structures[i], &y = b.structures[i];
        if (x.controller != y.controller || x.machine != y.machine || x.parallel != y.parallel || x.tier != y.tier || x.hatches != y.hatches) return false;
    }
    for (size_t i = 0; i < a.rotation.size(); ++i) {
        const RotationPartMsg &x = a.rotation[i], &y = b.rotation[i];
        if (x.part != y.part || x.type != y.type || x.axisSign != y.axisSign || x.geom.kind != y.geom.kind || x.geom.axis != y.geom.axis || x.geom.mainNode != y.geom.mainNode
            || x.geom.cells.size() != y.geom.cells.size() || x.geom.ports.size() != y.geom.ports.size() || x.geom.nodes.size() != y.geom.nodes.size() || x.geom.innerLinks.size() != y.geom.innerLinks.size()) return false;
        for (size_t k = 0; k < x.geom.cells.size(); ++k) if (!(x.geom.cells[k] == y.geom.cells[k])) return false;
        for (size_t k = 0; k < x.geom.ports.size(); ++k) {
            const Rotation::Port &p = x.geom.ports[k], &q = y.geom.ports[k];
            if (!(p.cell == q.cell) || p.face != q.face || p.node != q.node || p.factor != q.factor) return false;
        }
        for (size_t k = 0; k < x.geom.nodes.size(); ++k) {
            const Rotation::Node &p = x.geom.nodes[k], &q = y.geom.nodes[k];
            if (p.kind != q.kind || p.sourceRpm != q.sourceRpm || p.suPerRpm != q.suPerRpm || p.leastSu != q.leastSu || p.stressPerRpm != q.stressPerRpm || p.minRpm != q.minRpm || p.running != q.running || p.limitRpm != q.limitRpm || p.limited != q.limited) return false;
        }
        for (size_t k = 0; k < x.geom.innerLinks.size(); ++k) {
            const Rotation::Link &p = x.geom.innerLinks[k], &q = y.geom.innerLinks[k];
            if (p.a != q.a || p.b != q.b || p.num != q.num || p.den != q.den) return false;
        }
    }
    return true;
}
// Anything a load or a carried machine left for this plot is applied by a layout: such a layout is never a repeat.
template <class Map> static bool HasPendingFor(const Map& m, uint64_t body, uint32_t plot) {
    const auto it = m.lower_bound(std::make_tuple(body, plot, INT_MIN));
    return it != m.end() && std::get<0>(it->first) == body && std::get<1>(it->first) == plot;
}

// (#4876 step 1) A machine belongs to the region of cells[0], its origin — never a cell it merely overlaps.
void RebuildRegions(PlotSim& ps) {
    ps.regions.clear();
    for (int i = 0; i < (int)ps.machines.size(); ++i) {
        const Machine& m = ps.machines[i];
        if (m.cells.empty()) continue;
        ps.regions[Plot_RegionOfCell(m.cells[0])].push_back(i);
    }
}

float timersApplyMs = 0; // (#4876 step 0) this tick's ApplyLayout time
struct ApplyTimer { // (#4876 step 0) logs one ApplyLayout as it returns
    const LayoutMsg& L;
    Lap whole;
    bool noOp = false;
    ~ApplyTimer();
};

void ApplyLayout(const LayoutMsg& L) {
    ApplyTimer timer{ L };
    applyMs = {};
    Lap lap;
    PlotSim* ps = FindPlot(L.body, L.plot);
    if (!ps) { plots.push_back({}); ps = &plots.back(); ps->body = L.body; ps->plot = L.plot; plotIndexDirty = true; }
    // (#4870) The same layout again (a wall or a window went up: the plot's version moved, the factory did not): the machines,
    // networks and belts stand as they are, nothing wakes, and nothing is rebuilt.
    if (ps->applied && L.refundTo == 0 && SameLayout(*ps->applied, L) && !HasPendingFor(pendingStates, L.body, L.plot)
        && !HasPendingFor(pendingMoved, L.body, L.plot) && !HasPendingFor(pendingDriveMoved, L.body, L.plot) && !HasPendingFor(pendingDrives, L.body, L.plot) && !HasPendingFor(pendingBelts, L.body, L.plot) && !HasPendingFor(pendingTubes, L.body, L.plot)) {
        ps->version = L.version;
        lap(applyMs[kApSame]);
        ++Factory_LayoutStats().layoutNoOps;
        timer.noOp = true;
        return;
    }
    lap(applyMs[kApSame]);
    ++Factory_LayoutStats().layoutApplies;
    ps->version = L.version;
    // Keep the state of machines still there (same part index and type).
    std::vector<Machine> next;
    std::unordered_map<int, int> byPart;
    for (size_t i = 0; i < L.machines.size(); ++i) {
        const int part = L.machines[i].first;
        const PartType type = L.machines[i].second;
        Machine m;
        auto it = ps->byPart.find(part);
        const bool preserved = it != ps->byPart.end() && ps->machines[it->second].type == type;
        if (preserved) m = ps->machines[it->second];
        if (!preserved && i < L.machinePlacer.size() && !L.machinePlacer[i].empty()) m.placer = L.machinePlacer[i]; // (#3361) a preserved machine keeps its placer
        m.part = part; m.type = type; m.cells = L.machineCells[i];
        if (i < L.machineOrient.size()) m.orient = L.machineOrient[i];
        m.husk = false; // (#3839)
        m.dirty = true; m.asleep = false; // (#1214) a new layout: everything looks again
        m.in.resize(InSlots(m)); // sized by type (a new machine starts empty)
        m.variant = i < L.machineVariant.size() && !L.machineVariant[i].empty() ? tables.item(L.machineVariant[i]) : -1;
        m.tier = i < L.machineTier.size() ? L.machineTier[i] : MachineTiers_PartTier(type, 0, Def(type).volts); // (#1427 L7a)
        m.hatch = i < L.machineHatch.size() ? L.machineHatch[i] : kHatchNone; // (#1429 PR 4)
        m.anvilTier = 1 + (type == PartType::Anvil && i < L.machineStep.size() ? std::min<int>(L.machineStep[i], 2) : 0); // (#5043) the caps for steel and tungsten steel are GUESS values (Forge_AnvilCap)
        m.material = i < L.machineStep.size() ? L.machineStep[i] : 0; // (#3794) frame material, for glyph works' mana cost
        if (type == PartType::RuinCache) { // (#2072) its variant is its power opener's id (Sync sends only those)
            const CacheOpener* o = i < L.machineVariant.size() ? CacheOpener_Find(L.machineVariant[i]) : nullptr;
            m.variant = -1;
            m.lockEU = o ? (int)std::min<long long>(o->eu, INT32_MAX) : 0; m.lockCap = o ? o->capEUt : 0; m.lockVolts = o ? o->minVolts : 0;
        }
        if (i < L.machineDrill.size() && L.machineDrill[i].drill) { // (#2071)
            const LayoutMsg::Drill& d = L.machineDrill[i];
            if (m.deposit != d.deposit) { if (m.deposit && m.depBudget > 0) depositLeft[{ L.body, m.deposit }] += m.depBudget; m.depBudget = 0; m.gradeCarry = 0; } // (the old deposit's grant goes back)
            m.drill = true; m.deposit = d.deposit; m.depositPool = d.pool; m.depGrade = d.grade; m.drillHead = d.head; m.drillSpacing = d.spacing;
        } else if (m.drill) { m.drill = false; m.deposit = 0; m.depBudget = 0; }
        // A loaded save's contents arrive before the layout: apply them once.
        auto pend = pendingStates.find({ L.body, L.plot, part });
        if (pend != pendingStates.end()) {
            const auto& s = pend->second; // recipe progress energy fuelEU, then "in" item count pairs, then "out" pairs
            size_t k = 0;
            auto num = [&]() { return k < s.size() ? atoi(s[k++].c_str()) : 0; };
            m.recipe = num(); m.progress = num(); m.energy = num(); m.fuelEU = num();
            if (m.recipe < 0 || m.recipe >= (int)tables.recipes.size() || tables.recipes[m.recipe].machine != m.type) m.recipe = -1; // (#3001) a saved index out of range or another machine's recipe
            const int nin = num();
            for (int j = 0; j < nin && k + 1 < s.size(); ++j) {
                const std::string tok = s[k]; const size_t bar = tok.find('|'); // (#1446 2b) "name|record": one item with its own data
                const int item = tables.item(bar == std::string::npos ? tok : tok.substr(0, bar)); const double a = atof(s[k + 1].c_str()); k += 2;
                if (bar != std::string::npos) {
                    for (int q = 0; q < InSlots(m); ++q) if (Empty(m.in[q])) { m.in[q] = Stack{}; m.in[q].item = item; m.in[q].count = 1; m.in[q].data = tok.substr(bar + 1); break; }
                    continue;
                }
                const int c = (int)a, centi = (int)lround((a - c) * 100.0); AddItems(m.in.data(), InSlots(m), item, c); if (centi > 0) AddCenti(m.in.data(), InSlots(m), item, std::min(centi, 99)); // (#1102) "2.50": a fraction
            }
            const int nout = num();
            for (int j = 0; j < nout && k + 1 < s.size(); ++j) {
                const std::string tok = s[k]; const size_t bar = tok.find('|'); // (#1446 2c) "name|record" in an output too
                const int item = tables.item(bar == std::string::npos ? tok : tok.substr(0, bar)); const int c = atoi(s[k + 1].c_str()); k += 2;
                if (bar != std::string::npos) { for (int q = 0; q < kSlots; ++q) if (m.out[q].count <= 0) { m.out[q] = Stack{}; m.out[q].item = item; m.out[q].count = 1; m.out[q].data = tok.substr(bar + 1); break; } continue; }
                AddItems(m.out, kSlots, item, c);
            }
            // Then tagged extras: "f item count" (the fuel slot), "w litres", "h heat".
            while (k < s.size()) {
                const std::string tag = s[k++];
                if (tag == "f" && k + 1 < s.size()) { m.fuel.item = tables.item(s[k]); m.fuel.count = atoi(s[k + 1].c_str()); k += 2; }
                else if (tag == "w") m.water = num();
                else if (tag == "ph") m.pumpHeld = (int)std::clamp<int64_t>(num(), 0, kPumpUnitHeld - 1); // (#6371)
                else if (tag == "placer" && k < s.size()) m.placer = s[k++]; // (#3361) the placing player's uuid
                else if (tag == "h") m.heat = num();
                else if (tag == "st") m.status = (MachineStatus)std::clamp(num(), 0, (int)MachineStatus::NoAnchor); // a saved status, as hashed
                else if (tag == "fire") m.fire = (uint8_t)std::clamp(num(), 0, 2); // (#1103)
                else if (tag == "alt" && k < s.size()) { // (#2072) its chosen alternate (gone from the data: none)
                    auto at = std::find(altIds.begin(), altIds.end(), s[k++]);
                    m.alt = at == altIds.end() ? -1 : (int)(at - altIds.begin());
                }
                else if (tag == "mode") m.mode = (uint8_t)std::clamp(num(), 0, 1); // (#1271 L6c)
                else if (tag == "pick" && k < s.size()) m.pick = tables.item(s[k++]); // (#1271 L6c) a player's recipe choice
                else if (tag == "rn" && k < s.size()) { // (#3001) an index naming another recipe (rows shifted) is dropped
                    const int want = tables.item(s[k++]);
                    if (m.recipe < 0 || m.recipe >= (int)tables.recipes.size() || tables.recipes[m.recipe].out.empty() || tables.recipes[m.recipe].out[0].item != want) { m.recipe = -1; m.progress = 0; }
                }
                else if (tag == "dis") { m.disSlot = std::clamp(num(), -1, kSlots - 1); m.progress = std::max(0, num()); m.recipe = -1; } // (#1427 L7c)
                else if (tag == "gc") m.gradeCarry = std::clamp(num(), 0, 99); // (#2071)
                else if (tag == "drng" && k < s.size()) m.disRng = (uint32_t)strtoul(s[k++].c_str(), nullptr, 10);
                else if (tag == "dc" && k + 1 < s.size()) { const int id = tables.item(s[k]); m.disCarry[id] = std::clamp(atoi(s[k + 1].c_str()), 0, 99); k += 2; }
                else if (tag == "cc" && k + 1 < s.size()) { const int id = tables.item(s[k]); m.chanceCarry[id] = std::clamp(atoi(s[k + 1].c_str()), 0, kChanceUnit - 1); k += 2; } // (#2211)
                else if (tag == "fr" && k + 1 < s.size()) { const int i = atoi(s[k].c_str()); if (i >= 0 && i < InSlots(m)) m.in[i].freshLeft = atoll(s[k + 1].c_str()); k += 2; }
                else if (tag == "sum") ps->loadedSummary = true; // (#1302) it was in the summary sim: its caps follow
                else if (tag == "cap" && k + 2 < s.size()) { // a cap, kept only if that recipe is still this machine's with that output
                    const int r = atoi(s[k].c_str()); const std::string out = s[k + 1]; const int c = atoi(s[k + 2].c_str()); k += 3;
                    if (r >= 0 && r < (int)tables.recipes.size() && tables.recipes[r].machine == type && !tables.recipes[r].out.empty() && tables.name(tables.recipes[r].out[0].item) == out) m.nearCap[r] = c;
                }
                else if (tag == "ecap" && k < s.size()) m.nearEuCap = atoll(s[k++].c_str());
                else if (tag == "mbjob" && k + 2 < s.size()) { // (#1429 PR 4) a controller's job: recipe (checked by its first output), progress
                    const int r = atoi(s[k].c_str()); const std::string out = s[k + 1]; const int p = atoi(s[k + 2].c_str()); k += 3;
                    if (r >= 0 && r < (int)tables.recipes.size() && !tables.recipes[r].out.empty() && tables.name(tables.recipes[r].out[0].item) == out) { Machine::MbJob j; j.recipe = r; j.progress = std::max(0, p); m.jobs.push_back(j); }
                }
                else if (tag == "mbluck" && k + 1 < s.size()) { // (#2253) the last job's won outputs by chance
                    const int id = tables.item(s[k]); const int n = atoi(s[k + 1].c_str()); k += 2;
                    if (!m.jobs.empty() && id >= 0 && n > 0) { Stack w; w.item = id; w.count = n; m.jobs.back().lucky.push_back(w); }
                }
            }
            // Saves from before the fuel slot (#194) kept fuel in the inputs: move fuel no recipe of this machine wants
            // into the fuel slot (#229 review), so an old boiler or furnace still burns it.
            if (HasFuelSlot(m.type))
                for (int j = 0; j < InSlots(m); ++j) {
                    Stack& st = m.in[j];
                    if (st.count <= 0 || !Plain(st) || !IsFuel(Def(m.type), st.item) || RecipeWants(m, st.item)) continue;
                    if (m.fuel.count > 0 && m.fuel.item != st.item) continue;
                    const int k = std::min(st.count, tables.cap(st.item) - m.fuel.count);
                    m.fuel.item = st.item; m.fuel.count += k; st.count -= k;
                    if (!st.count) st.item = -1;
                }
            pendingStates.erase(pend);
        }
        // (#3839 C1b) A carried machine arrives: its state replaces the layout's; the layout keeps geometry and
        // config; a type mismatch stays pending. BuildNets resets the refs.
        auto mv = pendingMoved.find({ L.body, L.plot, part });
        if (mv != pendingMoved.end() && mv->second.type == type) {
            const Machine laid = m;
            m = std::move(mv->second);
            pendingMoved.erase(mv);
            m.part = part; // (#5426) it may arrive under another index
            m.cells = laid.cells; m.orient = laid.orient; m.variant = laid.variant; m.tier = laid.tier; m.hatch = laid.hatch;
            m.lockEU = laid.lockEU; m.lockCap = laid.lockCap; m.lockVolts = laid.lockVolts;
            m.dirty = true; m.asleep = false;
        }
        byPart[part] = (int)next.size();
        next.push_back(std::move(m));
    }
    lap(applyMs[kApMachines]);
    // Machines gone from the layout (the part was removed, or replaced by another kind): what they
    // held goes back to the player instead of vanishing with them.
    for (const Machine& old : ps->machines) {
        auto kept = byPart.find(old.part);
        if (kept != byPart.end() && next[kept->second].type == old.type) continue;
        // (#1254) fluid (essence) is not an item: it is lost with its vessel. (#1629) Every stack comes back exactly: a fraction
        // (0.5 dirt in a chest, #1102: it was skipped, and 2.5 came back as 2) and an item's own record (#1446).
        auto refund = [&](const Stack& s) {
            if (Empty(s) || tables.fluid(s.item)) return;
            ItemOut r; r.item = s.item; r.count = s.count; r.to = L.refundTo; r.centi = s.centi; r.data = s.data;
            refunds.push_back(r);
        };
        if (old.pumpHeld > 0) { std::lock_guard<std::mutex> v(viewMutex); pumpHeldRemoved += old.pumpHeld; } // (#6371) as a tank's water: gone with it
        for (int i = 0; i < InSlots(old); ++i) refund(old.in[i]);
        for (int i = 0; i < kSlots; ++i) refund(old.out[i]);
        refund(old.fuel);
        for (const Machine::MbJob& j : old.jobs) // (#1429 PR 4) a controller's running recipes: the inputs they claimed
            if (j.recipe >= 0) for (const Stack& s : tables.recipes[j.recipe].in) refund(s);
    }
    ps->machines = std::move(next);
    RebuildRegions(*ps); // (#4876 step 1) follows the new machine list
    ps->drills.clear(); // (#2071)
    for (size_t i = 0; i < ps->machines.size(); ++i) if (ps->machines[i].drill) ps->drills.push_back((int)i);
    // (#1429 PR 4) The formed structures: each controller's machine, parallel, tier and hatches (machine indices); the rest
    // unformed (they keep their jobs, which wait). The output hatches' reservations are their users' jobs' (a job whose
    // hatch is gone reserves again when it finishes).
    ps->hasStructures = !L.structures.empty();
    for (Machine& m : ps->machines) { m.mbFormed = false; m.mbHatches.clear(); m.reserved.clear(); }
    for (const LayoutMsg::Structure& s : L.structures) {
        const auto c = byPart.find(s.controller);
        if (c == byPart.end()) continue;
        Machine& m = ps->machines[c->second];
        if (m.type != PartType::MbController) continue;
        m.mbFormed = true; m.mbMachine = s.machine; m.mbParallel = std::max(1, s.parallel); m.tier = s.tier;
        for (int hp : s.hatches) { const auto h = byPart.find(hp); if (h != byPart.end() && ps->machines[h->second].type == PartType::MbHatch) m.mbHatches.push_back(h->second); }
    }
    for (Machine& m : ps->machines)
        for (Machine::MbJob& j : m.jobs) {
            std::vector<std::pair<int, Stack>> kept;
            for (auto& [hp, st] : j.res) {
                const auto h = byPart.find(hp);
                if (h == byPart.end() || ps->machines[h->second].hatch != kHatchItemOut) continue;
                Machine& hatch = ps->machines[h->second];
                hatch.reserved[st.item] += st.count;
                kept.push_back({ hp, st });
            }
            j.res = std::move(kept);
        }
    ps->hasCaches = false;
    for (const Machine& m : ps->machines) ps->hasCaches |= m.type == PartType::RuinCache;
    ForgetCacheCharges(L.body, L.plot); // (#2072) published again at its next tick
    if (!ps->nearPlayer) BeginMeasuring(*ps, tickCount.load()); // (#1261) a layout change while far measures again
    ps->byPart = std::move(byPart);
    lap(applyMs[kApGone]);
    if (!PatchNets(*ps, L)) BuildNets(*ps, L); // (#4876)
    Lap rest;
    BuildBelts(*ps, L); // (#1735 PR 3)
    rest(applyMs[kApBelts]);
    BuildTubes(*ps, L); // (#1695)
    BuildStorage(*ps, L); // (#3815)
    ps->tubeSync = TubeSync_Fits(ps->beltRuns, ps->belts, ps->tubeRuns, ps->tubes); ps->tubeSkipLogged = false;
    rest(applyMs[kApTubes]);
    ps->rot.Set(L.rotation); // (#1269)
    rest(applyMs[kApRotation]);
    ps->applied = std::make_shared<const LayoutMsg>(L); // (#4870)
    rest(applyMs[kApKeep]);
}

// (#3839, #5485) Sim thread, or under simMutex: carried machines and layouts in the order the main thread queued them. A
// layout queued before a move shows the plot as it was then: applied after a lift and a landing that reached the sim in the
// same tick, it took the parked state back and the next layout refunded it. Dropped plots go after the moves.
void ApplyCarried(const std::vector<MoveMachinesMsg>& moves, const std::vector<std::pair<uint64_t, uint32_t>>& drops, const std::vector<LayoutMsg>& layouts) {
    size_t next = 0;
    for (const MoveMachinesMsg& mv : moves) {
        while (next < std::min(mv.layoutsBefore, layouts.size())) ApplyLayout(layouts[next++]);
        ApplyMoveMachines({ mv });
    }
    ApplyDropPlots(drops);
    while (next < layouts.size()) ApplyLayout(layouts[next++]);
}

// (#2260) A large boiler takes water from its fluid input hatches into its own tank, and fuel it burns from its item input
// hatches into its fuel slot (one kind at a time, as a boiler), each in hatch order.
static void MbBoilerFill(PlotSim& ps, Machine& c) {
    const MachineDef& def = Def(c.mbMachine);
    for (int h : c.mbHatches) {
        Machine& hm = ps.machines[h];
        if (hm.hatch == kHatchFluidIn) {
            const int k = std::min(hm.water, WaterTankOf(c) - c.water);
            if (k > 0) { hm.water -= k; c.water += k; }
        } else if (hm.hatch == kHatchItemIn) {
            for (int s = 0; s < kSlots; ++s) {
                Stack& st = hm.in[s];
                if (st.count <= 0 || !IsFuel(def, st.item) || (c.fuel.count > 0 && c.fuel.item != st.item)) continue;
                const int k = std::min(st.count, tables.cap(st.item) - c.fuel.count);
                if (k <= 0) continue;
                c.fuel.item = st.item; c.fuel.count += k;
                st.count -= k; if (st.count == 0) st = Stack{};
                hm.dirty = true;
            }
        }
    }
}

// (#5966) One augmenting path for net k: it takes spare output of one of its boilers, or of another net's boiler while that
// net moves as much to a boiler of its own, and so on. Breadth first in net and boiler order (deterministic); false when
// no path is left. netPart[n][j]: what net n has asked of its boiler nets[n][j].
static bool FillSteam(const std::vector<std::vector<int>>& nets, const std::vector<std::vector<size_t>>& live,
                      std::vector<std::vector<long long>>& netPart, std::vector<long long>& spare, std::vector<long long>& asked,
                      std::vector<long long>& left, size_t k) {
    // how the search reached a net: from net `net`, which wants this net's boiler (its j-th is this net's mine-th)
    struct Step { int net = -1; size_t j = 0, mine = 0; };
    std::vector<Step> from(nets.size());
    std::vector<size_t> queue{ k };
    for (size_t at = 0; at < queue.size(); ++at) {
        const size_t x = queue[at];
        for (size_t j : live[x]) {
            const int b = nets[x][j];
            if (spare[b] > 0) {
                long long amount = std::min(left[k], spare[b]);
                for (size_t n = x; n != k; n = from[n].net) amount = std::min(amount, netPart[n][from[n].mine]);
                spare[b] -= amount; asked[b] += amount; netPart[x][j] += amount; left[k] -= amount;
                for (size_t n = x; n != k; n = from[n].net) { netPart[n][from[n].mine] -= amount; netPart[from[n].net][from[n].j] += amount; }
                return true;
            }
            for (size_t y = 0; y < nets.size(); ++y) {
                if (y == k || from[y].net >= 0) continue;
                for (size_t m : live[y])
                    if (nets[y][m] == b && netPart[y][m] > 0) { from[y] = { (int)x, j, m }; queue.push_back(y); break; }
            }
        }
    }
    return false;
}

// (#1269) Rotation before power: rotation machines with a recipe load their network, then one solve per plot.
void RotationStep(PlotSim& ps, int dt) {
    // (#1271 L3) Boilers: one with steam engines burns for the engines whose networks have work (shared equally), the rest
    // warm up and bank their fire; each engine turns at the share of a full boiler's steam it gets.
    std::vector<int> wanting(ps.machines.size(), 0);
    for (const Machine& m : ps.machines)
        if (Def(m.type).power == Power::Engine && m.boiler >= 0 && ps.rot.NetHasLoad(m.part)) ++wanting[m.boiler];
    // (#2260) large boilers take water and fuel from their hatches first: what follows looks at what they hold
    for (Machine& b : ps.machines) if (MbBoiler(b)) MbBoilerFill(ps, b);
    // (#5966) Steam asked of each boiler: its engines' first, then each pipe net's users fill the boilers' spare output (a
    // dry boiler has none), nets sharing a boiler making room for each other (FillSteam). What is still unmet is split over
    // the net's live boilers, so engines and users on one boiler share its steam by what each asked.
    std::vector<long long> asked(ps.machines.size(), 0);
    for (size_t i = 0; i < ps.machines.size(); ++i) asked[i] = (long long)wanting[i] * Rotation::kEngineSteamPerTick * dt;
    std::vector<long long> netAsk(ps.steamNets.size(), 0);
    for (SteamUser& u : ps.steamUsers) {
        if (u.machine >= 0) u.ask = ps.rot.NetHasLoad(ps.machines[u.machine].part) ? Def(ps.machines[u.machine].type).euOut : 0; // a turbine: only for work, as an engine
        u.got = 0;
        if (u.net >= 0) netAsk[u.net] += u.ask * dt;
    }
    std::vector<std::vector<long long>> netPart(ps.steamNets.size()); // of asked, per net and boiler
    std::vector<std::vector<size_t>> live(ps.steamNets.size());       // per net, its boilers that can burn
    std::vector<long long> spare(ps.machines.size(), 0);
    for (size_t k = 0; k < ps.steamNets.size(); ++k) {
        netPart[k].assign(ps.steamNets[k].size(), 0);
        if (netAsk[k] <= 0) continue;
        for (size_t j = 0; j < ps.steamNets[k].size(); ++j) {
            const int i = ps.steamNets[k][j];
            const Machine& b = ps.machines[i];
            const bool mb = MbBoiler(b);
            const MachineDef& def = Def(mb ? b.mbMachine : b.type);
            const int n = mb ? b.mbParallel : 1, heatMax = mb ? kMbBoilerHeatMax : kHeatMax;
            if (b.water < def.waterPerTick * n || (b.energy <= 0 && b.fuel.count <= 0)) continue;
            live[k].push_back(j);
            const long long can = (long long)def.euOut * n * dt * std::min(b.heat + dt, heatMax) / heatMax;
            spare[i] = std::max(0LL, can - asked[i]);
        }
    }
    std::vector<long long> left = netAsk;
    for (size_t k = 0; k < ps.steamNets.size(); ++k)
        while (left[k] > 0 && FillSteam(ps.steamNets, live, netPart, spare, asked, left, k)) {}
    for (size_t k = 0; k < ps.steamNets.size(); ++k)
        for (size_t l = 0; l < live[k].size(); ++l) {
            const long long more = left[k] / (long long)live[k].size() + ((long long)l < left[k] % (long long)live[k].size() ? 1 : 0);
            netPart[k][live[k][l]] += more; asked[ps.steamNets[k][live[k][l]]] += more;
        }
    std::vector<long long> steamOf(ps.machines.size(), 0);
    for (size_t i = 0; i < ps.machines.size(); ++i) {
        Machine& b = ps.machines[i];
        if (MbBoiler(b)) { // (#2260) a large boiler: `parallel` boilers' step
            steamOf[i] = GeneratorStep(b, Def(b.mbMachine), dt, asked[i], b.mbParallel, kMbBoilerHeatMax);
            continue;
        }
        const MachineDef& def = Def(b.type);
        if (def.power != Power::Steam) continue;
        steamOf[i] = GeneratorStep(b, def, dt, asked[i]);
    }
    // (#5966) each net's steam goes to its users in proportion to what they asked, the remainder to the first ones
    for (size_t k = 0; k < ps.steamNets.size(); ++k) {
        long long supply = 0;
        for (size_t j = 0; j < ps.steamNets[k].size(); ++j) {
            const int b = ps.steamNets[k][j];
            if (asked[b] > 0) supply += std::min(steamOf[b], asked[b]) * netPart[k][j] / asked[b];
        }
        if (supply <= 0) continue;
        long long left = supply;
        for (SteamUser& u : ps.steamUsers) if (u.net == (int)k) { u.got = supply * (u.ask * dt) / netAsk[k]; left -= u.got; }
        for (SteamUser& u : ps.steamUsers) if (left > 0 && u.net == (int)k && u.got < u.ask * dt) { ++u.got; --left; }
    }
    for (Machine& m : ps.machines) {
        if (Def(m.type).power != Power::Engine) continue;
        const bool wants = m.boiler >= 0 && ps.rot.NetHasLoad(m.part);
        // wanting x its share of what was asked of the boiler (with no pipe users: an equal share among the engines)
        const long long steam = wants ? steamOf[m.boiler] * (Rotation::kEngineSteamPerTick * dt) / std::max(1LL, asked[m.boiler]) : 0;
        const int rpm = (int)(steam * Rotation::kSteamEngine.rpm / std::max(1, Rotation::kEngineSteamPerTick * dt));
        ps.rot.SetSourceRpm(m.part, rpm);
        m.status = rpm > 0 ? MachineStatus::Working : m.boiler < 0 ? MachineStatus::NoFuel : !wants ? MachineStatus::NoLoad
                 : ps.machines[m.boiler].status == MachineStatus::NoWater ? MachineStatus::NoWater : MachineStatus::NoFuel;
    }
    for (const SteamUser& u : ps.steamUsers) { // (#5966) a turbine's speed is its share of the steam it asks for at full
        if (u.machine < 0) continue;
        Machine& m = ps.machines[u.machine];
        const int rpm = (int)(u.got * Rotation::kSteamTurbine.rpm / std::max(1, Def(m.type).euOut * dt));
        ps.rot.SetSourceRpm(m.part, rpm);
        bool dry = false;
        if (u.net >= 0) for (int b : ps.steamNets[u.net]) dry |= ps.machines[b].status == MachineStatus::NoWater;
        m.status = rpm > 0 ? MachineStatus::Working : u.net < 0 ? MachineStatus::NoFuel : u.ask <= 0 ? MachineStatus::NoLoad
                 : dry ? MachineStatus::NoWater : MachineStatus::NoFuel;
    }
    if (ps.rot.empty()) return;
    for (const Machine& m : ps.machines) {
        const Power p = Def(m.type).power;
        if (p == Power::Rotation) ps.rot.SetRunning(m.part, m.recipe >= 0);
        // (#1271 L3) a dynamo loads its shaft while its cable network wanted power last step
        else if (p == Power::Dynamo) ps.rot.SetRunning(m.part, m.powerNet >= 0 && m.powerNet < (int)ps.powerNets.size() && ps.powerNets[m.powerNet].demand > 0);
    }
    for (const Machine& m : ps.machines) // (#1271 L2) bellows blow (load their shaft) while their furnace has a recipe
        if (m.bellows >= 0 && m.bellows < (int)ps.machines.size() && m.recipe >= 0) ps.rot.SetRunning(ps.machines[m.bellows].part, true);
    ps.rot.Step(dt);
}

// (#1271 L2) A furnace's extra ticks of work from its bellows this step: up to one more a tick at the bellows' rated speed
// (doc: the bellows speed it up, not the yield), the fraction carried over in the bellows' own accumulator.
int BellowsTicks(PlotSim& ps, Machine& m, int dt) {
    if (m.bellows < 0 || m.bellows >= (int)ps.machines.size()) return 0;
    Machine& b = ps.machines[m.bellows];
    const int perm = std::min(1000, ps.rot.ProgressPermille(b.part)), acc = b.rotAcc + perm * dt;
    b.rotAcc = acc % 1000;
    b.status = perm > 0 ? MachineStatus::Working : MachineStatus::NoPower;
    return acc / 1000;
}

// (#1427 L7c) Disassembly: what taking a stack's item apart gives back (disassembly.h): a composed item by its record, else
// the index's entry. False if it is not taken apart.
static bool DisEntryOf(const Stack& s, DisassemblyEntry& e) {
    if (s.count <= 0 || s.item < 0 || tables.fluid(s.item)) return false;
    const std::string name = tables.name(s.item);
    if (!s.data.empty()) return Disassembly_Composed(name, s.data, e);
    const DisassemblyEntry* f = Disassembly_Find(name);
    if (!f) return false;
    e = *f;
    return true;
}
// Its forward recipe's overclock in this machine: from the item's tier, at least the assembler's first (a hand recipe or a
// tier-1 part is an LV job, not one 4 tiers under it)
static int DisSteps(const Machine& m, const DisassemblyEntry& e) { return std::max(0, MachineTiers_Steps(m.tier, std::max(e.tier, MachineTiers_First(m.type)))); }
static int JobEu(const Machine& m) {
    if (m.hatch == kHatchEnergy) return m.hatchDemand > 0 ? (int)std::min<long long>(m.hatchDemand, INT32_MAX) : -1; // (#1429 PR 4)
    if (m.type == PartType::MbController) return -1; // (its energy hatches draw for it)
    if (m.mode == 1) return m.disSlot >= 0 ? m.disEu : -1;
    return m.recipe >= 0 && m.progress < TicksOf(m, tables.recipes[m.recipe]) ? EuOf(m, tables.recipes[m.recipe]) : -1; // (#1847) a done craft waiting on full outputs draws nothing
}
// An assembler set to disassemble, one step: the first input it can take apart starts a job (the forward recipe's time and EU,
// overclocked); a finished job takes one item and gives back its parts at the tier yield, raw parts as hundredths carried in
// the machine, components rolled per unit. Every output must fit, or it waits (nothing rolled or taken).
// The first input it can take apart starts a job: its slot, time and EU. False: none.
static bool DisStartJob(Machine& m, DisassemblyEntry& e) {
    for (int si = 0; si < InSlots(m); ++si)
        if (DisEntryOf(m.in[si], e) && MachineTiers_YieldPercent(m.tier, e.tier) > 0) {
            const int st = DisSteps(m, e);
            m.disSlot = si; m.progress = 0; m.disTicks = MachineTiers_Ticks(e.ticks, st); m.disEu = MachineTiers_Eu(e.eu, st);
            m.disItem = m.in[si].item; m.disData = m.in[si].data;
            return true;
        }
    return false;
}
static void DisassembleStep(PlotSim& ps, Machine& m, int dt, long long& made, int& active) {
    DisassemblyEntry e;
    if (m.disSlot >= 0 && (m.disSlot >= InSlots(m) || !DisEntryOf(m.in[m.disSlot], e))) { m.disSlot = -1; m.progress = 0; } // taken out meanwhile
    if (m.disSlot >= 0 && m.disItem >= 0 && (m.in[m.disSlot].item != m.disItem || m.in[m.disSlot].data != m.disData)) { m.disSlot = -1; m.progress = 0; m.disTicks = 0; m.euCarry = 0; m.disItem = -1; } // (#3489) item changed
    if (m.disSlot < 0 && !DisStartJob(m, e)) { m.status = MachineStatus::Idle; m.asleep = true; return; } // nothing it takes apart: until items change
    if (m.disTicks <= 0) { const int st = DisSteps(m, e); m.disTicks = MachineTiers_Ticks(e.ticks, st); m.disEu = MachineTiers_Eu(e.eu, st); if (m.disItem < 0 && m.disSlot >= 0) { m.disItem = m.in[m.disSlot].item; m.disData = m.in[m.disSlot].data; } } // (after a load)
    if (m.progress < m.disTicks) {
        if (m.powerNet < 0) { m.status = MachineStatus::NoPower; return; }
        if (VoltsOf(m) < ps.powerNets[m.powerNet].voltage) { m.status = MachineStatus::Overvoltage; return; }
        int ticks = dt;
        if (m.disEu > 0) { const int eu = m.received + m.euCarry; ticks = eu / m.disEu; m.euCarry = eu % m.disEu; }
        m.progress = std::min(m.disTicks, m.progress + ticks);
        m.status = ticks > 0 ? MachineStatus::Working : MachineStatus::NoPower;
        if (ticks > 0) ++active;
    }
    if (m.progress < m.disTicks) return;
    if (m.disRng == 0) m.disRng = (uint32_t)WorkingKey(ps.body, ps.plot, m.part) | 1u; // seeded by the machine: the same run every time
    uint32_t rng = m.disRng;
    std::vector<DisassemblyGive> give;
    Disassembly_Give(e, MachineTiers_YieldPercent(m.tier, e.tier), rng, give);
    Stack trial[kSlots];
    std::copy(m.out, m.out + kSlots, trial);
    std::map<int, int> carry = m.disCarry;
    std::vector<std::pair<int, int>> whole;
    for (const DisassemblyGive& g : give) {
        const int id = tables.item(g.item);
        const int c = carry[id] + g.centi;
        carry[id] = c % 100;
        if (c >= 100) {
            if (AddItems(trial, kSlots, id, c / 100) > 0) { m.status = MachineStatus::OutputFull; return; }
            whole.push_back({ id, c / 100 });
        }
    }
    for (auto it = carry.begin(); it != carry.end();) it = it->second == 0 ? carry.erase(it) : std::next(it);
    Stack& src = m.in[m.disSlot];
    ps.stats.items[src.item].used.add(1);
    if (--src.count <= 0) src = Stack{};
    std::copy(trial, trial + kSlots, m.out);
    for (const auto& [id, n] : whole) { made += n; ps.stats.items[id].made.add(n); }
    m.disCarry = std::move(carry);
    m.disRng = rng;
    m.disSlot = -1; m.progress = 0; m.disTicks = 0; m.euCarry = 0; m.disItem = -1;
    // The next job now, so the next power split counts its demand (else one tick of "no power" between jobs)
    DisStartJob(m, e);
    m.dirty = true;
}

// (#2072) Sealed caches' lock charge (0..1) by (body, plot, part), as of their plot's last tick: the cache prompt reads it
// each frame, so it has its own lock (the sim holds simMutex for a whole tick; plots tick on several workers).
std::mutex cacheChargeMutex;
std::map<std::tuple<uint64_t, uint32_t, int>, float> cacheCharge;
void PublishCacheCharges(const PlotSim& ps) {
    std::lock_guard<std::mutex> lock(cacheChargeMutex);
    for (const Machine& m : ps.machines)
        if (m.type == PartType::RuinCache) cacheCharge[{ ps.body, ps.plot, m.part }] = m.lockEU > 0 ? std::min(1.0f, (float)m.energy / (float)m.lockEU) : 0.0f;
}
void ForgetCacheCharges(uint64_t body, uint32_t plot) { // a new layout: part indices may have moved
    std::lock_guard<std::mutex> lock(cacheChargeMutex);
    for (auto it = cacheCharge.begin(); it != cacheCharge.end();) it = std::get<0>(it->first) == body && std::get<1>(it->first) == plot ? cacheCharge.erase(it) : std::next(it);
}

// One step of dt ticks for a plot.
// (#1219, user 2026-11-22) The anvil's own jobs on a composed copy in its inputs, hammered as a recipe is (a player's strikes):
//   repair: with a unit of its head's material beside it (its ingot; any stone for a stone head): its wear down by half its
//           durability (GUESS, Progression tunes the costs in T2), the unit used;
//   a gem out: without that material, the last gem set comes out beside it, or breaks (25%, GUESS).
// The copy (and the gem) go to empty output slots. True if a copy is on it (its job ran, or waits): no recipe this tick.
constexpr int kAnvilJobTicks = 80;           // two strikes (GUESS)
// (#1613) The forge session. The player's smithing skill cap (Forge_Quality's skillCap): 130 (none) until the skill lands.
std::atomic<int> gSmithingSkillCap{ 130 };
std::atomic<int> gSmithRepair{ 0 }, gSmithSave{ 0 }; // (#3361) the local smith's perks
void ForgeReset(Machine& m) { m.forgePat = nullptr; m.forgePlan.clear(); m.forgePos = 0; m.forgeJob = -1; m.strokes = 0; m.quality = 100; m.playMoves.clear(); m.playing = m.finish = false; m.forgeCap = 0; m.forgeMoves = 0; }
void ForgeBegin(Machine& m, const ForgePattern* pat, int metalTier, int job) {
    ForgeReset(m);
    m.forgePat = pat; m.forgeJob = job; m.forgeT0 = tickCount.load(); m.forgeTier = metalTier;
    m.forge = Forge_Start(pat->ingots, kForgeHeatFull);
    m.forgePlan = Forge_Solve(*pat, metalTier);
}
// Plays the strokes the strikes queued (one each); when the plan is done (the Quick forge: at its first strike) the piece's
// quality is set on the machine. True once done.
bool ForgeStep(Machine& m, int metalTier) {
    bool done;
    if (m.playing) { // (#1613 slice 3) the player's strokes, in order; done when the player says so
        for (const ForgeMove& mv : m.playMoves) Forge_Apply(m.forge, mv, Forge_CoolRate(metalTier), metalTier, metalTier);
        m.playMoves.clear(); m.strokes = 0;
        done = m.finish;
        if (done) m.quality = Forge_Quality(m.forge, *m.forgePat, Forge_AnvilCap(m.anvilTier), m.forgeCap > 0 ? m.forgeCap : gSmithingSkillCap.load());
        return done;
    }
    const int before = m.forgePos;
    while (m.strokes > 0 && m.forgePos < (int)m.forgePlan.size()) {
        Forge_Apply(m.forge, m.forgePlan[m.forgePos++], Forge_CoolRate(metalTier), metalTier, metalTier);
        --m.strokes;
    }
    const bool played = m.forgePos > before;
    m.strokes = 0;
    done = m.quick ? played || m.forgePos >= (int)m.forgePlan.size() : m.forgePos >= (int)m.forgePlan.size();
    if (done) {
        const int skill = m.forgeCap > 0 ? m.forgeCap : gSmithingSkillCap.load();
        const int cap = std::min(Forge_AnvilCap(m.anvilTier), skill);
        m.quality = m.quick ? std::min(Forge_QuickQuality(), cap) : Forge_Quality(m.forge, *m.forgePat, Forge_AnvilCap(m.anvilTier), skill);
    }
    return done;
}
// How far along the work bar a session is: the whole bar only once done (the last tick is the finish).
int ForgeProgress(const Machine& m, bool done, int total) {
    return done ? total : (int)((long long)(total - 1) * m.forgePos / std::max<size_t>(1, m.forgePlan.size()));
}
constexpr int kGemBreakPercent = 25;         // GUESS
bool RepairMaterial(const std::string& head, int item) {
    const std::string n = tables.name(item);
    if (head == "stone") return ItemMatches("any_stone", n);
    return n == head + "_ingot" || n == head;
}
bool AnvilJob(PlotSim& ps, Machine& m, int& active) {
    int di = -1;
    for (int si = 0; si < InSlots(m); ++si) if (m.in[si].count > 0 && !Plain(m.in[si])) { di = si; break; }
    if (di < 0) { m.anvilJob = 0; if (m.forgeJob == -2) ForgeReset(m); return false; } // (#5123) the tool taken out ends its re-forge
    const std::string cls = tables.name(m.in[di].item);
    const ComposedStats st = Composed_Stats(cls, m.in[di].data);
    int mi = -1;
    // (#1613) set to re-forge (mode 1): its head's pattern forged again with a unit of the head's material (job 3)
    const ComposedClass* cc = Composed_Class(cls);
    std::string headPart = cc ? cc->headPart : std::string();
    for (char& ch : headPart) if (ch == ' ') ch = '_';
    const ForgePattern* reforgePat = m.mode == 1 && st.valid && cc ? Forge_PatternFor(headPart) : nullptr;
    if (st.valid && (st.wear > 0 || reforgePat))
        for (int si = 0; si < InSlots(m); ++si) if (si != di && m.in[si].count > 0 && Plain(m.in[si]) && RepairMaterial(st.head, m.in[si].item)) { mi = si; break; }
    const int job = mi >= 0 ? (reforgePat ? 3 : 1) : (!st.gems.empty() ? 2 : 0);
    if (job == 0) { if (m.forgeJob == -2) ForgeReset(m); m.anvilJob = 0; m.progress = 0; m.status = MachineStatus::Idle; return true; } // it waits to be taken back
    if (m.anvilJob != job) { m.anvilJob = (uint8_t)job; m.progress = 0; ForgeReset(m); }
    int ticks;
    if (job == 3) { // a session; the bar follows its strokes, the quality is set when they are done
        const int mt = Forge_MetalTier(st.head);
        if (m.forgeJob != -2 || m.forgePat != reforgePat) { ForgeBegin(m, reforgePat, mt, -2); }
        const bool done = ForgeStep(m, mt);
        ticks = std::max(0, ForgeProgress(m, done, kAnvilJobTicks) - m.progress);
        m.strike = 0;
    } else {
        ticks = std::min(m.strike, kAnvilJobTicks - m.progress);
        m.strike -= ticks; m.strokes = 0;
    }
    m.progress += ticks;
    if (m.progress < kAnvilJobTicks) { m.status = ticks > 0 ? MachineStatus::Working : MachineStatus::Idle; if (ticks > 0) ++active; return true; }
    int q1 = -1, q2 = -1;
    for (int q = 0; q < kSlots; ++q) if (m.out[q].count <= 0) { if (q1 < 0) q1 = q; else if (q2 < 0) q2 = q; }
    if (q1 < 0 || (job == 2 && q2 < 0)) { m.status = MachineStatus::OutputFull; return true; }
    std::string d = m.in[di].data;
    if (job == 1 || job == 3) {
        if (job == 1) d = ItemData::SetInt(d, "w", std::max(0, st.wear - st.durability / 2 - st.durability * (m.forgeCap > 0 ? m.smithRepair : gSmithRepair.load()) / 100));
        else { // (#1613) re-forged: the better of the old and the new quality, the wear reset, a unit of its material used
            const int q = std::max(st.qualityPct, m.quality);
            if (q != 100) d = ItemData::SetInt(d, "q", q);
            d = ItemData::SetInt(d, "w", 0);
            ForgeReset(m);
        }
        if (--m.in[mi].count <= 0 && m.in[mi].centi <= 0) m.in[mi] = Stack{};
    } else {
        std::string j;
        for (size_t g = 0; g + 1 < st.gems.size(); ++g) j += (j.empty() ? "" : ",") + st.gems[g];
        d = ItemData::Set(d, "j", j);
        // A roll from the plot, the part and the tick (deterministic: tests and replays agree)
        const uint32_t h = (uint32_t)(ps.plot * 2654435761u) ^ (uint32_t)(m.part * 40503u) ^ (uint32_t)(tickCount.load() * 2246822519u);
        if ((h >> 7) % 100 >= (uint32_t)kGemBreakPercent) { m.out[q2] = Stack{}; m.out[q2].item = tables.item(st.gems.back()); m.out[q2].count = 1; }
    }
    m.out[q1] = Stack{}; m.out[q1].item = m.in[di].item; m.out[q1].count = 1; m.out[q1].data = d;
    m.in[di] = Stack{};
    m.anvilJob = 0; m.progress = 0;
    m.status = MachineStatus::Working; ++active;
    m.dirty = true;
    return true;
}

// ---- (#1429 PR 4) Multiblocks: a formed structure is one machine, keyed by its controller ----
// It runs its machine's recipes (multiblocks.txt `machine`), up to its `parallel` at once, at its tier (overclocked as a single
// machine). A recipe claims all its inputs from the pooled item input hatches when it starts (never half-claimed) and
// reserves its outputs' room in the output hatches then, so a running recipe always finishes (the user, 2026-11-23). An
// electric one draws through its energy hatches: a shortfall slows its jobs evenly, and a shared hatch splits what it gets
// by its users' demand. Shared hatches: the controllers take turns to start, one recipe each a round, the one after the
// last to start going first (machine index order, the turn kept in the plot: deterministic).
static bool MbElectric(const Machine& c) { return Def(c.mbMachine).power == Power::Eu; }
static long long MbNeed(const Machine& c) { // EU a tick its unfinished jobs ask
    long long n = 0;
    for (const Machine::MbJob& j : c.jobs) { const Recipe& r = tables.recipes[j.recipe]; if (j.progress < TicksOf(c, r)) n += EuOf(c, r); }
    return n;
}
static void MbHatchesOf(const PlotSim& ps, const Machine& c, uint8_t kind, std::vector<int>& out) {
    out.clear();
    for (int h : c.mbHatches) if (ps.machines[h].hatch == kind) out.push_back(h);
}
// Its share of each energy hatch's demand: its need split evenly over its energy hatches (the remainder to the first).
static long long MbShareAt(const Machine& c, const std::vector<int>& energy, size_t k) {
    const long long need = MbNeed(c), n = (long long)energy.size();
    return need / n + ((long long)k < need % n ? 1 : 0);
}
// Before the power step: what each energy hatch asks its cables for.
void MbDemand(PlotSim& ps) {
    std::vector<int> eh;
    for (Machine& m : ps.machines) if (m.hatch == kHatchEnergy) { m.hatchDemand = 0; m.status = MachineStatus::Idle; }
    for (Machine& c : ps.machines) {
        c.mbEu = 0;
        if (c.type != PartType::MbController || !c.mbFormed || !MbElectric(c)) continue;
        MbHatchesOf(ps, c, kHatchEnergy, eh);
        for (size_t k = 0; k < eh.size(); ++k) ps.machines[eh[k]].hatchDemand += MbShareAt(c, eh, k);
    }
}
// After it: each user's share of what its energy hatches received (by its part of each hatch's demand).
void MbTakePower(PlotSim& ps) {
    std::vector<int> eh;
    for (Machine& c : ps.machines) {
        if (c.type != PartType::MbController || !c.mbFormed || !MbElectric(c)) continue;
        MbHatchesOf(ps, c, kHatchEnergy, eh);
        for (size_t k = 0; k < eh.size(); ++k) {
            const Machine& h = ps.machines[eh[k]];
            if (h.hatchDemand > 0 && h.received > 0) c.mbEu += (long long)h.received * MbShareAt(c, eh, k) / h.hatchDemand;
        }
    }
}
// Reserve room for recipe r's outputs and the job's lucky ones in c's output hatches (an output may spread over several),
// against what is in them and already reserved. False (nothing reserved) when it does not all fit.
static bool MbReserve(PlotSim& ps, const Machine& c, const Recipe& r, Machine::MbJob& job) {
    std::vector<int> outs;
    MbHatchesOf(ps, c, kHatchItemOut, outs);
    std::map<int, std::map<int, int>> res; // hatch machine -> its reservations with this job's
    std::vector<std::pair<int, Stack>> plan;
    std::vector<Stack> all = r.out;
    all.insert(all.end(), job.lucky.begin(), job.lucky.end());
    for (const Stack& s : all) {
        int left = s.count;
        for (int h : outs) {
            if (left <= 0) break;
            auto rh = res.find(h);
            if (rh == res.end()) rh = res.emplace(h, ps.machines[h].reserved).first;
            Stack trial[kSlots];
            std::copy(ps.machines[h].out, ps.machines[h].out + kSlots, trial);
            bool over = false;
            for (const auto& [item, n] : rh->second) over |= AddItems(trial, kSlots, item, n) > 0;
            if (over) continue;
            const int after = AddItems(trial, kSlots, s.item, left);
            if (after == left) continue;
            Stack put; put.item = s.item; put.count = left - after;
            rh->second[s.item] += put.count;
            plan.push_back({ ps.machines[h].part, put });
            left = after;
        }
        if (left > 0) return false;
    }
    for (auto& [h, m] : res) ps.machines[h].reserved = m;
    job.res = std::move(plan);
    return true;
}
// Start one recipe in c if its pooled inputs allow it and its outputs' room can be reserved. outFull: one had its inputs but
// no room.
static bool MbStart(PlotSim& ps, Machine& c, bool& outFull) {
    std::vector<int> ins;
    MbHatchesOf(ps, c, kHatchItemIn, ins);
    auto pooled = [&](int item) { int n = 0; for (int h : ins) n += CountItems(ps.machines[h].in.data(), kSlots, item); return n; };
    // (#3005) The chosen alternate first, as a single machine does (#2072); another alternate's rows never run, and the
    // base rows are the fallback when the chosen one's inputs are short. pass 0: the chosen rows; pass 1: the base rows.
    for (int pass = 0; pass < 2; ++pass)
        for (int ri : recipesOf[(int)c.mbMachine]) {
            const Recipe& r = tables.recipes[ri];
            if (MachineTiers_Steps(c.tier, r.tier) < 0 || RecipeLocked(r) || r.in.empty()) continue;
            if (pass == 0 ? !(c.alt >= 0 && r.alt == c.alt) : r.alt >= 0) continue;
            bool have = true;
            for (const Stack& s : r.in) have &= pooled(s.item) >= s.count;
            if (!have) continue;
            Machine::MbJob job; job.recipe = ri;
            // (#2253) outputs by chance: rolled against the controller's carry as a single machine rolls them (#2211), the
            // carry kept only if the job starts
            std::map<int, int> carry = c.chanceCarry;
            for (const Stack& s : r.chance) {
                const int u = carry[s.item] + s.count;
                carry[s.item] = u % kChanceUnit;
                if (u >= kChanceUnit) { Stack w; w.item = s.item; w.count = u / kChanceUnit; job.lucky.push_back(w); }
            }
            if (!MbReserve(ps, c, r, job)) { outFull = true; continue; }
            if (!r.chance.empty()) { for (auto it = carry.begin(); it != carry.end();) it = it->second == 0 ? carry.erase(it) : std::next(it); c.chanceCarry = std::move(carry); }
            for (const Stack& s : r.in) { // claimed now, from the hatches in order
                int need = s.count;
                for (int h : ins) {
                    if (need <= 0) break;
                    Machine& hm = ps.machines[h];
                    const int k = std::min(need, CountItems(hm.in.data(), kSlots, s.item));
                    if (k <= 0) continue;
                    TakeItems(hm.in.data(), kSlots, s.item, k);
                    need -= k; hm.dirty = true;
                }
            }
            c.jobs.push_back(std::move(job));
            return true;
        }
    return false;
}
// The structures' work this step: jobs progress and finish into their reserved room, then the controllers take turns to start.
void MbStep(PlotSim& ps, int dt, long long& made, int& active) {
    std::vector<int> ctl;
    for (size_t i = 0; i < ps.machines.size(); ++i) if (ps.machines[i].type == PartType::MbController && !MbBoiler(ps.machines[i])) ctl.push_back((int)i); // (#2260 a large boiler steps in RotationStep)
    if (ctl.empty()) return;
    std::vector<bool> worked(ctl.size(), false), full(ctl.size(), false);
    for (size_t q = 0; q < ctl.size(); ++q) {
        Machine& c = ps.machines[ctl[q]];
        if (!c.mbFormed) continue;
        int unfinished = 0;
        for (const Machine::MbJob& j : c.jobs) unfinished += j.progress < TicksOf(c, tables.recipes[j.recipe]);
        int k = 0;
        for (Machine::MbJob& j : c.jobs) {
            const Recipe& r = tables.recipes[j.recipe];
            const int rTicks = TicksOf(c, r), rEu = EuOf(c, r);
            if (j.progress >= rTicks) continue;
            int ticks = dt;
            if (MbElectric(c) && rEu > 0) { // its even share of the EU its hatches passed it (the remainder to the first)
                const long long share = c.mbEu / unfinished + (k == 0 ? c.mbEu % unfinished : 0);
                ++k;
                const long long eu = share + j.euCarry;
                ticks = (int)std::min<long long>(eu / rEu, rTicks);
                j.euCarry = (int)(eu % rEu);
                if (share > 0) worked[q] = true; // (EU short of a whole tick still works: slowed, not stopped)
            }
            j.progress = std::min(rTicks, j.progress + ticks);
            if (ticks > 0) worked[q] = true;
        }
        for (size_t ji = 0; ji < c.jobs.size();) {
            Machine::MbJob& j = c.jobs[ji];
            const Recipe& r = tables.recipes[j.recipe];
            if (j.progress < TicksOf(c, r)) { ++ji; continue; }
            // A job loaded from a save, or whose hatch was removed, reserves its room now (or waits for it).
            bool held = !j.res.empty();
            for (const auto& [hp, st] : j.res) { const auto h = ps.byPart.find(hp); held &= h != ps.byPart.end() && ps.machines[h->second].hatch == kHatchItemOut; }
            if (!held) {
                for (const auto& [hp, st] : j.res) { const auto h = ps.byPart.find(hp); if (h != ps.byPart.end()) { auto& rv = ps.machines[h->second].reserved; if ((rv[st.item] -= st.count) <= 0) rv.erase(st.item); } }
                j.res.clear();
                if (!MbReserve(ps, c, r, j)) { full[q] = true; ++ji; continue; }
            }
            for (const auto& [hp, st] : j.res) {
                Machine& h = ps.machines[ps.byPart.at(hp)];
                if ((h.reserved[st.item] -= st.count) <= 0) h.reserved.erase(st.item);
                AddItems(h.out, kSlots, st.item, st.count);
                h.dirty = true;
            }
            for (const Stack& s : r.out) { made += s.count; ps.stats.items[s.item].made.add(s.count); if (ps.completed.size() < 4096) ps.completed.emplace_back(s.item, s.count); }
            for (const Stack& s : j.lucky) { made += s.count; ps.stats.items[s.item].made.add(s.count); if (ps.completed.size() < 4096) ps.completed.emplace_back(s.item, s.count); }
            for (const Stack& s : r.in) ps.stats.items[s.item].used.add(s.count);
            ++c.crafts[j.recipe];
            c.jobs.erase(c.jobs.begin() + (std::ptrdiff_t)ji);
        }
    }
    // Starts: rounds of one recipe per controller, from the one after the last to start.
    for (bool any = true; any;) {
        any = false;
        const int n = (int)ctl.size(), first = ps.mbRR % n;
        for (int s = 0; s < n; ++s) {
            const int q = (first + s) % n;
            Machine& c = ps.machines[ctl[q]];
            if (!c.mbFormed || (int)c.jobs.size() >= c.mbParallel) continue;
            bool outFull = false;
            if (MbStart(ps, c, outFull)) { any = true; ps.mbRR = (q + 1) % n; }
            else if (outFull) full[q] = true;
        }
    }
    for (size_t q = 0; q < ctl.size(); ++q) {
        Machine& c = ps.machines[ctl[q]];
        c.status = !c.mbFormed ? MachineStatus::Idle : worked[q] ? MachineStatus::Working : full[q] ? MachineStatus::OutputFull
                 : MbElectric(c) && !c.jobs.empty() ? MachineStatus::NoPower : MachineStatus::Idle;
        if (worked[q]) ++active;
    }
}

// One item into dst from a conveyor network or a belt; false when it doesn't take it or has no room. A chest stores it; a
// machine keeps a buffer of kFeedMax (fuel counted), fuel goes to its fuel slot and a water bucket into a boiler's tank
// (its empty bucket to the outputs, so that needs room). Marks dst dirty (#1214: new input, it looks again next tick).
bool FeedOne(Machine& dst, int item) {
    if (!AcceptsIn(dst, item)) return false;
    bool moved = false;
    if (dst.type == PartType::Chest) moved = AddItems(dst.in.data(), kChestSlots, item, 1) == 0;
    else if (CountItems(dst.in.data(), kSlots, item) + (dst.fuel.item == item ? dst.fuel.count : 0) < kFeedMax && // a buffer, fuel too (#566)
             !(item == WaterBucketItem() && Def(dst.type).waterPerTick > 0 && !RoomFor(dst.out, kSlots, BucketItem()))) { // the empty bucket needs an output slot (#229 review)
        int buckets = 0;
        if (InsertInto(dst, item, 1, false, buckets) == 0) { moved = true; if (buckets > 0) AddItems(dst.out, kSlots, BucketItem(), buckets); }
    }
    if (moved) dst.dirty = true;
    return moved;
}

// (#4871) One pass of a conveyor network: the first source output (cyclic from net.rr, then slot order) that some other machine
// takes moves one item to the first such machine in cyclic order after the source. Within a pass nothing changes until the
// move, and whether a machine takes an item depends on that machine and the item alone, so each item's takers are found once
// (net positions, ascending) and only they are tried, in the same cyclic order: an item nobody takes costs one acceptance
// scan instead of a try per machine. The cost scales with the number of takers, not with n; when many takers are all full, each
// source slot still tries every taker (O(sources x takers)) and this change does not improve that case. Returns whether an item
// moved. net.feedTries counts the checks (a test counter).
bool ItemNetPass(PlotSim& ps, Net& net) {
    const int n = (int)net.machines.size();
    std::map<int, std::vector<int>> takers; // item -> positions in net.machines of the machines that take it
    for (int s = 0; s < n; ++s) {
        const int sp = (net.rr + s) % n;
        Machine& src = ps.machines[net.machines[sp]];
        const bool chest = src.type == PartType::Chest;
        Stack* from = chest ? src.in.data() : src.out;
        const int fromN = chest ? kChestSlots : kSlots;
        for (int i = 0; i < fromN; ++i) {
            if (from[i].count <= 0 || !Plain(from[i])) continue; // (#1446) conveyors never move an item with data (TakeItems skips it: it would copy)
            const int item = from[i].item;
            auto it = takers.find(item);
            if (it == takers.end()) {
                it = takers.emplace(item, std::vector<int>()).first;
                for (int p = 0; p < n; ++p) { ++net.feedTries; if (AcceptsIn(ps.machines[net.machines[p]], item)) it->second.push_back(p); }
            }
            const std::vector<int>& tk = it->second;
            const size_t first = (size_t)(std::upper_bound(tk.begin(), tk.end(), sp) - tk.begin()); // the first taker after the source, then wrapping round
            for (size_t k = 0; k < tk.size(); ++k) {
                Machine& dst = ps.machines[net.machines[tk[(first + k) % tk.size()]]];
                if (&dst == &src || (chest && dst.type == PartType::Chest)) continue;
                ++net.feedTries;
                if (FeedOne(dst, item)) { TakeItems(from, fromN, item, 1); return true; }
            }
        }
    }
    return false;
}
#ifdef RAYLIBGAME_UNIT_TESTS
bool itemNetLegacy = false; // (#4871 test) run the pre-#4871 scan instead, to compare
bool ItemNetPassLegacy(PlotSim& ps, Net& net);
#endif

// (#1735 PR 3) Belts, dt ticks: each tick every loader (in line order) puts one item from its machine's outputs (a chest: its
// contents) onto its line's start when there is room, then the lines move (Belt_Step, line order) and the front items go
// into their sink machines. Deterministic: integer positions, fixed orders, no time.
void StepBelts(PlotSim& ps, int dt, std::vector<BeltSyncStep>& recs, std::vector<uint32_t>& sums) {
    for (int t = 0; t < dt; ++t) {
        BeltSyncStep unused;
        BeltSyncStep& rec = ps.beltRecord ? recs[t] : unused; // (#1735 PR 4) what a client replays: wakes, loads, takes
        if (ps.beltRecord) { rec.wakes = std::move(ps.beltWakes); ps.beltWakes.clear(); }
        for (size_t k = 0; k < ps.beltLoads.size(); ++k) {
            const auto [li, mi] = ps.beltLoads[k];
            BeltLine& line = ps.belts[li];
            if (ps.beltLoaderIdle[k]) { // (#4877) idle: rescan when the line woke or the source changed (dirty may be set after the dirty pass)
                if (line.asleep && !ps.machines[mi].dirty) continue;
                ps.beltLoaderIdle[k] = 0;
            }
            if (!Belt_HasRoom(line, 0)) continue;
            Machine& src = ps.machines[mi];
            const bool chest = src.type == PartType::Chest;
            Stack* from = chest ? src.in.data() : src.out;
            const int fromN = chest ? kChestSlots : kSlots;
            bool loaded = false;
            for (int i = 0; i < fromN; ++i) {
                if (from[i].count <= 0 || !Plain(from[i])) continue; // (#1446) an item with data stays (one lane of plain ids)
                const int item = from[i].item;
                if (Belt_TryInsert(line, item, 0)) {
                    TakeItems(from, fromN, item, 1); src.dirty = true; loaded = true;
                    if (ps.beltRecord) rec.loads.push_back({ li, item });
                }
                break;
            }
            if (!loaded) ps.beltLoaderIdle[k] = 1; // (#4877) the scan found nothing to load
        }
        Belt_Step(ps.belts, [&ps](int sink, int item) { return sink >= 0 && sink < (int)ps.machines.size() && FeedOne(ps.machines[sink], item); },
                  ps.beltRecord ? &rec.takes : nullptr);
        if (ps.beltRecord) sums[t] = Belt_PlotChecksum(ps.belts);
    }
}

// (#1695) Would FeedOne take one of the item now (the same rules, tried on a copy so nothing moves).
static bool CanFeed(const Machine& m, int item) {
    if (!AcceptsIn(m, item)) return false;
    if (m.type == PartType::Chest) return RoomFor(m.in.data(), kChestSlots, item);
    Machine probe = m;
    return FeedOne(probe, item);
}

// (#3815) Storage interfaces, dt ticks: per network in build order, interfaces in ps.storageIfaces order, at most one
// transfer per interface per tick. A network whose controller is unpowered or overvoltage moves nothing.
void StepStorage(PlotSim& ps, int dt) {
    for (int t = 0; t < dt; ++t) {
        std::unordered_set<int> touched; // partners already used this tick
        for (size_t ni = 0; ni < ps.storageNets.size(); ++ni) {
            if (ni >= ps.storageCtrl.size() || ps.storageCtrl[ni] < 0 || ps.storageCtrl[ni] >= (int)ps.machines.size()) continue;
            const Machine& ctrl = ps.machines[ps.storageCtrl[ni]];
            if (ctrl.powerNet < 0 || ctrl.powerNet >= (int)ps.powerNets.size() || VoltsOf(ctrl) < ps.powerNets[ctrl.powerNet].voltage || ctrl.received <= 0) continue; // (#3815) unfuelled: no share this tick, move nothing
            StorageNetwork& net = ps.storageNets[ni];
            for (size_t idx = 0; idx < ps.storageIfaces.size(); ++idx) {
                const auto& [ifaceNet, ifaceMi] = ps.storageIfaces[idx];
                if (ifaceNet != (int)ni || ifaceMi < 0 || ifaceMi >= (int)ps.machines.size()) continue;
                const int partner = idx < ps.storagePartners.size() ? ps.storagePartners[idx] : -1; // precomputed in BuildStorage
                if (partner < 0 || partner >= (int)ps.machines.size() || touched.count(partner)) continue;
                touched.insert(partner);
                Machine& m = ps.machines[partner];
                const bool chest = m.type == PartType::Chest;
                bool pushed = false;
                Stack* from = chest ? m.in.data() : m.out;
                const int fromN = chest ? kChestSlots : kSlots;
                for (int i = 0; i < fromN && !pushed; ++i) {
                    if (from[i].count <= 0 || !Plain(from[i])) continue;
                    if (Storage_Insert(net, from[i].item, 1) > 0) { TakeItems(from, fromN, from[i].item, 1); m.dirty = true; pushed = true; }
                    break; // only the first non-empty Plain slot is tried
                }
                if (pushed || chest) continue; // chests import-only
                for (const auto& [item, count] : Storage_Contents(net)) {
                    if (count <= 0 || !CanFeed(m, item)) continue;
                    if (Storage_Remove(net, item, 1) > 0) FeedOne(m, item);
                    break; // first ascending item only
                }
            }
        }
    }
}

// (#1695) Tubes, dt ticks, as StepBelts: each loader (line order) sends one item with a destination that takes it now (the
// nearest; round-robin among ties; never back into its source), else the item waits in the source. Then the lines move.
// What is already on its way is not counted: a destination that fills up leaves those waiting in the tube.
void StepTubes(PlotSim& ps, int dt, std::vector<BeltSyncStep>& recs, std::vector<uint32_t>& sums) {
    auto machineOf = [&ps](int part) -> Machine* {
        const auto it = ps.byPart.find(part);
        return it == ps.byPart.end() ? nullptr : &ps.machines[it->second];
    };
    for (int t = 0; t < dt; ++t) {
        BeltSyncStep* rec = ps.beltRecord && ps.tubeSync ? &recs[t] : nullptr; // (#3814)
        if (rec) { rec->tubeWakes = std::move(ps.tubeWakes); ps.tubeWakes.clear(); }
        bool awake = false; // an idle loader looks again only while something in the tubes moves (or a machine changed)
        for (const TubeLine& l : ps.tubes) if (!l.asleep && !l.packets.empty() && l.wait == 0) { awake = true; break; } // (#5789) a held junction moves nothing
        for (size_t k = 0; k < ps.tubeLoads.size(); ++k) {
            const auto [li, mi] = ps.tubeLoads[k];
            TubeLine& line = ps.tubes[li];
            if (ps.tubeLoaderIdle[k] && !awake) continue;
            ps.tubeLoaderIdle[k] = 0;
            if (!Tube_HasRoom(line, 0)) continue;
            Machine& src = ps.machines[mi];
            const bool chest = src.type == PartType::Chest;
            Stack* from = chest ? src.in.data() : src.out;
            const int fromN = chest ? kChestSlots : kSlots;
            bool loaded = false;
            int tried = -1; // (a run of slots of one item asks once)
            for (int i = 0; i < fromN && !loaded; ++i) {
                if (from[i].count <= 0 || !Plain(from[i]) || from[i].item == tried) continue;
                const int item = tried = from[i].item;
                if (!Tube_FilterAccepts(line.filter, item)) continue;
                int cursor = ps.tubeSrcRR[li];
                const int to = Tube_ChooseDest(ps.tubes, li, item, cursor, [&](int part, int it) {
                    const Machine* m = machineOf(part);
                    return m && m != &src && CanFeed(*m, it);
                });
                if (to < 0 || !Tube_TryInsert(line, { item, 0, ps.tubes[to].sink }, 0)) continue;
                ps.tubeSrcRR[li] = cursor;
                if (rec) rec->tubeLoads.push_back({ li, item, ps.tubes[to].sink });
                TakeItems(from, fromN, item, 1); src.dirty = true; loaded = true;
            }
            if (!loaded) ps.tubeLoaderIdle[k] = 1;
        }
        TubeSync_Step(ps.tubes, [&](int part, int item) { Machine* m = machineOf(part); return m && FeedOne(*m, item); },
                      [&](int part, int item) { const Machine* m = machineOf(part); return m && CanFeed(*m, item); }, rec);
        if (rec) sums[t] = BeltSync_Checksum(sums[t], ps.tubes);
    }
}

// (#4875) Time per status by machine kind: one map lookup per distinct kind per call, not per machine per tick. The map
// stays (ordered: the stats view reads it); the per-kind row is cached by pointer (std::map nodes never move).
struct StatusCounter {
    PlotStats& st;
    std::array<std::array<long long, 8>*, (size_t)PartType::Count> row{};
    void add(const Machine& m, int dt) {
        std::array<long long, 8>*& r = row[(size_t)m.type];
        if (!r) r = &st.statusTicks[(int)m.type];
        (*r)[StatusSlot(m.status)] += dt;
    }
};
static void CountStatusTicks(PlotStats& st, const std::vector<Machine>& machines, int dt) {
    StatusCounter count{ st };
    for (const Machine& m : machines) count.add(m, dt);
}

// (#5016) Pick a recipe for a machine with none, as the machine pass does: the machine's chosen alternate first,
// then left to right as the slots are shown (#195), then file order. True if one was picked.
static bool PickRecipe(Machine& m) {
    auto inputsHere = [&](const Recipe& r) {
        for (const Stack& s : r.in) if (CountItems(m.in.data(), kSlots, s.item) < s.count) return false;
        return true;
    };
    auto usable = [&](const Recipe& r) {
        return r.machine == m.type && (r.alt < 0 || r.alt == m.alt) && (m.variant < 0 || (!r.out.empty() && r.out[0].item == m.variant)) && (m.pick < 0 || (!r.out.empty() && r.out[0].item == m.pick)) && MachineTiers_Steps(m.tier, r.tier) >= 0 && inputsHere(r) && !RecipeLocked(r); // (#1271 L6b) unlocked by research
    };
    if (m.alt >= 0) // (#2072) its chosen alternate first; with its inputs short, the base recipes as before
        for (int ri : recipesOf[(int)m.type])
            if (tables.recipes[ri].alt == m.alt && usable(tables.recipes[ri])) { m.recipe = ri; m.progress = 0; return true; }
    const std::vector<int>& mine = recipesOf[(int)m.type];
    for (int si = 0; si < InSlots(m) && m.recipe < 0; ++si) {
        if (m.in[si].count <= 0 || !RecipeWants(m, m.in[si].item)) continue;
        for (int ri : mine) {
            const Recipe& r = tables.recipes[ri];
            bool uses = false;
            for (const Stack& s : r.in) uses |= s.item == m.in[si].item;
            if (uses && usable(r)) { m.recipe = ri; m.progress = 0; return true; }
        }
    }
    for (size_t k = 0; k < mine.size() && m.recipe < 0; ++k)
        if (usable(tables.recipes[mine[k]])) { m.recipe = mine[k]; m.progress = 0; return true; }
    return false;
}

void TickPlot(PlotSim& ps, int dt, long long& made, int& active) {
    gCount = &ps.stats; // (#1199) BurnFuel counts into this plot
    Lap lap; // (#4876 step 0)
    if (timersOn) ps.phaseMs = {};
    MbDemand(ps); // (#1429 PR 4) what the energy hatches ask
    lap(ps.phaseMs[kPhMb]);
    RotationStep(ps, dt); // (#1269)
    lap(ps.phaseMs[kPhRotation]);
    // (#5016) An EU machine with no recipe yet (its last craft ended last tick) must draw power this tick, so pick
    // for it before the power pass, under the machine pass's gates; the machine pass picks for everything else.
    for (Machine& m : ps.machines) {
        if (m.recipe >= 0 || Def(m.type).power != Power::Eu || m.hatch == kHatchEnergy) continue;
        if (m.mode != 0 || m.fire == kFireOut || m.type == PartType::Anvil) continue;
        if (m.asleep && !m.dirty && sleepOn) continue; // asleep until items change (#1214)
        if (m.drill && (!m.deposit || m.tooClose || m.depBudget <= 0)) continue; // a blocked drill (#2071)
        PickRecipe(m);
    }
    // Power: generators burn fuel into EU at their voltage; batteries buffer; consumers on a network
    // above their voltage refuse it.
    for (Net& net : ps.powerNets) {
        long long supply = 0, demand = 0, batteryAvail = 0, batteryRoom = 0;
        for (int mi : net.machines) {
            Machine& m = ps.machines[mi];
            const MachineDef& def = Def(m.type);
            m.received = 0; m.reach = -1; m.canSend = -1;
            if (def.power == Power::Battery) {
                batteryAvail += std::min(m.energy, kBatteryRate * dt);
                batteryRoom += std::min(kBatteryCapacity - m.energy, kBatteryRate * dt);
            } else if (m.type == PartType::StorageController) { // (#3815) storage draw, before Power::Eu
                if (VoltsOf(m) < net.voltage) { m.status = MachineStatus::Overvoltage; continue; }
                for (size_t ni = 0; ni < ps.storageCtrl.size() && ni < ps.storageNets.size(); ++ni)
                    if (ps.storageCtrl[ni] == mi) demand += (long long)Storage_EuDraw(ps.storageNets[ni]) * dt;
            } else if (PowerOf(m) == Power::Eu) {
                if (VoltsOf(m) < net.voltage) { m.status = MachineStatus::Overvoltage; continue; }
                if (JobEu(m) >= 0) demand += (long long)JobEu(m) * dt;
            } else if (def.power == Power::Motor) { // (#1271 L3) a motor draws while its shaft network has work
                if (VoltsOf(m) < net.voltage) { m.status = MachineStatus::Overvoltage; continue; }
                if (ps.rot.NetHasLoad(m.part)) demand += (long long)Rotation::kMotorEuPerTick * dt;
            } else if (m.type == PartType::RuinCache) { // (#2072) a sealed cache's lock: at its voltage or more, up to its cap
                m.status = m.lockEU <= 0 || m.energy >= m.lockEU ? MachineStatus::Idle : net.voltage < m.lockVolts ? MachineStatus::NoPower : MachineStatus::Working;
                if (m.status == MachineStatus::Working) demand += std::min<long long>((long long)m.lockCap * dt, m.lockEU - m.energy);
            }
        }
        // (#1620 C2b) What the cables can carry: sources (generators, dynamos, batteries) to sinks (the consumers that want
        // power), a max-flow over the plot's cable graph. A sink's reach and a source's canSend cap them below; batteries'
        // charging is not capped (only what they give out counts as a source).
        long long capped = demand;
        if (!ps.powerGraph.nodes.empty()) {
            std::vector<ConduitFlowNode> sources, sinks;
            std::vector<int> srcMachine, sinkMachine;
            for (int mi : net.machines) {
                Machine& m = ps.machines[mi];
                if (m.powerNodes.empty()) continue;
                const MachineDef& def = Def(m.type);
                const int node = m.powerNodes[0];
                if (def.power == Power::Generator) { // (out of fuel, nothing banked: it can't send, so it mustn't take the cable's path)
                    const bool empty = m.energy <= 0 && m.fuel.count <= 0 && m.fuelEU <= 0;
                    sources.push_back({ node, empty ? 0LL : (long long)def.euOut * dt }); srcMachine.push_back(mi);
                }
                else if (def.power == Power::Dynamo) {
                    const long long can = (long long)def.euOut * dt * std::min(1000, ps.rot.ProgressPermille(m.part)) / 1000;
                    sources.push_back({ node, can }); srcMachine.push_back(mi);
                } else if (def.power == Power::Battery) sources.push_back({ node, (long long)std::min(m.energy, kBatteryRate * dt) }), srcMachine.push_back(-1);
                else if (PowerOf(m) == Power::Eu && VoltsOf(m) >= net.voltage && JobEu(m) >= 0) { sinks.push_back({ node, (long long)JobEu(m) * dt }); sinkMachine.push_back(mi); }
                else if (def.power == Power::Motor && VoltsOf(m) >= net.voltage && ps.rot.NetHasLoad(m.part)) { sinks.push_back({ node, (long long)Rotation::kMotorEuPerTick * dt }); sinkMachine.push_back(mi); }
                else if (m.type == PartType::StorageController && VoltsOf(m) >= net.voltage) { long long want = 0; for (size_t ni = 0; ni < ps.storageCtrl.size() && ni < ps.storageNets.size(); ++ni) if (ps.storageCtrl[ni] == mi) want += (long long)Storage_EuDraw(ps.storageNets[ni]) * dt; if (want > 0) { sinks.push_back({ node, want }); sinkMachine.push_back(mi); } } // (#3815) a real power sink, not just demand
                else if (m.type == PartType::RuinCache && m.status == MachineStatus::Working) { sinks.push_back({ node, std::min<long long>((long long)m.lockCap * dt, m.lockEU - m.energy) }); sinkMachine.push_back(mi); } // (#2072) a cache's lock on the cables
            }
            std::vector<int64_t> flowKey{ dt };
            for (const ConduitFlowNode& n : sources) { flowKey.push_back(n.node); flowKey.push_back(n.amount); }
            flowKey.push_back(-1);
            for (const ConduitFlowNode& n : sinks) { flowKey.push_back(n.node); flowKey.push_back(n.amount); }
            std::vector<int64_t> srcFlow, reach;
            if (net.flowKey == flowKey) { reach = net.flowReach; srcFlow = net.flowSrc; } // (#4866) nothing changed: same answer
            else {
            ++net.flowSolves;
            reach = Conduit_MaxFlow(ps.powerGraph, sources, sinks, dt, &srcFlow);
            long long want = 0, got = 0;
            for (size_t i = 0; i < sinks.size(); ++i) { want += sinks[i].amount; got += reach[i]; }
            if (got < want) {
                // A max-flow fills sinks in whatever order its paths come: some machines would run full, others get nothing.
                // The rule is that a shortfall slows everyone evenly: the largest equal share of every sink's need (in 1/1024)
                // the cables can deliver in full, found by halving (10 solves, only on a shortfall).
                std::vector<ConduitFlowNode> scaled = sinks;
                std::vector<int64_t> bestFlow(sources.size(), 0);
                std::vector<int64_t> bestReach(sinks.size(), 0);
                int lo = 0, hi = 1024;
                while (lo < hi) {
                    const int mid = (lo + hi + 1) / 2;
                    long long ask = 0, gave = 0;
                    for (size_t i = 0; i < sinks.size(); ++i) { scaled[i].amount = sinks[i].amount * mid / 1024; ask += scaled[i].amount; }
                    std::vector<int64_t> f;
                    const std::vector<int64_t> r = Conduit_MaxFlow(ps.powerGraph, sources, scaled, dt, &f);
                    for (int64_t v : r) gave += v;
                    if (gave >= ask) { lo = mid; bestFlow = f; bestReach = r; } else hi = mid - 1;
                }
                reach = bestReach;
                srcFlow = bestFlow;
            }
            net.flowKey = std::move(flowKey); net.flowReach = reach; net.flowSrc = srcFlow;
            }
            capped = 0;
            for (size_t i = 0; i < sinks.size(); ++i) { ps.machines[sinkMachine[i]].reach = reach[i]; capped += reach[i]; }
            for (size_t i = 0; i < sources.size(); ++i) if (srcMachine[i] >= 0) ps.machines[srcMachine[i]].canSend = srcFlow[i];
            // (sinks without a cable node stay uncapped: add what they want back)
            for (int mi : net.machines) {
                const Machine& m = ps.machines[mi];
                if (!m.powerNodes.empty()) continue;
                const MachineDef& def = Def(m.type);
                if (m.type == PartType::StorageController && VoltsOf(m) >= net.voltage) { // (#3815)
                    for (size_t ni = 0; ni < ps.storageCtrl.size() && ni < ps.storageNets.size(); ++ni)
                        if (ps.storageCtrl[ni] == mi) capped += (long long)Storage_EuDraw(ps.storageNets[ni]) * dt;
                } else if (PowerOf(m) == Power::Eu && VoltsOf(m) >= net.voltage && JobEu(m) >= 0) capped += (long long)JobEu(m) * dt;
                else if (def.power == Power::Motor && VoltsOf(m) >= net.voltage && ps.rot.NetHasLoad(m.part)) capped += (long long)Rotation::kMotorEuPerTick * dt;
                else if (m.type == PartType::RuinCache && m.status == MachineStatus::Working) capped += std::min<long long>((long long)m.lockCap * dt, m.lockEU - m.energy); // (#2072) e.g. on a battery bank
            }
        }
        // Generators burn for the consumers and the batteries' room, in a fixed order (#229: not whatever the load).
        for (int mi : net.machines) {
            Machine& m = ps.machines[mi];
            const MachineDef& def = Def(m.type);
            if (def.power == Power::Dynamo) { // (#1271 L3) EU from its shaft's speed (full at its rated speed), as much as is wanted
                const long long can = (long long)def.euOut * dt * std::min(1000, ps.rot.ProgressPermille(m.part)) / 1000;
                long long eu = std::min(can, std::max(0LL, capped + batteryRoom - supply));
                if (m.canSend >= 0) eu = std::min(eu, m.canSend + batteryRoom);
                supply += eu;
                if (eu > 0) ps.stats.euMade[(int)m.type].add(eu);
                m.euWindow += eu; if (ps.mode == PlotSim::Mode::Near) m.nearEuCur += eu; // (#5975) its cap far, as a generator's
                m.status = eu > 0 ? MachineStatus::Working : can > 0 ? MachineStatus::NoLoad : MachineStatus::NoPower;
                continue;
            }
            if (def.power != Power::Generator) continue;
            long long need = std::max(0LL, capped + batteryRoom - supply);
            if (m.canSend >= 0) need = std::min(need, m.canSend + batteryRoom); // (#1620 C2b) for consumers only what its cables carry away; charging is not capped
            const long long eu = GeneratorStep(m, def, dt, need);
            supply += eu;
            if (eu > 0) ps.stats.euMade[(int)m.type].add(eu); // (#1199)
            m.euWindow += eu; if (ps.mode == PlotSim::Mode::Near) m.nearEuCur += eu; // (#1261)
        }
        ps.stats.euDemand.add(demand);
        // Share: generation first, then the batteries; a shortfall slows every consumer equally.
        const long long fromBatteries = std::max(0LL, std::min(batteryAvail, capped - supply));
        const long long avail = supply + fromBatteries;
        for (int mi : net.machines) {
            Machine& m = ps.machines[mi];
            const MachineDef& def = Def(m.type);
            if (m.type == PartType::StorageController && VoltsOf(m) >= net.voltage) { // (#3815) its share: sum over its networks
                long long need = 0;
                for (size_t ni = 0; ni < ps.storageCtrl.size() && ni < ps.storageNets.size(); ++ni)
                    if (ps.storageCtrl[ni] == mi) need += (long long)Storage_EuDraw(ps.storageNets[ni]) * dt;
                const long long cap = m.reach >= 0 ? std::min(need, m.reach) : need;
                m.received = (int)(capped <= avail ? cap : cap * avail / std::max(1LL, capped));
                if (m.received > 0) ps.stats.euUsed[(int)m.type].add(m.received);
            } else if (PowerOf(m) == Power::Eu && JobEu(m) >= 0 && VoltsOf(m) >= net.voltage) {
                const long long need = (long long)JobEu(m) * dt;
                const long long cap = m.reach >= 0 ? std::min(need, m.reach) : need; // (#1620 C2b) what its cables bring it
                m.received = (int)(capped <= avail ? cap : cap * avail / std::max(1LL, capped));
                if (m.received > 0) ps.stats.euUsed[(int)m.type].add(m.received); // (#1199)
            } else if (def.power == Power::Motor && VoltsOf(m) >= net.voltage && ps.rot.NetHasLoad(m.part)) { // (#1271 L3) its share
                const long long need = (long long)Rotation::kMotorEuPerTick * dt;
                const long long cap = m.reach >= 0 ? std::min(need, m.reach) : need;
                m.received = (int)(capped <= avail ? cap : cap * avail / std::max(1LL, capped));
                if (m.received > 0) ps.stats.euUsed[(int)m.type].add(m.received);
            } else if (m.type == PartType::RuinCache && m.status == MachineStatus::Working) { // (#2072) its share, into the lock
                const long long want = std::min<long long>((long long)m.lockCap * dt, m.lockEU - m.energy);
                const long long need = m.reach >= 0 ? std::min(want, m.reach) : want; // (#1620 C2b) what its cables bring it
                m.received = (int)(capped <= avail ? need : need * avail / std::max(1LL, capped));
                m.energy += m.received;
                if (m.received > 0) ps.stats.euUsed[(int)m.type].add(m.received);
            }
        }
        net.supply = supply + fromBatteries; net.demand = demand; net.carried = capped; net.ticks = std::max(1, dt); // for the cable tooltip (#570)
        long long surplus = supply - std::min(supply, capped);
        long long drain = fromBatteries;
        for (int mi : net.machines) {
            Machine& m = ps.machines[mi];
            if (Def(m.type).power != Power::Battery) continue;
            if (drain > 0) { const long long k = std::min<long long>(drain, std::min(m.energy, kBatteryRate * dt)); m.energy -= (int)k; drain -= k; }
            else if (surplus > 0) { const long long k = std::min<long long>(surplus, std::min(kBatteryCapacity - m.energy, kBatteryRate * dt)); m.energy += (int)k; surplus -= k; }
            m.status = m.energy > 0 ? MachineStatus::Working : MachineStatus::Idle;
        }
    }
    lap(ps.phaseMs[kPhPower]);
    MbTakePower(ps); // (#1429 PR 4) the structures' share of their energy hatches'
    MbStep(ps, dt, made, active);
    if (ps.hasCaches) PublishCacheCharges(ps); // (#2072)
    lap(ps.phaseMs[kPhMb]);
    // Machines: start recipes, progress (EU received, fuel burnt, or by themselves), finish into
    // the outputs.
    for (Machine& m : ps.machines) {
        if (m.type == PartType::MbController || m.type == PartType::MbHatch) { // (#1429 PR 4) stepped above; a hatch is a buffer
            if (m.hatch == kHatchEnergy && m.status != MachineStatus::Overvoltage) m.status = m.received > 0 ? MachineStatus::Working : MachineStatus::Idle;
            continue;
        }
        if (Def(m.type).power == Power::Storage) { // (#3802) chest food ages; 1 factory tick = 3 sim ticks
            const int64_t decay = (int64_t)(3 * dt * std::max(0.0, gSpoilRateScale ? gSpoilRateScale() : 1.0)); // (#3802) the ward hook scales chest aging
            for (int i = 0; i < InSlots(m); ++i) { Stack& st = m.in[i]; if (Empty(st)) continue;
                const int days = gFoodShelfDays ? gFoodShelfDays(tables.name(st.item)) : 0;
                if (days <= 0) continue;
                if (st.freshLeft < 0) st.freshLeft = (int64_t)days * Inventory::kTicksPerDay; // lazy fill, no decay this tick
                else if ((st.freshLeft -= decay) <= 0) { st.item = tables.item("rot"); st.freshLeft = -1; } }
            continue; }
        const MachineDef& def = Def(m.type);
        if (def.power == Power::Generator || def.power == Power::Battery || def.power == Power::Storage) {
            // A generator on no network still lights: a boiler warms up and banks its fire (#229).
            if (def.power == Power::Generator && m.powerNet < 0) GeneratorStep(m, def, dt, 0);
            if (def.power == Power::Generator && m.status == MachineStatus::Working) ++active;
            continue;
        }
        if (def.power == Power::Steam || def.power == Power::Engine || def.power == Power::Turbine || def.power == Power::Dynamo) { // (#1271 L3) stepped above
            if (m.status == MachineStatus::Working) ++active;
            continue;
        }
        if (def.power == Power::Motor) { // (#1271 L3) its shaft turns at the share of full power it got (next tick's solve)
            const int rpm = (int)((long long)m.received * Rotation::kMotor.rpm / std::max(1, Rotation::kMotorEuPerTick * dt));
            ps.rot.SetSourceRpm(m.part, rpm);
            m.status = rpm > 0 ? MachineStatus::Working : m.powerNet < 0 ? MachineStatus::NoPower : ps.rot.NetHasLoad(m.part) ? MachineStatus::NoPower : MachineStatus::NoLoad;
            if (rpm > 0) ++active;
            if (m.powerNet < 0) m.received = 0;
            continue;
        }
        if (m.type == PartType::RuinCache) { // (#2072) no recipes: charged in the power step (a cache on no network: idle)
            if (m.powerNet < 0) m.status = MachineStatus::Idle;
            continue;
        }
        // (#1214) asleep (nothing could start, nothing changed since): the same answer as a search, without one
        if (m.dirty) m.asleep = false;
        if (m.asleep && sleepOn) { m.status = m.drill ? DrillBlocked(ps.body, m) : MachineStatus::Idle; continue; } // (#2071: why a drill waits)
        // Inputs are only checked when a craft starts and taken when it finishes (#193): take an input out
        // meanwhile and the craft is cancelled, its progress lost. Fuel has its own slot (#194).
        auto inputsHere = [&](const Recipe& r) {
            for (const Stack& s : r.in) if (CountItems(m.in.data(), kSlots, s.item) < s.count) return false;
            return true;
        };
        if (m.recipe >= 0 && !inputsHere(tables.recipes[m.recipe])) { m.recipe = -1; m.progress = 0; }
        if (m.fire == kFireOut) { m.status = MachineStatus::Idle; continue; } // (#1103) put out: no burn, no cooking
        if (m.mode == 1 && m.type != PartType::Anvil) { m.recipe = -1; DisassembleStep(ps, m, dt, made, active); continue; } // (#1427 L7c) set to disassemble (an anvil's mode 1 is a re-forge, #1613)
        if (m.type == PartType::Anvil && m.recipe < 0 && m.forgeJob >= 0) ForgeReset(m); // (#1613) its recipe is gone: so is the session
        if (m.type == PartType::Anvil && m.recipe < 0 && AnvilJob(ps, m, active)) continue; // (#1219) a composed copy on it: repair / a gem out
        if (m.recipe < 0 && m.drill && (!m.deposit || m.tooClose || m.depBudget <= 0)) { m.status = DrillBlocked(ps.body, m); m.asleep = true; continue; } // (#2071) a grant wakes it
        if (m.recipe < 0) {
            PickRecipe(m); // (#5016) EU machines were picked before the power pass; the rest pick here
            if (m.recipe < 0 && m.fire == kFireLit) { // (#1103) lit with nothing to cook: it burns its fuel (light, warmth)
                const int burnt = BurnFuel(m, def, dt);
                if (burnt > 0) { m.status = MachineStatus::Working; ++active; }
                else { m.status = MachineStatus::NoFuel; m.fire = kFireAuto; } // burnt out: it lights again by itself
                continue;
            }
            if (m.recipe < 0) { m.status = MachineStatus::Idle; m.asleep = true; continue; } // asleep until items arrive (#1214: really now)
        }
        // (#3794) a crusher's whole job cost was charged at job start by GrantLeyMana (leyGrant marks it),
        // whether the recipe was picked there or just above; uncharged (no anchor / stock too low) it waits,
        // but a full output still reaches the OutputFull check below
        if (m.type == PartType::GlyphCrusher && m.recipe >= 0 && m.progress == 0 && m.leyGrant == 0) {
            const Recipe& r0 = tables.recipes[m.recipe];
            bool inputsOk = true; for (const Stack& s : r0.in) if (CountItems(m.in.data(), kSlots, s.item) < s.count) inputsOk = false;
            if (inputsOk) { m.status = MachineStatus::NoAnchor; continue; }
        }
        const Recipe& r = tables.recipes[m.recipe];
        const int rTicks = TicksOf(m, r), rEu = EuOf(m, r); // (#1427 L7a) overclocked under its machine's tier
        if (m.progress < rTicks) {
            int ticks = 0;
            if (def.power == Power::Eu) {
                if (m.powerNet < 0) { m.status = MachineStatus::NoPower; continue; }
                if (VoltsOf(m) < ps.powerNets[m.powerNet].voltage) { m.status = MachineStatus::Overvoltage; continue; }
                // (#1266) the EU under one tick's worth waits for the next step (an overloaded net slows its machines, it does not
                // stall them: a 5-of-8 EU share made 0 ticks every tick near the player)
                if (rEu > 0) { const int eu = m.received + m.euCarry; ticks = eu / rEu; m.euCarry = eu % rEu; } else ticks = dt;
            } else if (def.power == Power::Manual) { // (#1271 L2) as far as the player's strikes go
                // (#1613) a head's recipe at an anvil is a forge session: each strike plays one stroke, the bar follows them, and
                // the piece's quality comes from Forge_Quality when they are done
                const ForgePattern* fp = nullptr;
                if (m.type == PartType::Anvil && !r.out.empty() && !Composed_Is(tables.name(r.out[0].item))) fp = Forge_PatternFor(tables.name(r.out[0].item));
                if (fp) {
                    const int mt = Forge_MetalTier(tables.name(r.out[0].item));
                    if (m.forgeJob != m.recipe || m.forgePat != fp) ForgeBegin(m, fp, mt, m.recipe);
                    const bool done = ForgeStep(m, mt);
                    ticks = std::max(0, ForgeProgress(m, done, rTicks) - m.progress);
                    m.strike = 0;
                } else {
                    ticks = std::min(m.strike, rTicks - m.progress);
                    m.strike -= ticks; m.strokes = 0;
                }
                if (ticks == 0) { m.status = MachineStatus::Idle; continue; }
            } else if (def.power == Power::Fuel) {
                ticks = BurnFuel(m, def, std::min(dt + BellowsTicks(ps, m, dt), rTicks - m.progress)); // (#1271 L2) bellows: up to twice as fast
                if (m.cookLeft > 0 && m.cookPct > 100 && MakesFood(r)) { // (#3361) the cook's speed, on the same fuel
                    m.cookAcc += ticks * (m.cookPct - 100);
                    ticks += m.cookAcc / 100; m.cookAcc %= 100;
                }
            } else if (def.power == Power::Rotation) { // (#1269) at the shaft's speed: permille of a tick per tick, carried over
                const int rate = ps.rot.ProgressPermille(m.part), acc = m.rotAcc + rate * dt;
                ticks = acc / 1000; m.rotAcc = acc % 1000;
                if (rate > 0 && ticks == 0) { m.status = MachineStatus::Working; ++active; continue; } // turning, under a tick yet
            } else {
                ticks = dt + BellowsTicks(ps, m, dt); // runs by itself (coke oven, bloomery; #1271 L2: with bellows up to twice as fast)
            }
            m.progress = std::min(rTicks, m.progress + ticks);
            m.status = ticks > 0 ? MachineStatus::Working : def.power == Power::Fuel ? MachineStatus::NoFuel : MachineStatus::NoPower;
            if (ticks > 0) ++active;
        }
        if (m.progress >= rTicks) {
            // Finish only if every output fits.
            Stack trial[kSlots];
            std::copy(m.out, m.out + kSlots, trial);
            bool fits = true;
            for (const Stack& s : r.out) {
                if (Composed_Is(tables.name(s.item))) { // (#1446 2c) a composed output: one copy an empty slot, its record from the parts used
                    std::vector<std::string> parts; for (const Stack& p : r.in) parts.push_back(tables.name(p.item));
                    const std::string data = Composed_FromParts(tables.name(s.item), parts, m.quality);
                    if (!data.empty()) {
                        for (int u = 0; u < std::max(1, s.count) && fits; ++u) {
                            int q = 0; while (q < kSlots && trial[q].count > 0) ++q;
                            if (q == kSlots) { fits = false; break; }
                            trial[q] = Stack{}; trial[q].item = s.item; trial[q].count = 1; trial[q].data = data;
                        }
                        if (!fits) break;
                        continue;
                    }
                }
                if (m.forgePat && m.quality != 100 && !r.out.empty() && s.item == r.out[0].item) { // (#1613) a forged head carries its quality
                    const std::string data = ItemData::SetInt(std::string(), "q", m.quality);
                    for (int u = 0; u < std::max(1, s.count) && fits; ++u) {
                        int q = 0; while (q < kSlots && trial[q].count > 0) ++q;
                        if (q == kSlots) { fits = false; break; }
                        trial[q] = Stack{}; trial[q].item = s.item; trial[q].count = 1; trial[q].data = data;
                    }
                    if (!fits) break;
                    continue;
                }
                if (AddItems(trial, kSlots, s.item, s.count) > 0) { fits = false; break; }
            }
            std::map<int, int> carry; // (#1734) outputs by chance: the machine's carried fractions, kept only if all fits
            std::vector<std::pair<int, int>> lucky;
            if (fits && !r.chance.empty()) {
                carry = m.chanceCarry;
                for (const Stack& s : r.chance) {
                    const int c = carry[s.item] + s.count;
                    carry[s.item] = c % kChanceUnit;
                    if (c >= kChanceUnit) { lucky.push_back({ s.item, c / kChanceUnit }); if (AddItems(trial, kSlots, s.item, c / kChanceUnit) > 0) { fits = false; break; } }
                }
            }
            // (#2071) a drill: a richer deposit's grade pays whole extra ore, the fraction carried (kept only if all fits)
            int gradeCarry = m.gradeCarry, gradeExtra = 0;
            if (fits && m.drill && m.depGrade > 100 && !r.out.empty()) {
                gradeCarry += m.depGrade - 100;
                gradeExtra = gradeCarry / 100; gradeCarry %= 100;
                if (gradeExtra > 0 && AddItems(trial, kSlots, r.out[0].item, gradeExtra) > 0) fits = false;
            }
            if (!fits) { m.status = MachineStatus::OutputFull; continue; }
            if (m.drill) {
                m.depBudget = std::max(0, m.depBudget - 1); m.gradeCarry = gradeCarry;
                if (gradeExtra > 0) { made += gradeExtra; ps.stats.items[r.out[0].item].made.add(gradeExtra); if (ps.completed.size() < 4096) ps.completed.emplace_back(r.out[0].item, gradeExtra); }
            }
            if (!r.chance.empty()) { for (auto it = carry.begin(); it != carry.end();) it = it->second == 0 ? carry.erase(it) : std::next(it); m.chanceCarry = std::move(carry); }
            for (const auto& [id, n] : lucky) { made += n; ps.stats.items[id].made.add(n); if (ps.completed.size() < 4096) ps.completed.emplace_back(id, n); }
            // (#3361) Bar Saver: a forged head may keep one unit of its first input, never the only one (a free head would disassemble into metal); the roll as the gem's: replays agree
            const uint32_t roll = (uint32_t)(ps.plot * 2654435761u) ^ (uint32_t)(m.part * 40503u) ^ (uint32_t)(tickCount.load() * 2246822519u);
            const bool saved = m.forgePat && (int)((roll >> 7) % 100) < (m.forgeCap > 0 ? m.smithSave : gSmithSave.load());
            m.quality = 100; // (#1446 2c) used
            ForgeReset(m); // (#1613) its session is over
            for (const Stack& s : r.in) TakeItems(m.in.data(), kSlots, s.item, s.count - (saved && s.count > 1 && &s == &r.in.front() ? 1 : 0)); // consumed now, at the end (#193)
            std::copy(trial, trial + kSlots, m.out);
            if (m.type == PartType::Campfire && m.cookLeft > 0 && MakesFood(r)) { // (#3361) a food the cook loaded is done
                for (const Stack& s : r.out) if (ps.cooked.size() < 4096) ps.cooked.emplace_back(m.cook, s.count);
                for (const Stack& s : r.in) m.cookLeft = std::max(0, m.cookLeft - s.count);
            }
            for (const Stack& s : r.out) { made += s.count; ps.stats.items[s.item].made.add(s.count); if (ps.completed.size() < 4096) ps.completed.emplace_back(s.item, s.count); } // (#1199; #1728 completed: counts for the owner's quests)
            for (const Stack& s : r.in) ps.stats.items[s.item].used.add(s.count);
            ++m.crafts[m.recipe]; // (#1261) the measuring window
            if (ps.mode == PlotSim::Mode::Near) ++m.nearCur[m.recipe]; // (and the near minute)
            m.euCarry = 0; // (#1266)
            m.recipe = -1; m.progress = 0;
            m.dirty = true; // (#1214) outputs to move, inputs taken
        }
    }
    lap(ps.phaseMs[kPhMachines]);
    // (#1199) Time per status by machine kind: every machine, every tick of this step. Counted in the same pass (#4875):
    // the wake-up below writes only nets, belts and the dirty flag, never a status.
    StatusCounter status{ ps.stats };
    // (#1214) A machine whose contents changed wakes its conveyor network (the change is seen; the flag is spent), and
    // (#1735 PR 3) the belts it takes from (it may have room now).
    for (size_t mi = 0; mi < ps.machines.size(); ++mi) {
        Machine& m = ps.machines[mi];
        status.add(m, dt);
        if (!m.dirty) continue;
        if (m.itemNet >= 0 && m.itemNet < (int)ps.itemNets.size()) ps.itemNets[m.itemNet].asleep = false;
        if (mi < ps.beltsInto.size())
            for (int li : ps.beltsInto[mi]) { Belt_Wake(ps.belts[li]); if (ps.beltRecord) ps.beltWakes.push_back(li); } // (#1735 PR 4) a client replays it
        for (size_t k = 0; k < ps.beltLoads.size(); ++k) // (#4877) the source changed; dirty is spent here (StepBelts runs after)
            if (ps.beltLoads[k].second == (int)mi) ps.beltLoaderIdle[k] = 0;
        if (mi < ps.tubesInto.size() && !ps.tubesInto[mi].empty()) { // (#1695) a destination changed: its lines and every loader look again
            for (int li : ps.tubesInto[mi]) { Tube_Wake(ps.tubes[li]); if (ps.beltRecord && ps.tubeSync) ps.tubeWakes.push_back(li); } // (#3814) a client replays it
            std::fill(ps.tubeLoaderIdle.begin(), ps.tubeLoaderIdle.end(), (char)0);
        }
        for (size_t k = 0; k < ps.tubeLoads.size(); ++k)
            if (ps.tubeLoads[k].second == (int)mi) ps.tubeLoaderIdle[k] = 0;
        m.dirty = false;
    }
    lap(ps.phaseMs[kPhWake]);
    // Items: each conveyor network moves items from outputs (and chests) to machines that take them.
    for (Net& net : ps.itemNets) {
        net.credit = std::min(net.credit + kConveyorItemsPerSecond * dt, kConveyorItemsPerSecond * kTicksPerSecond * 2);
        const int n = (int)net.machines.size();
        // (#1214) asleep: its last pass moved nothing and nothing changed since, so a pass would move nothing again; it banks
        // its credit and steps its round-robin start as that pass did (the order of later moves stays the same).
        if (net.asleep && sleepOn) { if (net.credit >= kTicksPerSecond && n > 1) net.rr = (net.rr + 1) % n; continue; }
        while (net.credit >= kTicksPerSecond && n > 1) {
#ifdef RAYLIBGAME_UNIT_TESTS
            const bool moved = itemNetLegacy ? ItemNetPassLegacy(ps, net) : ItemNetPass(ps, net);
#else
            const bool moved = ItemNetPass(ps, net);
#endif
            net.rr = (net.rr + 1) % std::max(1, n);
            if (!moved) { net.asleep = true; break; } // (#1214) until one of its machines changes
            net.credit -= kTicksPerSecond;
        }
    }
    lap(ps.phaseMs[kPhItems]);
    // (#3814) One record a tick for belts and tubes together (MP): none unless a client watches the plot.
    const bool anyLines = !ps.belts.empty() || !ps.tubes.empty();
    std::vector<BeltSyncStep> recs(ps.beltRecord && anyLines ? dt : 0);
    std::vector<uint32_t> sums(recs.size(), Belt_PlotChecksum({}));
    if (!ps.belts.empty()) StepBelts(ps, dt, recs, sums);
    lap(ps.phaseMs[kPhBelts]);
    if (!ps.tubes.empty()) StepTubes(ps, dt, recs, sums); // (#1695)
    if (!ps.storageNets.empty()) StepStorage(ps, dt); // (#3815)
    for (int t = 0; anyLines && t < dt; ++t) {
        ++ps.beltStep;
        if (!recs.empty()) ps.beltRec.push_back({ ps.beltStep, std::move(recs[t]), sums[t] });
    }
    lap(ps.phaseMs[kPhTubes]);
    // (#6371) a pump holding part of a unit with no water to complete it
    for (Machine& m : ps.machines) // (no power and overvoltage still show)
        if (m.pumpHeld > 0 && m.pumpDry && (m.status == MachineStatus::Idle || m.status == MachineStatus::Working || m.status == MachineStatus::OutputFull))
            m.status = MachineStatus::NoWater;
}

// (#997, user decision 2026-11-21) Parallel plots: plots share no conveyors, cables or machines, so the plots due this tick
// tick on up to kMaxWorkers threads (the tick thread is one of them), each writing only its own plots; their counts are
// summed in plot order after the join, so the result is the same as one thread's (unit test: 1 vs 4 workers). Default:
// one worker per 4 hardware threads, 1 to 4 (the bench won: 4 workers -35 to -40% of the tick, no frame cost seen; it
// leaves most cores to chunk building); RAYLIBGAME_FACTORY_WORKERS=N overrides. A fork/join costs ~40-60 us (measured),
// so a tick with little to do stays on the tick thread.
constexpr int kMaxWorkers = 4;
constexpr int kHardwareThreadsPerWorker = 4;
constexpr int kParallelMinMachines = 800; // machines due this tick below which one thread is quicker (guess: to tune)
int parallelMinMachines = kParallelMinMachines; // (the unit test lowers it)
int workerCount = [] {
    if (const char* e = getenv("RAYLIBGAME_FACTORY_WORKERS")) return std::clamp(atoi(e), 1, kMaxWorkers);
    return std::clamp((int)CpuThreads() / kHardwareThreadsPerWorker, 1, kMaxWorkers);
}();

struct PlotJob { PlotSim* ps; int dt; long long made = 0; int active = 0; };
class WorkerPool {
public:
    ~WorkerPool() { stopAll(); }
    // Runs jobs[b] for b in buckets of `parts` (begin index per part, the last part ends at jobs.size()); part 0 here.
    void run(std::vector<PlotJob>& jobs, const std::vector<size_t>& begins) {
        const int parts = (int)begins.size();
        ensure(parts - 1);
        {
            std::lock_guard<std::mutex> lk(m);
            work = &jobs; starts = &begins; left = parts - 1; ++gen;
        }
        go.notify_all();
        runPart(0);
        std::unique_lock<std::mutex> lk(m);
        done.wait(lk, [&] { return left == 0; });
        work = nullptr;
    }
    void stopAll() {
        { std::lock_guard<std::mutex> lk(m); stop = true; }
        go.notify_all();
        for (auto& t : threads) if (t.joinable()) t.join();
        threads.clear();
        stop = false;
    }
private:
    void ensure(int n) {
        while ((int)threads.size() < n) {
            const int index = (int)threads.size() + 1; // part index this thread runs
            threads.emplace_back([this, index] {
                Log_SetThreadName("factory-w");
                long long seen = 0;
                for (;;) {
                    {
                        std::unique_lock<std::mutex> lk(m);
                        go.wait(lk, [&] { return stop || gen != seen; });
                        if (stop) return;
                        seen = gen;
                        if (!work || index >= (int)starts->size()) continue; // (fewer parts this tick)
                    }
                    runPart(index);
                    std::lock_guard<std::mutex> lk(m);
                    if (--left == 0) done.notify_one();
                }
            });
        }
    }
    void runPart(int p) {
        const size_t b = (*starts)[p], e = p + 1 < (int)starts->size() ? (*starts)[p + 1] : work->size();
        for (size_t i = b; i < e; ++i) { PlotJob& j = (*work)[i]; TickPlot(*j.ps, j.dt, j.made, j.active); }
        gCount = nullptr;
    }
    std::vector<std::thread> threads;
    std::mutex m;
    std::condition_variable go, done;
    long long gen = 0;
    int left = 0;
    bool stop = false;
    std::vector<PlotJob>* work = nullptr;
    const std::vector<size_t>* starts = nullptr;
};
WorkerPool workerPool;

// (#2071) The drills' grants from their deposits' pools, between ticks on the sim thread: plots tick in parallel (#997), so a
// pool several plots' drills share is only drawn here, in (body, plot, part) order (never the plot list's, which is the
// order plots were first seen), and each drill mines its grant during the tick. A drill closer than its spacing to an
// earlier one on the same deposit is too close and gets none. A grant wakes its drill.
constexpr int kDrillGrant = 8; // units: a few crafts ahead (a removed drill's unmined grant is lost with it)
void GrantDeposits() {
    struct Ref { uint64_t body; uint32_t plot; int part; Machine* m; };
    static std::vector<Ref> refs;
    refs.clear();
    for (PlotSim& ps : plots) for (int mi : ps.drills) if (mi < (int)ps.machines.size()) refs.push_back({ ps.body, ps.plot, ps.machines[mi].part, &ps.machines[mi] });
    if (refs.empty()) return;
    std::sort(refs.begin(), refs.end(), [](const Ref& a, const Ref& b) { return std::tie(a.body, a.plot, a.part) < std::tie(b.body, b.plot, b.part); });
    for (size_t k = 0; k < refs.size(); ++k) {
        Machine& m = *refs[k].m;
        bool close = false;
        for (size_t j = 0; j < k && !close && m.deposit; ++j) {
            const Machine& o = *refs[j].m;
            close = refs[j].body == refs[k].body && o.deposit == m.deposit && !o.tooClose && Vector3Distance(o.drillHead, m.drillHead) < std::max(m.drillSpacing, o.drillSpacing);
        }
        if (close != m.tooClose) { m.tooClose = close; m.dirty = true; }
        if (!m.deposit || close || m.depBudget >= kDrillGrant / 2) continue;
        auto it = depositLeft.try_emplace({ refs[k].body, m.deposit }, m.depositPool).first;
        const long long take = std::min<long long>(kDrillGrant - m.depBudget, it->second);
        if (take <= 0) continue;
        it->second -= take;
        m.depBudget += (int)take;
        m.dirty = true;
    }
}
// (#3794) Host-fed anchor count for a body: sets anchors only, never restores mana; wakes every GlyphCrusher on the body. Sim thread.
void ApplyLeyAnchors(uint64_t body, uint32_t anchors) {
    leyBodies[body].anchors = anchors;
    for (PlotSim& ps : plots) if (ps.body == body) for (Machine& m : ps.machines) if (m.type == PartType::GlyphCrusher) { m.dirty = true; m.asleep = false; }
}
// (#3794) Refill each body's stock by 100 per anchor per tick (cap 100000), then charge each
// unstarted crusher its whole job cost once, in (body, plot, part) order, deducting from that
// body's stock. Serial, deterministic, before TickPlots. progress > 0 is already paid: skip it.
void GrantLeyMana() {
    for (auto& [body, lb] : leyBodies) if (lb.anchors > 0) lb.mana = std::min(100000u, lb.mana + lb.anchors * 100u);
    struct Ref { uint64_t body; uint32_t plot; int part; Machine* m; };
    static std::vector<Ref> refs;
    refs.clear();
    for (PlotSim& ps : plots) for (Machine& m : ps.machines) if (m.type == PartType::GlyphCrusher) refs.push_back({ ps.body, ps.plot, m.part, &m });
    std::sort(refs.begin(), refs.end(), [](const Ref& a, const Ref& b) { return std::tie(a.body, a.plot, a.part) < std::tie(b.body, b.plot, b.part); });
    for (const Ref& r : refs) {
        Machine& m = *r.m;
        if (m.progress != 0) continue; // already paid at job start (incl. after load)
        m.leyGrant = 0; // charged-this-tick marker: reset, set below only if this job is paid for
        if (m.recipe < 0) PickRecipe(m);
        if (m.recipe < 0) continue;
        const Recipe& rec = tables.recipes[m.recipe];
        bool inputsOk = true;
        for (const Stack& s : rec.in) if (CountItems(m.in.data(), kSlots, s.item) < s.count) inputsOk = false;
        if (!inputsOk) continue;
        Stack trial[kSlots];
        std::copy(m.out, m.out + kSlots, trial);
        bool fits = true;
        for (const Stack& s : rec.out) if (AddItems(trial, kSlots, s.item, s.count) > 0) fits = false;
        if (!fits) continue;
        auto it = leyBodies.find(r.body);
        const int cost = GlyphCrusherManaCost(m);
        if (it == leyBodies.end() || it->second.anchors == 0 || it->second.mana < (uint32_t)cost) continue;
        it->second.mana -= (uint32_t)cost;
        m.leyGrant = (uint32_t)cost;
        m.dirty = true; m.asleep = false;
    }
}
// What a drill shows when it can't mine: no deposit in reach, too close to another, its deposit used up (Idle: it can).
MachineStatus DrillBlocked(uint64_t body, const Machine& m) {
    if (!m.drill) return MachineStatus::Idle;
    if (!m.deposit) return MachineStatus::NoDeposit;
    if (m.tooClose) return MachineStatus::TooClose;
    if (m.depBudget > 0) return MachineStatus::Idle;
    auto it = depositLeft.find({ body, m.deposit });
    return it != depositLeft.end() && it->second <= 0 ? MachineStatus::Depleted : MachineStatus::Idle;
}

// Ticks the jobs (each a plot and its step) on `workers` threads, splitting them into runs of about equal machine counts
// in their order; then adds their counts up in that order.
void TickPlots(std::vector<PlotJob>& jobs, int workers, long long& made, int& active) {
    long long machines = 0;
    for (const PlotJob& j : jobs) machines += (long long)j.ps->machines.size();
    const int parts = (int)std::min<long long>({ (long long)workers, (long long)jobs.size(), std::max(1LL, machines / std::max(1, parallelMinMachines / 2)) });
    if (parts <= 1 || machines < parallelMinMachines) {
        for (PlotJob& j : jobs) TickPlot(*j.ps, j.dt, j.made, j.active);
        gCount = nullptr;
    } else {
        std::vector<size_t> begins{ 0 };
        long long acc = 0;
        for (size_t i = 0; i < jobs.size() && (int)begins.size() < parts; ++i) {
            acc += (long long)jobs[i].ps->machines.size();
            if (acc * parts >= machines * (long long)begins.size() && i + 1 < jobs.size()) begins.push_back(i + 1);
        }
        workerPool.run(jobs, begins);
    }
    for (const PlotJob& j : jobs) { made += j.made; active += j.active; }
}

// ---- (#1261) The summary sim (the factory doc, 2.2-2.5): a far plot advanced by rates, never above the full sim ----
// Every machine runs the recipes it ran while measuring, at most at its measured cap; a monotone fixpoint (rates only
// fall) lowers them for power, inputs, output room and the conveyor budget; time advances in segments that end at the
// next buffer event (a stock empties, a room fills). Buffers: chests, and each machine's own input, fuel and output
// slots. Integer fixed point, fixed orders, every rounding against the summary.
constexpr long long kFix = 1000000;                         // rates: millionths per tick
constexpr int kSolveRounds = 64;                            // (guess)
constexpr int kMaxSegments = 32;                            // (guess) events per advance; time beyond them makes nothing
constexpr long long kAdvanceEvery = 10 * kTicksPerSecond;   // (guess) an advance every 10 s per plot (staggered)

long long gSumVisits = 0; // (#4872 test counter) bucket entries the summary solve touched
struct SumNode { int mi, recipe; long long rate; int fuelItem = -1; }; // crafts per tick x kFix; a fuel machine's fuel
struct SumGen { int mi; long long eu; long long scale = kFix; int fuelItem = -1; long long drawn = 0; }; // EU/tick x kFix it may give

long long Scaled(long long v, long long num, long long den) { return den <= 0 ? 0 : (long long)((__int128)v * num / den); }

void AdvanceSummary(PlotSim& ps, long long t0, long long t1) {
    if (t1 <= t0) return;
    // (#5679) Chest food ages over the whole interval here, as TickPlot does near: StepOf is 0 in Summary
    // so TickPlot never ages this interval, and callers advance ps.lastAdvance past it (no double ageing).
    const long long ageTicks = std::max(0LL, (t1 - t0) - ps.skippedSinceAdvance); ps.skippedSinceAdvance = 0;
    { const int64_t decay = (int64_t)(3 * ageTicks * std::max(0.0, gSpoilRateScale ? gSpoilRateScale() : 1.0));
      for (Machine& m : ps.machines) {
        if (Def(m.type).power != Power::Storage) continue;
        for (int i = 0; i < InSlots(m); ++i) { Stack& st = m.in[i]; if (Empty(st)) continue;
            const int days = gFoodShelfDays ? gFoodShelfDays(tables.name(st.item)) : 0;
            if (days <= 0) continue;
            if (st.freshLeft < 0) st.freshLeft = (int64_t)days * Inventory::kTicksPerDay; // lazy fill, no decay this advance
            else if ((st.freshLeft -= decay) <= 0) { st.item = tables.item("rot"); st.freshLeft = -1; } } } }
    const int nm = (int)ps.machines.size(), nets = (int)ps.itemNets.size() + nm; // a machine on no conveyor is a net of its own
    auto isMb = [&](int mi) { const Machine& m = ps.machines[mi]; return m.type == PartType::MbController && m.mbFormed; };
    auto netOf = [&](int mi) { if (isMb(mi)) return (int)ps.itemNets.size() + mi; const int n = ps.machines[mi].itemNet; return n >= 0 && n < (int)ps.itemNets.size() ? n : (int)ps.itemNets.size() + mi; };
    auto takePool = [&](int mi, int item, long long n) { long long left = n; std::vector<int> hs; MbHatchesOf(ps, ps.machines[mi], kHatchItemIn, hs); for (int h : hs) { Machine& hm = ps.machines[h]; const long long a = std::min(left, (long long)CountItems(hm.in.data(), kSlots, item)); if (a > 0) { TakeItems(hm.in.data(), kSlots, item, (int)a); hm.dirty = true; left -= a; } } return left; };
    // (#1763 3/3) A formed controller takes its EU through its energy hatch's power net, so its node joins the power solve.
    auto nodePn = [&](int mi) { if (!isMb(mi)) return ps.machines[mi].powerNet; std::vector<int> hs; MbHatchesOf(ps, ps.machines[mi], kHatchEnergy, hs); for (int h : hs) if (ps.machines[h].powerNet >= 0) return ps.machines[h].powerNet; return -1; };
    auto nodeEu = [&](int mi) { const Machine& m = ps.machines[mi]; return Def(m.type).power == Power::Eu || (isMb(mi) && Def(m.mbMachine).power == Power::Eu); };
    auto nodeVolts = [&](int mi) { return isMb(mi) ? MachineTiers_Volts(ps.machines[mi].tier) : VoltsOf(ps.machines[mi]); };
    auto fuelOf = [&](int fuel) { auto it = fuelTicks.find(fuel); return it != fuelTicks.end() ? it->second : 200; };
    long long t = t0, logCrafts = 0;
    int segment = 0;
    // (#5975) Far, shafts turn from water wheels, windmills and the steam engines and turbines (#5966) of a boiler that still
    // has fuel and water (motors and cranks give nothing). The loads: shaft machines with caps, and dynamos whose cable net has EU machines with caps.
    std::vector<int> loadParts, freePermille(nm, 0), loadedPermille;
    // (#6009) Motors with a measured shaft machine on their net draw from their cables and turn it. Never on a shaft that
    // also loads a dynamo (near that breaks even at best), so far no motor -> dynamo cycle exists.
    struct SumMotor { int mi, net; bool on = false; };
    std::vector<SumMotor> motors;
    for (int mi = 0; mi < nm; ++mi) {
        const Machine& m = ps.machines[mi];
        if (Def(m.type).power != Power::Motor || m.powerNet < 0 || VoltsOf(m) < ps.powerNets[m.powerNet].voltage) continue;
        const int net = ps.rot.NetId(m.part);
        for (const Machine& u : ps.machines)
            if (net >= 0 && Def(u.type).power == Power::Rotation && !u.capPerWindow.empty() && ps.rot.NetId(u.part) == net) { motors.push_back({ mi, net }); break; }
    }
    for (int mi = 0; mi < nm; ++mi) {
        const Machine& m = ps.machines[mi];
        const Power power = Def(m.type).power;
        bool load = power == Power::Rotation && !m.capPerWindow.empty();
        if (power == Power::Dynamo && m.euCap > 0 && m.powerNet >= 0)
            for (int k = 0; k < nm && !load; ++k) load = !ps.machines[k].capPerWindow.empty() && nodeEu(k) && nodePn(k) == m.powerNet;
        if (power == Power::Dynamo && m.euCap > 0) for (const SumMotor& mo : motors) load |= ps.machines[mo.mi].powerNet == m.powerNet;
        if (load) loadParts.push_back(m.part);
    }
    // The steam engines and turbines on a loaded net, each with its boiler (a large boiler gives nothing far). (#5966) A
    // turbine takes the first boiler of its steam net: with more boilers on that net it gets less far than near, never more.
    std::vector<std::pair<int, int>> engines, fed, solved; // (engine part, boiler), (engine part, rpm)
    auto addEngine = [&](int part, int boiler) {
        const int net = ps.rot.NetId(part);
        for (int load : loadParts) if (net >= 0 && ps.rot.NetId(load) == net) { engines.push_back({ part, boiler }); break; }
    };
    for (const Machine& m : ps.machines)
        if (Def(m.type).power == Power::Engine && m.boiler >= 0 && Def(ps.machines[m.boiler].type).power == Power::Steam) addEngine(m.part, m.boiler);
    for (const SteamUser& u : ps.steamUsers) {
        if (u.machine < 0 || u.net < 0) continue;
        for (int b : ps.steamNets[u.net])
            if (Def(ps.machines[b].type).power == Power::Steam) { addEngine(ps.machines[u.machine].part, b); break; }
    }
    std::vector<int> wanting(nm, 0), boilers;
    for (const auto& [part, b] : engines) if (wanting[b]++ == 0) boilers.push_back(b);
    std::sort(boilers.begin(), boilers.end());
    motors.erase(std::remove_if(motors.begin(), motors.end(), [&](const SumMotor& mo) { // (#6009)
        for (int part : loadParts) if (ps.rot.NetId(part) == mo.net && Def(ps.machines[ps.byPart.at(part)].type).power == Power::Dynamo) return true;
        return false;
    }), motors.end());
    for (; segment < kMaxSegments && t < t1; ++segment) {
        // The boilers: fuel from its chests into an empty fire (as its conveyor does near); hot, its engines turn; warming
        // or out of fuel or water, they stand.
        std::vector<int> firing; // boilers that can burn this segment
        for (int b : boilers) {
            Machine& m = ps.machines[b];
            const MachineDef& def = Def(m.type);
            if (m.energy <= 0 && m.fuel.count <= 0)
                for (int f : def.fuels) {
                    for (int c = 0; c < nm && m.fuel.count < tables.cap(f); ++c) {
                        Machine& chest = ps.machines[c];
                        if (chest.type != PartType::Chest || netOf(c) != netOf(b)) continue;
                        const int n = std::min(CountItems(chest.in.data(), kChestSlots, f), tables.cap(f) - m.fuel.count);
                        if (n > 0) { TakeItems(chest.in.data(), kChestSlots, f, n); m.fuel.item = f; m.fuel.count += n; chest.dirty = true; }
                    }
                    if (m.fuel.count > 0) break;
                }
            if (m.water >= def.waterPerTick && (m.energy > 0 || (m.fuel.count > 0 && IsFuel(def, m.fuel.item)))) firing.push_back(b);
        }
        fed.clear();
        for (SumMotor& mo : motors) { // (#6009) something on its cables can supply: a generator with fuel to hand, or a dynamo
            mo.on = false;
            for (int k = 0; k < nm && !mo.on; ++k) {
                const Machine& g = ps.machines[k];
                const MachineDef& gd = Def(g.type);
                if (g.euCap <= 0 || g.powerNet != ps.machines[mo.mi].powerNet) continue;
                mo.on = gd.power == Power::Dynamo || (gd.power == Power::Generator && (g.fuel.count > 0 || g.energy > 0));
                if (gd.power == Power::Generator)
                    for (int c = 0; c < nm && !mo.on; ++c)
                        if (ps.machines[c].type == PartType::Chest && netOf(c) == netOf(k))
                            for (int f : gd.fuels) mo.on |= CountItems(ps.machines[c].in.data(), kChestSlots, f) > 0;
            }
            if (mo.on) fed.push_back({ ps.machines[mo.mi].part, Rotation::kMotor.rpm });
        }
        for (const auto& [part, b] : engines)
            if (ps.machines[b].heat >= kHeatMax && std::binary_search(firing.begin(), firing.end(), b)) // (each asks a boiler's full output)
                fed.push_back({ part, (ps.machines[ps.byPart.at(part)].type == PartType::SteamTurbine ? Rotation::kSteamTurbine.rpm : Rotation::kSteamEngine.rpm) / wanting[b] });
        if (!loadParts.empty() && (segment == 0 || fed != solved)) {
            solved = fed;
            loadedPermille = ps.rot.FreeSourcePermille(loadParts, fed);
            for (size_t k = 0; k < loadParts.size(); ++k) freePermille[ps.byPart.at(loadParts[k])] = loadedPermille[k];
        }
        // Stocks and rooms now: per net and item (chests), per machine and item (own slots).
        std::map<std::pair<int, int>, long long> chestStock, chestRoom;
        std::vector<std::map<int, long long>> own(nm), ownRoom(nm);
        for (int mi = 0; mi < nm; ++mi) {
            const Machine& m = ps.machines[mi];
            if (m.type == PartType::Chest) {
                for (int i = 0; i < kChestSlots; ++i) if (m.in[i].count > 0 && Plain(m.in[i])) chestStock[{ netOf(mi), m.in[i].item }] += m.in[i].count; // (#1446) never an item with data
                continue;
            }
            if (isMb(mi)) { std::vector<int> ins; MbHatchesOf(ps, ps.machines[mi], kHatchItemIn, ins); for (int h : ins) { Machine& hm = ps.machines[h]; for (int i = 0; i < kSlots; ++i) if (hm.in[i].count > 0 && Plain(hm.in[i])) own[mi][hm.in[i].item] += hm.in[i].count; } continue; }
            for (int i = 0; i < InSlots(m); ++i) if (m.in[i].count > 0 && Plain(m.in[i])) own[mi][m.in[i].item] += m.in[i].count;
            if (m.fuel.count > 0) own[mi][m.fuel.item] += m.fuel.count;
        }
        // (#4872) The chests by item net (ascending), so a net's room is summed over its own chests only.
        std::vector<std::vector<int>> netChests(nets);
        for (int mi = 0; mi < nm; ++mi) if (ps.machines[mi].type == PartType::Chest) netChests[netOf(mi)].push_back(mi);
        auto visit = [&](const std::vector<int>& v) -> const std::vector<int>& { gSumVisits += (long long)v.size(); return v; };
        auto roomFor = [&](const Stack* s, int n, int item) { long long r = 0; for (int i = 0; i < n; ++i) r += s[i].count <= 0 ? tables.cap(item) : s[i].item == item && Plain(s[i]) ? std::max(0, tables.cap(item) - s[i].count) : 0; return r; };
        auto chestRoomFor = [&](int net, int item) {
            auto key = std::make_pair(net, item);
            auto it = chestRoom.find(key);
            if (it != chestRoom.end()) return it->second;
            long long r = 0;
            for (int mi : visit(netChests[net])) r += roomFor(ps.machines[mi].in.data(), kChestSlots, item);
            return chestRoom[key] = r;
        };
        auto outRoom = [&](int mi, int item) { if (!isMb(mi)) return roomFor(ps.machines[mi].out, kSlots, item); std::vector<int> hs; MbHatchesOf(ps, ps.machines[mi], kHatchItemOut, hs); long long r = 0; for (int h : hs) r += roomFor(ps.machines[h].out, kSlots, item); return r; };
        auto placeOut = [&](int mi, int item, long long left) { if (!isMb(mi)) return left - AddItems(ps.machines[mi].out, kSlots, item, (int)left); std::vector<int> hs; MbHatchesOf(ps, ps.machines[mi], kHatchItemOut, hs); for (int h : hs) { if (left <= 0) break; left -= AddItems(ps.machines[h].out, kSlots, item, (int)left); ps.machines[h].dirty = true; } return left; };
        // The nodes and the generators, at their caps.
        std::vector<SumNode> nodes;
        std::vector<SumGen> gens;
        for (int mi = 0; mi < nm; ++mi) {
            const Machine& m = ps.machines[mi];
            const MachineDef& def = Def(m.type);
            if (def.power == Power::Dynamo) { // (#5975) no fuel of its own: what was measured, at most what its shaft turns now
                if (m.euCap > 0 && freePermille[mi] > 0) gens.push_back({ mi, std::min(m.euCap * kFix / kCapTicks, (long long)def.euOut * freePermille[mi] * (kFix / 1000)) });
                continue;
            }
            if (def.power == Power::Generator) {
                if (m.euCap <= 0) continue;
                SumGen g{ mi, m.euCap * kFix / kCapTicks };
                g.fuelItem = m.fuel.count > 0 ? m.fuel.item : -1;
                for (int f : def.fuels) if (g.fuelItem < 0 && chestStock.count({ netOf(mi), f })) g.fuelItem = f;
                if (g.fuelItem < 0) { // (#6057) no item to take: what is left of the last one, spread over the rest of the advance
                    if (m.energy <= 0) continue;
                    g.eu = std::min(g.eu, ((long long)m.energy * std::max(1, def.euOut) + m.fuelEU) * kFix / (t1 - t));
                }
                gens.push_back(g);
                continue;
            }
            if (m.fire == kFireOut) continue;
            if (def.power == Power::Rotation && !m.capPerWindow.empty() && freePermille[mi] <= 0) { ps.machines[mi].status = MachineStatus::NoPower; continue; } // (#5975)
            if (m.type == PartType::GlyphCrusher) continue; // (#3794) ley-powered: no summary output
            for (const auto& [recipe, cap] : m.capPerWindow) {
                if (cap <= 0) continue;
                const Recipe& r = tables.recipes[recipe];
                // (#5975) one craft at a time at rated speed; a shaft machine as fast as its shaft turns it (over rated too)
                const long long top = (def.power == Power::Rotation ? (long long)freePermille[mi] * (kFix / 1000) : kFix) / std::max(1, TicksOf(m, r));
                SumNode n{ mi, recipe, std::min((long long)cap * kFix / kCapTicks, top) };
                if (def.power == Power::Fuel) {
                    n.fuelItem = m.fuel.count > 0 ? m.fuel.item : -1;
                    for (int f : def.fuels) if (n.fuelItem < 0 && chestStock.count({ netOf(mi), f })) n.fuelItem = f;
                    if (n.fuelItem < 0) continue;
                }
                if (nodeEu(mi) && (nodePn(mi) < 0 || nodeVolts(mi) < ps.powerNets[nodePn(mi)].voltage)) continue;
                nodes.push_back(n);
            }
        }
        // (#4872) The nodes and generators by item net and by power net, once a segment (each list in
        // ascending order, as the scans over all of them visited them): every loop below touches only its own net's.
        std::vector<std::vector<int>> netNodes(nets), netGens(nets), pnNodes(ps.powerNets.size()), pnGens(ps.powerNets.size());
        for (size_t k = 0; k < nodes.size(); ++k) {
            netNodes[netOf(nodes[k].mi)].push_back((int)k);
            const int pn = nodeEu(nodes[k].mi) ? nodePn(nodes[k].mi) : -1;
            if (pn >= 0 && pn < (int)pnNodes.size()) pnNodes[pn].push_back((int)k);
        }
        for (size_t g = 0; g < gens.size(); ++g) {
            netGens[netOf(gens[g].mi)].push_back((int)g);
            const int pn = ps.machines[gens[g].mi].powerNet;
            if (pn >= 0 && pn < (int)pnGens.size()) pnGens[pn].push_back((int)g);
        }
        // (#6009) The shaft machines behind each motor's net, and each cable net's motors and those shaft nets.
        std::map<int, std::vector<int>> shaftNodes;
        std::vector<std::vector<int>> pnMotors(ps.powerNets.size()), pnShafts(ps.powerNets.size());
        for (size_t j = 0; j < motors.size(); ++j) {
            if (!motors[j].on) continue;
            const int pn = ps.machines[motors[j].mi].powerNet;
            pnMotors[pn].push_back((int)j);
            if (std::find(pnShafts[pn].begin(), pnShafts[pn].end(), motors[j].net) == pnShafts[pn].end()) pnShafts[pn].push_back(motors[j].net);
            shaftNodes[motors[j].net];
        }
        for (size_t k = 0; k < nodes.size(); ++k) {
            const Machine& m = ps.machines[nodes[k].mi];
            if (Def(m.type).power != Power::Rotation) continue;
            if (auto it = shaftNodes.find(ps.rot.NetId(m.part)); it != shaftNodes.end()) it->second.push_back((int)k);
        }
        // A motor's EU a tick x kFix: its full draw for the share of the time its shaft has work, the busiest machine's (near it
        // draws while any has; their crafts are taken to overlap). All the time once a short supply stalls them (as near).
        std::set<int> stalledShafts;
        auto motorEu = [&](int net) {
            long long duty = stalledShafts.count(net) ? kFix : 0;
            for (int k : visit(shaftNodes[net])) { const SumNode& n = nodes[k]; duty = std::max(duty, Scaled(n.rate * TicksOf(ps.machines[n.mi], tables.recipes[n.recipe]), 1000, freePermille[n.mi])); }
            return std::min(duty, kFix) * Rotation::kMotorEuPerTick;
        };
        std::vector<std::pair<int, int>> lowered = fed; // the sources, motors on a short cable net turning slower
        // Per tick x kFix: what a node takes and makes of each item; what a generator burns.
        auto nodeNeeds = [&](const SumNode& n, std::vector<std::pair<int, long long>>& out) {
            const Recipe& r = tables.recipes[n.recipe];
            out.clear();
            for (const Stack& s : r.in) out.push_back({ s.item, n.rate * s.count });
            if (n.fuelItem >= 0) out.push_back({ n.fuelItem, n.rate * r.ticks / fuelOf(n.fuelItem) + 1 }); // (+1: rounding against the summary)
        };
        auto genBurn = [&](const SumGen& g) { if (g.fuelItem < 0) return 0LL; const int euOut = std::max(1, Def(ps.machines[g.mi].type).euOut); return g.drawn / ((long long)euOut * fuelOf(g.fuelItem)) + (g.drawn > 0 ? 1 : 0); };
        std::vector<std::pair<int, long long>> needs;
        for (int round = 0; round < kSolveRounds; ++round) {
            bool changed = false;
            auto scaleNode = [&](SumNode& n, long long num, long long den) { const long long v = Scaled(n.rate, num, den); if (v < n.rate) { n.rate = v; changed = true; } };
            // Power: a net's consumers share its generators' supply (the TickPlot rule: everyone slows equally).
            for (size_t pn = 0; pn < ps.powerNets.size(); ++pn) {
                long long demand = 0, supply = 0;
                for (int k : visit(pnNodes[pn])) { const SumNode& n = nodes[k]; const Recipe& r = tables.recipes[n.recipe]; demand += n.rate * EuOf(ps.machines[n.mi], r) * TicksOf(ps.machines[n.mi], r); } // (EU a tick while it crafts x the ticks of a craft)
                for (int g : visit(pnGens[pn])) supply += Scaled(gens[g].eu, gens[g].scale, kFix);
                for (int j : pnMotors[pn]) demand += motorEu(motors[j].net); // (#6009)
                if (demand > supply) for (int k : visit(pnNodes[pn])) scaleNode(nodes[k], supply, demand);
                if (demand > supply && !pnShafts[pn].empty()) {
                    // As near: a motor turns at the share of its EU it gets, in whole EU, and a machine then under its minimum speed stands.
                    const int rpm = (int)(Rotation::kMotorEuPerTick * supply / demand) * Rotation::kMotor.rpm / Rotation::kMotorEuPerTick;
                    for (int j : pnMotors[pn])
                        for (auto& [part, at] : lowered) if (part == ps.machines[motors[j].mi].part) at = std::min(at, rpm);
                    const std::vector<int> slow = ps.rot.FreeSourcePermille(loadParts, lowered);
                    for (int net : pnShafts[pn]) for (int k : visit(shaftNodes[net])) {
                        SumNode& n = nodes[k];
                        const int permille = slow[std::find(loadParts.begin(), loadParts.end(), ps.machines[n.mi].part) - loadParts.begin()];
                        if (permille <= 0) stalledShafts.insert(net);
                        scaleNode(n, supply, demand);
                        const long long top = (long long)permille * (kFix / 1000) / std::max(1, TicksOf(ps.machines[n.mi], tables.recipes[n.recipe]));
                        if (n.rate > top) { n.rate = top; changed = true; }
                    }
                }
                const long long used = std::min(demand, supply);
                for (int gi : visit(pnGens[pn])) { SumGen& g = gens[gi]; g.drawn = Scaled(Scaled(g.eu, g.scale, kFix), used, std::max(1LL, supply)); }
            }
            // Items: per net and item, what producers make (P) against what consumers without their own stock want (D').
            std::map<std::pair<int, int>, long long> made, want;
            for (const SumNode& n : nodes) {
                const Recipe& r = tables.recipes[n.recipe];
                for (const Stack& s : r.out) made[{ netOf(n.mi), s.item }] += n.rate * s.count;
                for (const Stack& s : r.chance) made[{ netOf(n.mi), s.item }] += n.rate * s.count / kChanceUnit; // (#1734) a fraction a craft
                nodeNeeds(n, needs);
                for (const auto& [item, need] : needs) if (!own[n.mi].count(item)) want[{ netOf(n.mi), item }] += need;
            }
            for (const SumGen& g : gens) if (!own[g.mi].count(g.fuelItem)) want[{ netOf(g.mi), g.fuelItem }] += genBurn(g);
            for (const auto& [key, w] : want) {
                const long long p = made.count(key) ? made[key] : 0;
                if (w <= p || chestStock.count(key)) continue; // enough made, or a chest covers the rest (until it empties: an event)
                for (int k : visit(netNodes[key.first])) {
                    SumNode& n = nodes[k];
                    if (own[n.mi].count(key.second)) continue;
                    nodeNeeds(n, needs);
                    for (const auto& [item, need] : needs) if (item == key.second && need > 0) { scaleNode(n, p, w); break; }
                }
                for (int gi : visit(netGens[key.first])) { SumGen& g = gens[gi]; if (g.fuelItem != key.second || own[g.mi].count(g.fuelItem)) continue; const long long v = Scaled(g.scale, p, w); if (v < g.scale) { g.scale = v; changed = true; } }
            }
            // Outputs: what is made and not taken needs a chest's room, or the maker's own room; else the maker slows to the take.
            for (const auto& [key, p] : made) {
                const long long w = want.count(key) ? want[key] : 0;
                if (p <= w || chestRoomFor(key.first, key.second) > 0) continue;
                long long fromRoomless = 0;
                for (int k : visit(netNodes[key.first])) {
                    const SumNode& n = nodes[k];
                    for (const Stack& s : tables.recipes[n.recipe].out) if (s.item == key.second && outRoom(n.mi, s.item) <= 0) fromRoomless += n.rate * s.count;
                }
                if (fromRoomless <= 0) continue;
                const long long take = std::max(0LL, w - (p - fromRoomless));
                for (int k : visit(netNodes[key.first])) {
                    SumNode& n = nodes[k];
                    for (const Stack& s : tables.recipes[n.recipe].out) if (s.item == key.second && outRoom(n.mi, s.item) <= 0) { scaleNode(n, take, fromRoomless); break; }
                }
            }
            // The conveyor budget: 8 items/s a network.
            const long long budget = (long long)kConveyorItemsPerSecond * kFix / kTicksPerSecond;
            std::vector<long long> flows(ps.itemNets.size(), 0); // (#4872) each net's flow in one pass over made and want
            for (const auto& [key, p] : made) if (key.first < (int)flows.size()) flows[key.first] += std::max(p, want.count(key) ? want[key] : 0LL);
            for (const auto& [key, w] : want) if (key.first < (int)flows.size() && !made.count(key)) flows[key.first] += w;
            for (int net = 0; net < (int)ps.itemNets.size(); ++net) {
                const long long flow = flows[net];
                if (flow <= budget) continue;
                for (int k : visit(netNodes[net])) scaleNode(nodes[k], budget, flow);
            }
            if (!changed) break;
        }
        // The next event: a stock that empties or a room that fills at these rates (ticks, rounded down; at least 1).
        long long dt = t1 - t;
        std::map<std::pair<int, int>, long long> made, want;
        std::vector<std::map<int, long long>> ownUse(nm), ownMake(nm);
        for (const SumNode& n : nodes) {
            const Recipe& r = tables.recipes[n.recipe];
            for (const Stack& s : r.out) { made[{ netOf(n.mi), s.item }] += n.rate * s.count; ownMake[n.mi][s.item] += n.rate * s.count; }
            nodeNeeds(n, needs);
            for (const auto& [item, need] : needs) { if (own[n.mi].count(item)) ownUse[n.mi][item] += need; else want[{ netOf(n.mi), item }] += need; }
        }
        for (const SumGen& g : gens) { const long long b = genBurn(g); if (own[g.mi].count(g.fuelItem)) ownUse[g.mi][g.fuelItem] += b; else want[{ netOf(g.mi), g.fuelItem }] += b; }
        for (int mi = 0; mi < nm; ++mi) for (const auto& [item, use] : ownUse[mi]) if (use > 0) dt = std::min(dt, own[mi][item] * kFix / use);
        for (const auto& [key, w] : want) { const long long p = made.count(key) ? made[key] : 0; if (w > p && chestStock.count(key)) dt = std::min(dt, chestStock[key] * kFix / (w - p)); }
        for (const auto& [key, p] : made) {
            const long long w = want.count(key) ? want[key] : 0;
            if (p <= w) continue;
            const long long room = chestRoomFor(key.first, key.second);
            if (room > 0) { dt = std::min(dt, room * kFix / (p - w)); continue; }
            for (int k : visit(netNodes[key.first])) { const int mi = nodes[k].mi; if (ownMake[mi].count(key.second) && ownMake[mi][key.second] > 0) dt = std::min(dt, outRoom(mi, key.second) * kFix / ownMake[mi][key.second]); } // (a machine with two recipes is seen twice: the min is the same)
        }
        // (#5975) A boiler burns when something on its engines' shafts works (warming: up to hot); it stops when its water or
        // fuel runs out (an event).
        std::vector<int> burning;
        std::unordered_set<int> working; // shaft nets with work this segment
        for (const SumNode& n : nodes) if (n.rate > 0 && Def(ps.machines[n.mi].type).power == Power::Rotation) working.insert(ps.rot.NetId(ps.machines[n.mi].part));
        for (const SumGen& g : gens) if (g.drawn > 0 && Def(ps.machines[g.mi].type).power == Power::Dynamo) working.insert(ps.rot.NetId(ps.machines[g.mi].part));
        for (int b : firing) {
            const Machine& m = ps.machines[b];
            const bool warming = m.heat < kHeatMax; // (not turning yet, so its loads show no work)
            bool load = warming;
            for (const auto& [part, boiler] : engines) load |= boiler == b && working.count(ps.rot.NetId(part)) > 0;
            if (!load) continue;
            burning.push_back(b);
            dt = std::min<long long>(dt, m.water / Def(m.type).waterPerTick);
            dt = std::min<long long>(dt, m.energy + (m.fuel.count > 0 ? (long long)m.fuel.count * fuelOf(m.fuel.item) : 0));
            if (warming) dt = std::min<long long>(dt, kHeatMax - m.heat);
        }
        dt = std::max(1LL, dt);
        for (int b : boilers) { // out of water or fuel, it cools and must warm again
            Machine& m = ps.machines[b];
            if (!std::binary_search(firing.begin(), firing.end(), b)) m.heat = (int)std::max(0LL, m.heat - dt);
        }
        for (int b : burning) {
            Machine& m = ps.machines[b];
            const int item = m.fuel.item, had = m.fuel.count;
            const int burnt = BurnFuel(m, Def(m.type), (int)dt);
            if (had > m.fuel.count) ps.stats.items[item].used.add(had - m.fuel.count);
            m.water -= burnt * Def(m.type).waterPerTick;
            m.heat = std::min(kHeatMax, m.heat + burnt);
        }
        // Apply the segment: crafts (whole ones, the rest carried), their inputs (own slots first, then what the net made,
        // then chests) and outputs (to what the net used, then chests, then the maker's own slots).
        std::vector<long long> crafts(nodes.size());
        for (size_t k = 0; k < nodes.size(); ++k) {
            long long& carry = ps.machines[nodes[k].mi].carry[nodes[k].recipe];
            const long long total = nodes[k].rate * dt + carry;
            crafts[k] = total / kFix;
            carry = total % kFix;
        }
        // (#6057) Generators, for the EU their consumers drew in whole crafts, as near (TickGenerator): the banked EU first, then
        // whole ticks of burn (the part tick banked), a new item only when the ticks of the last one run out. A net's
        // generators share by supply; what one has no fuel for, the others burn, and what none has is `shortBy`.
        struct GenBurn { long long ticks = 0, bank = 0, items = 0; };
        std::vector<long long> pnEuAll, shortBy; // per power net
        auto burnGens = [&](std::map<std::pair<int, int>, long long> pool) { // pool: a net's items left for its generators
            std::vector<GenBurn> burns(gens.size());
            pnEuAll.assign(pnNodes.size(), 0); shortBy.assign(pnNodes.size(), 0);
            for (size_t pn = 0; pn < pnNodes.size(); ++pn) { // (#4872) per power net, once
                for (int k : visit(pnNodes[pn])) { const Recipe& r = tables.recipes[nodes[k].recipe]; pnEuAll[pn] += crafts[k] * EuOf(ps.machines[nodes[k].mi], r) * TicksOf(ps.machines[nodes[k].mi], r); }
                for (int j : pnMotors[pn]) pnEuAll[pn] += (motorEu(motors[j].net) * dt + kFix - 1) / kFix; // (#6009) (rounded up)
                const std::vector<int>& gs = visit(pnGens[pn]);
                long long supply = 0;
                for (int g : gs) supply += Scaled(gens[g].eu, gens[g].scale, kFix);
                std::vector<long long> take(gs.size()), held(gs.size()), ownUsed(gs.size());
                auto grant = [&](size_t i, long long eu) { // what generator i can give of eu, holding the items for it
                    const SumGen& g = gens[gs[i]];
                    const Machine& m = ps.machines[g.mi];
                    const long long euOut = std::max(1, Def(m.type).euOut), bank = std::max(0, m.fuelEU), per = g.fuelItem >= 0 ? fuelOf(g.fuelItem) : 1;
                    const long long ticks = (std::max(0LL, eu - bank) + euOut - 1) / euOut;
                    long long more = g.fuelItem >= 0 ? (std::max(0LL, ticks - std::max(0, m.energy)) + per - 1) / per - held[i] : 0;
                    if (more > 0) {
                        const long long mine = own[g.mi].count(g.fuelItem) ? own[g.mi][g.fuelItem] : 0;
                        const long long a = std::min(more, mine - ownUsed[i]);
                        ownUsed[i] += a; held[i] += a; more -= a;
                        long long& left = pool[{ netOf(g.mi), g.fuelItem }];
                        const long long b = std::max(0LL, std::min(more, left));
                        left -= b; held[i] += b;
                    }
                    return std::min(eu, bank + (std::max(0, m.energy) + held[i] * per) * euOut);
                };
                auto dynamo = [&](size_t i) { return Def(ps.machines[gens[gs[i]].mi].type).power != Power::Generator; }; // (#5975) its boiler burnt above
                for (size_t i = 0; i < gs.size(); ++i) {
                    const long long give = Scaled(gens[gs[i]].eu, gens[gs[i]].scale, kFix);
                    const long long share = supply > 0 ? (long long)(((__int128)pnEuAll[pn] * give + supply - 1) / supply) : 0;
                    take[i] = dynamo(i) ? share : grant(i, share);
                    shortBy[pn] += share - take[i];
                }
                for (size_t i = 0; i < gs.size(); ++i) {
                    if (dynamo(i)) continue;
                    if (shortBy[pn] > 0) { const long long more = grant(i, take[i] + shortBy[pn]); shortBy[pn] -= more - take[i]; take[i] = more; }
                    const Machine& m = ps.machines[gens[gs[i]].mi];
                    const long long euOut = std::max(1, Def(m.type).euOut), fromBank = std::min<long long>(std::max(0, m.fuelEU), take[i]), need = take[i] - fromBank;
                    GenBurn& b = burns[gs[i]];
                    b.ticks = (need + euOut - 1) / euOut;
                    b.bank = std::max(0, m.fuelEU) - fromBank + b.ticks * euOut - need;
                    b.items = held[i];
                }
            }
            return burns;
        };
        // Whole items: a shortfall from rounding (an input that is not there) takes crafts away, never adds any.
        for (int pass = 0; pass < 8; ++pass) {
            std::map<std::pair<int, int>, long long> makeN, needN;
            std::vector<std::map<int, long long>> ownNeed(nm);
            for (size_t k = 0; k < nodes.size(); ++k) {
                const Recipe& r = tables.recipes[nodes[k].recipe];
                const int mi = nodes[k].mi;
                for (const Stack& s : r.out) makeN[{ netOf(mi), s.item }] += crafts[k] * s.count;
                for (const Stack& s : r.chance) makeN[{ netOf(mi), s.item }] += crafts[k] * s.count / kChanceUnit; // (#1734; the carry may add one)
                for (const Stack& s : r.in) ownNeed[mi][s.item] += crafts[k] * s.count;
                if (nodes[k].fuelItem >= 0) ownNeed[mi][nodes[k].fuelItem] += (crafts[k] * r.ticks + fuelOf(nodes[k].fuelItem) - 1) / fuelOf(nodes[k].fuelItem);
            }
            for (int mi = 0; mi < nm; ++mi) for (const auto& [item, need] : ownNeed[mi]) { const long long fromOwn = std::min(need, own[mi].count(item) ? own[mi][item] : 0LL); if (need > fromOwn) needN[{ netOf(mi), item }] += need - fromOwn; }
            bool short_ = false;
            for (const auto& [key, need] : needN) {
                const long long have = (makeN.count(key) ? makeN[key] : 0) + (chestStock.count(key) ? chestStock[key] : 0);
                if (need <= have) continue;
                short_ = true;
                for (int k : visit(netNodes[key.first])) {
                    if (crafts[k] <= 0) continue;
                    bool uses = nodes[k].fuelItem == key.second;
                    for (const Stack& s : tables.recipes[nodes[k].recipe].in) uses |= s.item == key.second;
                    if (uses) crafts[k] = crafts[k] * have / need;
                }
            }
            std::map<std::pair<int, int>, long long> pool = chestStock; // (#6057) and the generators' fuel
            for (const auto& [key, n] : makeN) pool[key] += n;
            for (const auto& [key, n] : needN) pool[key] -= n;
            burnGens(std::move(pool));
            for (size_t pn = 0; pn < pnNodes.size(); ++pn) {
                if (shortBy[pn] <= 0) continue;
                for (int k : visit(pnNodes[pn])) if (crafts[k] > 0) { crafts[k] = Scaled(crafts[k], std::max(0LL, pnEuAll[pn] - shortBy[pn]), pnEuAll[pn]); short_ = true; }
            }
            if (!short_) break;
        }
        // (#2071) Drills: as many crafts as their grant and their deposit's pool hold (this runs on the sim thread between
        // ticks, plot by plot, so it draws the shared pool directly), and their grade's extra ore into their own slots.
        for (size_t k = 0; k < nodes.size(); ++k) {
            Machine& m = ps.machines[nodes[k].mi];
            if (!m.drill || crafts[k] <= 0) continue;
            if (!m.deposit || m.tooClose) { crafts[k] = 0; continue; }
            auto it = depositLeft.try_emplace({ ps.body, m.deposit }, m.depositPool).first;
            crafts[k] = std::min(crafts[k], m.depBudget + std::max(0LL, it->second));
            const long long fromBudget = std::min<long long>(crafts[k], m.depBudget);
            m.depBudget -= (int)fromBudget; it->second -= crafts[k] - fromBudget;
            const Recipe& r = tables.recipes[nodes[k].recipe];
            if (m.depGrade > 100 && !r.out.empty()) {
                const long long extra = (crafts[k] * (m.depGrade - 100) + m.gradeCarry) / 100;
                m.gradeCarry = (int)((crafts[k] * (m.depGrade - 100) + m.gradeCarry) % 100);
                const int left = AddItems(m.out, kSlots, r.out[0].item, (int)std::min<long long>(extra, 1 << 20)); // (no room: lost, as the summary's own outputs)
                if (extra > left) ps.stats.items[r.out[0].item].made.add(extra - left);
            }
        }
        // Take the inputs.
        std::map<std::pair<int, int>, long long> fromNet, makeN;
        auto takeFrom = [&](int mi, int item, long long n) { // own slots (inputs, then the fuel slot); returns what is left
            Machine& m = ps.machines[mi];
            const long long a = std::min<long long>(n, CountItems(m.in.data(), InSlots(m), item));
            if (a > 0) TakeItems(m.in.data(), InSlots(m), item, (int)a);
            n -= a;
            if (n > 0 && m.fuel.item == item && m.fuel.count > 0) { const long long b = std::min<long long>(n, m.fuel.count); m.fuel.count -= (int)b; if (!m.fuel.count) m.fuel.item = -1; n -= b; }
            return n;
        };
        for (size_t k = 0; k < nodes.size(); ++k) {
            if (crafts[k] <= 0) continue;
            const Recipe& r = tables.recipes[nodes[k].recipe];
            const int mi = nodes[k].mi;
            for (const Stack& s : r.in) { const long long left = isMb(mi) ? takePool(mi, s.item, crafts[k] * s.count) : takeFrom(mi, s.item, crafts[k] * s.count); if (left && !isMb(mi)) fromNet[{ netOf(mi), s.item }] += left; ps.stats.items[s.item].used.add(crafts[k] * s.count); }
            if (nodes[k].fuelItem >= 0) { const long long nf = (crafts[k] * r.ticks + fuelOf(nodes[k].fuelItem) - 1) / fuelOf(nodes[k].fuelItem); const long long left = takeFrom(mi, nodes[k].fuelItem, nf); if (left) fromNet[{ netOf(mi), nodes[k].fuelItem }] += left; ps.stats.items[nodes[k].fuelItem].used.add(nf); }
            for (const Stack& s : r.out) { makeN[{ netOf(mi), s.item }] += crafts[k] * s.count; ps.stats.items[s.item].made.add(crafts[k] * s.count); }
            for (const Stack& s : r.chance) { // (#1734) outputs by chance: the machine's carry, as when it runs near
                int& c = ps.machines[mi].chanceCarry[s.item];
                const long long all = c + crafts[k] * s.count;
                c = (int)(all % kChanceUnit);
                if (all >= kChanceUnit) { makeN[{ netOf(mi), s.item }] += all / kChanceUnit; ps.stats.items[s.item].made.add(all / kChanceUnit); }
            }
        }
        // What the net made covers what it needed; the rest of the need comes out of its chests; the rest of the making goes
        // into its chests, then its makers' own output slots.
        for (const auto& [key, need] : fromNet) {
            const long long fromMade = std::min(need, makeN.count(key) ? makeN[key] : 0LL);
            if (fromMade) makeN[key] -= fromMade;
            long long left = need - fromMade;
            for (int mi : visit(netChests[key.first])) {
                if (left <= 0) break;
                Machine& c = ps.machines[mi];
                const long long a = std::min<long long>(left, CountItems(c.in.data(), kChestSlots, key.second));
                if (a > 0) { TakeItems(c.in.data(), kChestSlots, key.second, (int)a); left -= a; c.dirty = true; }
            }
        }
        // (#6057) The generators burn, from what is really left: their own slots, what the net made, its chests.
        std::map<std::pair<int, int>, long long> fuelPool;
        for (const SumGen& g : gens) {
            const std::pair<int, int> key{ netOf(g.mi), g.fuelItem };
            if (g.fuelItem < 0 || fuelPool.count(key)) continue;
            long long& n = fuelPool[key];
            n = makeN.count(key) ? makeN[key] : 0;
            for (int mi : visit(netChests[key.first])) n += CountItems(ps.machines[mi].in.data(), kChestSlots, key.second);
        }
        const std::vector<GenBurn> burns = burnGens(std::move(fuelPool));
        for (size_t g = 0; g < gens.size(); ++g) {
            Machine& m = ps.machines[gens[g].mi];
            if (Def(m.type).power != Power::Generator) continue;
            const int item = gens[g].fuelItem;
            if (burns[g].items > 0) {
                const std::pair<int, int> key{ netOf(gens[g].mi), item };
                long long left = takeFrom(gens[g].mi, item, burns[g].items);
                const long long fromMade = std::min(left, makeN.count(key) ? makeN[key] : 0LL);
                if (fromMade) { makeN[key] -= fromMade; left -= fromMade; }
                for (int mi : visit(netChests[key.first])) {
                    if (left <= 0) break;
                    Machine& c = ps.machines[mi];
                    const long long a = std::min<long long>(left, CountItems(c.in.data(), kChestSlots, item));
                    if (a > 0) { TakeItems(c.in.data(), kChestSlots, item, (int)a); left -= a; c.dirty = true; }
                }
                ps.stats.items[item].used.add(burns[g].items);
            }
            m.energy = (int)std::max(0LL, m.energy + (item >= 0 ? burns[g].items * fuelOf(item) : 0) - burns[g].ticks);
            m.fuelEU = (int)burns[g].bank;
        }
        for (auto& [key, extra] : makeN) {
            long long left = extra;
            // (#3897) A composed key: one copy a slot with its record, the maker's out slots first, the chests the overflow.
            if (left > 0 && Composed_Is(tables.name(key.second))) {
                const std::string name = tables.name(key.second);
                for (int k : visit(netNodes[key.first])) {
                    if (left <= 0) break;
                    Machine& m = ps.machines[nodes[k].mi];
                    if (isMb(nodes[k].mi)) continue;
                    const Recipe& r = tables.recipes[nodes[k].recipe];
                    bool makes = false;
                    for (const Stack& s : r.out) if (s.item == key.second) makes = true;
                    if (!makes) continue;
                    std::vector<std::string> parts;
                    for (const Stack& p : r.in) parts.push_back(tables.name(p.item));
                    const std::string dataFirst = Composed_FromParts(name, parts, m.quality);
                    if (dataFirst.empty()) break; // no record: the plain path below places it
                    const std::string dataRest = m.quality == 100 ? dataFirst : Composed_FromParts(name, parts, 100);
                    m.quality = 100; // (#1446 2c) used once
                    bool firstUsed = false;
                    for (int q = 0; q < kSlots && left > 0; ++q) if (m.out[q].count <= 0) {
                        m.out[q] = Stack{}; m.out[q].item = key.second; m.out[q].count = 1; m.out[q].data = firstUsed ? dataRest : dataFirst; firstUsed = true; --left;
                    }
                    for (int mi : visit(netChests[key.first])) {
                        if (left <= 0) break;
                        Machine& c = ps.machines[mi];
                        for (int q = 0; q < kChestSlots && left > 0; ++q) if (c.in[q].count <= 0) {
                            c.in[q] = Stack{}; c.in[q].item = key.second; c.in[q].count = 1; c.in[q].data = firstUsed ? dataRest : dataFirst; firstUsed = true; --left;
                        }
                    }
                }
            }
            for (int mi : visit(netChests[key.first])) {
                if (left <= 0) break;
                Machine& c = ps.machines[mi];
                left = AddItems(c.in.data(), kChestSlots, key.second, (int)left);
                c.dirty = true;
            }
            for (int k : visit(netNodes[key.first])) {
                if (left <= 0) break;
                for (const Stack& s : tables.recipes[nodes[k].recipe].out) if (s.item == key.second && left > 0) left = placeOut(nodes[k].mi, key.second, left);
            }
        }
        for (Machine& m : ps.machines) { m.dirty = true; m.asleep = false; } // (back near, everything looks again)
        for (size_t k = 0; k < nodes.size(); ++k) ps.machines[nodes[k].mi].status = crafts[k] > 0 ? MachineStatus::Working : MachineStatus::Idle;
        CountStatusTicks(ps.stats, ps.machines, dt); // (#1199 counters: the bottleneck finder sees far plots too)
        if (summaryLog) {
            long long c = 0, rates = 0;
            for (size_t k = 0; k < nodes.size(); ++k) { c += crafts[k]; rates += nodes[k].rate; }
            logCrafts += c;
            LOG_INFO("Factory", "summary: plot %u segment %d: %lld ticks, %zu nodes at %lld crafts/Mtick in all, %lld crafts\n", ps.plot, segment, dt, nodes.size(), rates, c);
        }
        t += dt;
    }
    if (summaryLog) LOG_INFO("Factory", "summary: plot %u advanced %lld -> %lld (%d segments, %lld crafts)\n", ps.plot, t0, t, segment, logCrafts);
}

// The watched cable's network (#570), under viewMutex.
void FillCableView() {
    const auto& [b, pl, x, y, z] = cableKey;
    cableView = CableView{};
    const PlotSim* p = FindPlot(b, pl);
    if (!p) return;
    cableView.valid = true;
    auto it = p->cableNet.find(Int3{ x, y, z });
    if (it == p->cableNet.end() || it->second < 0 || it->second >= (int)p->powerNets.size()) return;
    const Net& net = p->powerNets[it->second];
    cableView.voltage = net.voltage;
    for (int mi : net.machines) {
        const Power pw = Def(p->machines[mi].type).power;
        cableView.generators += pw == Power::Generator || pw == Power::Dynamo; cableView.batteries += pw == Power::Battery; cableView.consumers += pw == Power::Eu || pw == Power::Motor;
    }
    cableView.supply = (float)net.supply / (float)net.ticks;
    cableView.demand = (float)net.demand / (float)net.ticks;
}

// (#3913) The item an anvil shows: its finished piece, else the last one put on; -1 when bare.
int AnvilPiece(const Machine& m) {
    int item = -1;
    for (int i = 0; i < kSlots && item < 0; ++i) if (!Empty(m.out[i])) item = m.out[i].item;
    for (int i = InSlots(m) - 1; i >= 0 && item < 0; --i) if (!Empty(m.in[i])) item = m.in[i].item;
    return item;
}

void FillView(const PlotSim& ps, int part, MachineView& v) {
    v = MachineView{};
    auto rotationLine = [&]() { // (#1269)
        v.rotation = true;
        v.rpm = (float)std::abs(ps.rot.SpeedMilli(part)) / 1000.0f;
        v.rotStatus = Rotation::StatusName(ps.rot.StatusOf(part));
        if (const Rotation::NetResult* n = ps.rot.NetOf(part)) {
            v.speedPercent = n->ratio / 10; v.stressPercent = Rotation::StressPercent(*n);
            v.rotLimit = Rotation::LimitedName(n->limiting); // (#5636)
            v.rotJam = Rotation::JamName(n->jam); v.capacity = (int)n->capacity; v.demand = (int)(n->demandMilli / 1000);
        }
    };
    auto it = ps.byPart.find(part);
    if (it == ps.byPart.end()) { // (#1311) a shaft, cog, crank or gauge is no machine: its view is the rotation line alone
        if (ps.rot.Has(part)) { v.valid = true; rotationLine(); }
        return;
    }
    const Machine& m = ps.machines[it->second];
    v.valid = true;
    v.status = m.status;
    if (m.recipe >= 0) { v.progress = m.progress; v.duration = TicksOf(m, tables.recipes[m.recipe]); }
    else if (m.mode == 1 && m.disSlot >= 0 && m.disTicks > 0) { v.progress = m.progress; v.duration = m.disTicks; } // (#1427 L7c)
    else if (!m.jobs.empty()) { // (#1429 PR 4) a structure: its first job's progress
        const Machine::MbJob& j = m.jobs[0];
        v.progress = j.progress; v.duration = TicksOf(m, tables.recipes[j.recipe]);
    }
    v.energy = m.energy;
    v.energyMax = m.type == PartType::Battery ? kBatteryCapacity : m.type == PartType::RuinCache ? m.lockEU : 0; // (#2181) a cache: its lock's EU, for a joined client's prompt
    v.hasFuelSlot = HasFuelSlot(m.type);
    v.hotOutputs = HeatsItems(m.type);
    v.canLight = m.type == PartType::Campfire;
    v.fire = m.fire;
    if (m.alt >= 0 && m.alt < (int)altIds.size()) v.alt = altIds[m.alt]; // (#2072)
    v.mode = m.mode; // (#1271 L6c)
    v.pick = m.pick >= 0 ? tables.name(m.pick) : std::string(); // (#1271 L6c)
    if (m.drill && m.deposit) { // (#2071) its deposit's pool (not yet seeded: the full pool) and its own unmined grant
        const auto d = depositLeft.find({ ps.body, m.deposit });
        v.depositLeft = std::max(0LL, d != depositLeft.end() ? d->second : m.depositPool) + m.depBudget;
    }
    if (m.fuel.count > 0) v.fuelSlot = { tables.name(m.fuel.item), m.fuel.count };
    if (Def(m.type).waterPerTick > 0) { v.water = m.water; v.waterMax = kWaterTank; v.heat = m.heat; v.heatMax = kHeatMax; }
    else if (MbBoiler(m)) { v.water = m.water; v.waterMax = WaterTankOf(m); v.heat = m.heat; v.heatMax = kMbBoilerHeatMax; } // (#2260)
    else if (m.hatch == kHatchFluidIn) { v.water = m.water; v.waterMax = WaterTankOf(m); }
    auto list = [](const Stack* s, int n) { // totals per item in slot order (#567: a chest of coal is "coal x3200", not 50 entries)
        std::vector<std::pair<int, int>> total;
        for (int i = 0; i < n; ++i) {
            if (s[i].count <= 0) continue;
            auto it = std::find_if(total.begin(), total.end(), [&](const auto& t) { return t.first == s[i].item; });
            if (it == total.end()) total.push_back({ s[i].item, s[i].count }); else it->second += s[i].count;
        }
        std::string out;
        for (const auto& t : total) { if (!out.empty()) out += ", "; out += tables.name(t.first) + " x" + std::to_string(t.second); }
        return out.empty() ? std::string("-") : out;
    };
    v.input = list(m.in.data(), InSlots(m));
    v.output = list(m.out, kSlots);
    for (int i = 0; i < InSlots(m); ++i) { v.inSlots.push_back({ !Empty(m.in[i]) ? tables.name(m.in[i].item) : std::string(), m.in[i].count }); v.inCenti.push_back(m.in[i].centi); v.inData.push_back(m.in[i].data); v.inFresh.push_back(m.in[i].freshLeft); } // (#1102; #1446 data; #3906 fresh)
    if (m.type != PartType::Chest) for (int i = 0; i < kSlots; ++i) { v.outSlots.push_back({ m.out[i].count > 0 ? tables.name(m.out[i].item) : std::string(), m.out[i].count }); v.outData.push_back(m.out[i].count > 0 ? m.out[i].data : std::string()); } // (#1446 2c)
    if (Def(m.type).power == Power::Rotation) rotationLine();
}

// (#5118) Sim thread, under simMutex: a copy of the production statistics as of this tick. It only reads the plots.
std::shared_ptr<const StatsSnap> CopyStats(long long tick) {
    auto snap = std::make_shared<StatsSnap>();
    snap->seconds = statSeconds; snap->tick = tick;
    snap->plots.reserve(plots.size());
    for (const PlotSim& ps : plots) {
        StatsSnap::Plot& p = snap->plots.emplace_back();
        p.body = ps.body; p.plot = ps.plot; p.summary = ps.mode == PlotSim::Mode::Summary; p.stats = ps.stats;
        for (const Machine& m : ps.machines) {
            StatKind& sk = p.kinds[(int)m.type]; sk.type = (int)m.type; ++sk.count; ++sk.now[StatusSlot(m.status)];
            if (m.type == PartType::Battery) { p.batteryEnergy += m.energy; p.batteryCapacity += kBatteryCapacity; }
        }
    }
    return snap;
}

// (#1269) Each near plot's rotation parts as of this tick (viewMutex held); far plots, and plots without any, publish none.
void PublishRotation(bool reset) {
    if (reset) rotView.clear();
    for (const PlotSim& ps : plots) {
        const std::pair<uint64_t, uint32_t> key{ ps.body, ps.plot };
        if (!ps.nearPlayer || ps.rot.empty()) { rotView.erase(key); continue; }
        std::vector<RotPub>& out = rotView[key];
        out.clear();
        for (const RotationPartMsg& rp : ps.rot.parts) {
            RotPub p;
            p.part = rp.part; p.milli = ps.rot.SpeedMilli(rp.part); p.status = ps.rot.StatusOf(rp.part);
            if (const Rotation::NetResult* n = ps.rot.NetOf(rp.part)) p.net = *n;
            out.push_back(p);
        }
    }
}

// A belt's and (#1695) a tube's line for drawing.
void BeltView(const BeltLine& b, Factory::BeltLineView& l) {
    l.run = b.id; l.speed = b.speed; l.asleep = b.asleep; l.length = b.length;
    l.pos = Belt_Positions(b);
    l.items.clear();
    for (const BeltItem& it : b.items) l.items.push_back(it.item);
}
void TubeView(const TubeLine& b, Factory::BeltLineView& l) {
    l.run = b.id; l.speed = b.speed; l.asleep = b.asleep; l.length = b.length;
    l.pos.clear(); l.items.clear();
    int64_t pos = b.length;
    for (const TubePacket& it : b.packets) {
        pos -= it.gap;
        l.pos.push_back(pos); l.items.push_back(it.item);
    }
}

// (#2053) Each near plot's belt items as of this tick (viewMutex held), for drawing; far plots and plots without belts
// publish none. A few thousand items at most near the player: copied whole every tick.
void PublishBelts(bool reset, long long tick) {
    if (reset) beltView.clear();
    for (const PlotSim& ps : plots) {
        const std::pair<uint64_t, uint32_t> key{ ps.body, ps.plot };
        if (!ps.nearPlayer || (ps.belts.empty() && ps.tubes.empty())) { beltView.erase(key); continue; }
        Factory::BeltPlotView& v = beltView[key];
        v.tick = tick;
        v.lines.resize(ps.belts.size() + ps.tubes.size());
        v.names.clear();
        auto name = [&v](int item) {
            for (const auto& n : v.names) if (n.first == item) return;
            v.names.push_back({ item, tables.name(item) });
        };
        for (size_t i = 0; i < ps.belts.size(); ++i) {
            Factory::BeltLineView& l = v.lines[i];
            BeltView(ps.belts[i], l);
            for (int item : l.items) name(item);
        }
        for (size_t i = 0; i < ps.tubes.size(); ++i) { // (#1695) tube items draw as belt items do
            Factory::BeltLineView& l = v.lines[ps.belts.size() + i];
            TubeView(ps.tubes[i], l);
            for (int item : l.items) name(item);
        }
    }
}

// (#4874) The machine views, built in two steps so the sim's view mutex is held for the short one only: ScanMachineViews reads
// the plots (sim thread data: nothing else writes them) into local vectors and maps with no lock held; ApplyMachineViews, under
// viewMutex, moves them into the published maps, touching only what changed. The lists published are what the single locked pass
// built before (the multiplayer host sends them: hostserver.cpp), in the same order.
struct PlotViewScan {
    bool near = false;
    std::vector<int> working, chests, stalled, unpowered;
    std::vector<int> rated;      // the working machines on a short share of their EU, parallel to ratePercent
    std::vector<int> ratePercent;
    std::vector<std::pair<int, int>> anvils;
    std::vector<std::tuple<int, Factory::ForgeHeights, int>> grids; // (#5123)
    uint64_t chestHash = 0;
};
struct MachineViewScan {
    std::vector<PlotViewScan> plots; // parallel to `plots`
    std::map<std::tuple<uint64_t, uint32_t, int>, int> tank, pump, pumpHeld;
};
void ScanMachineViews(MachineViewScan& out) {
    out.plots.resize(plots.size());
    out.tank.clear(); out.pump.clear(); out.pumpHeld.clear();
    for (size_t pi = 0; pi < plots.size(); ++pi) {
        const PlotSim& ps = plots[pi];
        PlotViewScan& sc = out.plots[pi];
        sc = PlotViewScan{};
        // Boilers' tank room and pumps' water (every plot; few machines): one pass.
        for (const Machine& m : ps.machines) {
            if (Def(m.type).waterPerTick > 0 || m.hatch == kHatchFluidIn) out.tank[std::make_tuple(ps.body, ps.plot, m.part)] = WaterTankOf(m) - m.water; // (#2260) and fluid input hatches
            else if (m.type == PartType::WaterPump || m.type == PartType::RotaryPump) { int w = 0; for (int i = 0; i < kSlots; ++i) if (m.out[i].count > 0) w += m.out[i].count; out.pump[std::make_tuple(ps.body, ps.plot, m.part)] = w; } // (#1734) the rotary pump too
            if (m.pumpHeld > 0) out.pumpHeld[std::make_tuple(ps.body, ps.plot, m.part)] = m.pumpHeld; // (#6371)
        }
        if (!ps.nearPlayer) continue;
        sc.near = true;
        uint64_t h = 1469598103934665603ull; // FNV-1a over the chests' parts and slots
        auto mix = [&h](uint64_t v) { h = (h ^ v) * 1099511628211ull; };
        for (const Machine& m : ps.machines) {
            if (m.status == MachineStatus::Working) sc.working.push_back(m.part);
            else if (m.status != MachineStatus::Idle && m.status != MachineStatus::NoLoad) { // (#1243)
                sc.stalled.push_back(m.part);
                if (m.status == MachineStatus::NoPower) sc.unpowered.push_back(m.part); // (#2773) the unpowered look
            }
            if (m.type == PartType::Anvil) { // (#1613) its workpiece, drawn on it (#3913)
                const int item = AnvilPiece(m);
                if (item >= 0) sc.anvils.push_back({ m.part, item });
                // (#5123) not while a finished piece waits in the output: it keeps its own drawing
                if (m.forgePat && std::all_of(m.out, m.out + kSlots, [](const Stack& s) { return Empty(s); })) sc.grids.push_back({ m.part, m.forge.h, m.forge.heat });
            }
            if (m.status == MachineStatus::Working && PowerOf(m) == Power::Eu) { // (#1356) an EU machine on a short share of its recipe's EU runs slower
                const int need = JobEu(m);
                if (need > 0) {
                    const int rate = std::min(100, (int)((long long)m.received * 100 / need));
                    if (rate < 100) { sc.rated.push_back(m.part); sc.ratePercent.push_back(rate); }
                }
            }
            if (m.type != PartType::Chest) continue;
            sc.chests.push_back(m.part);
            mix((uint64_t)m.part);
            for (int i = 0; i < kChestSlots; ++i) if (m.in[i].count > 0) mix(((uint64_t)(uint32_t)m.in[i].item << 32) ^ (uint64_t)(uint32_t)(m.in[i].count * 64 + i));
        }
        sc.chestHash = h;
    }
}
// viewMutex held. `rebuild`: a reset or a moved plot, every near view is built from scratch.
void ApplyMachineViews(MachineViewScan& scan, bool rebuild) {
    pumpView.swap(scan.pump);
    pumpHeldView.swap(scan.pumpHeld);
    tankView.swap(scan.tank);
    if (rebuild) {
        workingView.clear(); workingByPlot.clear(); chestView.clear(); stalledByPlot.clear(); unpoweredByPlot.clear(); anvilView.clear(); anvilGridView.clear(); workRateByPart.clear();
        for (PlotSim& ps : plots) ps.pub = PlotSim::Published{};
    }
    for (size_t pi = 0; pi < plots.size(); ++pi) {
        PlotSim& ps = plots[pi];
        PlotViewScan& sc = scan.plots[pi];
        PlotSim::Published& pub = ps.pub;
        auto unpublishRates = [&] { for (int part : pub.rated) workRateByPart.erase(WorkingKey(ps.body, ps.plot, part)); pub.rated.clear(); };
        auto unpublishWorking = [&] { for (int part : pub.working) workingView.erase(WorkingKey(ps.body, ps.plot, part)); unpublishRates(); workingByPlot.erase({ ps.body, ps.plot }); pub.working.clear();
                                      stalledByPlot.erase({ ps.body, ps.plot }); pub.stalled.clear();
                                      unpoweredByPlot.erase({ ps.body, ps.plot }); pub.unpowered.clear(); };
        auto unpublishChests = [&] { for (int part : pub.chests) chestView.erase(std::make_tuple(ps.body, ps.plot, part)); pub.chests.clear(); };
        auto unpublishAnvils = [&] { for (const auto& a : pub.anvils) anvilView.erase(std::make_tuple(ps.body, ps.plot, a.first)); pub.anvils.clear(); };
        auto unpublishGrids = [&] { for (const auto& g : pub.grids) anvilGridView.erase(std::make_tuple(ps.body, ps.plot, std::get<0>(g))); pub.grids.clear(); };
        if (!sc.near) {
            if (pub.near) { unpublishWorking(); unpublishChests(); unpublishAnvils(); unpublishGrids(); pub.near = false; }
            continue;
        }
        if (!pub.near || sc.working != pub.working) {
            unpublishWorking();
            for (int part : sc.working) workingView.insert(WorkingKey(ps.body, ps.plot, part));
            if (!sc.working.empty()) workingByPlot[{ ps.body, ps.plot }] = sc.working;
            pub.working = std::move(sc.working);
        }
        if (!pub.near || sc.stalled != pub.stalled) { // (#1243) machine sounds' stall cues
            if (sc.stalled.empty()) stalledByPlot.erase({ ps.body, ps.plot }); else stalledByPlot[{ ps.body, ps.plot }] = sc.stalled;
            pub.stalled = std::move(sc.stalled);
        }
        if (!pub.near || sc.unpowered != pub.unpowered) {
            if (sc.unpowered.empty()) unpoweredByPlot.erase({ ps.body, ps.plot }); else unpoweredByPlot[{ ps.body, ps.plot }] = sc.unpowered;
            pub.unpowered = std::move(sc.unpowered);
        }
        // (#1356, #4874) only the rated machines touch workRateByPart: the entries the plot published last time go, this tick's are set
        unpublishRates();
        for (size_t i = 0; i < sc.rated.size(); ++i) workRateByPart[WorkingKey(ps.body, ps.plot, sc.rated[i])] = sc.ratePercent[i];
        pub.rated = std::move(sc.rated);
        if (!pub.near || sc.chestHash != pub.chestHash || sc.chests != pub.chests) {
            unpublishChests();
            for (const Machine& m : ps.machines) {
                if (m.type != PartType::Chest) continue;
                auto& v = chestView[std::make_tuple(ps.body, ps.plot, m.part)];
                for (int i = 0; i < kChestSlots; ++i) if (m.in[i].count > 0 && Plain(m.in[i])) v.push_back({ m.in[i].item, m.in[i].count }); // (#1446) crafting from chests never takes an item with data
            }
            pub.chests = std::move(sc.chests);
            pub.chestHash = sc.chestHash;
        }
        if (!pub.near || sc.anvils != pub.anvils) {
            unpublishAnvils();
            for (const auto& a : sc.anvils) anvilView[std::make_tuple(ps.body, ps.plot, a.first)] = a.second;
            pub.anvils = std::move(sc.anvils);
        }
        if (!pub.near || sc.grids != pub.grids) { // (#5123)
            unpublishGrids();
            for (const auto& g : sc.grids) anvilGridView[std::make_tuple(ps.body, ps.plot, std::get<0>(g))] = { std::get<1>(g), std::get<2>(g) };
            pub.grids = std::move(sc.grids);
        }
        pub.near = true;
    }
}

// (#4876 step 0) The timers' log: every slow tick with its phases, a summary every 100 ticks, and the worst tick since the
// factory was last reset (its number and biggest phase). Sim thread only.
constexpr float kSlowTickMs = 10.0f; // a fifth of a 20 Hz tick
constexpr int kSlowLines = 20;       // per 100-tick window; after this many, only a new worst is logged
struct TickTimers {
    PhaseMs sum{}, worstPhases{};
    float total = 0, max = 0, worst = 0;
    long long maxTick = 0, worstTick = 0;
    int ticks = 0, slow = 0, slowLogged = 0;
};

const char* const kPhaseNames[kPhases] = { "lock", "apply", "cmd", "summary", "mb", "rotation", "power", "machines", "wake", "items", "belts", "tubes", "views" };
int BiggestPhase(const PhaseMs& p) { return (int)(std::max_element(p.begin(), p.end()) - p.begin()); }
// `total` less the phases is `other`; with workers the plot phases are summed thread time, so `other` can be negative
std::string PhaseText(const PhaseMs& p, float total, float scale) {
    std::string out;
    float other = total;
    for (int i = 0; i < kPhases; ++i) { char b[40]; snprintf(b, sizeof b, " %s %.2f", kPhaseNames[i], p[i] * scale); out += b; other -= p[i]; }
    char b[40]; snprintf(b, sizeof b, " other %.2f", other * scale); out += b;
    if (workerCount > 1) out += " (plot phases are summed thread time)";
    return out;
}

void TimersTick(TickTimers& tt, long long tick, float total, const PhaseMs& p) {
    const bool newWorst = total > tt.worst;
    if (newWorst) { tt.worst = total; tt.worstTick = tick; tt.worstPhases = p; }
    if (total > tt.max) { tt.max = total; tt.maxTick = tick; }
    if (total >= kSlowTickMs) {
        ++tt.slow;
        if (tt.slowLogged < kSlowLines || newWorst) {
            ++tt.slowLogged;
            LOG_INFO("FactoryTimers", "slow tick #%lld: %.2f ms (biggest %s); ms:%s\n", tick, total, kPhaseNames[BiggestPhase(p)], PhaseText(p, total, 1.0f).c_str());
        }
    }
    tt.total += total;
    for (int i = 0; i < kPhases; ++i) tt.sum[i] += p[i];
    if (++tt.ticks < 100) return;
    LOG_INFO("FactoryTimers", "100 ticks to #%lld: mean %.3f ms, max %.2f ms at #%lld, %d ticks >= %.0f ms; mean ms:%s; worst since reset #%lld %.2f ms (biggest %s)\n",
             tick, tt.total / tt.ticks, tt.max, tt.maxTick, tt.slow, kSlowTickMs, PhaseText(tt.sum, tt.total, 1.0f / tt.ticks).c_str(), tt.worstTick, tt.worst, kPhaseNames[BiggestPhase(tt.worstPhases)]);
    tt.sum = {}; tt.total = tt.max = 0; tt.ticks = tt.slow = tt.slowLogged = 0;
}

ApplyTimer::~ApplyTimer() {
    if (!timersOn) return;
    float ms = 0;
    whole(ms);
    timersApplyMs += ms;
    std::string parts;
    float nets = 0;
    for (int i = 0; i < kApPhases; ++i) {
        char buf[32]; snprintf(buf, sizeof buf, " %s %.2f", kApplyNames[i], applyMs[i]); parts += buf;
        if (i >= kApCells && i <= kApAdjacent) nets += applyMs[i];
    }
    LOG_INFO("FactoryTimers", "apply tick #%lld plot %u: %.2f ms%s (nets %.2f, belts %.2f, tubes %.2f;%s), %zu machines\n",
             tickCount.load(), L.plot, ms, noOp ? " no-op" : "", nets, applyMs[kApBelts], applyMs[kApTubes], parts.c_str(), L.machines.size());
}

void SimLoop() {
    Log_SetThreadName("factory");
    using clk = std::chrono::steady_clock;
    double emaMs = 0.0, maxMs = 0.0;
    TickTimers timers; // (#4876 step 0)
    while (running) {
        {   // One tick per credit from the sim clock (#315).
            std::unique_lock<std::mutex> lk(creditMutex);
            creditCv.wait_for(lk, std::chrono::milliseconds(100), [] { return tickCredit.load() > 0 || !running; });
            if (!running) break;
            if (tickCredit.load() <= 0) continue;
            --tickCredit;
            ++ticksTaken;
        }
        const auto t0 = clk::now();
        {
            std::lock_guard<std::mutex> lock(simMutex);
            float lockMs = 0, summaryMs = 0; // (#4876 step 0)
            if (timersOn) { lockMs = std::chrono::duration<float, std::milli>(clk::now() - t0).count(); timersApplyMs = 0; }
            // Commands.
            std::vector<LayoutMsg> layouts;
            std::vector<ItemMsg> items;
            std::vector<std::pair<uint64_t, std::pair<uint32_t, bool>>> nears;
            std::vector<MoveMsg> moves;
            std::vector<MoveMachinesMsg> movedMachines;
            std::vector<std::pair<uint64_t, uint32_t>> droppedPlots;
            bool reset = false;
            std::unordered_set<int> freed; // (#6043) outputs this command phase unlocks
            {
                std::lock_guard<std::mutex> q(queueMutex);
                layouts.swap(layoutQueue); items.swap(itemQueue); nears.swap(nearQueue); moves.swap(moveQueue); movedMachines.swap(moveMachinesQueue); droppedPlots.swap(dropPlotQueue);
                reset = resetRequested; resetRequested = false;
                if (lockedQueued) { // (#1271 L6b)
                    freed = std::move(lockedSim);
                    lockedSim = std::unordered_set<int>(lockedQueue.begin(), lockedQueue.end()); lockedQueued = false;
                    for (int id : lockedQueue) freed.erase(id);
                }
            }
            if (reset) { plots.clear(); leyBodies.clear(); plotIndexDirty = true; emaMs = maxMs = 0.0; statSeconds = 0; tickRingAt = 0; timers = {}; }
            // Moved plots first, so the new plot's first layout finds its machines (same part indices).
            for (const MoveMsg& mv : moves)
                if (PlotSim* p = FindPlot(mv.fromBody, mv.fromPlot); p && !FindPlot(mv.toBody, mv.toPlot)) { p->body = mv.toBody; p->plot = mv.toPlot; plotIndexDirty = true; viewsRebuild = true; }
            ApplyCarried(movedMachines, droppedPlots, layouts); // (#3839 C1b) carried machines park before the layouts that place them
            for (const auto& n : nears) if (PlotSim* p = FindPlot(n.first, n.second.first); p && p->nearPlayer != n.second.second) SetNear(*p, n.second.second, tickCount.load()); // (#1261) leaving near starts measuring
            WakeUnlocked(freed, tickCount.load()); // (#6043)
            std::vector<ItemOut> toCursor; // kind 8 (#192)
            std::vector<ItemOut> back;
            back.swap(refunds); // removed machines' contents (from this tick's layouts)
            std::vector<std::pair<std::tuple<uint64_t, uint32_t, int>, std::pair<int, int>>> drained; // pump drains applied this tick (pumpPending): units, remainder change
            std::vector<std::pair<std::tuple<uint64_t, uint32_t, int>, int>> filled;  // tank fills applied this tick (tankPending)
            for (const ItemMsg& im : items) {
                PlotSim* p = FindPlot(im.body, im.plot);
                if (im.kind == 11) { if (p) p->rot.Hold(im.part); continue; } // (#1269) a player turns a hand crank
                if (im.kind == 14) { if (p) if (auto sit = p->byPart.find(im.part); sit != p->byPart.end()) { Machine& sm = p->machines[sit->second]; if (im.count < 0) { sm.pick = im.item; if (sm.recipe >= 0 && sm.pick >= 0 && (tables.recipes[sm.recipe].out.empty() || tables.recipes[sm.recipe].out[0].item != sm.pick)) { sm.recipe = -1; sm.progress = 0; } } else { sm.mode = (uint8_t)std::clamp(im.count, 0, 1); sm.recipe = -1; sm.progress = 0; sm.disSlot = -1; sm.disTicks = 0; } sm.dirty = true; } continue; } // (#1271 L6c) an assembler's mode (count 0/1), or a machine's recipe pick (count -1: item, -1 any)
                if (im.kind == 13) { // (#1271 L2) a strike on an anvil: its work, up to two strikes ahead
                    if (p) if (auto sit = p->byPart.find(im.part); sit != p->byPart.end()) { Machine& sm = p->machines[sit->second]; sm.strike = std::min(sm.strike + kStrikeTicks, 2 * kStrikeTicks); sm.strokes = std::min(sm.strokes + 1, 2); sm.forgeCap = im.count > 0 ? std::clamp(im.count, 75, 130) : 0; /* (#1613 slice 4) the striker's own cap (0: the local one) */ sm.smithRepair = std::max(0, im.item) / 1000; sm.smithSave = std::max(0, im.item) % 1000; /* (#3361) */ sm.dirty = true; }
                    continue;
                }
                if (im.kind == 16) { if (p) p->rot.SetRunning(im.part, im.count != 0); continue; }
                if (im.kind == 12) { if (p) p->rot.SetSourceRpm(im.part, im.count, im.item); continue; } // (#1270) a water wheel's or windmill's sampled speed (#6008: item = a wheel's least capacity, SU)
                if (im.kind == 15) { // (#2072) a cache opened: its lock's charge spent (13 is the anvil's strike, ladder's)
                    auto c = p ? p->byPart.find(im.part) : decltype(p->byPart.end()){};
                    if (p && c != p->byPart.end() && p->machines[c->second].type == PartType::RuinCache) p->machines[c->second].energy = 0;
                    continue;
                }
                if (im.kind == 17) { ApplyLeyAnchors(im.body, (uint32_t)im.item); continue; } // (#3794) host-fed anchor count
                auto it = p ? p->byPart.find(im.part) : decltype(p->byPart.end()){};
                if (!p || it == p->byPart.end()) {
                    if (im.kind == 0 || im.kind == 6 || im.kind == 9) { ItemOut o{ im.item, im.count, im.to, im.centi }; o.data = im.data; o.fresh = im.fresh; back.push_back(o); } // (#5546) fuel too; (#1849) and its fraction; (#3802) freshness; (#3471) an item's record comes back whole
                    if (im.kind == 5) {
                        drained.push_back({ std::make_tuple(im.body, im.plot, im.part), { im.count, im.amount } });
                        std::lock_guard<std::mutex> v(viewMutex); pumpHeldRemoved += im.amount; // (#6371) the pump is gone
                    }
                    if (im.kind == 7) filled.push_back({ std::make_tuple(im.body, im.plot, im.part), im.count });
                    continue;
                }
                Machine& m = p->machines[it->second];
                m.dirty = true; // (#1214) any command on a machine wakes it and its network
                const bool campfire = m.type == PartType::Campfire; // (#3361) what the command found, for whose cook it is
                const int hadFood = campfire ? CookableCount(m) : 0;
                const bool hadFuel = m.fuel.count > 0 || m.energy > 0, wasOut = m.fire == kFireOut;
                if (!p->nearPlayer && im.kind != 5 && im.kind != 7) BeginMeasuring(*p, tickCount.load()); // (#1261) a player's insert or take while far (not pipe flows: pumps, tanks)
                if (!im.data.empty() && (im.kind == 0 || im.kind == 2 || im.kind == 6 || im.kind == 9)) { // (#1446 2b) one item with its record
                    bool placed = false;
                    Stack* s = nullptr; int n = 0;
                    if (m.type == PartType::Chest) { s = m.in.data(); n = kChestSlots; }
                    // (#1271 L7c hook) an assembler set to disassemble takes a composed item into an input slot, record intact;
                    // what it gives back is L7c's (Progression). Every other machine and automation path refuses items with data.
                    else if (m.mode == 1 && m.type == PartType::LvAssembler && im.kind != 6) { s = m.in.data(); n = InSlots(m); } // (#5678) an anvil in mode 1 is a re-forge, not a disassembly: its own branch below
                    // (#1219, user 2026-11-22) the anvil takes a composed copy to repair it or take a gem out (AnvilJob)
                    else if (m.type == PartType::Anvil && im.kind != 6 && Composed_Is(tables.name(im.item))) { s = m.in.data(); n = InSlots(m); }
                    if (s) {
                        const int want = im.kind == 9 && m.type == PartType::Chest ? im.amount : -1;
                        for (int i = 0; i < n && !placed; ++i) {
                            if (want >= 0 && i != want) continue;
                            if (!Empty(s[i])) continue;
                            s[i] = Stack{}; s[i].item = im.item; s[i].count = 1; s[i].data = im.data; placed = true;
                        }
                    }
                    if (placed) p->stats.items[im.item].handIn.add(1);
                    else if (im.kind != 2) { ItemOut o{ im.item, 1, im.to }; o.data = im.data; back.push_back(o); }
                } else if (im.kind == 9 && m.type == PartType::Chest) { // (#862) into one storage slot: empty, or the same item up to its cap
                    int left = im.count, leftCenti = im.centi;
                    if (im.amount >= 0 && im.amount < kChestSlots && im.item >= 0) {
                        Stack& s = m.in[im.amount];
                        const int64_t oldCenti = (int64_t)s.count * 100 + s.centi; // (#3802) what the slot held before
                        if (Empty(s) || (s.item == im.item && Plain(s))) {
                            if (Empty(s)) { s = Stack{}; s.item = im.item; }
                            const int k = std::min(left, tables.cap(im.item) - std::max(0, s.count));
                            if (k > 0) { s.count += k; left -= k; }
                            if (leftCenti > 0 && s.count < tables.cap(im.item)) { // (#1102) the fraction too, while there is room
                                s.centi += leftCenti; leftCenti = 0;
                                if (s.centi >= 100) { s.centi -= 100; ++s.count; }
                            }
                            const int64_t added = (int64_t)(im.count - left) * 100 + (im.centi - leftCenti); // (#3802) ticks of incoming fraction
                            if (im.fresh >= 0 && added > 0) s.freshLeft = s.freshLeft < 0 || oldCenti == 0 ? im.fresh : (s.freshLeft * oldCenti + im.fresh * added) / (oldCenti + added);
                            if (Empty(s)) s = Stack{};
                        }
                    }
                    if (im.count - left > 0) p->stats.items[im.item].handIn.add(im.count - left); // (#1199)
                    if (left > 0 || leftCenti > 0) { ItemOut o{ im.item, left, im.to, leftCenti }; o.fresh = im.fresh; back.push_back(o); } // (#3802) leftover carries freshness
                } else if (im.kind == 0 || im.kind == 2 || im.kind == 6 || im.kind == 9) { // (9 on a machine: routed, as Insert)
                    int buckets = 0;
                    const int left = InsertInto(m, im.item, im.count, im.kind == 6, buckets, im.fresh);
                    if (im.count - left > 0) p->stats.items[im.item].handIn.add(im.count - left); // (#1199)
                    if (left > 0 && im.kind != 2) { ItemOut o{ im.item, left, im.to }; o.fresh = im.fresh; back.push_back(o); } // (#3802) leftover carries freshness
                    if (buckets > 0 && im.kind != 2) back.push_back({ BucketItem(), buckets, im.to }); // the emptied buckets
                    if (im.centi > 0) { // (#1102) a fraction: a chest keeps it; a machine crafts whole items, so it goes back
                        const int c = m.type == PartType::Chest ? AddCenti(m.in.data(), kChestSlots, im.item, im.centi, im.fresh) : im.centi;
                        if (c > 0 && im.kind != 2) { ItemOut o{ im.item, 0, im.to, c }; o.fresh = im.fresh; back.push_back(o); }
                    }
                } else if (im.kind == 10) { // (#1103) light or put out a campfire
                    if (m.type == PartType::Campfire) m.fire = im.count ? kFireLit : kFireOut;
                } else if (im.kind == 7) {
                    if (const int tank = WaterTankOf(m); tank > 0) m.water = std::min(tank, m.water + im.count); // Waterworks sends only the room (TankRoom)
                    filled.push_back({ std::make_tuple(im.body, im.plot, im.part), im.count });
                } else if (im.kind == 3) {
                    if (m.type == PartType::Chest) { int64_t fresh = -1; for (int i = 0; i < kChestSlots; ++i) { const Stack& c = m.in.data()[i]; if (!Empty(c) && c.item == im.item) { fresh = c.freshLeft; break; } } const int k = std::min(im.count, CountItems(m.in.data(), kChestSlots, im.item)); TakeItems(m.in.data(), kChestSlots, im.item, k); if (k > 0) { ItemOut o{ im.item, k, im.to }; o.fresh = fresh; back.push_back(o); p->stats.items[im.item].handOut.add(k); } }
                } else if (im.kind == 5) {
                    TakeItems(m.out, kSlots, im.item, im.count); // a pump's water leaves through its pipes (nothing to the inventory)
                    m.pumpHeld = (int)std::clamp<int64_t>((int64_t)m.pumpHeld + im.amount, 0, kPumpUnitHeld - 1); // (#6371)
                    m.pumpDry = im.centi != 0;
                    drained.push_back({ std::make_tuple(im.body, im.plot, im.part), { im.count, im.amount } });
                } else if (im.kind == 4) {
                    Stack* s = im.count == 2 ? &m.fuel : im.count ? m.out : m.in.data();
                    const int n = im.count == 2 ? 1 : im.count ? kSlots : InSlots(m);
                    const int hot = s == m.out && HeatsItems(m.type) ? kHotItem : 0; // fresh out of a furnace (#580)
                    if (im.item >= 0 && im.item < n && !Empty(s[im.item]) && !tables.fluid(s[im.item].item)) { p->stats.items[s[im.item].item].handOut.add(s[im.item].count); ItemOut o{ s[im.item].item | hot, s[im.item].count, im.to, s[im.item].centi }; o.data = s[im.item].data; o.fresh = s[im.item].freshLeft; o.circle = im.to && im.count == 1 && m.type == PartType::TransmutationCircle; back.push_back(o); s[im.item] = Stack{}; } // (#1254) never fluid; (#1446) the record goes with it; (#3802) freshness
                } else if (im.kind == 8) { // part of a slot onto the cursor (#192)
                    Stack* s = im.count == 2 ? &m.fuel : im.count ? m.out : m.in.data();
                    const int n = im.count == 2 ? 1 : im.count ? kSlots : InSlots(m);
                    const int hot = s == m.out && HeatsItems(m.type) ? kHotItem : 0;
                    if (im.item >= 0 && im.item < n && !Empty(s[im.item]) && !tables.fluid(s[im.item].item)) { // (#1254) never fluid
                        const int k = im.amount > 0 ? std::min(im.amount, s[im.item].count) : s[im.item].count;
                        if (k > 0) { ItemOut o{ s[im.item].item | hot, k, im.to }; o.data = s[im.item].data; o.fresh = s[im.item].freshLeft; o.circle = im.to && im.count == 1 && m.type == PartType::TransmutationCircle; toCursor.push_back(o); } // (#1446) with its record; (#3802) freshness
                        p->stats.items[s[im.item].item].handOut.add(k); // (#1199)
                        s[im.item].count -= k;
                        // (#1102) the whole slot taken: its fraction goes to the inventory (the cursor holds whole items from here)
                        if (s[im.item].count <= 0 && s[im.item].centi > 0) { const int64_t fr = s[im.item].freshLeft; ItemOut o{ s[im.item].item, 0, im.to, s[im.item].centi }; o.fresh = fr; back.push_back(o); s[im.item].centi = 0; } // (#3802) freshness
                        if (Empty(s[im.item])) s[im.item] = Stack{};
                    }
                } else {
                    Stack* s = m.type == PartType::Chest ? m.in.data() : m.out;
                    const int n = m.type == PartType::Chest ? kChestSlots : kSlots;
                    const int hot = s == m.out && HeatsItems(m.type) ? kHotItem : 0; // #580
                    for (int i = 0; i < n; ++i) if (!Empty(s[i]) && !tables.fluid(s[i].item)) { p->stats.items[s[i].item].handOut.add(s[i].count); ItemOut o{ s[i].item | hot, s[i].count, im.to, s[i].centi }; o.data = s[i].data; back.push_back(o); s[i] = Stack{}; } // (#1446) with its record
                }
                if (campfire) { // (#3361) Cooking: food put on a fire with nobody's cook, or a stopped fire set going, starts one
                    const int food = CookableCount(m), added = im.kind == 0 || im.kind == 9 ? food - hadFood : 0;
                    const bool relit = (im.kind == 10 && im.count && wasOut) || (im.kind == 6 && !hadFuel && m.fuel.count > 0);
                    if (added > 0) {
                        if (hadFood == 0 || m.cookLeft == 0) { StartCook(m, im.to); m.cookLeft = 0; }
                        m.cookLeft += added;
                    } else if (relit && food > 0) StartCook(m, im.to); // the cook and speed only: cookLeft stays the hand-loaded count
                    if (food < hadFood) m.cookLeft -= hadFood - food; // taken back: no longer to be paid for (belt food does not replace it)
                    m.cookLeft = std::clamp(m.cookLeft, 0, food);
                }
            }
            const auto t1 = clk::now(); // (#1207) commands done
            // Tick: near plots every tick; far plots once a second with a 20x step.
            const long long t = tickCount.load();
            long long made = 0;
            int active = 0, machines = 0, inets = 0, pnets = 0;
            static std::vector<PlotJob> jobs; // (#997) the plots due this tick, in plot order (parallel when it pays)
            jobs.clear();
            for (size_t i = 0; i < plots.size(); ++i) {
                PlotSim& ps = plots[i];
                machines += (int)ps.machines.size(); inets += (int)ps.itemNets.size(); pnets += (int)ps.powerNets.size();
                if (ps.mode == PlotSim::Mode::Near) RotateNearBuckets(ps, t); // (#1261) the near minute
                UpdateMode(ps, t); // (#1261) measuring done: Summary
                if (summaryOn && ps.mode == PlotSim::Mode::Summary && !ps.nearPlayer && (t + (long long)i) % kAdvanceEvery == 0) { Lap lap; AdvanceSummary(ps, ps.lastAdvance, t); lap(summaryMs); ps.lastAdvance = t; } // (#1261) every 10 s, staggered
                if (const int step = StepOf(ps, i, t)) jobs.push_back({ &ps, step });
            }
            GrantDeposits(); // (#2071) serial: the shared pools
            GrantLeyMana(); // (#3794) serial: the shared ley stocks
            TickPlots(jobs, workerCount, made, active);
            gCount = nullptr;
            if ((t + 1) % kTicksPerSecond == 0) { for (PlotSim& ps : plots) RollStats(ps.stats); ++statSeconds; } // (#1199) a second of factory time
            const auto t2 = clk::now(); // (#1207) plots done
            const double ms = std::chrono::duration<double, std::milli>(clk::now() - t0).count();
            emaMs = emaMs == 0.0 ? ms : emaMs * 0.95 + ms * 0.05;
            maxMs = std::max(maxMs, ms);
            static MachineViewScan viewScan; // (#4874) built before the lock is taken
            const bool viewRebuild = reset || viewsRebuild;
            ScanMachineViews(viewScan);
            std::shared_ptr<const StatsSnap> snap; // (#5118) copied outside viewMutex; the one it replaces is freed outside it too
            if (reset || (t + 1) % kTicksPerSecond == 0) snap = CopyStats(t + 1);
            {
                std::lock_guard<std::mutex> v(viewMutex);
                if (snap) statsSnap.swap(snap);
                stats.machines = machines; stats.activeMachines = active; stats.itemNetworks = inets; stats.powerNetworks = pnets;
                stats.avgTickMs = emaMs; stats.maxTickMs = maxMs; stats.ticks = t + 1; stats.itemsMade += made;
                const auto& [b, pl, part] = watchKey;
                if (PlotSim* p = FindPlot(b, pl)) FillView(*p, part, watchView); else watchView = MachineView{};
                for (const auto& k : watchMany) { const auto& [wb, wp, wpart] = k; if (PlotSim* p = FindPlot(wb, wp)) FillView(*p, wpart, watchManyViews[k]); else watchManyViews[k] = MachineView{}; } // (#332)
                FillCableView();
                PublishBelts();
                for (auto& r : back) results.push_back(r);
                for (auto& r : toCursor) cursorResults.push_back(r);
                for (PlotSim& ps : plots) { // (#1728) finished recipes, in plot order (deterministic); a full queue drops the newest
                    for (const auto& [item, count] : ps.completed) if (madeResults.size() < 65536) madeResults.push_back({ ps.body, ps.plot, item, count });
                    ps.completed.clear();
                    for (const auto& c : ps.cooked) if (cookedResults.size() < 65536) cookedResults.push_back(c); // (#3361)
                    ps.cooked.clear();
                }
                for (const auto& [k, n] : drained)
                    if (auto pit = pumpPending.find(k); pit != pumpPending.end()) {
                        pit->second.units -= n.first; pit->second.held -= n.second;
                        if (--pit->second.messages <= 0) pumpPending.erase(pit);
                    }
                if (reset) { pumpPending.clear(); pumpHeldRemoved = 0; }
                for (const auto& [k, n] : filled) if (auto tit = tankPending.find(k); tit != tankPending.end() && (tit->second -= n) <= 0) tankPending.erase(tit);
                if (reset) tankPending.clear();
                PublishRotation(reset || viewsRebuild); // (#1269)
                PublishBelts(reset || viewsRebuild, t + 1); // (#2053)
                // (#1207) Machines working and chest contents on the plots near the player (models, smoke, chest screens): each
                // plot republishes only what changed since it last did (they were rebuilt for every machine every tick: ~60%
                // of a 5000-machine tick). A plot leaving "near" takes its entries away; a reset or a moved plot rebuilds all.
                ApplyMachineViews(viewScan, viewRebuild);
                viewsRebuild = false;
            }
            // (#1207) The whole tick (commands, plots, views) into the last minute's ring; its percentiles once a second.
            const auto t3 = clk::now();
            const float cmdMs = std::chrono::duration<float, std::milli>(t1 - t0).count();
            const float tickMs = std::chrono::duration<float, std::milli>(t2 - t1).count();
            const float viewMs = std::chrono::duration<float, std::milli>(t3 - t2).count();
            if (tickRingClear.exchange(false)) tickRingAt = 0;
            tickRing[tickRingAt++ % kTickRing] = { cmdMs + tickMs + viewMs, cmdMs, tickMs, viewMs };
            if (timersOn) { // (#4876 step 0) the plots' phases are summed over plots (with more than one worker: CPU time, not wall)
                PhaseMs p{};
                for (const PlotJob& j : jobs) for (int i = 0; i < kPhases; ++i) p[i] += j.ps->phaseMs[i];
                p[kPhLock] = lockMs; p[kPhApply] = timersApplyMs; p[kPhCmd] = std::max(0.0f, cmdMs - lockMs - timersApplyMs);
                p[kPhSummary] = summaryMs; p[kPhViews] = viewMs;
                TimersTick(timers, t, cmdMs + tickMs + viewMs, p);
            }
            if ((t + 1) % kTicksPerSecond == 0) {
                const size_t n = std::min<size_t>(tickRingAt, kTickRing);
                std::vector<float> all(n);
                TickTimes sum{};
                for (size_t i = 0; i < n; ++i) { all[i] = tickRing[i].total; sum.cmd += tickRing[i].cmd; sum.tick += tickRing[i].tick; sum.view += tickRing[i].view; }
                std::sort(all.begin(), all.end());
                std::lock_guard<std::mutex> v(viewMutex);
                stats.recentTicks = (int)n;
                stats.meanTickMs = n ? (sum.cmd + sum.tick + sum.view) / n : 0.0;
                stats.p99TickMs = n ? all[std::min(n - 1, (size_t)(n * 0.99))] : 0.0;
                stats.worstRecentMs = n ? all[n - 1] : 0.0;
                stats.cmdMs = n ? sum.cmd / n : 0.0; stats.tickOnlyMs = n ? sum.tick / n : 0.0; stats.viewMs = n ? sum.view / n : 0.0;
            }
        }
        { // (#1524) under the waiters' mutex: a WaitTicks between its check and its sleep would miss the notify (30 s stall)
            std::lock_guard<std::mutex> lk(tickCvMutex);
            tickCount++;
        }
        tickCv.notify_all();
    }
}

// FNV-1a over a plot's simulated state: every machine's slots, recipe, progress, energy, fuel, status, water and heat, the
// item networks' credit and round-robin, and the shaft networks. The unit tests' determinism gates and (#1015) the
// scenarios' state hashes (Factory::StateHash).
uint64_t StateHash(const PlotSim& ps) {
    uint64_t h = 1469598103934665603ull;
    auto mix = [&h](long long v) { h = (h ^ (uint64_t)v) * 1099511628211ull; };
    for (const Machine& m : ps.machines) {
        mix(m.part); mix((int)m.type); mix(m.recipe); mix(m.progress); mix(m.energy); mix(m.fuelEU); mix((int)m.status);
        mix(m.water); mix(m.heat); mix(m.fuel.item); mix(m.fuel.count);
        for (const Stack& s : m.in) { mix(s.item); mix(s.count); }
        for (const Stack& s : m.out) { mix(s.item); mix(s.count); }
    }
    for (const Net& n : ps.itemNets) { mix(n.credit); mix(n.rr); }
    for (const Machine& m : ps.machines) mix(m.rotAcc);
    for (const Machine& m : ps.machines) if (m.alt >= 0) { mix(m.part); mix(m.alt); } // (#2072; none chosen: the hash as before)
    mix((long long)ps.rot.Hash()); // (#1269) the shaft networks' speeds, statuses and cranks
    for (const BeltLine& b : ps.belts) mix(Belt_Checksum(b)); // (#1735 PR 3) every item on every belt
    for (size_t i = 0; i < ps.tubes.size(); ++i) { mix(Tube_Checksum(ps.tubes[i])); mix(ps.tubeSrcRR[i]); } // (#1695)
    for (const Machine& m : ps.machines) { // (#3815) each drive in part order: capacity, then contents ascending by item id
        if (m.type != PartType::StorageDrive) continue;
        const StorageDrive* d = nullptr; // networked drives hash from storageNets so TickPlot/StepStorage mutations count
        for (size_t n = 0; n < ps.storageNets.size() && n < ps.storageDriveParts.size() && !d; ++n)
            for (size_t di = 0; di < ps.storageDriveParts[n].size() && di < ps.storageNets[n].drives.size(); ++di)
                if (ps.storageDriveParts[n][di] == m.part) { d = &ps.storageNets[n].drives[di]; break; }
        if (!d) { const auto it = ps.driveContents.find(m.part); if (it == ps.driveContents.end()) continue; d = &it->second; }
        mix(d->capacity); for (const auto& [item, count] : d->contents) { mix(item); mix(count); }
    }
    for (int mi : ps.drills) { const Machine& m = ps.machines[mi]; mix((long long)m.deposit); mix(m.depBudget); mix(m.gradeCarry); mix(m.tooClose); } // (#2071)
    return h;
}

} // namespace

void Factory::Start() {
    if (running) return;
    LoadRecipes();
    Factory::InstallCachePower(); // (#2072) caches' power locks charge from the plots' networks
    running = true;
    simThread = std::thread(SimLoop);
}

void Factory::Stop() {
    if (!running) return;
    running = false;
    if (simThread.joinable()) simThread.join();
    workerPool.stopAll(); // (#997)
}

void Factory::Reset() {
    { std::lock_guard<std::mutex> s(simMutex); pendingMoved.clear(); pendingDriveMoved.clear(); pendingDrives.clear(); } // (#3839) a machine carried from the old world must not park under the new world's layout at the same (body, plot, part); (#3815) loaded-but-unplaced drive contents likewise must not survive into the new world and double on reload; sim-thread-only state, under simMutex, taken before queueMutex (SimLoop takes simMutex, then queueMutex).
    { std::lock_guard<std::mutex> lock(cacheChargeMutex); cacheCharge.clear(); } // (#2072)
    std::lock_guard<std::mutex> q(queueMutex);
    resetRequested = true;
    layoutQueue.clear();
    itemQueue.clear();
    moveMachinesQueue.clear(); dropPlotQueue.clear(); // (#3839)
    sentLedger.clear();
    RotationSources_Reset(); // (#1270)
}

FactoryLayoutStats& Factory_LayoutStats() { static FactoryLayoutStats s; return s; } // (#3564)

void Factory::Sync(Scene& world) {
    if (!running) Start();
    static double lastNear = 0.0;
    const bool nearCheck = SimTime() - lastNear > 0.5 || SimTime() < lastNear;
    if (nearCheck) lastNear = SimTime();
    for (auto& obj : world.objects) {
        auto* body = dynamic_cast<Planetoid*>(obj.get());
        if (!body || !body->plots) continue;
        for (auto& pl : body->plots->plots) {
            // (#1429 PR 4) forming or unforming a structure changes no part (no version): its list resends the layout too
            uint64_t formedHash = 1469598103934665603ULL;
            for (int f : pl->formed) formedHash = (formedHash ^ (uint64_t)(uint32_t)f) * 1099511628211ULL;
            if (sentLedger.NeedsSend(body->id, pl->id, pl->version, formedHash)) {
                const bool probeOn = PartsProbe_On(); // (#3564) gate on the env flag: Windows test processes read GetTime() ~0 (kb core.gotcha-headless-gettime)
                const double probeLayout0 = probeOn ? GetTime() : 0.0; // (#3564)
                PROFILE_SCOPE("factory layout"); // (#3564) the LayoutMsg rebuild
                Lap syncLap; // (#4876 step 0)
                LayoutMsg L{ body->id, pl->id, pl->version, {}, {}, {}, {}, {} };
                L.refundTo = pl->refundTo; pl->refundTo = 0; // (#854)
                std::vector<std::pair<Int3, CellShape>> fp;
                for (int c : pl->formed) { // (#1429 PR 4) each formed structure that still validates: what it runs and its hatches
                    MbMachine mb;
                    if (!Multiblock_Members(*pl, c, mb) || mb.def->machine.empty()) continue;
                    LayoutMsg::Structure s;
                    s.controller = c; s.machine = MachineByName(mb.def->machine); s.parallel = mb.def->parallel;
                    if (s.machine == PartType::Count) continue;
                    // Its tier: the lowest voltage of its energy hatches and casings that have one (#1429 design, decided);
                    // none (a steam-age structure): its machine's own tier, as a single block of it.
                    s.tier = MachineTiers_PartTier(s.machine, 0, Def(s.machine).volts);
                    bool capped = false;
                    for (const std::string& v : mb.volts) { const int t = MachineTiers_ByName(v); if (t >= 0) { s.tier = capped ? std::min(s.tier, t) : t; capped = true; } }
                    for (const auto& h : mb.hatches) s.hatches.push_back(h.first);
                    L.structures.push_back(std::move(s));
                }
                for (size_t i = 0; i < pl->parts.size(); ++i) {
                    ++Factory_LayoutStats().layoutPartsScanned; // (#3564) every part the scan looks at
                    const Part& part = pl->parts[i];
                    if (part.type == PartType::Count) continue;
                    if (part.type == PartType::MbController || part.type == PartType::MbHatch) { // (#1429 PR 4) machines of the factory
                        Plot::Footprint(part, fp);
                        std::vector<Int3> cells;
                        for (auto& c : fp) cells.push_back(c.first);
                        const std::string hid = part.type == PartType::MbHatch ? Multiblock_PartItem(part.type, part.material) : "";
                        const auto hv = Multiblock_All().volts.find(hid);
                        L.machines.push_back({ (int)i, part.type });
                        L.machineCells.push_back(std::move(cells));
                        L.machineOrient.push_back(part.orient);
                        L.machineVariant.push_back("");
                        L.machineTier.push_back(hv != Multiblock_All().volts.end() ? MachineTiers_ByName(hv->second) : 0);
                        L.machineHatch.resize(L.machines.size() - 1, kHatchNone);
                        L.machineHatch.push_back(part.type == PartType::MbHatch ? HatchOf(Multiblock_HatchKind(part.material)) : kHatchNone);
                        L.machinePlacer.push_back(pl->placers.count(i) ? pl->placers.at(i) : std::string()); // (#3361)
                        continue;
                    }
                    if (IsMachine(part.type)) {
                        Plot::Footprint(part, fp);
                        std::vector<Int3> cells;
                        for (auto& c : fp) cells.push_back(c.first);
                        L.machines.push_back({ (int)i, part.type });
                        L.machineCells.push_back(std::move(cells));
                        L.machineOrient.push_back(part.orient);
                        // (#2071) A drill works the deposit below it within its reach (deposits.txt), its main ore, from the
                        // deposit's finite pool; with none in reach it stands idle ("No deposit in reach").
                        std::string variant;
                        LayoutMsg::Drill dr;
                        if (const DepositDrill* dd = Deposits_Drill(Deposits_All(), PartMachineName(part.type))) {
                            dr.drill = true; dr.spacing = dd->spacing;
                            dr.head = pl->toBody({ (part.origin.x + 1.0f) * kCellSize, part.origin.y * kCellSize, (part.origin.z + 1.0f) * kCellSize });
                            const auto* pf = dynamic_cast<const PlanetField*>(body->field.get());
                            VeinDeposit d; int cx = 0, cy = 0, cz = 0;
                            if (pf && pf->depositBelow(dr.head, dd->reach, d, cx, cy, cz)) {
                                const OreFamily& fam = OreFamilies_All()[d.family];
                                const char* ore = PlanetField::OreKindName(fam.members[0].kind);
                                if (ore) {
                                    variant = ore;
                                    const DepthBand band = kDepth.bandAt(d.depth);
                                    dr.deposit = Deposits_Id(cx, cy, cz);
                                    dr.pool = Deposits_Pool(Deposits_All(), band, d.sizeRoll, variant);
                                    dr.grade = Deposits_GradeCenti(Deposits_All(), band);
                                }
                            }
                        }
                        L.machineDrill.resize(L.machines.size() - 1);
                        L.machineDrill.push_back(dr);
                        if ((part.type >= PartType::LvLab && part.type <= PartType::HvLab) || part.type == PartType::SteamLab) variant = "research_none"; // (#1193) idle until the game sets its team's node
                        if (part.type == PartType::ManaSiphon) variant = "jar_none"; // (#1252) idle until the game finds the ley node it stands on
                        L.machineVariant.push_back(variant);
                        L.machineTier.push_back(MachineTiers_PartTier(part.type, part.material, Def(part.type).volts)); // (#1427 L7a) its variant
                        if (part.type == PartType::Anvil || part.type == PartType::GlyphCrusher) { L.machineStep.resize(L.machines.size() - 1, 0); L.machineStep.push_back(part.material); } // (#5043, #3794)
                        L.machinePlacer.push_back(pl->placers.count(i) ? pl->placers.at(i) : std::string()); // (#3361)
                    } else if (part.type == PartType::RuinCache && !CacheOpened(part)) { // (#2072) a sealed cache with a power lock
                        const CacheOpener* o = CacheOpenerOf(part);
                        if (o && o->kind == OpenerKind::Power) {
                            Plot::Footprint(part, fp);
                            std::vector<Int3> cells;
                            for (auto& c : fp) cells.push_back(c.first);
                            L.machines.push_back({ (int)i, part.type });
                            L.machineCells.push_back(std::move(cells));
                            L.machineOrient.push_back(part.orient);
                            L.machineVariant.push_back(o->id);
                            L.machineTier.push_back(MachineTiers_PartTier(part.type, 0, Def(part.type).volts)); // (sync) machineTier is per machine
                            L.machinePlacer.push_back(pl->placers.count(i) ? pl->placers.at(i) : std::string()); // (#3361)
                        }
                    } else if (part.type == PartType::Conveyor) L.conveyors.push_back(part.origin);
                    else if (part.type == PartType::Cable) L.cables.push_back(part.origin);
                    else if (part.type == PartType::Pipe || part.type == PartType::Outlet || part.type == PartType::HandPump) { // (#5966)
                        Plot::Footprint(part, fp);
                        for (auto& c : fp) (part.type == PartType::Pipe ? L.pipes : L.steamBar).push_back(c.first);
                    }
                    if (RotationPartMsg rm; RotationPlot_Describe(part, (int)i, rm)) L.rotation.push_back(std::move(rm)); // (#1269)
                }
                L.belts = pl->belts; // (#1735 PR 3)
                if (timersOn) {
                    float ms = 0;
                    syncLap(ms);
                    LOG_INFO("FactoryTimers", "sync tick #%lld plot %u: %.2f ms (%zu parts, %zu machines)\n", tickCount.load(), pl->id, ms, pl->parts.size(), L.machines.size());
                }
                std::lock_guard<std::mutex> q(queueMutex);
                layoutQueue.push_back(std::move(L));
                sentLedger.Record(body->id, pl->id, pl->version, formedHash);
                if (probeOn) Profiler_Sample("probe:factory layout rebuild", (GetTime() - probeLayout0) * 1000.0); // (#3564)
            }
            if (nearCheck) {
                const Vector3 o = body->toWorld({ (float)pl->origin.x, (float)pl->origin.y, (float)pl->origin.z });
                bool near = cameraNear && Vector3Distance(o, world.camera.position) < 1000.0f; // (#1302: not on a dedicated server)
                for (const Vector3& np : nearPoints) near = near || Vector3Distance(o, np) < 1000.0f; // (#332) a server: its players
                std::lock_guard<std::mutex> q(queueMutex);
                nearQueue.push_back({ body->id, { pl->id, near } });
            }
        }
    }
    RotationSources_Update(world); // (#1270) water wheels and windmills: their river or wind, twice a second
    // Items back from the simulation.
    std::vector<ItemOut> back;
    {
        std::lock_guard<std::mutex> v(viewMutex);
        back.swap(results);
    }
    std::vector<ItemOut> cur;
    {
        std::lock_guard<std::mutex> v(viewMutex);
        cur.swap(cursorResults);
    }
    std::vector<MadeOut> finished; // (#1728) recipes the machines completed since the last Sync: the owner's quests count them (nobody need take them)
    {
        std::lock_guard<std::mutex> v(viewMutex);
        finished.swap(madeResults);
    }
    std::vector<std::pair<uint32_t, int>> cooked;
    {
        std::lock_guard<std::mutex> v(viewMutex);
        cooked.swap(cookedResults);
    }
    if (gFactoryCooked) for (const auto& [to, count] : cooked) gFactoryCooked(to, count); // (#3361) Cooking XP
    if (gFactoryMade) for (const MadeOut& f : finished) gFactoryMade(f.body, f.plot, tables.name(f.item & ~kHotItem), f.count);
    // (#5327) The takes the sim performed, not what a view showed when they were asked: a second take of an emptied slot counts nothing.
    if (gFactoryCircleTaken) for (const std::vector<ItemOut>* out : { &back, &cur }) for (const ItemOut& o : *out) if (o.circle) gFactoryCircleTaken(o.to, tables.name(o.item & ~kHotItem), o.count);
    // kHotItem marks what came out of a heating machine's output (#580): it arrives hot, in the inventory or on the cursor.
    for (auto& r : back) { const std::string id = tables.name(r.item & ~kHotItem); const float h = (r.item & kHotItem) ? 1.0f : 0.0f; const double amount = r.count + r.centi / 100.0; /* (#1102) */ if (r.to && gFactoryDeliver) gFactoryDeliver(r.to, id, amount, h, r.data, r.fresh); else if (!r.data.empty()) { if (inventory.addInstance(id, r.data, h) == -1 && cursorSink) cursorSink(id, 1, h, r.data, r.fresh); } // full: spill via cursorSink, which drops it at the feet when the cursor is occupied
	    else { const double left = inventory.addAmount(id, amount, h, true, r.fresh); if (left > 0.0 && spillSink) spillSink(id, left, h, r.fresh); } } // (#332) a server: to that player; (#6951) what did not fit drops at the feet, not lost
    for (auto& r : cur) { const std::string id = tables.name(r.item & ~kHotItem); const float h = (r.item & kHotItem) ? 1.0f : 0.0f; if (r.to && gFactoryDeliver) gFactoryDeliver(r.to, id, r.count, h, r.data, r.fresh); else if (cursorSink) cursorSink(id, r.count, h, r.data, r.fresh); else if (!r.data.empty()) inventory.addInstance(id, r.data, h); else inventory.addAmount(id, r.count, h, true, r.fresh); }
}

void Factory::TakeSlotToCursor(uint64_t body, uint32_t plot, int part, int slot, int which, int count, uint32_t to) {
    std::lock_guard<std::mutex> q(queueMutex);
    ItemMsg m{ 8, body, plot, part, which == 2 ? 0 : slot, which };
    m.amount = count; m.to = to; // (#854) a server: that player's inventory (its client puts it on its cursor)
    itemQueue.push_back(m);
}
void Factory::InsertSlot(uint64_t body, uint32_t plot, int part, const std::string& item, int count, int slot, uint32_t to, int centi, const std::string& data, int64_t fresh) {
    std::lock_guard<std::mutex> q(queueMutex);
    ItemMsg m{ 9, body, plot, part, tables.item(item), count };
    m.amount = slot; m.to = to; m.centi = data.empty() ? std::clamp(centi, 0, 99) : 0; m.data = data; if (!data.empty()) m.count = 1; // (#1102; #1446 data: one item)
    m.fresh = fresh;
    itemQueue.push_back(m);
}
void Factory::SetCursorSink(void (*sink)(const std::string&, int, float, const std::string&, int64_t)) { cursorSink = sink; }
void Factory::SetSpillSink(void (*sink)(const std::string&, double, float, int64_t)) { spillSink = sink; }

MachineView Factory::View(uint64_t body, uint32_t plot, int part) {
    std::lock_guard<std::mutex> v(viewMutex);
    const auto key = std::make_tuple(body, plot, part);
    if (remoteMode) { // (#332) a client: the server's view (asked for when the key changes)
        if (watchKey != key) { watchKey = key; { std::lock_guard<std::mutex> fl(remoteForgeMutex); remoteForge.clear(); } if (gFactoryRemoteWatch) gFactoryRemoteWatch(body, plot, part); }
        auto it = remoteViews.find(key); return it == remoteViews.end() ? MachineView{} : it->second;
    }
    if (watchKey != key) { watchKey = key; return MachineView{}; } // filled from the next tick on
    return watchView;
}

CableView Factory::Cable(uint64_t body, uint32_t plot, Int3 cell) {
    std::lock_guard<std::mutex> v(viewMutex);
    const auto key = std::make_tuple(body, plot, cell.x, cell.y, cell.z);
    if (cableKey != key) { cableKey = key; return CableView{}; } // filled from the next tick on
    return cableView;
}

void Factory::ResetTickStats() { tickRingClear = true; }

FactoryStats Factory::Stats() {
    std::lock_guard<std::mutex> v(viewMutex);
    return stats;
}

FactoryStatsView Factory::StatsView(StatWindow window, bool onePlot, uint64_t body, uint32_t plot) {
    FactoryStatsView out;
    std::shared_ptr<const StatsSnap> snap;
    {
        std::lock_guard<std::mutex> v(viewMutex);
        snap = statsSnap;
    }
    if (!snap) snap = std::make_shared<const StatsSnap>();
    out.tick = snap->tick;
    // The window shown: a longer one with no finished bucket yet falls back to the shorter.
    const long long secs = snap->seconds;
    if (window == StatWindow::TenHours && secs < 600) window = StatWindow::Hour;
    if (window == StatWindow::Hour && secs < 60) window = StatWindow::Minute;
    out.window = window;
    const int filled = (int)std::min<long long>(kStatBuckets, window == StatWindow::Minute ? secs : window == StatWindow::Hour ? secs / 60 : secs / 600);
    const double bucketMin = window == StatWindow::Minute ? 1.0 / 60.0 : window == StatWindow::Hour ? 1.0 : 10.0; // minutes per bucket
    out.coveredMinutes = filled * bucketMin;
    const long long newest = window == StatWindow::Minute ? secs - 1 : window == StatWindow::Hour ? secs / 60 - 1 : secs / 600 - 1;
    auto bucket = [&](const Series& s, size_t i) -> long long { return window == StatWindow::Minute ? s.sec[i] : window == StatWindow::Hour ? s.min[i] : s.ten[i]; };
    auto sum = [&](const Series& s) { long long n = 0; for (size_t i = 0; i < kStatBuckets; ++i) n += bucket(s, i); return n; };
    auto perMin = [&](const Series& s) { return out.coveredMinutes > 0 ? (double)sum(s) / out.coveredMinutes : 0.0; };
    auto perTick = [&](const Series& s) { return out.coveredMinutes > 0 ? (double)sum(s) / (out.coveredMinutes * 60.0 * kTicksPerSecond) : 0.0; };
    auto spark = [&](const Series& s, std::vector<float>& v) { // oldest first
        v.resize(filled);
        for (int i = 0; i < filled; ++i) v[i] = (float)bucket(s, (size_t)(((newest - (filled - 1) + i) % kStatBuckets + kStatBuckets) % kStatBuckets));
    };
    // Sum the plots in scope into one set of series (bucket by bucket).
    std::map<int, ItemSeries> items;
    std::map<int, Series> euMade, euUsed;
    Series demand;
    std::map<int, StatKind> kinds;
    auto addSeries = [](Series& into, const Series& s) {
        for (int i = 0; i < kStatBuckets; ++i) { into.sec[i] += s.sec[i]; into.min[i] += s.min[i]; into.ten[i] += s.ten[i]; }
        into.total += s.total + s.acc; // (live: this second's count too)
    };
    std::set<int> estimated; // (#1261) items counted on plots in the summary sim
    for (const StatsSnap::Plot& ps : snap->plots) {
        if (onePlot && (ps.body != body || ps.plot != plot)) continue;
        ++out.plots;
        const bool summary = ps.summary;
        out.estimatedPlots += summary;
        for (const auto& [id, is] : ps.stats.items) {
            if (summary) estimated.insert(id);
            ItemSeries& t = items[id];
            addSeries(t.made, is.made); addSeries(t.used, is.used); addSeries(t.handIn, is.handIn); addSeries(t.handOut, is.handOut);
        }
        for (const auto& [k, s] : ps.stats.euMade) addSeries(euMade[k], s);
        for (const auto& [k, s] : ps.stats.euUsed) addSeries(euUsed[k], s);
        addSeries(demand, ps.stats.euDemand);
        for (const auto& [k, t] : ps.stats.statusTicks) { StatKind& sk = kinds[k]; sk.type = k; for (int i = 0; i < 8; ++i) sk.ticks[i] += t[i]; }
        for (const auto& [k, now] : ps.kinds) {
            StatKind& sk = kinds[k]; sk.type = k; sk.count += now.count; for (int i = 0; i < 8; ++i) sk.now[i] += now.now[i];
        }
        out.batteryEnergy += ps.batteryEnergy; out.batteryCapacity += ps.batteryCapacity;
    }
    for (const auto& [id, is] : items) {
        StatLine l;
        l.item = tables.name(id);
        l.estimated = estimated.count(id) > 0;
        l.madePerMin = perMin(is.made); l.usedPerMin = perMin(is.used); l.handInPerMin = perMin(is.handIn); l.handOutPerMin = perMin(is.handOut);
        l.made = is.made.total; l.used = is.used.total; l.handIn = is.handIn.total; l.handOut = is.handOut.total;
        spark(is.made, l.madeSpark); spark(is.used, l.usedSpark);
        out.items.push_back(std::move(l));
    }
    std::sort(out.items.begin(), out.items.end(), [](const StatLine& a, const StatLine& b) { return a.item < b.item; });
    for (auto& [k, sk] : kinds) {
        if (auto it = euMade.find(k); it != euMade.end()) { sk.euMadePerTick = perTick(it->second); out.euMadePerTick += sk.euMadePerTick; }
        if (auto it = euUsed.find(k); it != euUsed.end()) { sk.euUsedPerTick = perTick(it->second); out.euUsedPerTick += sk.euUsedPerTick; }
        out.kinds.push_back(sk);
    }
    out.euDemandPerTick = perTick(demand);
    return out;
}

void Factory::Insert(uint64_t body, uint32_t plot, int part, const std::string& item, int count, uint32_t to, int centi, const std::string& data, int64_t fresh) {
    std::lock_guard<std::mutex> q(queueMutex);
    ItemMsg m{ 0, body, plot, part, tables.item(item), data.empty() ? count : 1 }; m.to = to; m.centi = data.empty() ? std::clamp(centi, 0, 99) : 0; m.data = data; m.fresh = fresh; itemQueue.push_back(m); // (#1102; #1446 data: one item) // (#3802) fresh rides the insert
}
void Factory::Extract(uint64_t body, uint32_t plot, int part, uint32_t to) {
    std::lock_guard<std::mutex> q(queueMutex);
    ItemMsg m{ 1, body, plot, part, -1, 0 }; m.to = to; itemQueue.push_back(m);
}
void Factory::TakeSlot(uint64_t body, uint32_t plot, int part, int slot, int which, uint32_t to) {
    std::lock_guard<std::mutex> q(queueMutex);
    ItemMsg m{ 4, body, plot, part, which == 2 ? 0 : slot, which }; m.to = to; itemQueue.push_back(m);
}
void Factory::InsertFuel(uint64_t body, uint32_t plot, int part, const std::string& item, int count, uint32_t to) {
    std::lock_guard<std::mutex> q(queueMutex);
    ItemMsg m{ 6, body, plot, part, tables.item(item), count }; m.to = to; itemQueue.push_back(m);
}
// (#1193) Between ticks (the sim holds simMutex for a whole tick): a machine's one output, and its outputs taken by name.
bool Factory::SetVariant(uint64_t body, uint32_t plot, int part, const std::string& item) {
    std::lock_guard<std::mutex> lock(simMutex);
    PlotSim* p = FindPlot(body, plot);
    auto it = p ? p->byPart.find(part) : decltype(p->byPart.end()){};
    if (!p || it == p->byPart.end()) return false;
    Machine& m = p->machines[it->second];
    const int v = item.empty() ? -1 : tables.item(item);
    if (m.variant == v) return true;
    m.variant = v;
    m.dirty = true; // (#1214) a sleeping lab wakes: its new node's recipe may start now
    // (#1302) a far lab's caps (or a measuring window) were for its old node's recipe: its plot measures again, as after
    // a layout change (the summary can't run a recipe it never measured)
    if (!p->nearPlayer) BeginMeasuring(*p, tickCount.load());
    // A recipe of another output stops (its inputs are only taken when it finishes, #193: nothing is lost).
    if (m.recipe >= 0 && (v < 0 || tables.recipes[m.recipe].out.empty() || tables.recipes[m.recipe].out[0].item != v)) { m.recipe = -1; m.progress = 0; }
    return true;
}
// (#2072) Between ticks: the alternate recipe a machine runs first ("" none). Whether the player's team has it is the
// caller's check (the host's).
bool Factory::SetAlt(uint64_t body, uint32_t plot, int part, const std::string& id) {
    LoadRecipes();
    std::lock_guard<std::mutex> lock(simMutex);
    PlotSim* p = FindPlot(body, plot);
    auto it = p ? p->byPart.find(part) : decltype(p->byPart.end()){};
    if (!p || it == p->byPart.end()) return false;
    Machine& m = p->machines[it->second];
    int a = -1;
    if (!id.empty()) {
        auto at = std::find(altIds.begin(), altIds.end(), id);
        if (at == altIds.end()) return false;
        a = (int)(at - altIds.begin());
        bool here = false;
        // (#3005) a formed structure's controller owns its structure machine's rows (MbStart runs them); unformed it keeps
        // its own type, which has no rows.
        const int rowsType = (m.type == PartType::MbController && m.mbFormed) ? (int)m.mbMachine : (int)m.type;
        for (int ri : recipesOf[rowsType]) here |= tables.recipes[ri].alt == a;
        if (!here) return false; // not this machine's
    }
    if (m.alt == a) return true;
    m.alt = a;
    m.dirty = true;
    if (!p->nearPlayer) BeginMeasuring(*p, tickCount.load()); // (#1302) its caps were for the recipes it ran before
    m.recipe = -1; m.progress = 0; // it picks again (inputs are only taken when a craft finishes, #193: nothing is lost)
    return true;
}
std::vector<std::string> Factory::AltsOf(PartType type) {
    LoadRecipes();
    std::vector<std::string> out;
    if ((int)type < 0 || type >= PartType::Count) return out;
    for (int ri : recipesOf[(int)type]) {
        const int a = tables.recipes[ri].alt;
        if (a >= 0 && std::find(out.begin(), out.end(), altIds[a]) == out.end()) out.push_back(altIds[a]);
    }
    return out;
}
std::vector<std::pair<std::string, int>> Factory::DrainOutputs(uint64_t body, uint32_t plot, int part, const std::string& prefix) {
    std::vector<std::pair<std::string, int>> out;
    std::lock_guard<std::mutex> lock(simMutex);
    PlotSim* p = FindPlot(body, plot);
    auto it = p ? p->byPart.find(part) : decltype(p->byPart.end()){};
    if (!p || it == p->byPart.end()) return out;
    for (Stack& s : p->machines[it->second].out) {
        if (s.count <= 0) continue;
        const std::string name = tables.name(s.item);
        if (name.compare(0, prefix.size(), prefix) != 0) continue;
        out.push_back({ name, s.count });
        s = Stack{};
        p->machines[it->second].dirty = true; // (#1214) room in its outputs: a lab that waited on them goes on
    }
    return out;
}
// (#1254) Fluid items in machine slots (alchemy's essences).
void Factory::AddFluidPrefix(const std::string& prefix) { tables.addFluidPrefix(prefix); }
std::vector<ConduitPortDef> Factory::DeclaredPorts(PartType t) { LoadRecipes(); return Def(t).ports; }
// (#3063) A part whose ports depend on its material: a hatch ports by kind; others: the machine's ports.
std::vector<ConduitPortDef> Factory::DeclaredPorts(PartType t, int material) {
    if (t == PartType::MbHatch) {
        const std::vector<ConduitPortDef> hatch = HatchPorts(HatchOf(Multiblock_HatchKind(material)));
        if (!hatch.empty()) return hatch;
    }
    LoadRecipes();
    return Def(t).ports;
}
bool Factory::IsFluidItem(const std::string& item) { return tables.fluid(tables.item(item)); }
std::vector<Factory::FluidSlots> Factory::ReadFluids(const std::vector<MachineKey>& keys) {
    std::vector<FluidSlots> out(keys.size());
    if (keys.empty()) return out; // (#5280) a world with no alchemy asks twice a second: don't wait for the tick
    std::lock_guard<std::mutex> lock(simMutex);
    for (size_t k = 0; k < keys.size(); ++k) {
        const auto& [body, plot, part] = keys[k];
        PlotSim* p = FindPlot(body, plot);
        auto it = p ? p->byPart.find(part) : decltype(p->byPart.end()){};
        if (!p || it == p->byPart.end()) continue;
        const Machine& m = p->machines[it->second];
        FluidSlots& f = out[k];
        f.valid = true;
        auto read = [&](const Stack* s, int n, std::vector<std::pair<std::string, int>>& list, int& freeSlots) {
            for (int i = 0; i < n; ++i) {
                if (Empty(s[i])) { ++freeSlots; continue; }
                if (!tables.fluid(s[i].item)) continue;
                const std::string name = tables.name(s[i].item);
                bool merged = false;
                for (auto& e : list) if (e.first == name) { e.second += s[i].count; merged = true; }
                if (!merged) list.push_back({ name, s[i].count });
            }
        };
        read(m.in.data(), InSlots(m), f.in, f.freeIn);
        read(m.out, kSlots, f.out, f.freeOut);
    }
    return out;
}
std::vector<int> Factory::MoveFluids(const std::vector<FluidMove>& moves) {
    std::vector<int> done(moves.size(), 0);
    std::lock_guard<std::mutex> lock(simMutex);
    auto machineOf = [&](const MachineKey& key) -> Machine* {
        const auto& [body, plot, part] = key;
        PlotSim* p = FindPlot(body, plot);
        auto it = p ? p->byPart.find(part) : decltype(p->byPart.end()){};
        return !p || it == p->byPart.end() ? nullptr : &p->machines[it->second];
    };
    for (size_t k = 0; k < moves.size(); ++k) {
        const FluidMove& mv = moves[k];
        if (mv.count <= 0 || mv.item.empty()) continue;
        const int item = tables.item(mv.item);
        if (!tables.fluid(item)) continue; // only fluid moves this way
        Machine* from = mv.hasFrom ? machineOf(mv.from) : nullptr;
        Machine* to = mv.hasTo ? machineOf(mv.to) : nullptr;
        if ((mv.hasFrom && !from) || (mv.hasTo && !to)) continue;
        int n = mv.count;
        Stack* fs = nullptr; int fn = 0;
        if (from) { fs = mv.fromWhich ? from->out : from->in.data(); fn = mv.fromWhich ? kSlots : InSlots(*from); n = std::min(n, CountItems(fs, fn, item)); }
        Stack* ts = nullptr; int tn = 0;
        if (to) {
            ts = mv.toWhich ? to->out : to->in.data(); tn = mv.toWhich ? kSlots : InSlots(*to);
            if (mv.cap > 0) n = std::min(n, std::max(0, mv.cap - CountItems(ts, tn, item)));
            Stack trial[kChestSlots];
            std::copy(ts, ts + tn, trial);
            n -= AddItems(trial, tn, item, n); // what fits
        }
        if (n <= 0) continue;
        if (from) { TakeItems(fs, fn, item, n); from->dirty = true; } // (#1214) room in its outputs: it goes on
        if (to) { AddItems(ts, tn, item, n); to->dirty = true; }       // new input: it looks again next tick
        done[k] = n;
    }
    return done;
}
void Factory::SetFire(uint64_t body, uint32_t plot, int part, bool lit, uint32_t to) {
    std::lock_guard<std::mutex> q(queueMutex);
    ItemMsg m{ 10, body, plot, part, -1, lit ? 1 : 0 }; m.to = to;
    itemQueue.push_back(m);
}
void Factory::SetCookSpeed(uint32_t to, int percent) {
    std::lock_guard<std::mutex> l(cookSpeedMutex);
    cookSpeeds[to] = std::clamp(percent, 100, 300);
}
void Factory::SetLockedOutputs(const std::vector<std::string>& outputs) { // (#1271 L6b)
    LoadRecipes();
    std::vector<int> ids;
    for (const std::string& o : outputs) ids.push_back(tables.item(o));
    std::lock_guard<std::mutex> q(queueMutex);
    lockedQueue = std::move(ids); lockedQueued = true;
}
void Factory::SetMode(uint64_t body, uint32_t plot, int part, int mode) { // (#1271 L6c)
    std::lock_guard<std::mutex> q(queueMutex);
    itemQueue.push_back(ItemMsg{ 14, body, plot, part, -1, mode });
}
void Factory::SetLeyAnchors(uint64_t body, uint32_t anchors) { // (#3794) host-fed; applied on the sim thread
    std::lock_guard<std::mutex> q(queueMutex);
    itemQueue.push_back(ItemMsg{ 17, body, 0, -1, (int)anchors, 0 });
}
uint32_t Factory::LeyGridMana(uint64_t body, uint32_t plot) { // (#3794) legacy caller: the body's stock, read under simMutex
    (void)plot;
    std::lock_guard<std::mutex> lock(simMutex);
    auto it = leyBodies.find(body);
    return it == leyBodies.end() ? 0u : it->second.mana;
}
void Factory::SetPick(uint64_t body, uint32_t plot, int part, const std::string& item) { // (#1271 L6c)
    std::lock_guard<std::mutex> q(queueMutex);
    itemQueue.push_back(ItemMsg{ 14, body, plot, part, item.empty() ? -1 : tables.item(item), -1 });
}
// (#1613) The smith's skill cap on every forge (Forge_Quality's skillCap, 130 = none until the skill lands) and the Quick
// forge: an anvil set to it makes a head in one strike at Forge_QuickQuality() (95), the caps still applying.
void Factory::SetSmithingSkillCap(int cap) { gSmithingSkillCap = std::max(75, std::min(130, cap)); }
int Factory::SmithingSkillCap() { return gSmithingSkillCap; }
void Factory::SetSmithingPerks(int repairPct, int savePct) { gSmithRepair = std::clamp(repairPct, 0, 50); gSmithSave = std::clamp(savePct, 0, 100); }
bool Factory::SetQuickForge(uint64_t body, uint32_t plot, int part, bool quick) {
    std::lock_guard<std::mutex> lock(simMutex);
    PlotSim* p = FindPlot(body, plot);
    auto it = p ? p->byPart.find(part) : decltype(p->byPart.end()){};
    if (!p || it == p->byPart.end() || p->machines[it->second].type != PartType::Anvil) return false;
    Machine& m = p->machines[it->second];
    if (m.playing && quick) return false; // (#1613 slice 3) a session the player has begun is theirs to finish: no Quick forge mid-play
    m.quick = quick; m.dirty = true;
    return true;
}
void Factory::SetRemoteForge(uint64_t body, uint32_t plot, int part, const ForgeSessionView* v) {
    std::lock_guard<std::mutex> l(remoteForgeMutex);
    remoteForge.clear(); // the host sends the one anvil we watch: an older session is a ghost
    if (v && v->pattern) remoteForge[std::make_tuple(body, plot, part)] = *v;
}
std::string Factory::AnvilJobItem(uint64_t body, uint32_t plot, int part) {
    MachineView v;
    if (remoteMode) v = View(body, plot, part);
    else { // the sim itself, not View: no one-tick blank for an anvil not yet watched, and the host's watch stays where it is
        std::lock_guard<std::mutex> lock(simMutex);
        PlotSim* p = FindPlot(body, plot);
        auto it = p ? p->byPart.find(part) : decltype(p->byPart.end()){};
        if (!p || it == p->byPart.end() || p->machines[it->second].type != PartType::Anvil) return "";
        const Machine& m = p->machines[it->second];
        FillView(*p, part, v);
        const bool loaded = std::any_of(v.inSlots.begin(), v.inSlots.end(), [](const auto& s) { return !s.first.empty(); });
        if (loaded && m.recipe >= 0 && !tables.recipes[m.recipe].out.empty()) return tables.name(tables.recipes[m.recipe].out[0].item);
    }
    std::string first;
    for (size_t i = 0; i < v.inSlots.size(); ++i) {
        if (v.inSlots[i].first.empty()) continue;
        if (!v.inData[i].empty()) return v.inSlots[i].first; // a composed copy: the anvil's own job comes first (AnvilJob)
        if (first.empty()) first = v.inSlots[i].first;
    }
    if (first.empty()) return "";
    auto here = [&](const Stack& want) {
        int n = 0;
        for (const auto& s : v.inSlots) if (s.first == tables.name(want.item)) n += s.second;
        return n >= want.count;
    };
    for (const auto& s : v.inSlots) // as the sim picks: the leftmost stack some recipe can use, then file order
        for (const auto& r : tables.recipes) {
            if (r.machine != PartType::Anvil || r.out.empty() || (!v.pick.empty() && tables.name(r.out[0].item) != v.pick)) continue;
            if (std::any_of(r.in.begin(), r.in.end(), [&](const Stack& w) { return tables.name(w.item) == s.first; }) && std::all_of(r.in.begin(), r.in.end(), here))
                return tables.name(r.out[0].item);
        }
    return v.pick.empty() ? first : v.pick;
}
bool Factory::QuickForge(uint64_t body, uint32_t plot, int part) { // under the normal lock: the strike path's wear needs a sure answer
    if (remoteMode) { ForgeSessionView v; return ForgeSession(body, plot, part, v) && v.quick; }
    std::lock_guard<std::mutex> lock(simMutex);
    PlotSim* p = FindPlot(body, plot);
    auto it = p ? p->byPart.find(part) : decltype(p->byPart.end()){};
    return p && it != p->byPart.end() && p->machines[it->second].type == PartType::Anvil && p->machines[it->second].forgePat && p->machines[it->second].quick;
}
// (#1613 slice 3) The player's strokes: the forge session of an anvil as the play layer sees it, one stroke the player chose
// (its tick is the session's age, 20 Hz) and the player's "that is done". Under simMutex, like SetQuickForge; the session
// view try-locks (the sim holds it for a tick) and answers the last one it got when it is busy.
bool Factory::ForgeSession(uint64_t body, uint32_t plot, int part, ForgeSessionView& out, bool wait) {
    if (remoteMode) { // (#1613 slice 4) a joined client: the session the host last sent for this anvil
        std::lock_guard<std::mutex> l(remoteForgeMutex);
        auto it = remoteForge.find(std::make_tuple(body, plot, part));
        if (it == remoteForge.end()) return false;
        out = it->second;
        return true;
    }
    static std::mutex cacheMutex; static ForgeSessionView last; static std::tuple<uint64_t, uint32_t, int> lastKey; static bool lastOk = false;
    std::unique_lock<std::mutex> lock(simMutex, std::defer_lock);
    if (wait) lock.lock(); else lock.try_lock(); // (#1613 slice 4) the host's sync waits: a busy sim must not read as no session
    std::lock_guard<std::mutex> c(cacheMutex);
    const auto key = std::make_tuple(body, plot, part);
    if (!lock.owns_lock()) { if (!lastOk || lastKey != key) return false; out = last; return true; }
    PlotSim* p = FindPlot(body, plot);
    auto it = p ? p->byPart.find(part) : decltype(p->byPart.end()){};
    lastOk = false; lastKey = key;
    if (!p || it == p->byPart.end()) return false;
    const Machine& m = p->machines[it->second];
    if (m.type != PartType::Anvil || !m.forgePat) return false;
    last.pattern = m.forgePat; last.state = m.forge; last.anvilCap = Forge_AnvilCap(m.anvilTier); last.metalTier = m.forgeTier;
    last.quick = m.quick; last.finished = m.finish; lastOk = true;
    out = last;
    return true;
}
// These write the machine under simMutex from the caller's thread (Strike goes through itemQueue instead), and the tick stamp is
// this sim's tickCount. A joined client has no sim: its strokes go to the host as ForgeAction requests (forgeplay), which the
// host replays here with the requester's own skill cap.
bool Factory::ForgeStroke(uint64_t body, uint32_t plot, int part, ForgeMove mv, Smith smith) {
    if (remoteMode) return false;
    std::lock_guard<std::mutex> lock(simMutex);
    PlotSim* p = FindPlot(body, plot);
    auto it = p ? p->byPart.find(part) : decltype(p->byPart.end()){};
    if (!p || it == p->byPart.end() || p->machines[it->second].type != PartType::Anvil) return false;
    Machine& m = p->machines[it->second];
    if (!m.forgePat || m.quick || m.finish || (int)m.playMoves.size() >= kForgeStrokeQueue || m.forgeMoves >= kForgeMaxMoves) return false;
    m.playing = true; ++m.forgeMoves;
    m.forgeCap = smith.cap > 0 ? std::clamp(smith.cap, 75, 130) : 0; m.smithRepair = smith.repairPct; m.smithSave = smith.savePct; // each request sets the cap (0: the local one), so no earlier toucher's cap lingers
    mv.tick = (uint32_t)std::max<long long>(0, tickCount.load() - m.forgeT0);
    m.playMoves.push_back(mv); m.dirty = true;
    return true;
}
bool Factory::ForgeFinish(uint64_t body, uint32_t plot, int part, Smith smith) {
    if (remoteMode) return false;
    std::lock_guard<std::mutex> lock(simMutex);
    PlotSim* p = FindPlot(body, plot);
    auto it = p ? p->byPart.find(part) : decltype(p->byPart.end()){};
    if (!p || it == p->byPart.end() || p->machines[it->second].type != PartType::Anvil) return false;
    Machine& m = p->machines[it->second];
    if (!m.forgePat || m.quick) return false;
    m.playing = m.finish = true; // (finishing a block never worked is the player's choice too)
    m.forgeCap = smith.cap > 0 ? std::clamp(smith.cap, 75, 130) : 0; m.smithRepair = smith.repairPct; m.smithSave = smith.savePct; // (as ForgeStroke)
    m.dirty = true;
    return true;
}
void Factory::Strike(uint64_t body, uint32_t plot, int part, Smith smith) { // (#1271 L2; #1613 slice 4: skillCap, a joined smith's own)
    std::lock_guard<std::mutex> q(queueMutex);
    itemQueue.push_back(ItemMsg{ 13, body, plot, part, smith.repairPct * 1000 + smith.savePct, smith.cap }); // (#3361) item: the perks
}
float Factory::CacheCharged(uint64_t body, uint32_t plot, int part) { // (#2072)
    if (remoteMode) { // (#2181) a joined client simulates none of the host's plots: the host's view of the cache (View asks
                      // the host to watch it, so the prompt's first frames read 0 until the view arrives, ~0.2 s)
        const MachineView v = View(body, plot, part);
        return v.energyMax > 0 ? std::min(1.0f, (float)v.energy / (float)v.energyMax) : 0.0f;
    }
    std::lock_guard<std::mutex> lock(cacheChargeMutex);
    auto it = cacheCharge.find({ body, plot, part });
    return it != cacheCharge.end() ? it->second : 0.0f;
}
void Factory::CacheSpend(uint64_t body, uint32_t plot, int part) { // (#2072) at once here (no second open on a stale charge), in the sim next tick
    { std::lock_guard<std::mutex> lock(cacheChargeMutex); cacheCharge.erase({ body, plot, part }); }
    std::lock_guard<std::mutex> q(queueMutex);
    itemQueue.push_back(ItemMsg{ 15, body, plot, part, -1, 0 }); // (15: 13 is the anvil strike)
}
void Factory::InstallCachePower() { // (#2072)
    CacheOpeners_SetPower({ [](const Planetoid& b, const Plot& p, int part) { return CacheCharged(b.id, p.id, part); },
                            [](Planetoid& b, Plot& p, int part) { CacheSpend(b.id, p.id, part); } });
}
void Factory::Crank(uint64_t body, uint32_t plot, int part) { // (#1269)
    std::lock_guard<std::mutex> q(queueMutex);
    itemQueue.push_back(ItemMsg{ 11, body, plot, part, -1, 0 });
}
void Factory::SetSourceRpm(uint64_t body, uint32_t plot, int part, int rpm, int leastSu) { // (#1270)
    std::lock_guard<std::mutex> q(queueMutex);
    itemQueue.push_back(ItemMsg{ 12, body, plot, part, leastSu, rpm });
}
void Factory::SetGantryRunning(uint64_t body, uint32_t plot, int part, bool running) {
    std::lock_guard<std::mutex> q(queueMutex);
    itemQueue.push_back(ItemMsg{ 16, body, plot, part, -1, running ? 1 : 0 });
}
int Factory::GantryRunningQueued(uint64_t body, uint32_t plot, int part) {
    std::lock_guard<std::mutex> q(queueMutex);
    for (auto it = itemQueue.rbegin(); it != itemQueue.rend(); ++it)
        if (it->kind == 16 && it->body == body && it->plot == plot && it->part == part) return it->count;
    return -1;
}
RotationView Factory::RotationAt(uint64_t body, uint32_t plot, int part) {
    RotationView v;
    std::lock_guard<std::mutex> l(viewMutex);
    auto it = rotView.find({ body, plot });
    if (it == rotView.end()) return v;
    for (const RotPub& p : it->second) {
        if (p.part != part) continue;
        v.valid = true;
        v.rpm = (float)p.milli / 1000.0f;
        v.status = Rotation::StatusName(p.status);
        v.jam = Rotation::JamName(p.net.jam);
        v.limit = Rotation::LimitedName(p.net.limiting);
        v.stressPercent = Rotation::StressPercent(p.net);
        v.speedPercent = p.net.ratio / 10;
        v.capacity = (int)p.net.capacity;
        v.demand = (int)(p.net.demandMilli / 1000);
        break;
    }
    return v;
}
RotationView Factory::RotationLookAt(uint64_t body, uint32_t plot, int part) { // (#1311)
    if (!Remote()) return RotationAt(body, plot, part);
    const MachineView m = View(body, plot, part);
    RotationView v;
    if (!m.valid || !m.rotation) return v;
    v.valid = true;
    v.rpm = m.rpm; v.status = m.rotStatus; v.jam = m.rotJam; v.limit = m.rotLimit;
    v.stressPercent = m.stressPercent; v.speedPercent = m.speedPercent;
    v.capacity = m.capacity; v.demand = m.demand;
    return v;
}
void Factory::RotationSpeeds(uint64_t body, uint32_t plot, std::vector<std::pair<int, float>>& out) {
    out.clear();
    std::lock_guard<std::mutex> l(viewMutex);
    if (remoteMode) { // (#1311) the host's list
        auto rit = remoteSpeedsByPlot.find({ body, plot });
        if (rit != remoteSpeedsByPlot.end()) out = rit->second;
        return;
    }
    auto it = rotView.find({ body, plot });
    if (it == rotView.end()) return;
    for (const RotPub& p : it->second) out.push_back({ p.part, (float)p.milli / 1000.0f });
}
bool Factory::BeltItems(uint64_t body, uint32_t plot, BeltPlotView& out) {
    std::lock_guard<std::mutex> l(viewMutex);
    auto it = beltView.find({ body, plot });
    if (it == beltView.end()) { out = BeltPlotView{}; return false; }
    out = it->second;
    return true;
}
void Factory::ReplicaItems(const BeltReplica& rep, const BeltClient& names, BeltPlotView& out) {
    out = BeltPlotView{};
    out.tick = rep.step();
    out.lines.resize(rep.lines().size() + rep.tubes().size());
    for (size_t i = 0; i < rep.lines().size(); ++i) BeltView(rep.lines()[i], out.lines[i]);
    for (size_t i = 0; i < rep.tubes().size(); ++i) TubeView(rep.tubes()[i], out.lines[rep.lines().size() + i]);
    for (const BeltLineView& l : out.lines)
        for (int item : l.items)
            if (std::none_of(out.names.begin(), out.names.end(), [item](const auto& n) { return n.first == item; }))
                out.names.push_back({ item, names.itemName(item) });
}
double Factory::TickClock() {
    const long long done = tickCount.load(), started = ticksTaken.load();
    return (double)(done + std::clamp(started - done, 0LL, 1LL) + std::max(0LL, tickCredit.load())) + creditAccum;
}
int Factory::TankRoom(uint64_t body, uint32_t plot, int part) {
    std::lock_guard<std::mutex> v(viewMutex);
    const auto key = std::make_tuple(body, plot, part);
    auto it = tankView.find(key);
    if (it == tankView.end()) return 0; // not simulated yet: no room until the sim has seen it
    auto pit = tankPending.find(key);
    return std::max(0, it->second - (pit == tankPending.end() ? 0 : pit->second)); // less what is already on its way in
}
void Factory::AddWater(uint64_t body, uint32_t plot, int part, int litres) {
    if (litres <= 0) return;
    { std::lock_guard<std::mutex> v(viewMutex); tankPending[std::make_tuple(body, plot, part)] += litres; } // TankRoom won't offer it twice
    std::lock_guard<std::mutex> q(queueMutex);
    itemQueue.push_back({ 7, body, plot, part, -1, litres });
}
bool Factory::TakesWater(PartType type, int material) {
    if (type >= PartType::Count) return false; // (#5867) a removed part's slot: no row in machineDefs
    LoadRecipes();
    return Def(type).waterPerTick > 0 || (type == PartType::MbHatch && HatchOf(Multiblock_HatchKind(material)) == kHatchFluidIn);
}
std::vector<Factory::RecipeInfo> Factory::RecipeList() {
    LoadRecipes();
    std::vector<RecipeInfo> out;
    for (const auto& r : tables.recipes) { // (the factory's own recipe type: "Recipe" alone is ambiguous with the hand recipes here)
        RecipeInfo ri;
        ri.machine = r.machine; ri.ticks = r.ticks; ri.eu = r.eu; ri.tier = r.tier; // (#1427 L7d: tier)
        for (const Stack& s : r.in) ri.in.push_back({ tables.name(s.item), s.count });
        for (const Stack& s : r.out) ri.out.push_back({ tables.name(s.item), s.count });
        for (const Stack& s : r.chance) ri.chance.push_back({ tables.name(s.item), s.count * 100.0f / kChanceUnit }); // (percent)
        out.push_back(std::move(ri));
    }
    return out;
}
std::vector<std::string> Factory::FuelsOf(PartType type) {
    LoadRecipes();
    std::vector<std::string> out;
    for (int f : Def(type).fuels) out.push_back(tables.name(f));
    return out;
}
void Factory::Seed(uint64_t body, uint32_t plot, int part, const std::string& item, int count) {
    std::lock_guard<std::mutex> q(queueMutex);
    itemQueue.push_back({ 2, body, plot, part, tables.item(item), count });
}

void Factory::Advance(float simDt) {
    if (remoteMode) return; // (#332) a client: the server simulates
    const int speed = std::max(1, simSpeed.load());
    creditAccum += (double)simDt * kTicksPerSecond * speed;
    const long long n = (long long)creditAccum;
    creditAccum -= (double)n;
    if (n <= 0) return;
    if (!Lockstep()) { GrantTicks(n, std::max(2, kTicksPerSecond * speed / 4)); return; } // at most 250 ms behind
    GrantTicks(n, 0);
    std::unique_lock<std::mutex> lk(tickCvMutex); // (#1015) every granted tick taken and finished
    tickCv.wait_for(lk, std::chrono::seconds(30), [] { return tickCredit.load() == 0 && tickCount.load() == ticksTaken.load(); });
}

void Factory::SkipTicks(long long n) {
    if (remoteMode || n <= 0) return;
    std::lock_guard<std::mutex> lock(simMutex); // between ticks
    for (PlotSim& ps : plots) {
        // Summary plots keep lastAdvance: their next advance covers the skipped ticks by rates. A measuring window and the
        // near buckets move with the clock, so the pause counts as neither measured nor near time.
        if (ps.mode != PlotSim::Mode::Summary) ps.modeSince += n;
        if (ps.mode == PlotSim::Mode::Summary) ps.skippedSinceAdvance += n;
        ps.bucketSince += n;
    }
    ticksTaken += n; // (both: the lockstep wait compares them)
    tickCount += n;
}

uint64_t Factory::StateHash() {
    std::lock_guard<std::mutex> lock(simMutex); // between ticks
    std::vector<std::pair<std::pair<uint64_t, uint32_t>, uint64_t>> byPlot;
    for (const PlotSim& ps : plots) byPlot.push_back({ { ps.body, ps.plot }, StateHash(ps) });
    std::sort(byPlot.begin(), byPlot.end()); // the plot list's order depends on when each plot was first seen
    uint64_t h = 1469598103934665603ull;
    for (const auto& [key, ph] : byPlot) for (uint64_t v : { key.first, (uint64_t)key.second, ph }) h = (h ^ v) * 1099511628211ull;
    for (const auto& [key, left] : depositLeft) for (uint64_t v : { key.first, key.second, (uint64_t)left }) h = (h ^ v) * 1099511628211ull; // (#2071)
    return h;
}

std::vector<std::pair<std::pair<uint64_t, uint32_t>, uint64_t>> Factory::RegionHashes() {
    std::lock_guard<std::mutex> lock(simMutex); // between ticks
    std::vector<std::pair<std::pair<uint64_t, uint32_t>, uint64_t>> out;
    for (const PlotSim& ps : plots) {
        uint64_t h = StateHash(ps); // the per-plot hash (#1015): machines, item nets, shafts, belts, drills
        for (const Net& n : ps.powerNets) { // (#3699) power nets add their layout state only: voltage and membership.
            h = (h ^ (uint64_t)n.voltage) * 1099511628211ull; // supply, demand and carried are tick-transient and not saved.
            h = (h ^ (uint64_t)n.machines.size()) * 1099511628211ull;
        }
        out.push_back({ { ps.body, ps.plot }, h });
    }
    std::sort(out.begin(), out.end()); // the plot list's order depends on when each plot was first seen
    return out;
}

void Factory::WaitTicks(int n) {
    const long long target = tickCount.load() + n;
    GrantTicks(n, 0); // tests wait on the main thread, which grants no steps meanwhile

    std::unique_lock<std::mutex> lk(tickCvMutex);
    tickCv.wait_for(lk, std::chrono::seconds(30), [&] { return tickCount.load() >= target; });
}

// (#4878) What Save writes for one machine, copied under simMutex and formatted after it. Item names are pointers into
// tables (a name never changes or moves once interned), so no name is copied. A plot's slots share one pool.
struct SavedMachine {
    uint32_t plot = 0;
    int part = 0, recipe = 0, progress = 0, energy = 0, fuelEU = 0, water = 0, heat = 0, fire = 0, mode = 0, disSlot = -1, status = 0;
    uint32_t disRng = 0;
    int gradeCarry = 0, pumpHeld = 0;
    int fuelItem = -1, fuelCount = 0, pick = -1;
    std::string placer; // (#3361) the placing player's uuid, written only when non-empty
    const std::string* alt = nullptr;
    const std::string* rn = nullptr; // the recipe's first output name
    bool summary = false;
    long long euCap = 0;
    size_t slotsAt = 0; // into the pool: nin inputs, then nout outputs
    int nin = 0, nout = 0;
    struct Job { int recipe, progress; const std::string* name; std::vector<Stack> lucky; };
    std::vector<std::pair<int, int>> disCarry, chanceCarry; // item id, count
    std::vector<Job> jobs;
    struct Cap { int recipe, count; const std::string* name; };
    std::vector<Cap> caps;
};
struct SavedSlot { int slot; Stack stack; }; // slot: its index in the machine's inputs ("fr")

static const std::string* RecipeOutName(int r) {
    return r >= 0 && r < (int)tables.recipes.size() && !tables.recipes[r].out.empty() ? &tables.name(tables.recipes[r].out[0].item) : nullptr;
}

// Under simMutex.
static void SnapshotMachine(uint32_t plot, const Machine& m, bool summary, std::vector<SavedMachine>& machines, std::vector<SavedSlot>& pool) {
    SavedMachine& s = machines.emplace_back();
    s.plot = plot; s.part = m.part; s.recipe = m.recipe; s.progress = m.progress; s.energy = m.energy; s.fuelEU = m.fuelEU;
    s.water = m.water; s.heat = m.heat; s.fire = m.fire; s.mode = m.mode; s.disSlot = m.disSlot; s.disRng = m.disRng;
    s.gradeCarry = m.gradeCarry; s.pumpHeld = m.pumpHeld; s.placer = m.placer; s.status = (int)m.status;
    s.fuelItem = m.fuel.item; s.fuelCount = m.fuel.count; s.pick = m.pick;
    if (m.alt >= 0 && m.alt < (int)altIds.size()) s.alt = &altIds[m.alt];
    s.rn = RecipeOutName(m.recipe);
    s.slotsAt = pool.size();
    for (int i = 0; i < InSlots(m); ++i) if (!Empty(m.in[i])) { pool.push_back({ i, m.in[i] }); ++s.nin; }
    for (int i = 0; i < kSlots; ++i) if (m.out[i].count > 0) { pool.push_back({ i, m.out[i] }); ++s.nout; }
    for (const auto& [id, c] : m.disCarry) if (c > 0) s.disCarry.push_back({ id, c });
    for (const auto& [id, c] : m.chanceCarry) if (c > 0) s.chanceCarry.push_back({ id, c });
    for (const Machine::MbJob& j : m.jobs)
        if (const std::string* name = j.recipe >= 0 ? RecipeOutName(j.recipe) : nullptr) s.jobs.push_back({ j.recipe, j.progress, name, j.lucky });
    s.summary = summary;
    if (summary) {
        for (const auto& [r, c] : m.capPerWindow)
            if (const std::string* name = c > 0 ? RecipeOutName(r) : nullptr) s.caps.push_back({ r, c, name });
        s.euCap = m.euCap;
    }
}

// Lock-free: reads the snapshot and tables' names only.
static void WriteSavedMachine(FILE* f, const SavedMachine& m, const std::vector<SavedSlot>& pool) {
    fprintf(f, "m %u %d %d %d %d %d", m.plot, m.part, m.recipe, m.progress, m.energy, m.fuelEU);
    const SavedSlot* in = pool.data() + m.slotsAt;
    fprintf(f, " %d", m.nin);
    for (int i = 0; i < m.nin; ++i) { const Stack& s = in[i].stack; if (!s.data.empty()) fprintf(f, " %s|%s 1", tables.name(s.item).c_str(), s.data.c_str()); /* (#1446) its record */ else if (s.centi > 0) fprintf(f, " %s %d.%02d", tables.name(s.item).c_str(), s.count, s.centi); else fprintf(f, " %s %d", tables.name(s.item).c_str(), s.count); } // (#1102) a fraction: "2.50"
    fprintf(f, " %d", m.nout);
    for (int i = 0; i < m.nout; ++i) { const Stack& s = in[m.nin + i].stack; if (!s.data.empty()) fprintf(f, " %s|%s 1", tables.name(s.item).c_str(), s.data.c_str()); /* (#1446 2c) */ else fprintf(f, " %s %d", tables.name(s.item).c_str(), s.count); }
    if (m.fuelCount > 0) fprintf(f, " f %s %d", tables.name(m.fuelItem).c_str(), m.fuelCount);
    if (m.water > 0) fprintf(f, " w %d", m.water);
    if (m.pumpHeld > 0) fprintf(f, " ph %d", m.pumpHeld); // (#6371)
    if (!m.placer.empty()) fprintf(f, " placer %s", m.placer.c_str()); // (#3361)
    if (m.heat > 0) fprintf(f, " h %d", m.heat);
    if (m.status != 0) fprintf(f, " st %d", m.status); // a non-idle status, so a reloaded hash matches
    if (m.fire != kFireAuto) fprintf(f, " fire %d", m.fire);
    if (m.alt) fprintf(f, " alt %s", m.alt->c_str()); // (#2072)
    if (m.mode != 0) fprintf(f, " mode %d", m.mode); // (#1271 L6c)
    if (m.pick >= 0) fprintf(f, " pick %s", tables.name(m.pick).c_str()); // (#1271 L6c)
    if (m.rn) fprintf(f, " rn %s", m.rn->c_str()); // (#3001) the recipe's first output name
    // (#1427 L7c) a disassembly: its job (slot, progress), the chance rolls' state, the fractions carried
    if (m.disSlot >= 0) fprintf(f, " dis %d %d", m.disSlot, m.progress);
    if (m.disRng != 0) fprintf(f, " drng %u", m.disRng);
    if (m.gradeCarry > 0) fprintf(f, " gc %d", m.gradeCarry); // (#2071) a drill's fraction of an ore
    for (const auto& [id, c] : m.disCarry) fprintf(f, " dc %s %d", tables.name(id).c_str(), c);
    for (const auto& [id, c] : m.chanceCarry) fprintf(f, " cc %s %d", tables.name(id).c_str(), c); // (#2211)
    for (int i = 0; i < m.nin; ++i) if (in[i].stack.freshLeft != -1) fprintf(f, " fr %d %lld", in[i].slot, (long long)in[i].stack.freshLeft); // (#3802)
    for (const SavedMachine::Job& j : m.jobs) { // (#1429 PR 4) a structure's running recipes (their inputs are claimed)
        fprintf(f, " mbjob %d %s %d", j.recipe, j.name->c_str(), j.progress);
        for (const Stack& s : j.lucky) fprintf(f, " mbluck %s %d", tables.name(s.item).c_str(), s.count); // (#2253)
    }
    // (#1302) a plot in the summary sim: its caps (recipe index with its first output, to check it on load), so loaded
    // far it goes on in the summary at once instead of measuring for a minute
    if (m.summary) {
        fprintf(f, " sum");
        for (const SavedMachine::Cap& c : m.caps) fprintf(f, " cap %d %s %d", c.recipe, c.name->c_str(), c.count);
        if (m.euCap > 0) fprintf(f, " ecap %lld", m.euCap);
    }
    fprintf(f, "\n");
}

void Factory::Save(FILE* f, uint64_t bodyId) {
    // (#4878) The sim state is copied under simMutex; the text is formatted and written after it is released.
    std::unique_lock<std::mutex> lock(simMutex);
    // (#3839) Machine moves still queued apply now (simMutex before queueMutex, as SimLoop): a save right after a lift or a
    // landing writes the carried contents under the destination.
    {
        std::vector<MoveMachinesMsg> moved;
        std::vector<LayoutMsg> before; // (#5485) the layouts queued ahead of those moves apply with them
        {
            std::lock_guard<std::mutex> q(queueMutex);
            moved.swap(moveMachinesQueue);
            const size_t n = moved.empty() ? 0 : std::min(moved.back().layoutsBefore, layoutQueue.size());
            before.assign(layoutQueue.begin(), layoutQueue.begin() + (ptrdiff_t)n);
            layoutQueue.erase(layoutQueue.begin(), layoutQueue.begin() + (ptrdiff_t)n);
        }
        ApplyCarried(moved, {}, before);
    }
    // (#1302) Far plots in the summary sim first come up to now, so the save holds their chests as they are.
    const long long now = tickCount.load();
    for (PlotSim& ps : plots) if (ps.body == bodyId && ps.mode == PlotSim::Mode::Summary && !ps.nearPlayer) { AdvanceSummary(ps, ps.lastAdvance, now); ps.lastAdvance = now; }
    // Sync live storageNets drives into each plot's driveContents (same merge as BuildStorage), after the catch-up
    // above, so a save holds contents even when the next BuildStorage has not run yet.
    for (PlotSim& ps : plots) {
        if (ps.body != bodyId) continue;
        for (size_t n = 0; n < ps.storageNets.size() && n < ps.storageDriveParts.size(); ++n)
            for (size_t d = 0; d < ps.storageNets[n].drives.size() && d < ps.storageDriveParts[n].size(); ++d) {
                const int part = ps.storageDriveParts[n][d];
                if (part < 0) continue;
                ps.driveContents[part] = ps.storageNets[n].drives[d];
            }
    }
    int n = 0;
    for (const PlotSim& ps : plots) if (ps.body == bodyId) for (const Machine& m : ps.machines) n += m.husk ? 0 : 1;
    for (const auto& [key, m] : pendingMoved) if (std::get<0>(key) == bodyId) ++n; // (#3839)
    // (#1881) Loaded machines wait in pendingStates until their plot reaches the sim (the next Sync): a save before that
    // wrote "machines 0" and lost every chest and machine on the body. Those go back out as they were read.
    for (const auto& [key, rest] : pendingStates) if (std::get<0>(key) == bodyId) ++n;
    // (#1735 PR 3) Belts with items ride in the same block: "b <plot> <run id> <item> <gap> ..." front first, at most
    // kBeltItemsPerLine items a line (ReadSaved's lines are 4096 chars; a run's lines are joined in order on load). Loaded
    // ones still waiting for their plot go back out as they were read.
    constexpr size_t kBeltItemsPerLine = 64;
    std::vector<std::tuple<uint32_t, int, std::vector<std::string>>> beltOut;
    for (const auto& [key, rest] : pendingBelts) if (std::get<0>(key) == bodyId) beltOut.push_back({ std::get<1>(key), std::get<2>(key), rest });
    for (const PlotSim& ps : plots) {
        if (ps.body != bodyId) continue;
        for (const BeltLine& b : ps.belts) {
            if (b.items.empty()) continue;
            std::vector<std::string> words;
            for (const BeltItem& it : b.items) { words.push_back(tables.name(it.item)); words.push_back(std::to_string(it.gap)); }
            beltOut.push_back({ ps.plot, b.id, std::move(words) });
        }
    }
    for (const auto& b : beltOut) n += (int)((std::get<2>(b).size() / 2 + kBeltItemsPerLine - 1) / kBeltItemsPerLine);
    // (#1695) Tubes: "t <plot> <run id> <rr> <srcRR> <item> <gap> <dest part> ...", front first, at most kBeltItemsPerLine
    // packets a line (each line repeats the cursors); a tube with no packets and both cursors 0 writes none.
    std::vector<std::tuple<uint32_t, int, std::vector<std::string>>> tubeOut; // words: rr srcRR, then triples
    for (const auto& [key, rest] : pendingTubes) if (std::get<0>(key) == bodyId && rest.size() >= 2) tubeOut.push_back({ std::get<1>(key), std::get<2>(key), rest });
    for (const PlotSim& ps : plots) {
        if (ps.body != bodyId) continue;
        for (size_t i = 0; i < ps.tubes.size(); ++i) {
            const TubeLine& t = ps.tubes[i];
            if (t.packets.empty() && t.rr == 0 && ps.tubeSrcRR[i] == 0) continue;
            std::vector<std::string> words{ std::to_string(t.rr) + (t.wait > 0 ? ":" + std::to_string(t.wait) : ""), std::to_string(ps.tubeSrcRR[i]) };
            for (const TubePacket& it : t.packets) { words.push_back(tables.name(it.item)); words.push_back(std::to_string(it.gap)); words.push_back(std::to_string(it.dest)); }
            tubeOut.push_back({ ps.plot, t.id, std::move(words) });
        }
    }
    auto tubeLines = [&](size_t words) { return std::max<size_t>(1, ((words - 2) / 3 + kBeltItemsPerLine - 1) / kBeltItemsPerLine); };
    for (const auto& t : tubeOut) n += (int)tubeLines(std::get<2>(t).size());
    // Storage drives: "s <plot> <part> <name> <count> ..." (std::map order), at most 64 pairs a line. Pending
    // drives for this body go out verbatim; live driveContents likewise (empty drives write nothing).
    std::vector<std::tuple<uint32_t, int, std::vector<std::string>>> driveOut;
    for (const auto& [key, rest] : pendingDrives) if (std::get<0>(key) == bodyId) driveOut.push_back({ std::get<1>(key), std::get<2>(key), rest });
    // (#3815) A drive carried by a lift whose destination layout has not arrived yet sits in pendingDriveMoved:
    // write it under its destination, or a save between lift and landing loses its contents. A landed drive
    // was consumed by BuildStorage, so this never duplicates a live driveContents entry.
    for (const auto& [key, drive] : pendingDriveMoved) {
        if (std::get<0>(key) != bodyId || drive.contents.empty()) continue;
        std::vector<std::string> words;
        for (const auto& [item, count] : drive.contents) { words.push_back(tables.name(item)); words.push_back(std::to_string(count)); }
        driveOut.push_back({ std::get<1>(key), std::get<2>(key), std::move(words) });
    }
    for (const PlotSim& ps : plots) {
        if (ps.body != bodyId) continue;
        for (const auto& [part, drive] : ps.driveContents) {
            if (drive.contents.empty()) continue;
            std::vector<std::string> words;
            for (const auto& [item, count] : drive.contents) { words.push_back(tables.name(item)); words.push_back(std::to_string(count)); }
            driveOut.push_back({ ps.plot, part, std::move(words) });
        }
    }
    for (const auto& d : driveOut) n += (int)((std::get<2>(d).size() / 2 + kBeltItemsPerLine - 1) / kBeltItemsPerLine);
    // (#2071) What is left of each deposit drills touched: "d 0 0 <deposit id> <units>" (the drills' unmined grants go back
    // into it; a loaded drill starts with none)
    std::map<uint64_t, long long> deposits;
    for (const auto& [key, left] : depositLeft) if (key.first == bodyId) deposits[key.second] = left;
    for (const PlotSim& ps : plots) if (ps.body == bodyId) for (int mi : ps.drills) if (mi < (int)ps.machines.size() && ps.machines[mi].deposit) deposits[ps.machines[mi].deposit] += ps.machines[mi].depBudget;
    n += (int)deposits.size();
    std::vector<std::tuple<uint32_t, int, std::vector<std::string>>> waiting; // loaded machines, as they were read
    for (const auto& [key, rest] : pendingStates) if (std::get<0>(key) == bodyId) waiting.push_back({ std::get<1>(key), std::get<2>(key), rest });
    // Kept between saves: fresh blocks cost page faults under the lock. Per thread, as they are read after it.
    static thread_local std::vector<SavedMachine> machines;
    static thread_local std::vector<SavedSlot> pool;
    machines.clear(); pool.clear();
    machines.reserve((size_t)std::max(0, n)); // no regrowth under the lock
    for (const PlotSim& ps : plots) {
        if (ps.body != bodyId) continue;
        const bool summary = ps.mode == PlotSim::Mode::Summary;
        for (const Machine& m : ps.machines) if (!m.husk) SnapshotMachine(ps.plot, m, summary, machines, pool);
    }
    // (#3839) carried machines no layout has placed yet, last: they win over anything read before them for the same part
    for (const auto& [key, m] : pendingMoved) if (std::get<0>(key) == bodyId) SnapshotMachine(std::get<1>(key), m, false, machines, pool);
    lock.unlock();
    const std::vector<std::string> held = RotationSources_SaveLines(bodyId); // (#6429) held wheel readings
    fprintf(f, "machines %d\n", n + (int)held.size());
    for (const std::string& line : held) fprintf(f, "%s\n", line.c_str());
    for (const auto& [id, left] : deposits) fprintf(f, "d 0 0 %llu %lld\n", (unsigned long long)id, left);
    for (const auto& [plot, id, words] : beltOut)
        for (size_t at = 0; at + 1 < words.size(); at += 2 * kBeltItemsPerLine) {
            fprintf(f, "b %u %d", plot, id);
            for (size_t k = at; k < std::min(words.size(), at + 2 * kBeltItemsPerLine); ++k) fprintf(f, " %s", words[k].c_str());
            fprintf(f, "\n");
        }
    for (const auto& [plot, id, words] : tubeOut)
        for (size_t line = 0; line < tubeLines(words.size()); ++line) {
            fprintf(f, "t %u %d %s %s", plot, id, words[0].c_str(), words[1].c_str());
            const size_t at = 2 + line * 3 * kBeltItemsPerLine;
            for (size_t k = at; k < std::min(words.size(), at + 3 * kBeltItemsPerLine); ++k) fprintf(f, " %s", words[k].c_str());
            fprintf(f, "\n");
        }
    for (const auto& [plot, part, words] : driveOut)
        for (size_t at = 0; at + 1 < words.size(); at += 2 * kBeltItemsPerLine) {
            fprintf(f, "s %u %d", plot, part);
            for (size_t k = at; k < std::min(words.size(), at + 2 * kBeltItemsPerLine); ++k) fprintf(f, " %s", words[k].c_str());
            fprintf(f, "\n");
        }
    for (const auto& [plot, part, rest] : waiting) {
        fprintf(f, "m %u %d", plot, part);
        for (const std::string& w : rest) fprintf(f, " %s", w.c_str());
        fprintf(f, "\n");
    }
    for (const SavedMachine& m : machines) WriteSavedMachine(f, m, pool);
}

std::vector<std::string> Factory::ReadSaved(FILE* f) {
    std::vector<std::string> lines;
    int n = 0;
    if (fscanf(f, " machines %d", &n) != 1) return lines; // none here (older saves)
    // (#3469) read each line whole: one fgets returns at most 4095 chars, so a longer
    // line (a chest with a record in many slots) was counted as two lines and the
    // block's rest misread. Append the pieces until the newline or EOF.
    auto readLine = [f](bool& eof) -> std::string {
        std::string s;
        char piece[4096];
        bool done = false;
        while (!done && fgets(piece, sizeof piece, f)) {
            const std::string frag(piece);
            s += frag;
            done = !frag.empty() && frag.back() == '\n';
        }
        eof = feof(f) != 0;
        while (!s.empty() && (s.back() == '\n' || s.back() == '\r')) s.pop_back();
        return s;
    };
    bool eof = false;
    readLine(eof); // rest of the header line
    for (int i = 0; i < n; ++i) {
        const std::string s = readLine(eof);
        if (s.empty() && eof) break;
        lines.push_back(s);
    }
    return lines;
}

void Factory::LoadSaved(uint64_t bodyId, const std::vector<std::string>& lines) {
    LoadRecipes();
    if (PlantedFault("saves-load-drops-machine-state")) return; // (#3715) planted fault: the load drops what the machines hold
    std::lock_guard<std::mutex> lock(simMutex);
    // (#4878) Split in place, with the word and the list reused: no stream and no vector growth per line.
    std::string tag, w;
    std::vector<std::string> rest;
    std::set<std::tuple<uint64_t, uint32_t, int>> seenDrives; // (#3815) the first "s" line for a part in this call replaces what an earlier load left
    std::set<std::tuple<uint64_t, uint32_t, int>> seenBelts, seenTubes; // (#7016) same for "b"/"t": a reload before the first layout replaces, not doubles
    for (const std::string& line : lines) {
        size_t at = 0;
        auto word = [&](std::string& out) {
            constexpr const char* kSpace = " \t\n\v\f\r";
            const size_t a = line.find_first_not_of(kSpace, at);
            if (a == std::string::npos) return false;
            at = std::min(line.find_first_of(kSpace, a), line.size());
            out.assign(line, a, at - a);
            return true;
        };
        auto number = [&](auto& v) {
            if (!word(w)) return false;
            const auto [end, err] = std::from_chars(w.data(), w.data() + w.size(), v);
            return err == std::errc() && end == w.data() + w.size();
        };
        uint32_t plot; int part;
        if (!word(tag) || !number(plot) || !number(part)) continue;
        rest.clear();
        while (word(w)) { if (const char* now = RetiredItem(w); *now) w = now; rest.push_back(w); } // #1090: item ids only match it
        if (tag == "w") RotationSources_LoadLine(bodyId, plot, part, rest); // (#6429)
        else if (tag == "n") RotationSources_LoadNearLine(bodyId, plot, part, rest); // (#6489)
        else if (tag == "b") { auto& b = pendingBelts[{ bodyId, plot, part }]; if (seenBelts.insert({ bodyId, plot, part }).second) b = rest; else b.insert(b.end(), rest.begin(), rest.end()); } // (#1735 PR 3) a belt's items (part = its run id), lines in order; (#7016) first line in this call replaces what an earlier load left
        else if (tag == "t") { // (#1695) a tube's cursors and items (part = its run id), lines in order
            if (rest.size() < 2) continue;
            auto& t = pendingTubes[{ bodyId, plot, part }];
            if (seenTubes.insert({ bodyId, plot, part }).second) t = rest; // (#7016) first line in this call replaces (cursors included), not appends
            else t.insert(t.end(), rest.begin() + 2, rest.end()); // every "t" line repeats the two cursors, so later lines skip them
        }
        else if (tag == "d") { if (rest.size() >= 2) depositLeft[{ bodyId, strtoull(rest[0].c_str(), nullptr, 10) }] = strtoll(rest[1].c_str(), nullptr, 10); } // (#2071) a deposit's units left
        else if (tag == "s") { // storage drive contents, name/count pairs, lines in order; a reload before the layout replaces, not doubles
            auto& d = pendingDrives[{ bodyId, plot, part }];
            if (seenDrives.insert({ bodyId, plot, part }).second) d = rest; else d.insert(d.end(), rest.begin(), rest.end());
        }
        else pendingStates[{ bodyId, plot, part }] = rest;
    }
}

void Factory::Load(FILE* f, uint64_t bodyId) { LoadSaved(bodyId, ReadSaved(f)); }

void Factory::MovePlot(uint64_t fromBody, uint32_t fromPlot, uint64_t toBody, uint32_t toPlot) {
    std::lock_guard<std::mutex> q(queueMutex);
    moveQueue.push_back({ fromBody, fromPlot, toBody, toPlot });
}

void Factory::MoveMachines(uint64_t fromBody, uint32_t fromPlot, uint64_t toBody, uint32_t toPlot, const std::vector<int>& parts, const std::vector<int>& toParts) {
    std::lock_guard<std::mutex> q(queueMutex);
    moveMachinesQueue.push_back({ fromBody, fromPlot, toBody, toPlot, parts, toParts, layoutQueue.size() });
}

void Factory::DropPlot(uint64_t body, uint32_t plot) {
    std::lock_guard<std::mutex> q(queueMutex);
    for (size_t i = layoutQueue.size(); i-- > 0;) { // a queued layout would make it again
        if (layoutQueue[i].body != body || layoutQueue[i].plot != plot) continue;
        layoutQueue.erase(layoutQueue.begin() + (ptrdiff_t)i);
        for (MoveMachinesMsg& mv : moveMachinesQueue) if (mv.layoutsBefore > i) --mv.layoutsBefore; // (#5485)
    }
    dropPlotQueue.push_back({ body, plot });
}

bool Factory::Accepts(PartType type, const std::string& item, int mode) {
    LoadRecipes();
    if (!item.empty() && tables.fluid(tables.item(item))) return false; // (#1254) fluid (essence) never goes in as an item, not even into a chest
    // Storage takes anything (#283): looked up first, items no recipe or fuel list had interned (food, tools, gems,
    // dyes...) were refused before the storage rule was reached. Insert interns the name.
    if (Def(type).power == Power::Storage) return !item.empty();
    const int id = tables.find(item);
    if (mode == 1 && type == PartType::LvAssembler) return Disassembles(id); // (#1427 L7c)
    return id >= 0 && ::Accepts(type, id);
}

void Factory::SetSpeed(int ticksPerTick) { simSpeed = std::max(1, ticksPerTick); }

void Factory::Take(uint64_t body, uint32_t plot, int part, const std::string& item, int count, uint32_t to) {
    std::lock_guard<std::mutex> q(queueMutex);
    ItemMsg m{ 3, body, plot, part, tables.item(item), count }; m.to = to; itemQueue.push_back(m);
}

std::vector<std::pair<std::string, int>> Factory::ChestContents(uint64_t body, uint32_t plot, int part) {
    std::vector<std::pair<std::string, int>> out;
    std::lock_guard<std::mutex> v(viewMutex);
    if (remoteMode) { // (#854) a client: the chest's view the server sends for the chests near us
        auto rv = remoteViews.find(std::make_tuple(body, plot, part));
        if (rv != remoteViews.end()) for (const auto& s : rv->second.inSlots) if (s.second > 0) {
            bool merged = false;
            for (auto& o : out) if (o.first == s.first) { o.second += s.second; merged = true; }
            if (!merged) out.push_back(s);
        }
        return out;
    }
    auto it = chestView.find(std::make_tuple(body, plot, part));
    if (it == chestView.end()) return out;
    for (const auto& s : it->second) {
        const std::string name = tables.name(s.first);
        bool merged = false;
        for (auto& o : out) if (o.first == name) { o.second += s.second; merged = true; }
        if (!merged) out.push_back({ name, s.second });
    }
    return out;
}

int Factory::PumpWater(uint64_t body, uint32_t plot, int part) {
    std::lock_guard<std::mutex> v(viewMutex);
    auto it = pumpView.find(std::make_tuple(body, plot, part));
    const int have = it == pumpView.end() ? 0 : it->second;
    auto pit = pumpPending.find(std::make_tuple(body, plot, part));
    return std::max(0, have - (pit == pumpPending.end() ? 0 : pit->second.units)); // not what is already on its way out
}

int64_t Factory::PumpHeld(uint64_t body, uint32_t plot, int part) {
    std::lock_guard<std::mutex> v(viewMutex);
    const auto key = std::make_tuple(body, plot, part);
    auto it = pumpHeldView.find(key);
    auto pit = pumpPending.find(key);
    return std::max(0, (it == pumpHeldView.end() ? 0 : it->second) + (pit == pumpPending.end() ? 0 : pit->second.held));
}

// (#6371) kind 5: count units out of the outputs, amount the remainder's change, centi 1: found no water.
static void QueuePump(uint64_t body, uint32_t plot, int part, int units, int heldChange, int dry) {
    {
        std::lock_guard<std::mutex> v(viewMutex); // PumpWater won't offer it twice
        PumpQueued& p = pumpPending[std::make_tuple(body, plot, part)];
        p.units += units; p.held += heldChange; ++p.messages;
    }
    std::lock_guard<std::mutex> q(queueMutex);
    ItemMsg msg{ 5, body, plot, part, tables.item("water"), units };
    msg.amount = heldChange; msg.centi = dry;
    itemQueue.push_back(msg);
}

void Factory::PumpDrain(uint64_t body, uint32_t plot, int part, int units, int heldChange) { QueuePump(body, plot, part, units, heldChange, 0); }
void Factory::PumpDry(uint64_t body, uint32_t plot, int part) { QueuePump(body, plot, part, 0, 0, 1); }

int64_t Factory::PumpHeldRemoved() {
    std::lock_guard<std::mutex> v(viewMutex);
    return pumpHeldRemoved;
}

std::string Factory::Workpiece(uint64_t body, uint32_t plot, int part) {
    std::lock_guard<std::mutex> v(viewMutex);
    if (remoteMode) { // (#3913) the piece the host sent for this plot's anvils
        auto it = remoteAnvilsByPlot.find(std::make_pair(body, plot));
        if (it == remoteAnvilsByPlot.end()) return std::string();
        for (const auto& a : it->second) if (a.first == part) return a.second;
        return std::string();
    }
    auto it = anvilView.find(std::make_tuple(body, plot, part));
    return it == anvilView.end() ? std::string() : tables.name(it->second);
}

bool Factory::ForgeGrid(uint64_t body, uint32_t plot, int part, ForgeHeights& out, int* heat) {
    std::lock_guard<std::mutex> v(viewMutex);
    const auto key = std::make_tuple(body, plot, part);
    if (remoteMode) { // (#5123) the host's ForgeState of the watched anvil
        const auto rv = remoteViews.find(key);
        if (rv != remoteViews.end()) for (const auto& s : rv->second.outSlots) if (s.second > 0) return false; // a finished piece waits
        std::lock_guard<std::mutex> l(remoteForgeMutex);
        auto it = remoteForge.find(key);
        if (it == remoteForge.end()) return false;
        out = it->second.state.h;
        if (heat) *heat = it->second.state.heat;
        return true;
    }
    auto it = anvilGridView.find(key);
    if (it == anvilGridView.end()) return false;
    out = it->second.first;
    if (heat) *heat = it->second.second;
    return true;
}

bool Factory::Working(uint64_t body, uint32_t plot, int part) {
    std::lock_guard<std::mutex> v(viewMutex);
    if (remoteMode) return remoteWorking.count(WorkingKey(body, plot, part)) > 0; // (#332)
    return workingView.count(WorkingKey(body, plot, part)) > 0;
}

// ---- (#1735 PR 4) Belts in multiplayer, server side ----
void Factory::WatchBelts(const std::vector<std::pair<uint64_t, uint32_t>>& keys) {
    std::lock_guard<std::mutex> v(viewMutex);
    beltWatch = std::set<std::pair<uint64_t, uint32_t>>(keys.begin(), keys.end());
    for (auto it = beltSnaps.begin(); it != beltSnaps.end();) it = beltWatch.count(it->first) ? std::next(it) : beltSnaps.erase(it);
}
bool Factory::BeltSnapshot(uint64_t body, uint32_t plot, BeltSyncSnapshot& out) {
    std::lock_guard<std::mutex> v(viewMutex);
    auto it = beltSnaps.find({ body, plot });
    if (it == beltSnaps.end() || !it->second) { beltSnaps[{ body, plot }]; return false; } // asked for: the next publish fills it
    out = std::move(*it->second);
    beltSnaps.erase(it);
    return true;
}
bool Factory::BeltSteps(uint64_t body, uint32_t plot, uint32_t epoch, int64_t after, size_t max, std::vector<BeltSyncStep>& out, int64_t& first, uint32_t& sum) {
    std::lock_guard<std::mutex> v(viewMutex);
    auto it = beltRings.find({ body, plot });
    if (it == beltRings.end()) { out.clear(); first = after + 1; return beltWatch.count({ body, plot }) > 0; } // nothing stepped yet
    return it->second.since(epoch, after, max, out, first, sum);
}
std::string Factory::ItemName(int id) { return id >= 0 ? tables.name(id) : std::string(); }

// ---- Multiplayer (#332) ----
void Factory::WatchMany(const std::vector<MachineKey>& keys) {
    std::lock_guard<std::mutex> v(viewMutex);
    watchMany = keys;
    for (auto it = watchManyViews.begin(); it != watchManyViews.end();)
        it = std::find(keys.begin(), keys.end(), it->first) == keys.end() ? watchManyViews.erase(it) : std::next(it);
}
MachineView Factory::Watched(const MachineKey& key) {
    std::lock_guard<std::mutex> v(viewMutex);
    auto it = watchManyViews.find(key);
    return it == watchManyViews.end() ? MachineView{} : it->second;
}
void Factory::SetNearPoints(const std::vector<Vector3>& points) { nearPoints = points; }
void Factory::SetCameraNear(bool counts) { cameraNear = counts; } // (#1302)
std::vector<int> Factory::WorkingParts(uint64_t body, uint32_t plot) {
    std::lock_guard<std::mutex> v(viewMutex);
    auto it = workingByPlot.find({ body, plot });
    return it == workingByPlot.end() ? std::vector<int>{} : it->second;
}
// (#3913) The anvils of a near plot with the piece each shows (part, item name): what the host sends in MachineStates.
std::vector<std::pair<int, std::string>> Factory::AnvilWorkpieces(uint64_t body, uint32_t plot) {
    std::lock_guard<std::mutex> v(viewMutex);
    std::vector<std::pair<int, std::string>> out;
    for (const auto& a : anvilView) if (std::get<0>(a.first) == body && std::get<1>(a.first) == plot) out.push_back({ std::get<2>(a.first), tables.name(a.second) });
    return out;
}
std::vector<int> Factory::StalledParts(uint64_t body, uint32_t plot) {
    std::lock_guard<std::mutex> v(viewMutex);
    if (remoteMode) { auto it = remoteStalledByPlot.find({ body, plot }); return it == remoteStalledByPlot.end() ? std::vector<int>{} : it->second; } // (#3914) the host's list
    auto it = stalledByPlot.find({ body, plot });
    return it == stalledByPlot.end() ? std::vector<int>{} : it->second;
}
std::vector<int> Factory::UnpoweredParts(uint64_t body, uint32_t plot) {
    std::lock_guard<std::mutex> v(viewMutex);
    if (remoteMode) { auto it = remoteUnpoweredByPlot.find({ body, plot }); return it == remoteUnpoweredByPlot.end() ? std::vector<int>{} : it->second; } // (#3914) the host's list
    auto it = unpoweredByPlot.find({ body, plot });
    return it == unpoweredByPlot.end() ? std::vector<int>{} : it->second;
}
float Factory::WorkRate(uint64_t body, uint32_t plot, int part) {
    std::lock_guard<std::mutex> v(viewMutex);
    if (remoteMode) { // (#4211) the host's rate for the plot's working machines
        auto rit = remoteWorkRatesByPlot.find({ body, plot });
        auto wit = remoteWorkingByPlot.find({ body, plot });
        if (rit == remoteWorkRatesByPlot.end() || wit == remoteWorkingByPlot.end()) return 1.0f;
        const auto& w = wit->second;
        for (size_t i = 0; i < w.size() && i < rit->second.size(); ++i) if (w[i] == part) return rit->second[i] / 100.0f;
        return 1.0f; // absent: full speed, as on the server
    }
    auto it = workRateByPart.find(WorkingKey(body, plot, part));
    return it == workRateByPart.end() ? 1.0f : it->second / 100.0f; // (#1356) absent: full speed
}
void Factory::SetRemote(bool remote) {
    std::lock_guard<std::mutex> v(viewMutex);
    remoteMode = remote;
    { std::lock_guard<std::mutex> fl(remoteForgeMutex); remoteForge.clear(); }
    remoteViews.clear(); remoteWorking.clear(); remoteWorkingByPlot.clear(); remoteAnvilsByPlot.clear();
    remoteStalledByPlot.clear(); remoteUnpoweredByPlot.clear(); remoteWorkRatesByPlot.clear();
    remoteSpeedsByPlot.clear();
    watchKey = { 0, 0, -1 }; // (#5680) a new host gets no watch request until the key changes
}
bool Factory::Remote() { return remoteMode; }
void Factory::SetRemoteView(const MachineKey& key, const MachineView& view) {
    std::lock_guard<std::mutex> v(viewMutex);
    remoteViews[key] = view;
}
void Factory::SetRemoteWorking(uint64_t body, uint32_t plot, const std::vector<int>& parts) {
    std::lock_guard<std::mutex> v(viewMutex);
    auto& was = remoteWorkingByPlot[{ body, plot }];
    for (int p : was) remoteWorking.erase(WorkingKey(body, plot, p));
    was = parts;
    for (int p : parts) remoteWorking.insert(WorkingKey(body, plot, p));
}
void Factory::SetRemoteAnvils(uint64_t body, uint32_t plot, const std::vector<std::pair<int, std::string>>& anvils) {
    std::lock_guard<std::mutex> v(viewMutex);
    remoteAnvilsByPlot[{ body, plot }] = anvils; // (#3913) the host's whole list replaces the plot's
}
void Factory::SetRemoteStalled(uint64_t body, uint32_t plot, const std::vector<int>& stalled, const std::vector<int>& unpowered) {
    std::lock_guard<std::mutex> v(viewMutex);
    remoteStalledByPlot[{ body, plot }] = stalled;
    remoteUnpoweredByPlot[{ body, plot }] = unpowered;
} // (#3914) the host's whole lists replace the plot's
void Factory::SetRemoteWorkRates(uint64_t body, uint32_t plot, const std::vector<int>& working, const std::vector<uint8_t>& rates) {
    std::lock_guard<std::mutex> v(viewMutex);
    std::vector<uint8_t> keep;
    for (size_t i = 0; i < rates.size() && i < working.size(); ++i) keep.push_back(rates[i] > 100 ? 100 : rates[i]); // (#4211) a percent 0..100, parallel to working
    remoteWorkRatesByPlot[{ body, plot }] = std::move(keep);
}
void Factory::SetRemoteSpeeds(uint64_t body, uint32_t plot, const std::vector<std::pair<int32_t, int32_t>>& speeds) { // (#1311)
    std::lock_guard<std::mutex> v(viewMutex);
    auto& out = remoteSpeedsByPlot[{ body, plot }]; // the host's whole list replaces the plot's
    out.clear();
    for (const auto& [part, tenths] : speeds) out.push_back({ part, (float)tenths / 10.0f });
}
void (*Factory::CursorSink())(const std::string&, int, float, const std::string&, int64_t) { return cursorSink; }

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1214): sleeping machines and conveyor networks change nothing but the time ----
#include "unit_helpers.h"
#include <future>
#include <numeric>

namespace {
// `groups` generator + 2 macerators + chest groups on one plot (cables and conveyors as perf/factory-scale lays them).
LayoutMsg TestChains(uint32_t plotId, int groups, std::vector<std::array<int, 4>>& parts, std::array<int, 4>* rot = nullptr) {
    LayoutMsg L{};
    L.body = 7; L.plot = plotId; L.version = 1;
    int part = 0;
    auto machine = [&](PartType t, int x, int z) {
        std::vector<Int3> cells;
        for (int dz = 0; dz < 2; ++dz) for (int dy = 0; dy < 2; ++dy) for (int dx = 0; dx < 2; ++dx) cells.push_back({ x + dx, dy, z + dz });
        L.machines.push_back({ part, t }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
        return part++;
    };
    for (int g = 0; g < groups; ++g) {
        const int bx = (g % 5) * 12, bz = (g / 5) * 5;
        const int gen = machine(PartType::Generator, bx, bz), m1 = machine(PartType::Macerator, bx + 3, bz);
        const int m2 = machine(PartType::Macerator, bx + 6, bz), ch = machine(PartType::Chest, bx + 9, bz);
        for (int x = 0; x < 8; ++x) L.cables.push_back({ bx + x, 0, bz - 1 });
        for (int x = 3; x < 11; ++x) L.conveyors.push_back({ bx + x, 0, bz + 2 });
        parts.push_back({ gen, m1, m2, ch });
    }
    if (rot) { // (#1269) three millstones stacked under a hand crank on a vertical shaft: 384 SU on 256, slowed to 66%
        const int up = RotationPlot_OrientFor({ 0, 1, 0 });
        auto add = [&](PartType t, Int3 at, int orient) {
            RotationPartMsg rm;
            const Part pt = RotationPlot_PartAt(t, at, orient);
            RotationPlot_Describe(pt, part, rm);
            L.rotation.push_back(rm);
            if (IsMachine(t)) {
                std::vector<Int3> cells;
                for (const Rotation::Cell& c : rm.geom.cells) cells.push_back({ c.x, c.y, c.z });
                L.machines.push_back({ part, t }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
            }
            return part++;
        };
        const int a = add(PartType::Millstone, { 70, 0, 0 }, 0), b = add(PartType::Millstone, { 70, 2, 0 }, 0), c = add(PartType::Millstone, { 70, 4, 0 }, 0);
        add(PartType::Shaft, { 70, 6, 0 }, up);
        *rot = { add(PartType::HandCrank, { 70, 7, 0 }, up), a, b, c };
    }
    return L;
}

struct ChainsRun { uint64_t hash = 0; long long made = 0; int asleepMachines = 0, asleepNets = 0, sandInLateChest = 0, gravelMilled = 0; };

// 60 groups on six plots for 2400 ticks (2 min): every third group starved (coal, no stone: idle macerators), every
// seventh without coal (unpowered); at tick 600 a starved group gets stone (it must wake and work). `sleep` on or off;
// the plots ticked by TickPlots on `workers` threads (#997: the parallel tick must give the same result).
ChainsRun RunChains(bool sleep, int workers = 1) {
    LoadRecipes();
    const bool was = sleepOn;
    const int minWas = parallelMinMachines;
    sleepOn = sleep;
    parallelMinMachines = 0; // (these plots are small: split them anyway)
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    constexpr int kPlots = 6;
    std::vector<std::vector<std::array<int, 4>>> parts(kPlots);
    std::vector<std::array<int, 4>> rot(kPlots); // (#1269) crank, 3 millstones per plot
    for (int p = 0; p < kPlots; ++p) ApplyLayout(TestChains(1 + p, 10, parts[p], &rot[p]));
    std::vector<PlotSim*> all;
    for (int p = 0; p < kPlots; ++p) all.push_back(FindPlot(7, 1 + p));
    PlotSim* a = all[0];
    const std::vector<std::array<int, 4>>& partsA = parts[0];
    auto feed = [](PlotSim& ps, const std::vector<std::array<int, 4>>& parts) {
        for (size_t g = 0; g < parts.size(); ++g) {
            int buckets = 0;
            Machine& gen = ps.machines[ps.byPart.at(parts[g][0])];
            if (g % 7 != 6) InsertInto(gen, tables.item("coal"), 16, false, buckets);
            if (g % 3 == 2) continue; // starved
            InsertInto(ps.machines[ps.byPart.at(parts[g][1])], tables.item("stone"), 24, false, buckets);
            InsertInto(ps.machines[ps.byPart.at(parts[g][2])], tables.item("stone"), 24, false, buckets);
        }
    };
    for (int p = 0; p < kPlots; ++p) feed(*all[p], parts[p]);
    for (int p = 0; p < kPlots; ++p) // (#1269) stone for the millstones (the third only on even plots: two or three loads)
        for (int k = 1; k <= 3; ++k) { int buckets = 0; if (k < 3 || p % 2 == 0) InsertInto(all[p]->machines[all[p]->byPart.at(rot[p][k])], tables.item("stone"), 24, false, buckets); }
    ChainsRun r;
    long long made = 0; int active = 0;
    std::vector<PlotJob> jobs;
    for (int t = 0; t < 2400; ++t) {
        if (t == 600) { // a player puts stone into a starved group's macerator (Insert: the command wakes it)
            Machine& m = a->machines[a->byPart.at(partsA[2][1])];
            m.dirty = true;
            int buckets = 0;
            InsertInto(m, tables.item("stone"), 8, false, buckets);
        }
        for (int p = 0; p < kPlots; ++p) if ((t / 150 + p) % 3 != 0) all[p]->rot.Hold(rot[p][0]); // (#1269) cranked on and off
        jobs.clear();
        for (PlotSim* ps : all) jobs.push_back({ ps, 1 });
        TickPlots(jobs, workers, made, active);
    }
    for (int p = 0; p < kPlots; ++p)
        for (int k = 1; k <= 3; ++k) r.gravelMilled += CountItems(all[p]->machines[all[p]->byPart.at(rot[p][k])].out, kSlots, tables.item("gravel"));
    for (const PlotSim* ps : all) r.hash = r.hash * 31 + StateHash(*ps);
    r.made = made;
    for (const PlotSim* ps : all) {
        for (const Machine& m : ps->machines) r.asleepMachines += m.asleep;
        for (const Net& n : ps->itemNets) r.asleepNets += n.asleep;
    }
    const Machine& lateChest = a->machines[a->byPart.at(partsA[2][3])];
    r.sandInLateChest = CountItems(lateChest.in.data(), kChestSlots, tables.item("sand"));
    sleepOn = was;
    parallelMinMachines = minWas;
    workerPool.stopAll();
    plots.clear(); plotIndexDirty = true;
    return r;
}
} // namespace

// (#997, user decision) the determinism gate for parallel plots: 1, 2 and 4 workers give the same factory, bit for bit
// (#1015: the issue's 1/2/N).
TEST(Factory, PlotsTickedOnFourWorkersMatchOneWorker) {
    const ChainsRun one = RunChains(true, 1), two = RunChains(true, 2), four = RunChains(true, 4);
    EXPECT_GT(one.made, 0);
    EXPECT_EQ(four.made, one.made);
    EXPECT_EQ(two.made, one.made);
    EXPECT_EQ(four.hash, one.hash) << "every machine and network the same whatever the worker count";
    EXPECT_EQ(two.hash, one.hash) << "every machine and network the same whatever the worker count";
    EXPECT_GT(one.gravelMilled, 0) << "(#1269) the cranked millstones ground stone, slowed";
    EXPECT_EQ(four.gravelMilled, one.gravelMilled) << "rotation is per plot: the same on any worker";
}

// (#5016) A powered EU machine restarts its next craft in the same tick the power pass runs: a finished craft
// clears the recipe, so picking the next one only in the machine pass leaves one NoPower tick per restart.
TEST(Factory, ARestartedCraftIsPoweredOnTheNextTick) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    std::vector<std::array<int, 4>> parts;
    ApplyLayout(TestChains(95, 1, parts));
    PlotSim& ps = *FindPlot(7, 95);
    Machine& gen = ps.machines[ps.byPart.at(parts[0][0])];
    Machine& m = ps.machines[ps.byPart.at(parts[0][1])];
    int ri = -1;
    for (size_t i = 0; i < tables.recipes.size(); ++i) {
        const auto& r = tables.recipes[i];
        if (r.machine == PartType::Macerator && !r.in.empty() && r.in[0].item == tables.item("stone")) { ri = (int)i; break; }
    }
    ASSERT_GE(ri, 0) << "the macerator's stone recipe";
    const int ticks = TicksOf(m, tables.recipes[ri]);
    int buckets = 0;
    InsertInto(gen, tables.item("coal"), 64, true, buckets);
    InsertInto(m, tables.item("stone"), 3, false, buckets);
    long long made = 0; int active = 0;
    for (int t = 0; t < 3 * ticks; ++t) {
        TickPlot(ps, 1, made, active);
        if (t > 0) EXPECT_EQ(m.status, MachineStatus::Working) << "tick " << t << ": a restarted craft is powered at once";
    }
    EXPECT_EQ(m.crafts[ri], 3) << "three crafts in 3 x TicksOf ticks, no restart tick lost";
    EXPECT_EQ(CountItems(m.in.data(), kSlots, tables.item("stone")), 0);
}

namespace {
// (#4874) The per-tick view publication before it was split into a scan (no lock) and an apply (under the lock): the old
// single locked pass over every near plot's machines, kept here as the oracle for the published maps.
struct OldViews {
    std::unordered_set<uint64_t> workingView;
    std::map<std::pair<uint64_t, uint32_t>, std::vector<int>> workingByPlot, stalledByPlot, unpoweredByPlot;
    std::map<std::tuple<uint64_t, uint32_t, int>, std::vector<std::pair<int, int>>> chestView;
    std::map<std::tuple<uint64_t, uint32_t, int>, int> anvilView, tankView, pumpView;
    std::vector<PlotSim::Published> pubs;
};
void OldPublish(OldViews& o, bool rebuild) {
    o.pubs.resize(plots.size());
    o.tankView.clear(); o.pumpView.clear();
    for (const PlotSim& ps : plots)
        for (const Machine& m : ps.machines) {
            if (Def(m.type).waterPerTick > 0 || m.hatch == kHatchFluidIn) o.tankView[std::make_tuple(ps.body, ps.plot, m.part)] = WaterTankOf(m) - m.water;
            else if (m.type == PartType::WaterPump || m.type == PartType::RotaryPump) { int w = 0; for (int i = 0; i < kSlots; ++i) if (m.out[i].count > 0) w += m.out[i].count; o.pumpView[std::make_tuple(ps.body, ps.plot, m.part)] = w; }
        }
    if (rebuild) {
        o.workingView.clear(); o.workingByPlot.clear(); o.chestView.clear(); o.stalledByPlot.clear(); o.unpoweredByPlot.clear(); o.anvilView.clear();
        for (auto& p : o.pubs) p = PlotSim::Published{};
    }
    for (size_t pi = 0; pi < plots.size(); ++pi) {
        PlotSim& ps = plots[pi];
        PlotSim::Published& pub = o.pubs[pi];
        auto unpublishWorking = [&] { for (int part : pub.working) o.workingView.erase(WorkingKey(ps.body, ps.plot, part)); o.workingByPlot.erase({ ps.body, ps.plot }); pub.working.clear();
                                      o.stalledByPlot.erase({ ps.body, ps.plot }); pub.stalled.clear(); o.unpoweredByPlot.erase({ ps.body, ps.plot }); pub.unpowered.clear(); };
        auto unpublishChests = [&] { for (int part : pub.chests) o.chestView.erase(std::make_tuple(ps.body, ps.plot, part)); pub.chests.clear(); };
        auto unpublishAnvils = [&] { for (const auto& a : pub.anvils) o.anvilView.erase(std::make_tuple(ps.body, ps.plot, a.first)); pub.anvils.clear(); };
        if (!ps.nearPlayer) {
            if (pub.near) { unpublishWorking(); unpublishChests(); unpublishAnvils(); pub.near = false; }
            continue;
        }
        std::vector<int> working, chests, stalled, unpowered;
        std::vector<std::pair<int, int>> anvils;
        uint64_t h = 1469598103934665603ull;
        auto mix = [&h](uint64_t v) { h = (h ^ v) * 1099511628211ull; };
        for (const Machine& m : ps.machines) {
            if (m.status == MachineStatus::Working) working.push_back(m.part);
            else if (m.status != MachineStatus::Idle && m.status != MachineStatus::NoLoad) { stalled.push_back(m.part); if (m.status == MachineStatus::NoPower) unpowered.push_back(m.part); }
            if (m.type == PartType::Anvil) { const int item = AnvilPiece(m); if (item >= 0) anvils.push_back({ m.part, item }); }
            if (m.type != PartType::Chest) continue;
            chests.push_back(m.part);
            mix((uint64_t)m.part);
            for (int i = 0; i < kChestSlots; ++i) if (m.in[i].count > 0) mix(((uint64_t)(uint32_t)m.in[i].item << 32) ^ (uint64_t)(uint32_t)(m.in[i].count * 64 + i));
        }
        if (!pub.near || working != pub.working) {
            unpublishWorking();
            for (int part : working) o.workingView.insert(WorkingKey(ps.body, ps.plot, part));
            if (!working.empty()) o.workingByPlot[{ ps.body, ps.plot }] = working;
            pub.working = working;
        }
        if (!pub.near || stalled != pub.stalled) { if (stalled.empty()) o.stalledByPlot.erase({ ps.body, ps.plot }); else o.stalledByPlot[{ ps.body, ps.plot }] = stalled; pub.stalled = stalled; }
        if (!pub.near || unpowered != pub.unpowered) { if (unpowered.empty()) o.unpoweredByPlot.erase({ ps.body, ps.plot }); else o.unpoweredByPlot[{ ps.body, ps.plot }] = unpowered; pub.unpowered = unpowered; }
        if (!pub.near || h != pub.chestHash || chests != pub.chests) {
            unpublishChests();
            for (const Machine& m : ps.machines) {
                if (m.type != PartType::Chest) continue;
                auto& v = o.chestView[std::make_tuple(ps.body, ps.plot, m.part)];
                for (int i = 0; i < kChestSlots; ++i) if (m.in[i].count > 0 && Plain(m.in[i])) v.push_back({ m.in[i].item, m.in[i].count });
            }
            pub.chests = chests; pub.chestHash = h;
        }
        if (!pub.near || anvils != pub.anvils) { unpublishAnvils(); for (const auto& a : anvils) o.anvilView[std::make_tuple(ps.body, ps.plot, a.first)] = a.second; pub.anvils = anvils; }
        pub.near = true;
    }
}
// What workRateByPart holds on the near plots: the percent of every working EU machine on a short share, found afresh.
std::map<uint64_t, int> RatesNow() {
    std::map<uint64_t, int> r;
    for (const PlotSim& ps : plots) {
        if (!ps.nearPlayer) continue;
        for (const Machine& m : ps.machines) {
            if (m.status != MachineStatus::Working || PowerOf(m) != Power::Eu) continue;
            const int need = JobEu(m);
            if (need <= 0) continue;
            const int rate = std::min(100, (int)((long long)m.received * 100 / need));
            if (rate < 100) r[WorkingKey(ps.body, ps.plot, m.part)] = rate;
        }
    }
    return r;
}
} // namespace

// (#4874) The scan (no lock) plus the apply (under the lock) publish exactly what the old single locked pass did, tick for
// tick: working, stalled, unpowered, chests, anvils, tanks, pumps and the slowed machines' rates, through a plot leaving
// "near", coming back, and a full rebuild; and the scan itself leaves every published map alone.
TEST(Factory, SplitViewPublicationMatchesTheOldSingleLockedPass) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    workingView.clear(); workingByPlot.clear(); chestView.clear(); stalledByPlot.clear(); unpoweredByPlot.clear(); anvilView.clear(); workRateByPart.clear(); tankView.clear(); pumpView.clear();
    constexpr int kPlots = 3;
    std::vector<std::vector<std::array<int, 4>>> parts(kPlots);
    std::vector<std::array<int, 3>> extra(kPlots); // an anvil, a boiler and a pump on each plot, off the chains
    for (int p = 0; p < kPlots; ++p) {
        LayoutMsg L = TestChains(1 + p, 10, parts[p]);
        int part = 1000;
        auto machine = [&](PartType t, int x) {
            std::vector<Int3> cells;
            for (int dz = 0; dz < 2; ++dz) for (int dy = 0; dy < 2; ++dy) for (int dx = 0; dx < 2; ++dx) cells.push_back({ x + dx, dy, 30 + dz });
            L.machines.push_back({ part, t }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
            return part++;
        };
        extra[p] = { machine(PartType::Anvil, 0), machine(PartType::Boiler, 3), machine(PartType::WaterPump, 6) };
        ApplyLayout(L);
    }
    std::vector<PlotSim*> all;
    for (int p = 0; p < kPlots; ++p) all.push_back(FindPlot(7, 1 + p));
    for (int p = 0; p < kPlots; ++p) { // a workpiece on the anvil, a few litres in the boiler, water in the pump's output
        int buckets = 0;
        InsertInto(all[p]->machines[all[p]->byPart.at(extra[p][0])], tables.item("stone"), 1, false, buckets);
        all[p]->machines[all[p]->byPart.at(extra[p][1])].water = 5 + p;
        all[p]->machines[all[p]->byPart.at(extra[p][2])].out[0].item = tables.item("water");
        all[p]->machines[all[p]->byPart.at(extra[p][2])].out[0].count = 3 + p;
    }
    for (int p = 0; p < kPlots; ++p)
        for (size_t g = 0; g < parts[p].size(); ++g) {
            int buckets = 0;
            if (g % 7 != 6) InsertInto(all[p]->machines[all[p]->byPart.at(parts[p][g][0])], tables.item("coal"), 16, false, buckets);
            if (g % 3 == 2) continue;
            InsertInto(all[p]->machines[all[p]->byPart.at(parts[p][g][1])], tables.item("stone"), 24, false, buckets);
            InsertInto(all[p]->machines[all[p]->byPart.at(parts[p][g][2])], tables.item("stone"), 24, false, buckets);
        }
    all[2]->nearPlayer = false;
    OldViews old;
    MachineViewScan scan;
    std::vector<PlotJob> jobs;
    long long made = 0; int active = 0;
    int sawWorking = 0, sawStalled = 0, sawUnpowered = 0, sawChest = 0, sawRated = 0, sawRateChange = 0, sawAnvil = 0, sawTank = 0, sawPump = 0;
    size_t lastRates = 0;
    for (int t = 0; t < 400; ++t) {
        jobs.clear();
        for (PlotSim* ps : all) jobs.push_back({ ps, 1 });
        TickPlots(jobs, 1, made, active);
        if (t == 120) all[2]->nearPlayer = true;      // comes near: published from scratch
        if (t == 200) all[0]->nearPlayer = false;     // leaves: everything it published goes
        if (t == 260) all[0]->nearPlayer = true;
        if (t >= 30 && t % 3 == 0) // a short EU share on a working machine on the near plots, for some ticks
            for (PlotSim* ps : all) for (Machine& m : ps->machines) if (m.status == MachineStatus::Working && PowerOf(m) == Power::Eu && JobEu(m) > 0) m.received = JobEu(m) * (t % 2 ? 40 : 75) / 100;
        const bool rebuild = t == 300;
        const auto beforeWorking = workingView; const auto beforeRates = workRateByPart; const auto beforeChests = chestView;
        ScanMachineViews(scan);
        EXPECT_EQ(workingView, beforeWorking) << "the scan publishes nothing";
        EXPECT_EQ(workRateByPart, beforeRates);
        EXPECT_EQ(chestView, beforeChests);
        ApplyMachineViews(scan, rebuild);
        OldPublish(old, rebuild);
        EXPECT_EQ(workingView, old.workingView) << "tick " << t;
        EXPECT_EQ(workingByPlot, old.workingByPlot) << "tick " << t;
        EXPECT_EQ(stalledByPlot, old.stalledByPlot) << "tick " << t;
        EXPECT_EQ(unpoweredByPlot, old.unpoweredByPlot) << "tick " << t;
        EXPECT_EQ(chestView, old.chestView) << "tick " << t;
        EXPECT_EQ(anvilView, old.anvilView) << "tick " << t;
        EXPECT_EQ(tankView, old.tankView) << "tick " << t;
        EXPECT_EQ(pumpView, old.pumpView) << "tick " << t;
        EXPECT_EQ(workRateByPart, RatesNow()) << "tick " << t;
        sawWorking += !workingView.empty(); sawStalled += !stalledByPlot.empty(); sawUnpowered += !unpoweredByPlot.empty(); sawChest += !chestView.empty();
        sawAnvil += !anvilView.empty(); sawTank += !tankView.empty(); sawPump += !pumpView.empty();
        sawRated += !workRateByPart.empty(); sawRateChange += workRateByPart.size() != lastRates; lastRates = workRateByPart.size();
    }
    EXPECT_GT(sawWorking, 100); EXPECT_GT(sawStalled, 100); EXPECT_GT(sawUnpowered, 0); EXPECT_GT(sawChest, 100);
    EXPECT_GT(sawAnvil, 100) << "anvil workpieces were published"; EXPECT_GT(sawTank, 100) << "boiler tanks were published"; EXPECT_GT(sawPump, 100) << "pumps were published";
    EXPECT_GT(sawRated, 10) << "slowed machines were published"; EXPECT_GT(sawRateChange, 3) << "and withdrawn again";
    workerPool.stopAll();
    plots.clear(); plotIndexDirty = true;
    workingView.clear(); workingByPlot.clear(); chestView.clear(); stalledByPlot.clear(); unpoweredByPlot.clear(); anvilView.clear(); workRateByPart.clear(); tankView.clear(); pumpView.clear();
}

TEST(Factory, SleepingMachinesAndNetworksChangeNothingButTheTime) {
    const ChainsRun awake = RunChains(false), sleeping = RunChains(true);
    EXPECT_GT(awake.made, 0) << "the chains work";
    EXPECT_EQ(sleeping.made, awake.made);
    EXPECT_EQ(sleeping.hash, awake.hash) << "every machine's slots, recipe, progress, fuel and status, and every network's credit and round-robin, are the same";
    EXPECT_GT(sleeping.asleepMachines, 0) << "the starved macerators sleep";
    EXPECT_GT(sleeping.asleepNets, 0) << "their conveyor networks sleep";
    EXPECT_GT(sleeping.sandInLateChest, 0) << "the starved group woke when stone came and its sand reached its chest";
}

TEST(Factory, ASentLedgerResendsOnNewVersionAndFormedChange) {
    SentLedger l;
    const uint64_t big = 0xFEDCBA9876543210ull; // an id whose decimal string exceeds the SSO
    EXPECT_TRUE(l.NeedsSend(big, 1, 5, 11));        // a plot not yet sent
    l.Record(big, 1, 5, 11);
    EXPECT_FALSE(l.NeedsSend(big, 1, 5, 11));       // unchanged: no resend
    EXPECT_TRUE(l.NeedsSend(big, 1, 6, 11));        // version moved
    EXPECT_TRUE(l.NeedsSend(big, 1, 5, 12));        // formed list moved
    EXPECT_TRUE(l.NeedsSend(big, 2, 5, 11));        // another plot of the body
    EXPECT_TRUE(l.NeedsSend(big + 1, 1, 5, 11));    // the same plot id on another body
    l.Record(big, 2, 5, 11);
    EXPECT_FALSE(l.NeedsSend(big, 1, 5, 11));       // adding a plot leaves the others alone
    EXPECT_FALSE(l.NeedsSend(big, 2, 5, 11));
    l.clear();                                       // clear() empties the ledger: every plot resends
    EXPECT_TRUE(l.NeedsSend(big, 1, 5, 11));
    EXPECT_TRUE(l.NeedsSend(big, 2, 5, 11));
    for (uint32_t p = 1; p <= 100; ++p) l.Record(big, p, 1, 7);
    for (uint32_t p = 1; p <= 100; ++p) EXPECT_FALSE(l.NeedsSend(big, p, 1, 7));
}

// (#4870) A part edit that leaves the factory as it was (a wall, a window: the plot's version moves) must not re-apply the layout:
// no machine wakes, no network is rebuilt, and the factory ends exactly as if the edit never came. A real change still applies.
TEST(Factory, ALayoutRepeatedByANonFactoryEditWakesAndRebuildsNothing) {
    LoadRecipes();
    const bool was = sleepOn;
    sleepOn = true;
    struct Out { uint64_t hash = 0; long long made = 0; int asleepAfterEdit = 0, asleepBeforeEdit = 0; long noOps = 0, applies = 0; const void* netsData = nullptr, *netsAfter = nullptr; };
    auto run = [&](bool edits) {
        plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); pendingMoved.clear(); depositLeft.clear(); refunds.clear();
        std::vector<std::array<int, 4>> parts;
        LayoutMsg L = TestChains(1, 10, parts);
        ApplyLayout(L);
        PlotSim& ps = *FindPlot(7, 1);
        for (size_t g = 0; g < parts.size(); ++g) { // groups 2, 5, 8 starved: their macerators sleep
            int buckets = 0;
            InsertInto(ps.machines[ps.byPart.at(parts[g][0])], tables.item("coal"), 16, false, buckets);
            if (g % 3 == 2) continue;
            InsertInto(ps.machines[ps.byPart.at(parts[g][1])], tables.item("stone"), 24, false, buckets);
            InsertInto(ps.machines[ps.byPart.at(parts[g][2])], tables.item("stone"), 24, false, buckets);
        }
        Out o;
        const long noOps0 = Factory_LayoutStats().layoutNoOps, applies0 = Factory_LayoutStats().layoutApplies;
        long long made = 0; int active = 0;
        std::vector<PlotJob> jobs{ { &ps, 1 } };
        for (int t = 0; t < 600; ++t) {
            if (edits && t >= 300 && t % 50 == 0) { // fifty walls: the version moves, the layout is the same
                for (const Machine& m : ps.machines) o.asleepBeforeEdit += m.asleep;
                const void* nets = ps.itemNets.data();
                LayoutMsg again = L; again.version = 2 + t;
                ApplyLayout(again);
                for (const Machine& m : ps.machines) o.asleepAfterEdit += m.asleep;
                o.netsData = nets; o.netsAfter = ps.itemNets.data();
                EXPECT_EQ(ps.version, again.version);
            }
            TickPlots(jobs, 1, made, active);
        }
        o.hash = StateHash(ps); o.made = made;
        o.noOps = Factory_LayoutStats().layoutNoOps - noOps0; o.applies = Factory_LayoutStats().layoutApplies - applies0;
        if (edits) { // a real change (one more cable cell) applies in full and wakes everything
            LayoutMsg changed = L; changed.version = 9999; changed.cables.push_back({ 0, 0, 40 });
            ApplyLayout(changed);
            EXPECT_EQ(Factory_LayoutStats().layoutApplies - applies0, 1) << "a changed layout is applied";
            for (const Machine& m : ps.machines) EXPECT_FALSE(m.asleep) << "and wakes every machine";
        }
        return o;
    };
    const Out plain = run(false), edited = run(true);
    sleepOn = was;
    EXPECT_GT(plain.made, 0);
    EXPECT_EQ(plain.noOps, 0);
    EXPECT_EQ(edited.noOps, 6) << "six repeats of the layout (ticks 300, 350 ... 550), none of them re-applied";
    EXPECT_EQ(edited.applies, 0) << "no machine copy, no network rebuild";
    EXPECT_GT(edited.asleepBeforeEdit, 0) << "the starved macerators were asleep";
    EXPECT_EQ(edited.asleepAfterEdit, edited.asleepBeforeEdit) << "and stay asleep through the edits";
    EXPECT_EQ(edited.netsAfter, edited.netsData) << "the item networks were not rebuilt";
    EXPECT_EQ(edited.made, plain.made) << "the same output as the factory that never saw an edit";
    EXPECT_EQ(edited.hash, plain.hash) << "every machine and network ends the same";
    workerPool.stopAll();
    plots.clear(); plotIndexDirty = true;
}

// (#5439) A large one-plot factory: the first solve after a layout hands each cable network's own edges to the max-flow,
// not the whole plot's once per network. Work counted, not timed (a loaded CI server).
TEST(Factory, ALargePlotSolvesEachCableNetworkOnItsOwnEdges) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); pendingMoved.clear(); depositLeft.clear(); refunds.clear();
    std::vector<std::array<int, 4>> parts;
    ApplyLayout(TestChains(1, 200, parts));
    PlotSim& ps = *FindPlot(7, 1);
    for (const auto& g : parts) {
        int buckets = 0;
        InsertInto(ps.machines[ps.byPart.at(g[0])], tables.item("coal"), 16, false, buckets);
        InsertInto(ps.machines[ps.byPart.at(g[1])], tables.item("stone"), 24, false, buckets);
        InsertInto(ps.machines[ps.byPart.at(g[2])], tables.item("stone"), 24, false, buckets);
    }
    ASSERT_GE(ps.powerNets.size(), 200u);
    long long made = 0; int active = 0;
    std::vector<PlotJob> jobs{ { &ps, 1 } };
    const int64_t before = Conduit_FlowWork();
    TickPlots(jobs, 1, made, active);
    const int64_t work = Conduit_FlowWork() - before;
    EXPECT_GT(work, 0) << "the cables were solved";
    EXPECT_LE(work, 11 * (int64_t)ps.powerGraph.edges.size()) << "at most 11 solves (a shortfall's halving) of each network's own edges";
    workerPool.stopAll();
    plots.clear(); plotIndexDirty = true;
}

// (#5439) Cable networks kept from the last layout: after random cable and machine edits (merges and splits among them)
// the plot equals its twin that rebuilds every network's graph, and each network's part of the graph is what one graph of
// the whole plot's cables holds.
// (#4876) By hand with an -O3 build (--gtest_also_run_disabled_tests): the --test-factory 4000 scene (1000 groups of
// generator, two furnaces, chest, a cable and a conveyor) on one plot, then 40 edits, each one machine removed or put back.
TEST(Factory, DISABLED_MachineEditCost4000) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); pendingMoved.clear(); depositLeft.clear(); refunds.clear();
    std::vector<bool> gone(4000, false);
    auto layout = [&](uint32_t version) {
        LayoutMsg L{};
        L.body = 7; L.plot = 1; L.version = version;
        for (int g = 0; g < 1000; ++g) {
            const int bx = (g % 32) * 12, bz = (g / 32) * 5;
            for (int k = 0; k < 4; ++k) {
                if (gone[g * 4 + k]) continue;
                std::vector<Int3> cells;
                for (int dz = 0; dz < 2; ++dz) for (int dy = 0; dy < 2; ++dy) for (int dx = 0; dx < 2; ++dx) cells.push_back({ bx + k * 3 + dx, dy, bz + dz });
                L.machines.push_back({ g * 4 + k, k == 0 ? PartType::Generator : k == 3 ? PartType::Chest : PartType::Furnace });
                L.machineCells.push_back(cells); L.machineVariant.push_back("");
            }
            for (int x = 0; x < 8; ++x) L.cables.push_back({ bx + x, 0, bz - 1 });
            for (int x = 3; x < 11; ++x) L.conveyors.push_back({ bx + x, 0, bz + 2 });
        }
        return L;
    };
    const bool was = timersOn;
    timersOn = true;
    constexpr int kEdits = 40;
    // "before": the networks flooded from nothing, plus the two port lists BuildBelts and BuildTubes made on a plot with no lines.
    for (const bool before : { true, false }) {
        plots.clear(); plotIndexDirty = true; refunds.clear();
        gone.assign(gone.size(), false);
        netsAlwaysFull = before;
        ApplyLayout(layout(1));
        std::array<float, kApPhases> sum{}, worst{};
        float total = 0, worstTotal = 0, portsMs = 0;
        const long patched = Factory_LayoutStats().netsPatched;
        for (int e = 0; e < kEdits; ++e) {
            const int part = ((e / 2) * 197 % 1000) * 4 + (e / 2) % 4;
            gone[part] = e % 2 == 0;
            const LayoutMsg L = layout(2 + e);
            float ms = 0, two = 0;
            Lap whole;
            ApplyLayout(L);
            if (before) for (int k = 0; k < 2; ++k) EXPECT_FALSE(ItemPortsOf(*FindPlot(7, 1)).empty());
            whole(ms);
            total += ms; worstTotal = std::max(worstTotal, ms);
            for (int i = 0; i < kApPhases; ++i) { sum[i] += applyMs[i]; worst[i] = std::max(worst[i], applyMs[i]); two += applyMs[i]; }
            portsMs += before ? ms - two : 0;
        }
        EXPECT_EQ(Factory_LayoutStats().netsPatched - patched, before ? 0 : kEdits);
        printf("edit cost %s, 4000 machines, %d edits: ApplyLayout mean %.2f ms, worst %.2f ms\n", before ? "BEFORE" : "AFTER", kEdits, total / kEdits, worstTotal);
        for (int i = 0; i < kApPhases; ++i) printf("  %-9s mean %8.2f ms, worst %8.2f ms\n", kApplyNames[i], sum[i] / kEdits, worst[i]);
        if (before) printf("  %-9s mean %8.2f ms\n", "noports", portsMs / kEdits);
    }
    netsAlwaysFull = false;
    timersOn = was;
    plots.clear(); plotIndexDirty = true; refunds.clear();
}

// (#4876) PatchNets against BuildNets: two plots get the same random edits, one of them always rebuilt in full. Machines of
// every kind that BuildNets looks at come, go and turn; a shaft goes from the middle of a line; conveyor and cable cells
// split and join networks; now and then a sealed cache (which PatchNets leaves to BuildNets). Every 40 steps a machine is put
// on another's cell (PatchNets gives up part way), moved off it, and removed (patched again).
TEST(Factory, PatchedNetworksEqualAFullRebuild) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); pendingMoved.clear(); depositLeft.clear(); refunds.clear();
    uint32_t rng = 4876;
    auto next = [&](int n) { rng ^= rng << 13; rng ^= rng >> 17; rng ^= rng << 5; return (int)(rng % (uint32_t)n); };
    constexpr int kSlotsX = 8, kSlots4 = kSlotsX * 3, kW = 20, kD = 13;
    const PartType kinds[] = { PartType::Generator, PartType::Macerator, PartType::Chest, PartType::Boiler, PartType::SteamEngine,
                               PartType::Bellows, PartType::Bloomery, PartType::Battery, PartType::SteamTurbine, PartType::Alternator, PartType::RuinCache };
    struct Slot { bool present = false; int part = 0, turn = 0; PartType type = PartType::Chest; };
    std::array<Slot, kSlots4> slots{};
    int nextPart = 10;
    // slots pair up side by side (a boiler by its engine), with a free column between pairs and two free rows between rows
    auto slotX = [](int s) { return (s % kSlotsX) * 2 + (s % kSlotsX) / 2; };
    auto slotZ = [](int s) { return (s / kSlotsX) * 4 + 1; };
    auto place = [&](int s) {
        Slot& sl = slots[s];
        sl.present = true; sl.part = next(3) == 0 && sl.part ? sl.part : nextPart++; sl.turn = next(3);
        sl.type = kinds[next(next(12) == 0 ? 11 : 10)];
    };
    for (int s = 0; s < kSlots4; ++s) if (next(4) != 0) place(s);
    std::set<std::pair<int, int>> cable, conveyor;
    for (int i = 0; i < 60; ++i) { cable.insert({ next(kW), next(3) * 4 }); conveyor.insert({ next(kW), next(3) * 4 + 3 }); }
    bool shaft = true;
    std::vector<Int3> extra; // (empty: none) a chest that is put on another machine's cell
    const int up = RotationPlot_OrientFor({ 0, 1, 0 });
    auto layout = [&](uint32_t plot, uint32_t version) {
        LayoutMsg L{};
        L.body = 7; L.plot = plot; L.version = version;
        for (int s = 0; s < kSlots4; ++s) {
            const Slot& sl = slots[s];
            if (!sl.present) continue;
            std::vector<Int3> cells; // turn 0: 2x2x2; 1 and 2: one cell thin along x or z
            for (int dz = 0; dz < (sl.turn == 2 ? 1 : 2); ++dz) for (int dy = 0; dy < 2; ++dy) for (int dx = 0; dx < (sl.turn == 1 ? 1 : 2); ++dx)
                cells.push_back({ slotX(s) + dx, dy, slotZ(s) + dz });
            L.machines.push_back({ sl.part, sl.type }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
        }
        if (!extra.empty()) { L.machines.push_back({ 100000, PartType::Chest }); L.machineCells.push_back(extra); L.machineVariant.push_back(""); }
        auto add = [&](int part, PartType t, Int3 at, int orient) { // the crank, a shaft and a millstone under it (#1269)
            RotationPartMsg rm;
            const Part pt = RotationPlot_PartAt(t, at, orient);
            RotationPlot_Describe(pt, part, rm);
            L.rotation.push_back(rm);
            if (!IsMachine(t)) return;
            std::vector<Int3> cells;
            for (const Rotation::Cell& c : rm.geom.cells) cells.push_back({ c.x, c.y, c.z });
            L.machines.push_back({ part, t }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
        };
        add(1, PartType::Millstone, { 40, 0, 0 }, 0);
        if (shaft) add(2, PartType::Shaft, { 40, 2, 0 }, up);
        add(3, PartType::HandCrank, { 40, 3, 0 }, up);
        for (const auto& [x, z] : cable) L.cables.push_back({ x, 0, z });
        for (const auto& [x, z] : conveyor) L.conveyors.push_back({ x, 0, z });
        return L;
    };
    auto machinesOf = [](const std::vector<Net>& nets) { std::vector<std::vector<int>> out; for (const Net& n : nets) out.push_back(n.machines); return out; };
    ApplyLayout(layout(1, 1));
    netsAlwaysFull = true; ApplyLayout(layout(2, 1)); netsAlwaysFull = false;
    const long patched0 = Factory_LayoutStats().netsPatched;
    long long items = 0, powered = 0, fed = 0, nodes = 0, piped = 0;
    int gaveUp = 0, resumed = 0;
    bool overlapGaveUp = false;
    for (int step = 0; step < 600; ++step) {
        const int overlap = step % 40 - 20; // 0: onto a cell, 1: off it, 2: gone; no other line or shaft edit then
        const int what = overlap >= 0 && overlap <= 2 ? -1 : next(20);
        if (overlap == 0) {
            int s = next(kSlots4);
            while (!slots[s].present) s = (s + 1) % kSlots4;
            int other = (s + 1) % kSlots4;
            while (!slots[other].present) other = (other + 1) % kSlots4;
            if (other != s) slots[other].present = false; // one gone in the same edit
            extra = { { slotX(s), 2, slotZ(s) }, { slotX(s), 0, slotZ(s) } }; // a free cell first, then the shared one
        }
        else if (overlap == 1) extra = { { 4, 0, extra[1].z } }; // the free column between pairs
        else if (overlap == 2) extra.clear();
        else if (what < 2) { auto& line = what ? cable : conveyor; const std::pair<int, int> c{ next(kW), next(3) * 4 + (what ? 0 : 3) }; if (!line.erase(c)) line.insert(c); }
        else if (what == 2) { auto& line = next(2) ? cable : conveyor; const std::pair<int, int> c{ slotX(next(kSlotsX)) + next(2), next(kD) }; if (!line.erase(c)) line.insert(c); } // across the rows
        else if (what == 3) shaft = !shaft;
        else {
            const int s = next(kSlots4);
            if (!slots[s].present) place(s);
            else if (next(3) == 0) slots[s].turn = (slots[s].turn + 1) % 3;
            else slots[s].present = false;
        }
        const bool patchable = FindPlot(7, 1)->netsPatchable;
        const long before = Factory_LayoutStats().netsPatched;
        ApplyLayout(layout(1, 2 + step));
        const bool patched = Factory_LayoutStats().netsPatched != before;
        if (overlap == 0) {
            ASSERT_FALSE(patched) << step;
            ASSERT_FALSE(FindPlot(7, 1)->netsPatchable) << step;
            overlapGaveUp = patchable; // it was patchable, so PatchNets got as far as the shared cell
            gaveUp += overlapGaveUp;
        }
        if (overlap == 2) resumed += overlapGaveUp && patched;
        netsAlwaysFull = true; ApplyLayout(layout(2, 2 + step)); netsAlwaysFull = false;
        PlotSim& a = *FindPlot(7, 1);
        PlotSim& b = *FindPlot(7, 2);
        ASSERT_EQ(machinesOf(a.itemNets), machinesOf(b.itemNets)) << step;
        ASSERT_EQ(machinesOf(a.powerNets), machinesOf(b.powerNets)) << step;
        ASSERT_TRUE(a.cableNet == b.cableNet) << step;
        ASSERT_EQ(a.powerGraph.component, b.powerGraph.component) << step;
        ASSERT_EQ(a.powerGraph.netNodes, b.powerGraph.netNodes) << step;
        ASSERT_EQ(a.powerGraph.netEdges, b.powerGraph.netEdges) << step;
        for (size_t i = 0; i < a.powerGraph.nodes.size(); ++i) ASSERT_TRUE(a.powerGraph.nodes[i].at == b.powerGraph.nodes[i].at) << step;
        ASSERT_EQ(a.powerGraph.edges.size(), b.powerGraph.edges.size()) << step;
        for (size_t i = 0; i < a.powerGraph.edges.size(); ++i) {
            const ConduitEdge &x = a.powerGraph.edges[i], &y = b.powerGraph.edges[i];
            ASSERT_TRUE(x.a == y.a && x.b == y.b && x.capacity == y.capacity && x.length == y.length) << step;
        }
        ASSERT_EQ(a.machines.size(), b.machines.size()) << step;
        ASSERT_EQ(a.steamUsers.size(), b.steamUsers.size()) << step; // (#5966) turbines
        for (size_t i = 0; i < a.steamUsers.size(); ++i) {
            ASSERT_TRUE(a.steamUsers[i].machine == b.steamUsers[i].machine && a.steamUsers[i].net == b.steamUsers[i].net) << step;
            piped += a.steamUsers[i].net >= 0;
        }
        nodes += (long long)a.powerGraph.nodes.size();
        int buckets = 0;
        for (size_t i = 0; i < a.machines.size(); ++i) {
            const Machine &x = a.machines[i], &y = b.machines[i];
            ASSERT_EQ(x.itemNet, y.itemNet) << step;
            ASSERT_EQ(x.powerNet, y.powerNet) << step;
            ASSERT_EQ(x.powerNodes, y.powerNodes) << step;
            ASSERT_EQ(x.boiler, y.boiler) << step;
            ASSERT_EQ(x.bellows, y.bellows) << step;
            items += x.itemNet >= 0; powered += x.powerNet >= 0; fed += x.boiler >= 0 || x.bellows >= 0;
        }
        for (PlotSim* ps : { &a, &b })
            for (Machine& m : ps->machines)
                InsertInto(m, tables.item(m.type == PartType::Generator || m.type == PartType::Boiler ? "coal" : "stone"), 2, false, buckets);
        long long madeA = 0, madeB = 0; int activeA = 0, activeB = 0;
        for (int t = 0; t < 5; ++t) { TickPlot(a, 1, madeA, activeA); TickPlot(b, 1, madeB, activeB); }
        ASSERT_EQ(StateHash(a), StateHash(b)) << step;
        ASSERT_EQ(madeA, madeB) << step;
        for (size_t n = 0; n < a.powerNets.size(); ++n) {
            ASSERT_EQ(a.powerNets[n].voltage, b.powerNets[n].voltage) << step;
            ASSERT_EQ(a.powerNets[n].supply, b.powerNets[n].supply) << step;
            ASSERT_EQ(a.powerNets[n].carried, b.powerNets[n].carried) << step;
        }
        if (HasFailure()) break;
    }
    EXPECT_GT(Factory_LayoutStats().netsPatched - patched0, 300) << "most edits keep the cables and conveyors";
    EXPECT_GT(items, 1000); EXPECT_GT(powered, 1000); EXPECT_GT(fed, 50); EXPECT_GT(nodes, 1000);
    EXPECT_GT(gaveUp, 5); EXPECT_GT(resumed, 5); EXPECT_GT(piped, 10);
    plots.clear(); plotIndexDirty = true; refunds.clear();
}

// (#4876, #5636) A patched plot holds its shafts to the same speed limit as a rebuilt one. The crank drives a millstone and
// an idle train up to 256 RPM; wooden cogs hold the net to half, iron ones do not. Each edit keeps cables and conveyors.
TEST(Factory, APatchedPlotKeepsItsShaftSpeedLimit) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); pendingMoved.clear(); depositLeft.clear(); refunds.clear();
    int crank = -1, mill = -1;
    auto layout = [&](uint32_t plot, uint32_t version, uint8_t material, bool chest) {
        LayoutMsg L{};
        L.body = 7; L.plot = plot; L.version = version;
        int part = 0;
        auto add = [&](PartType t, Int3 at, int orient = 0) {
            Part pt = RotationPlot_PartAt(t, at, orient);
            if (t == PartType::Cogwheel || t == PartType::LargeCogwheel) pt.material = material;
            if (IsMachine(t)) {
                std::vector<std::pair<Int3, CellShape>> fp;
                Plot::Footprint(pt, fp);
                std::vector<Int3> cells;
                for (const auto& c : fp) cells.push_back(c.first);
                L.machines.push_back({ part, t }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
            }
            RotationPartMsg rm;
            if (RotationPlot_Describe(pt, part, rm)) L.rotation.push_back(rm);
            return part++;
        };
        crank = add(PartType::HandCrank, { 0, 0, 0 });
        add(PartType::Gearbox, { 0, 0, 1 }, RotationPlot_OrientFor({ 0, 1, 0 }));
        add(PartType::Shaft, { 1, 0, 1 }, RotationPlot_OrientFor({ 1, 0, 0 }));
        mill = add(PartType::Millstone, { 2, 0, 1 });
        for (int k = 0; k < 3; ++k) {
            add(PartType::LargeCogwheel, { k, k, 2 + k });
            add(PartType::Cogwheel, { k + 1, k + 1, 2 + k });
        }
        if (chest) { L.machines.push_back({ 100, PartType::Chest }); L.machineCells.push_back({ { 20, 0, 0 } }); L.machineVariant.push_back(""); }
        L.conveyors.push_back({ 21, 0, 0 });
        L.cables.push_back({ 20, 0, 1 });
        return L;
    };
    struct Edit { uint8_t material; bool chest; int milli; };
    const Edit edits[] = { { 0, false, 16000 }, { 0, true, 16000 }, { 1, true, 32000 }, { 0, true, 16000 }, { 0, false, 16000 } };
    uint32_t version = 0;
    for (const Edit& e : edits) {
        ++version;
        const long before = Factory_LayoutStats().netsPatched;
        ApplyLayout(layout(1, version, e.material, e.chest));
        ASSERT_EQ(Factory_LayoutStats().netsPatched - before, version == 1 ? 0 : 1) << version;
        netsAlwaysFull = true; ApplyLayout(layout(2, version, e.material, e.chest)); netsAlwaysFull = false;
        PlotSim& a = *FindPlot(7, 1);
        PlotSim& b = *FindPlot(7, 2);
        long long madeA = 0, madeB = 0; int activeA = 0, activeB = 0, buckets = 0;
        for (PlotSim* ps : { &a, &b }) InsertInto(ps->machines[ps->byPart.at(mill)], tables.item("stone"), 8, false, buckets);
        for (int t = 0; t < 200; ++t) {
            a.rot.Hold(crank); TickPlot(a, 1, madeA, activeA);
            b.rot.Hold(crank); TickPlot(b, 1, madeB, activeB);
        }
        ASSERT_EQ(std::abs(a.rot.SpeedMilli(mill)), e.milli) << version;
        ASSERT_EQ(a.rot.SpeedMilli(mill), b.rot.SpeedMilli(mill)) << version;
        ASSERT_EQ(madeA, madeB) << version;
        ASSERT_EQ(StateHash(a), StateHash(b)) << version;
    }
    plots.clear(); plotIndexDirty = true; refunds.clear();
}

TEST(Factory, ReusedCableNetworksEqualAFullRebuild) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); pendingMoved.clear(); depositLeft.clear(); refunds.clear();
    uint32_t rng = 5439;
    auto next = [&](int n) { rng ^= rng << 13; rng ^= rng >> 17; rng ^= rng << 5; return (int)(rng % (uint32_t)n); };
    constexpr int kSlotsX = 6, kMachines = kSlotsX * 2, kW = kSlotsX * 4, kD = 9;
    std::array<bool, kMachines> present{};
    std::set<std::pair<int, int>> cable;
    auto inMachine = [&](int x, int z) {
        for (int s = 0; s < kMachines; ++s)
            if (present[s] && x >= (s % kSlotsX) * 4 && x < (s % kSlotsX) * 4 + 2 && z >= (s / kSlotsX) * 5 + 1 && z < (s / kSlotsX) * 5 + 3) return true;
        return false;
    };
    for (int s = 0; s < kMachines; ++s) present[s] = true;
    for (int i = 0; i < 90; ++i) { const int x = next(kW), z = next(kD); if (!inMachine(x, z)) cable.insert({ x, z }); }
    auto layout = [&](uint32_t plot, uint32_t version) {
        LayoutMsg L{};
        L.body = 7; L.plot = plot; L.version = version;
        for (int s = 0; s < kMachines; ++s) {
            if (!present[s]) continue;
            std::vector<Int3> cells;
            for (int dz = 0; dz < 2; ++dz) for (int dy = 0; dy < 2; ++dy) for (int dx = 0; dx < 2; ++dx) cells.push_back({ (s % kSlotsX) * 4 + dx, dy, (s / kSlotsX) * 5 + 1 + dz });
            L.machines.push_back({ s, s % 3 == 0 ? PartType::Generator : PartType::Macerator }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
        }
        for (const auto& [x, z] : cable) L.cables.push_back({ x, 0, z });
        return L;
    };
    auto same = [](const ConduitGraph& a, const ConduitGraph& b) {
        if (a.nodes.size() != b.nodes.size() || a.edges.size() != b.edges.size() || a.component != b.component || a.netNodes != b.netNodes || a.netEdges != b.netEdges) return false;
        for (size_t i = 0; i < a.nodes.size(); ++i) if (!(a.nodes[i].at == b.nodes[i].at)) return false;
        for (size_t i = 0; i < a.edges.size(); ++i)
            if (a.edges[i].a != b.edges[i].a || a.edges[i].b != b.edges[i].b || a.edges[i].capacity != b.edges[i].capacity || a.edges[i].length != b.edges[i].length) return false;
        return true;
    };
    // A network's cable edges as (end slots, capacity, length) in edge order, which is what the solver's arc order follows.
    auto parts = [](const ConduitGraph& g) {
        std::set<std::vector<std::array<int64_t, 8>>> out;
        for (const std::vector<int>& edges : g.netEdges) {
            std::vector<std::array<int64_t, 8>> net;
            for (int i : edges) {
                const ConduitEdge& e = g.edges[i];
                if (e.runId == 0) continue; // (inside a machine)
                const CInt3 a = g.nodes[e.a].at, b = g.nodes[e.b].at;
                net.push_back({ a.x, a.y, a.z, b.x, b.y, b.z, e.capacity, e.length });
            }
            out.insert(std::move(net));
        }
        return out;
    };
    ApplyLayout(layout(1, 1));
    ApplyLayout(layout(2, 1));
    const long reused0 = Factory_LayoutStats().netGraphsReused;
    int merges = 0, splits = 0;
    size_t lastNets = FindPlot(7, 1)->powerNets.size();
    for (int step = 0; step < 200; ++step) {
        if (next(5) == 0) { const int s = next(kMachines); present[s] = !present[s]; if (present[s]) for (int dz = 0; dz < 2; ++dz) for (int dx = 0; dx < 2; ++dx) cable.erase({ (s % kSlotsX) * 4 + dx, (s / kSlotsX) * 5 + 1 + dz }); }
        else {
            int x = next(kW), z = next(kD);
            while (inMachine(x, z)) { x = next(kW); z = next(kD); }
            if (!cable.erase({ x, z })) cable.insert({ x, z });
        }
        ApplyLayout(layout(1, 2 + step));
        FindPlot(7, 2)->cableGraphs.clear(); // the twin: every network's graph built again
        ApplyLayout(layout(2, 2 + step));
        PlotSim& a = *FindPlot(7, 1);
        PlotSim& b = *FindPlot(7, 2);
        ASSERT_EQ(a.powerNets.size(), b.powerNets.size()) << step;
        for (size_t n = 0; n < a.powerNets.size(); ++n) {
            ASSERT_EQ(a.powerNets[n].machines, b.powerNets[n].machines) << step;
            ASSERT_EQ(a.powerNets[n].voltage, b.powerNets[n].voltage) << step;
        }
        ASSERT_TRUE(a.cableNet == b.cableNet) << step;
        ASSERT_TRUE(same(a.powerGraph, b.powerGraph)) << step;
        std::vector<Int3> cells = layout(1, 0).cables;
        std::sort(cells.begin(), cells.end(), RegionKeyLess{});
        std::vector<CablePort> ports;
        for (const auto& [first, net] : b.cableGraphs) ports.insert(ports.end(), net.ports.begin(), net.ports.end());
        std::stable_sort(ports.begin(), ports.end(), [](const CablePort& p, const CablePort& q) { return std::tie(p.from.x, p.from.y, p.from.z) < std::tie(q.from.x, q.from.y, q.from.z); });
        ASSERT_TRUE(parts(a.powerGraph) == parts(CableGraph(cells, ports))) << step;
        long long madeA = 0, madeB = 0; int activeA = 0, activeB = 0, buckets = 0;
        for (PlotSim* ps : { &a, &b })
            for (Machine& m : ps->machines) {
                ASSERT_EQ(m.powerNodes, ps == &a ? b.machines[ps->byPart.at(m.part)].powerNodes : m.powerNodes) << step;
                InsertInto(m, tables.item(m.type == PartType::Generator ? "coal" : "stone"), 2, false, buckets);
            }
        for (int t = 0; t < 5; ++t) { TickPlot(a, 1, madeA, activeA); TickPlot(b, 1, madeB, activeB); }
        ASSERT_EQ(StateHash(a), StateHash(b)) << step;
        ASSERT_EQ(madeA, madeB) << step;
        merges += a.powerNets.size() < lastNets; splits += a.powerNets.size() > lastNets;
        lastNets = a.powerNets.size();
    }
    EXPECT_GT(merges, 5);
    EXPECT_GT(splits, 5);
    EXPECT_GT(Factory_LayoutStats().netGraphsReused - reused0, 200) << "unchanged networks kept their graphs";
    plots.clear(); plotIndexDirty = true; refunds.clear();
}

// (#5439) One added cable cell on a large plot builds only the network it joins.
TEST(Factory, AnEditBuildsOnlyTheCableNetworkItChanges) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); pendingMoved.clear(); depositLeft.clear(); refunds.clear();
    std::vector<std::array<int, 4>> parts;
    LayoutMsg L = TestChains(1, 200, parts);
    ApplyLayout(L);
    const long built = Factory_LayoutStats().netGraphsBuilt, reused = Factory_LayoutStats().netGraphsReused;
    const size_t nets = FindPlot(7, 1)->powerNets.size();
    L.version = 2; L.cables.push_back({ 0, 0, -2 });
    ApplyLayout(L);
    EXPECT_EQ(Factory_LayoutStats().netGraphsBuilt - built, 1);
    EXPECT_EQ(Factory_LayoutStats().netGraphsReused - reused, (long)nets - 1);
    plots.clear(); plotIndexDirty = true;
}

// (#1271 L3) Steam on rotation and the bridge to LV, on one plot:
//  - a boiler, a steam engine against it, a shaft to a mechanical press (iron ingots) and on to a dynamo cabled to an electric
//    furnace (iron ore): the boiler warms up, the engine turns the press and the dynamo, the dynamo powers the furnace;
//  - an LV generator cabled to an electric motor turning a shaft into a second press: EU back into rotation.
TEST(Factory, ASteamEngineDrivesAPressAndADynamoAndAMotorTurnsAShaft) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L{};
    L.body = 7; L.plot = 90; L.version = 1;
    int part = 0;
    const int xAxis = RotationPlot_OrientFor({ 1, 0, 0 });
    auto add = [&](PartType t, Int3 at, int orient = 0) {
        const Part pt = RotationPlot_PartAt(t, at, orient);
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(pt, fp);
        if (IsMachine(t)) {
            std::vector<Int3> cells;
            for (const auto& c : fp) cells.push_back(c.first);
            L.machines.push_back({ part, t }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
        }
        RotationPartMsg rm;
        if (RotationPlot_Describe(pt, part, rm)) L.rotation.push_back(rm);
        return part++;
    };
    const int boiler = add(PartType::Boiler, { 0, 0, 0 }), engine = add(PartType::SteamEngine, { 2, 0, 0 });
    add(PartType::Shaft, { 4, 0, 0 }, xAxis);
    const int press = add(PartType::Press, { 5, 0, 0 }), dynamo = add(PartType::Dynamo, { 7, 0, 0 });
    L.cables = { { 9, 0, 0 }, { 10, 0, 0 } };
    const int furnace = add(PartType::Furnace, { 11, 0, 0 });
    const int gen = add(PartType::Generator, { 0, 0, 10 });
    L.cables.push_back({ 2, 0, 10 });
    const int motor = add(PartType::Motor, { 3, 0, 10 });
    add(PartType::Shaft, { 5, 0, 10 }, xAxis);
    const int press2 = add(PartType::Press, { 6, 0, 10 });
    // (#1614) a lathe on its own motor (one motor drives one machine at full speed)
    const int gen3 = add(PartType::Generator, { 0, 0, 20 });
    L.cables.push_back({ 2, 0, 20 });
    add(PartType::Motor, { 3, 0, 20 });
    add(PartType::Shaft, { 5, 0, 20 }, xAxis);
    const int lathe = add(PartType::Lathe, { 6, 0, 20 });
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(7, 90);
    auto M = [&](int p) -> Machine& { return ps.machines[ps.byPart.at(p)]; };
    int buckets = 0;
    InsertInto(M(boiler), tables.item("coal"), 64, true, buckets);
    M(boiler).water = kWaterTank;
    InsertInto(M(press), tables.item("iron_ingot"), 8, false, buckets);
    InsertInto(M(furnace), tables.item("iron_ore"), 8, false, buckets);
    InsertInto(M(gen), tables.item("coal"), 16, true, buckets);
    InsertInto(M(press2), tables.item("iron_ingot"), 8, false, buckets);
    InsertInto(M(lathe), tables.item("iron_ingot"), 8, false, buckets);
    InsertInto(M(gen3), tables.item("coal"), 16, true, buckets);
    EXPECT_EQ(M(engine).boiler, ps.byPart.at(boiler)) << "the engine finds the boiler it touches";
    long long made = 0; int active = 0;
    bool engineTurned = false, dynamoWorked = false, motorTurned = false;
    for (int t = 0; t < 3000; ++t) {
        TickPlot(ps, 1, made, active);
        engineTurned |= ps.rot.SpeedMilli(engine) != 0;
        dynamoWorked |= M(dynamo).status == MachineStatus::Working;
        motorTurned |= ps.rot.SpeedMilli(motor) != 0;
    }
    EXPECT_TRUE(engineTurned) << "the boiler's steam turned the engine";
    EXPECT_TRUE(dynamoWorked) << "the dynamo made EU for the furnace";
    EXPECT_TRUE(motorTurned) << "the generator's EU turned the motor";
    EXPECT_GT(CountItems(M(press).out, kSlots, tables.item("iron_plate")), 0) << "the steam-driven press pressed plates";
    EXPECT_GE(CountItems(M(lathe).out, kSlots, tables.item("iron_rod")), 3) << "(#1614) the lathe on the motor's shaft turned an ingot into 3 rods";
    EXPECT_GT(CountItems(M(furnace).out, kSlots, tables.item("iron_ingot")), 0) << "the dynamo-powered furnace smelted";
    EXPECT_GT(CountItems(M(press2).out, kSlots, tables.item("iron_plate")), 0) << "the motor-driven press pressed plates";
}

// (#5636) A wooden speed limit holds near and far alike: the summary sim reads no shaft speed, its caps are the crafts the
// plot made while measuring, so a millstone slowed by idle fast gearing on its net gets the slowed rate there too.
TEST(Factory, AShaftSpeedLimitSlowsAFarPlotAsItDoesANearOne) {
    LoadRecipes();
    const bool was = summaryOn;
    summaryOn = true;
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L{};
    L.body = 7; L.plot = 91; L.version = 1;
    int part = 0;
    auto add = [&](PartType t, Int3 at, int orient = 0) {
        const Part pt = RotationPlot_PartAt(t, at, orient);
        if (IsMachine(t)) {
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(pt, fp);
            std::vector<Int3> cells;
            for (const auto& c : fp) cells.push_back(c.first);
            L.machines.push_back({ part, t }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
        }
        RotationPartMsg rm;
        if (RotationPlot_Describe(pt, part, rm)) L.rotation.push_back(rm);
        return part++;
    };
    // A held crank (32 RPM), a gearbox, a shaft to a millstone, and an idle gear train up to 256: 128 holds the net to half.
    const int crank = add(PartType::HandCrank, { 0, 0, 0 });
    add(PartType::Gearbox, { 0, 0, 1 }, RotationPlot_OrientFor({ 0, 1, 0 }));
    add(PartType::Shaft, { 1, 0, 1 }, RotationPlot_OrientFor({ 1, 0, 0 }));
    const int mill = add(PartType::Millstone, { 2, 0, 1 });
    for (int k = 0; k < 3; ++k) {
        add(PartType::LargeCogwheel, { k, k, 2 + k });
        add(PartType::Cogwheel, { k + 1, k + 1, 2 + k });
    }
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(7, 91);
    Machine& m = ps.machines[ps.byPart.at(mill)];
    int buckets = 0;
    InsertInto(m, tables.item("stone"), 64, false, buckets);
    long long made = 0; int active = 0;
    auto tick = [&](long long t) { UpdateMode(ps, t); if (const int s = StepOf(ps, 0, t)) { ps.rot.Hold(crank); TickPlot(ps, s, made, active); } };
    const int gravel = tables.item("gravel");
    for (long long t = 0; t < kCapTicks; ++t) tick(t);
    EXPECT_EQ(std::abs(ps.rot.SpeedMilli(mill)), 16000) << "32 nominal, the last cog at 256 nominal held to 128";
    const int nearMade = CountItems(m.out, kSlots, gravel);
    EXPECT_GE(nearMade, 5) << "100 ticks a craft at 32 RPM: 6 a minute at 16 (12 unlimited)";
    EXPECT_LE(nearMade, 6);
    SetNear(ps, false, kCapTicks);
    for (long long t = kCapTicks; t <= kCapTicks + kMeasureTicks; ++t) tick(t);
    ASSERT_EQ(ps.mode, PlotSim::Mode::Summary);
    ASSERT_EQ(m.capPerWindow.size(), 1u);
    EXPECT_GE(m.capPerWindow.begin()->second, 5);
    EXPECT_LE(m.capPerWindow.begin()->second, 7);
    summaryOn = was;
    plots.clear(); plotIndexDirty = true;
}

// (#5975) Shaft and boiler power far from every player: a plot measured near, then advanced by rates, may not make
// anything its source could not. kind: what drives the machine.
namespace {
enum class FarDrive { BoilerDynamo, BoilerPress, CrankPress, WindmillPress, BoilerPump, TurbinePress, MotorPress, DynamoMotorPress, MotorLoop, MotorMills };
// Supplied: pipes top the tank up every 10 s. FuelGone / WaterGone: taken away before going far. OneCoal: one item of fuel
// left. NoPipes: the tank alone. (#6009) MotorPress and MotorLoop have a generator, not a boiler: FuelGone takes its coal.
enum class FarCase { Supplied, FuelGone, WaterGone, OneCoal, NoPipes };
struct FarRun { int nearMade = 0, made = 0, coalUsed = 0, waterUsed = 0, waterLow = kWaterTank; long long ticksBurnt = 0; }; // ticksBurnt: of fuel, over the 5 minutes
// 60 s near, 60 s measuring, then 5 minutes: advanced by rates far (`full` false), or ticked near (the full sim).
// supplyEu (far only): the generator's measured EU a tick, lowered to this before the far advances.
FarRun RunFarDrive(FarDrive kind, FarCase fc, bool full, int supplyEu = -1) {
    LoadRecipes();
    const bool was = summaryOn;
    summaryOn = true;
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L{};
    L.body = 7; L.plot = 92; L.version = 1;
    int part = 0;
    const int xAxis = RotationPlot_OrientFor({ 1, 0, 0 });
    auto add = [&](PartType t, Int3 at, int orient = 0) {
        const Part pt = RotationPlot_PartAt(t, at, orient);
        if (IsMachine(t)) {
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(pt, fp);
            std::vector<Int3> cells;
            for (const auto& c : fp) cells.push_back(c.first);
            L.machines.push_back({ part, t }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
        }
        RotationPartMsg rm;
        if (RotationPlot_Describe(pt, part, rm)) L.rotation.push_back(rm);
        return part++;
    };
    int boiler = -1, crank = -1, mill = -1, gen = -1;
    const bool mills = kind == FarDrive::MotorMills;
    const bool motor = mills || kind == FarDrive::MotorPress || kind == FarDrive::DynamoMotorPress || kind == FarDrive::MotorLoop;
    if (kind == FarDrive::BoilerDynamo || kind == FarDrive::BoilerPress || kind == FarDrive::BoilerPump || kind == FarDrive::DynamoMotorPress) {
        boiler = add(PartType::Boiler, { 0, 0, 0 });
        add(PartType::SteamEngine, { 2, 0, 0 });
    } else if (kind == FarDrive::TurbinePress) {
        boiler = add(PartType::Boiler, { 0, 0, 0 });
        add(PartType::SteamTurbine, { 2, 0, 0 }); // (against the boiler: a pipe of length zero)
    } else if (motor) gen = add(PartType::Generator, { 0, 0, 0 });
    else if (kind == FarDrive::CrankPress) crank = add(PartType::HandCrank, { 3, 0, 0 }, xAxis);
    else mill = add(PartType::Windmill, { 3, 0, 0 }, xAxis);
    int user, user2 = -1, loopDynamo = -1;
    if (mills) { // generator, cable, motor, a millstone either side of its shaft's end
        L.cables = { { 2, 0, 0 } };
        add(PartType::Motor, { 3, 0, 0 });
        add(PartType::Shaft, { 5, 0, 0 }, xAxis);
        user = add(PartType::Millstone, { 6, 0, 0 });
        user2 = add(PartType::Millstone, { 7, 0, 0 });
    } else if (kind == FarDrive::MotorPress || kind == FarDrive::MotorLoop) { // generator, cable, motor, shaft, (a dynamo back on the cable,) press
        L.cables = { { 2, 0, 0 } };
        add(PartType::Motor, { 3, 0, 0 });
        add(PartType::Shaft, { 5, 0, 0 }, xAxis);
        if (kind == FarDrive::MotorLoop) {
            loopDynamo = add(PartType::Dynamo, { 6, 0, 0 });
            add(PartType::Shaft, { 8, 0, 0 }, xAxis);
            for (int x = 2; x <= 7; ++x) L.cables.push_back({ x, 0, -1 });
        }
        user = add(PartType::Press, { kind == FarDrive::MotorLoop ? 9 : 6, 0, 0 });
    } else if (add(PartType::Shaft, { 4, 0, 0 }, xAxis); kind == FarDrive::DynamoMotorPress) { // boiler shaft -> dynamo -> motor -> a second shaft
        add(PartType::Dynamo, { 5, 0, 0 });
        L.cables = { { 7, 0, 0 }, { 8, 0, 0 } };
        add(PartType::Motor, { 9, 0, 0 });
        add(PartType::Shaft, { 11, 0, 0 }, xAxis);
        user = add(PartType::Press, { 12, 0, 0 });
    } else if (kind == FarDrive::BoilerDynamo) {
        add(PartType::Dynamo, { 5, 0, 0 });
        L.cables = { { 7, 0, 0 }, { 8, 0, 0 } };
        user = add(PartType::Furnace, { 9, 0, 0 });
    } else user = add(kind == FarDrive::BoilerPump ? PartType::RotaryPump : PartType::Press, { 5, 0, 0 });
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(7, 92);
    auto M = [&](int p) -> Machine& { return ps.machines[ps.byPart.at(p)]; };
    int buckets = 0;
    if (boiler >= 0) { InsertInto(M(boiler), tables.item("coal"), 64, true, buckets); M(boiler).water = kWaterTank; M(boiler).heat = kHeatMax; } // (hot, so the near minute is a steady one)
    if (gen >= 0) InsertInto(M(gen), tables.item("coal"), 64, true, buckets);
    const bool furnace = kind == FarDrive::BoilerDynamo, pump = kind == FarDrive::BoilerPump;
    const char* in = mills ? "stone" : furnace ? "iron_ore" : "iron_ingot";
    if (!pump) InsertInto(M(user), tables.item(in), 640, false, buckets);
    if (user2 >= 0) InsertInto(M(user2), tables.item(in), 640, false, buckets);
    const int out = tables.item(mills ? "gravel" : pump ? "water" : furnace ? "iron_ingot" : "iron_plate");
    auto produced = [&] { return CountItems(M(user).out, kSlots, out) + (user2 >= 0 ? CountItems(M(user2).out, kSlots, out) : 0); };
    long long made = 0, taken = 0; int active = 0;
    FarRun r;
    // What Waterworks does: the pump's units (500 L) into the boiler's tank, or (no pump here) a full tank from elsewhere.
    auto pipes = [&](bool far) {
        if (boiler < 0) return;
        Machine& b = M(boiler);
        r.waterLow = std::min(r.waterLow, b.water);
        if (pump) {
            const int n = std::min(CountItems(M(user).out, kSlots, out), (kWaterTank - b.water) / 500);
            if (n > 0) TakeItems(M(user).out, kSlots, out, n);
            b.water += n * 500; taken += n;
        } else if (!far || (fc != FarCase::WaterGone && fc != FarCase::NoPipes)) b.water = kWaterTank;
    };
    auto tick = [&](long long t) {
        UpdateMode(ps, t);
        if (const int s = StepOf(ps, 0, t)) {
            if (crank >= 0 && t < kCapTicks) ps.rot.Hold(crank); // (the player lets go on leaving)
            if (mill >= 0) ps.rot.SetSourceRpm(mill, 16);
            TickPlot(ps, s, made, active);
        }
    };
    constexpr long long kStart = kCapTicks + kMeasureTicks + 1, kEnd = kStart + 5 * kCapTicks;
    for (long long t = 0; t < kCapTicks; ++t) { RotateNearBuckets(ps, t); tick(t); if (t % kAdvanceEvery == 0) pipes(false); } // (as the sim loop near: leaving keeps the near caps)
    r.nearMade = produced() + (int)taken;
    if (!full) SetNear(ps, false, kCapTicks);
    for (long long t = kCapTicks; t < kStart; ++t) { if (full) RotateNearBuckets(ps, t); tick(t); if (t % kAdvanceEvery == 0) pipes(false); }
    if (!full) EXPECT_EQ(ps.mode, PlotSim::Mode::Summary);
    if (boiler >= 0) {
        Machine& b = M(boiler);
        if (fc == FarCase::FuelGone || fc == FarCase::OneCoal) {
            b.energy = 0; b.fuel.count = fc == FarCase::OneCoal ? 1 : 0; b.fuel.item = b.fuel.count ? tables.item("coal") : -1;
        }
        if (fc == FarCase::WaterGone) b.water = 0;
        if (fc == FarCase::NoPipes) b.water = kWaterTank;
    }
    if (gen >= 0 && fc == FarCase::OneCoal) { M(gen).energy = 0; M(gen).fuelEU = 0; M(gen).fuel.count = 1; M(gen).fuel.item = tables.item("coal"); }
    if (gen >= 0 && fc == FarCase::FuelGone) { M(gen).fuel.count = 0; M(gen).fuel.item = -1; M(gen).fuelEU = 0; M(gen).energy = 0; }
    if (loopDynamo >= 0) M(loopDynamo).euCap = 32 * kCapTicks; // (as if measured at its full output: the loop at its most tempting)
    if (supplyEu >= 0) M(gen).euCap = (long long)supplyEu * kCapTicks;
    const long long before = produced() + taken;
    const int burner = boiler >= 0 ? boiler : gen;
    const int coal = burner >= 0 ? M(burner).fuel.count : 0;
    const int energy = burner >= 0 ? M(burner).energy : 0;
    r.waterLow = kWaterTank;
    for (long long t = kStart; t < kEnd; t += kAdvanceEvery) {
        pipes(true);
        const int water = boiler >= 0 ? M(boiler).water : 0;
        if (full) for (long long u = t; u < t + kAdvanceEvery; ++u) { RotateNearBuckets(ps, u); tick(u); }
        else { AdvanceSummary(ps, ps.lastAdvance, ps.lastAdvance + kAdvanceEvery); ps.lastAdvance += kAdvanceEvery; }
        if (boiler >= 0) r.waterUsed += water - M(boiler).water;
    }
    r.made = (int)(produced() + taken - before);
    if (burner >= 0) r.coalUsed = coal - M(burner).fuel.count;
    if (burner >= 0) r.ticksBurnt = (long long)r.coalUsed * fuelTicks[tables.item("coal")] + energy - M(burner).energy;
    printf("far-power: kind %d case %d full %d: near made %d, 5 minutes made %d, coal used %d, water used %d, tank low %d\n", (int)kind, (int)fc, full ? 1 : 0, r.nearMade, r.made, r.coalUsed, r.waterUsed, r.waterLow);
    summaryOn = was;
    plots.clear(); plotIndexDirty = true;
    return r;
}
}

TEST(Factory, AFarBoilerDrivesAShaftAndADynamoNoMoreThanTheFullSim) {
    for (const FarDrive kind : { FarDrive::BoilerDynamo, FarDrive::BoilerPress, FarDrive::TurbinePress }) {
        const FarRun full = RunFarDrive(kind, FarCase::Supplied, true), far = RunFarDrive(kind, FarCase::Supplied, false);
        EXPECT_GT(full.made, 0);
        EXPECT_LE(far.made, full.made);
        // (a cap is whole crafts a minute, rounded down: the furnace, 5.9 crafts a minute, keeps 5)
        EXPECT_GE(far.made * 100, full.made * (kind == FarDrive::BoilerDynamo ? 80 : 85));
        EXPECT_GT(far.coalUsed, 0) << "nothing is free";
        EXPECT_GT(far.waterUsed, 0);
    }
}

TEST(Factory, AFarBoilerWithoutFuelOrWaterGivesNothing) {
    for (const FarDrive kind : { FarDrive::BoilerDynamo, FarDrive::BoilerPress, FarDrive::TurbinePress }) {
        for (const FarCase fc : { FarCase::FuelGone, FarCase::WaterGone }) {
            const FarRun far = RunFarDrive(kind, fc, false);
            EXPECT_EQ(far.made, 0);
            EXPECT_EQ(far.coalUsed, 0);
            EXPECT_EQ(far.waterUsed, 0);
        }
        for (const FarCase fc : { FarCase::OneCoal, FarCase::NoPipes }) { // runs out part way
            const FarRun full = RunFarDrive(kind, fc, true), far = RunFarDrive(kind, fc, false);
            EXPECT_GT(far.made, 0);
            EXPECT_LE(far.made, full.made);
            EXPECT_LE(far.waterUsed, fc == FarCase::OneCoal ? 1600 : kWaterTank);
        }
    }
}

TEST(Factory, AFarPumpKeepsItsOwnBoilerWet) {
    const FarRun far = RunFarDrive(FarDrive::BoilerPump, FarCase::Supplied, false);
    EXPECT_GT(far.made, 0);
    EXPECT_GT(far.coalUsed, 0);
    EXPECT_GE(far.waterUsed, 5 * kCapTicks * 9 / 10) << "1 litre a tick all the way: the tank never ran dry";
    EXPECT_GT(far.waterLow, 0);
}

TEST(Factory, AFarCrankMachineMakesNothing) {
    const FarRun crank = RunFarDrive(FarDrive::CrankPress, FarCase::Supplied, false);
    EXPECT_GT(crank.nearMade, 0);
    EXPECT_EQ(crank.made, 0) << "nobody turns a crank far away";
}

TEST(Factory, AFarWindmillStillDrivesItsMachine) {
    const FarRun r = RunFarDrive(FarDrive::WindmillPress, FarCase::Supplied, false);
    EXPECT_GT(r.nearMade, 0);
    EXPECT_GT(r.made, 0) << "a windmill needs no fuel";
}

// (#6009) A motor draws far as near: the generator burns for it, directly or through a boiler's dynamo.
TEST(Factory, AFarMotorDrivesItsMachineOnEuItPaysFor) {
    for (const FarDrive kind : { FarDrive::MotorPress, FarDrive::DynamoMotorPress }) {
        const FarRun full = RunFarDrive(kind, FarCase::Supplied, true), far = RunFarDrive(kind, FarCase::Supplied, false);
        EXPECT_GT(full.made, 0);
        EXPECT_LE(far.made, full.made);
        EXPECT_GE(far.made * 100, full.made * 80);
        EXPECT_GE(far.ticksBurnt * full.made, full.ticksBurnt * far.made) << "never less fuel for what it makes than near";
        EXPECT_GT(far.ticksBurnt, 0);
    }
    const FarRun dry = RunFarDrive(FarDrive::MotorPress, FarCase::FuelGone, false);
    EXPECT_GT(dry.nearMade, 0);
    EXPECT_EQ(dry.made, 0) << "no fuel, no EU, no motor";
    for (const FarCase fc : { FarCase::FuelGone, FarCase::WaterGone }) EXPECT_EQ(RunFarDrive(FarDrive::DynamoMotorPress, fc, false).made, 0);
}

// (#6057) A far generator carries the part-burnt item across advances: it burns as near, not a whole item every 10 s, and
// the ticks left on its last item still power the plot.
TEST(Factory, AFarGeneratorBurnsFuelAsNear) {
    const FarRun full = RunFarDrive(FarDrive::MotorPress, FarCase::Supplied, true), far = RunFarDrive(FarDrive::MotorPress, FarCase::Supplied, false);
    EXPECT_LE(far.coalUsed, full.coalUsed + 1) << "it was one item an advance";
    EXPECT_LE(far.ticksBurnt * 100, full.ticksBurnt * 115);
    EXPECT_GE(far.ticksBurnt * full.made, full.ticksBurnt * far.made);
    const FarRun oneFull = RunFarDrive(FarDrive::MotorPress, FarCase::OneCoal, true), oneFar = RunFarDrive(FarDrive::MotorPress, FarCase::OneCoal, false);
    EXPECT_EQ(oneFar.coalUsed, 1);
    EXPECT_LE(oneFar.made, oneFull.made);
    EXPECT_GE(oneFar.made * 100, oneFull.made * 80) << "the whole item's ticks, over many advances";
    EXPECT_GE(oneFar.ticksBurnt * oneFull.made, oneFull.ticksBurnt * oneFar.made);
}

// (#6009) Two machines on one motor: it draws once, so a supply a little short slows them a little.
TEST(Factory, AFarMotorWithTwoMachinesSlowsByTheShortfallOnly) {
    const FarRun whole = RunFarDrive(FarDrive::MotorMills, FarCase::Supplied, false, 16), less = RunFarDrive(FarDrive::MotorMills, FarCase::Supplied, false, 15);
    EXPECT_GT(whole.made, 0);
    EXPECT_LE(less.made, whole.made);
    EXPECT_GE(less.made * 100, whole.made * 85);
}

// (#6009) Near, a short supply turns the motor slower and a press under its minimum speed stands: at 8 of 16 EU it still
// runs (half speed), at 7 it stands. Far may not make anything there either.
TEST(Factory, AFarMotorShortOfEuStallsItsMachineAsNear) {
    EXPECT_GT(RunFarDrive(FarDrive::MotorPress, FarCase::Supplied, false, 8).made, 0);
    EXPECT_EQ(RunFarDrive(FarDrive::MotorPress, FarCase::Supplied, false, 7).made, 0);
}

// (#6009) A motor and a working dynamo on one shaft, cabled to each other: far, the motor gives and draws nothing.
TEST(Factory, AFarMotorAndDynamoLoopMakesNothing) {
    const FarRun dry = RunFarDrive(FarDrive::MotorLoop, FarCase::FuelGone, false);
    EXPECT_GT(dry.nearMade, 0);
    EXPECT_EQ(dry.made, 0) << "the dynamo cannot start itself";
    const FarRun fuelled = RunFarDrive(FarDrive::MotorLoop, FarCase::Supplied, false);
    EXPECT_EQ(fuelled.made, 0);
    EXPECT_EQ(fuelled.coalUsed, 0);
}

// (#5975) A dynamo's running flag is left over from the last tick (and is not saved): the far rates may not depend on it.
TEST(Factory, ADynamoNotListedDoesNotLoadTheFarShaft) {
    const int xAxis = RotationPlot_OrientFor({ 1, 0, 0 });
    std::vector<RotationPartMsg> msgs;
    int x = 0;
    auto add = [&](PartType t, int orient) {
        const Part pt = RotationPlot_PartAt(t, { x, 0, 0 }, orient);
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(pt, fp);
        int far = x;
        for (const auto& c : fp) far = std::max(far, c.first.x);
        x = far + 1;
        RotationPartMsg rm;
        EXPECT_TRUE(RotationPlot_Describe(pt, (int)msgs.size(), rm));
        msgs.push_back(rm);
        return (int)msgs.size() - 1;
    };
    const int mill = add(PartType::Windmill, xAxis);
    const int press = add(PartType::Press, 0);
    std::vector<int> dynamos;
    for (int i = 0; i < 8; ++i) dynamos.push_back(add(PartType::Dynamo, 0));
    RotationPlot rp;
    rp.Set(msgs);
    rp.SetSourceRpm(mill, 16);
    const int alone = rp.FreeSourcePermille({ press })[0];
    EXPECT_GT(alone, 0);
    std::vector<int> all{ press };
    all.insert(all.end(), dynamos.begin(), dynamos.end());
    EXPECT_LT(rp.FreeSourcePermille(all)[0], alone) << "the dynamos are on the press's shaft";
    for (int d : dynamos) rp.SetRunning(d, true); // (as the last tick left them)
    EXPECT_EQ(rp.FreeSourcePermille({ press })[0], alone);
}

// (#3839 C1b) Machines carried between plots: the state rides with the part, the source leaves a husk with no
// refund, and the whole round trip is deterministic (the same state hashes on both runs).
TEST(Factory, AMoveMachinesCarriesStateAndBackWithoutRefund) {
    auto run = []() {
        LoadRecipes();
        plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear(); pendingMoved.clear();
        // The macerator layout of one part (part 3) at a plot.
        auto layoutMacerator = [](uint32_t plot, uint32_t version) {
            LayoutMsg L{};
            L.body = 7; L.plot = plot; L.version = version;
            const Part pt = RotationPlot_PartAt(PartType::Macerator, { 3, 0, 0 }, 0);
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(pt, fp);
            std::vector<Int3> cells;
            for (const auto& c : fp) cells.push_back(c.first);
            L.machines.push_back({ 3, PartType::Macerator }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
            ApplyLayout(L);
        };
        // (#3839 C1b) Carry as the sim loop does: queue, drain, apply in fixed order.
        auto carry = [](uint64_t fb, uint32_t fp0, uint64_t tb, uint32_t tp) {
            Factory::MoveMachines(fb, fp0, tb, tp, { 3 });
            std::vector<MoveMachinesMsg> drained;
            {
                std::lock_guard<std::mutex> q(queueMutex);
                drained.swap(moveMachinesQueue);
            }
            ApplyMoveMachines(drained);
        };
        auto stones = [](uint32_t plot) {
            PlotSim* ps = FindPlot(7, plot);
            auto it = ps ? ps->byPart.find(3) : decltype(ps->byPart.end()){};
            if (!ps || it == ps->byPart.end()) return -1;
            const Machine& m = ps->machines[it->second];
            return CountItems(m.in.data(), InSlots(m), tables.item("stone"));
        };

        layoutMacerator(92, 1);
        int buckets = 0;
        InsertInto(FindPlot(7, 92)->machines[FindPlot(7, 92)->byPart.at(3)], tables.item("stone"), 64, false, buckets);
        carry(7, 92, 7, 93);
        EXPECT_EQ(stones(92), 0) << "the source's macerator left a husk";
        EXPECT_TRUE(refunds.empty()) << "carried machines are not refunded";
        layoutMacerator(93, 1);
        EXPECT_EQ(stones(93), 64) << "the macerator arrived with its stone";
        // v2 on (7, 92): no machines at all.
        {
            LayoutMsg L{};
            L.body = 7; L.plot = 92; L.version = 2;
            ApplyLayout(L);
        }
        EXPECT_TRUE(refunds.empty()) << "an empty layout refunds nothing";
        carry(7, 93, 7, 92);
        layoutMacerator(92, 3);
        EXPECT_EQ(stones(92), 64) << "the macerator came back with its stone";
        EXPECT_TRUE(pendingMoved.empty()) << "everything carried arrived";
        return std::pair<uint64_t, uint64_t>{ StateHash(*FindPlot(7, 92)), StateHash(*FindPlot(7, 93)) };
    };
    const std::pair<uint64_t, uint64_t> first = run(), second = run();
    EXPECT_EQ(second.first, first.first) << "(7, 92) the same on both runs";
    EXPECT_EQ(second.second, first.second) << "(7, 93) the same on both runs";
}

// (#3839) Reset drops parked carried state: a layout at the same (body, plot, part) after Reset starts empty.
TEST(Factory, AResetDropsParkedCarriedMachines) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear(); pendingMoved.clear();
    LayoutMsg L{};
    L.body = 7; L.plot = 92; L.version = 1;
    const Part pt = RotationPlot_PartAt(PartType::Macerator, { 3, 0, 0 }, 0);
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(pt, fp);
    std::vector<Int3> cells;
    for (const auto& c : fp) cells.push_back(c.first);
    L.machines.push_back({ 3, PartType::Macerator }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
    ApplyLayout(L);
    int buckets = 0;
    InsertInto(FindPlot(7, 92)->machines[FindPlot(7, 92)->byPart.at(3)], tables.item("stone"), 64, false, buckets);
    // Carry it as the sim loop does: queue, drain, park in pendingMoved.
    Factory::MoveMachines(7, 92, 7, 93, { 3 });
    std::vector<MoveMachinesMsg> drained;
    { std::lock_guard<std::mutex> q(queueMutex); drained.swap(moveMachinesQueue); }
    ApplyMoveMachines(drained);
    ASSERT_FALSE(pendingMoved.empty()) << "the macerator's state is parked under (7, 93, 3)";
    Factory::Reset(); // a new world
    EXPECT_TRUE(pendingMoved.empty()) << "Reset drops the parked state";
    LayoutMsg L2{};
    L2.body = 7; L2.plot = 93; L2.version = 1;
    L2.machines.push_back({ 3, PartType::Macerator }); L2.machineCells.push_back(cells); L2.machineVariant.push_back("");
    ApplyLayout(L2);
    PlotSim* ps = FindPlot(7, 93);
    ASSERT_TRUE(ps) << "the new layout made its plot";
    auto it = ps->byPart.find(3);
    ASSERT_TRUE(it != ps->byPart.end()) << "the macerator is at part 3";
    const Machine& m = ps->machines[it->second];
    EXPECT_EQ(CountItems(m.in.data(), InSlots(m), tables.item("stone")), 0) << "it starts empty, not with the old world's stone";
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear(); pendingMoved.clear();
    { std::lock_guard<std::mutex> q(queueMutex); resetRequested = false; }
}

// (#3839) A save right after a lift or a landing, before any tick or layout, holds the carried contents once, under the
// body that has the machine then.
TEST(Factory, ASaveRightAfterAMoveKeepsTheCarriedContents) {
    LoadRecipes();
    Factory::Reset();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear(); pendingMoved.clear();
    LayoutMsg L{};
    L.body = 7; L.plot = 92; L.version = 1;
    const Part pt = RotationPlot_PartAt(PartType::Macerator, { 3, 0, 0 }, 0);
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(pt, fp);
    std::vector<Int3> cells;
    for (const auto& c : fp) cells.push_back(c.first);
    L.machines.push_back({ 3, PartType::Macerator }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
    ApplyLayout(L);
    int buckets = 0;
    InsertInto(FindPlot(7, 92)->machines[FindPlot(7, 92)->byPart.at(3)], tables.item("stone"), 64, false, buckets);
    auto saved = [](uint64_t body) {
        FILE* f = UnitTest::ScratchFile();
        Factory::Save(f, body);
        rewind(f);
        const std::vector<std::string> lines = Factory::ReadSaved(f);
        fclose(f);
        int withStone = 0;
        for (const std::string& l : lines) withStone += l.find("stone 64") != std::string::npos ? 1 : 0;
        return std::pair<int, int>{ (int)lines.size(), withStone };
    };
    Factory::MoveMachines(7, 92, 8, 1, { 3 }); // the lift
    EXPECT_EQ(saved(8), (std::pair<int, int>{ 1, 1 }));
    EXPECT_EQ(saved(7), (std::pair<int, int>{ 0, 0 })) << "the husk is not saved";
    Factory::MoveMachines(8, 1, 7, 92, { 3 }); // the landing, the moving plot never laid out
    EXPECT_EQ(saved(7), (std::pair<int, int>{ 1, 1 }));
    EXPECT_EQ(saved(8), (std::pair<int, int>{ 0, 0 }));
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingMoved.clear();
    { std::lock_guard<std::mutex> q(queueMutex); resetRequested = false; }
}

// (#5485) A lift and a put-back that reach the sim in one tick, with a layout from before the lift still queued: the
// machine keeps what it held, and nothing is refunded.
TEST(Factory, ALayoutQueuedBeforeALiftDoesNotTakeTheCarriedContents) {
    LoadRecipes();
    Factory::Reset();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear(); pendingMoved.clear();
    const Part pt = RotationPlot_PartAt(PartType::Macerator, { 3, 0, 0 }, 0);
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(pt, fp);
    std::vector<Int3> cells;
    for (const auto& c : fp) cells.push_back(c.first);
    LayoutMsg full{};
    full.body = 7; full.plot = 92; full.version = 1;
    full.machines.push_back({ 3, PartType::Macerator }); full.machineCells.push_back(cells); full.machineVariant.push_back("");
    ApplyLayout(full);
    int buckets = 0;
    InsertInto(FindPlot(7, 92)->machines[FindPlot(7, 92)->byPart.at(3)], tables.item("stone"), 64, false, buckets);
    LayoutMsg lifted{}; // the plot without the machine
    lifted.body = 7; lifted.plot = 92; lifted.version = 3;
    LayoutMsg moving = full;
    moving.body = 8; moving.plot = 1;
    auto queue = [](const LayoutMsg& L) { std::lock_guard<std::mutex> q(queueMutex); layoutQueue.push_back(L); };
    queue(full); // sent before the lift, not yet taken by the sim
    Factory::MoveMachines(7, 92, 8, 1, { 3 });
    queue(lifted);
    queue(moving);
    Factory::MoveMachines(8, 1, 7, 92, { 3 });
    Factory::DropPlot(8, 1);
    queue(full);
    std::vector<LayoutMsg> layouts;
    std::vector<MoveMachinesMsg> moves;
    std::vector<std::pair<uint64_t, uint32_t>> drops;
    { std::lock_guard<std::mutex> q(queueMutex); layouts.swap(layoutQueue); moves.swap(moveMachinesQueue); drops.swap(dropPlotQueue); resetRequested = false; }
    ApplyCarried(moves, drops, layouts);
    PlotSim* ps = FindPlot(7, 92);
    ASSERT_TRUE(ps);
    const Machine& m = ps->machines[ps->byPart.at(3)];
    EXPECT_EQ(CountItems(m.in.data(), InSlots(m), tables.item("stone")), 64);
    EXPECT_TRUE(refunds.empty()) << "nothing goes back to the player";
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear(); pendingMoved.clear();
}

// (#1734) The rotation-age machines on shaft power: the trip hammer hammers blooms into ingots, the mixer stirs copper and
// tin (dust or crushed ore) 3 to 1 into bronze dust. Each on its own motor (64 RPM, over the mixer's 32 RPM minimum).
TEST(Factory, ATripHammerWorksBloomsAndAMixerMakesBronzeDust) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L{};
    L.body = 7; L.plot = 91; L.version = 1;
    int part = 0;
    const int xAxis = RotationPlot_OrientFor({ 1, 0, 0 });
    auto add = [&](PartType t, Int3 at, int orient = 0) {
        const Part pt = RotationPlot_PartAt(t, at, orient);
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(pt, fp);
        if (IsMachine(t)) {
            std::vector<Int3> cells;
            for (const auto& c : fp) cells.push_back(c.first);
            L.machines.push_back({ part, t }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
        }
        RotationPartMsg rm;
        if (RotationPlot_Describe(pt, part, rm)) L.rotation.push_back(rm);
        return part++;
    };
    int machine[3], gen[3];
    const PartType kinds[3] = { PartType::TripHammer, PartType::Mixer, PartType::Mixer };
    for (int i = 0; i < 3; ++i) { // one line each: generator, cable, motor, shaft, machine
        const int z = 10 * i;
        gen[i] = add(PartType::Generator, { 0, 0, z });
        L.cables.push_back({ 2, 0, z });
        add(PartType::Motor, { 3, 0, z });
        add(PartType::Shaft, { 5, 0, z }, xAxis);
        machine[i] = add(kinds[i], { 6, 0, z });
    }
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(7, 91);
    auto M = [&](int p) -> Machine& { return ps.machines[ps.byPart.at(p)]; };
    int buckets = 0;
    for (int i = 0; i < 3; ++i) InsertInto(M(gen[i]), tables.item("coal"), 16, true, buckets);
    InsertInto(M(machine[0]), tables.item("iron_bloom"), 4, false, buckets);
    InsertInto(M(machine[1]), tables.item("copper_dust"), 3, false, buckets);
    InsertInto(M(machine[1]), tables.item("tin_dust"), 1, false, buckets);
    InsertInto(M(machine[2]), tables.item("copper_crushed"), 3, false, buckets);
    InsertInto(M(machine[2]), tables.item("tin_crushed"), 1, false, buckets);
    long long made = 0; int active = 0;
    for (int t = 0; t < 1200; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(M(machine[0]).out, kSlots, tables.item("iron_ingot")), 4) << "the trip hammer worked all 4 blooms (80 ticks each)";
    EXPECT_EQ(CountItems(M(machine[1]).out, kSlots, tables.item("bronze_dust")), 4) << "copper and tin dust 3:1 -> 4 bronze dust";
    EXPECT_EQ(CountItems(M(machine[2]).out, kSlots, tables.item("bronze_dust")), 4) << "crushed copper and tin 3:1 -> 4 bronze dust";
}

// (#1734 PR 2) The rotary sieve's outputs by chance ("iron_ore 8%") come from the machine's carried hundredths: 12 gravel
// carry 96 hundredths of an iron ore and give none, the 13th gives the first; every 100 gravel give exactly 8 iron, 6 copper
// and 4 tin ore with their 100 sand, and nothing is left carried.
TEST(Factory, ARotarySieveGivesItsChanceOutputsExactly) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L{};
    L.body = 7; L.plot = 92; L.version = 1;
    int part = 0;
    auto add = [&](PartType t, Int3 at, int orient = 0) {
        const Part pt = RotationPlot_PartAt(t, at, orient);
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(pt, fp);
        if (IsMachine(t)) {
            std::vector<Int3> cells;
            for (const auto& c : fp) cells.push_back(c.first);
            L.machines.push_back({ part, t }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
        }
        RotationPartMsg rm;
        if (RotationPlot_Describe(pt, part, rm)) L.rotation.push_back(rm);
        return part++;
    };
    const int gen = add(PartType::Generator, { 0, 0, 0 });
    L.cables.push_back({ 2, 0, 0 });
    add(PartType::Motor, { 3, 0, 0 });
    add(PartType::Shaft, { 5, 0, 0 }, RotationPlot_OrientFor({ 1, 0, 0 }));
    const int sieve = add(PartType::RotarySieve, { 6, 0, 0 });
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(7, 92);
    Machine& m = ps.machines[ps.byPart.at(sieve)];
    int buckets = 0;
    InsertInto(ps.machines[ps.byPart.at(gen)], tables.item("coal"), 64, true, buckets);
    const int gravel = tables.item("gravel"), sand = tables.item("sand"), iron = tables.item("iron_ore");
    long long made = 0; int active = 0;
    auto runUntil = [&](int sandWanted) { for (int t = 0; t < 20000 && CountItems(m.out, kSlots, sand) < sandWanted; ++t) TickPlot(ps, 1, made, active); };
    InsertInto(m, gravel, 12, false, buckets);
    runUntil(12);
    ASSERT_EQ(CountItems(m.out, kSlots, sand), 12) << "12 gravel sifted";
    EXPECT_EQ(CountItems(m.out, kSlots, iron), 0) << "12 x 8% = 0.96 of one: no iron ore yet";
    EXPECT_EQ(m.chanceCarry[iron], 96 * kChanceUnit / 100);
    InsertInto(m, gravel, 88, false, buckets);
    runUntil(100);
    ASSERT_EQ(CountItems(m.out, kSlots, sand), 100);
    EXPECT_EQ(CountItems(m.out, kSlots, iron), 8) << "8% of 100 gravel";
    EXPECT_EQ(CountItems(m.out, kSlots, tables.item("copper_ore")), 6);
    EXPECT_EQ(CountItems(m.out, kSlots, tables.item("tin_ore")), 4);
    EXPECT_TRUE(m.chanceCarry.empty()) << "100 gravel leave nothing carried";
}

// (#1734 PR 3) The rotary pump makes a water unit (0.5 m^3) in 500 ticks at its rated 32 RPM (20 L/s); on a motor's 64 RPM
// twice as fast, so two units in 500 ticks and none before 250; and the units it holds are what waterworks may lift.
TEST(Factory, ARotaryPumpMakesWaterAtItsShaftSpeed) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L{};
    L.body = 7; L.plot = 93; L.version = 1;
    int part = 0;
    auto add = [&](PartType t, Int3 at, int orient = 0) {
        const Part pt = RotationPlot_PartAt(t, at, orient);
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(pt, fp);
        if (IsMachine(t)) {
            std::vector<Int3> cells;
            for (const auto& c : fp) cells.push_back(c.first);
            L.machines.push_back({ part, t }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
        }
        RotationPartMsg rm;
        if (RotationPlot_Describe(pt, part, rm)) L.rotation.push_back(rm);
        return part++;
    };
    const int gen = add(PartType::Generator, { 0, 0, 0 });
    L.cables.push_back({ 2, 0, 0 });
    add(PartType::Motor, { 3, 0, 0 });
    add(PartType::Shaft, { 5, 0, 0 }, RotationPlot_OrientFor({ 1, 0, 0 }));
    const int pump = add(PartType::RotaryPump, { 6, 0, 0 });
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(7, 93);
    Machine& m = ps.machines[ps.byPart.at(pump)];
    int buckets = 0;
    InsertInto(ps.machines[ps.byPart.at(gen)], tables.item("coal"), 64, true, buckets);
    const int water = tables.item("water");
    long long made = 0; int active = 0;
    int firstAt = -1;
    for (int t = 1; t <= 500; ++t) {
        TickPlot(ps, 1, made, active);
        if (firstAt < 0 && CountItems(m.out, kSlots, water) > 0) firstAt = t;
    }
    EXPECT_EQ(ps.rot.SpeedMilli(pump) / 1000, 64) << "the motor's 64 RPM";
    EXPECT_GE(firstAt, 250) << "no water before 250 ticks at twice its rated speed";
    EXPECT_LE(firstAt, 260) << "the first unit soon after (the motor's spin-up)";
    EXPECT_GE(CountItems(m.out, kSlots, water), 1);
    EXPECT_LE(CountItems(m.out, kSlots, water), 2) << "20 L/s at 32 RPM: at most 2 units (1 m^3) at 64 RPM in 25 s";
}

// (#1261, S1) A plot that leaves "near" measures for 60 s on the 20-tick step, then enters Summary with caps from what each
// machine crafted; a player's insert while far measures again; coming near ticks every tick; SUMMARY=0 never leaves the
// 20-tick step.
TEST(Factory, AFarPlotMeasuresThenEntersSummaryWithItsCaps) {
    LoadRecipes();
    const bool was = summaryOn;
    for (const bool on : { true, false }) {
        summaryOn = on;
        plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
        std::vector<std::array<int, 4>> parts;
        ApplyLayout(TestChains(1, 10, parts));
        PlotSim& ps = *FindPlot(7, 1);
        for (size_t g = 0; g < parts.size(); ++g) { // fed groups, every third starved (as RunChains)
            int buckets = 0;
            InsertInto(ps.machines[ps.byPart.at(parts[g][0])], tables.item("coal"), 16, false, buckets);
            if (g % 3 == 2) continue;
            InsertInto(ps.machines[ps.byPart.at(parts[g][1])], tables.item("stone"), 32, false, buckets);
        }
        long long made = 0; int active = 0, steps = 0;
        auto tick = [&](long long t) { UpdateMode(ps, t); if (const int s = StepOf(ps, 0, t)) { TickPlot(ps, s, made, active); ++steps; } };
        SetNear(ps, false, 0);
        EXPECT_EQ(ps.mode, PlotSim::Mode::Measuring);
        for (long long t = 0; t < kMeasureTicks; ++t) tick(t);
        EXPECT_EQ(steps, (int)(kMeasureTicks / kTicksPerSecond)) << "measuring: one 20-tick step a second";
        tick(kMeasureTicks);
        if (!on) { EXPECT_EQ(ps.mode, PlotSim::Mode::Measuring) << "SUMMARY=0: today's far step forever"; continue; }
        ASSERT_EQ(ps.mode, PlotSim::Mode::Summary);
        const Machine& fed = ps.machines[ps.byPart.at(parts[0][1])];
        const Machine& starved = ps.machines[ps.byPart.at(parts[2][1])];
        ASSERT_EQ(fed.capPerWindow.size(), 1u);
        const int cap = fed.capPerWindow.begin()->second;
        EXPECT_GE(cap, 10) << "a fed macerator: 100 ticks a craft, ~12 in a minute";
        EXPECT_LE(cap, 12);
        EXPECT_TRUE(starved.capPerWindow.empty()) << "a starved one made nothing, so it has no cap";
        // (this loop does not advance it: only the sim loop and the oracle do) - nothing ticks it either
        const uint64_t before = StateHash(ps);
        const int stepsBefore = steps;
        for (long long t = kMeasureTicks + 1; t < kMeasureTicks + 200; ++t) tick(t);
        EXPECT_EQ(steps, stepsBefore);
        EXPECT_EQ(StateHash(ps), before);
        BeginMeasuring(ps, kMeasureTicks + 200); // what a player's insert while far does
        EXPECT_EQ(ps.mode, PlotSim::Mode::Measuring);
        EXPECT_TRUE(ps.machines[ps.byPart.at(parts[0][1])].crafts.empty()) << "a new window";
        SetNear(ps, true, kMeasureTicks + 201);
        EXPECT_EQ(ps.mode, PlotSim::Mode::Near);
        EXPECT_EQ(StepOf(ps, 0, kMeasureTicks + 202), 1);
    }
    summaryOn = was;
    plots.clear(); plotIndexDirty = true;
}

// (#2691) An empty server's pause ends with SkipTicks: the clock jumps without ticks; a summary plot keeps lastAdvance and its
// next advance makes the skipped minute's crafts by rates; a measuring window moves with the clock.
TEST(Factory, SkipTicksLetsASummaryPlotCatchUpAndMovesAMeasuringWindow) {
    LoadRecipes();
    const bool was = summaryOn;
    summaryOn = true;
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    std::vector<std::array<int, 4>> parts;
    ApplyLayout(TestChains(1, 10, parts));
    PlotSim& ps = *FindPlot(7, 1);
    for (size_t g = 0; g < parts.size(); ++g) {
        int buckets = 0;
        InsertInto(ps.machines[ps.byPart.at(parts[g][0])], tables.item("coal"), 16, false, buckets);
        InsertInto(ps.machines[ps.byPart.at(parts[g][1])], tables.item("stone"), 40, false, buckets);
    }
    long long made = 0; int active = 0;
    SetNear(ps, false, 0);
    for (long long t = 0; t <= kMeasureTicks; ++t) { UpdateMode(ps, t); if (const int s = StepOf(ps, 0, t)) TickPlot(ps, s, made, active); }
    ASSERT_EQ(ps.mode, PlotSim::Mode::Summary);
    const Machine& fed = ps.machines[ps.byPart.at(parts[0][1])];
    ASSERT_EQ(fed.capPerWindow.size(), 1u);
    const int cap = fed.capPerWindow.begin()->second; // crafts a minute
    const int stone = tables.item("stone");
    const int stoneBefore = CountItems(fed.in.data(), InSlots(fed), stone);
    const long long count0 = tickCount.load(), taken0 = ticksTaken.load();
    tickCount = kMeasureTicks; ticksTaken = kMeasureTicks;
    Factory::SkipTicks(kCapTicks); // a minute paused
    EXPECT_EQ(tickCount.load(), kMeasureTicks + kCapTicks);
    EXPECT_EQ(ticksTaken.load(), tickCount.load()) << "the lockstep wait compares them";
    EXPECT_EQ(ps.lastAdvance, kMeasureTicks) << "a summary plot catches up on its next advance, not in the skip";
    AdvanceSummary(ps, ps.lastAdvance, tickCount.load());
    const int used = stoneBefore - CountItems(fed.in.data(), InSlots(fed), stone);
    EXPECT_GE(used, cap - 1) << "the skipped minute's crafts at the plot's cap (" << cap << " a minute)";
    EXPECT_LE(used, cap + 1);
    BeginMeasuring(ps, tickCount.load());
    const long long since = ps.modeSince;
    Factory::SkipTicks(500);
    EXPECT_EQ(ps.modeSince, since + 500) << "a measuring window does not count the pause";
    tickCount = count0; ticksTaken = taken0;
    summaryOn = was;
    plots.clear(); plotIndexDirty = true;
}

// ---- (#1261, S2) The oracle (the factory doc, section 3): the summary never makes more than the full sim ----
namespace {
struct OraclePart { PartType type; int x, z; };
LayoutMsg OracleLayout(uint32_t plotId, const std::vector<OraclePart>& machines, const std::vector<Int3>& conveyors, const std::vector<Int3>& cables, const std::vector<uint8_t>* hatches = nullptr) {
    LayoutMsg L{};
    L.body = 9; L.plot = plotId; L.version = 1;
    for (size_t i = 0; i < machines.size(); ++i) {
        std::vector<Int3> cells;
        for (int dz = 0; dz < 2; ++dz) for (int dy = 0; dy < 2; ++dy) for (int dx = 0; dx < 2; ++dx) cells.push_back({ machines[i].x + dx, dy, machines[i].z + dz });
        L.machines.push_back({ (int)i, machines[i].type }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
        L.machineHatch.push_back(hatches ? (*hatches)[i] : kHatchNone);
        L.machineTier.push_back(hatches && (*hatches)[i] == kHatchEnergy ? 0 : MachineTiers_PartTier(machines[i].type, 0, Def(machines[i].type).volts));
    }
    L.conveyors = conveyors; L.cables = cables;
    return L;
}
std::vector<Int3> Row(int x0, int x1, int z) { std::vector<Int3> r; for (int x = x0; x <= x1; ++x) r.push_back({ x, 0, z }); return r; }
// (#2211) Gems as a rare byproduct of crushing their host stone: each host stone's macerator recipe carries its gem by
// chance (a fraction of a percent: data, machine_recipes.txt), parsed in ten-thousandths, carried exactly, and saved.
TEST(Factory, HostStonesGiveTheirGemsAsARareByproduct) {
    LoadRecipes();
    const std::pair<const char*, const char*> hosts[] = { { "granite", "amethyst" }, { "marble", "ruby" }, { "basalt", "sapphire" }, { "limestone", "emerald" } };
    for (const auto& [stone, gem] : hosts) {
        const Recipe* found = nullptr;
        for (int ri : recipesOf[(int)PartType::Macerator]) {
            const Recipe& r = tables.recipes[ri];
            if (r.in.size() == 1 && r.in[0].item == tables.item(stone)) found = &r;
        }
        ASSERT_TRUE(found) << stone << ": a macerator recipe";
        int units = 0;
        for (const Stack& s : found->chance) if (s.item == tables.item(gem)) units = s.count;
        EXPECT_GT(units, 0) << stone << " gives " << gem << " by chance";
        EXPECT_LT(units, kChanceUnit / 100) << gem << " is rarer than 1% a stone: formations stay the main source";
    }
    // A macerator on granite: the stone that completes a whole amethyst gives it, none before.
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear();
    const LayoutMsg layout = OracleLayout(31, { { PartType::Generator, 0, 0 }, { PartType::Macerator, 3, 0 } }, {}, Row(0, 4, -1));
    ApplyLayout(layout);
    PlotSim& ps = *FindPlot(9, 31);
    Machine& m = ps.machines[ps.byPart.at(1)];
    int b = 0;
    InsertInto(ps.machines[ps.byPart.at(0)], tables.item("coal"), 64, true, b);
    const int granite = tables.item("granite"), amethyst = tables.item("amethyst"), sand = tables.item("sand");
    int unitsPer = 0;
    for (int ri : recipesOf[(int)PartType::Macerator]) {
        const Recipe& rr = tables.recipes[ri];
        if (rr.in.size() == 1 && rr.in[0].item == granite) for (const Stack& s : rr.chance) if (s.item == amethyst) unitsPer = s.count;
    }
    ASSERT_GT(unitsPer, 0);
    const int stones = (kChanceUnit + unitsPer - 1) / unitsPer; // the first stone that pays a whole gem
    long long made = 0; int active = 0;
    int crushed = 0, gemsAt = -1;
    for (int t = 0; t < 2000000 && crushed < stones; ++t) {
        if (CountItems(m.in.data(), InSlots(m), granite) == 0) InsertInto(m, granite, 1, false, b); // one at a time: count each
        TickPlot(ps, 1, made, active);
        const int s = CountItems(m.out, kSlots, sand);
        if (s > 0) { crushed += s / 2; TakeItems(m.out, kSlots, sand, s); } // (the sand taken away: room)
        if (gemsAt < 0 && CountItems(m.out, kSlots, amethyst) > 0) gemsAt = crushed;
    }
    ASSERT_EQ(crushed, stones);
    EXPECT_EQ(gemsAt, stones) << "the first amethyst comes with the stone that completes a whole one, not before";
    EXPECT_EQ(CountItems(m.out, kSlots, amethyst), 1);
    plots.clear(); plotIndexDirty = true;
}


// Six plots: (1) a steady chain, chest of stone -> macerator -> chest; (2) a power-limited line, one generator for six
// macerators wanting 48 EU/t of its 32, their ore in their own slots (which run dry: an event); (3) a chest with only 20
// stone (it runs dry: an event); (4) a hand-fed furnace with no conveyor; (5) a maker with no drain: its output slots fill
// and it stops; (6) a formed structure: a multiblock macerator. Totals made per plot and item over `ticks`.
// far: the plots run near for 2 minutes, then leave "near", measure for 60 s, and advance by the summary every 10 s.
// maceratorTicks > 0 (#1403): every macerator recipe takes that many ticks (long crafts against the measuring window)
std::vector<std::map<std::string, long long>> OracleRun(bool far, long long ticks, int maceratorTicks = 0) {
    LoadRecipes();
    std::vector<std::pair<Recipe*, int>> restore; // (the tables outlive the test: LoadRecipes doesn't reload them)
    if (maceratorTicks > 0) for (Recipe& r : tables.recipes) if (r.machine == PartType::Macerator) { restore.push_back({ &r, r.ticks }); r.ticks = maceratorTicks; }
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    const std::vector<Int3> cable12 = Row(0, 12, -1);
    ApplyLayout(OracleLayout(1, { { PartType::Generator, 0, 0 }, { PartType::Chest, 3, 0 }, { PartType::Macerator, 6, 0 }, { PartType::Chest, 9, 0 } }, Row(3, 10, 2), Row(0, 7, -1)));
    ApplyLayout(OracleLayout(2, { { PartType::Generator, 0, 0 }, { PartType::Macerator, 3, 0 }, { PartType::Macerator, 6, 0 }, { PartType::Macerator, 9, 0 },
                                  { PartType::Macerator, 12, 0 }, { PartType::Macerator, 15, 0 }, { PartType::Macerator, 18, 0 } }, {}, Row(0, 19, -1)));
    ApplyLayout(OracleLayout(3, { { PartType::Generator, 0, 0 }, { PartType::Chest, 3, 0 }, { PartType::Macerator, 6, 0 }, { PartType::Chest, 9, 0 } }, Row(3, 10, 2), Row(0, 7, -1)));
    ApplyLayout(OracleLayout(4, { { PartType::Generator, 0, 0 }, { PartType::Furnace, 3, 0 } }, {}, Row(0, 4, -1)));
    ApplyLayout(OracleLayout(5, { { PartType::Generator, 0, 0 }, { PartType::Macerator, 3, 0 } }, {}, Row(0, 4, -1)));
    // (6) a formed structure: a multiblock macerator, stone in its item hatch, EU through its energy hatch (#1763)
    const std::vector<uint8_t> hatches6 = { kHatchNone, kHatchEnergy, kHatchItemIn, kHatchItemOut, kHatchNone };
    LayoutMsg::Structure st6; st6.controller = 4; st6.machine = PartType::Macerator; st6.hatches = { 2, 3, 1 };
    st6.tier = MachineTiers_PartTier(PartType::Macerator, 0, Def(PartType::Macerator).volts);
    LayoutMsg L6 = OracleLayout(6, { { PartType::Generator, 0, 0 }, { PartType::MbHatch, 3, 0 }, { PartType::MbHatch, 6, 0 }, { PartType::MbHatch, 9, 0 }, { PartType::MbController, 12, 0 } }, {}, Row(0, 14, -1), &hatches6);
    L6.structures = { st6 };
    ApplyLayout(L6);
    std::vector<PlotSim*> all;
    for (uint32_t p = 1; p <= 6; ++p) all.push_back(FindPlot(9, p));
    int b = 0;
    auto put = [&](PlotSim& ps, int part, const char* item, int n, bool fuel = false) { InsertInto(ps.machines[ps.byPart.at(part)], tables.item(item), n, fuel, b); };
    put(*all[0], 0, "coal", 64, true); put(*all[0], 1, "stone", 640);
    put(*all[1], 0, "coal", 64, true); for (int k = 1; k <= 6; ++k) put(*all[1], k, "iron_ore", 64);
    put(*all[2], 0, "coal", 64, true); put(*all[2], 1, "stone", 20);
    put(*all[3], 0, "coal", 64, true); put(*all[3], 1, "sand", 64);
    put(*all[4], 0, "coal", 64, true); put(*all[4], 1, "stone", 640);
    put(*all[5], 0, "coal", 64, true); put(*all[5], 2, "stone", 640);
    long long madeAll = 0; int active = 0;
    constexpr long long kWarm = (2 * 60 + 7) * kTicksPerSecond; // B runs near for 2 min 7 s (not on a 30 s bucket boundary), then the player leaves
    for (long long t = 0; t < ticks; ++t)
        for (size_t i = 0; i < all.size(); ++i) {
            PlotSim& ps = *all[i];
            if (far && t == kWarm) SetNear(ps, false, t);
            if (ps.mode == PlotSim::Mode::Near) RotateNearBuckets(ps, t);
            UpdateMode(ps, t);
            if (ps.mode == PlotSim::Mode::Summary && (t + (long long)i) % kAdvanceEvery == 0) { AdvanceSummary(ps, ps.lastAdvance, t); ps.lastAdvance = t; }
            if (const int s = StepOf(ps, i, t)) TickPlot(ps, s, madeAll, active);
        }
    std::vector<std::map<std::string, long long>> made(all.size());
    for (size_t i = 0; i < all.size(); ++i) {
        PlotSim& ps = *all[i];
        if (ps.mode == PlotSim::Mode::Summary) AdvanceSummary(ps, ps.lastAdvance, ticks);
        for (const auto& [item, s] : ps.stats.items) if (s.made.total + s.made.acc > 0) made[i][tables.name(item)] = s.made.total + s.made.acc;
    }
    plots.clear(); plotIndexDirty = true;
    for (const auto& [r, t] : restore) r->ticks = t;
    return made;
}
} // namespace

// (#1261) A plot that leaves "near" at any time after 30 s keeps the caps of its last 30-60 s near (the first version kept
// them only when leaving exactly on a 30 s boundary: the in-game run used the measuring window alone and made 82.5%).
TEST(Factory, LeavingNearAtAnyTimeKeepsTheNearCaps) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    ApplyLayout(OracleLayout(1, { { PartType::Generator, 0, 0 }, { PartType::Chest, 3, 0 }, { PartType::Macerator, 6, 0 }, { PartType::Chest, 9, 0 } }, Row(3, 10, 2), Row(0, 7, -1)));
    PlotSim& ps = *FindPlot(9, 1);
    int b = 0;
    InsertInto(ps.machines[ps.byPart.at(0)], tables.item("coal"), 64, true, b);
    InsertInto(ps.machines[ps.byPart.at(1)], tables.item("stone"), 640, false, b);
    long long made = 0; int active = 0;
    for (long long t = 0; t < (60 + 13) * kTicksPerSecond; ++t) { RotateNearBuckets(ps, t); TickPlot(ps, 1, made, active); } // 1 min 13 s near
    SetNear(ps, false, (60 + 13) * kTicksPerSecond);
    const Machine& mac = ps.machines[ps.byPart.at(2)];
    ASSERT_FALSE(mac.nearCap.empty()) << "the macerator's near caps are kept";
    EXPECT_GE(mac.nearCap.begin()->second, 11) << "12 crafts a minute near (100 ticks a craft), at least 11";
    EXPECT_GT(ps.machines[ps.byPart.at(0)].nearEuCap, 0) << "and the generator's EU";
    plots.clear(); plotIndexDirty = true;
}

TEST(Factory, TheSummaryNeverMakesMoreThanTheFullSimAndNotMuchLess) {
    const bool was = summaryOn;
    summaryOn = true;
    constexpr long long kTicks = 10 * 60 * kTicksPerSecond; // 10 minutes (the doc's oracle)
    const auto full = OracleRun(false, kTicks), summary = OracleRun(true, kTicks);
    summaryOn = was;
    const char* names[] = { "steady chain", "power-limited line", "dry input chest", "hand-fed furnace", "undrained maker", "formed structure" };
    for (size_t p = 0; p < full.size(); ++p) {
        EXPECT_FALSE(full[p].empty()) << names[p] << ": the full sim makes something";
        for (const auto& [item, a] : full[p]) {
            const long long bsum = summary[p].count(item) ? summary[p].at(item) : 0;
            printf("oracle: %-18s %-14s full %5lld  summary %5lld  (%.1f%%)\n", names[p], item.c_str(), a, bsum, 100.0 * bsum / std::max(1LL, a));
            EXPECT_LE(bsum, a) << names[p] << ", " << item << ": the summary may never make more than the full sim";
            EXPECT_GE(bsum * 100, a * 85) << names[p] << ", " << item << ": full " << a << ", summary " << bsum << " (at least 85%)";
        }
        for (const auto& [item, bsum] : summary[p]) EXPECT_TRUE(full[p].count(item)) << names[p] << ": the summary made " << item << " the full sim never did";
    }
}

// (#1403) The same oracle with 300-tick macerator crafts (15 s: two to four in a 30-60 s window), as Progression's ladder
// had: the summary made one craft more per machine than the full sim on the power-limited line (450 vs 432). It may never.
TEST(Factory, TheSummaryNeverMakesMoreThanTheFullSimWithLongCrafts) {
    const bool was = summaryOn;
    summaryOn = true;
    constexpr long long kTicks = 10 * 60 * kTicksPerSecond;
    const auto full = OracleRun(false, kTicks, 300), summary = OracleRun(true, kTicks, 300);
    summaryOn = was;
    const char* names[] = { "steady chain", "power-limited line", "dry input chest", "hand-fed furnace", "undrained maker", "formed structure" }; // (one per oracle plot: the list ended at four and printf read past it on Windows)
    for (size_t p = 0; p < full.size(); ++p)
        for (const auto& [item, a] : full[p]) {
            const long long bsum = summary[p].count(item) ? summary[p].at(item) : 0;
            printf("oracle (300-tick crafts): %-18s %-14s full %5lld  summary %5lld\n", names[p], item.c_str(), a, bsum);
            EXPECT_LE(bsum, a) << names[p] << ", " << item << ": the summary may never make more than the full sim";
        }
}

// (#4872) AdvanceSummary on a plot of many separate stone -> macerator -> chest groups (each its own item net and power net;
// every third group's chest runs dry: events; every fourth generator gets one coal, enough since #6057). The results pinned
// are made/used per item and the plot's StateHash (re-pinned for #6057's carried fuel); `visits` counts the
// bucket entries the solve touches (only the visit() calls: a quadratic loop outside visit() would not show), which must
// grow with the groups, not with groups squared. `dense` extra groups each have one generator, three macerators and two
// chests on ONE item net and one power net (stone in both chests and in two of the macerators, only 2 coal for the
// generator in every other group), so several takers, tie-breaks, rounding remainders and shared chests are exercised.
namespace {
struct SumGroupsRun { std::string stats; uint64_t hash = 0; long long visits = 0; };
SumGroupsRun RunSummaryGroups(int groups, bool mixed, long long ticks, int dense = 0) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    std::vector<OraclePart> parts;
    std::vector<Int3> conveyors, cables;
    for (int g = 0; g < groups; ++g) {
        const int z = g * 6;
        parts.push_back({ PartType::Generator, 0, z }); parts.push_back({ PartType::Chest, 3, z });
        parts.push_back({ PartType::Macerator, 6, z }); parts.push_back({ PartType::Chest, 9, z });
        for (const Int3& c : Row(3, 10, z + 2)) conveyors.push_back(c);
        for (const Int3& c : Row(0, 7, z - 1)) cables.push_back(c);
    }
    for (int d = 0; d < dense; ++d) {
        const int z = (groups + d) * 6;
        parts.push_back({ PartType::Generator, 0, z }); parts.push_back({ PartType::Chest, 3, z });
        parts.push_back({ PartType::Macerator, 6, z }); parts.push_back({ PartType::Macerator, 9, z });
        parts.push_back({ PartType::Macerator, 12, z }); parts.push_back({ PartType::Chest, 15, z });
        for (const Int3& c : Row(3, 16, z + 2)) conveyors.push_back(c);
        for (const Int3& c : Row(0, 13, z - 1)) cables.push_back(c);
    }
    ApplyLayout(OracleLayout(41, parts, conveyors, cables));
    PlotSim& ps = *FindPlot(9, 41);
    int ri = -1;
    for (int i = 0; i < (int)tables.recipes.size() && ri < 0; ++i) { const Recipe& r = tables.recipes[i]; if (r.machine == PartType::Macerator && !r.in.empty() && r.in[0].item == tables.item("stone") && !r.out.empty()) ri = i; }
    EXPECT_GE(ri, 0);
    int b = 0;
    for (int g = 0; g < groups; ++g) {
        auto M = [&](int k) -> Machine& { return ps.machines[ps.byPart.at(g * 4 + k)]; };
        InsertInto(M(0), tables.item("coal"), mixed && g % 4 == 1 ? 1 : 64, true, b);
        InsertInto(M(1), tables.item("stone"), mixed && g % 3 == 0 ? 20 : 640, false, b);
        M(0).euCap = (long long)std::max(1, Def(PartType::Generator).euOut) * kCapTicks;
        M(2).capPerWindow[ri] = 12;
    }
    for (int d = 0; d < dense; ++d) {
        const int base = groups * 4 + d * 6;
        auto M = [&](int k) -> Machine& { return ps.machines[ps.byPart.at(base + k)]; };
        InsertInto(M(0), tables.item("coal"), d % 2 == 1 ? 2 : 64, true, b);
        InsertInto(M(1), tables.item("stone"), 300 + 37 * d, false, b);
        InsertInto(M(5), tables.item("stone"), 150 + 11 * d, false, b);
        InsertInto(M(2), tables.item("stone"), 40, false, b);
        InsertInto(M(4), tables.item("stone"), 7 + d, false, b);
        M(0).euCap = (long long)std::max(1, Def(PartType::Generator).euOut) * kCapTicks;
        M(2).capPerWindow[ri] = 12; M(3).capPerWindow[ri] = 12; M(4).capPerWindow[ri] = 9;
    }
    gSumVisits = 0;
    AdvanceSummary(ps, 0, ticks);
    SumGroupsRun r;
    r.visits = gSumVisits;
    for (const auto& [item, s] : ps.stats.items) r.stats += tables.name(item) + ":" + std::to_string(s.made.total + s.made.acc) + "/" + std::to_string(s.used.total + s.used.acc) + " ";
    r.hash = StateHash(ps);
    plots.clear(); plotIndexDirty = true;
    return r;
}
} // namespace

TEST(Factory, TheSummarySolveGivesTheSameResultsWithManyNets) {
    // (#6057 re-pinned: less coal, and every group now reaches its cap or runs out of stone; the old rounding starved them)
    const SumGroupsRun r = RunSummaryGroups(12, true, 5 * 60 * kTicksPerSecond);
    EXPECT_EQ(r.stats, std::string("coal:0/12 sand:1120/0 stone:0/560 ")) << "per-item made/used";
    EXPECT_EQ(r.hash, 15560912957413848513ull) << "the plot's StateHash";
    // the same plot plus 6 groups with several machines and two shared chests on one net
    const SumGroupsRun m = RunSummaryGroups(12, true, 5 * 60 * kTicksPerSecond, 6);
    EXPECT_EQ(m.stats, std::string("coal:0/24 sand:3100/0 stone:0/1550 ")) << "per-item made/used, with the multi-machine groups";
    EXPECT_EQ(m.hash, 14071704781469494962ull) << "the plot's StateHash, with the multi-machine groups";
}

// (counts only the visit() calls in the solve, see RunSummaryGroups: it cannot see a quadratic loop outside visit())
TEST(Factory, TheSummarySolveWorkGrowsLinearlyWithTheNets) {
    const long long a = RunSummaryGroups(20, false, 5 * 60 * kTicksPerSecond).visits;
    const long long b = RunSummaryGroups(40, false, 5 * 60 * kTicksPerSecond).visits;
    const long long c = RunSummaryGroups(80, false, 5 * 60 * kTicksPerSecond).visits;
    printf("summary solve visits: 20 groups %lld, 40 groups %lld, 80 groups %lld\n", a, b, c);
    EXPECT_GT(a, 0);
    EXPECT_LE(b * 10, a * 21) << "doubling the nets about doubles the work";
    EXPECT_LE(c * 10, b * 21);
}

// (#1763) The oracle with a formed structure: it enters the summary after measuring and still never makes more than the full sim.
TEST(Factory, TheSummaryNeverMakesMoreThanTheFullSimForAFormedStructure) {
    const bool was = summaryOn;
    summaryOn = true;
    constexpr long long kTicks = 5 * 60 * kTicksPerSecond; // (near 2 min 7 s, then 60 s measuring, then the summary)
    const auto full = OracleRun(false, kTicks), summary = OracleRun(true, kTicks);
    summaryOn = was;
    const size_t p = 5; // the sixth oracle plot: the formed structure
    ASSERT_EQ(full.size(), 6u);
    ASSERT_FALSE(full[p].empty()) << "the full sim makes something with the formed structure";
    for (const auto& [item, a] : full[p]) {
        const long long bsum = summary[p].count(item) ? summary[p].at(item) : 0;
        printf("oracle (formed structure): %-14s full %5lld  summary %5lld\n", item.c_str(), a, bsum);
        EXPECT_LE(bsum, a) << item << ": the summary may never make more than the full sim";
    }
}

// (#1266) Six 8 EU/t macerators on one 32 EU/t generator, near the player (1-tick steps): each gets 5 EU of 8 a tick. It
// stalled (5 / 8 = 0 ticks, every tick); now the share adds up, and the line runs at about 5/8 of its full speed.
TEST(Factory, AnOverloadedPowerNetSlowsItsMachinesNearThePlayerAndDoesNotStallThem) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    ApplyLayout(OracleLayout(2, { { PartType::Generator, 0, 0 }, { PartType::Macerator, 3, 0 }, { PartType::Macerator, 6, 0 }, { PartType::Macerator, 9, 0 },
                                  { PartType::Macerator, 12, 0 }, { PartType::Macerator, 15, 0 }, { PartType::Macerator, 18, 0 } }, {}, Row(0, 19, -1)));
    PlotSim& ps = *FindPlot(9, 2);
    int b = 0;
    InsertInto(ps.machines[ps.byPart.at(0)], tables.item("coal"), 64, true, b);
    for (int k = 1; k <= 6; ++k) InsertInto(ps.machines[ps.byPart.at(k)], tables.item("iron_ore"), 64, false, b);
    long long made = 0; int active = 0;
    constexpr long long kTicks = 2 * 60 * kTicksPerSecond;
    for (long long t = 0; t < kTicks; ++t) TickPlot(ps, 1, made, active);
    // (#996, ladder L4) the macerator's iron recipe from the table (2 ore -> 3 crushed in 150 ticks; it was 1 -> 2), unlimited power
    int craftTicks = 150, perCraft = 2;
    for (const auto& r : tables.recipes) if (r.machine == PartType::Macerator && !r.in.empty() && r.in[0].item == tables.item("iron_ore") && !r.out.empty()) { craftTicks = r.ticks; perCraft = r.out[0].count; break; }
    const long long full = kTicks / craftTicks * 6 * perCraft;
    // (each gets floor(8 x 32 / 48) = 5 EU of 8: 5/8 of full speed; a craft's last part-tick of EU is not carried over)
    EXPECT_GE(made * 100, full * 5 / 8 * 85) << "about 5/8 of the full rate (at least 85% of it): made " << made << " of " << full;
    EXPECT_LE(made, full * 32 / 48) << "and no more than the share allows";
    plots.clear(); plotIndexDirty = true;
}

// (#4866) A power net reuses its last max-flow solve while its inputs are identical. Compare a run that keeps the reuse against
// one that drops it every tick: the same EU made and used and the same machine states, with far fewer solves. The generator runs
// dry part way (its source amount changes: a wake) and the second run uses another cable layout (a rebuilt net).
namespace {
struct PowerCacheRun { long long used = 0, made = 0; int solves = 0; std::vector<int> received; };
PowerCacheRun RunPowerCache(uint32_t plotId, const std::vector<Int3>& cables, int ticks, bool dropCache, int gen0Coal = 2, bool secondGen = true) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    std::vector<OraclePart> parts = { { PartType::Generator, 1, 0 } };
    if (secondGen) parts.push_back({ PartType::Generator, 4, 0 });
    for (int k = 0; k < 8; ++k) parts.push_back({ PartType::Macerator, 7 + 3 * k, 0 });
    ApplyLayout(OracleLayout(plotId, parts, {}, cables));
    PlotSim& ps = *FindPlot(9, plotId);
    int b = 0;
    int gens = 0;
    for (Machine& m : ps.machines) {
        if (m.type == PartType::Generator) InsertInto(m, tables.item("coal"), gens++ == 0 ? gen0Coal : 64, true, b);
        else if (m.type == PartType::Macerator) InsertInto(m, tables.item("iron_ore"), 64, false, b);
    }
    long long made = 0; int active = 0;
    PowerCacheRun r;
    for (int t = 0; t < ticks; ++t) {
        if (dropCache) for (Net& n : ps.powerNets) n.flowKey.clear();
        TickPlot(ps, 1, made, active);
        for (const Machine& m : ps.machines) r.received.push_back(m.received);
    }
    for (const auto& kv : ps.stats.euUsed) r.used += kv.second.total + kv.second.acc;
    for (const auto& kv : ps.stats.euMade) r.made += kv.second.total + kv.second.acc;
    for (const Net& n : ps.powerNets) r.solves += n.flowSolves;
    plots.clear(); plotIndexDirty = true;
    return r;
}
}
TEST(Factory, APowerNetReusesItsFlowSolveWhileNothingChangesAndMatchesAFullSolve) {
    const int ticks = 3000;
    for (int layout = 0; layout < 2; ++layout) {
        const std::vector<Int3> cables = layout == 0 ? Row(0, 27, -1) : Row(0, 12, -1);
        const PowerCacheRun cached = RunPowerCache(9, cables, ticks, false);
        const PowerCacheRun full = RunPowerCache(9, cables, ticks, true);
        EXPECT_EQ(cached.used, full.used) << "layout " << layout;
        EXPECT_EQ(cached.made, full.made) << "layout " << layout;
        EXPECT_EQ(cached.received, full.received) << "layout " << layout << ": every machine got the same EU every tick";
        EXPECT_GT(full.made, 0);
        EXPECT_GE(full.solves, ticks) << "dropping the key solves every tick";
        EXPECT_LT(cached.solves * 4, full.solves) << "an unchanged net solves a few times, not every tick: " << cached.solves << " of " << full.solves;
        EXPECT_GE(cached.solves, 1) << "at least the first solve"; // (#5016) a craft restart no longer drops a sink for a tick, so the key need not change again in 3000 ticks
    }
}

// (#5016) The dry wake the test above no longer sees: with a single generator holding one coal, it really runs out
// inside the run, its source amount drops to 0 in the flow key, and the cached run must solve again and still match
// the full solve tick for tick. Red if the generator's empty state is left out of the source amount.
TEST(Factory, APowerNetSolvesAgainWhenAGeneratorRunsDryAndMatchesAFullSolve) {
    const int ticks = 3000;
    const PowerCacheRun cached = RunPowerCache(9, Row(0, 27, -1), ticks, false, 1, false);
    const PowerCacheRun full = RunPowerCache(9, Row(0, 27, -1), ticks, true, 1, false);
    EXPECT_EQ(cached.used, full.used);
    EXPECT_EQ(cached.made, full.made);
    EXPECT_EQ(cached.received, full.received) << "every machine got the same EU every tick";
    EXPECT_GT(full.made, 0);
    EXPECT_GE(full.solves, ticks) << "dropping the key solves every tick";
    EXPECT_LT(cached.solves * 4, full.solves) << "the dry wake solves again, not every tick: " << cached.solves << " of " << full.solves;
    EXPECT_GE(cached.solves, 2) << "the first solve, plus a wake when the only generator runs dry";
}

// (#1620 C2b) Cables carry what their copper allows (32 EU/t a path). Two LV generators (64 EU/t) and eight macerators wanting
// 64 EU/t in all: a straight line of cable carries 32 of it.
namespace {
struct CableRun { long long used = 0, made = 0; };
CableRun RunCableLine(uint32_t plotId, const std::vector<Int3>& cables, int ticks) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    std::vector<OraclePart> parts = { { PartType::Generator, 1, 0 }, { PartType::Generator, 4, 0 } };
    for (int k = 0; k < 8; ++k) parts.push_back({ PartType::Macerator, 7 + 3 * k, 0 });
    ApplyLayout(OracleLayout(plotId, parts, {}, cables));
    PlotSim& ps = *FindPlot(9, plotId);
    int b = 0;
    for (int k = 0; k < 2; ++k) InsertInto(ps.machines[ps.byPart.at(k)], tables.item("coal"), 64, true, b);
    for (int k = 2; k < 10; ++k) InsertInto(ps.machines[ps.byPart.at(k)], tables.item("iron_ore"), 64, false, b);
    long long made = 0; int active = 0;
    for (int t = 0; t < ticks; ++t) TickPlot(ps, 1, made, active);
    CableRun r;
    for (const auto& kv : ps.stats.euUsed) r.used += kv.second.total + kv.second.acc;
    for (const auto& kv : ps.stats.euMade) r.made += kv.second.total + kv.second.acc;
    plots.clear(); plotIndexDirty = true;
    return r;
}
} // namespace

// ---- (#4871) the item network pass: the takers table gives the old scan's results, and its work grows linearly ----
namespace {
// The pre-#4871 pass, kept as the reference: every source output against every machine after it, FeedOne on each.
bool ItemNetPassLegacy(PlotSim& ps, Net& net) {
    const int n = (int)net.machines.size();
    for (int s = 0; s < n; ++s) {
        Machine& src = ps.machines[net.machines[(net.rr + s) % n]];
        const bool chest = src.type == PartType::Chest;
        Stack* from = chest ? src.in.data() : src.out;
        const int fromN = chest ? kChestSlots : kSlots;
        for (int i = 0; i < fromN; ++i) {
            if (from[i].count <= 0 || !Plain(from[i])) continue;
            const int item = from[i].item;
            for (int d = 1; d < n; ++d) {
                Machine& dst = ps.machines[net.machines[(net.rr + s + d) % n]];
                if (&dst == &src || (chest && dst.type == PartType::Chest)) continue;
                ++net.feedTries;
                if (FeedOne(dst, item)) { TakeItems(from, fromN, item, 1); return true; }
            }
        }
    }
    return false;
}
// `n` machines in one row on one conveyor: macerators (stone, ore, some without power), chests holding mixed items, generators.
LayoutMsg ItemNetRow(uint32_t plotId, int n) {
    std::vector<OraclePart> parts;
    for (int k = 0; k < n; ++k) parts.push_back({ k % 5 == 3 ? PartType::Chest : k % 5 == 4 ? PartType::Generator : PartType::Macerator, 3 * k, 0 });
    return OracleLayout(plotId, parts, Row(0, 3 * n + 2, 2), Row(0, 3 * n + 2, -1));
}
void FillItemNetRow(PlotSim& ps, int n) {
    int b = 0;
    const int stone = tables.item("stone"), ore = tables.item("iron_ore"), coal = tables.item("coal"), sand = tables.item("sand");
    for (int k = 0; k < n; ++k) {
        Machine& m = ps.machines[ps.byPart.at(k)];
        if (k % 5 == 3) { AddItems(m.in.data(), kChestSlots, k % 2 ? sand : ore, 20 + k); AddItems(m.in.data(), kChestSlots, coal, 7); }
        else if (k % 5 == 4) InsertInto(m, coal, 30, true, b);
        else InsertInto(m, k % 2 ? stone : ore, 40, false, b);
    }
}
} // namespace

TEST(Factory, TheItemNetPassMovesTheSameItemsAsTheFullScan) {
    LoadRecipes();
    constexpr int n = 40, ticks = 600;
    uint64_t hash[2] = {}; long long made[2] = {};
    int moved[2] = {};
    for (int mode = 0; mode < 2; ++mode) {
        plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
        ApplyLayout(ItemNetRow(41, n));
        PlotSim& ps = *FindPlot(9, 41);
        ASSERT_EQ(ps.itemNets.size(), 1u) << "one network";
        ASSERT_EQ((int)ps.itemNets[0].machines.size(), n);
        FillItemNetRow(ps, n);
        itemNetLegacy = mode == 1;
        long long mk = 0; int active = 0;
        for (int t = 0; t < ticks; ++t) { TickPlot(ps, 1, mk, active); hash[mode] = hash[mode] * 1000003u + StateHash(ps); }
        itemNetLegacy = false;
        made[mode] = mk;
        for (const Machine& m : ps.machines) if (m.type == PartType::Chest) for (int i = 0; i < kChestSlots; ++i) moved[mode] += m.in[i].count; // all the chests hold
    }
    plots.clear(); plotIndexDirty = true;
    EXPECT_GT(made[0], 0) << "the row works";
    int before = 0; // what FillItemNetRow put in the chests
    for (int k = 3; k < n; k += 5) before += (20 + k) + 7;
    EXPECT_GT(moved[0], before) << "the macerators' products reached the chests over the conveyor";
    EXPECT_EQ(made[0], made[1]);
    EXPECT_EQ(moved[0], moved[1]);
    EXPECT_EQ(hash[0], hash[1]) << "every machine, network credit and round-robin the same at every tick";
}

TEST(Factory, TheItemNetPassWorkGrowsLinearlyWhenNoMachineTakesTheItem) {
    LoadRecipes();
    long long fast[2] = {}, legacy[2] = {};
    const int sizes[2] = { 30, 120 };
    for (int z = 0; z < 2; ++z) {
        const int n = sizes[z];
        plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
        std::vector<OraclePart> parts;
        for (int k = 0; k < n; ++k) parts.push_back({ k % 2 ? PartType::Generator : PartType::Macerator, 3 * k, 0 }); // no chest
        ApplyLayout(OracleLayout(42, parts, Row(0, 3 * n + 2, 2), {}));
        PlotSim& ps = *FindPlot(9, 42);
        ASSERT_EQ(ps.itemNets.size(), 1u);
        // Zero-taker case only: with takers that are all full the work is still sources x takers, not covered here.
        int stuck = -1; // an item no machine of the row takes
        for (const char* name : { "ruby", "emerald", "sapphire", "amethyst", "iron_plate", "bronze_ingot", "glass" }) {
            const int id = tables.item(name);
            bool taken = id < 0;
            for (const Machine& m : ps.machines) taken |= AcceptsIn(m, id);
            if (!taken) { stuck = id; break; }
        }
        ASSERT_GE(stuck, 0) << "an item nothing in the row takes";
        for (int k = 0; k < n; ++k) AddItems(ps.machines[ps.byPart.at(k)].out, kSlots, stuck, 5);
        Net& net = ps.itemNets[0];
        ASSERT_EQ((int)net.machines.size(), n);
        net.feedTries = 0;
        EXPECT_FALSE(ItemNetPass(ps, net));
        fast[z] = net.feedTries;
        net.feedTries = 0;
        EXPECT_FALSE(ItemNetPassLegacy(ps, net));
        legacy[z] = net.feedTries;
    }
    plots.clear(); plotIndexDirty = true;
    EXPECT_LE(fast[1], fast[0] * 4 + 4) << "4x the machines, 4x the checks: " << fast[0] << " -> " << fast[1];
    EXPECT_GE(legacy[1], legacy[0] * 12) << "the old scan grew with the square: " << legacy[0] << " -> " << legacy[1];
    EXPECT_LT(fast[1] * 20, legacy[1]) << "new " << fast[1] << " against old " << legacy[1] << " checks";
}

TEST(Factory, ACableCarriesItsCapacity) {
    constexpr int kT = 10 * kTicksPerSecond;
    const CableRun r = RunCableLine(5, Row(0, 31, -1), kT);
    EXPECT_LE(r.used, 32LL * kT + 64) << "one cable carries 32 EU/t, not the 64 the generators could make: used " << r.used;
    EXPECT_GE(r.used, 32LL * kT * 9 / 10) << "and it does carry that: used " << r.used;
    EXPECT_LE(r.made, 32LL * kT + 64) << "the generators burn only for what is carried: made " << r.made;
}

TEST(Factory, ParallelCablesCarryMore) {
    constexpr int kT = 10 * kTicksPerSecond;
    std::vector<Int3> cables = Row(-1, 31, -1);
    for (const Int3& c : Row(-1, 31, 2)) cables.push_back(c);
    for (int z = 0; z <= 1; ++z) { cables.push_back({ -1, 0, z }); cables.push_back({ 31, 0, z }); }
    const CableRun r = RunCableLine(6, cables, kT);
    EXPECT_GT(r.used, 32LL * kT * 3 / 2) << "two lines carry about 64 EU/t: used " << r.used;
    EXPECT_LE(r.used, 64LL * kT + 64) << "but never more than the generators make: used " << r.used;
}

// (#1620 C2b) A generator on a cable charges a battery: with nothing else wanting power, and beside a working machine.
TEST(Factory, ACabledGeneratorChargesABattery) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    ApplyLayout(OracleLayout(2, { { PartType::Generator, 0, 0 }, { PartType::Battery, 3, 0 } }, {}, Row(0, 4, -1)));
    ApplyLayout(OracleLayout(3, { { PartType::Generator, 0, 0 }, { PartType::Macerator, 3, 0 }, { PartType::Battery, 6, 0 } }, {}, Row(0, 7, -1)));
    PlotSim& alone = *FindPlot(9, 2); PlotSim& busy = *FindPlot(9, 3);
    int b = 0;
    for (PlotSim* p : { &alone, &busy }) InsertInto(p->machines[p->byPart.at(0)], tables.item("coal"), 64, true, b);
    InsertInto(busy.machines[busy.byPart.at(1)], tables.item("iron_ore"), 64, false, b);
    long long made = 0; int active = 0;
    for (int t = 0; t < 100; ++t) for (PlotSim* p : { &alone, &busy }) TickPlot(*p, 1, made, active);
    const int euOut = Def(PartType::Generator).euOut;
    EXPECT_EQ(alone.machines[alone.byPart.at(1)].energy, 100 * euOut) << "the whole output goes into the battery";
    EXPECT_GT(busy.machines[busy.byPart.at(2)].energy, 0) << "what the macerator leaves goes into the battery";
    plots.clear(); plotIndexDirty = true;
}

// (#1847) A machine whose craft is done but can't get out (outputs full) draws no power: its generator stops burning.
TEST(Factory, AMachineWithFullOutputsDrawsNoPower) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    ApplyLayout(OracleLayout(2, { { PartType::Generator, 0, 0 }, { PartType::Macerator, 3, 0 } }, {}, Row(0, 4, -1)));
    PlotSim& ps = *FindPlot(9, 2);
    int b = 0;
    InsertInto(ps.machines[ps.byPart.at(0)], tables.item("coal"), 64, true, b);
    Machine& mac = ps.machines[ps.byPart.at(1)];
    InsertInto(mac, tables.item("iron_ore"), 64, false, b);
    for (Stack& o : mac.out) { o = Stack{}; o.item = tables.item("dirt"); o.count = 64; } // no room for what it makes
    long long made = 0; int active = 0;
    for (int t = 0; t < 400; ++t) TickPlot(ps, 1, made, active); // the first craft finishes its work and waits
    ASSERT_GE(mac.recipe, 0);
    ASSERT_EQ(mac.progress, tables.recipes[mac.recipe].ticks) << "done, waiting on the outputs";
    const Machine& gen = ps.machines[ps.byPart.at(0)];
    const int fuel = gen.fuel.count, energy = gen.energy;
    for (int t = 0; t < 2000; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(made, 0) << "nothing fits";
    EXPECT_EQ(gen.fuel.count, fuel) << "no coal burnt for a machine that can't craft";
    EXPECT_LE(gen.energy, energy);
    EXPECT_EQ(mac.received, 0);
    plots.clear(); plotIndexDirty = true;
}

// (#2072) An alternate recipe runs only on a machine it is chosen for, before its base ones; the choice is saved, and
// only a machine with that alternate takes it.
TEST(Factory, AnAlternateRecipeRunsOnlyWhereChosenAndIsSaved) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear();
    const LayoutMsg layout = OracleLayout(3, { { PartType::CokeOven, 0, 0 }, { PartType::CokeOven, 3, 0 }, { PartType::Kiln, 6, 0 } }, {}, {});
    ApplyLayout(layout);
    PlotSim* ps = FindPlot(9, 3);
    ASSERT_TRUE(ps);
    const int coal = tables.item("coal"), coke = tables.item("coke");
    int b = 0;
    for (int part : { 0, 1 }) InsertInto(ps->machines[ps->byPart.at(part)], coal, 20, false, b);
    EXPECT_EQ(Factory::AltsOf(PartType::CokeOven), std::vector<std::string>{ "packed_coke" });
    EXPECT_TRUE(Factory::SetAlt(9, 3, 1, "packed_coke"));
    EXPECT_FALSE(Factory::SetAlt(9, 3, 2, "packed_coke")) << "not a kiln's";
    EXPECT_FALSE(Factory::SetAlt(9, 3, 0, "no_such_alt"));
    long long made = 0; int active = 0;
    for (int t = 0; t < 1200; ++t) TickPlot(*ps, 1, made, active);
    auto count = [&](int part, int item) { const Machine& m = ps->machines[ps->byPart.at(part)]; return CountItems(m.out, kSlots, item) + CountItems(m.in.data(), InSlots(m), item); };
    EXPECT_EQ(count(0, coke), 2) << "the base recipe: 1 coke from 2 coal per 600 ticks";
    EXPECT_EQ(count(0, coal), 16);
    EXPECT_EQ(count(1, coke), 3) << "packed coke: 3 coke from 5 coal per 1200 ticks";
    EXPECT_EQ(count(1, coal), 15);
    // Saved and loaded, the choice stays; a machine with none saves none.
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_alt_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 9);
    rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    std::remove(path.c_str());
    int withAlt = 0;
    for (const std::string& l : lines) withAlt += l.find(" alt packed_coke") != std::string::npos;
    EXPECT_EQ(withAlt, 1);
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear();
    Factory::LoadSaved(9, lines);
    ApplyLayout(layout);
    ps = FindPlot(9, 3);
    ASSERT_TRUE(ps);
    const int packed = (int)(std::find(altIds.begin(), altIds.end(), "packed_coke") - altIds.begin());
    EXPECT_EQ(ps->machines[ps->byPart.at(1)].alt, packed);
    EXPECT_EQ(ps->machines[ps->byPart.at(0)].alt, -1);
    // Back to the base recipes.
    EXPECT_TRUE(Factory::SetAlt(9, 3, 1, ""));
    EXPECT_EQ(ps->machines[ps->byPart.at(1)].alt, -1);
    plots.clear(); plotIndexDirty = true;
}

TEST(Factory, MachinePlacerRoundTrip) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear();
    const LayoutMsg layout = OracleLayout(3, { { PartType::CokeOven, 0, 0 }, { PartType::Chest, 3, 0 } }, {}, {});
    ApplyLayout(layout);
    PlotSim* ps = FindPlot(9, 3);
    ASSERT_TRUE(ps);
    ps->machines[ps->byPart.at(0)].placer = "placer-uuid-1";
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_placer_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 9);
    rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    std::remove(path.c_str());
    int withPlacer = 0;
    for (const std::string& l : lines) withPlacer += l.find(" placer placer-uuid-1") != std::string::npos;
    EXPECT_EQ(withPlacer, 1);
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear();
    Factory::LoadSaved(9, lines);
    ApplyLayout(layout);
    ps = FindPlot(9, 3);
    ASSERT_TRUE(ps);
    EXPECT_EQ(ps->machines[ps->byPart.at(0)].placer, "placer-uuid-1");
    EXPECT_EQ(ps->machines[ps->byPart.at(1)].placer, "");
    plots.clear(); plotIndexDirty = true;
}

TEST(Factory, MachinePlacerFromLayout) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear();
    LayoutMsg L = OracleLayout(3, { { PartType::CokeOven, 0, 0 } }, {}, {});
    L.machinePlacer = { "layout-uuid-1" };
    ApplyLayout(L);
    PlotSim* ps = FindPlot(9, 3);
    ASSERT_TRUE(ps);
    EXPECT_EQ(ps->machines[ps->byPart.at(0)].placer, "layout-uuid-1");
    L.machinePlacer = { "" };
    ApplyLayout(L);
    ps = FindPlot(9, 3);
    ASSERT_TRUE(ps);
    EXPECT_EQ(ps->machines[ps->byPart.at(0)].placer, "layout-uuid-1");
    plots.clear(); plotIndexDirty = true;
}

TEST(Factory, MachinePlacerOldSaveLineLoadsEmpty) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear();
    Factory::LoadSaved(9, { "m 3 0 -1 0 0 0 0 0" });
    ApplyLayout(OracleLayout(3, { { PartType::CokeOven, 0, 0 } }, {}, {}));
    PlotSim* ps = FindPlot(9, 3);
    ASSERT_TRUE(ps);
    EXPECT_EQ(ps->machines[ps->byPart.at(0)].placer, "");
    plots.clear(); plotIndexDirty = true;
}

TEST(Factory, TheFixtureSaveBytesMatchTheGoldenPinnedBeforeTheNameChange) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    const LayoutMsg layout = OracleLayout(3, { { PartType::CokeOven, 0, 0 }, { PartType::Chest, 3, 0 } }, {}, {});
    ApplyLayout(layout);
    PlotSim* ps = FindPlot(9, 3);
    ASSERT_TRUE(ps);
    int b = 0;
    const int coal = tables.item("coal"), dirt = tables.item("dirt"), pick = tables.item("bronze_pickaxe");
    InsertInto(ps->machines[ps->byPart.at(0)], coal, 20, false, b); // the coke oven's fuel
    Machine& ch = ps->machines[ps->byPart.at(1)];
    ch.in[0] = { dirt, 2, 50 };                       // fraction: saved as "2.50"
    ch.in[1] = { pick, 1, 0, "head=bronze;w=4" };     // record: saved as "name|record 1"
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_golden_save.txt").string();
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 9);
    rewind(f);
    std::string actual; char buf[4096];
    while (fgets(buf, sizeof buf, f)) actual += buf;
    fclose(f);
    std::remove(path.c_str());
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    const char* golden = "machines 2\nm 3 0 -1 0 0 0 1 coal 20 0\nm 3 1 -1 0 0 0 2 dirt 2.50 bronze_pickaxe|head=bronze;w=4 1 0\n";
    EXPECT_EQ(std::string(golden), actual);
}

// (#4878) Every tag Save writes, and its block order: deposits, waiting belts, placed belts, waiting machines, placed
// machines, parked (carried) ones. Pinned on the code that still formatted under simMutex.
TEST(Factory, SaveWritesEveryTagInTheSameBytes) {
    LoadRecipes();
    Factory::Reset();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear(); pendingMoved.clear();
    ApplyLayout(OracleLayout(3, { { PartType::Chest, 0, 0 }, { PartType::CokeOven, 3, 0 } }, {}, {}));
    PlotSim* ps = FindPlot(9, 3);
    ASSERT_TRUE(ps);
    const int coal = tables.item("coal"), dirt = tables.item("dirt"), pickaxe = tables.item("bronze_pickaxe");
    int r = 0;
    while (r < (int)tables.recipes.size() && tables.recipes[r].out.empty()) ++r;
    ASSERT_LT(r, (int)tables.recipes.size());
    const std::string out = tables.name(tables.recipes[r].out[0].item);
    ASSERT_FALSE(altIds.empty());

    Machine& chest = ps->machines[ps->byPart.at(0)];
    chest.in[1] = { dirt, 2, 5 };
    chest.in[1].freshLeft = 41;
    chest.in[4] = { pickaxe, 1, 0, "head=bronze;w=4" };
    chest.in[4].freshLeft = 7;

    Machine& m = ps->machines[ps->byPart.at(1)];
    m.recipe = r; m.progress = 11; m.energy = 12; m.fuelEU = 13;
    m.out[2] = { coal, 3 };
    m.out[3] = { pickaxe, 1, 0, "w=9" };
    m.fuel = { coal, 6 };
    m.water = 14; m.heat = 15; m.fire = 2; m.alt = 0; m.mode = 1; m.pick = dirt;
    m.disSlot = 1; m.disRng = 4000000000u;
    m.disCarry = { { coal, 50 }, { dirt, 0 } };
    m.chanceCarry = { { dirt, 9 } };
    Machine::MbJob job; job.recipe = r; job.progress = 16; job.lucky = { { coal, 2 } };
    Machine::MbJob idle;
    m.jobs = { idle, job };
    m.capPerWindow = { { -1, 3 }, { r, 17 } };
    m.euCap = 18;
    ps->mode = PlotSim::Mode::Summary; ps->nearPlayer = true; // the caps are written, and Save does not advance it

    BeltLine belt; belt.id = 8; belt.items = { { coal, 0 }, { dirt, 16 } };
    ps->belts = { belt };
    pendingBelts[{ 9, 2, 4 }] = { "coal", "32" };
    depositLeft[{ 9, 77 }] = 120;
    pendingStates[{ 9, 1, 6 }] = { "-1", "0", "0", "0", "0", "0" };
    Machine carried;
    carried.part = 9; carried.type = PartType::CokeOven; carried.in.resize(kSlots); carried.energy = 5;
    pendingMoved[{ 9, 5, 9 }] = carried;

    FILE* f = UnitTest::ScratchFile();
    Factory::Save(f, 9);
    rewind(f);
    std::string actual; char buf[4096];
    while (fgets(buf, sizeof buf, f)) actual += buf;
    fclose(f);
    const std::string rs = std::to_string(r);
    const std::string expected = "machines 7\n"
        "d 0 0 77 120\n"
        "b 2 4 coal 32\n"
        "b 3 8 coal 0 dirt 16\n"
        "m 1 6 -1 0 0 0 0 0\n"
        "m 3 0 -1 0 0 0 2 dirt 2.05 bronze_pickaxe|head=bronze;w=4 1 0 fr 1 41 fr 4 7 sum\n"
        "m 3 1 " + rs + " 11 12 13 0 2 coal 3 bronze_pickaxe|w=9 1 f coal 6 w 14 h 15 fire 2 alt " + altIds[0] +
        " mode 1 pick dirt rn " + out + " dis 1 11 drng 4000000000 dc coal 50 cc dirt 9 mbjob " + rs + " " + out +
        " 16 mbluck coal 2 sum cap " + rs + " " + out + " 17 ecap 18\n"
        "m 5 9 -1 0 5 0 0 0\n";
    EXPECT_EQ(expected, actual);
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); pendingMoved.clear();
    { std::lock_guard<std::mutex> q(queueMutex); resetRequested = false; }
}

// (#4878) LoadSaved's line splitting: any run of whitespace separates words, a line without a plot and a part is skipped, a
// retired item is renamed, and one belt's lines are joined. Waiting states go back out of Save as they were split.
TEST(Factory, LoadSavedSplitsWordsOnAnyWhitespaceAndSkipsBrokenLines) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    Factory::LoadSaved(9, { "  m\t9 1  -1 0 0 0 1 concrete 3 0\r", "", "m", "m 3", "m x 1 junk", "b 3 5 coal 10", "b\t3 5  dirt 20 ",
                            "d 0 0 77 120", "m 2 0",
                            "m +3 0 coal", "m 4 3x coal", "m -1 0 coal" }); // not whole numbers, or a negative plot: dropped
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_load_split.txt").string();
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 9);
    rewind(f);
    std::string actual; char buf[4096];
    while (fgets(buf, sizeof buf, f)) actual += buf;
    fclose(f);
    std::remove(path.c_str());
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    const char* expected = "machines 4\nd 0 0 77 120\nb 3 5 coal 10 dirt 20\nm 2 0\nm 9 1 -1 0 0 0 1 stone 3 0\n";
    EXPECT_EQ(std::string(expected), actual);
}

// (#2072) A sealed cache's power lock (cache_openers.txt): a generator on a cable charges a small cache at its cap (8 EU a
// tick) up to its 2000 EU and no further; a deep vault (128 V or more) refuses a 32 V network; a battery bank against a
// cache charges it with no cable. The charge is published for the cache prompt, and spent when the cache opens.
TEST(Factory, ACachesLockChargesAtItsCapAndVoltage) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear();
    const CacheOpener* small = CacheOpener_Find("small_power");
    const CacheOpener* deep = CacheOpener_Find("deep_power");
    ASSERT_TRUE(small && deep);
    LayoutMsg a = OracleLayout(4, { { PartType::Generator, 0, 0 }, { PartType::RuinCache, 3, 0 } }, {}, Row(0, 4, -1));
    a.machineVariant[1] = small->id;
    LayoutMsg b = OracleLayout(5, { { PartType::Generator, 0, 0 }, { PartType::RuinCache, 3, 0 } }, {}, Row(0, 4, -1));
    b.machineVariant[1] = deep->id;
    LayoutMsg c = OracleLayout(6, { { PartType::Battery, 0, 0 }, { PartType::RuinCache, 2, 0 } }, {}, {}); // touching, no cable
    c.machineVariant[1] = small->id;
    for (const LayoutMsg* L : { &a, &b, &c }) ApplyLayout(*L);
    PlotSim& pa = *FindPlot(9, 4); PlotSim& pb = *FindPlot(9, 5); PlotSim& pc = *FindPlot(9, 6);
    int bk = 0;
    InsertInto(pa.machines[pa.byPart.at(0)], tables.item("coal"), 64, true, bk);
    InsertInto(pb.machines[pb.byPart.at(0)], tables.item("coal"), 64, true, bk);
    pc.machines[pc.byPart.at(0)].energy = 10000;
    const Machine& ca = pa.machines[pa.byPart.at(1)]; const Machine& cb = pb.machines[pb.byPart.at(1)]; const Machine& cc = pc.machines[pc.byPart.at(1)];
    EXPECT_EQ(ca.lockEU, small->eu);
    EXPECT_EQ(cc.powerNet, pc.machines[pc.byPart.at(0)].powerNet) << "the cache joined the battery's network";
    ASSERT_GE(cc.powerNet, 0);
    long long made = 0; int active = 0;
    for (int t = 0; t < 100; ++t) for (PlotSim* p : { &pa, &pb, &pc }) TickPlot(*p, 1, made, active);
    EXPECT_LE(ca.energy, 100 * small->capEUt) << "at most its cap a tick";
    EXPECT_GE(ca.energy, 95 * small->capEUt) << "the generator keeps up with 8 EU a tick";
    EXPECT_EQ(ca.status, MachineStatus::Working);
    EXPECT_EQ(cb.energy, 0) << "a 32 V network can't charge a 128 V lock";
    EXPECT_EQ(cb.status, MachineStatus::NoPower);
    EXPECT_EQ(cc.energy, 100 * small->capEUt) << "the battery bank charges it";
    EXPECT_EQ(pc.machines[pc.byPart.at(0)].energy, 10000 - 100 * small->capEUt);
    for (int t = 0; t < 300; ++t) TickPlot(pa, 1, made, active);
    EXPECT_EQ(ca.energy, small->eu) << "full, and no further";
    EXPECT_EQ(ca.status, MachineStatus::Idle);
    EXPECT_FLOAT_EQ(Factory::CacheCharged(9, 4, 1), 1.0f);
    EXPECT_NEAR(Factory::CacheCharged(9, 6, 1), 800.0f / small->eu, 1e-4);
    EXPECT_FLOAT_EQ(Factory::CacheCharged(9, 5, 1), 0.0f);
    Factory::CacheSpend(9, 4, 1);
    EXPECT_FLOAT_EQ(Factory::CacheCharged(9, 4, 1), 0.0f) << "spent at once (the sim empties it next tick)";
    { std::lock_guard<std::mutex> q(queueMutex); itemQueue.clear(); }
    plots.clear(); plotIndexDirty = true;
}

// (#1311) A shaft is no machine: a watched one's view carries its rotation line, and a joined client's look-at reads it.
TEST(Factory, AJoinedClientTurnsItsShaftsAtTheHostsSpeeds) { // (#1311)
    Factory::SetRemote(true);
    std::vector<std::pair<int, float>> out{ { 99, 1.0f } };
    Factory::RotationSpeeds(7, 2, out);
    EXPECT_TRUE(out.empty()) << "nothing heard yet";
    Factory::SetRemoteSpeeds(7, 2, { { 4, 325 }, { 5, -160 } });
    Factory::RotationSpeeds(7, 2, out);
    EXPECT_EQ(out, (std::vector<std::pair<int, float>>{ { 4, 32.5f }, { 5, -16.0f } }));
    Factory::RotationSpeeds(7, 3, out);
    EXPECT_TRUE(out.empty()) << "another plot's speeds do not leak in";
    Factory::SetRemoteSpeeds(7, 2, {});
    Factory::RotationSpeeds(7, 2, out);
    EXPECT_TRUE(out.empty()) << "stopped";
    Factory::SetRemoteSpeeds(7, 2, { { 4, 325 } });
    Factory::SetRemote(false);
    Factory::SetRemote(true);
    Factory::RotationSpeeds(7, 2, out);
    EXPECT_TRUE(out.empty()) << "a new session starts empty";
    Factory::SetRemote(false);
}

TEST(Factory, AJoinedClientReadsAShaftsSpeedFromTheHostsView) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear();
    LayoutMsg a = OracleLayout(7, {}, {}, {});
    const PartType types[2] = { PartType::HandCrank, PartType::Shaft };
    for (int i = 0; i < 2; ++i) {
        Part pt{ types[i], { i, 3, 0 }, (uint8_t)RotationPlot_OrientFor({ 1, 0, 0 }) };
        RotationPartMsg rm;
        ASSERT_TRUE(RotationPlot_Describe(pt, i, rm));
        a.rotation.push_back(rm);
    }
    ApplyLayout(a);
    PlotSim& ps = *FindPlot(9, 7);
    long long made = 0; int active = 0;
    ps.rot.Hold(0);
    TickPlot(ps, 1, made, active);
    MachineView v;
    FillView(ps, 1, v);
    ASSERT_TRUE(v.valid && v.rotation);
    plots.clear(); plotIndexDirty = true;
    Factory::SetRemote(true);
    EXPECT_FALSE(Factory::RotationLookAt(9, 7, 1).valid) << "no view yet";
    Factory::SetRemoteView({ 9, 7, 1 }, v);
    const RotationView rv = Factory::RotationLookAt(9, 7, 1);
    EXPECT_TRUE(rv.valid);
    EXPECT_FLOAT_EQ(rv.rpm, v.rpm);
    EXPECT_GT(rv.rpm, 0.0f);
    EXPECT_STREQ(rv.status, v.rotStatus);
    Factory::SetRemote(false);
}

// (#2181) A joined client simulates none of the host's plots: the cache's view carries its lock (energy of energyMax EU)
// and the client's CacheCharged reads the host's view of it, not its own empty sim.
TEST(Factory, AJoinedClientReadsACachesChargeFromTheHostsView) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear();
    const CacheOpener* small = CacheOpener_Find("small_power");
    ASSERT_TRUE(small);
    LayoutMsg a = OracleLayout(7, { { PartType::Battery, 0, 0 }, { PartType::RuinCache, 2, 0 } }, {}, {});
    a.machineVariant[1] = small->id;
    ApplyLayout(a);
    PlotSim& pa = *FindPlot(9, 7);
    pa.machines[pa.byPart.at(0)].energy = 10000;
    long long made = 0; int active = 0;
    for (int t = 0; t < 50; ++t) TickPlot(pa, 1, made, active);
    MachineView v;
    FillView(pa, 1, v); // (the host's view, as WatchMany publishes it to a watching client)
    EXPECT_EQ(v.energyMax, small->eu) << "a cache's view carries its lock's size";
    EXPECT_EQ(v.energy, 50 * small->capEUt);
    plots.clear(); plotIndexDirty = true; // the client's own sim: nothing of the host's plots
    { std::lock_guard<std::mutex> l(cacheChargeMutex); cacheCharge.clear(); }
    Factory::SetRemote(true);
    EXPECT_FLOAT_EQ(Factory::CacheCharged(9, 7, 1), 0.0f) << "no view yet (View asks the host to watch it)";
    Factory::SetRemoteView({ 9, 7, 1 }, v);
    EXPECT_NEAR(Factory::CacheCharged(9, 7, 1), 50.0f * small->capEUt / small->eu, 1e-4) << "the host's charge";
    Factory::SetRemote(false);
    EXPECT_FLOAT_EQ(Factory::CacheCharged(9, 7, 1), 0.0f) << "offline again: the local sim";
}

// (#5680) After a rejoin, looking at the machine watched before still asks the new host for it.
TEST(Factory, ARejoinedClientAsksAgainForTheMachineItWatchedBefore) {
    const auto was = gFactoryRemoteWatch;
    int asked = 0;
    gFactoryRemoteWatch = [&](uint64_t, uint32_t, int) { ++asked; };
    Factory::SetRemote(true);
    Factory::View(9, 7, 1);
    Factory::View(9, 7, 1);
    EXPECT_EQ(asked, 1) << "asked once per key";
    Factory::SetRemote(false);
    Factory::SetRemote(true);
    Factory::View(9, 7, 1);
    EXPECT_EQ(asked, 2) << "the new host was never asked";
    Factory::SetRemote(false);
    gFactoryRemoteWatch = was;
}

// (#3913) A joined client draws each anvil's workpiece as the host sent it for its plot; the plot's whole list is
// replaced by the next MachineStates, and another plot's list never leaks in.
TEST(Factory, AJoinedClientDrawsTheHostsAnvilWorkpiece) {
    Factory::SetRemote(true);
    EXPECT_EQ(Factory::Workpiece(7, 94, 3), "") << "no list yet: a bare anvil";
    Factory::SetRemoteAnvils(7, 94, { { 3, "iron_bloom" }, { 5, "tool_pickaxe" } });
    EXPECT_EQ(Factory::Workpiece(7, 94, 3), "iron_bloom");
    EXPECT_EQ(Factory::Workpiece(7, 94, 5), "tool_pickaxe");
    EXPECT_EQ(Factory::Workpiece(7, 94, 8), "") << "not on this plot's list";
    Factory::SetRemoteAnvils(7, 94, { { 3, "iron_ingot" } });
    EXPECT_EQ(Factory::Workpiece(7, 94, 3), "iron_ingot") << "the host's whole list replaces the plot's";
    EXPECT_EQ(Factory::Workpiece(7, 94, 5), "") << "and drops its others";
    Factory::SetRemoteAnvils(7, 95, { { 3, "iron_bloom" } });
    EXPECT_EQ(Factory::Workpiece(7, 94, 3), "iron_ingot") << "another plot's list stays its own";
    EXPECT_EQ(Factory::Workpiece(7, 95, 3), "iron_bloom");
    Factory::SetRemote(false);
    EXPECT_EQ(Factory::Workpiece(7, 94, 3), "") << "offline again: the local sim, and nothing on it";
}

// (#3914) A joined client hears the host's stalled and unpowered parts for each plot; the host's whole lists replace the
// plot's, and another plot's lists never leak in.
TEST(Factory, AJoinedClientHearsTheHostsStalledAndUnpoweredParts) {
    Factory::SetRemote(true);
    EXPECT_TRUE(Factory::StalledParts(7, 94).empty()) << "no list yet";
    Factory::SetRemoteStalled(7, 94, { 3, 8 }, { 8 });
    EXPECT_EQ(Factory::StalledParts(7, 94), (std::vector<int>{ 3, 8 }));
    EXPECT_EQ(Factory::UnpoweredParts(7, 94), (std::vector<int>{ 8 }));
    Factory::SetRemoteStalled(7, 94, { 5 }, {});
    EXPECT_EQ(Factory::StalledParts(7, 94), (std::vector<int>{ 5 })) << "whole lists replace the plot's";
    EXPECT_TRUE(Factory::UnpoweredParts(7, 94).empty());
    Factory::SetRemoteStalled(7, 95, { 3 }, { 3 });
    EXPECT_EQ(Factory::StalledParts(7, 94), (std::vector<int>{ 5 })) << "another plot stays its own";
    Factory::SetRemote(false);
    EXPECT_TRUE(Factory::StalledParts(7, 94).empty()) << "offline again";
}

// True: f finished while this thread held the sim lock (what the sim thread holds for a whole tick).
template <class F> bool RunsWithoutTheSimLock(F f) {
    std::unique_lock<std::mutex> hold(simMutex);
    auto done = std::async(std::launch::async, f);
    const bool ran = done.wait_for(std::chrono::seconds(5)) == std::future_status::ready;
    hold.unlock(); // (else f could never end)
    done.get();
    return ran;
}

TEST(Factory, StatsViewReadsTheRolledSnapshotWithoutTheSimLock) { // (#5118)
    LoadRecipes();
    Factory::Start();
    Factory::Reset();
    {
        std::lock_guard<std::mutex> q(queueMutex);
        layoutQueue.push_back(OracleLayout(31, { { PartType::Generator, 0, 0 }, { PartType::Macerator, 3, 0 }, { PartType::Macerator, 6, 0 } }, {}, Row(0, 7, -1)));
    }
    Factory::WaitTicks(kTicksPerSecond + 1); // past a roll that saw the layout
    FactoryStatsView v;
    EXPECT_TRUE(RunsWithoutTheSimLock([&] { v = Factory::StatsView(StatWindow::Minute, true, 9, 31); }));
    EXPECT_EQ(v.plots, 1);
    EXPECT_GT(v.tick, 0);
    ASSERT_EQ(v.kinds.size(), 2u);
    for (const StatKind& k : v.kinds) {
        const int n = k.type == (int)PartType::Macerator ? 2 : 1;
        EXPECT_EQ(k.count, n);
        EXPECT_EQ(std::accumulate(std::begin(k.now), std::end(k.now), 0), n) << "every machine has a status";
    }
    Factory::Reset();
    Factory::WaitTicks(1);
    EXPECT_EQ(Factory::StatsView(StatWindow::Minute).plots, 0) << "a reset publishes at once, between rolls";
    Factory::Stop();
}

TEST(Factory, AFluidReadOfNoMachinesDoesNotTakeTheSimLock) { // (#5280) Alchemy_Update's read in a world with no alchemy
    size_t got = 1;
    EXPECT_TRUE(RunsWithoutTheSimLock([&] { got = Factory::ReadFluids({}).size(); }));
    EXPECT_EQ(got, 0u);
}

TEST(Factory, AWorkRateGetterReportsTheShareOfPowerASlowedMachineGets) {
    LoadRecipes();
    Factory::Start();
    {
        LayoutMsg L{};
        L.body = 9; L.plot = 2; L.version = 1;
        const PartType T[7] = { PartType::Generator, PartType::Macerator, PartType::Macerator, PartType::Macerator, PartType::Macerator, PartType::Macerator, PartType::Macerator };
        for (int i = 0; i < 7; ++i) {
            std::vector<Int3> cells;
            for (int dz = 0; dz < 2; ++dz) for (int dy = 0; dy < 2; ++dy) for (int dx = 0; dx < 2; ++dx) cells.push_back({ i * 3 + dx, dy, dz });
            L.machines.push_back({ i, T[i] }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
        }
        for (int x = 0; x <= 19; ++x) L.cables.push_back({ x, 0, -1 });
        std::lock_guard<std::mutex> q(queueMutex);
        layoutQueue.push_back(L);
    }
    Factory::WaitTicks(2);
    Factory::InsertFuel(9, 2, 0, "coal", 64, 0);
    for (int k = 1; k <= 6; ++k) Factory::Insert(9, 2, k, "iron_ore", 64, 0, 0);
    Factory::WaitTicks(6);
    // (#5016) a machine on 5/8 of its EU is Working only on the ticks its carried EU reaches a whole tick. On a
    // Working tick it reports about 5/8; on any other tick no rate is published for it, so WorkRate is 1.0 (full
    // speed by absence) there. Poll every tick and check every sample, Working or not, for all six machines.
    bool seenWorking[7] = {};
    int samples = 0, workingSamples = 0;
    for (int t = 0; t < 24; ++t) {
        Factory::WaitTicks(1);
        for (int k = 1; k <= 6; ++k) {
            ++samples;
            if (Factory::Working(9, 2, k)) {
                seenWorking[k] = true; ++workingSamples;
                EXPECT_NEAR(Factory::WorkRate(9, 2, k), 5.0f / 8, 0.01f) << "machine " << k << " on a Working tick";
            } else {
                EXPECT_FLOAT_EQ(Factory::WorkRate(9, 2, k), 1.0f) << "machine " << k << " not Working: no rate published";
            }
        }
    }
    EXPECT_EQ(samples, 24 * 6) << "no sample dropped";
    EXPECT_GT(workingSamples, 0);
    for (int k = 1; k <= 6; ++k) EXPECT_TRUE(seenWorking[k]) << "machine " << k << " seen Working at least once";
    EXPECT_FLOAT_EQ(Factory::WorkRate(9, 2, 0), 1.0f) << "the generator is no EU consumer";
    EXPECT_FLOAT_EQ(Factory::WorkRate(9, 2, 42), 1.0f) << "unknown part";
    Factory::Stop();
    plots.clear(); plotIndexDirty = true;
    { std::lock_guard<std::mutex> v(viewMutex); workRateByPart.clear(); }
}

// (#2071) Drills share their deposit's finite pool: two miners 20 m apart mine a 20-unit pool at grade 1.5 (30 ore between
// them) and stop "depleted"; a third 2 m from the first is too close and mines nothing. The pool left (with the unmined
// grants) is saved and loads back.
TEST(Factory, DrillsShareAFiniteDepositPayItsGradeAndStopDepleted) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L = OracleLayout(3, { { PartType::MvGenerator, 0, 0 }, { PartType::Miner, 3, 0 }, { PartType::Miner, 6, 0 }, { PartType::Miner, 9, 0 } }, {}, Row(0, 10, -1));
    const uint64_t dep = Deposits_Id(4, -620, 7);
    L.machineDrill.resize(4);
    for (int i = 1; i <= 3; ++i) { L.machineVariant[i] = "iron_ore"; LayoutMsg::Drill& d = L.machineDrill[i]; d.drill = true; d.deposit = dep; d.pool = 20; d.grade = 150; }
    L.machineDrill[1].head = { 0, 0, 0 }; L.machineDrill[2].head = { 2, 0, 0 }; L.machineDrill[3].head = { 20, 0, 0 };
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(9, 3);
    int b = 0;
    InsertInto(ps.machines[ps.byPart.at(0)], tables.item("coal"), 64, true, b);
    long long made = 0; int active = 0;
    auto iron = [&](int part) { const Machine& m = ps.machines[ps.byPart.at(part)]; return CountItems(m.out, kSlots, tables.item("iron_ore")); };
    MachineView view;
    FillView(ps, 1, view);
    EXPECT_EQ(view.depositLeft, 20) << "the view: the full pool before any drill drew on it";
    FillView(ps, 0, view);
    EXPECT_EQ(view.depositLeft, -1) << "not a drill";
    for (int t = 0; t < 4000; ++t) { GrantDeposits(); TickPlot(ps, 1, made, active); }
    FillView(ps, 1, view);
    EXPECT_EQ(view.depositLeft, 0);
    EXPECT_EQ(iron(1) + iron(3), 30) << "20 units at grade 1.5";
    EXPECT_GT(iron(1), 0); EXPECT_GT(iron(3), 0);
    EXPECT_EQ(iron(2), 0) << "too close mines nothing";
    EXPECT_EQ(ps.machines[ps.byPart.at(2)].status, MachineStatus::TooClose);
    EXPECT_EQ(ps.machines[ps.byPart.at(1)].status, MachineStatus::Depleted);
    EXPECT_EQ(ps.machines[ps.byPart.at(3)].status, MachineStatus::Depleted);
    EXPECT_EQ(depositLeft.at({ 9, dep }), 0);
    // A drill with no deposit in reach waits and says so
    LayoutMsg none = L; none.machineDrill[3].deposit = 0;
    // Saved mid-way: the unmined grants go back into the pool
    depositLeft[{ 9, dep }] = 100;
    ps.machines[ps.byPart.at(1)].depBudget = 5;
    ps.machines[ps.byPart.at(1)].gradeCarry = 50;
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_deposit_save_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 9);
    rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    std::remove(path.c_str());
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    Factory::LoadSaved(9, lines);
    EXPECT_EQ(depositLeft.at({ 9, dep }), 105) << "the pool and the first drill's unmined grant";
    ApplyLayout(none);
    PlotSim& ps2 = *FindPlot(9, 3);
    EXPECT_EQ(ps2.machines[ps2.byPart.at(1)].gradeCarry, 50) << "the fraction of an ore carried survives the load";
    for (int t = 0; t < 40; ++t) { GrantDeposits(); TickPlot(ps2, 1, made, active); }
    EXPECT_EQ(ps2.machines[ps2.byPart.at(3)].status, MachineStatus::NoDeposit);
    plots.clear(); plotIndexDirty = true; depositLeft.clear();
}

// (#2071 PR 2) The LV borehole rig drills its deposit at 1 unit per 40 ticks (2 s) on LV power, and deposits.txt gives the
// rigs their reach: 32 m, 64 m, and the miner's 128 m.
TEST(Factory, TheLvBoreholeRigDrillsOneOreEveryTwoSeconds) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    ASSERT_TRUE(Deposits_Drill(Deposits_All(), "borehole_rig") && Deposits_Drill(Deposits_All(), "lv_borehole_rig"));
    EXPECT_FLOAT_EQ(Deposits_Drill(Deposits_All(), "borehole_rig")->reach, 32.0f);
    EXPECT_FLOAT_EQ(Deposits_Drill(Deposits_All(), "lv_borehole_rig")->reach, 64.0f);
    EXPECT_FLOAT_EQ(Deposits_Drill(Deposits_All(), "miner")->reach, 128.0f);
    LayoutMsg L = OracleLayout(4, { { PartType::Generator, 0, 0 }, { PartType::LvBoreholeRig, 3, 0 } }, {}, Row(0, 4, -1));
    L.machineDrill.resize(2);
    L.machineVariant[1] = "copper_ore";
    LayoutMsg::Drill& d = L.machineDrill[1]; d.drill = true; d.deposit = Deposits_Id(1, 2, 3); d.pool = 1000; d.grade = 100;
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(9, 4);
    int b = 0;
    InsertInto(ps.machines[ps.byPart.at(0)], tables.item("coal"), 64, true, b);
    long long made = 0; int active = 0;
    for (int t = 0; t < 1000; ++t) { GrantDeposits(); TickPlot(ps, 1, made, active); }
    const int ore = CountItems(ps.machines[ps.byPart.at(1)].out, kSlots, tables.item("copper_ore"));
    EXPECT_GE(ore, 23) << "1000 ticks at 40 a unit: 25 (less the generator's start)";
    EXPECT_LE(ore, 25);
    plots.clear(); plotIndexDirty = true; depositLeft.clear();
}

// (#4325) The tree farm is an ordinary LV recipe machine: one sapling in gives 2 oak logs and one sapling per 2400 ticks,
// and it stands idle once the saplings run out.
TEST(Factory, TheTreeFarmGrowsASaplingIntoLogsAndASapling) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    EXPECT_STREQ(PartCostItem(PartType::TreeFarm), "tree_farm");
    ApplyLayout(OracleLayout(1, { { PartType::Generator, 0, 0 }, { PartType::TreeFarm, 3, 0 } }, {}, Row(0, 4, -1)));
    PlotSim& ps = *FindPlot(9, 1);
    const int sapling = tables.item("sapling"), log = tables.item("oak_log");
    ASSERT_TRUE(sapling >= 0 && log >= 0);
    int b = 0;
    InsertInto(ps.machines[ps.byPart.at(0)], tables.item("coal"), 64, true, b);
    ASSERT_EQ(InsertInto(ps.machines[ps.byPart.at(1)], sapling, 2, false, b), 0) << "the recipe takes saplings";
    long long made = 0; int active = 0;
    auto run = [&](int ticks) { for (int t = 0; t < ticks; ++t) TickPlot(ps, 1, made, active); };
    const auto out = [&](int item) { return CountItems(ps.machines[ps.byPart.at(1)].out, kSlots, item); };
    run(2300);
    EXPECT_EQ(out(log), 0);
    run(200);
    EXPECT_EQ(out(log), 2);
    EXPECT_EQ(out(sapling), 1);
    run(8000);
    EXPECT_EQ(out(log), 4) << "two saplings, then it stalls";
    EXPECT_EQ(out(sapling), 2);
    plots.clear(); plotIndexDirty = true;
}

// (#1302) A plot saved in the summary sim: the save first brings its chests up to now, and loaded far it goes on in the
// summary at once with the caps it had (no minute of measuring).
TEST(Factory, APlotSavedInTheSummaryGoesOnInItWhenLoadedFar) {
    LoadRecipes();
    const bool was = summaryOn;
    summaryOn = true;
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    const LayoutMsg layout = OracleLayout(1, { { PartType::Generator, 0, 0 }, { PartType::Chest, 3, 0 }, { PartType::Macerator, 6, 0 }, { PartType::Chest, 9, 0 } }, Row(3, 10, 2), Row(0, 7, -1));
    ApplyLayout(layout);
    PlotSim* ps = FindPlot(9, 1);
    int b = 0;
    InsertInto(ps->machines[ps->byPart.at(0)], tables.item("coal"), 64, true, b);
    InsertInto(ps->machines[ps->byPart.at(1)], tables.item("stone"), 640, false, b);
    long long made = 0; int active = 0;
    const long long leave = 70 * kTicksPerSecond, summaryAt = leave + kMeasureTicks;
    for (long long t = 0; t < summaryAt + 400; ++t) {
        if (t == leave) SetNear(*ps, false, t);
        if (ps->mode == PlotSim::Mode::Near) RotateNearBuckets(*ps, t);
        UpdateMode(*ps, t);
        if (const int s = StepOf(*ps, 0, t)) TickPlot(*ps, s, made, active);
    }
    ASSERT_EQ(ps->mode, PlotSim::Mode::Summary);
    const std::map<int, int> caps = ps->machines[ps->byPart.at(2)].capPerWindow;
    const long long euCap = ps->machines[ps->byPart.at(0)].euCap;
    ASSERT_FALSE(caps.empty());
    auto chestSand = [&](PlotSim& p) { long long n = 0; for (int part : { 1, 3 }) { const Machine& c = p.machines[p.byPart.at(part)]; n += CountItems(c.in.data(), kChestSlots, tables.item("sand")); } return n; }; // (both chests: a conveyor puts sand in either)
    const long long sandBefore = chestSand(*ps);
    tickCount = summaryAt + 400 + 1200; // a minute later, the game saves
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_save_test.txt").string(); // (tmpfile() needs the drive root on Windows)
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 9);
    const long long sandSaved = chestSand(*ps);
    EXPECT_GT(sandSaved, sandBefore) << "the save brought the far chain up to now first";
    rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    std::remove(path.c_str());
    ASSERT_EQ(lines.size(), ps->machines.size());
    // Load into a fresh factory: the layout arrives, the plot is far from the start.
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    Factory::LoadSaved(9, lines);
    ApplyLayout(layout);
    ps = FindPlot(9, 1);
    ASSERT_TRUE(ps);
    EXPECT_EQ(chestSand(*ps), sandSaved) << "the chest as saved";
    SetNear(*ps, false, 5);
    EXPECT_EQ(ps->mode, PlotSim::Mode::Summary) << "it goes on in the summary at once";
    EXPECT_EQ(ps->machines[ps->byPart.at(2)].capPerWindow, caps) << "with the caps it had";
    EXPECT_EQ(ps->machines[ps->byPart.at(0)].euCap, euCap);
    // An old save (no caps) measures first, as before.
    std::vector<std::string> old = lines;
    for (std::string& l : old) { const size_t at = l.find(" sum"); if (at != std::string::npos) l.erase(at); }
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    Factory::LoadSaved(9, old);
    ApplyLayout(layout);
    ps = FindPlot(9, 1);
    SetNear(*ps, false, 5);
    EXPECT_EQ(ps->mode, PlotSim::Mode::Measuring) << "a save without caps measures first";
    summaryOn = was;
    tickCount = 0;
    plots.clear(); plotIndexDirty = true;
}

// (#6043) A research unlock wakes a machine that was stocked first and found nothing to make, and a far plot in the summary
// sim measures again for it; an unlock no machine there can use leaves the plot as it is. Through the factory thread.
TEST(Factory, AResearchUnlockWakesAMachineThatFoundNothingToMake) {
    LoadRecipes();
    const bool wasSleep = sleepOn, wasSummary = summaryOn;
    sleepOn = summaryOn = true;
    for (const bool far : { false, true }) {
        SCOPED_TRACE(far ? "a far plot in the summary sim" : "a plot that ticks");
        plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
        Factory::Start();
        Factory::SetLockedOutputs({ "sand", "iron_ingot" });
        {
            std::lock_guard<std::mutex> q(queueMutex);
            layoutQueue.push_back(OracleLayout(1, { { PartType::Generator, 0, 0 }, { PartType::Macerator, 3, 0 } }, {}, Row(0, 4, -1)));
        }
        Factory::WaitTicks(2);
        Factory::InsertFuel(9, 1, 0, "coal", 64, 0);
        Factory::Insert(9, 1, 1, "stone", 8, 0, 0);
        Factory::WaitTicks(2 * kTicksPerSecond);
        {
            std::lock_guard<std::mutex> s(simMutex);
            PlotSim* ps = FindPlot(9, 1);
            ASSERT_TRUE(ps);
            const Machine& m = ps->machines[ps->byPart.at(1)];
            ASSERT_LT(m.recipe, 0) << "sand is locked";
            ASSERT_TRUE(m.asleep) << "it found nothing to make";
            if (far) { ps->nearPlayer = false; ps->mode = PlotSim::Mode::Summary; ps->lastAdvance = tickCount.load(); }
        }
        if (far) {
            Factory::SetLockedOutputs({ "sand" }); // a furnace's: nothing here makes it
            Factory::WaitTicks(2);
            std::lock_guard<std::mutex> s(simMutex);
            EXPECT_EQ(FindPlot(9, 1)->mode, PlotSim::Mode::Summary) << "nothing to measure again";
        }
        // A busy macerator, mid-craft or between two crafts, is no reason to measure again
        for (const bool midCraft : { true, false }) {
            if (!far) break;
            SCOPED_TRACE(midCraft ? "mid-craft" : "between crafts");
            Factory::SetLockedOutputs({ "sand", "iron_ingot" });
            Factory::WaitTicks(2);
            int recipe = -1;
            MachineStatus status = MachineStatus::Idle;
            {
                std::lock_guard<std::mutex> s(simMutex);
                Machine& m = FindPlot(9, 1)->machines[FindPlot(9, 1)->byPart.at(1)];
                recipe = m.recipe; status = m.status;
                m.recipe = midCraft ? recipesOf[(int)PartType::Macerator].front() : -1;
                m.status = MachineStatus::Working;
            }
            Factory::SetLockedOutputs({});
            Factory::WaitTicks(2);
            std::lock_guard<std::mutex> s(simMutex);
            EXPECT_EQ(FindPlot(9, 1)->mode, PlotSim::Mode::Summary);
            Machine& m = FindPlot(9, 1)->machines[FindPlot(9, 1)->byPart.at(1)];
            m.recipe = recipe; m.status = status;
        }
        if (far) { Factory::SetLockedOutputs({ "sand", "iron_ingot" }); Factory::WaitTicks(2); } // locked again for the idle one
        Factory::SetLockedOutputs({});
        Factory::WaitTicks(3 * kTicksPerSecond);
        {
            std::lock_guard<std::mutex> s(simMutex);
            PlotSim* ps = FindPlot(9, 1);
            const Machine& m = ps->machines[ps->byPart.at(1)];
            EXPECT_GE(m.recipe, 0) << "the unlock woke it";
            EXPECT_GT(m.progress, 0);
            if (far) { EXPECT_EQ(ps->mode, PlotSim::Mode::Measuring) << "the summary sim has no rate for it yet"; }
        }
        Factory::Stop();
        lockedSim.clear(); lockedQueued = false;
    }
    sleepOn = wasSleep; summaryOn = wasSummary;
    plots.clear(); plotIndexDirty = true;
}

// (#1102) A chest keeps fractions as the player inventory does: 2.5 + 0.4 dirt is 2.9 in its slot; a slot holding only a
// fraction is not overwritten; a machine takes whole units and gives the fraction back; taking the chest's contents gives
// the fractions back. Through the factory thread's messages, as the game sends them.
TEST(Factory, AChestKeepsFractionsAndGivesThemBack) {
    LoadRecipes();
    Factory::Start();
    {
        LayoutMsg L{};
        L.body = 11; L.plot = 1; L.version = 1;
        const PartType types[2] = { PartType::Chest, PartType::Macerator };
        for (int i = 0; i < 2; ++i) {
            std::vector<Int3> cells;
            for (int dz = 0; dz < 2; ++dz) for (int dy = 0; dy < 2; ++dy) for (int dx = 0; dx < 2; ++dx) cells.push_back({ i * 3 + dx, dy, dz });
            L.machines.push_back({ i, types[i] }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
        }
        std::lock_guard<std::mutex> q(queueMutex);
        layoutQueue.push_back(L);
    }
    Factory::WaitTicks(2);
    { std::lock_guard<std::mutex> v(viewMutex); results.clear(); }
    Factory::InsertSlot(11, 1, 0, "dirt", 2, 0, 0, 50);  // 2.5 dirt into slot 0
    Factory::Insert(11, 1, 0, "dirt", 0, 0, 40);          // 0.4 more (routed: onto the dirt)
    Factory::InsertSlot(11, 1, 0, "sand", 0, 1, 0, 30);   // only 0.3 sand in slot 1
    Factory::InsertSlot(11, 1, 0, "stone", 5, 1);         // 5 stone aimed at slot 1: it holds sand, so they come back
    Factory::Insert(11, 1, 1, "stone", 1, 0, 50);         // 1.5 stone into the macerator: it keeps 1, the 0.5 comes back
    Factory::View(11, 1, 0);
    Factory::WaitTicks(3);
    const MachineView v = Factory::View(11, 1, 0);
    ASSERT_GE(v.inSlots.size(), 2u);
    ASSERT_GE(v.inCenti.size(), 2u);
    EXPECT_EQ(v.inSlots[0].first, "dirt");
    EXPECT_EQ(v.inSlots[0].second * 100 + v.inCenti[0], 290) << "2.5 + 0.4 dirt";
    EXPECT_EQ(v.inSlots[1].first, "sand") << "a fraction-only slot is not overwritten";
    EXPECT_EQ(v.inSlots[1].second * 100 + v.inCenti[1], 30);
    auto back = [&](const char* item) { long long centi = 0; std::lock_guard<std::mutex> l(viewMutex); for (const ItemOut& r : results) if (tables.name(r.item & ~kHotItem) == item) centi += (long long)r.count * 100 + r.centi; return centi; };
    EXPECT_EQ(back("stone"), 500 + 50) << "the 5 stone the sand's slot refused, and the macerator's 0.5";
    { std::lock_guard<std::mutex> l(viewMutex); results.clear(); }
    Factory::Extract(11, 1, 0); // take everything out of the chest
    Factory::WaitTicks(2);
    EXPECT_EQ(back("dirt"), 290);
    EXPECT_EQ(back("sand"), 30);

    // (#1849) An insert whose plot is gone comes back whole, its fraction too.
    { std::lock_guard<std::mutex> l(viewMutex); results.clear(); }
    Factory::Insert(99, 7, 0, "dirt", 2, 0, 50);
    Factory::WaitTicks(2);
    EXPECT_EQ(back("dirt"), 250) << "2.5 dirt back";

    // (#1848) Removing the chest gives back its contents with their fractions (0.4 dirt is a slot with count 0).
    Factory::InsertSlot(11, 1, 0, "dirt", 0, 0, 0, 40);
    Factory::InsertSlot(11, 1, 0, "sand", 2, 1, 0, 50);
    Factory::WaitTicks(2);
    { std::lock_guard<std::mutex> l(viewMutex); results.clear(); }
    {
        LayoutMsg L{};
        L.body = 11; L.plot = 1; L.version = 2; // the macerator only: the chest was broken
        std::vector<Int3> cells;
        for (int dz = 0; dz < 2; ++dz) for (int dy = 0; dy < 2; ++dy) for (int dx = 0; dx < 2; ++dx) cells.push_back({ 3 + dx, dy, dz });
        L.machines.push_back({ 1, PartType::Macerator }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
        std::lock_guard<std::mutex> q(queueMutex);
        layoutQueue.push_back(L);
    }
    Factory::WaitTicks(3);
    EXPECT_EQ(back("dirt"), 40) << "the chest's 0.4 dirt";
    EXPECT_EQ(back("sand"), 250) << "and its 2.5 sand";
    Factory::Stop();
    plots.clear(); plotIndexDirty = true;
    { std::lock_guard<std::mutex> l(viewMutex); results.clear(); }
}

// #1629 (playtest: "Chests with partial slots delete the item when a chest is broken"): a chest removed from the layout (broken)
// gives back every stack exactly - a fraction with its whole part (2.5 dirt), a fraction alone (0.5 sand), a whole stack (5
// stone) and an item with its own record (a composed pickaxe, #1446).
TEST(Factory, ABrokenChestGivesBackEveryStackExactly) {
    LoadRecipes();
    Factory::Start();
    LayoutMsg L{};
    L.body = 11; L.plot = 3; L.version = 1;
    std::vector<Int3> cells;
    for (int dz = 0; dz < 2; ++dz) for (int dy = 0; dy < 2; ++dy) for (int dx = 0; dx < 2; ++dx) cells.push_back({ dx, dy, dz });
    L.machines.push_back({ 0, PartType::Chest }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
    { std::lock_guard<std::mutex> q(queueMutex); layoutQueue.push_back(L); }
    Factory::WaitTicks(2);
    const std::string record = "head=bronze;w=7";
    Factory::InsertSlot(11, 3, 0, "dirt", 2, 0, 0, 50);   // 2.5 dirt
    Factory::InsertSlot(11, 3, 0, "sand", 0, 1, 0, 50);   // 0.5 sand alone
    Factory::InsertSlot(11, 3, 0, "stone", 5, 2);         // 5 stone
    Factory::InsertSlot(11, 3, 0, "bronze_pickaxe", 1, 3, 0, 0, record);
    Factory::WaitTicks(3);
    { std::lock_guard<std::mutex> v(viewMutex); results.clear(); }
    LayoutMsg gone{}; // the plot without its chest: broken
    gone.body = 11; gone.plot = 3; gone.version = 2;
    { std::lock_guard<std::mutex> q(queueMutex); layoutQueue.push_back(gone); }
    Factory::WaitTicks(3);
    long long dirt = 0, sand = 0, stone = 0; int picks = 0; std::string pickRecord;
    {
        std::lock_guard<std::mutex> l(viewMutex);
        for (const ItemOut& r : results) {
            const std::string id = tables.name(r.item & ~kHotItem);
            const long long centi = (long long)r.count * 100 + r.centi;
            if (id == "dirt") dirt += centi; else if (id == "sand") sand += centi; else if (id == "stone") stone += centi;
            else if (id == "bronze_pickaxe") { picks += r.count; pickRecord = r.data; }
        }
    }
    EXPECT_EQ(dirt, 250) << "2.5 dirt (2 came back: the fraction was dropped)";
    EXPECT_EQ(sand, 50) << "0.5 sand (a fraction-only stack came back as nothing)";
    EXPECT_EQ(stone, 500);
    EXPECT_EQ(picks, 1);
    EXPECT_EQ(pickRecord, record) << "the pickaxe keeps its own record";
    Factory::Stop();
    plots.clear(); plotIndexDirty = true;
    { std::lock_guard<std::mutex> l(viewMutex); results.clear(); }
}

// (#1446 step 2b) An item with its own record (a composed tool): a chest keeps it in a slot of its own, never merged, and gives
// it back with the record; a machine refuses it (automation never moves one) unless it is an assembler set to disassemble (the
// L7c hook); the save keeps the record.
TEST(Factory, AChestKeepsAnItemsRecordAndOnlyADisassemblerTakesOne) {
    LoadRecipes();
    Factory::Start();
    LayoutMsg L{};
    L.body = 11; L.plot = 2; L.version = 1;
    const PartType types[2] = { PartType::Chest, PartType::LvAssembler };
    for (int i = 0; i < 2; ++i) {
        std::vector<Int3> cells;
        for (int dz = 0; dz < 2; ++dz) for (int dy = 0; dy < 2; ++dy) for (int dx = 0; dx < 2; ++dx) cells.push_back({ i * 3 + dx, dy, dz });
        L.machines.push_back({ i, types[i] }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
    }
    { std::lock_guard<std::mutex> q(queueMutex); layoutQueue.push_back(L); }
    Factory::WaitTicks(2);
    { std::lock_guard<std::mutex> v(viewMutex); results.clear(); }
    const std::string d1 = "head=bronze;w=4", d2 = "head=bronze;w=9";
    Factory::InsertSlot(11, 2, 0, "bronze_pickaxe", 1, 3, 0, 0, d1); // into slot 3
    Factory::Insert(11, 2, 0, "bronze_pickaxe", 5, 0, 0, d2);        // routed: an empty slot of its own (count forced to 1)
    Factory::Insert(11, 2, 0, "bronze_pickaxe", 2);                  // plain ones: a slot of their own too, never onto a record
    Factory::Insert(11, 2, 1, "bronze_pickaxe", 1, 0, 0, d1);        // the assembler makes: it comes back
    Factory::WaitTicks(3);
    auto backData = [&]() { std::vector<std::string> d; std::lock_guard<std::mutex> l(viewMutex); for (const ItemOut& r : results) if (!r.data.empty()) d.push_back(r.data); return d; };
    EXPECT_EQ(backData(), std::vector<std::string>{ d1 }) << "an assembler making refuses an item with a record, and returns it whole";
    { std::lock_guard<std::mutex> l(viewMutex); results.clear(); }
    Factory::SetMode(11, 2, 1, 1);
    Factory::WaitTicks(2);
    Factory::Insert(11, 2, 1, "bronze_pickaxe", 1, 0, 0, d1);
    Factory::WaitTicks(3);
    EXPECT_TRUE(backData().empty()) << "set to disassemble it takes one (L7c)";
    Factory::View(11, 2, 1); // (the sim fills the one watched view: ask, wait, read)
    Factory::WaitTicks(3);
    const MachineView a = Factory::View(11, 2, 1);
    int inAsm = 0; for (const std::string& d : a.inData) inAsm += d == d1 ? 1 : 0;
    EXPECT_EQ(inAsm, 1);
    Factory::View(11, 2, 0);
    Factory::WaitTicks(3);
    const MachineView v = Factory::View(11, 2, 0);
    EXPECT_GE(v.inData.size(), 4u);
    if (v.inData.size() >= 4 && v.inSlots.size() >= 4) {
        EXPECT_EQ(v.inSlots[3].first, "bronze_pickaxe");
        EXPECT_EQ(v.inSlots[3].second, 1);
        EXPECT_EQ(v.inData[3], d1);
    }
    int withD2 = 0, plain = 0;
    for (size_t i = 0; i < v.inData.size(); ++i) {
        if (v.inData[i] == d2) { ++withD2; EXPECT_EQ(v.inSlots[i].second, 1) << "one item to a record"; }
        if (v.inData[i].empty() && v.inSlots[i].first == "bronze_pickaxe") plain += v.inSlots[i].second;
    }
    EXPECT_EQ(withD2, 1);
    EXPECT_EQ(plain, 2);
    // The save keeps the records; a fresh factory loads them back.
    Factory::Stop();
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_data_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 11);
    rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    std::remove(path.c_str());
    bool saved = false; for (const std::string& l : lines) saved |= l.find(" bronze_pickaxe|" + d1 + " 1") != std::string::npos;
    EXPECT_TRUE(saved) << "a record is saved as name|record";
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    Factory::LoadSaved(11, lines);
    ApplyLayout(L);
    PlotSim* ps = FindPlot(11, 2);
    ASSERT_TRUE(ps);
    const Machine& chest = ps->machines[ps->byPart.at(0)];
    int records = 0; for (int i = 0; i < kChestSlots; ++i) if (!chest.in[i].data.empty()) { ++records; EXPECT_EQ(chest.in[i].count, 1); }
    EXPECT_EQ(records, 2);
    EXPECT_EQ(CountItems(chest.in.data(), kChestSlots, tables.item("bronze_pickaxe")), 2) << "plain counts never include a record";
    const Machine& asm1 = ps->machines[ps->byPart.at(1)];
    EXPECT_EQ(asm1.mode, 1);
    bool asmKept = false; for (int i = 0; i < InSlots(asm1); ++i) asmKept |= asm1.in[i].data == d1;
    EXPECT_TRUE(asmKept);
    plots.clear(); plotIndexDirty = true; pendingStates.clear();
    { std::lock_guard<std::mutex> l(viewMutex); results.clear(); }
}

TEST(Factory, ARecordItemRefundedFromAnUnknownMachineKeepsItsRecord) {
    LoadRecipes();
    Factory::Start();
    { std::lock_guard<std::mutex> v(viewMutex); results.clear(); }
    const std::string d = "head=bronze;w=4";
    Factory::Insert(12, 3, 7, "bronze_pickaxe", 1, 0, 0, d);     // (#3471) kind 0 into a plot the sim never saw
    Factory::InsertSlot(12, 3, 8, "bronze_pickaxe", 1, 0, 0, 0, d); // kind 9, same
    Factory::WaitTicks(3);
    std::vector<std::string> dback;
    { std::lock_guard<std::mutex> v(viewMutex); for (const ItemOut& r : results) if (!r.data.empty()) dback.push_back(r.data); }
    EXPECT_EQ(dback.size(), 2u) << "both unknown-machine refunds carry the item's record";
    for (const std::string& s : dback) EXPECT_EQ(s, d);
    Factory::Stop();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    { std::lock_guard<std::mutex> v(viewMutex); results.clear(); }
}

TEST(Factory, FuelSentToAnUnknownMachineIsRefunded) { // (#5546)
    LoadRecipes();
    Factory::Start();
    { std::lock_guard<std::mutex> v(viewMutex); results.clear(); }
    Factory::InsertFuel(12, 3, 7, "coal", 5, 4);
    Factory::WaitTicks(3);
    int back = 0;
    { std::lock_guard<std::mutex> v(viewMutex); for (const ItemOut& r : results) if (r.item == tables.item("coal") && r.to == 4) back += r.count; }
    EXPECT_EQ(back, 5);
    Factory::Stop();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    { std::lock_guard<std::mutex> v(viewMutex); results.clear(); }
}

// (#996, ladder L4) The ore split, from machine_recipes.txt: the LV macerator alone gives half again as many ingots as the ore
// (crushed ore smelted 1:1); the MV chain (washer, centrifuge, dust smelted 1:1) gives twice as many, plus byproducts.
TEST(Factory, TheOreSplitGivesHalfAgainAtLvAndTwiceAtMv) {
    LoadRecipes();
    // Ratio out/in of `machine`'s recipe that takes `in` (the first such), counting its first output `out` (or its first).
    auto ratio = [](PartType machine, const std::string& in, const std::string& out) {
        const int inId = tables.item(in), outId = out.empty() ? -1 : tables.item(out);
        for (const auto& r : tables.recipes) {
            if (r.machine != machine || r.in.empty() || r.out.empty() || r.in[0].item != inId) continue;
            for (const auto& o : r.out) if (outId < 0 || o.item == outId) return (double)o.count / r.in[0].count;
        }
        return 0.0;
    };
    for (const char* metal : { "iron", "copper", "tin" }) {
        const std::string m = metal;
        const double crushed = ratio(PartType::Macerator, m + "_ore", m + "_crushed");
        const double basic = crushed * ratio(PartType::Furnace, m + "_crushed", m + "_ingot");
        const double full = crushed * ratio(PartType::OreWasher, m + "_crushed", m + "_purified") * ratio(PartType::Centrifuge, m + "_purified", m + "_dust")
                          * ratio(PartType::Furnace, m + "_dust", m + "_ingot");
        EXPECT_DOUBLE_EQ(basic, 1.5) << m << ": the LV macerator alone";
        EXPECT_DOUBLE_EQ(full, 2.0) << m << ": the MV chain";
    }
    EXPECT_GT(ratio(PartType::Centrifuge, "copper_purified", "gold_dust"), 0.0) << "gold still comes from the MV centrifuge";
}

// (#1271 L6) The steam lab: a rotation machine. Steered to tier 3 (the game's research labs set its variant), it turns steam
// packs into research units while a hand crank on its shaft turns, at the crank's speed; with nobody cranking it waits.
TEST(Factory, ASteamLabResearchesWhileItsShaftTurns) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L{};
    L.body = 7; L.plot = 91; L.version = 1;
    int part = 0;
    const int up = RotationPlot_OrientFor({ 0, 1, 0 });
    auto add = [&](PartType t, Int3 at, int orient = 0) {
        const Part pt = RotationPlot_PartAt(t, at, orient);
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(pt, fp);
        if (IsMachine(t)) {
            std::vector<Int3> cells;
            for (const auto& c : fp) cells.push_back(c.first);
            L.machines.push_back({ part, t }); L.machineCells.push_back(cells); L.machineVariant.push_back(t == PartType::SteamLab ? "research_t3" : "");
        }
        RotationPartMsg rm;
        if (RotationPlot_Describe(pt, part, rm)) L.rotation.push_back(rm);
        return part++;
    };
    const int lab = add(PartType::SteamLab, { 0, 0, 0 });
    add(PartType::Shaft, { 0, 2, 0 }, up);
    const int crank = add(PartType::HandCrank, { 0, 3, 0 }, up);
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(7, 91);
    Machine& m = ps.machines[ps.byPart.at(lab)];
    int buckets = 0;
    InsertInto(m, tables.item("steam_pack"), 4, false, buckets);
    long long made = 0; int active = 0;
    for (int t = 0; t < 300; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(m.out, kSlots, tables.item("research_t3")), 0) << "nobody turns the crank: no research";
    for (int t = 0; t < 450; ++t) { ps.rot.Hold(crank); TickPlot(ps, 1, made, active); }
    EXPECT_EQ(CountItems(m.out, kSlots, tables.item("research_t3")), 2) << "450 ticks at the crank's 32 RPM (its rated speed): two 200-tick units";
    EXPECT_EQ(CountItems(m.in.data(), InSlots(m), tables.item("steam_pack")), 2);
    plots.clear(); plotIndexDirty = true;
}
// (#211, #1271 L2) Metallurgy: a bloomery makes iron blooms from ore and charcoal (400 ticks a bloom); bellows against it, their
// shaft cranked, make it up to twice as fast; an anvil hammers a bloom into an ingot only as far as a player's strikes go.
TEST(Factory, ABloomeryWithBellowsAndAnAnvilMakeIron) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    auto run = [](bool cranked) {
        LayoutMsg L{};
        L.body = 7; L.plot = cranked ? 93 : 92; L.version = 1;
        int part = 0;
        const int up = RotationPlot_OrientFor({ 0, 1, 0 });
        auto add = [&](PartType t, Int3 at, int orient = 0) {
            const Part pt = RotationPlot_PartAt(t, at, orient);
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(pt, fp);
            if (IsMachine(t)) {
                std::vector<Int3> cells;
                for (const auto& c : fp) cells.push_back(c.first);
                L.machines.push_back({ part, t }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
            }
            RotationPartMsg rm;
            if (RotationPlot_Describe(pt, part, rm)) L.rotation.push_back(rm);
            return part++;
        };
        const int bloomery = add(PartType::Bloomery, { 0, 0, 0 });
        add(PartType::Bellows, { 2, 0, 0 }, up);               // against the bloomery's side, its shaft up
        add(PartType::Shaft, { 2, 1, 0 }, up);
        const int crank = add(PartType::HandCrank, { 2, 2, 0 }, up);
        ApplyLayout(L);
        PlotSim& ps = *FindPlot(7, L.plot);
        Machine& m = ps.machines[ps.byPart.at(bloomery)];
        EXPECT_GE(m.bellows, 0) << "the bloomery finds the bellows touching it";
        int b = 0;
        InsertInto(m, tables.item("iron_ore"), 8, false, b);
        InsertInto(m, tables.item("charcoal"), 8, false, b);
        long long made = 0; int active = 0;
        for (int t = 0; t < 1210; ++t) { if (cranked) ps.rot.Hold(crank); TickPlot(ps, 1, made, active); }
        return CountItems(m.out, kSlots, tables.item("iron_bloom"));
    };
    EXPECT_EQ(run(false), 3) << "1210 ticks, 400 a bloom, no air";
    EXPECT_GE(run(true), 5) << "with the bellows blowing (the crank's 32 RPM, over their 16 rated): nearly twice as fast";

    // The anvil: a bloom needs 120 ticks of work, 40 a strike: two strikes leave it unfinished, the third finishes it.
    LayoutMsg L{};
    L.body = 7; L.plot = 94; L.version = 1;
    L.machines.push_back({ 0, PartType::Anvil }); L.machineCells.push_back({ { 0, 0, 0 } }); L.machineVariant.push_back("");
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(7, 94);
    Machine& anvil = ps.machines[0];
    int b = 0;
    InsertInto(anvil, tables.item("iron_bloom"), 1, false, b);
    long long made = 0; int active = 0;
    for (int t = 0; t < 200; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(anvil.out, kSlots, tables.item("iron_ingot")), 0) << "nobody hammers: nothing";
    for (int s = 0; s < 2; ++s) { anvil.strike = std::min(anvil.strike + kStrikeTicks, 2 * kStrikeTicks); for (int t = 0; t < 60; ++t) TickPlot(ps, 1, made, active); }
    EXPECT_EQ(CountItems(anvil.out, kSlots, tables.item("iron_ingot")), 0) << "two strikes: not yet";
    anvil.strike = std::min(anvil.strike + kStrikeTicks, 2 * kStrikeTicks);
    for (int t = 0; t < 60; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(anvil.out, kSlots, tables.item("iron_ingot")), 1) << "the third strike: an ingot";
    plots.clear(); plotIndexDirty = true;
}
// (#1219, user 2026-11-22) The anvil's jobs on a composed copy, hammered: with a unit of its head's material, a repair (wear
// down by half its durability, the unit used); without one, its last gem comes out (or breaks); nothing to do: it waits.
TEST(Factory, AnAnvilRepairsACopyAndTakesAGemOut) {
    LoadRecipes();
    ASSERT_TRUE(Composed_Load());
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L{};
    L.body = 7; L.plot = 95; L.version = 1;
    L.machines.push_back({ 0, PartType::Anvil }); L.machineCells.push_back({ { 0, 0, 0 } }); L.machineVariant.push_back("");
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(7, 95);
    Machine& anvil = ps.machines[0];
    long long made = 0; int active = 0;
    auto hammer = [&](int strikes) { for (int s = 0; s < strikes; ++s) { anvil.strike = std::min(anvil.strike + kStrikeTicks, 2 * kStrikeTicks); anvil.dirty = true; /* (as a strike does: it wakes the anvil) */ for (int t = 0; t < 60; ++t) TickPlot(ps, 1, made, active); } };
    auto outCopy = [&]() -> Stack* { for (int q = 0; q < kSlots; ++q) if (anvil.out[q].count > 0 && !anvil.out[q].data.empty()) return &anvil.out[q]; return nullptr; };
    EXPECT_TRUE(Accepts(PartType::Anvil, tables.item("bronze_ingot"))) << "a repair unit goes in";
    EXPECT_TRUE(Accepts(PartType::Anvil, tables.item("stone")));
    EXPECT_FALSE(Accepts(PartType::Anvil, tables.item("dirt")));
    // A worn bronze sword with a ruby, and a bronze ingot: repaired first (the ingot is there), the ruby kept.
    const std::string worn = ItemData::Set(ItemData::SetInt(Composed_MakeData("bronze"), "w", 300), "j", "ruby");
    const ComposedStats w0 = Composed_Stats("weapon_sword", worn);
    anvil.in[0] = Stack{}; anvil.in[0].item = tables.item("weapon_sword"); anvil.in[0].count = 1; anvil.in[0].data = worn;
    int b = 0;
    InsertInto(anvil, tables.item("bronze_ingot"), 1, false, b);
    for (int t = 0; t < 100; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(outCopy(), nullptr) << "nobody hammers: nothing";
    hammer(1);
    EXPECT_EQ(outCopy(), nullptr) << "one strike: not yet";
    hammer(1);
    Stack* r = outCopy();
    ASSERT_NE(r, nullptr) << "two strikes: repaired";
    EXPECT_EQ(ItemData::GetInt(r->data, "w", 0), std::max(0, w0.wear - w0.durability / 2)) << "wear down by half its durability";
    EXPECT_EQ(ItemData::Get(r->data, "j"), "ruby") << "a repair keeps the gem";
    EXPECT_EQ(CountItems(anvil.in.data(), InSlots(anvil), tables.item("bronze_ingot")), 0) << "the ingot used";
    // Back on the anvil with no ingot: its ruby comes out (or breaks), the sword without it.
    const std::string repaired = r->data;
    *r = Stack{};
    anvil.in[0] = Stack{}; anvil.in[0].item = tables.item("weapon_sword"); anvil.in[0].count = 1; anvil.in[0].data = repaired;
    hammer(2);
    r = outCopy();
    ASSERT_NE(r, nullptr);
    EXPECT_EQ(ItemData::Get(r->data, "j"), "") << "the gem is out";
    const int rubies = CountItems(anvil.out, kSlots, tables.item("ruby"));
    EXPECT_LE(rubies, 1) << "the ruby back, or broken";
    // Nothing to do (no wear to mend with no unit, no gem): it waits, no recipe runs.
    *r = Stack{};
    anvil.in[0] = Stack{}; anvil.in[0].item = tables.item("weapon_sword"); anvil.in[0].count = 1; anvil.in[0].data = Composed_MakeData("bronze");
    hammer(2);
    EXPECT_EQ(outCopy(), nullptr) << "nothing to do: it stays on the anvil";
    EXPECT_EQ(anvil.in[0].data, Composed_MakeData("bronze"));
    // Over many removals the break rate is about 25% (GUESS).
    int broke = 0;
    for (int k = 0; k < 200; ++k) {
        for (int q = 0; q < kSlots; ++q) anvil.out[q] = Stack{};
        anvil.in[0] = Stack{}; anvil.in[0].item = tables.item("weapon_sword"); anvil.in[0].count = 1; anvil.in[0].data = ItemData::Set(Composed_MakeData("bronze"), "j", "ruby");
        tickCount += 7;
        hammer(2);
        broke += CountItems(anvil.out, kSlots, tables.item("ruby")) == 0 ? 1 : 0;
    }
    EXPECT_GT(broke, 25);
    EXPECT_LT(broke, 80) << "about a quarter of 200";
    tickCount = 0;
    plots.clear(); plotIndexDirty = true;
}

// (#1613) The forge session at an anvil: a re-forge (mode 1: a copy and a unit of its head's material) plays its head's pattern
// and the copy comes out at the better of its old quality and the new one (capped by the anvil and the smith), its wear reset
// and the unit used.
TEST(Factory, ReforgeRaisesQualityCostsMaterialAndResetsWear) {
    LoadRecipes();
    ASSERT_TRUE(Composed_Load());
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L{};
    L.body = 7; L.plot = 96; L.version = 1;
    L.machines.push_back({ 0, PartType::Anvil }); L.machineCells.push_back({ { 0, 0, 0 } }); L.machineVariant.push_back("");
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(7, 96);
    Machine& anvil = ps.machines[0];
    long long made = 0; int active = 0;
    anvil.mode = 1;
    auto reforge = [&](const std::string& copy) -> std::string { // the copy struck until it comes out; "" if it never did
        for (int q = 0; q < kSlots; ++q) anvil.out[q] = Stack{};
        anvil.in[0] = Stack{}; anvil.in[0].item = tables.item("tool_pickaxe"); anvil.in[0].count = 1; anvil.in[0].data = copy;
        int b = 0;
        InsertInto(anvil, tables.item("bronze_ingot"), 1, false, b);
        for (int t = 0; t < 900; ++t) {
            anvil.strokes = 1; anvil.dirty = true;
            TickPlot(ps, 1, made, active);
            for (int q = 0; q < kSlots; ++q) if (anvil.out[q].count > 0 && !anvil.out[q].data.empty()) return anvil.out[q].data;
        }
        return std::string();
    };
    const std::string worn = ItemData::SetInt(Composed_MakeData("bronze"), "w", 120);
    const std::string r1 = reforge(worn);
    ASSERT_FALSE(r1.empty()) << "the strikes finish the re-forge";
    EXPECT_GE(ItemData::GetInt(r1, "q", 100), 110) << "a solved pattern at the bronze anvil is Fine";
    EXPECT_LE(ItemData::GetInt(r1, "q", 100), Forge_AnvilCap(1)) << "never over the anvil's cap";
    EXPECT_EQ(ItemData::GetInt(r1, "w", -1), 0) << "wear reset";
    EXPECT_EQ(CountItems(anvil.in.data(), InSlots(anvil), tables.item("bronze_ingot")), 0) << "an ingot of the head's metal used";
    // Better already: it keeps its 125 (max of old and new)
    EXPECT_EQ(ItemData::GetInt(reforge(ItemData::SetInt(Composed_MakeData("bronze"), "q", 125)), "q", 100), 125);
    // A smith's skill cap holds the new quality: 105 over the old 100
    Factory::SetSmithingSkillCap(105);
    EXPECT_EQ(ItemData::GetInt(reforge(Composed_MakeData("bronze")), "q", 100), 105);
    Factory::SetSmithingSkillCap(130);
    plots.clear(); plotIndexDirty = true;
}

// (#3361 slice 2) The smith's forge perks: a repair gives more durability back, a forged head can keep its metal; a joined
// smith's own travel on his request.
TEST(Factory, SmithingPerksRepairMoreAndSaveMetal) {
    LoadRecipes();
    ASSERT_TRUE(Composed_Load());
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L{};
    L.body = 7; L.plot = 94; L.version = 1;
    L.machines.push_back({ 0, PartType::Anvil }); L.machineCells.push_back({ { 0, 0, 0 } }); L.machineVariant.push_back("");
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(7, 94);
    Machine& anvil = ps.machines[0];
    long long made = 0; int active = 0;
    const std::string worn = ItemData::SetInt(Composed_MakeData("bronze"), "w", Composed_Stats("tool_pickaxe", Composed_MakeData("bronze")).durability);
    const int durability = Composed_Stats("tool_pickaxe", worn).durability;
    auto repair = [&]() -> int { // the wear left after one repair
        for (int q = 0; q < kSlots; ++q) anvil.out[q] = Stack{};
        anvil.in[0] = Stack{}; anvil.in[0].item = tables.item("tool_pickaxe"); anvil.in[0].count = 1; anvil.in[0].data = worn;
        int b = 0;
        InsertInto(anvil, tables.item("bronze_ingot"), 1, false, b);
        for (int t = 0; t < 2 * kAnvilJobTicks; ++t) {
            anvil.strike = kStrikeTicks; anvil.dirty = true;
            TickPlot(ps, 1, made, active);
            for (int q = 0; q < kSlots; ++q) if (anvil.out[q].count > 0 && !anvil.out[q].data.empty()) return ItemData::GetInt(anvil.out[q].data, "w", 0);
        }
        return -1;
    };
    EXPECT_EQ(repair(), durability - durability / 2);
    Factory::SetSmithingPerks(20, 0);
    EXPECT_EQ(repair(), durability - durability / 2 - durability * 20 / 100);
    Factory::SetSmithingPerks(0, 0);

    anvil.in[0] = Stack{};
    const int head = tables.item("iron_pick_head"), ingot = tables.item("iron_ingot");
    const std::vector<ForgeMove> plan = Forge_Solve(*Forge_PatternFor("iron_pick_head"), Forge_MetalTier("iron_ingot"));
    auto headsOut = [&]() { int n = 0; for (int q = 0; q < kSlots; ++q) if (anvil.out[q].item == head) n += anvil.out[q].count; return n; }; // (a forged head carries its quality)
    auto metalLeft = [&](Factory::Smith smith) -> int { // ingots left after one head forged from a stack of 8
        for (int q = 0; q < kSlots; ++q) { anvil.in[q] = Stack{}; anvil.out[q] = Stack{}; }
        anvil.pick = head; int b = 0;
        InsertInto(anvil, ingot, 8, false, b);
        anvil.dirty = true; anvil.asleep = false;
        TickPlot(ps, 1, made, active);
        for (const ForgeMove& mv : plan) { EXPECT_TRUE(Factory::ForgeStroke(7, 94, 0, mv, smith)); TickPlot(ps, 1, made, active); }
        EXPECT_TRUE(Factory::ForgeFinish(7, 94, 0, smith));
        for (int t = 0; t < 5 && headsOut() == 0; ++t) TickPlot(ps, 1, made, active);
        EXPECT_EQ(headsOut(), 1);
        return CountItems(anvil.in.data(), InSlots(anvil), ingot);
    };
    const int plain = metalLeft({});
    Factory::SetSmithingPerks(0, 100);
    EXPECT_EQ(metalLeft({}), plain + 1) << "the local smith keeps one";
    EXPECT_EQ(metalLeft({ 130, 0, 0 }), plain) << "a joined smith without the perk does not get the host's";
    Factory::SetSmithingPerks(0, 0);
    EXPECT_EQ(metalLeft({ 130, 0, 100 }), plain + 1) << "a joined smith's own";
    plots.clear(); plotIndexDirty = true;
}

// (#5123) A re-forge session ends when its tool or its material is taken off the anvil.
TEST(Factory, TakingAReforgeOffTheAnvilEndsItsSession) {
    LoadRecipes();
    ASSERT_TRUE(Composed_Load());
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L{};
    L.body = 7; L.plot = 99; L.version = 1;
    L.machines.push_back({ 0, PartType::Anvil }); L.machineCells.push_back({ { 0, 0, 0 } }); L.machineVariant.push_back("");
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(7, 99);
    Machine& anvil = ps.machines[0];
    long long made = 0; int active = 0;
    anvil.mode = 1;
    for (int taken = 0; taken < 2; ++taken) { // 0: the tool, 1: the material
        anvil.in[0] = Stack{}; anvil.in[0].item = tables.item("tool_pickaxe"); anvil.in[0].count = 1; anvil.in[0].data = Composed_MakeData("bronze");
        anvil.in[1] = Stack{}; anvil.in[1].item = tables.item("bronze_ingot"); anvil.in[1].count = 1;
        anvil.dirty = true; TickPlot(ps, 1, made, active);
        ASSERT_EQ(anvil.forgeJob, -2) << "a re-forge session";
        anvil.in[taken] = Stack{}; anvil.dirty = true; TickPlot(ps, 1, made, active);
        EXPECT_EQ(anvil.forgeJob, -1) << taken;
        EXPECT_EQ(anvil.forgePat, nullptr) << taken;
    }
    plots.clear(); plotIndexDirty = true;
}

// (#1613) A struck head carries Forge_Quality's result as its q (Fine, not Common, at the bronze anvil); the Quick forge makes
// it 95 in one strike.
TEST(Factory, AStruckHeadCarriesTheForgedQuality) {
    LoadRecipes();
    ASSERT_TRUE(Composed_Load());
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L{};
    L.body = 7; L.plot = 98; L.version = 1;
    L.machines.push_back({ 0, PartType::Anvil }); L.machineCells.push_back({ { 0, 0, 0 } }); L.machineVariant.push_back("");
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(7, 98);
    Machine& anvil = ps.machines[0];
    long long made = 0; int active = 0;
    int strokesPlayed = 0;
    auto forge = [&]() -> const Stack* {
        for (int q = 0; q < kSlots; ++q) anvil.out[q] = Stack{};
        strokesPlayed = 0;
        anvil.pick = tables.item("iron_hammer_head");
        int b = 0;
        InsertInto(anvil, tables.item("iron_ingot"), 1, false, b);
        for (int t = 0; t < 900; ++t) {
            anvil.strokes = 1; anvil.dirty = true;
            TickPlot(ps, 1, made, active);
            ++strokesPlayed;
            for (int q = 0; q < kSlots; ++q) if (anvil.out[q].count > 0 && anvil.out[q].item == tables.item("iron_hammer_head")) return &anvil.out[q];
        }
        return nullptr;
    };
    const Stack* h = forge();
    ASSERT_NE(h, nullptr);
    EXPECT_GE(strokesPlayed, 20) << "a head takes as many strikes as its pattern has strokes";
    EXPECT_GE(ItemData::GetInt(h->data, "q", 100), 110) << "Fine, not Common";
    EXPECT_LE(ItemData::GetInt(h->data, "q", 100), 118);
    EXPECT_EQ(anvil.quality, 100) << "used once";
    ASSERT_TRUE(Factory::SetQuickForge(7, 98, 0, true));
    h = forge();
    ASSERT_NE(h, nullptr);
    EXPECT_EQ(ItemData::GetInt(h->data, "q", 100), Forge_QuickQuality());
    plots.clear(); plotIndexDirty = true;
}

// (#1473) Every part material with an ingot has all eight head parts: an item, an anvil recipe from its ingot, a haftable
// copy (disassembly: the test below). A new metal row fails here until it gets heads or joins the list of the ones left out.
TEST(Factory, EveryHeadMetalHasItsHeadsAndAnvilRecipes) {
    UnitTest::EnsureItemDB();
    LoadRecipes();
    ASSERT_TRUE(Composed_Load());
    // lead and brass: no better than a stone / steel head; invar and electrum: no ruling; bronze is cast and titanium hand made
    const std::set<std::string> leftOut = { "lead", "brass", "invar", "electrum", "bronze", "titanium" };
    const std::pair<const char*, const char*> parts[] = {
        { "pick_head", "tool_pickaxe" }, { "shovel_head", "tool_shovel" }, { "axe_head", "tool_axe" }, { "hoe_head", "tool_hoe" },
        { "blade", "weapon_sword" }, { "spearhead", "weapon_spear" }, { "mace_head", "weapon_mace" }, { "hammer_head", "tool_hammer" } };
    int metals = 0;
    for (const std::string& m : Composed_MaterialIds()) {
        const std::string ingot = m + "_ingot";
        if (leftOut.count(m) || !itemDB.find(ingot.c_str())) continue;
        ++metals;
        // silver is a tier 2 tool that forges like bronze
        EXPECT_EQ(Forge_MetalTier(m), m == "silver" ? Forge_MetalTier("bronze") : Composed_Material(m)->tier) << m;
        for (const auto& [part, cls] : parts) {
            const std::string head = m + "_" + part;
            ASSERT_NE(itemDB.find(head.c_str()), nullptr) << head;
            int found = 0;
            for (const auto& r : tables.recipes)
                if (r.machine == PartType::Anvil && !r.out.empty() && r.out[0].item == tables.item(head.c_str()) && !r.in.empty() && r.in[0].item == tables.item(ingot.c_str())) ++found;
            EXPECT_EQ(found, 1) << head;
            EXPECT_NE(Composed_FromParts(cls, { head }), "") << head;
        }
    }
    EXPECT_EQ(metals, 10) << "iron, steel and the eight of #1473";
}

// (#5324) Every composed tool and weapon of every head metal, made with its class's head count (assembly_slots.txt), gives
// back no more of any metal than its heads cost (no handle or binding item is metal: the default ones are never paid for).
TEST(Factory, DisassemblyNeverReturnsMoreMetalThanTheItemTook) {
    UnitTest::EnsureItemDB();
    LoadRecipes();
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Disassembly_Load());
    std::map<std::string, int> heads; // class -> head parts one copy takes
    std::ifstream slots("resources/data/assembly_slots.txt");
    for (std::string line; std::getline(slots, line);) {
        std::istringstream in(line);
        std::string cls, bar, part; int n = 0;
        if (in >> cls >> bar >> part >> bar >> n && cls[0] != '#') heads[cls] = n;
    }
    ASSERT_EQ(heads.size(), 10u);
    // The ingots of `metal` one head takes: forged at the anvil, cast in the kiln (bronze) or made by hand (titanium); -1: no recipe
    auto headCost = [&](const std::string& metal, const std::string& part) {
        const std::string head = metal + "_" + part;
        const int ingot = tables.item((metal + "_ingot").c_str());
        for (const auto& r : tables.recipes) {
            if (r.out.empty()) continue;
            const std::string out = tables.name(r.out[0].item);
            if (out != head && out != "rough_" + head) continue;
            for (const auto& in : r.in) if (in.item == ingot) return (int)in.count;
        }
        std::ifstream hand("resources/data/recipes.txt");
        for (std::string line; std::getline(hand, line);) {
            std::istringstream in(line);
            std::string out, n, eq, item; int count = 0;
            if (in >> out >> n >> eq >> item >> count && out == head && item == metal + "_ingot") return count;
        }
        return -1;
    };
    const char* metals[] = { "bronze", "iron", "steel", "titanium", "copper", "zinc", "gold", "nickel", "silver", "chromium", "aluminium", "tungsten" };
    for (const std::string m : metals) {
        for (const auto& [cls, count] : heads) {
            const ComposedClass* c = Composed_Class(cls);
            ASSERT_NE(c, nullptr) << cls;
            std::string part = c->headPart;
            std::replace(part.begin(), part.end(), ' ', '_');
            int cost = headCost(m, part);
            // No recipe (titanium weapons, bronze shovel and hoe: found only): bounded by what the iron one costs
            if (cost < 0) cost = headCost("iron", part);
            ASSERT_GT(cost, 0) << m << " " << part;
            const std::string data = Composed_FromParts(cls, { m + "_" + part });
            ASSERT_NE(data, "") << m << " " << cls;
            DisassemblyEntry e;
            ASSERT_TRUE(Disassembly_Composed(cls, data, e)) << m << " " << cls;
            int back = 0;
            for (const DisassemblyPart& p : e.parts) {
                const bool ingot = p.item.size() > 6 && p.item.compare(p.item.size() - 6, 6, "_ingot") == 0;
                if (!ingot) continue;
                EXPECT_EQ(p.item, m + "_ingot") << m << " " << cls << ": a metal that was never put in";
                back += p.count;
            }
            EXPECT_GT(back, 0) << m << " " << cls;
            EXPECT_LE(back, cost * count) << m << " " << cls << ": disassembly must not make ingots";
        }
    }
}

// (#5602) Every composed tool and weapon that can be made, assembled with and without a binding or crafted by its own
// recipe, gives back no more of any item than went into it.
TEST(Factory, DisassemblyNeverReturnsMoreOfAnyItemThanTheToolTook) {
    UnitTest::EnsureItemDB();
    LoadRecipes();
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Disassembly_Load());
    BuildDisassemblyIndex(); // (other tests leave their own)
    using Cost = std::map<std::string, double>;
    // An item as the materials it takes: the cheapest way of each, down to stone, planks, fibre, hide and ingots
    std::function<Cost(const std::string&)> raw = [&](const std::string& id) -> Cost {
        const std::string item = id == "any_stone" ? "stone" : id == "any_planks" ? "oak_planks" : id;
        const bool material = item == "stone" || item == "oak_planks" || item == "fibre" || item == "hide" ||
                              (item.size() > 6 && item.compare(item.size() - 6, 6, "_ingot") == 0);
        std::vector<Cost> ways;
        if (!material) {
            for (const ::Recipe& r : itemDB.recipes()) {
                if (r.output != item || r.formShape || !r.variant.empty()) continue;
                Cost c;
                for (const auto& [in, n] : r.inputs) for (const auto& [m, v] : raw(in)) c[m] += v * n / r.outputCount;
                ways.push_back(std::move(c));
            }
            for (const auto& r : tables.recipes) {
                // (the forging and casting of heads only: the macerator and its like undo items)
                if ((r.machine != PartType::Anvil && r.machine != PartType::Kiln) || r.out.empty() || tables.name(r.out[0].item) != item) continue;
                Cost c;
                for (const auto& in : r.in) for (const auto& [m, v] : raw(tables.name(in.item))) c[m] += v * in.count / r.out[0].count;
                ways.push_back(std::move(c));
            }
        }
        if (ways.empty()) return { { item, 1.0 } };
        Cost least = ways[0];
        for (const Cost& w : ways) for (auto& [m, v] : least) v = std::min(v, w.count(m) ? w.at(m) : 0.0);
        return least;
    };
    int checked = 0;
    auto check = [&](const std::string& cls, const std::vector<std::pair<std::string, int>>& took, const std::string& how) {
        std::vector<std::string> ids;
        Cost cost;
        for (const auto& [in, n] : took) { ids.push_back(in); for (const auto& [m, v] : raw(in)) cost[m] += v * n; }
        const std::string data = Composed_FromParts(cls, ids);
        ASSERT_NE(data, "") << cls << " " << how;
        DisassemblyEntry e;
        ASSERT_TRUE(Disassembly_Composed(cls, data, e)) << cls << " " << how;
        for (const DisassemblyPart& p : e.parts) EXPECT_LE(p.count, cost[p.item]) << cls << " " << how << ": " << p.item;
        ++checked;
    };
    int classes = 0;
    for (const std::string cls : { "tool_pickaxe", "tool_shovel", "tool_axe", "tool_hoe", "tool_hammer", "weapon_knife",
                                   "weapon_sword", "weapon_greatsword", "weapon_spear", "weapon_mace" }) {
        int head = 0, handle = 0, binding = 0;
        ASSERT_TRUE(Composed_SlotCounts(cls, head, handle, binding)) << cls;
        std::string part = Composed_Class(cls)->headPart;
        std::replace(part.begin(), part.end(), ' ', '_');
        for (const std::string& m : Composed_MaterialIds()) {
            const std::string headItem = m + "_" + part;
            if (!itemDB.find(headItem)) continue; // no such head: found only
            std::vector<std::pair<std::string, int>> parts = { { headItem, head }, { "wood_handle", handle } };
            check(cls, parts, m + " assembled without binding");
            if (binding > 0) { parts.push_back({ "fibre_binding", binding }); check(cls, parts, m + " assembled with binding"); }
            for (const ::Recipe& r : itemDB.recipes()) {
                if (r.output != cls) continue;
                if (std::any_of(r.inputs.begin(), r.inputs.end(), [&](const auto& in) { return in.first == headItem; }))
                    check(cls, r.inputs, m + " crafted");
            }
        }
        ++classes;
    }
    EXPECT_EQ(classes, 10);
    EXPECT_GT(checked, 100);
}

// (#5658) Every armour piece made by a hand or machine recipe gives back no more of any item than it took, the
// pressed plate costing 1 ingot against the part line's 2 per plate.
TEST(Factory, DisassemblyNeverReturnsMoreOfAnyItemThanTheArmourTook) {
    UnitTest::EnsureItemDB();
    LoadRecipes();
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Disassembly_Load());
    using Cost = std::map<std::string, double>;
    // An item as the materials it takes: the cheapest way of each, down to stone, planks, fibre, hide and ingots
    std::function<Cost(const std::string&)> raw = [&](const std::string& id) -> Cost {
        const std::string item = id == "any_stone" ? "stone" : id == "any_planks" ? "oak_planks" : id;
        const bool material = item == "stone" || item == "oak_planks" || item == "fibre" || item == "hide" ||
                              (item.size() > 6 && item.compare(item.size() - 6, 6, "_ingot") == 0);
        std::vector<Cost> ways;
        if (!material) {
            for (const ::Recipe& r : itemDB.recipes()) {
                if (r.output != item || r.formShape || !r.variant.empty()) continue;
                Cost c;
                for (const auto& [in, n] : r.inputs) for (const auto& [m, v] : raw(in)) c[m] += v * n / r.outputCount;
                ways.push_back(std::move(c));
            }
            for (const auto& r : tables.recipes) {
                if (r.out.size() != 1 || tables.name(r.out[0].item) != item) continue;
                Cost c;
                for (const auto& in : r.in) for (const auto& [m, v] : raw(tables.name(in.item))) c[m] += v * in.count / r.out[0].count;
                ways.push_back(std::move(c));
            }
        }
        if (ways.empty()) return { { item, 1.0 } };
        Cost least = ways[0];
        for (const Cost& w : ways) for (auto& [m, v] : least) v = std::min(v, w.count(m) ? w.at(m) : 0.0);
        return least;
    };
    const std::set<std::string> armour = { "armour_head", "armour_chest", "armour_legs", "armour_feet" };
    int checked = 0;
    for (const ::Recipe& r : itemDB.recipes()) {
        if (!armour.count(r.output)) continue;
        std::vector<std::string> ids;
        Cost cost;
        for (const auto& [in, n] : r.inputs) { ids.push_back(in); for (const auto& [m, v] : raw(in)) cost[m] += v * n; }
        const std::string data = Composed_FromParts(r.output, ids);
        ASSERT_NE(data, "") << r.output << " hand";
        DisassemblyEntry e;
        ASSERT_TRUE(Disassembly_Composed(r.output, data, e)) << r.output << " hand";
        for (const DisassemblyPart& p : e.parts) EXPECT_LE(p.count, cost[p.item]) << r.output << " hand: " << p.item;
        ++checked;
    }
    for (const auto& r : tables.recipes) {
        if (r.out.size() != 1 || !armour.count(tables.name(r.out[0].item))) continue;
        const std::string output = tables.name(r.out[0].item);
        std::vector<std::string> ids;
        Cost cost;
        for (const auto& in : r.in) { ids.push_back(tables.name(in.item)); for (const auto& [m, v] : raw(tables.name(in.item))) cost[m] += v * in.count; }
        const std::string data = Composed_FromParts(output, ids);
        ASSERT_NE(data, "") << output << " machine";
        DisassemblyEntry e;
        ASSERT_TRUE(Disassembly_Composed(output, data, e)) << output << " machine";
        for (const DisassemblyPart& p : e.parts) EXPECT_LE(p.count, cost[p.item]) << output << " machine: " << p.item;
        ++checked;
    }
    ASSERT_GE(checked, 32);
}

// (#5043) A placed anvil's step is its tier: a steel anvil caps a struck head at Forge_AnvilCap steel, a tungsten steel one at its
// value (GUESS caps); both anvils and their recipes are in the data.
TEST(Factory, ASteelAndATungstenSteelAnvilRaiseTheForgeCap) {
    UnitTest::EnsureItemDB();
    LoadRecipes();
    ASSERT_TRUE(Composed_Load());
    ASSERT_NE(itemDB.find("steel_anvil"), nullptr);
    ASSERT_NE(itemDB.find("tungsten_steel_anvil"), nullptr);
    int found = 0;
    for (const ::Recipe& r : itemDB.recipes()) if (r.output == "steel_anvil" || r.output == "tungsten_steel_anvil") ++found;
    EXPECT_EQ(found, 2) << "a recipe for each";
    int best[3] = { 0, 0, 0 };
    for (int step = 0; step <= 2; ++step) {
        plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
        LayoutMsg L{};
        L.body = 7; L.plot = 97; L.version = 1;
        L.machines.push_back({ 0, PartType::Anvil }); L.machineCells.push_back({ { 0, 0, 0 } }); L.machineVariant.push_back("");
        L.machineStep.push_back((uint8_t)step);
        ApplyLayout(L);
        PlotSim& ps = *FindPlot(7, 97);
        Machine& anvil = ps.machines[0];
        EXPECT_EQ(Forge_AnvilCap(anvil.anvilTier), step == 0 ? 118 : step == 1 ? 126 : 130);
        long long made = 0; int active = 0;
        anvil.pick = tables.item("iron_hammer_head");
        int b = 0;
        InsertInto(anvil, tables.item("iron_ingot"), 1, false, b);
        for (int t = 0; t < 900; ++t) {
            anvil.strokes = 1; anvil.dirty = true;
            TickPlot(ps, 1, made, active);
            bool got = false;
            for (int q = 0; q < kSlots; ++q) if (anvil.out[q].count > 0 && anvil.out[q].item == tables.item("iron_hammer_head")) { best[step] = ItemData::GetInt(anvil.out[q].data, "q", 100); got = true; }
            if (got) break;
        }
        EXPECT_LE(best[step], Forge_AnvilCap(1 + step));
    }
    EXPECT_GT(best[1], 118) << "a steel anvil lifts a perfect head past the bronze cap";
    EXPECT_GT(best[2], 126) << "a tungsten steel anvil past the steel cap";
    plots.clear(); plotIndexDirty = true;
}

// (#5163) A step past the last anvil (a bad save or message) is held at tungsten steel.
TEST(Factory, AnOutOfRangeAnvilStepHoldsTheTopForgeCap) {
    UnitTest::EnsureItemDB();
    LoadRecipes();
    ASSERT_TRUE(Composed_Load());
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L{};
    L.body = 7; L.plot = 97; L.version = 1;
    L.machines.push_back({ 0, PartType::Anvil }); L.machineCells.push_back({ { 0, 0, 0 } }); L.machineVariant.push_back("");
    L.machineStep.push_back(9);
    ApplyLayout(L);
    const Machine& anvil = FindPlot(7, 97)->machines[0];
    EXPECT_EQ(anvil.anvilTier, 3);
    EXPECT_EQ(Forge_AnvilCap(anvil.anvilTier), 130);
    plots.clear(); plotIndexDirty = true;
}

// (#1613) Work with no pattern (a bloom into an ingot, a repair) is not forged: its output stays plain, quality 100.
TEST(Factory, QualityStays100ForNonPatternWork) {
    LoadRecipes();
    ASSERT_TRUE(Composed_Load());
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L{};
    L.body = 7; L.plot = 97; L.version = 1;
    L.machines.push_back({ 0, PartType::Anvil }); L.machineCells.push_back({ { 0, 0, 0 } }); L.machineVariant.push_back("");
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(7, 97);
    Machine& anvil = ps.machines[0];
    long long made = 0; int active = 0;
    int b = 0;
    InsertInto(anvil, tables.item("iron_bloom"), 1, false, b);
    for (int t = 0; t < 400; ++t) { anvil.strokes = 1; anvil.strike = std::min(anvil.strike + kStrikeTicks, 2 * kStrikeTicks); anvil.dirty = true; TickPlot(ps, 1, made, active); }
    EXPECT_EQ(CountItems(anvil.out, kSlots, tables.item("iron_ingot")), 1) << "a plain ingot (CountItems counts plain stacks only)";
    EXPECT_EQ(anvil.quality, 100);
    EXPECT_EQ(anvil.forgeJob, -1) << "no session";
    // A repair is not forged either: the copy comes back with no quality set.
    for (int q = 0; q < kSlots; ++q) anvil.out[q] = Stack{};
    anvil.in[0] = Stack{}; anvil.in[0].item = tables.item("weapon_sword"); anvil.in[0].count = 1; anvil.in[0].data = ItemData::SetInt(Composed_MakeData("bronze"), "w", 300);
    InsertInto(anvil, tables.item("bronze_ingot"), 1, false, b);
    for (int t = 0; t < 400; ++t) { anvil.strokes = 1; anvil.strike = std::min(anvil.strike + kStrikeTicks, 2 * kStrikeTicks); anvil.dirty = true; TickPlot(ps, 1, made, active); }
    const Stack* c = nullptr;
    for (int q = 0; q < kSlots; ++q) if (anvil.out[q].count > 0 && !anvil.out[q].data.empty()) c = &anvil.out[q];
    ASSERT_NE(c, nullptr);
    EXPECT_EQ(ItemData::GetInt(c->data, "q", 100), 100);
    EXPECT_EQ(anvil.forgeJob, -1);
    plots.clear(); plotIndexDirty = true;
}
// (#1613 slice 3) The player's strokes: Factory::ForgeStroke plays the player's moves, not the solver's, and the piece is done when
// the player finishes it - a head struck by hand through the solver's moves comes out Fine, one finished untouched scores less.
TEST(Factory, ThePlayersStrokesForgeTheHeadAndFinishEndsIt) {
    LoadRecipes();
    ASSERT_TRUE(Composed_Load());
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L{};
    L.body = 7; L.plot = 96; L.version = 1;
    L.machines.push_back({ 0, PartType::Anvil }); L.machineCells.push_back({ { 0, 0, 0 } }); L.machineVariant.push_back("");
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(7, 96);
    Machine& anvil = ps.machines[0];
    long long made = 0; int active = 0;
    const int head = tables.item("iron_hammer_head");
    auto forge = [&](const std::vector<ForgeMove>& moves, bool finish) -> int { // the head's q, -1 when none came out
        for (int q = 0; q < kSlots; ++q) anvil.out[q] = Stack{};
        anvil.pick = head;
        int b = 0;
        InsertInto(anvil, tables.item("iron_ingot"), 1, false, b);
        anvil.dirty = true; anvil.asleep = false;
        TickPlot(ps, 1, made, active); // the session begins
        Factory::ForgeSessionView v;
        EXPECT_TRUE(Factory::ForgeSession(7, 96, 0, v));
        EXPECT_NE(v.pattern, nullptr);
        for (const ForgeMove& mv : moves) { EXPECT_TRUE(Factory::ForgeStroke(7, 96, 0, mv)); TickPlot(ps, 1, made, active); }
        for (int t = 0; t < 5; ++t) { TickPlot(ps, 1, made, active); anvil.strokes = 1; }
        for (int q = 0; q < kSlots; ++q) EXPECT_FALSE(anvil.out[q].count > 0 && anvil.out[q].item == head) << "not done until the player finishes it";
        if (finish) EXPECT_TRUE(Factory::ForgeFinish(7, 96, 0));
        for (int t = 0; t < 5; ++t) TickPlot(ps, 1, made, active);
        for (int q = 0; q < kSlots; ++q) if (anvil.out[q].count > 0 && anvil.out[q].item == head) return ItemData::GetInt(anvil.out[q].data, "q", 100);
        return -1;
    };
    const ForgePattern* pat = Forge_PatternFor("iron_hammer_head");
    ASSERT_NE(pat, nullptr);
    const int solved = forge(Forge_Solve(*pat, Forge_MetalTier("iron_ingot")), true);
    EXPECT_GE(solved, 110) << "the solver's strokes, played by hand: Fine";
    EXPECT_LE(solved, Forge_AnvilCap(1));
    EXPECT_FALSE(anvil.playing) << "the session is over";
    const int untouched = forge({}, true);
    EXPECT_GE(untouched, 75);
    EXPECT_LT(untouched, solved) << "a block never worked scores under the worked piece";
    EXPECT_FALSE(Factory::ForgeStroke(7, 96, 0, ForgeMove{})) << "no session, no stroke";
    // the stroke queue holds kForgeStrokeQueue strokes between ticks
    { int b = 0; anvil.pick = head; InsertInto(anvil, tables.item("iron_ingot"), 1, false, b); anvil.dirty = true; anvil.asleep = false; TickPlot(ps, 1, made, active); }
    int queued = 0;
    while (Factory::ForgeStroke(7, 96, 0, ForgeMove{ ForgeStroke::Flatten, 0, 0, 0, 0, 0 }) && queued < 1000) ++queued;
    EXPECT_EQ(queued, Factory::kForgeStrokeQueue);
    // a Quick forge cannot start mid-play (the session would be stuck) ...
    EXPECT_FALSE(Factory::SetQuickForge(7, 96, 0, true));
    EXPECT_TRUE(Factory::ForgeFinish(7, 96, 0));
    for (int t = 0; t < 5; ++t) TickPlot(ps, 1, made, active);
    // ... and with it on first, the player's strokes and finish are refused
    { int b = 0; for (int q = 0; q < kSlots; ++q) anvil.out[q] = Stack{}; InsertInto(anvil, tables.item("iron_ingot"), 1, false, b); anvil.dirty = true; anvil.asleep = false; TickPlot(ps, 1, made, active); }
    EXPECT_TRUE(Factory::SetQuickForge(7, 96, 0, true));
    EXPECT_TRUE(Factory::QuickForge(7, 96, 0));
    EXPECT_FALSE(Factory::ForgeStroke(7, 96, 0, ForgeMove{}));
    EXPECT_FALSE(Factory::ForgeFinish(7, 96, 0));
    Factory::SetQuickForge(7, 96, 0, false);
    plots.clear(); plotIndexDirty = true;
}
// (#1613 slice 4) A joined smith's request carries his own skill cap: the host scores his piece at that cap (not the global one),
// and a session takes no more than kForgeMaxMoves strokes however the queue is drained. A joined client itself plays nothing here.
TEST(Factory, AJoinedSmithsCapScoresHisPieceAndTheStrokeCountIsCapped) {
    LoadRecipes();
    ASSERT_TRUE(Composed_Load());
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L{};
    L.body = 7; L.plot = 97; L.version = 1;
    L.machines.push_back({ 0, PartType::Anvil }); L.machineCells.push_back({ { 0, 0, 0 } }); L.machineVariant.push_back("");
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(7, 97);
    Machine& anvil = ps.machines[0];
    long long made = 0; int active = 0;
    const int head = tables.item("iron_hammer_head");
    const ForgePattern* pat = Forge_PatternFor("iron_hammer_head");
    ASSERT_NE(pat, nullptr);
    const std::vector<ForgeMove> plan = Forge_Solve(*pat, Forge_MetalTier("iron_ingot"));
    Factory::SetSmithingSkillCap(130); // the host's own (none)
    auto forge = [&](int cap) -> int {
        for (int q = 0; q < kSlots; ++q) anvil.out[q] = Stack{};
        anvil.pick = head;
        int b = 0;
        InsertInto(anvil, tables.item("iron_ingot"), 1, false, b);
        anvil.dirty = true; anvil.asleep = false;
        TickPlot(ps, 1, made, active);
        for (const ForgeMove& mv : plan) { EXPECT_TRUE(Factory::ForgeStroke(7, 97, 0, mv, cap)); TickPlot(ps, 1, made, active); }
        EXPECT_TRUE(Factory::ForgeFinish(7, 97, 0, cap));
        for (int t = 0; t < 5; ++t) TickPlot(ps, 1, made, active);
        for (int q = 0; q < kSlots; ++q) if (anvil.out[q].count > 0 && anvil.out[q].item == head) return ItemData::GetInt(anvil.out[q].data, "q", 100);
        return -1;
    };
    const int own = forge(0), low = forge(80);
    EXPECT_GE(own, 110) << "no request cap: the host's own (130), the anvil's 118 on top";
    EXPECT_EQ(low, 80) << "a request cap of 80 holds the same strokes to 80";
    EXPECT_EQ(Factory::SmithingSkillCap(), 130) << "and never moves the host's own";
    { // a request with cap 0 (the host's own player) takes the cap back: the last toucher's does not linger
        for (int q = 0; q < kSlots; ++q) anvil.out[q] = Stack{};
        anvil.pick = head; int b = 0; InsertInto(anvil, tables.item("iron_ingot"), 1, false, b); anvil.dirty = true; anvil.asleep = false; TickPlot(ps, 1, made, active);
        for (size_t i = 0; i < plan.size(); ++i) { EXPECT_TRUE(Factory::ForgeStroke(7, 97, 0, plan[i], i == 0 ? 80 : 0)); TickPlot(ps, 1, made, active); }
        EXPECT_TRUE(Factory::ForgeFinish(7, 97, 0));
        for (int t = 0; t < 5; ++t) TickPlot(ps, 1, made, active);
        int q2 = -1;
        for (int q = 0; q < kSlots; ++q) if (anvil.out[q].count > 0 && anvil.out[q].item == head) q2 = ItemData::GetInt(anvil.out[q].data, "q", 100);
        EXPECT_EQ(q2, own) << "a joined smith's one stroke does not hold the host's own finish to his cap";
    }
    // the stroke count: a no-op stroke (a Reheat) still counts, so a session ends its strokes at kForgeMaxMoves
    { int b = 0; for (int q = 0; q < kSlots; ++q) anvil.out[q] = Stack{}; anvil.pick = head; InsertInto(anvil, tables.item("iron_ingot"), 1, false, b); anvil.dirty = true; anvil.asleep = false; TickPlot(ps, 1, made, active); }
    int accepted = 0;
    for (int i = 0; i < Factory::kForgeMaxMoves + 100; ++i) {
        if (Factory::ForgeStroke(7, 97, 0, ForgeMove{ ForgeStroke::Reheat, 0, 0, 0, 0, 0 })) ++accepted;
        TickPlot(ps, 1, made, active);
    }
    EXPECT_EQ(accepted, Factory::kForgeMaxMoves) << "no stroke past the cap, drained each tick";
    EXPECT_TRUE(Factory::ForgeFinish(7, 97, 0));
    for (int t = 0; t < 5; ++t) TickPlot(ps, 1, made, active);
    Factory::SetRemote(true);
    EXPECT_FALSE(Factory::ForgeStroke(7, 97, 0, ForgeMove{})) << "a joined client's own factory plays no strokes: it asks the host";
    EXPECT_FALSE(Factory::ForgeFinish(7, 97, 0));
    Factory::ForgeSessionView none;
    EXPECT_FALSE(Factory::ForgeSession(7, 97, 0, none)) << "and has only the session the host sent";
    const ForgePattern* p2 = Forge_Pattern("hammer_head");
    ASSERT_NE(p2, nullptr);
    Factory::ForgeSessionView sent; sent.pattern = p2; sent.quick = true; sent.anvilCap = 118;
    sent.state.h[5] = 2;
    Factory::SetRemoteForge(7, 97, 0, &sent);
    EXPECT_TRUE(Factory::ForgeSession(7, 97, 0, none));
    Factory::ForgeHeights grid{};
    EXPECT_TRUE(Factory::ForgeGrid(7, 97, 0, grid)) << "(#5123) a joined client draws the host's grid";
    EXPECT_EQ(grid, sent.state.h);
    int heat = -1;
    EXPECT_TRUE(Factory::ForgeGrid(7, 97, 0, grid, &heat));
    EXPECT_EQ(heat, sent.state.heat);
    MachineView held; held.outSlots = { { "hammer_head", 1 } };
    Factory::SetRemoteView({ 7, 97, 0 }, held);
    EXPECT_FALSE(Factory::ForgeGrid(7, 97, 0, grid)) << "(#5123) a finished piece in the output keeps its own drawing";
    EXPECT_FALSE(Factory::ForgeGrid(7, 97, 1, grid)) << "only the watched anvil";
    EXPECT_EQ(none.pattern, p2);
    EXPECT_TRUE(Factory::QuickForge(7, 97, 0));
    Factory::SetRemoteForge(7, 97, 0, nullptr);
    EXPECT_FALSE(Factory::ForgeSession(7, 97, 0, none));
    Factory::SetRemote(false);
    plots.clear(); plotIndexDirty = true;
}
// (#5373) The job the hammer gate reads: the recipe in progress (armour from steel plate asks no tier, a steel hammer head one
// less), "" with no inputs, the copy itself for a composed one; a joined client reads the same from the view.
TEST(Factory, AnAnvilsJobIsTheRecipeItWorksOn) {
    LoadRecipes();
    ASSERT_TRUE(Composed_Load());
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L;
    L.body = 7; L.plot = 98; L.version = 1;
    L.machines.push_back({ 0, PartType::Anvil }); L.machineCells.push_back({ { 0, 0, 0 } }); L.machineVariant.push_back("");
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(7, 98);
    Machine& anvil = ps.machines[0];
    long long made = 0; int active = 0;
    EXPECT_EQ(Factory::AnvilJobItem(7, 98, 0), "") << "bare";
    auto put = [&](std::initializer_list<const char*> items, const char* pick) {
        for (int i = 0; i < kSlots; ++i) anvil.in[i] = Stack{};
        anvil.recipe = -1; anvil.pick = pick ? tables.item(pick) : -1;
        for (const char* id : items) { int b = 0; InsertInto(anvil, tables.item(id), 1, false, b); }
        anvil.dirty = true; anvil.asleep = false; TickPlot(ps, 1, made, active);
        return Factory::AnvilJobItem(7, 98, 0);
    };
    auto joined = [&] { // the same inputs as a joined client sees them
        MachineView v; FillView(ps, 0, v);
        Factory::SetRemote(true); Factory::SetRemoteView({ 7, 98, 0 }, v);
        const std::string job = Factory::AnvilJobItem(7, 98, 0);
        Factory::SetRemote(false);
        return job;
    };
    EXPECT_EQ(put({ "steel_ingot" }, "steel_hammer_head"), "steel_hammer_head");
    EXPECT_EQ(joined(), "steel_hammer_head");
    EXPECT_EQ(put({ "steel_plate", "fibre_lining", "steel_fittings" }, nullptr), "armour_head") << "not its first input";
    EXPECT_EQ(joined(), "armour_head");
    EXPECT_EQ(put({ "steel_ingot" }, "steel_pick_head"), "steel_pick_head") << "too few ingots to start: the picked one";
    EXPECT_EQ(joined(), "steel_pick_head");
    anvil.in[0] = Stack{}; anvil.in[0].item = tables.item("tool_pickaxe"); anvil.in[0].count = 1; anvil.in[0].data = Composed_MakeData("steel");
    EXPECT_EQ(joined(), "tool_pickaxe") << "a composed copy: its repair, any hammer";
    plots.clear(); plotIndexDirty = true;
}
// (#1271 L6c) The LV assembler: on a generator's power it assembles basic circuits from their parts; switched to
// disassembly (#1427 to come) it waits, and switched back it goes on.
// (#1446 step 2c) A machine making a composed class: each copy lands in an output slot of its own with its record built from
// the parts used and the machine's quality (T2's anvil sets it), never merged; plain counts don't see it; the save keeps it.
// (#1498) A conveyor never moves an item with data out of a chest (it used to copy it).
TEST(Factory, AMachineMakesComposedCopiesAndConveyorsLeaveRecordsAlone) {
    LoadRecipes();
    ASSERT_TRUE(Composed_Load());
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    const size_t nRecipes = tables.recipes.size();
    decltype(tables.recipes)::value_type r; r.machine = PartType::LvAssembler; r.ticks = 20; r.eu = 1;
    r.in = { Stack{ tables.item("bronze_pick_head"), 1 }, Stack{ tables.item("wood_handle"), 1 } };
    r.out = { Stack{ tables.item("tool_pickaxe"), 1 } };
    r.tier = MachineTiers_Tiered(r.machine) ? MachineTiers_First(r.machine) : MachineTiers_ForVolts(Def(r.machine).volts); // (as LoadRecipes sets it)
    tables.recipes.push_back(r);
    recipesOf[(int)r.machine].push_back((int)nRecipes); // (the caches LoadRecipes builds)
    std::vector<uint8_t>& wants = wantsOf[(int)r.machine];
    std::vector<int> wanted;
    for (const Stack& s : r.in) { if (s.item >= (int)wants.size()) wants.resize(s.item + 1, 0); if (!wants[s.item]) wanted.push_back(s.item); wants[s.item] = 1; }
    const LayoutMsg L = OracleLayout(7, { { PartType::Generator, 0, 0 }, { PartType::LvAssembler, 3, 0 }, { PartType::Chest, 6, 0 } }, Row(3, 7, 2), Row(0, 4, -1));
    ApplyLayout(L);
    PlotSim* ps = FindPlot(9, 7);
    ASSERT_TRUE(ps);
    Machine& gen = ps->machines[ps->byPart.at(0)];
    Machine& asm1 = ps->machines[ps->byPart.at(1)];
    Machine& chest = ps->machines[ps->byPart.at(2)];
    int b = 0;
    InsertInto(gen, tables.item("coal"), 16, true, b);
    // (#1498) a pick head with a record in the chest: the conveyor would offer it to the assembler (which takes pick heads)
    chest.in[0] = Stack{}; chest.in[0].item = tables.item("bronze_pick_head"); chest.in[0].count = 1; chest.in[0].data = "h=bronze;w=3";
    InsertInto(asm1, tables.item("bronze_pick_head"), 2, false, b);
    InsertInto(asm1, tables.item("wood_handle"), 2, false, b);
    asm1.pick = tables.item("tool_pickaxe"); asm1.quality = 106;
    long long made = 0; int active = 0;
    for (int t = 0; t < 200; ++t) TickPlot(*ps, 1, made, active);
    std::vector<std::string> recs;
    for (int i = 0; i < kSlots; ++i) if (asm1.out[i].count > 0 && asm1.out[i].item == tables.item("tool_pickaxe")) { EXPECT_EQ(asm1.out[i].count, 1) << "one copy a slot"; recs.push_back(asm1.out[i].data); }
    ASSERT_EQ(recs.size(), 2u) << "two crafts, two copies";
    EXPECT_EQ(ItemData::Get(recs[0], "h"), "bronze");
    EXPECT_EQ(ItemData::Get(recs[0], "g"), "wood");
    EXPECT_EQ(ItemData::GetInt(recs[0], "q", 100), 106) << "the first craft's quality";
    EXPECT_EQ(ItemData::GetInt(recs[1], "q", 100), 100) << "quality is used once";
    EXPECT_EQ(CountItems(asm1.out, kSlots, tables.item("tool_pickaxe")), 0) << "plain counts never see a copy";
    EXPECT_EQ(chest.in[0].data, "h=bronze;w=3") << "the chest keeps its pick head with a record";
    EXPECT_EQ(chest.in[0].count, 1);
    EXPECT_EQ(CountItems(asm1.in.data(), InSlots(asm1), tables.item("bronze_pick_head")), 0) << "no plain copy reached the assembler (#1498)";
    // The view and the save
    MachineView v; FillView(*ps, 1, v);
    int withData = 0; for (const std::string& d : v.outData) withData += d.empty() ? 0 : 1;
    EXPECT_EQ(withData, 2);
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_outdata_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 9);
    rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    std::remove(path.c_str());
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    Factory::LoadSaved(9, lines);
    ApplyLayout(L);
    ps = FindPlot(9, 7);
    ASSERT_TRUE(ps);
    const Machine& back = ps->machines[ps->byPart.at(1)];
    std::vector<std::string> loaded; for (int i = 0; i < kSlots; ++i) if (!back.out[i].data.empty()) loaded.push_back(back.out[i].data);
    EXPECT_EQ(loaded, recs) << "the save keeps each copy's record";
    tables.recipes.resize(nRecipes);
    recipesOf[(int)r.machine].pop_back();
    for (int item : wanted) wants[item] = 0;
    plots.clear(); plotIndexDirty = true; pendingStates.clear();
}
// (#3794) The crusher's crushing data comes from machine_recipes.txt, not a test-injected recipe:
// stone-family rows, EU 0 (paid in grid mana by GrantLeyMana).
TEST(Factory, GlyphCrusherHasDataRecipes) {
    LoadRecipes();
    const auto& mine = recipesOf[(int)PartType::GlyphCrusher];
    ASSERT_FALSE(mine.empty()) << "glyph_crusher rows in machine_recipes.txt";
    bool stoneRow = false;
    for (int ri : mine) {
        const auto& r = tables.recipes[ri];
        EXPECT_EQ(r.eu, 0) << "a glyph crusher recipe takes no EU";
        if (r.in.size() == 1 && r.in[0].item == tables.item("stone") && r.in[0].count == 1
            && r.out.size() == 1 && r.out[0].item == tables.item("sand") && r.out[0].count == 2) {
            stoneRow = true;
            EXPECT_EQ(r.ticks, 100);
        }
    }
    EXPECT_TRUE(stoneRow) << "stone -> 2 sand, as the macerator";
}

// (#3794) Two glyph crushers on one body share one stock: each job's whole cost (100) is
// charged once at job start in (body, plot, part) order; no anchor costs nothing.
TEST(Factory, GlyphCrusherSharesOneBodyStock) {
    LoadRecipes();
    plots.clear(); pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear(); leyBodies.clear(); plotIndexDirty = true;
    const size_t nRecipes = tables.recipes.size();
    decltype(tables.recipes)::value_type r; r.machine = PartType::GlyphCrusher; r.ticks = 20; r.eu = 1;
    r.in = { Stack{ tables.item("iron_ore"), 2 } };
    r.out = { Stack{ tables.item("iron_crushed"), 3 } };
    r.tier = MachineTiers_Tiered(r.machine) ? MachineTiers_First(r.machine) : MachineTiers_ForVolts(Def(r.machine).volts);
    tables.recipes.push_back(r);
    recipesOf[(int)r.machine].push_back((int)nRecipes);
    std::vector<uint8_t>& wants = wantsOf[(int)r.machine];
    std::vector<int> wanted;
    for (const Stack& s : r.in) { if (s.item >= (int)wants.size()) wants.resize(s.item + 1, 0); if (!wants[s.item]) wanted.push_back(s.item); wants[s.item] = 1; }
    ApplyLayout(OracleLayout(7, { { PartType::GlyphCrusher, 0, 0 } }, {}, {}));
    ApplyLayout(OracleLayout(8, { { PartType::GlyphCrusher, 0, 0 } }, {}, {}));
    PlotSim* ps7 = FindPlot(9, 7);
    PlotSim* ps8 = FindPlot(9, 8);
    ASSERT_TRUE(ps7); ASSERT_TRUE(ps8);
    Machine& m7 = ps7->machines[ps7->byPart.at(0)];
    Machine& m8 = ps8->machines[ps8->byPart.at(0)];
    int b = 0;
    InsertInto(m7, tables.item("iron_ore"), 2, false, b);
    InsertInto(m8, tables.item("iron_ore"), 2, false, b);
    long long made = 0; int active = 0;
    auto tickBoth = [&](int ticks) { for (int t = 0; t < ticks; ++t) { GrantLeyMana(); TickPlot(*ps7, 1, made, active); TickPlot(*ps8, 1, made, active); } };
    tickBoth(30); // no anchors: NoAnchor, progress 0, stock untouched
    EXPECT_EQ(m7.status, MachineStatus::NoAnchor);
    EXPECT_EQ(m8.status, MachineStatus::NoAnchor);
    EXPECT_EQ(m7.progress, 0);
    EXPECT_EQ(m8.progress, 0);
    EXPECT_EQ(leyBodies[9].mana, 0u);
    ApplyLeyAnchors(9, 1); // 1 anchor: 100/tick refill
    tickBoth(30);
    EXPECT_EQ(CountItems(m7.out, kSlots, tables.item("iron_crushed")), 3); // each job completed once
    EXPECT_EQ(CountItems(m8.out, kSlots, tables.item("iron_crushed")), 3);
    EXPECT_EQ(leyBodies[9].mana, 2800u); // 30 ticks * 100 refill - 200 charged (100 per job)
    // an idle crusher costs 0: further ticks with no inputs refill only
    tickBoth(10);
    EXPECT_EQ(leyBodies[9].mana, 3800u);
    tables.recipes.resize(nRecipes);
    recipesOf[(int)r.machine].pop_back();
    for (int item : wanted) wants[item] = 0;
    plots.clear(); plotIndexDirty = true; leyBodies.clear();
}
// (#3794) One crusher, one anchor: a 20-tick job costs 100 once, not per tick.
TEST(Factory, GlyphCrusherJobChargedOncePerJob) {
    LoadRecipes();
    plots.clear(); pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear(); leyBodies.clear(); plotIndexDirty = true;
    const size_t nRecipes = tables.recipes.size();
    decltype(tables.recipes)::value_type r; r.machine = PartType::GlyphCrusher; r.ticks = 20; r.eu = 1;
    r.in = { Stack{ tables.item("iron_ore"), 2 } };
    r.out = { Stack{ tables.item("iron_crushed"), 3 } };
    r.tier = MachineTiers_Tiered(r.machine) ? MachineTiers_First(r.machine) : MachineTiers_ForVolts(Def(r.machine).volts);
    tables.recipes.push_back(r);
    recipesOf[(int)r.machine].push_back((int)nRecipes);
    std::vector<uint8_t>& wants = wantsOf[(int)r.machine];
    std::vector<int> wanted;
    for (const Stack& s : r.in) { if (s.item >= (int)wants.size()) wants.resize(s.item + 1, 0); if (!wants[s.item]) wanted.push_back(s.item); wants[s.item] = 1; }
    ApplyLayout(OracleLayout(7, { { PartType::GlyphCrusher, 0, 0 } }, {}, {}));
    PlotSim* ps = FindPlot(9, 7);
    ASSERT_TRUE(ps);
    Machine& m = ps->machines[ps->byPart.at(0)];
    int b = 0;
    InsertInto(m, tables.item("iron_ore"), 2, false, b);
    ApplyLeyAnchors(9, 1);
    long long made = 0; int active = 0;
    auto tick = [&](int ticks) { for (int t = 0; t < ticks; ++t) { GrantLeyMana(); TickPlot(*ps, 1, made, active); } };
    tick(30); // one 20-tick job, then idle
    EXPECT_EQ(CountItems(m.out, kSlots, tables.item("iron_crushed")), 3);
    EXPECT_EQ(leyBodies[9].mana, 2900u); // 30 * 100 refill - 100 charged once (not 20 * 100)
    InsertInto(m, tables.item("iron_ore"), 2, false, b);
    tick(30); // second job costs another 100
    EXPECT_EQ(CountItems(m.out, kSlots, tables.item("iron_crushed")), 6);
    EXPECT_EQ(leyBodies[9].mana, 5800u); // 60 * 100 refill - 200 charged
    tables.recipes.resize(nRecipes);
    recipesOf[(int)r.machine].pop_back();
    for (int item : wanted) wants[item] = 0;
    plots.clear(); plotIndexDirty = true; leyBodies.clear();
}
TEST(Factory, NoAnchorStatusRoundTripsThroughSave) {
    LoadRecipes();
    plots.clear(); pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear(); leyBodies.clear(); plotIndexDirty = true;
    const size_t nRecipes = tables.recipes.size();
    decltype(tables.recipes)::value_type r; r.machine = PartType::GlyphCrusher; r.ticks = 20; r.eu = 1;
    r.in = { Stack{ tables.item("iron_ore"), 2 } };
    r.out = { Stack{ tables.item("iron_crushed"), 3 } };
    r.tier = MachineTiers_Tiered(r.machine) ? MachineTiers_First(r.machine) : MachineTiers_ForVolts(Def(r.machine).volts);
    tables.recipes.push_back(r);
    recipesOf[(int)r.machine].push_back((int)nRecipes);
    std::vector<uint8_t>& wants = wantsOf[(int)r.machine];
    std::vector<int> wanted;
    for (const Stack& s : r.in) { if (s.item >= (int)wants.size()) wants.resize(s.item + 1, 0); if (!wants[s.item]) wanted.push_back(s.item); wants[s.item] = 1; }
    const LayoutMsg L = OracleLayout(7, { { PartType::GlyphCrusher, 0, 0 } }, {}, {});
    ApplyLayout(L);
    PlotSim* ps = FindPlot(9, 7);
    ASSERT_TRUE(ps);
    Machine& m = ps->machines[ps->byPart.at(0)];
    int b = 0;
    InsertInto(m, tables.item("iron_ore"), 2, false, b);
    long long made = 0; int active = 0;
    for (int t = 0; t < 30; ++t) { GrantLeyMana(); TickPlot(*ps, 1, made, active); } // no anchors: NoAnchor
    EXPECT_EQ(m.status, MachineStatus::NoAnchor);
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_noanchor_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 9);
    rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    std::remove(path.c_str());
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    Factory::LoadSaved(9, lines);
    ApplyLayout(L);
    ps = FindPlot(9, 7);
    ASSERT_TRUE(ps);
    EXPECT_EQ(ps->machines[ps->byPart.at(0)].status, MachineStatus::NoAnchor);
    tables.recipes.resize(nRecipes);
    recipesOf[(int)r.machine].pop_back();
    for (int item : wanted) wants[item] = 0;
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); leyBodies.clear();
}
TEST(Factory, LeyStockClearedOnFactoryReset) {
    LoadRecipes();
    Factory::Start();
    Factory::Reset();
    Factory::SetLeyAnchors(9, 1); // 1 anchor: 100/tick refill
    Factory::WaitTicks(1);
    EXPECT_GT(Factory::LeyGridMana(9, 0), 0u);
    Factory::Reset();
    Factory::WaitTicks(1);
    EXPECT_EQ(Factory::LeyGridMana(9, 0), 0u);
    Factory::Stop();
}
TEST(Factory, SummaryProducesNoGlyphCrusherOutput) {
    LoadRecipes();
    plots.clear(); pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear(); leyBodies.clear(); plotIndexDirty = true;
    const size_t nRecipes = tables.recipes.size();
    decltype(tables.recipes)::value_type r; r.machine = PartType::GlyphCrusher; r.ticks = 20; r.eu = 1;
    r.in = { Stack{ tables.item("iron_ore"), 2 } };
    r.out = { Stack{ tables.item("iron_crushed"), 3 } };
    r.tier = MachineTiers_Tiered(r.machine) ? MachineTiers_First(r.machine) : MachineTiers_ForVolts(Def(r.machine).volts);
    tables.recipes.push_back(r);
    recipesOf[(int)r.machine].push_back((int)nRecipes);
    std::vector<uint8_t>& wants = wantsOf[(int)r.machine];
    std::vector<int> wanted;
    for (const Stack& s : r.in) { if (s.item >= (int)wants.size()) wants.resize(s.item + 1, 0); if (!wants[s.item]) wanted.push_back(s.item); wants[s.item] = 1; }
    ApplyLayout(OracleLayout(7, { { PartType::GlyphCrusher, 0, 0 } }, {}, {}));
    PlotSim* ps = FindPlot(9, 7);
    ASSERT_TRUE(ps);
    Machine& m = ps->machines[ps->byPart.at(0)];
    int b = 0;
    InsertInto(m, tables.item("iron_ore"), 2, false, b);
    ps->mode = PlotSim::Mode::Summary; ps->modeSince = 0; ps->lastAdvance = 0;
    m.capPerWindow[(int)nRecipes] = 8; // a measured cap: the summary would craft with one
    AdvanceSummary(*ps, 0, kCapTicks);
    EXPECT_EQ(CountItems(m.out, kSlots, tables.item("iron_crushed")), 0);
    EXPECT_EQ(CountItems(m.in.data(), InSlots(m), tables.item("iron_ore")), 2);
    tables.recipes.resize(nRecipes);
    recipesOf[(int)r.machine].pop_back();
    for (int item : wanted) wants[item] = 0;
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); leyBodies.clear();
}
// (#3897) The summary places a composed output one copy a slot with its record, the maker's own slots first, the chests the overflow.
TEST(Factory, ASummarySimMakesComposedOutputsWithRecords) {
    LoadRecipes();
    ASSERT_TRUE(Composed_Load());
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    const size_t nRecipes = tables.recipes.size();
    decltype(tables.recipes)::value_type r; r.machine = PartType::LvAssembler; r.ticks = 20; r.eu = 1;
    r.in = { Stack{ tables.item("bronze_pick_head"), 1 }, Stack{ tables.item("wood_handle"), 1 } };
    r.out = { Stack{ tables.item("tool_pickaxe"), 1 } };
    r.tier = MachineTiers_Tiered(r.machine) ? MachineTiers_First(r.machine) : MachineTiers_ForVolts(Def(r.machine).volts); // (as LoadRecipes sets it)
    tables.recipes.push_back(r);
    recipesOf[(int)r.machine].push_back((int)nRecipes); // (the caches LoadRecipes builds)
    std::vector<uint8_t>& wants = wantsOf[(int)r.machine];
    std::vector<int> wanted;
    for (const Stack& s : r.in) { if (s.item >= (int)wants.size()) wants.resize(s.item + 1, 0); if (!wants[s.item]) wanted.push_back(s.item); wants[s.item] = 1; }
    const LayoutMsg L = OracleLayout(7, { { PartType::Generator, 0, 0 }, { PartType::LvAssembler, 3, 0 }, { PartType::Chest, 6, 0 } }, Row(3, 7, 2), Row(0, 4, -1));
    ApplyLayout(L);
    PlotSim* ps = FindPlot(9, 7);
    ASSERT_TRUE(ps);
    Machine& gen = ps->machines[ps->byPart.at(0)];
    Machine& asm1 = ps->machines[ps->byPart.at(1)];
    Machine& chest = ps->machines[ps->byPart.at(2)];
    int b = 0;
    InsertInto(gen, tables.item("coal"), 16, true, b);
    // (#1498) a pick head with a record in the chest: the conveyor would offer it to the assembler (which takes pick heads)
    chest.in[0] = Stack{}; chest.in[0].item = tables.item("bronze_pick_head"); chest.in[0].count = 1; chest.in[0].data = "h=bronze;w=3";
    InsertInto(asm1, tables.item("bronze_pick_head"), 9, false, b);
    InsertInto(asm1, tables.item("wood_handle"), 9, false, b);
    asm1.pick = tables.item("tool_pickaxe"); asm1.quality = 106;
    // (#3897) Straight into the summary sim: 8 crafts a minute; the generator's cap set so power never scales it.
    ps->mode = PlotSim::Mode::Summary; ps->modeSince = 0; ps->lastAdvance = 0;
    asm1.capPerWindow[(int)nRecipes] = 8;
    gen.euCap = 100000;
    AdvanceSummary(*ps, 0, kCapTicks); // rate 8*1000000/1200 = 6666 crafts/tick, dt = 1200: 7 crafts
    std::vector<std::string> recs; int plain = 0;
    for (int i = 0; i < kSlots; ++i) if (asm1.out[i].count > 0 && asm1.out[i].item == tables.item("tool_pickaxe")) { EXPECT_EQ(asm1.out[i].count, 1) << "one copy a slot"; EXPECT_FALSE(asm1.out[i].data.empty()) << "every copy carries its record"; recs.push_back(asm1.out[i].data); }
    ASSERT_EQ(recs.size(), 4u) << "four slots, one copy each";
    EXPECT_EQ(ItemData::Get(recs[0], "h"), "bronze");
    EXPECT_EQ(ItemData::Get(recs[0], "g"), "wood");
    EXPECT_EQ(ItemData::GetInt(recs[0], "q", 100), 106) << "first copy carries the machine's quality";
    for (size_t i = 1; i < recs.size(); ++i) EXPECT_EQ(ItemData::GetInt(recs[i], "q", 100), 100) << "quality is used once";
    std::vector<std::string> chestRecs;
    for (int i = 0; i < kChestSlots; ++i) if (chest.in[i].item == tables.item("tool_pickaxe")) { if (chest.in[i].data.empty()) ++plain; else chestRecs.push_back(chest.in[i].data); }
    EXPECT_EQ(plain, 0) << "no plain tool in the chest";
    ASSERT_EQ(chestRecs.size(), 3u) << "three overflow copies";
    for (const std::string& d : chestRecs) { EXPECT_EQ(ItemData::Get(d, "h"), "bronze"); EXPECT_EQ(ItemData::Get(d, "g"), "wood"); EXPECT_EQ(ItemData::GetInt(d, "q", 100), 100); }
    EXPECT_EQ(CountItems(chest.in.data(), kChestSlots, tables.item("tool_pickaxe")), 0);
    EXPECT_EQ(CountItems(asm1.out, kSlots, tables.item("tool_pickaxe")), 0) << "CountItems never sees a copy";
    EXPECT_EQ(asm1.quality, 100) << "quality used once";
    EXPECT_EQ(CountItems(asm1.in.data(), InSlots(asm1), tables.item("bronze_pick_head")), 2) << "7 crafts took 7 of the 9";
    tables.recipes.resize(nRecipes);
    recipesOf[(int)r.machine].pop_back();
    for (int item : wanted) wants[item] = 0;
    plots.clear(); plotIndexDirty = true; pendingStates.clear();
}

// (#1612) Every ore kind the world places (ores.txt: today's six and the vein families' new ones) is good for something: a
// machine recipe (or a hand recipe) takes it.
TEST(Factory, EveryOreKindHasARecipeThatTakesIt) {
    UnitTest::EnsureItemDB(); // (#2258) the hand recipes (gem blocks) too, not only what an earlier test happened to load
    LoadRecipes();
    ASSERT_GE(Ores_Count(), 6);
    for (int k = 0; k < Ores_Count(); ++k) {
        const std::string item = Ores_Get(k)->item;
        bool used = false;
        for (const auto& r : tables.recipes) for (const Stack& s : r.in) used = used || (s.item >= 0 && tables.name(s.item) == item);
        for (const ::Recipe& r : itemDB.recipes()) for (const auto& in : r.inputs) used = used || ItemMatches(in.first, item);
        EXPECT_TRUE(used) << item << ": no recipe takes it";
    }
}

// (#4307) The magic metals' LV line: ore -> crushed -> purified -> dust (and a byproduct) -> ingot.
TEST(Factory, TheMagicMetalsHaveAChainFromOreToIngot) {
    UnitTest::EnsureItemDB();
    LoadRecipes();
    for (const std::string m : { "meteoric_iron", "mana_steel" }) {
        const std::string byproduct = m == "meteoric_iron" ? "nickel_dust" : "iron_dust";
        const struct { PartType machine; std::string in; int inCount; std::string out; int outCount; } steps[] = {
            { PartType::Macerator, m + "_ore", 2, m + "_crushed", 3 },
            { PartType::OreWasher, m + "_crushed", 3, m + "_purified", 4 },
            { PartType::Centrifuge, m + "_purified", 4, m + "_dust", 4 },
            { PartType::Centrifuge, m + "_purified", 4, byproduct, 1 },
            { PartType::Furnace, m + "_dust", 1, m + "_ingot", 1 },
        };
        for (const auto& s : steps) {
            bool found = false;
            for (const auto& r : tables.recipes) {
                if (r.machine != s.machine) continue;
                bool in = false, out = false;
                for (const Stack& i : r.in) in = in || (i.item >= 0 && tables.name(i.item) == s.in && i.count == s.inCount);
                for (const Stack& o : r.out) out = out || (o.item >= 0 && tables.name(o.item) == s.out && o.count == s.outCount);
                found = found || (in && out);
            }
            EXPECT_TRUE(found) << "no machine step " << s.in << " -> " << s.out;
        }
    }
}

// (#1473, #1734) Brass, solder and electrum: the mixer stirs the two metal dusts into alloy dust at the kiln row's yield,
// and the kiln or furnace smelts the dust 1:1.
TEST(Factory, TheKilnAlloysHaveAMixerDustRoute) {
    UnitTest::EnsureItemDB();
    LoadRecipes();
    auto has = [](PartType machine, const std::map<std::string, int>& in, const std::string& out, int outCount) {
        for (const auto& r : tables.recipes) {
            if (r.machine != machine || r.out.size() != 1) continue;
            std::map<std::string, int> got;
            for (const Stack& i : r.in) if (i.item >= 0) got[tables.name(i.item)] += i.count;
            if (got == in && r.out[0].item >= 0 && tables.name(r.out[0].item) == out && r.out[0].count == outCount) return true;
        }
        return false;
    };
    const struct { std::string alloy, a; int na; std::string b; int nb; } alloys[] = {
        { "brass", "copper", 3, "zinc", 1 }, { "solder", "tin", 1, "lead", 1 }, { "electrum", "gold", 1, "silver", 1 } };
    for (const auto& m : alloys) {
        const std::string dust = m.alloy + "_dust", ingot = m.alloy + "_ingot";
        EXPECT_TRUE(has(PartType::Kiln, { { m.a + "_ingot", m.na }, { m.b + "_ingot", m.nb } }, ingot, m.na + m.nb)) << ingot;
        EXPECT_TRUE(has(PartType::Mixer, { { m.a + "_dust", m.na }, { m.b + "_dust", m.nb } }, dust, m.na + m.nb)) << dust;
        EXPECT_TRUE(has(PartType::Kiln, { { dust, 1 } }, ingot, 1)) << dust;
        EXPECT_TRUE(has(PartType::Furnace, { { dust, 1 } }, ingot, 1)) << dust;
    }
}

TEST(Factory, ScrapSmeltsIntoAnIronIngot) {
    UnitTest::EnsureItemDB();
    LoadRecipes();
    bool found = false;
    for (const auto& r : tables.recipes) {
        int scrap = 0, ingot = 0;
        for (const Stack& s : r.in) if (s.item >= 0 && tables.name(s.item) == "scrap") scrap += s.count;
        for (const Stack& o : r.out) if (o.item >= 0 && tables.name(o.item) == "iron_ingot") ingot += o.count;
        if (scrap > 0 && ingot > 0) { found = true; EXPECT_EQ(scrap, 2); EXPECT_EQ(ingot, 1); }
    }
    EXPECT_TRUE(found) << "no machine recipe turns scrap into an iron ingot";
}

TEST(Factory, ChitinPlatePressesFromChitin) {
    UnitTest::EnsureItemDB();
    LoadRecipes();
    // (#3667) the hand recipe: three chitin, like a leather plate's three hide
    ASSERT_NE(itemDB.find("chitin_plate"), nullptr) << "items.txt has no chitin_plate";
    ASSERT_NE(itemDB.find("chitin"), nullptr) << "items.txt has no chitin";
    int hand = 0;
    for (const ::Recipe& r : itemDB.recipes())
        if (r.output == "chitin_plate") for (const auto& in : r.inputs) if (in.first == "chitin") hand += in.second;
    EXPECT_EQ(hand, 3) << "recipes.txt has no chitin_plate 1 = chitin 3";
    // the press: two chitin, less than the hand
    bool found = false;
    for (const auto& r : tables.recipes) {
        if (r.machine != PartType::Press) continue;
        int plate = 0, chitin = 0;
        for (const Stack& o : r.out) if (o.item >= 0 && tables.name(o.item) == "chitin_plate") plate += o.count;
        for (const Stack& s : r.in) if (s.item >= 0 && tables.name(s.item) == "chitin") chitin += s.count;
        if (plate > 0) { found = true; EXPECT_EQ(plate, 1); EXPECT_EQ(chitin, 2); EXPECT_LT(chitin, hand); }
    }
    EXPECT_TRUE(found) << "no machine recipe makes chitin_plate in the mechanical press";
}

// (#1473) The material column's alloys (#1614): each has a machine recipe, made in a machine of its tier or earlier (the
// kiln is tier 1, the blast furnace tier 3, the arc furnace HV), and the ore chains give every metal they need.
// (#1614 PR 1, structure: fails CI, unlike the cost report) Every component shape of every metal (a materials.txt form that
// forms.txt makes) can be made by hand, and where a machine makes it too, the machine takes less metal than the hand.
TEST(Factory, EveryComponentShapeHasAHandRecipeAndMachinesSaveMetal) {
    UnitTest::EnsureItemDB();
    LoadRecipes();
    int shapes = 0;
    for (const ItemDef& d : itemDB.items()) {
        const size_t u = d.id.rfind('_');
        if (u == std::string::npos) continue;
        const std::string shape = d.id.substr(u + 1);
        if (std::find(Forms_Shapes().begin(), Forms_Shapes().end(), shape) == Forms_Shapes().end()) continue;
        ++shapes;
        // Its hand recipe, and the ingots (or rods, plates...) one item takes by hand
        double handPer = -1.0;
        for (const ::Recipe& r : itemDB.recipes())
            if (r.output == d.id) { int n = 0; for (const auto& in : r.inputs) n += in.second; handPer = (double)n / std::max(1, r.outputCount); break; }
        EXPECT_GE(handPer, 0.0) << d.id << ": no hand recipe (every step can be done by hand)";
        if (handPer < 0.0) continue;
        for (const auto& r : tables.recipes)
            for (const Stack& o : r.out) {
                if (o.item != tables.item(d.id) || o.count < 1) continue;
                int n = 0; for (const Stack& s : r.in) n += s.count;
                EXPECT_LT((double)n / o.count, handPer) << d.id << " in machine " << (int)r.machine << ": a machine takes less metal than the hand";
            }
    }
    EXPECT_GT(shapes, 20) << "the metals' plates, rods, wire, gears, screws, springs";
}

TEST(Factory, EachAlloyOfTheMaterialColumnIsMadeByItsTier) {
    LoadRecipes();
    const struct { const char* alloy; PartType latest; } kAlloys[] = {
        { "brass_ingot", PartType::Kiln }, { "solder_ingot", PartType::Kiln }, { "electrum_ingot", PartType::Kiln },
        { "invar_ingot", PartType::BlastFurnace }, { "stainless_steel_ingot", PartType::ArcFurnace }, { "tungstensteel_ingot", PartType::ArcFurnace } };
    for (const auto& a : kAlloys) {
        const int id = tables.item(a.alloy);
        ASSERT_GE(id, 0) << a.alloy << " is an item";
        bool made = false;
        for (const auto& r : tables.recipes)
            for (const Stack& o : r.out) if (o.item == id && r.machine == a.latest) made = true;
        EXPECT_TRUE(made) << a.alloy << ": made in its tier's machine";
    }
    // Their metals come from the ore chains: lead, zinc, silver, nickel, chromium and tungsten each have an ingot recipe
    for (const char* metal : { "lead_ingot", "zinc_ingot", "silver_ingot", "nickel_ingot", "chromium_ingot", "tungsten_ingot", "gold_ingot" }) {
        const int id = tables.item(metal);
        bool made = false;
        for (const auto& r : tables.recipes) for (const Stack& o : r.out) made = made || o.item == id;
        EXPECT_TRUE(made) << metal << ": an ore chain makes it";
    }
}

// (#1614, Q5) A blueprint's cheaper recipe is no second forward recipe: taking a motor apart gives the base recipe's 4 wire, not 2.
TEST(Factory, TheMotorBlueprintVariantDoesNotCutTheDisassemblyYield) {
    UnitTest::EnsureItemDB();
    LoadRecipes();
    BuildDisassemblyIndex(); // (#3839) an earlier test may have loaded the recipes and a later one left its own index
    const DisassemblyEntry* e = Disassembly_Find("lv_motor");
    ASSERT_NE(e, nullptr);
    int wire = 0;
    for (const DisassemblyPart& pt : e->parts) if (pt.item == "copper_wire") wire += pt.count;
    EXPECT_EQ(wire, 4) << "the base recipe's wire (the variant makes 2)";
}

TEST(Factory, ADisassemblerTakesEveryAssembledToolAndWeapon) { // (#5530) no recipe line puts most of them out
    UnitTest::EnsureItemDB(); // (BuildDisassemblyIndex takes the composed classes from itemDB: without it, run alone, the index misses them)
    LoadRecipes();
    BuildDisassemblyIndex(); // (an earlier test may have loaded the recipes before the item DB was loaded)
    for (const char* cls : { "tool_pickaxe", "tool_shovel", "tool_axe", "tool_hoe", "tool_hammer",
                             "weapon_knife", "weapon_sword", "weapon_greatsword", "weapon_spear", "weapon_mace" })
        EXPECT_TRUE(Disassembles(tables.item(cls))) << cls;
}

TEST(Factory, AnLvAssemblerMakesCircuitsAndWaitsWhenSetToDisassemble) {
    LoadRecipes();
    Disassembly_Build({}, nullptr); // (#1427 L7c) nothing to take apart here (other tests leave their own index)
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    ApplyLayout(OracleLayout(5, { { PartType::Generator, 0, 0 }, { PartType::LvAssembler, 3, 0 } }, {}, Row(0, 4, -1)));
    PlotSim& ps = *FindPlot(9, 5);
    Machine& gen = ps.machines[ps.byPart.at(0)];
    Machine& asm1 = ps.machines[ps.byPart.at(1)];
    int b = 0;
    InsertInto(gen, tables.item("coal"), 16, true, b);
    InsertInto(asm1, tables.item("vacuum_tube"), 8, false, b);
    InsertInto(asm1, tables.item("copper_wire"), 16, false, b);
    InsertInto(asm1, tables.item("steel_plate"), 4, false, b);
    int ticks = 160;
    for (const auto& r : tables.recipes) if (r.machine == PartType::LvAssembler && !r.out.empty() && r.out[0].item == tables.item("basic_circuit")) { ticks = r.ticks; break; }
    long long made = 0; int active = 0;
    asm1.mode = 1;
    for (int t = 0; t < 3 * ticks; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(asm1.out, kSlots, tables.item("basic_circuit")), 0) << "set to disassemble: it waits (nothing it holds is taken apart)";
    EXPECT_EQ(asm1.status, MachineStatus::Idle);
    asm1.mode = 0; asm1.dirty = true; // (as SetMode does: it wakes)
    for (int t = 0; t < 2 * ticks + 40; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(asm1.out, kSlots, tables.item("basic_circuit")), 2) << "two circuits in two crafts' time";
    EXPECT_EQ(CountItems(asm1.in.data(), InSlots(asm1), tables.item("vacuum_tube")), 4);
    // Its recipe picked (the screen's "Makes"): LV packs from the same parts, never a circuit
    asm1.pick = tables.item("lv_pack"); asm1.recipe = -1; asm1.progress = 0; asm1.dirty = true; // (as SetPick does: the circuit it began is dropped)
    int packTicks = 200;
    for (const auto& r : tables.recipes) if (r.machine == PartType::LvAssembler && !r.out.empty() && r.out[0].item == asm1.pick) { packTicks = r.ticks; break; }
    for (int t = 0; t < packTicks + 40; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(asm1.out, kSlots, tables.item("basic_circuit")), 2) << "picked LV packs: no more circuits";
    EXPECT_EQ(CountItems(asm1.out, kSlots, tables.item("lv_pack")), 2) << "one craft of 2 LV packs";
    plots.clear(); plotIndexDirty = true;
}
// (#1427 L7c) Set to disassemble, an LV assembler takes LV circuits apart at 50%: the raw steel plate as hundredths carried
// (3 circuits: 1 plate and half of one waiting), the made parts (wires, tubes) rolled per unit; each in the forward recipe's
// time; the job and the carry survive a save; an MV assembler takes them apart at 75%, overclocked.
TEST(Factory, AnAssemblerSetToDisassembleGivesBackPartsAtItsTiersYield) {
    LoadRecipes();
    // The game's ladder tiers (the hook): circuits unlock at tier 4 (LV); their parts are LV jobs too, by their ingredients
    std::vector<DisassemblyRecipe> forward;
    for (const auto& r : tables.recipes) {
        if (r.machine != PartType::LvAssembler || r.out.size() != 1) continue;
        DisassemblyRecipe d{ tables.name(r.out[0].item), r.out[0].count, {}, r.ticks, r.eu };
        for (const Stack& s : r.in) d.in.push_back({ tables.name(s.item), s.count });
        forward.push_back(d);
    }
    forward.push_back({ "vacuum_tube", 1, { { "glass", 1 }, { "copper_wire", 1 } }, 0, 0 });
    forward.push_back({ "copper_wire", 2, { { "copper_ingot", 1 } }, 0, 0 });
    Disassembly_Build(forward, [](const std::string& item) { return item == "basic_circuit" ? 4 : -1; });
    for (const std::string& n : Disassembly_Items()) { const int id = tables.item(n); if (id >= (int)disassemblable.size()) disassemblable.resize(id + 1, 0); disassemblable[id] = 1; }
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L = OracleLayout(7, { { PartType::Generator, 0, 0 }, { PartType::LvAssembler, 3, 0 }, { PartType::LvAssembler, 6, 0 } }, {}, Row(0, 7, -1));
    L.machineTier = { MachineTiers_ByName("LV"), MachineTiers_ByName("LV"), MachineTiers_ByName("MV") };
    ApplyLayout(L);
    PlotSim* ps = FindPlot(9, 7);
    auto M = [&](int part) -> Machine& { return ps->machines[ps->byPart.at(part)]; };
    int b = 0;
    InsertInto(M(0), tables.item("coal"), 64, true, b);
    const int circuit = tables.item("basic_circuit"), steel = tables.item("steel_plate"), wire = tables.item("copper_wire"), tube = tables.item("vacuum_tube");
    M(1).mode = 1; M(2).mode = 1;
    EXPECT_EQ(InsertInto(M(1), tables.item("steel_plate"), 1, false, b), 1) << "set to disassemble it takes only what it can take apart";
    EXPECT_EQ(InsertInto(M(1), circuit, 3, false, b), 0);
    int ticks = 160;
    for (const auto& r : tables.recipes) if (r.machine == PartType::LvAssembler && !r.out.empty() && r.out[0].item == circuit) { ticks = r.ticks; break; }
    long long made = 0; int active = 0;
    int noPower = 0;
    for (int t = 0; t < ticks + ticks / 2; ++t) { TickPlot(*ps, 1, made, active); if (t > 0 && M(1).status == MachineStatus::NoPower) ++noPower; }
    EXPECT_EQ(noPower, 0) << "powered all along: no \"no power\" tick between one job and the next";
    EXPECT_EQ(CountItems(M(1).in.data(), kSlots, circuit), 2) << "one circuit in one forward recipe's time";
    EXPECT_EQ(M(1).disSlot, 0) << "the second one under way";
    EXPECT_EQ(M(1).disCarry[steel], 50) << "half a steel plate carried";
    // Save and load mid-job: the job, the carry and the rolls' state come back
    const uint32_t rngBefore = M(1).disRng;
    const int progressBefore = M(1).progress;
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_disassembly_save_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 9);
    rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    std::remove(path.c_str());
    plots.clear(); plotIndexDirty = true; pendingStates.clear();
    Factory::LoadSaved(9, lines);
    ApplyLayout(L);
    ps = FindPlot(9, 7);
    EXPECT_EQ(M(1).mode, 1);
    EXPECT_EQ(M(1).disSlot, 0);
    EXPECT_EQ(M(1).progress, progressBefore);
    EXPECT_EQ(M(1).disRng, rngBefore);
    EXPECT_EQ(M(1).disCarry[steel], 50);
    for (int t = 0; t < 4 * ticks; ++t) TickPlot(*ps, 1, made, active);
    EXPECT_EQ(CountItems(M(1).in.data(), kSlots, circuit), 0) << "all three taken apart";
    EXPECT_EQ(CountItems(M(1).out, kSlots, steel), 1) << "3 x 1 plate x 50% = 1.5: one out";
    EXPECT_EQ(M(1).disCarry[steel], 50) << "and half of one carried";
    const int wires = CountItems(M(1).out, kSlots, wire), tubes = CountItems(M(1).out, kSlots, tube);
    EXPECT_GT(wires, 0); EXPECT_LT(wires, 12) << "12 wires went in: rolled at 50% each, never all";
    EXPECT_LE(tubes, 6);
    // MV: 75% (one tier below), overclocked one step: half the time at 4x the EU a tick (64 on one 32 EU/t generator: half speed)
    EXPECT_EQ(InsertInto(M(2), circuit, 4, false, b), 0);
    M(2).dirty = true;
    for (int t = 0; t < 8 * ticks; ++t) TickPlot(*ps, 1, made, active);
    EXPECT_EQ(CountItems(M(2).in.data(), kSlots, circuit), 0) << "MV: four taken apart in 4 x 160 x 1/2 x 2 = 640 ticks";
    EXPECT_EQ(CountItems(M(2).out, kSlots, steel), 3) << "4 x 75% = 3 plates";
    plots.clear(); plotIndexDirty = true;
}
TEST(Factory, DisassemblyJobRestartsWhenTheSlotsItemChanges) {
    LoadRecipes();
    std::vector<DisassemblyRecipe> forward;
    forward.push_back({ "basic_circuit", 1, { { "copper_wire", 1 } }, 160, 24 });
    forward.push_back({ "vacuum_tube", 1, { { "glass", 1 }, { "copper_wire", 1 } }, 200, 24 });
    Disassembly_Build(forward, [](const std::string& it) { return (it == "basic_circuit" || it == "vacuum_tube") ? 4 : -1; });
    for (const std::string& n : Disassembly_Items()) { const int id = tables.item(n); if (id >= (int)disassemblable.size()) disassemblable.resize(id + 1, 0); disassemblable[id] = 1; }
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L = OracleLayout(7, { { PartType::LvAssembler, 0, 0 } }, {}, {});
    L.machineTier = { MachineTiers_ByName("LV") };
    ApplyLayout(L);
    PlotSim* ps = FindPlot(9, 7);
    Machine& m1 = ps->machines[ps->byPart.at(0)];
    int b = 0;
    m1.mode = 1;
    InsertInto(m1, tables.item("basic_circuit"), 3, false, b);
    long long made = 0; int active = 0;
    TickPlot(*ps, 1, made, active);
    EXPECT_EQ(m1.disTicks, 160);
    m1.in[0].item = tables.item("vacuum_tube"); m1.dirty = true;
    TickPlot(*ps, 1, made, active);
    EXPECT_EQ(m1.disSlot, 0);
    EXPECT_EQ(m1.disTicks, 200);
    plots.clear(); plotIndexDirty = true;
}
// (#3489) Composed items share one item id: the record tells them apart, and a higher tier's job is its own.
TEST(Factory, DisassemblyJobRestartsWhenTheSlotsItemRecordChanges) {
    LoadRecipes();
    ASSERT_TRUE(Composed_Load());
    ASSERT_TRUE(Disassembly_Load());
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L = OracleLayout(7, { { PartType::LvAssembler, 0, 0 } }, {}, {});
    L.machineTier = { MachineTiers_ByName("MV") };
    ApplyLayout(L);
    PlotSim* ps = FindPlot(9, 7);
    Machine& m1 = ps->machines[ps->byPart.at(0)];
    m1.mode = 1;
    m1.in[0] = Stack{}; m1.in[0].item = tables.item("tool_pickaxe"); m1.in[0].count = 1; m1.in[0].data = Composed_MakeData("iron");
    long long made = 0; int active = 0;
    TickPlot(*ps, 1, made, active);
    ASSERT_EQ(m1.disSlot, 0);
    const int ironTicks = m1.disTicks;
    m1.progress = ironTicks / 2;
    m1.in[0].data = Composed_MakeData("titanium"); m1.dirty = true; m1.asleep = false;
    TickPlot(*ps, 1, made, active);
    EXPECT_EQ(m1.disSlot, 0);
    EXPECT_EQ(m1.progress, 0) << "restarted";
    EXPECT_GT(m1.disTicks, ironTicks) << "titanium's own time";
    plots.clear(); plotIndexDirty = true;
}
// (#1427 L7a) Tiers: an MV macerator runs the LV iron recipe overclocked one step (half the time, four times the EU a
// tick); a recipe a tier above a machine never starts in it.
TEST(Factory, AHigherTierMachineOverclocksALowerRecipeAndALowerOneRefusesAHigherRecipe) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    LayoutMsg L = OracleLayout(6, { { PartType::Generator, 0, 0 }, { PartType::Macerator, 3, 0 }, { PartType::Macerator, 6, 0 } }, {}, Row(0, 7, -1));
    L.machineTier = { MachineTiers_ByName("LV"), MachineTiers_ByName("MV"), MachineTiers_ByName("LV") };
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(9, 6);
    Machine& gen = ps.machines[ps.byPart.at(0)];
    Machine& mv = ps.machines[ps.byPart.at(1)];
    Machine& lv = ps.machines[ps.byPart.at(2)];
    EXPECT_EQ(mv.tier, 1);
    EXPECT_EQ(lv.tier, 0);
    decltype(&tables.recipes[0]) iron = nullptr;
    for (auto& r : tables.recipes) if (r.machine == PartType::Macerator && !r.in.empty() && r.in[0].item == tables.item("iron_ore")) { iron = &r; break; }
    ASSERT_NE(iron, nullptr);
    EXPECT_EQ(iron->tier, 0) << "no tier column: the macerator's first, LV";
    EXPECT_EQ(TicksOf(mv, *iron), iron->ticks / 2);
    EXPECT_EQ(EuOf(mv, *iron), iron->eu * 4);
    EXPECT_EQ(TicksOf(lv, *iron), iron->ticks);
    int b = 0;
    InsertInto(gen, tables.item("coal"), 32, true, b);
    InsertInto(mv, tables.item("iron_ore"), 8, false, b);
    long long made = 0; int active = 0;
    for (int t = 0; t < iron->ticks + 20; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(mv.out, kSlots, tables.item("iron_crushed")), 2 * iron->out[0].count) << "two crafts in one LV craft's time";
    // The same recipe made MV: the LV macerator never starts it; the MV one runs it at its own tier (no overclock).
    const int was = iron->tier;
    iron->tier = 1;
    InsertInto(lv, tables.item("iron_ore"), 4, false, b);
    for (int t = 0; t < iron->ticks + 20; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(lv.out, kSlots, tables.item("iron_crushed")), 0) << "an MV recipe in an LV machine: never";
    EXPECT_EQ(TicksOf(mv, *iron), iron->ticks) << "at its own tier: no overclock";
    iron->tier = was;
    plots.clear(); plotIndexDirty = true;
}

// ---- (#1429 PR 4) Multiblocks in the factory ----
namespace {
// A plot of one-cell machines in a row along x (part = index, cell (2i, 0, 0)), each with its hatch kind, and the structures.
LayoutMsg MbLayout(uint32_t plotId, const std::vector<std::pair<PartType, uint8_t>>& parts, const std::vector<LayoutMsg::Structure>& structures, const std::vector<Int3>& cables = {}) {
    LayoutMsg L{};
    L.body = 9; L.plot = plotId; L.version = 1;
    for (size_t i = 0; i < parts.size(); ++i) {
        L.machines.push_back({ (int)i, parts[i].first }); L.machineCells.push_back({ { 2 * (int)i, 0, 0 } }); L.machineVariant.push_back("");
        L.machineTier.push_back(parts[i].second == kHatchEnergy ? 0 : MachineTiers_PartTier(parts[i].first, 0, Def(parts[i].first).volts)); // (an LV energy hatch)
        L.machineHatch.push_back(parts[i].second);
    }
    L.cables = cables;
    L.structures = structures;
    return L;
}
LayoutMsg::Structure MbOf(int controller, PartType machine, int parallel, std::vector<int> hatches, int tier = -1) {
    LayoutMsg::Structure s; s.controller = controller; s.machine = machine; s.parallel = parallel; s.hatches = std::move(hatches);
    s.tier = tier >= 0 ? tier : MachineTiers_PartTier(machine, 0, Def(machine).volts);
    return s;
}
const Recipe* RecipeFor(PartType machine, const char* input) {
    for (const Recipe& r : tables.recipes) if (r.machine == machine && !r.in.empty() && r.in[0].item == tables.item(input) && !r.out.empty()) return &r;
    return nullptr;
}
void MbReset() { plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); pendingTubes.clear(); pendingDrives.clear(); pendingMoved.clear(); pendingDriveMoved.clear(); depositLeft.clear(); refunds.clear(); }
} // namespace

// A coke oven battery (parallel 2) takes coal from two input hatches as one pool: inputs claimed at the start, two cokes at
// once into the output hatch. Not formed, it does nothing.
TEST(Factory, AFormedStructureRunsParallelRecipesFromItsPooledHatches) {
    LoadRecipes();
    MbReset();
    const auto* coke = RecipeFor(PartType::CokeOven, "coal");
    ASSERT_TRUE(coke);
    const std::vector<std::pair<PartType, uint8_t>> parts = { { PartType::MbController, kHatchNone }, { PartType::MbHatch, kHatchItemIn }, { PartType::MbHatch, kHatchItemIn }, { PartType::MbHatch, kHatchItemOut } };
    ApplyLayout(MbLayout(1, parts, {}));
    PlotSim& ps = *FindPlot(9, 1);
    auto M = [&](int part) -> Machine& { return ps.machines[ps.byPart.at(part)]; };
    int b = 0;
    const int need = coke->in[0].count; // per craft, split over the two hatches
    InsertInto(M(1), tables.item("coal"), need, false, b);
    InsertInto(M(2), tables.item("coal"), need, false, b);
    long long made = 0; int active = 0;
    for (int t = 0; t < 40; ++t) TickPlot(ps, 1, made, active);
    EXPECT_TRUE(M(0).jobs.empty()) << "unformed: nothing starts";
    EXPECT_EQ(CountItems(M(1).in.data(), kSlots, tables.item("coal")), need);
    ApplyLayout(MbLayout(1, parts, { MbOf(0, PartType::CokeOven, 2, { 1, 2, 3 }) }));
    TickPlot(ps, 1, made, active);
    EXPECT_EQ((int)M(0).jobs.size(), 2) << "two recipes at once from the pooled coal";
    EXPECT_EQ(CountItems(M(1).in.data(), kSlots, tables.item("coal")) + CountItems(M(2).in.data(), kSlots, tables.item("coal")), 0) << "inputs claimed at the start";
    for (int t = 0; t < coke->ticks + 5; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(M(3).out, kSlots, coke->out[0].item), 2 * coke->out[0].count) << "both finished into the output hatch in one recipe's time";
    EXPECT_TRUE(M(0).jobs.empty());
    MbReset();
}

// (#3005) A formed structure starts its alt row only when the controller chose that alternate, and prefers the chosen
// alternate like a single machine (#2072): with the alternate's inputs short, the base rows run as before.
TEST(Factory, AStructureRunsItsChosenAlternateOnlyWhenChosen) {
    LoadRecipes();
    MbReset();
    const auto* base = RecipeFor(PartType::CokeOven, "coal");
    ASSERT_TRUE(base);
    ASSERT_LT(base->alt, 0) << "RecipeFor's first coal row is the base one";
    int packedIdx = -1;
    for (int ri : recipesOf[(int)PartType::CokeOven]) if (tables.recipes[ri].alt >= 0) packedIdx = ri;
    ASSERT_GE(packedIdx, 0);
    const auto& packed = tables.recipes[packedIdx];
    // machine_recipes.txt: base coal 2 -> coke 1 per 600 ticks (line 21); packed_coke coal 5 -> coke 3 per 1200 (line 150)
    ASSERT_EQ(base->in[0].count, 2); ASSERT_EQ(base->out[0].count, 1); ASSERT_EQ(base->ticks, 600);
    ASSERT_EQ(packed.in[0].count, 5); ASSERT_EQ(packed.out[0].count, 3); ASSERT_EQ(packed.ticks, 1200);
    const std::vector<std::pair<PartType, uint8_t>> parts = { { PartType::MbController, kHatchNone }, { PartType::MbHatch, kHatchItemIn }, { PartType::MbHatch, kHatchItemOut } };
    ApplyLayout(MbLayout(7, parts, { MbOf(0, PartType::CokeOven, 1, { 1, 2 }) }));
    PlotSim& ps = *FindPlot(9, 7);
    auto M = [&](int part) -> Machine& { return ps.machines[ps.byPart.at(part)]; };
    const int coal = tables.item("coal"), cokeId = tables.item("coke");
    long long made = 0; int active = 0;
    int b = 0;
    // 3 coal: the base craft claims 2, leaving 1 - it cannot start again, so every count below is exact.
    InsertInto(M(1), coal, 3, false, b);
    for (int t = 0; t < base->ticks + 5; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(M(2).out, kSlots, cokeId), 1) << "the base row ran while no alternate was chosen";
    EXPECT_EQ(CountItems(M(1).in.data(), kSlots, coal), 1);
    EXPECT_TRUE(M(0).jobs.empty());
    // The controller chooses the alternate (on the unfixed code SetAlt refuses: a controller has no rows of its own).
    EXPECT_TRUE(Factory::SetAlt(9, 7, 0, "packed_coke"));
    // Chosen but inputs short (2 coal < 5): the base rows run as before, like a single machine (#2072).
    InsertInto(M(1), coal, 1, false, b);
    for (int t = 0; t < base->ticks + 5; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(M(2).out, kSlots, cokeId), 2) << "the base row is the fallback while the alternate is short";
    EXPECT_EQ(CountItems(M(1).in.data(), kSlots, coal), 0);
    // Chosen with its inputs: the packed_coke row starts first, and the base one no longer runs.
    InsertInto(M(1), coal, 5, false, b);
    TickPlot(ps, 1, made, active);
    ASSERT_EQ((int)M(0).jobs.size(), 1);
    EXPECT_EQ(M(0).jobs[0].recipe, packedIdx) << "the chosen alternate starts first";
    EXPECT_EQ(CountItems(M(1).in.data(), kSlots, coal), 0) << "its 5 coal claimed at the start";
    for (int t = 0; t < packed.ticks + 5; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(M(2).out, kSlots, cokeId), 5) << "1 + 1 + 3 coke: the two base crafts and the packed one";
    EXPECT_EQ(CountItems(M(1).in.data(), kSlots, coal), 0);
    EXPECT_TRUE(M(0).jobs.empty());
    MbReset();
}

// Two structures share one input hatch: with coal for one recipe at a time, they start in turn.
TEST(Factory, StructuresSharingAnInputHatchStartInTurn) {
    LoadRecipes();
    MbReset();
    const auto* coke = RecipeFor(PartType::CokeOven, "coal");
    ASSERT_TRUE(coke);
    ApplyLayout(MbLayout(2, { { PartType::MbController, kHatchNone }, { PartType::MbController, kHatchNone }, { PartType::MbHatch, kHatchItemIn },
                              { PartType::MbHatch, kHatchItemOut }, { PartType::MbHatch, kHatchItemOut } },
                         { MbOf(0, PartType::CokeOven, 1, { 2, 3 }), MbOf(1, PartType::CokeOven, 1, { 2, 4 }) }));
    PlotSim& ps = *FindPlot(9, 2);
    auto M = [&](int part) -> Machine& { return ps.machines[ps.byPart.at(part)]; };
    long long made = 0; int active = 0;
    std::vector<int> starters;
    for (int round = 0; round < 4; ++round) {
        int b = 0;
        InsertInto(M(2), tables.item("coal"), coke->in[0].count, false, b);
        TickPlot(ps, 1, made, active);
        starters.push_back(!M(0).jobs.empty() ? 0 : !M(1).jobs.empty() ? 1 : -1);
        for (int t = 0; t < coke->ticks + 5; ++t) TickPlot(ps, 1, made, active);
    }
    EXPECT_EQ(starters, (std::vector<int>{ 0, 1, 0, 1 })) << "round-robin per recipe start";
    EXPECT_EQ(CountItems(M(3).out, kSlots, coke->out[0].item), CountItems(M(4).out, kSlots, coke->out[0].item));
    MbReset();
}

// A recipe reserves its outputs' room when it starts: with room for one craft's coke, only one of two parallel recipes starts,
// and nothing put in the output hatch later takes the room the running one holds.
TEST(Factory, AStructureReservesItsOutputsRoomAtTheStart) {
    LoadRecipes();
    MbReset();
    const auto* coke = RecipeFor(PartType::CokeOven, "coal");
    ASSERT_TRUE(coke);
    ApplyLayout(MbLayout(3, { { PartType::MbController, kHatchNone }, { PartType::MbHatch, kHatchItemIn }, { PartType::MbHatch, kHatchItemOut } },
                         { MbOf(0, PartType::CokeOven, 2, { 1, 2 }) }));
    PlotSim& ps = *FindPlot(9, 3);
    auto M = [&](int part) -> Machine& { return ps.machines[ps.byPart.at(part)]; };
    const int cokeId = coke->out[0].item, cap = tables.cap(cokeId);
    // Three slots full of stone, the fourth holding coke with room for exactly one craft.
    for (int s = 0; s < kSlots - 1; ++s) { M(2).out[s].item = tables.item("stone"); M(2).out[s].count = tables.cap(tables.item("stone")); }
    M(2).out[kSlots - 1].item = cokeId; M(2).out[kSlots - 1].count = cap - coke->out[0].count;
    int b = 0;
    InsertInto(M(1), tables.item("coal"), 2 * coke->in[0].count, false, b);
    long long made = 0; int active = 0;
    TickPlot(ps, 1, made, active);
    EXPECT_EQ((int)M(0).jobs.size(), 1) << "room for one craft: one starts";
    EXPECT_EQ(CountItems(M(1).in.data(), kSlots, tables.item("coal")), coke->in[0].count) << "the other's coal stays in the hatch";
    for (int t = 0; t < coke->ticks + 5; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(M(2).out[kSlots - 1].count, cap) << "the first finished into its reserved room";
    EXPECT_EQ(M(0).status, MachineStatus::OutputFull) << "the second waits for room";
    MbReset();
}

// Two macerator structures behind one LV energy hatch, wanting twice what its generator makes: each gets half (evenly).
TEST(Factory, AnEnergyHatchSharedByTwoStructuresSlowsBothEvenly) {
    LoadRecipes();
    MbReset();
    const auto* iron = RecipeFor(PartType::Macerator, "iron_ore");
    ASSERT_TRUE(iron);
    const int parallel = std::max(1, 32 / std::max(1, iron->eu)); // each alone could use the generator's whole 32 EU/t
    ApplyLayout(MbLayout(4, { { PartType::Generator, kHatchNone }, { PartType::MbHatch, kHatchEnergy }, { PartType::MbController, kHatchNone }, { PartType::MbController, kHatchNone },
                              { PartType::MbHatch, kHatchItemIn }, { PartType::MbHatch, kHatchItemIn }, { PartType::MbHatch, kHatchItemOut }, { PartType::MbHatch, kHatchItemOut } },
                         { MbOf(2, PartType::Macerator, parallel, { 1, 4, 6 }, 0), MbOf(3, PartType::Macerator, parallel, { 1, 5, 7 }, 0) },
                         Row(0, 2, -1)));
    PlotSim& ps = *FindPlot(9, 4);
    auto M = [&](int part) -> Machine& { return ps.machines[ps.byPart.at(part)]; };
    int b = 0;
    InsertInto(M(0), tables.item("coal"), 64, true, b);
    InsertInto(M(4), tables.item("iron_ore"), 256, false, b);
    InsertInto(M(5), tables.item("iron_ore"), 256, false, b);
    long long made = 0; int active = 0;
    const int ticks = 4 * iron->ticks;
    for (int t = 0; t < ticks; ++t) TickPlot(ps, 1, made, active);
    auto crafts = [](const Machine& m) { int n = 0; for (const auto& kv : m.crafts) n += kv.second; return n; };
    const int a = crafts(M(2)), c = crafts(M(3));
    EXPECT_GT(a, 0);
    EXPECT_NEAR(a, c, parallel) << "evenly: within one round of crafts";
    // (32 EU/t buys this many crafts in the window; the last round of each job may finish just after it ends)
    EXPECT_GE(a + c, (int)(32LL * ticks / ((long long)iron->eu * iron->ticks)) - 2 * parallel) << "crafts " << a << " + " << c;
    EXPECT_EQ(M(2).status, MachineStatus::Working);
    const Series& used = ps.stats.euUsed[(int)PartType::MbHatch];
    const long long eu = used.total + used.acc;
    EXPECT_LE(eu, 32LL * ticks) << "the hatch passed no more than the generator's 32 EU/t";
    EXPECT_GE(eu, 32LL * ticks * 9 / 10) << "and nearly all of it (the demand is twice that)";
    MbReset();
}

// (#3483) A formed structure whose energy hatch's cable was cut: the hatch is off every net, and its stale
// received must not keep powering the controller.
TEST(Factory, AnEnergyHatchCutFromItsCablesStopsTheStructureItFed) {
    LoadRecipes();
    MbReset();
    const auto* iron = RecipeFor(PartType::Macerator, "iron_ore");
    ASSERT_TRUE(iron);
    const int parallel = std::max(1, 32 / std::max(1, iron->eu));
    const std::vector<std::pair<PartType, uint8_t>> parts = { { PartType::Generator, kHatchNone }, { PartType::MbHatch, kHatchEnergy }, { PartType::MbController, kHatchNone }, { PartType::MbHatch, kHatchItemIn }, { PartType::MbHatch, kHatchItemOut } };
    const std::vector<LayoutMsg::Structure> structures = { MbOf(2, PartType::Macerator, parallel, { 1, 3, 4 }, 0) };
    ApplyLayout(MbLayout(4, parts, structures, Row(0, 2, -1))); // part i sits at (2i,0,0): the cable row touches generator and hatch
    PlotSim& ps = *FindPlot(9, 4);
    auto M = [&](int part) -> Machine& { return ps.machines[ps.byPart.at(part)]; };
    int b = 0;
    InsertInto(M(0), tables.item("coal"), 64, true, b);
    InsertInto(M(3), tables.item("iron_ore"), 256, false, b);
    long long made = 0; int active = 0;
    for (int t = 0; t < iron->ticks + 5; ++t) TickPlot(ps, 1, made, active);
    auto crafts = [](const Machine& m) { int n = 0; for (const auto& kv : m.crafts) n += kv.second; return n; };
    ASSERT_GT(M(1).received, 0) << "the hatch draws while its cable feeds it";
    const int before = crafts(M(2));
    ASSERT_GT(before, 0);
    const int outBefore = CountItems(M(4).out, kSlots, iron->out[0].item);
    ApplyLayout(MbLayout(4, parts, structures, Row(0, 1, -1))); // cut: the cable touching the hatch is gone
    EXPECT_EQ(M(1).powerNet, -1);
    EXPECT_EQ(M(1).received, 0) << "received resets with the nets for a machine on no net";
    for (int t = 0; t < 4 * iron->ticks; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(M(1).received, 0);
    EXPECT_EQ(M(1).status, MachineStatus::Idle) << "a hatch that draws nothing is not Working";
    EXPECT_EQ(M(2).mbEu, 0) << "the controller gets no EU from it";
    EXPECT_EQ(crafts(M(2)), before) << "the jobs stand still where the cut left them";
    EXPECT_EQ(CountItems(M(4).out, kSlots, iron->out[0].item), outBefore);
    MbReset();
}

// (#1763 3/3) A formed controller's summary node takes its EU through its energy hatch's power net: its generator burns.
TEST(Factory, AFormedStructureSummaryNodeTakesEuThroughItsEnergyHatch) {
    LoadRecipes();
    MbReset();
    const auto* iron = RecipeFor(PartType::Macerator, "iron_ore");
    ASSERT_TRUE(iron);
    int ri = -1; for (int i = 0; i < (int)tables.recipes.size(); ++i) if (&tables.recipes[i] == iron) ri = i; ASSERT_GE(ri, 0);
    ApplyLayout(MbLayout(4, { { PartType::MbController, kHatchNone }, { PartType::MbHatch, kHatchItemIn }, { PartType::MbHatch, kHatchItemOut }, { PartType::MbHatch, kHatchEnergy }, { PartType::Generator, kHatchNone } }, { MbOf(0, PartType::Macerator, 1, { 1, 2, 3 }, 0) }, Row(6, 8, -1)));
    PlotSim& ps = *FindPlot(9, 4);
    auto M = [&](int part) -> Machine& { return ps.machines[ps.byPart.at(part)]; };
    int b = 0;
    InsertInto(M(1), tables.item("iron_ore"), 256, false, b);
    InsertInto(M(4), tables.item("coal"), 64, true, b);
    M(0).capPerWindow[ri] = 64; // measured crafts
    M(4).euCap = 1000000; // a generator's euCap is measured near; set it as the summary-generator test sets gen.euCap
    AdvanceSummary(ps, 0, kCapTicks);
    EXPECT_GT(ps.stats.items[tables.item("coal")].used.total + ps.stats.items[tables.item("coal")].used.acc, 0) << "its EU from the generator";
    MbReset();
}

// (#1763 2/3) A formed controller's summary node puts its outputs into its pooled output hatches.
TEST(Factory, AFormedStructureSummaryNodePutsOutputsInItsHatches) {
    LoadRecipes();
    MbReset();
    const auto* iron = RecipeFor(PartType::Macerator, "iron_ore"); ASSERT_TRUE(iron);
    int ri = -1; for (int i = 0; i < (int)tables.recipes.size(); ++i) if (&tables.recipes[i] == iron) ri = i; ASSERT_GE(ri, 0);
    ApplyLayout(MbLayout(4, { { PartType::MbController, kHatchNone }, { PartType::MbHatch, kHatchItemIn }, { PartType::MbHatch, kHatchItemOut }, { PartType::MbHatch, kHatchEnergy }, { PartType::Generator, kHatchNone } }, { MbOf(0, PartType::Macerator, 1, { 1, 2, 3 }, 0) }, Row(6, 8, -1)));
    PlotSim& ps = *FindPlot(9, 4);
    auto M = [&](int part) -> Machine& { return ps.machines[ps.byPart.at(part)]; };
    int b = 0;
    InsertInto(M(1), tables.item("iron_ore"), 256, false, b);
    InsertInto(M(4), tables.item("coal"), 64, true, b); // generator fuel: the node's EU comes through its energy hatch's power net
    M(4).euCap = 1000000; // as the TakesEu test sets it
    M(0).capPerWindow[ri] = 64; // measured crafts
    AdvanceSummary(ps, 0, kCapTicks);
    EXPECT_GT(CountItems(M(2).out, kSlots, iron->out[0].item), 0) << "outputs to its output hatch";
    MbReset();
}

// (#1763) A formed controller becomes one machine node that draws inputs only from its pooled item-input hatches.
TEST(Factory, AFormedStructureSummaryNodeDrawsInputsFromItsHatches) {
    LoadRecipes(); MbReset();
    const auto* iron = RecipeFor(PartType::Macerator, "iron_ore"); ASSERT_TRUE(iron);
    int ri = -1; for (int i = 0; i < (int)tables.recipes.size(); ++i) if (&tables.recipes[i] == iron) ri = i; ASSERT_GE(ri, 0);
    ApplyLayout(MbLayout(4, { { PartType::MbController, kHatchNone }, { PartType::MbHatch, kHatchItemIn }, { PartType::MbHatch, kHatchItemOut }, { PartType::MbHatch, kHatchEnergy }, { PartType::Generator, kHatchNone } }, { MbOf(0, PartType::Macerator, 1, { 1, 2, 3 }, 0) }, Row(6, 8, -1)));
    PlotSim& ps = *FindPlot(9, 4);
    auto M = [&](int part) -> Machine& { return ps.machines[ps.byPart.at(part)]; };
    int b = 0;
    InsertInto(M(1), tables.item("iron_ore"), 256, false, b);
    InsertInto(M(4), tables.item("coal"), 64, true, b); // generator fuel: the node's EU comes through its energy hatch's power net
    M(4).euCap = 1000000; // as the TakesEu test sets it
    M(0).capPerWindow[ri] = 64; // measured crafts
    AdvanceSummary(ps, 0, kCapTicks);
    EXPECT_LT(CountItems(M(1).in.data(), kSlots, tables.item("iron_ore")), 256) << "inputs from its input hatch";
    MbReset();
}

// (#1763) A plot with a formed structure enters the summary sim after measuring: its controller's caps are the crafts
// it counted in the measuring window (a controller has no near caps: its crafts are not bucketed while near).
TEST(Factory, APlotWithAFormedStructureEntersSummaryAfterMeasuring) {
    const bool was = summaryOn;
    summaryOn = true;
    LoadRecipes();
    MbReset();
    const auto* coke = RecipeFor(PartType::CokeOven, "coal");
    ASSERT_TRUE(coke);
    int ri = -1; for (int i = 0; i < (int)tables.recipes.size(); ++i) if (&tables.recipes[i] == coke) ri = i; ASSERT_GE(ri, 0);
    ApplyLayout(MbLayout(8, { { PartType::MbController, kHatchNone }, { PartType::MbHatch, kHatchItemIn }, { PartType::MbHatch, kHatchItemOut } }, { MbOf(0, PartType::CokeOven, 1, { 1, 2 }) }));
    PlotSim& ps = *FindPlot(9, 8);
    ASSERT_TRUE(ps.hasStructures);
    ps.mode = PlotSim::Mode::Measuring; ps.modeSince = 0;
    Machine& c = ps.machines[ps.byPart.at(0)];
    c.crafts[ri] = 6; // six crafts in the window
    UpdateMode(ps, kMeasureTicks);
    summaryOn = was;
    EXPECT_EQ((int)ps.mode, (int)PlotSim::Mode::Summary) << "a formed structure no longer holds its plot at the 20-tick step";
    EXPECT_EQ(c.capPerWindow.count(ri) ? c.capPerWindow.at(ri) : 0, 6) << "six crafts in 60 s, per 60 s";
    EXPECT_EQ(ps.modeSince, kMeasureTicks);
    MbReset();
}

// A structure's running recipes save with it and finish after a load; a removed controller gives back what its recipes claimed.
TEST(Factory, AStructuresJobsSaveAndARemovedControllerGivesBackItsClaimedInputs) {
    LoadRecipes();
    MbReset();
    const auto* coke = RecipeFor(PartType::CokeOven, "coal");
    ASSERT_TRUE(coke);
    const std::vector<std::pair<PartType, uint8_t>> parts = { { PartType::MbController, kHatchNone }, { PartType::MbHatch, kHatchItemIn }, { PartType::MbHatch, kHatchItemOut } };
    const LayoutMsg L = MbLayout(5, parts, { MbOf(0, PartType::CokeOven, 1, { 1, 2 }) });
    ApplyLayout(L);
    PlotSim* ps = FindPlot(9, 5);
    int b = 0;
    InsertInto(ps->machines[ps->byPart.at(1)], tables.item("coal"), coke->in[0].count, false, b);
    long long made = 0; int active = 0;
    for (int t = 0; t < coke->ticks / 2; ++t) TickPlot(*ps, 1, made, active);
    ASSERT_EQ((int)ps->machines[ps->byPart.at(0)].jobs.size(), 1);
    const int progress = ps->machines[ps->byPart.at(0)].jobs[0].progress;
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_mb_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 9);
    rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    std::remove(path.c_str());
    MbReset();
    Factory::LoadSaved(9, lines);
    ApplyLayout(L);
    ps = FindPlot(9, 5);
    ASSERT_TRUE(ps);
    Machine& c = ps->machines[ps->byPart.at(0)];
    ASSERT_EQ((int)c.jobs.size(), 1) << "the job came back";
    EXPECT_EQ(c.jobs[0].progress, progress);
    for (int t = 0; t < coke->ticks; ++t) TickPlot(*ps, 1, made, active);
    EXPECT_EQ(CountItems(ps->machines[ps->byPart.at(2)].out, kSlots, coke->out[0].item), coke->out[0].count) << "and finished (its room reserved again)";
    // Claim again, then break the controller: the claimed coal comes back.
    InsertInto(ps->machines[ps->byPart.at(1)], tables.item("coal"), coke->in[0].count, false, b);
    TickPlot(*ps, 1, made, active);
    ASSERT_EQ((int)ps->machines[ps->byPart.at(0)].jobs.size(), 1);
    refunds.clear();
    LayoutMsg gone = MbLayout(5, { { PartType::MbHatch, kHatchItemIn }, { PartType::MbHatch, kHatchItemOut } }, {});
    gone.machines = { { 1, PartType::MbHatch }, { 2, PartType::MbHatch } };
    ApplyLayout(gone);
    int back = 0;
    for (const ItemOut& r : refunds) if (r.item == tables.item("coal")) back += r.count;
    EXPECT_EQ(back, coke->in[0].count);
    MbReset();
}

// (#2253) A large macerator gives its recipes' outputs by chance as a single macerator does (#2211): 800 granite at 0.25%
// amethyst and 0.5% quartz give exactly 2 and 4, and a running job's won gem survives a save.
TEST(Factory, AStructureGivesItsRecipesChanceOutputsExactlyAndSavesThem) {
    LoadRecipes();
    MbReset();
    const auto* gr = RecipeFor(PartType::Macerator, "granite");
    ASSERT_TRUE(gr);
    const int granite = tables.item("granite"), sand = tables.item("sand"), amethyst = tables.item("amethyst"), quartz = tables.item("quartz");
    int amUnits = 0, qzUnits = 0;
    for (const Stack& s : gr->chance) { if (s.item == amethyst) amUnits = s.count; if (s.item == quartz) qzUnits = s.count; }
    ASSERT_EQ(amUnits, 25) << "0.25% (machine_recipes.txt)";
    ASSERT_EQ(qzUnits, 50) << "0.5%";
    const std::vector<std::pair<PartType, uint8_t>> parts = { { PartType::Generator, kHatchNone }, { PartType::MbHatch, kHatchEnergy }, { PartType::MbController, kHatchNone },
                                                              { PartType::MbHatch, kHatchItemIn }, { PartType::MbHatch, kHatchItemOut } };
    const LayoutMsg L = MbLayout(6, parts, { MbOf(2, PartType::Macerator, 8, { 1, 3, 4 }, 0) }, Row(0, 2, -1));
    ApplyLayout(L);
    PlotSim* ps = FindPlot(9, 6);
    auto M = [&](int part) -> Machine& { return ps->machines[ps->byPart.at(part)]; };
    int b = 0;
    long long made = 0; int active = 0;
    int fed = 0, gotSand = 0, gotAm = 0, gotQz = 0;
    auto drain = [&] {
        Machine& o = M(4);
        const int s = CountItems(o.out, kSlots, sand), a = CountItems(o.out, kSlots, amethyst), q = CountItems(o.out, kSlots, quartz);
        TakeItems(o.out, kSlots, sand, s); TakeItems(o.out, kSlots, amethyst, a); TakeItems(o.out, kSlots, quartz, q);
        gotSand += s; gotAm += a; gotQz += q;
    };
    for (int t = 0; t < 200000 && gotSand < 2 * 800; ++t) {
        if (fed < 800 && CountItems(M(3).in.data(), kSlots, granite) < 32) { const int n = std::min(64, 800 - fed); InsertInto(M(3), granite, n, false, b); fed += n; }
        if (M(0).fuel.count < 4) InsertInto(M(0), tables.item("coal"), 16, true, b);
        TickPlot(*ps, 1, made, active);
        drain();
    }
    EXPECT_EQ(gotSand, 2 * 800) << "all 800 granite crushed";
    EXPECT_EQ(gotAm, 800 * amUnits / kChanceUnit) << "exactly 2 amethyst";
    EXPECT_EQ(gotQz, 800 * qzUnits / kChanceUnit) << "exactly 4 quartz";
    EXPECT_TRUE(M(2).chanceCarry.empty()) << "800 crafts pay whole gems: nothing carried";
    // One stone short of a whole amethyst carried: the next job wins it at its start, and keeps it through a save.
    M(2).chanceCarry[amethyst] = kChanceUnit - amUnits;
    InsertInto(M(3), granite, 1, false, b);
    TickPlot(*ps, 1, made, active);
    ASSERT_EQ((int)M(2).jobs.size(), 1);
    ASSERT_EQ((int)M(2).jobs[0].lucky.size(), 1);
    EXPECT_EQ(M(2).jobs[0].lucky[0].item, amethyst);
    EXPECT_EQ(M(2).chanceCarry.count(amethyst), 0u) << "the carry spent on the win";
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_mb_chance_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 9);
    rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    std::remove(path.c_str());
    MbReset();
    Factory::LoadSaved(9, lines);
    ApplyLayout(L);
    ps = FindPlot(9, 6);
    ASSERT_TRUE(ps);
    ASSERT_EQ((int)M(2).jobs.size(), 1) << "the job came back";
    ASSERT_EQ((int)M(2).jobs[0].lucky.size(), 1) << "with its won amethyst";
    gotAm = 0;
    for (int t = 0; t < 4 * gr->ticks && M(2).jobs.size() > 0; ++t) {
        if (M(0).fuel.count < 4) InsertInto(M(0), tables.item("coal"), 16, true, b);
        TickPlot(*ps, 1, made, active);
        drain();
    }
    EXPECT_TRUE(M(2).jobs.empty());
    EXPECT_EQ(gotAm, 1) << "the loaded job finished with its amethyst";
    MbReset();
}

// (#2260) The large boiler: a formed structure running the boiler is four boilers in one.

namespace {
struct BoilerParts { int ctl = -1, itemIn = -1, fluidIn = -1, refBoiler = -1, refEngine = -1; std::vector<int> outs, engines, presses; };

LayoutMsg BoilerLayout(bool formed, BoilerParts& p) {
    LayoutMsg L{}; L.body = 7; L.plot = 91; L.version = 1; int part = 0; const int xAxis = RotationPlot_OrientFor({ 1, 0, 0 });
    auto add = [&](PartType t, Int3 at, int orient = 0) {
        const Part pt = RotationPlot_PartAt(t, at, orient);
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(pt, fp);
        if (IsMachine(t)) {
            std::vector<Int3> cells;
            for (const auto& c : fp) cells.push_back(c.first);
            L.machines.push_back({ part, t }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
            L.machineHatch.push_back(kHatchNone);
        }
        RotationPartMsg rm;
        if (RotationPlot_Describe(pt, part, rm)) L.rotation.push_back(rm);
        return part++;
    };
    auto mb = [&](PartType t, Int3 at, uint8_t hatch) {
        L.machines.push_back({ part, t }); L.machineCells.push_back({ at }); L.machineVariant.push_back(""); L.machineHatch.push_back(hatch);
        return part++;
    };
    for (int k = 0; k < 4; ++k) {
        p.outs.push_back(mb(PartType::MbHatch, { 0, 0, 4 * k }, kHatchFluidOut));
        p.engines.push_back(add(PartType::SteamEngine, { 1, 0, 4 * k }));
        add(PartType::Shaft, { 3, 0, 4 * k }, xAxis);
        p.presses.push_back(add(PartType::Press, { 4, 0, 4 * k }));
    }
    p.ctl = mb(PartType::MbController, { 0, 0, 20 }, kHatchNone);
    p.itemIn = mb(PartType::MbHatch, { 2, 0, 20 }, kHatchItemIn);
    p.fluidIn = mb(PartType::MbHatch, { 4, 0, 20 }, kHatchFluidIn);
    p.refBoiler = add(PartType::Boiler, { 0, 0, 30 });
    p.refEngine = add(PartType::SteamEngine, { 2, 0, 30 });
    add(PartType::Shaft, { 4, 0, 30 }, xAxis);
    p.presses.push_back(add(PartType::Press, { 5, 0, 30 }));
    if (formed) {
        std::vector<int> h = { p.itemIn, p.fluidIn };
        h.insert(h.end(), p.outs.begin(), p.outs.end());
        L.structures = { MbOf(p.ctl, PartType::Boiler, 4, h) };
    }
    return L;
}

void BoilerTick(PlotSim& ps, const BoilerParts& p, long long& made, int& active) {
    for (int q : p.presses) {
        Machine& m = ps.machines[ps.byPart.at(q)];
        int b = 0;
        if (CountItems(m.in.data(), kSlots, tables.item("iron_ingot")) < 8) InsertInto(m, tables.item("iron_ingot"), 8, false, b);
        const int plates = CountItems(m.out, kSlots, tables.item("iron_plate"));
        if (plates > 0) TakeItems(m.out, kSlots, tables.item("iron_plate"), plates);
    }
    TickPlot(ps, 1, made, active);
}

void BoilerStart(PlotSim& ps, const BoilerParts& p) {
    int b = 0;
    Machine& itemIn = ps.machines[ps.byPart.at(p.itemIn)];
    InsertInto(itemIn, tables.item("coal"), 64, false, b);
    Machine& fluidIn = ps.machines[ps.byPart.at(p.fluidIn)];
    fluidIn.water = kWaterTank;
    Machine& refBoiler = ps.machines[ps.byPart.at(p.refBoiler)];
    InsertInto(refBoiler, tables.item("coal"), 64, true, b);
    refBoiler.water = kWaterTank;
}
} // namespace

TEST(Factory, ALargeBoilerHeatsUpAndDrivesFourEnginesAtFullSpeed) {
    LoadRecipes();
    MbReset();
    BoilerParts p;
    ApplyLayout(BoilerLayout(true, p));
    PlotSim& ps = *FindPlot(7, 91);
    auto M = [&](int part) -> Machine& { return ps.machines[ps.byPart.at(part)]; };
    const int coal = tables.item("coal");
    long long made = 0;
    int active = 0;
    EXPECT_TRUE(MbBoiler(M(p.ctl)));
    for (int e : p.engines) EXPECT_EQ(M(e).boiler, ps.byPart.at(p.ctl)) << "the engine finds the large boiler through its steam hatch";
    EXPECT_EQ(M(p.refEngine).boiler, ps.byPart.at(p.refBoiler));
    BoilerStart(ps, p);
    BoilerTick(ps, p, made, active);
    EXPECT_EQ(CountItems(M(p.itemIn).in.data(), kSlots, coal), 0) << "the fuel went to the controller";
    EXPECT_EQ(M(p.ctl).fuel.item, coal);
    EXPECT_EQ(M(p.ctl).fuel.count, 63) << "one coal lit";
    EXPECT_EQ(M(p.fluidIn).water, 0) << "its water went to the controller's tank";
    EXPECT_EQ(M(p.ctl).heat, 1);
    int t = 1;
    auto run = [&](int until) { for (; t < until; ++t) { M(p.fluidIn).water = kWaterTank; M(p.refBoiler).water = kWaterTank; BoilerTick(ps, p, made, active); } };
    run(400);
    EXPECT_EQ(M(p.ctl).heat, 400) << "half warm when a boiler is full";
    EXPECT_EQ(M(p.refBoiler).heat, kHeatMax);
    run(800);
    EXPECT_EQ(M(p.ctl).heat, kMbBoilerHeatMax);
    run(1200);
    const int ref = ps.rot.SpeedMilli(p.refEngine);
    EXPECT_GT(ref, 0);
    for (int e : p.engines) {
        EXPECT_EQ(ps.rot.SpeedMilli(e), ref) << "each of four engines gets a whole boiler's steam";
        EXPECT_EQ(M(e).status, MachineStatus::Working);
    }
    EXPECT_EQ(M(p.ctl).status, MachineStatus::Working);
    MbReset();
}

TEST(Factory, ALargeBoilersHatchesTakeWaterAndItsHeatSaves) {
    LoadRecipes();
    const MbCatalog& cat = Multiblock_All();
    int fin = -1, iin = -1;
    for (int i = 0; i < (int)cat.hatchIds.size(); ++i) { if (cat.hatchIds[i] == "fluid_in_hatch") fin = i; if (cat.hatchIds[i] == "item_in_hatch") iin = i; }
    ASSERT_GE(fin, 0); ASSERT_GE(iin, 0);
    EXPECT_TRUE(Factory::TakesWater(PartType::MbHatch, fin));
    EXPECT_FALSE(Factory::TakesWater(PartType::MbHatch, iin));
    EXPECT_TRUE(Factory::TakesWater(PartType::Boiler, 0));
    MbReset(); BoilerParts p; const LayoutMsg L = BoilerLayout(true, p); ApplyLayout(L);
    PlotSim* ps = FindPlot(7, 91); ASSERT_TRUE(ps);
    auto M = [&](int part) -> Machine& { return ps->machines[ps->byPart.at(part)]; };
    int b = 0;
    EXPECT_EQ(InsertInto(M(p.fluidIn), WaterBucketItem(), 2, false, b), 0);
    EXPECT_EQ(b, 2) << "two empty buckets back";
    EXPECT_EQ(M(p.fluidIn).water, 2 * kBucketLitres);
    long long made = 0; int active = 0;
    BoilerStart(*ps, p);
    for (int t = 0; t < 100; ++t) { M(p.fluidIn).water = kWaterTank; BoilerTick(*ps, p, made, active); }
    const int heat = M(p.ctl).heat, water = M(p.ctl).water, fuel = M(p.ctl).fuel.count;
    ASSERT_EQ(heat, 100);
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_large_boiler_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 7);
    rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    std::remove(path.c_str());
    MbReset();
    Factory::LoadSaved(7, lines);
    ApplyLayout(L);
    ps = FindPlot(7, 91);
    ASSERT_TRUE(ps);
    EXPECT_EQ(M(p.ctl).heat, heat);
    EXPECT_EQ(M(p.ctl).water, water);
    EXPECT_EQ(M(p.ctl).fuel.count, fuel) << "the large boiler's heat, water and fuel save with its controller";
    MbReset();
}

TEST(Factory, ALargeBoilerWithoutWaterCoolsAndItsEnginesStop) {
    LoadRecipes();
    MbReset();
    BoilerParts p;
    ApplyLayout(BoilerLayout(true, p));
    PlotSim* ps = FindPlot(7, 91);
    ASSERT_TRUE(ps);
    auto M = [&](int part) -> Machine& { return ps->machines[ps->byPart.at(part)]; };
    long long made = 0;
    int active = 0;
    BoilerStart(*ps, p);
    for (int t = 0; t < 800; ++t) { M(p.fluidIn).water = kWaterTank; M(p.refBoiler).water = kWaterTank; BoilerTick(*ps, p, made, active); }
    ASSERT_EQ(M(p.ctl).heat, kMbBoilerHeatMax);
    M(p.ctl).water = 0;
    M(p.fluidIn).water = 0;
    for (int t = 0; t < 10; ++t) { M(p.refBoiler).water = kWaterTank; BoilerTick(*ps, p, made, active); }
    EXPECT_EQ(M(p.ctl).status, MachineStatus::NoWater);
    EXPECT_EQ(M(p.ctl).heat, kMbBoilerHeatMax - 10) << "it cools a heat a tick";
    for (int e : p.engines) EXPECT_EQ(M(e).status, MachineStatus::NoWater);
    // Unformed: no structure, no steam.
    BoilerParts q;
    ApplyLayout(BoilerLayout(false, q));
    ps = FindPlot(7, 91);
    ASSERT_TRUE(ps);
    EXPECT_FALSE(MbBoiler(M(q.ctl)));
    for (int e : q.engines) EXPECT_EQ(M(e).boiler, -1) << "no structure: no steam";
    MbReset();
}

// (#5966) Steam through pipes. These consumers are a test's own SteamUser (no machine).
namespace {
struct SteamRig {
    LayoutMsg L{};
    int part = 0;
    SteamRig() { L.body = 7; L.plot = 92; L.version = 1; }
    int Add(PartType t, Int3 at, uint8_t hatch = kHatchNone) { // boilers are 2x2x2 cells from `at`, the rest one cell
        std::vector<Int3> cells;
        if (t == PartType::Boiler) {
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(RotationPlot_PartAt(t, at, 0), fp);
            for (const auto& c : fp) cells.push_back(c.first);
        } else cells = { at };
        L.machines.push_back({ part, t }); L.machineCells.push_back(cells); L.machineVariant.push_back(""); L.machineHatch.push_back(hatch);
        return part++;
    }
};
Machine& SteamM(PlotSim& ps, int part) { return ps.machines[ps.byPart.at(part)]; }
void SteamFire(PlotSim& ps, int boiler) { // hot, fuelled and full
    int b = 0;
    InsertInto(SteamM(ps, boiler), tables.item("coal"), 64, true, b);
    SteamM(ps, boiler).water = kWaterTank;
    SteamM(ps, boiler).heat = kHeatMax;
}
void SteamDraw(PlotSim& ps, Int3 at) { ps.steamUsers.push_back({ SteamNetFor(ps, { at }), Rotation::kEngineSteamPerTick, 0 }); }
void SteamRun(PlotSim& ps, int ticks) {
    long long made = 0; int active = 0;
    for (int t = 0; t < ticks; ++t) TickPlot(ps, 1, made, active);
}
} // namespace

TEST(Factory, SteamCrossesPipesAndABrokenPipeStopsIt) {
    LoadRecipes();
    MbReset();
    SteamRig r;
    const int boiler = r.Add(PartType::Boiler, { 0, 0, 0 });
    r.L.pipes = { { 2, 0, 0 }, { 3, 0, 0 }, { 4, 0, 0 } };
    ApplyLayout(r.L);
    PlotSim* ps = FindPlot(7, 92); ASSERT_TRUE(ps);
    SteamFire(*ps, boiler);
    SteamDraw(*ps, { 5, 0, 0 });
    ASSERT_GE(ps->steamUsers[0].net, 0);
    for (int t = 0; t < 40; ++t) { SteamRun(*ps, 1); ASSERT_EQ(ps->steamUsers[0].got, 8) << "tick " << t; }
    EXPECT_EQ(SteamM(*ps, boiler).water, kWaterTank - 40) << "a litre a tick, as for an engine";
    const long long noOps = Factory_LayoutStats().layoutNoOps;
    ApplyLayout(r.L);
    EXPECT_EQ(Factory_LayoutStats().layoutNoOps, noOps + 1);
    ASSERT_EQ(ps->steamUsers.size(), 1u) << "a repeated layout changes nothing";

    r.L.pipes = { { 2, 0, 0 }, { 4, 0, 0 } };
    ++r.L.version;
    ApplyLayout(r.L);
    ps = FindPlot(7, 92); ASSERT_TRUE(ps);
    SteamDraw(*ps, { 5, 0, 0 });
    EXPECT_EQ(ps->steamUsers[0].net, -1) << "the pipe is broken";
    SteamRun(*ps, 5);
    EXPECT_EQ(ps->steamUsers[0].got, 0);

    ps->steamUsers.clear();
    SteamDraw(*ps, { 2, 0, 1 }); // beside the pipe's first cell and against the boiler's side
    SteamRun(*ps, 1);
    EXPECT_EQ(ps->steamUsers[0].got, 8);
    r.L.pipes.clear();
    ++r.L.version;
    ApplyLayout(r.L);
    ps = FindPlot(7, 92); ASSERT_TRUE(ps);
    SteamDraw(*ps, { 2, 0, 0 });
    SteamRun(*ps, 1);
    EXPECT_EQ(ps->steamUsers[0].got, 8) << "a port against the boiler is a pipe of length zero";
    MbReset();
}

TEST(Factory, SteamPipesSplitBoilersAmongConsumers) {
    LoadRecipes();
    for (const bool swapped : { false, true }) {
        MbReset();
        SteamRig r;
        const int a = r.Add(PartType::Boiler, { 0, 0, swapped ? 10 : 0 });
        const int b = r.Add(PartType::Boiler, { 0, 0, swapped ? 0 : 10 });
        for (int z = 0; z <= 11; ++z) r.L.pipes.push_back({ 2, 0, z });
        ApplyLayout(r.L);
        PlotSim* ps = FindPlot(7, 92); ASSERT_TRUE(ps);
        SteamFire(*ps, a);
        SteamFire(*ps, b);
        for (const int z : { 3, 5, 7 }) SteamDraw(*ps, { 3, 0, z });
        SteamRun(*ps, 20);
        EXPECT_EQ(ps->steamUsers[0].got, 6) << "16 steam for 24 asked, the remainder to the first";
        EXPECT_EQ(ps->steamUsers[1].got, 5);
        EXPECT_EQ(ps->steamUsers[2].got, 5);

        ps->steamUsers.resize(1); // one consumer: the second boiler only banks its fire
        const int wa = SteamM(*ps, a).water, wb = SteamM(*ps, b).water;
        SteamRun(*ps, 80);
        EXPECT_EQ(ps->steamUsers[0].got, 8);
        EXPECT_EQ(wa - SteamM(*ps, a).water, 80);
        EXPECT_LE(wb - SteamM(*ps, b).water, 10);

        SteamM(*ps, a).water = 0; // a dry boiler is made up by the other
        SteamRun(*ps, 5);
        EXPECT_EQ(ps->steamUsers[0].got, 8);
    }
    MbReset();
}

TEST(Factory, SteamNetsSharingABoilerMakeRoomForEachOther) {
    LoadRecipes();
    MbReset();
    SteamRig r;
    const int a = r.Add(PartType::Boiler, { 0, 0, 0 });
    const int b = r.Add(PartType::Boiler, { 0, 0, 10 });
    for (int z = 0; z <= 11; ++z) r.L.pipes.push_back({ 2, 0, z });
    ApplyLayout(r.L);
    PlotSim* ps = FindPlot(7, 92); ASSERT_TRUE(ps);
    SteamFire(*ps, a);
    SteamFire(*ps, b);
    SteamDraw(*ps, { 3, 0, 5 });  // on the pipe, both boilers
    SteamDraw(*ps, { -1, 0, 0 }); // against the first boiler only
    ASSERT_NE(ps->steamUsers[0].net, ps->steamUsers[1].net);
    const int wb = SteamM(*ps, b).water;
    SteamRun(*ps, 20);
    EXPECT_EQ(ps->steamUsers[0].got, 8) << "the pipe's consumer moves to the second boiler";
    EXPECT_EQ(ps->steamUsers[1].got, 8);
    EXPECT_EQ(wb - SteamM(*ps, b).water, 20);
    MbReset();
}

TEST(Factory, PipeEditsRebuildNothingWithoutABoiler) {
    LoadRecipes();
    MbReset();
    SteamRig r;
    r.Add(PartType::EssenceTank, { 0, 0, 20 });
    r.L.pipes = { { 2, 0, 0 } };
    ApplyLayout(r.L);
    const long long noOps = Factory_LayoutStats().layoutNoOps;
    r.L.pipes.push_back({ 3, 0, 0 });
    r.L.steamBar = { { 9, 0, 9 } };
    ++r.L.version;
    ApplyLayout(r.L);
    EXPECT_EQ(Factory_LayoutStats().layoutNoOps, noOps + 1) << "no boiler: a pipe edit changes nothing";

    r.L.steamBar.clear();
    const int boiler = r.Add(PartType::Boiler, { 0, 0, 0 }); // the first boiler, on a plot that has pipes
    ++r.L.version;
    ApplyLayout(r.L);
    PlotSim* ps = FindPlot(7, 92); ASSERT_TRUE(ps);
    SteamFire(*ps, boiler);
    SteamDraw(*ps, { 4, 0, 0 });
    SteamRun(*ps, 1);
    EXPECT_EQ(ps->steamUsers[0].got, 8);
    r.L.pipes.pop_back(); // with a boiler the same edit is applied
    ++r.L.version;
    ApplyLayout(r.L);
    EXPECT_EQ(Factory_LayoutStats().layoutNoOps, noOps + 1);
    MbReset();
}

TEST(Factory, SteamPipesShareABoilerWithItsEngine) {
    LoadRecipes();
    MbReset();
    SteamRig r;
    const int boiler = r.Add(PartType::Boiler, { 0, 0, 0 });
    const int xAxis = RotationPlot_OrientFor({ 1, 0, 0 });
    auto rot = [&](PartType t, Int3 at, int orient) {
        const Part pt = RotationPlot_PartAt(t, at, orient);
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(pt, fp);
        if (IsMachine(t)) {
            std::vector<Int3> cells;
            for (const auto& c : fp) cells.push_back(c.first);
            r.L.machines.push_back({ r.part, t }); r.L.machineCells.push_back(cells); r.L.machineVariant.push_back(""); r.L.machineHatch.push_back(kHatchNone);
        }
        RotationPartMsg rm;
        if (RotationPlot_Describe(pt, r.part, rm)) r.L.rotation.push_back(rm);
        return r.part++;
    };
    const int engine = rot(PartType::SteamEngine, { 2, 0, 0 }, 0);
    rot(PartType::Shaft, { 4, 0, 0 }, xAxis);
    const int press = rot(PartType::Press, { 5, 0, 0 }, 0);
    r.L.pipes = { { 0, 0, 2 }, { 0, 0, 3 } };
    ApplyLayout(r.L);
    PlotSim* ps = FindPlot(7, 92); ASSERT_TRUE(ps);
    SteamFire(*ps, boiler);
    int b = 0;
    InsertInto(SteamM(*ps, press), tables.item("iron_ingot"), 32, false, b);
    SteamRun(*ps, 20);
    const int full = ps->rot.SpeedMilli(engine);
    ASSERT_NE(full, 0);
    SteamDraw(*ps, { 0, 0, 4 });
    SteamRun(*ps, 5);
    EXPECT_EQ(ps->steamUsers[0].got, 4) << "8 asked by each of two: half each";
    EXPECT_EQ(ps->rot.SpeedMilli(engine), full / 2);
    ps->steamUsers.clear();
    SteamRun(*ps, 5);
    EXPECT_EQ(ps->rot.SpeedMilli(engine), full);
    MbReset();
}

TEST(Factory, SteamAndOtherFluidsNeverShareAPipe) {
    LoadRecipes();
    for (int k = 0; k < 4; ++k) {
        MbReset();
        SteamRig r;
        const int boiler = r.Add(PartType::Boiler, { 0, 0, 0 });
        r.L.pipes = { { 2, 0, 0 }, { 3, 0, 0 }, { 4, 0, 0 } };
        const Int3 beside = { 3, 0, 1 };
        if (k == 0) r.L.steamBar = { beside }; // an outlet or hand pump
        else if (k == 1) r.Add(PartType::WaterPump, beside);
        else if (k == 2) r.Add(PartType::EssenceTank, beside);
        else r.Add(PartType::MbHatch, beside, kHatchFluidIn);
        ApplyLayout(r.L);
        PlotSim* ps = FindPlot(7, 92); ASSERT_TRUE(ps);
        SteamFire(*ps, boiler);
        SteamDraw(*ps, { 5, 0, 0 });
        SteamRun(*ps, 5);
        EXPECT_EQ(ps->steamUsers[0].net, -1) << "case " << k;
        EXPECT_EQ(ps->steamUsers[0].got, 0) << "case " << k;
    }
    MbReset();
}

TEST(Factory, ALargeBoilersSteamHatchesFeedSeparatePipes) {
    LoadRecipes();
    MbReset();
    BoilerParts p;
    LayoutMsg L = BoilerLayout(true, p);
    L.pipes = { { -1, 0, 0 }, { -1, 0, 4 } };
    ApplyLayout(L);
    PlotSim* ps = FindPlot(7, 91); ASSERT_TRUE(ps);
    BoilerStart(*ps, p);
    SteamM(*ps, p.ctl).heat = kMbBoilerHeatMax;
    SteamDraw(*ps, { -2, 0, 0 });
    SteamDraw(*ps, { -2, 0, 4 });
    ASSERT_GE(ps->steamUsers[0].net, 0);
    EXPECT_NE(ps->steamUsers[0].net, ps->steamUsers[1].net);
    SteamRun(*ps, 5); // the presses are empty: the engines ask nothing
    EXPECT_EQ(ps->steamUsers[0].got, 8);
    EXPECT_EQ(ps->steamUsers[1].got, 8);
    MbReset();
}

TEST(Factory, SteamPipesResumeAfterALoad) {
    LoadRecipes();
    MbReset();
    SteamRig r;
    const int boiler = r.Add(PartType::Boiler, { 0, 0, 0 });
    r.L.pipes = { { 2, 0, 0 } };
    ApplyLayout(r.L);
    PlotSim* ps = FindPlot(7, 92); ASSERT_TRUE(ps);
    SteamFire(*ps, boiler);
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_steam_pipes_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 7);
    rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    std::remove(path.c_str());
    MbReset();
    Factory::LoadSaved(7, lines);
    ApplyLayout(r.L);
    ps = FindPlot(7, 92); ASSERT_TRUE(ps);
    SteamDraw(*ps, { 3, 0, 0 });
    SteamRun(*ps, 1);
    EXPECT_EQ(ps->steamUsers[0].got, 8);
    MbReset();
}

// (#5966) The turbine and alternator: boiler, pipes, turbine, alternator face to face, cables, two MV electrolyzers (64 EU a
// tick each). An engine against the same boiler, at work, halves the turbine's steam: 512 RPM and half the EU.
TEST(Factory, APipedTurbineDrivesAnAlternatorAtMvAndSharesItsBoiler) {
    LoadRecipes();
    MbReset();
    LayoutMsg L{};
    L.body = 7; L.plot = 93; L.version = 1;
    int part = 0;
    auto add = [&](PartType t, Int3 at) {
        const Part pt = RotationPlot_PartAt(t, at, 0);
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(pt, fp);
        std::vector<Int3> cells;
        for (const auto& c : fp) cells.push_back(c.first);
        L.machines.push_back({ part, t }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
        RotationPartMsg rm;
        if (RotationPlot_Describe(pt, part, rm)) L.rotation.push_back(rm);
        return part++;
    };
    const int boiler = add(PartType::Boiler, { 0, 0, 0 });
    const int turbine = add(PartType::SteamTurbine, { 4, 0, 0 }), alternator = add(PartType::Alternator, { 6, 0, 0 });
    const int a = add(PartType::Electrolyzer, { 9, 0, 0 }), b = add(PartType::Electrolyzer, { 8, 0, 2 });
    L.pipes = { { 2, 0, 0 }, { 3, 0, 0 } };
    // (a cable path carries 32 EU a tick: four cells on the alternator's face)
    L.cables = { { 8, 0, 0 }, { 8, 1, 0 }, { 8, 0, 1 }, { 8, 1, 1 } };
    ApplyLayout(L);
    PlotSim* ps = FindPlot(7, 93); ASSERT_TRUE(ps);
    auto M = [&](int p) -> Machine& { return ps->machines[ps->byPart.at(p)]; };
    SteamFire(*ps, boiler);
    int buckets = 0;
    for (const int e : { a, b }) InsertInto(M(e), tables.item("bauxite_dust"), 64, false, buckets);
    SteamRun(*ps, 20);
    ASSERT_EQ(ps->powerNets.size(), 1u);
    EXPECT_EQ(ps->powerNets[0].voltage, 128);
    EXPECT_EQ(std::abs(ps->rot.SpeedMilli(turbine)), 1024000);
    EXPECT_EQ(ps->rot.ProgressPermille(alternator), 1000);
    EXPECT_EQ(ps->powerNets[0].supply, 128) << "the alternator's rated EU a tick";
    EXPECT_EQ(M(turbine).status, MachineStatus::Working);
    const int water = M(boiler).water;
    SteamRun(*ps, 10);
    EXPECT_EQ(M(boiler).water, water - 10) << "one boiler's whole output";

    // an engine on the boiler's far side, with a press to work: the steam is split by what each asks
    const int engine = add(PartType::SteamEngine, { 0, 0, 2 }), press = add(PartType::Press, { 2, 0, 2 });
    ++L.version;
    ApplyLayout(L);
    ps = FindPlot(7, 93); ASSERT_TRUE(ps);
    InsertInto(M(press), tables.item("iron_ingot"), 64, false, buckets);
    SteamRun(*ps, 20);
    EXPECT_EQ(std::abs(ps->rot.SpeedMilli(engine)), 32000);
    EXPECT_EQ(std::abs(ps->rot.SpeedMilli(turbine)), 512000);
    EXPECT_EQ(ps->powerNets[0].supply, 64) << "linear below the rated speed";

    L.pipes = { { 2, 0, 0 } }; // the turbine's line is broken
    ++L.version;
    ApplyLayout(L);
    ps = FindPlot(7, 93); ASSERT_TRUE(ps);
    SteamRun(*ps, 5);
    EXPECT_EQ(ps->rot.SpeedMilli(turbine), 0);
    EXPECT_EQ(M(turbine).status, MachineStatus::NoFuel);
    EXPECT_EQ(ps->powerNets[0].supply, 0);
    MbReset();
}

// (#1735 PR 3) Belts in the factory. Machines are one cell each: part 0 at cell (0,0,0), part 1 at (4,0,0), part 2 at
// (2,0,3). Belt 1 runs from part 0's E face (slot 6, #2051) to part 1's W face (slot 32) along z = 4; belt 2 from part 2's N
// face (z = 24) down to belt 1's centreline at x = 20 (a side merge).
namespace {
ConduitRun BeltRun(int id, std::vector<CInt3> pts) {
    ConduitRun r; r.id = id; r.kind = ConduitKind::Belt; r.material = "basic"; r.size = kBeltWidth; r.points = std::move(pts);
    return r;
}
LayoutMsg BeltLayout(const std::vector<PartType>& types, std::vector<ConduitRun> belts) {
    const Int3 at[3] = { { 0, 0, 0 }, { 4, 0, 0 }, { 2, 0, 3 } };
    LayoutMsg L{};
    L.body = 9; L.plot = 7; L.version = 1;
    for (size_t i = 0; i < types.size(); ++i) {
        L.machines.push_back({ (int)i, types[i] }); L.machineCells.push_back({ at[i] }); L.machineVariant.push_back("");
    }
    L.belts = std::move(belts);
    return L;
}
const ConduitRun kBelt1 = BeltRun(1, { { 6, 0, 4 }, { 32, 0, 4 } });
const ConduitRun kBelt2 = BeltRun(2, { { 20, 0, 24 }, { 20, 0, 4 } });
int OnBelts(const PlotSim& ps) { int n = 0; for (const BeltLine& b : ps.belts) n += (int)b.items.size(); return n; }
} // namespace

// A chest loads a belt from its contents, one item a tick while there is room; the belt carries them into another chest.
// The same layout and contents give the same state hash every tick (the MP checksum relies on it).
TEST(Factory, AChestLoadsABeltThatFeedsAnotherChest) {
    LoadRecipes();
    const int stone = tables.item("stone");
    auto run = [&](std::vector<uint64_t>& hashes) {
        MbReset();
        ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest }, { kBelt1 }));
        PlotSim& ps = *FindPlot(9, 7);
        EXPECT_EQ(ps.belts.size(), 1u);
        EXPECT_EQ(ps.belts[0].end, BeltEnd::Sink);
        EXPECT_EQ(ps.belts[0].sink, ps.byPart.at(1));
        EXPECT_EQ(ps.beltLoads.size(), 1u);
        Machine& a = ps.machines[ps.byPart.at(0)];
        Machine& b = ps.machines[ps.byPart.at(1)];
        AddItems(a.in.data(), kChestSlots, stone, 10);
        long long made = 0; int active = 0;
        TickPlot(ps, 1, made, active);
        EXPECT_EQ(CountItems(a.in.data(), kChestSlots, stone), 9);
        EXPECT_EQ(OnBelts(ps), 1);
        for (int t = 0; t < 300; ++t) { TickPlot(ps, 1, made, active); hashes.push_back(StateHash(ps)); }
        EXPECT_EQ(CountItems(a.in.data(), kChestSlots, stone), 0);
        EXPECT_EQ(OnBelts(ps), 0);
        EXPECT_EQ(CountItems(b.in.data(), kChestSlots, stone), 10) << "every stone arrived";
        EXPECT_TRUE(ps.belts[0].asleep) << "an empty belt sleeps";
    };
    std::vector<uint64_t> h1, h2;
    run(h1);
    run(h2);
    EXPECT_EQ(h1, h2);
    MbReset();
}

namespace {
ConduitRun TubeRun(int id, std::vector<CInt3> pts, std::vector<std::string> filter = {}) {
    ConduitRun r; r.id = id; r.kind = ConduitKind::Tube; r.material = "tube"; r.size = 2; r.points = std::move(pts); r.filter = std::move(filter);
    return r;
}
int InTubes(const PlotSim& ps) { int n = 0; for (const TubeLine& t : ps.tubes) n += (int)t.packets.size(); return n; }
std::vector<std::string> SaveAndRead() {
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_tube_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+");
    if (!f) return {};
    Factory::Save(f, 9);
    rewind(f);
    std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    std::remove(path.c_str());
    return lines;
}
// The two-chest run of kBelt1 as a tube, and a split at (20, 0, 4) into the chest ahead and the chest to the side.
const ConduitRun kTube1 = TubeRun(1, { { 6, 0, 4 }, { 32, 0, 4 } });
std::vector<ConduitRun> SplitTubes() {
    return { TubeRun(1, { { 6, 0, 4 }, { 20, 0, 4 } }), TubeRun(2, { { 20, 0, 4 }, { 32, 0, 4 } }, { "stone" }),
             TubeRun(3, { { 20, 0, 4 }, { 20, 0, 24 } }, { "dirt" }) };
}
const std::vector<PartType> kThreeChests = { PartType::Chest, PartType::Chest, PartType::Chest };
} // namespace

TEST(Factory, ATubeRunCarriesItemsOnTheTubeSim) { // (#1695) tube runs are tube lines, not belt lines
    LoadRecipes();
    const int stone = tables.item("stone");
    const ConduitMaterial* mat = Conduit_Materials().find("tube");
    ASSERT_NE(mat, nullptr) << "conduits.txt declares the tube material";
    MbReset();
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest }, { kTube1 }));
    PlotSim& ps = *FindPlot(9, 7);
    EXPECT_TRUE(ps.belts.empty()) << "out of the belt sim, so out of the belt snapshot";
    ASSERT_EQ(ps.tubes.size(), 1u);
    EXPECT_EQ(ps.tubes[0].end, TubeEnd::Sink);
    EXPECT_EQ(ps.tubes[0].sink, 1) << "a tube's sink is a part index";
    EXPECT_EQ(ps.tubes[0].speed, mat->speed);
    Machine& a = ps.machines[ps.byPart.at(0)];
    Machine& b = ps.machines[ps.byPart.at(1)];
    AddItems(a.in.data(), kChestSlots, stone, 10);
    long long made = 0; int active = 0;
    TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(a.in.data(), kChestSlots, stone), 9);
    EXPECT_EQ(InTubes(ps), 1);
    for (int t = 0; t < 300; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(InTubes(ps), 0);
    EXPECT_EQ(CountItems(b.in.data(), kChestSlots, stone), 10) << "every stone arrived";
    MbReset();
}

TEST(Factory, ASplitTubeRoutesByFilterAndWhatNoneTakesStays) { // (#1695)
    LoadRecipes();
    MbReset();
    const int stone = tables.item("stone"), dirt = tables.item("dirt"), coal = tables.item("coal");
    ApplyLayout(BeltLayout(kThreeChests, SplitTubes()));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.tubes.size(), 3u);
    EXPECT_EQ(ps.tubes[0].end, TubeEnd::Out);
    ASSERT_EQ(ps.tubes[0].outs.size(), 2u) << "the trunk splits into both branches";
    Machine& a = ps.machines[ps.byPart.at(0)];
    Machine& b = ps.machines[ps.byPart.at(1)];
    Machine& c = ps.machines[ps.byPart.at(2)];
    AddItems(a.in.data(), kChestSlots, coal, 3); // no filter lets it through: it must not block the others
    AddItems(a.in.data(), kChestSlots, stone, 8);
    AddItems(a.in.data(), kChestSlots, dirt, 8);
    long long made = 0; int active = 0;
    for (int t = 0; t < 400; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(b.in.data(), kChestSlots, stone), 8);
    EXPECT_EQ(CountItems(b.in.data(), kChestSlots, dirt), 0);
    EXPECT_EQ(CountItems(c.in.data(), kChestSlots, dirt), 8);
    EXPECT_EQ(CountItems(c.in.data(), kChestSlots, stone), 0);
    EXPECT_EQ(CountItems(a.in.data(), kChestSlots, coal), 3);
    EXPECT_EQ(InTubes(ps), 0);
    MbReset();
}

// (#1695) A filter changed with items on their way: none is stranded or lost. Those a destination still takes go there; the
// rest finish to where they were going. Nothing more of them is sent.
TEST(Factory, ATubeFilterChangeStrandsNothingInFlight) {
    LoadRecipes();
    const int stone = tables.item("stone");
    std::vector<ConduitRun> open = SplitTubes();
    open[1].filter.clear(); open[2].filter.clear();
    // shut: neither branch takes stone; side: only the side branch does
    std::vector<ConduitRun> shut = open, side = open;
    shut[1].filter = shut[2].filter = { "coal" };
    side[1].filter = { "coal" };
    for (const std::vector<ConduitRun>& changed : { shut, side }) {
        std::vector<uint32_t> sums[2];
        for (std::vector<uint32_t>& sum : sums) {
            MbReset();
            ApplyLayout(BeltLayout(kThreeChests, open));
            AddItems(FindPlot(9, 7)->machines[FindPlot(9, 7)->byPart.at(0)].in.data(), kChestSlots, stone, 40);
            long long made = 0; int active = 0;
            for (int t = 0; t < 30; ++t) TickPlot(*FindPlot(9, 7), 1, made, active);
            const int flying = InTubes(*FindPlot(9, 7));
            ASSERT_GT(flying, 1);
            ApplyLayout(BeltLayout(kThreeChests, changed));
            PlotSim& ps = *FindPlot(9, 7);
            ASSERT_EQ(InTubes(ps), flying) << "the change takes nothing out";
            auto in = [&](int part) { return CountItems(ps.machines[ps.byPart.at(part)].in.data(), kChestSlots, stone); };
            const int b = in(1), c = in(2), onAhead = (int)ps.tubes[1].packets.size(); // already past the split, ahead
            ASSERT_GT(onAhead, 0);
            ASSERT_GT((int)ps.tubes[0].packets.size(), 0) << "and some still before it";
            for (int t = 0; t < 600; ++t) { TickPlot(ps, 1, made, active); sum.push_back(Tube_PlotChecksum(ps.tubes)); }
            EXPECT_EQ(InTubes(ps), 0) << "no item stranded";
            EXPECT_EQ(in(0) + in(1) + in(2), 40) << "none lost or doubled";
            if (changed[2].filter.empty()) {
                EXPECT_EQ(in(1) - b, onAhead) << "what was on the shut branch finishes there";
                EXPECT_EQ(in(2) - c, 40 - b - c - onAhead) << "the rest, and all sent since, to the branch that takes it";
                EXPECT_EQ(in(0), 0);
            } else {
                EXPECT_EQ(in(1) - b + in(2) - c, flying) << "what was in flight finishes";
                EXPECT_EQ(in(0), 40 - b - c - flying) << "nothing more is sent";
            }
        }
        EXPECT_EQ(sums[0], sums[1]) << "deterministic";
    }
    MbReset();
}

TEST(Factory, ATubeTiesRoundRobinBetweenDestinations) { // (#1695) two equal ways: the loader alternates
    LoadRecipes();
    MbReset();
    const int stone = tables.item("stone");
    std::vector<ConduitRun> runs = SplitTubes();
    runs[1].filter.clear(); runs[2].filter.clear();
    ApplyLayout(BeltLayout(kThreeChests, runs));
    PlotSim& ps = *FindPlot(9, 7);
    ps.tubes[2].length = ps.tubes[1].length; // equal distance to both (the geometry's side branch is longer)
    AddItems(ps.machines[ps.byPart.at(0)].in.data(), kChestSlots, stone, 10);
    long long made = 0; int active = 0;
    for (int t = 0; t < 400; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(ps.machines[ps.byPart.at(1)].in.data(), kChestSlots, stone), 5);
    EXPECT_EQ(CountItems(ps.machines[ps.byPart.at(2)].in.data(), kChestSlots, stone), 5);
    MbReset();
}

TEST(Factory, AFullDestinationLeavesItemsInTheSource) { // (#1695)
    LoadRecipes();
    MbReset();
    const int stone = tables.item("stone");
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Macerator }, { kTube1 }));
    PlotSim& ps = *FindPlot(9, 7);
    Machine& a = ps.machines[ps.byPart.at(0)];
    Machine& b = ps.machines[ps.byPart.at(1)];
    AddItems(a.in.data(), kChestSlots, stone, 200);
    long long made = 0; int active = 0;
    for (int t = 0; t < 600; ++t) TickPlot(ps, 1, made, active);
    const int left = CountItems(a.in.data(), kChestSlots, stone), in = CountItems(b.in.data(), kSlots, stone);
    EXPECT_EQ(in, kFeedMax) << "the unpowered macerator keeps a buffer";
    EXPECT_EQ(left + InTubes(ps) + in, 200) << "nothing lost";
    EXPECT_GT(left, 100) << "with nowhere to go the items wait at the source";
    EXPECT_TRUE(ps.tubes[0].asleep);
    MbReset();
}

// Saved mid-transit and loaded, the tubes go on as if never saved; the filter is the run's (the layout's), not the sim's.
TEST(Factory, TubeItemsSaveAndLoadMidTransit) { // (#1695)
    LoadRecipes();
    MbReset();
    const int stone = tables.item("stone"), dirt = tables.item("dirt");
    const LayoutMsg L = BeltLayout(kThreeChests, SplitTubes());
    ApplyLayout(L);
    PlotSim* ps = FindPlot(9, 7);
    AddItems(ps->machines[ps->byPart.at(0)].in.data(), kChestSlots, stone, 40);
    AddItems(ps->machines[ps->byPart.at(0)].in.data(), kChestSlots, dirt, 40);
    long long made = 0; int active = 0;
    for (int t = 0; t < 11; ++t) TickPlot(*ps, 1, made, active);
    ASSERT_GT(InTubes(*ps), 0);
    auto checks = [](PlotSim& p) {
        std::vector<uint32_t> out;
        for (size_t i = 0; i < p.tubes.size(); ++i) { out.push_back(Tube_Checksum(p.tubes[i])); out.push_back((uint32_t)p.tubeSrcRR[i]); }
        return out;
    };
    const std::vector<uint32_t> before = checks(*ps);
    const std::vector<std::string> lines = SaveAndRead();
    int tubeLines = 0;
    for (const std::string& s : lines) { tubeLines += s.rfind("t 7 ", 0) == 0; EXPECT_NE(s.rfind("b ", 0), 0u) << s; }
    EXPECT_GT(tubeLines, 0);
    for (int t = 0; t < 600; ++t) TickPlot(*ps, 1, made, active);
    const int b = CountItems(ps->machines[ps->byPart.at(1)].in.data(), kChestSlots, stone);
    const int c = CountItems(ps->machines[ps->byPart.at(2)].in.data(), kChestSlots, dirt);
    EXPECT_EQ(b, 40);
    EXPECT_EQ(c, 40);

    MbReset();
    Factory::LoadSaved(9, lines);
    EXPECT_EQ(SaveAndRead(), lines) << "a save before the plot's first layout writes them back as read";
    ApplyLayout(L);
    ps = FindPlot(9, 7);
    ASSERT_TRUE(ps);
    EXPECT_EQ(checks(*ps), before) << "every item, destination and cursor where it was";
    for (int t = 0; t < 600; ++t) TickPlot(*ps, 1, made, active);
    EXPECT_EQ(CountItems(ps->machines[ps->byPart.at(1)].in.data(), kChestSlots, stone), b);
    EXPECT_EQ(CountItems(ps->machines[ps->byPart.at(2)].in.data(), kChestSlots, dirt), c);
    MbReset();
}

TEST(Factory, TubeItemsAnOlderSaveWroteAsBeltLinesLoadIntoTheTube) { // (#1695)
    LoadRecipes();
    MbReset();
    Factory::LoadSaved(9, { "b 7 1 stone 100 stone 16" });
    refunds.clear();
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest }, { kTube1 }));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(InTubes(ps), 2);
    EXPECT_EQ(ps.tubes[0].packets[0].dest, 1) << "a destination is chosen on load";
    long long made = 0; int active = 0;
    for (int t = 0; t < 100; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(ps.machines[ps.byPart.at(1)].in.data(), kChestSlots, tables.item("stone")), 2);
    EXPECT_TRUE(refunds.empty());
    MbReset();
}

TEST(Factory, ATubeSaveWithNegativeCursorsLoadsThemAsZero) { // (#1695)
    LoadRecipes();
    MbReset();
    Factory::LoadSaved(9, { "t 7 1 -5 -3 stone 100 -1" });
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest }, { kTube1 }));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(InTubes(ps), 1);
    EXPECT_EQ(ps.tubes[0].rr, 0);
    EXPECT_EQ(ps.tubeSrcRR[0], 0);
    MbReset();
}

TEST(Factory, ATubeSaveNamingARunThatIsGoneGivesItsItemsBack) { // (#1695)
    LoadRecipes();
    MbReset();
    Factory::LoadSaved(9, { "t 7 99 0 0 stone 100 1 dirt 16 1" });
    refunds.clear();
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest }, { kTube1 }));
    EXPECT_EQ(InTubes(*FindPlot(9, 7)), 0);
    ASSERT_EQ(refunds.size(), 2u);
    EXPECT_EQ(refunds[0].item, tables.item("stone"));
    EXPECT_EQ(refunds[1].item, tables.item("dirt"));
    EXPECT_EQ(refunds[0].count + refunds[1].count, 2);
    for (const std::string& s : SaveAndRead()) EXPECT_NE(s.rfind("t ", 0), 0u) << "not saved again: " << s;
    MbReset();
}

TEST(Factory, ATubeSaveKeepsAHeldJunctionsWait) { // (#5789)
    LoadRecipes();
    MbReset();
    Factory::LoadSaved(9, { "t 7 1 2:5 0 stone 0 1" });
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest }, { kTube1 }));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(InTubes(ps), 1);
    EXPECT_EQ(ps.tubes[0].rr, 2);
    EXPECT_EQ(ps.tubes[0].wait, 5);
    bool saved = false;
    for (const std::string& s : SaveAndRead()) saved |= s.rfind("t 7 1 2:5 0 ", 0) == 0;
    EXPECT_TRUE(saved);
    MbReset();
}

TEST(Factory, ATubePacketGetsADestinationThatIsBackedUp) { // (#1695)
    LoadRecipes();
    MbReset();
    std::string line = "t 7 1 0 0 stone 0 -1";
    for (int i = 0; i < 13; ++i) line += " stone 16 -1"; // the whole run, front at its end and tail at its start
    Factory::LoadSaved(9, { line });
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest }, { kTube1 }));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(InTubes(ps), 14);
    EXPECT_EQ(ps.tubes[0].tailPos, 0);
    for (const TubePacket& p : ps.tubes[0].packets) EXPECT_EQ(p.dest, 1);
    MbReset();
}

// A machine whose ports are all power ports has no item port: a belt ending on its face is neither fed nor drained by it.
TEST(Factory, ABeltIgnoresAPortThatIsNotAnItemPort) {
    LoadRecipes();
    const std::vector<ConduitPortDef> saved = machineDefs[(int)PartType::Chest].ports;
    std::vector<ConduitPortDef> pw;
    std::string why;
    ASSERT_TRUE(Conduit_ParsePorts("N:power_in E:power_in S:power_in W:power_in", pw, &why)) << why;
    machineDefs[(int)PartType::Chest].ports = pw;
    MbReset();
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest }, { kBelt1 }));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.belts.size(), 1u);
    EXPECT_EQ(ps.belts[0].end, BeltEnd::None);
    EXPECT_TRUE(ps.beltLoads.empty());
    machineDefs[(int)PartType::Chest].ports = saved;
    MbReset();
}

// A machine that declares no ports in machines.txt gets them from its power kind: the four item ports, then the power,
// fluid and rotation ports the kind needs (Conduit_MachinePorts).
TEST(Factory, MachinesGetDefaultPortsByPowerKind) {
    LoadRecipes();
    auto ports = [](PartType t) { return Factory::DeclaredPorts(t); };
    auto kind = [](const std::vector<ConduitPortDef>& p, size_t i) { return (int)p[i].kind; };
    EXPECT_EQ(ports(PartType::Chest).size(), 4u) << "storage: item ports only";
    for (size_t i = 0; i < 4; ++i) EXPECT_EQ(kind(ports(PartType::Chest), i), (int)ConduitPortKind::ItemIn);
    const std::vector<ConduitPortDef> furnace = ports(PartType::Furnace);
    EXPECT_EQ(furnace.size(), 10u) << "eu: item in and power in";
    for (size_t i = 4; i < 10; ++i) EXPECT_EQ(kind(furnace, i), (int)ConduitPortKind::PowerIn);
    const std::vector<ConduitPortDef> generator = ports(PartType::Generator);
    EXPECT_EQ(generator.size(), 10u) << "generator: item in and power out";
    for (size_t i = 4; i < 10; ++i) EXPECT_EQ(kind(generator, i), (int)ConduitPortKind::PowerOut);
    EXPECT_EQ(ports(PartType::Battery).size(), 16u) << "battery: item in, power in and power out";
    const std::vector<ConduitPortDef> boiler = ports(PartType::Boiler);
    EXPECT_EQ(boiler.size(), 16u) << "steam: item in, power out and fluid in";
    EXPECT_EQ(kind(boiler, 4), (int)ConduitPortKind::PowerOut);
    EXPECT_EQ(kind(boiler, 10), (int)ConduitPortKind::FluidIn);
    const std::vector<ConduitPortDef> pump = ports(PartType::WaterPump);
    EXPECT_EQ(pump.size(), 16u) << "eu: item in and power in";
    for (size_t i = 10; i < 16; ++i) EXPECT_EQ(kind(pump, i), (int)ConduitPortKind::FluidOut);
    EXPECT_EQ(ports(PartType::Millstone).size(), 4u) << "rotation: item ports only";
}

// A full machine backs the belt up (nothing lost); the items on it save and load; a re-layout that keeps the run keeps them,
// one that changes it gives them back.
TEST(Factory, ABeltBacksUpSavesAndGivesItsItemsBackWhenChanged) {
    LoadRecipes();
    MbReset();
    const int stone = tables.item("stone");
    const LayoutMsg L = BeltLayout({ PartType::Chest, PartType::Macerator }, { kBelt1 });
    ApplyLayout(L);
    PlotSim* ps = FindPlot(9, 7);
    AddItems(ps->machines[ps->byPart.at(0)].in.data(), kChestSlots, stone, 80);
    long long made = 0; int active = 0;
    for (int t = 0; t < 400; ++t) TickPlot(*ps, 1, made, active);
    auto counts = [&](PlotSim& p) {
        return std::array<int, 3>{ CountItems(p.machines[p.byPart.at(0)].in.data(), kChestSlots, stone), OnBelts(p), CountItems(p.machines[p.byPart.at(1)].in.data(), kSlots, stone) };
    };
    const std::array<int, 3> c = counts(*ps);
    EXPECT_EQ(c[2], kFeedMax) << "the unpowered macerator keeps a buffer";
    EXPECT_EQ(c[1], 14) << "a 3.25-cell belt holds 14 items a quarter cell apart (0 .. 208)";
    EXPECT_EQ(c[0] + c[1] + c[2], 80) << "nothing lost";
    EXPECT_TRUE(ps->belts[0].asleep) << "backed up: it sleeps";
    const uint32_t sum = Belt_Checksum(ps->belts[0]);

    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_belt_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 9);
    rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    std::remove(path.c_str());
    MbReset();
    Factory::LoadSaved(9, lines);
    ApplyLayout(L);
    ps = FindPlot(9, 7);
    ASSERT_TRUE(ps);
    EXPECT_EQ(counts(*ps), c) << "the chest, the belt and the macerator came back";
    EXPECT_EQ(Belt_Checksum(ps->belts[0]), sum) << "every item where it was";

    LayoutMsg same = L; same.version = 2;
    ApplyLayout(same);
    ps = FindPlot(9, 7);
    EXPECT_EQ(Belt_Checksum(ps->belts[0]), sum) << "an unchanged run keeps its items";
    refunds.clear();
    LayoutMsg changed = L; changed.version = 3;
    changed.belts = { BeltRun(1, { { 6, 0, 4 }, { 30, 0, 4 } }) };
    ApplyLayout(changed);
    ps = FindPlot(9, 7);
    int back = 0;
    for (const ItemOut& r : refunds) if (r.item == stone) back += r.count;
    EXPECT_EQ(back, c[1]) << "a changed run gives its items back";
    EXPECT_EQ(OnBelts(*ps), 0);
    EXPECT_EQ(ps->belts[0].end, BeltEnd::None) << "one slot short of the macerator: no end";
    MbReset();
}

TEST(Factory, MachineStateHashSurvivesSaveAndReload) { // (#3699)
    LoadRecipes();
    MbReset();
    const int stone = tables.item("stone");
    const LayoutMsg L = BeltLayout({ PartType::Chest, PartType::Macerator }, { kBelt1 });
    ApplyLayout(L);
    PlotSim* ps = FindPlot(9, 7);
    ASSERT_TRUE(ps);
    const uint64_t built = StateHash(*ps);
    AddItems(ps->machines[ps->byPart.at(0)].in.data(), kChestSlots, stone, 80);
    long long made = 0; int active = 0;
    for (int t = 0; t < 400; ++t) TickPlot(*ps, 1, made, active);
    const uint64_t before = StateHash(*ps);
    EXPECT_NE(before, built) << "items moved, so the machine-state hash changed";
    const std::vector<std::string> lines = SaveAndRead();
    for (int t = 0; t < 200; ++t) TickPlot(*ps, 1, made, active);
    const uint64_t stepped = StateHash(*ps);
    MbReset();
    Factory::LoadSaved(9, lines);
    ApplyLayout(L);
    ps = FindPlot(9, 7);
    ASSERT_TRUE(ps);
    EXPECT_EQ(StateHash(*ps), before) << "machine inventories, progress and belt state survive the round trip";
    for (int t = 0; t < 200; ++t) TickPlot(*ps, 1, made, active);
    EXPECT_EQ(StateHash(*ps), stepped) << "the reloaded plot steps exactly like the original";
    MbReset();
}

// A belt ending on another's side merges into it: both chests' items reach the end chest.
TEST(Factory, ASideBeltMergesIntoAnother) {
    LoadRecipes();
    MbReset();
    const int stone = tables.item("stone"), dirt = tables.item("dirt");
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest, PartType::Chest }, { kBelt2, kBelt1 }));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.belts.size(), 2u);
    EXPECT_EQ(ps.belts[0].id, 1) << "lines in run id order";
    EXPECT_EQ(ps.belts[1].end, BeltEnd::Belt);
    EXPECT_EQ(ps.belts[1].outLine, 0);
    EXPECT_EQ(ps.belts[1].outPos, (20 - 6) * kBeltSub);
    AddItems(ps.machines[ps.byPart.at(0)].in.data(), kChestSlots, stone, 6);
    AddItems(ps.machines[ps.byPart.at(2)].in.data(), kChestSlots, dirt, 6);
    long long made = 0; int active = 0;
    for (int t = 0; t < 600; ++t) TickPlot(ps, 1, made, active);
    const Machine& end = ps.machines[ps.byPart.at(1)];
    EXPECT_EQ(CountItems(end.in.data(), kChestSlots, stone), 6);
    EXPECT_EQ(CountItems(end.in.data(), kChestSlots, dirt), 6);
    EXPECT_EQ(OnBelts(ps), 0);
    MbReset();
}

// (#4877) The per-loader idle flag: a loader whose last scan found nothing is skipped while its line sleeps and its source
// is unchanged. These pin that the flag changes no outcome: the same arrival ticks as before it, and every wake source
// (a source that gains an item, a freed sink, a side merge, a rebuild) still reaches the loader.
namespace {
void Poke(PlotSim& ps, int part, int item, int n) { // put items in a chest the way a player or machine would: add, then mark dirty
    Machine& m = ps.machines[ps.byPart.at(part)];
    AddItems(m.in.data(), kChestSlots, item, n);
    m.dirty = true;
}
int InChest(PlotSim& ps, int part, int item) { return CountItems(ps.machines[ps.byPart.at(part)].in.data(), kChestSlots, item); }
} // namespace

// a) The tick each stone reaches the end chest. Pinned from the code before the flag (origin/staging), unchanged by it.
TEST(Factory, ABeltLoaderIdleFlagKeepsTheArrivalTicks) {
    LoadRecipes();
    MbReset();
    const int stone = tables.item("stone");
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest }, { kBelt1 }));
    PlotSim& ps = *FindPlot(9, 7);
    AddItems(ps.machines[ps.byPart.at(0)].in.data(), kChestSlots, stone, 3);
    long long made = 0; int active = 0;
    std::vector<int> arrive;
    for (int t = 1; t <= 300 && arrive.size() < 3; ++t) {
        TickPlot(ps, 1, made, active);
        while ((int)arrive.size() < InChest(ps, 1, stone)) arrive.push_back(t);
    }
    EXPECT_EQ(arrive, (std::vector<int>{ 36, 39, 42 }));
    MbReset();
}

// (#4877) A conveyor feeds chest M, the source of an idle belt loader: the network moves the item in after this tick's
// dirty pass, so only StepBelts' own look at M.dirty wakes the loader in the same tick (without it: one tick late).
TEST(Factory, AnIdleBeltLoaderLoadsInTheTickItsConveyorFeedsTheSource) {
    LoadRecipes();
    MbReset();
    const ConduitRun out = BeltRun(2, { { 36, 0, 7 }, { 36, 0, 20 }, { 20, 0, 20 }, { 20, 0, 24 } }); // M -> chest D
    LayoutMsg L = BeltLayout({ PartType::Macerator, PartType::Chest, PartType::Chest }, { out });
    L.conveyors = { { 1, 0, 0 }, { 2, 0, 0 }, { 3, 0, 0 } }; // the macerator to chest M
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.itemNets.size(), 1u);
    ASSERT_EQ(ps.beltLoads.size(), 1u);
    ASSERT_EQ(ps.beltLoads[0].second, ps.byPart.at(1)) << "the belt loads from chest M";
    Machine& src = ps.machines[ps.byPart.at(0)];
    const int item = tables.item("glass");
    ASSERT_GE(item, 0);
    ASSERT_FALSE(AcceptsIn(src, item)) << "the conveyor can't take it back";
    long long made = 0; int active = 0;
    for (int t = 0; t < 40; ++t) TickPlot(ps, 1, made, active); // the loader idles, the network banks credit
    ASSERT_EQ(ps.beltLoaderIdle[0], 1);
    ASSERT_TRUE(ps.belts[0].asleep);
    AddItems(src.out, kSlots, item, 1);
    src.dirty = true;
    TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(src.out, kSlots, item), 0) << "the conveyor moved it";
    EXPECT_EQ(InChest(ps, 1, item), 0) << "the loader took it the same tick";
    EXPECT_EQ(OnBelts(ps), 1);
    MbReset();
}

// b) An empty source leaves its loader idle; an item that appears wakes it and is loaded and delivered.
TEST(Factory, AnIdleBeltLoaderLoadsWhenItsSourceGainsAnItem) {
    LoadRecipes();
    MbReset();
    const int stone = tables.item("stone");
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest }, { kBelt1 }));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.beltLoads.size(), 1u);
    ASSERT_EQ(ps.beltLoaderIdle.size(), 1u);
    long long made = 0; int active = 0;
    for (int t = 0; t < 50; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(ps.beltLoaderIdle[0], 1) << "nothing to load: idle";
    EXPECT_TRUE(ps.belts[0].asleep);
    Poke(ps, 0, stone, 2);
    TickPlot(ps, 1, made, active);
    EXPECT_EQ(ps.beltLoaderIdle[0], 0) << "the source changed: scanned again";
    EXPECT_EQ(InChest(ps, 0, stone), 1) << "loaded on the next tick";
    EXPECT_EQ(OnBelts(ps), 1);
    for (int t = 0; t < 300; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(InChest(ps, 1, stone), 2);
    MbReset();
}

// c) A full belt backed up on a full sink: freeing the sink lets the loader fill the line again.
TEST(Factory, ABackedUpBeltLoadsAgainWhenItsSinkIsFreed) {
    LoadRecipes();
    MbReset();
    const int stone = tables.item("stone");
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Macerator }, { kBelt1 }));
    PlotSim& ps = *FindPlot(9, 7);
    AddItems(ps.machines[ps.byPart.at(0)].in.data(), kChestSlots, stone, 80);
    long long made = 0; int active = 0;
    for (int t = 0; t < 400; ++t) TickPlot(ps, 1, made, active);
    ASSERT_TRUE(ps.belts[0].asleep);
    const int left = InChest(ps, 0, stone), onBelt = OnBelts(ps);
    EXPECT_EQ(onBelt, 14) << "backed up";
    for (int t = 0; t < 50; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(InChest(ps, 0, stone), left) << "nothing moves while it is backed up";
    Machine& mac = ps.machines[ps.byPart.at(1)];
    const int used = CountItems(mac.in.data(), kSlots, stone);
    for (Stack& s : mac.in) s = Stack{};
    mac.dirty = true; // the macerator used its input
    for (int t = 0; t < 100; ++t) TickPlot(ps, 1, made, active);
    EXPECT_LT(InChest(ps, 0, stone), left) << "loading resumed";
    EXPECT_EQ(OnBelts(ps) + InChest(ps, 0, stone) + CountItems(mac.in.data(), kSlots, stone) + used, 80) << "nothing lost";
    MbReset();
}

// d) The side line's loader sits idle with an empty chest while the main line sleeps; an item that appears reaches the end
// chest through the merge, and the main line's own loader wakes again after it too.
TEST(Factory, ASideBeltMergeWakesAnIdleLoader) {
    LoadRecipes();
    MbReset();
    const int stone = tables.item("stone"), dirt = tables.item("dirt");
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest, PartType::Chest }, { kBelt2, kBelt1 }));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.belts.size(), 2u);
    ASSERT_EQ(ps.beltLoaderIdle.size(), ps.beltLoads.size());
    long long made = 0; int active = 0;
    for (int t = 0; t < 100; ++t) TickPlot(ps, 1, made, active);
    for (char c : ps.beltLoaderIdle) EXPECT_EQ(c, 1);
    EXPECT_TRUE(ps.belts[0].asleep);
    EXPECT_TRUE(ps.belts[1].asleep);
    Poke(ps, 2, dirt, 4); // the side line's chest
    for (int t = 0; t < 400; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(InChest(ps, 1, dirt), 4) << "merged into the main line and delivered";
    Poke(ps, 0, stone, 4); // the main line's chest, after everything slept again
    for (int t = 0; t < 400; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(InChest(ps, 1, stone), 4);
    EXPECT_EQ(OnBelts(ps), 0);
    MbReset();
}

// e) A rebuild (a changed run) clears the flags: the new loader scans at once, with no dirty source to wake it.
TEST(Factory, ARebuildClearsTheBeltLoaderIdleFlags) {
    LoadRecipes();
    MbReset();
    const int stone = tables.item("stone");
    const LayoutMsg L = BeltLayout({ PartType::Chest, PartType::Chest }, { kBelt1 });
    ApplyLayout(L);
    PlotSim* ps = FindPlot(9, 7);
    long long made = 0; int active = 0;
    for (int t = 0; t < 20; ++t) TickPlot(*ps, 1, made, active);
    ASSERT_EQ(ps->beltLoaderIdle.size(), 1u);
    EXPECT_EQ(ps->beltLoaderIdle[0], 1);
    LayoutMsg changed = L; changed.version = 2;
    changed.belts = { BeltRun(1, { { 6, 0, 4 }, { 30, 0, 4 } }) };
    ApplyLayout(changed);
    ps = FindPlot(9, 7);
    ASSERT_EQ(ps->beltLoads.size(), 1u);
    ASSERT_EQ(ps->beltLoaderIdle.size(), 1u) << "kept in step with the loaders";
    EXPECT_EQ(ps->beltLoaderIdle[0], 0) << "rebuilt: not idle";
    Machine& a = ps->machines[ps->byPart.at(0)];
    AddItems(a.in.data(), kChestSlots, stone, 1);
    a.dirty = false; // nothing marks the source: only the cleared flag lets it load
    TickPlot(*ps, 1, made, active);
    EXPECT_EQ(OnBelts(*ps), 1);
    MbReset();
}

// f) A stack with item data is never moved by a belt: the loader goes idle on it, and still loads a plain stack that
// is in the chest from the start or that arrives later.
TEST(Factory, ABeltLoaderSkipsStacksWithDataAndStillLoadsPlainOnes) {
    LoadRecipes();
    MbReset();
    const int stone = tables.item("stone"), dirt = tables.item("dirt");
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest }, { kBelt1 }));
    PlotSim& ps = *FindPlot(9, 7);
    Machine& a = ps.machines[ps.byPart.at(0)];
    a.in[0].item = stone; a.in[0].count = 1; a.in[0].data = "record";
    a.dirty = true;
    long long made = 0; int active = 0;
    for (int t = 0; t < 50; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(OnBelts(ps), 0) << "a stack with data stays";
    EXPECT_EQ(ps.beltLoaderIdle[0], 1);
    Poke(ps, 0, dirt, 1); // a plain stack beside it
    for (int t = 0; t < 300; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(InChest(ps, 1, dirt), 1) << "the plain stack arrived";
    EXPECT_EQ(InChest(ps, 1, stone), 0);
    EXPECT_EQ(a.in[0].count, 1) << "the data stack never left";
    EXPECT_EQ(a.in[0].data, "record");
    MbReset();
}

namespace {
// The same scenario driven in chunks of `dt` ticks (dt divides 60 and 240): an empty source that gains items at chunk edges, then a long drain.
// Returns the StateHash after every chunk.
std::vector<uint64_t> IdleScenarioHashes(int dt) {
    LoadRecipes();
    MbReset();
    const int stone = tables.item("stone");
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest }, { kBelt1 }));
    PlotSim& ps = *FindPlot(9, 7);
    long long made = 0; int active = 0;
    std::vector<uint64_t> hashes;
    for (int t = 0; t < 420; t += dt) {
        if (t == 60 || t == 240) Poke(ps, 0, stone, 3);
        TickPlot(ps, dt, made, active);
        hashes.push_back(StateHash(ps));
    }
    EXPECT_EQ(InChest(ps, 1, stone), 6) << "dt " << dt;
    MbReset();
    return hashes;
}
} // namespace

// g) A tick of dt > 1 runs the belt step dt times: the end state is the one dt single ticks give.
// h) StateHash after dt = 1 repeated equals dt = N, at every chunk edge they share.
TEST(Factory, BeltSubStepsMatchSingleTicksWithIdleLoaders) {
    const std::vector<uint64_t> one = IdleScenarioHashes(1);
    for (int dt : { 2, 3, 5, 6, 10, 12, 15 }) {
        const std::vector<uint64_t> many = IdleScenarioHashes(dt);
        for (size_t i = 0; i < many.size(); ++i)
            EXPECT_EQ(many[i], one[(i + 1) * dt - 1]) << "dt " << dt << " chunk " << i;
    }
}

// (#1735 PR 4) A client's replica, fed only what the server API gives (a snapshot when it starts watching a running plot,
// then the recorded steps in bundles), matches the plot's belts after every bundle: loads from two chests, a side merge, a
// macerator that backs its belt up and wakes it when it is emptied now and then. A re-layout asks for a new snapshot.
TEST(Factory, AClientsBeltReplicaMatchesThePlotEveryStep) {
    LoadRecipes();
    MbReset();
    auto clearSync = [] { beltWatch.clear(); beltRings.clear(); beltSnaps.clear(); };
    clearSync();
    const LayoutMsg L = BeltLayout({ PartType::Chest, PartType::Macerator, PartType::Chest }, { kBelt2, kBelt1 });
    ApplyLayout(L);
    PlotSim* ps = FindPlot(9, 7);
    AddItems(ps->machines[ps->byPart.at(0)].in.data(), kChestSlots, tables.item("stone"), 300);
    AddItems(ps->machines[ps->byPart.at(2)].in.data(), kChestSlots, tables.item("dirt"), 300);
    long long made = 0; int active = 0;
    for (int t = 0; t < 30; ++t) TickPlot(*ps, 1, made, active); // running before the client comes

    Factory::WatchBelts({ { 9, 7 } });
    BeltSyncSnapshot snap;
    EXPECT_FALSE(Factory::BeltSnapshot(9, 7, snap)) << "asked for";
    PublishBelts(); // the sim thread, between ticks
    ASSERT_TRUE(Factory::BeltSnapshot(9, 7, snap));
    EXPECT_EQ(snap.step, 30);
    BeltReplica rep;
    rep.reset(snap);
    int64_t sent = snap.step;
    int wakes = 0, takes = 0;
    for (int t = 0; t < 900; ++t) {
        if (t % 60 == 59) { Machine& mac = ps->machines[ps->byPart.at(1)]; for (Stack& s : mac.in) s = Stack{}; mac.dirty = true; } // it "used" its input
        TickPlot(*ps, 1, made, active);
        PublishBelts();
        if (t % 3 != 2) continue;
        std::vector<BeltSyncStep> steps; int64_t first = 0; uint32_t sum = 0;
        ASSERT_TRUE(Factory::BeltSteps(9, 7, snap.epoch, sent, 64, steps, first, sum)) << "tick " << t;
        ASSERT_EQ((int)steps.size(), 3);
        for (const BeltSyncStep& s : steps) { wakes += (int)s.wakes.size(); takes += (int)s.takes.size(); }
        rep.push(snap.epoch, first, steps, sum);
        sent = first + (int64_t)steps.size() - 1;
        ASSERT_TRUE(rep.playAll()) << "tick " << t;
        ASSERT_EQ(Belt_PlotChecksum(rep.lines()), Belt_PlotChecksum(ps->belts)) << "tick " << t;
    }
    EXPECT_GT(wakes, 0) << "the macerator woke its belt";
    EXPECT_GT(takes, kFeedMax) << "it took items more than once";

    LayoutMsg again = L; again.version = 2; again.cables.push_back({ 50, 0, 50 }); // (#4870) a layout that differs: an identical one is not re-applied
    ApplyLayout(again);
    ps = FindPlot(9, 7);
    TickPlot(*ps, 1, made, active);
    PublishBelts();
    std::vector<BeltSyncStep> steps; int64_t first = 0; uint32_t sum = 0;
    EXPECT_FALSE(Factory::BeltSteps(9, 7, snap.epoch, sent, 64, steps, first, sum)) << "a new layout: a new snapshot";
    clearSync();
    MbReset();
}

// (#3814) The same for tubes, in a plot with no belt: a split by filter, a destination that fills up (fronts wait and choose
// again) and is emptied now and then. What the replica would draw is what the server draws.
TEST(Factory, AClientsTubeReplicaMatchesThePlotEveryStep) {
    LoadRecipes();
    MbReset();
    auto clearSync = [] { beltWatch.clear(); beltRings.clear(); beltSnaps.clear(); };
    clearSync();
    ApplyLayout(BeltLayout(kThreeChests, SplitTubes()));
    PlotSim* ps = FindPlot(9, 7);
    ASSERT_TRUE(ps->belts.empty());
    AddItems(ps->machines[ps->byPart.at(0)].in.data(), kChestSlots, tables.item("stone"), 300);
    AddItems(ps->machines[ps->byPart.at(0)].in.data(), kChestSlots, tables.item("dirt"), 300);
    long long made = 0; int active = 0;
    for (int t = 0; t < 30; ++t) TickPlot(*ps, 1, made, active);

    Factory::WatchBelts({ { 9, 7 } });
    BeltSyncSnapshot snap;
    EXPECT_FALSE(Factory::BeltSnapshot(9, 7, snap));
    PublishBelts();
    ASSERT_TRUE(Factory::BeltSnapshot(9, 7, snap));
    EXPECT_EQ(snap.step, 30) << "a plot with only tubes counts its steps";
    ASSERT_EQ(snap.tubes.size(), 3u);
    BeltReplica rep;
    rep.reset(snap);
    BeltClient names;
    int64_t sent = snap.step;
    int wakes = 0, loads = 0, sinks = 0, packets = 0;
    for (int t = 0; t < 900; ++t) {
        Machine& side = ps->machines[ps->byPart.at(2)];
        if (t == 100) { for (Stack& s : side.in) s = Stack{ tables.item("coal"), 64 }; side.dirty = true; } // full: dirt backs up
        if (t % 200 == 199) { for (Stack& s : side.in) s = Stack{}; side.dirty = true; }
        TickPlot(*ps, t % 90 < 3 ? 2 : 1, made, active); // (a tick of two steps records two)
        PublishBelts();
        if (t % 3 != 2) continue;
        std::vector<BeltSyncStep> steps; int64_t first = 0; uint32_t sum = 0;
        ASSERT_TRUE(Factory::BeltSteps(9, 7, snap.epoch, sent, 64, steps, first, sum)) << "tick " << t;
        ASSERT_GE((int)steps.size(), 3);
        for (const BeltSyncStep& s : steps) { wakes += (int)s.tubeWakes.size(); loads += (int)s.tubeLoads.size(); sinks += (int)s.tubeSinks.size(); }
        rep.push(snap.epoch, first, steps, sum);
        sent = first + (int64_t)steps.size() - 1;
        ASSERT_TRUE(rep.playAll()) << "tick " << t;
        ASSERT_EQ(Tube_PlotChecksum(rep.tubes()), Tube_PlotChecksum(ps->tubes)) << "tick " << t;
        Factory::BeltPlotView view;
        Factory::ReplicaItems(rep, names, view);
        ASSERT_EQ(view.lines.size(), ps->tubes.size());
        for (const Factory::BeltLineView& l : view.lines) packets += (int)l.pos.size();
    }
    EXPECT_GT(wakes, 0);
    EXPECT_GT(loads, 0);
    EXPECT_GT(sinks, 0);
    EXPECT_GT(packets, 0) << "the replica has packets to draw";
    clearSync();
    MbReset();
}

// (#3814) A plot with more tubes than the sync carries: its belts still replay, with no drift from the tubes left out.
TEST(Factory, APlotOverTheTubeSyncLimitStillSyncsItsBelts) {
    LoadRecipes();
    MbReset();
    auto clearSync = [] { beltWatch.clear(); beltRings.clear(); beltSnaps.clear(); };
    clearSync();
    std::vector<ConduitRun> runs = { kBelt1 };
    for (int i = 0; i <= (int)kTubeSyncMaxLines; ++i) runs.push_back(TubeRun(2 + i, { { 0, 0, 40 + 4 * i }, { 8, 0, 40 + 4 * i } }));
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest }, runs));
    PlotSim* ps = FindPlot(9, 7);
    ASSERT_GT(ps->tubes.size(), (size_t)kTubeSyncMaxLines);
    AddItems(ps->machines[ps->byPart.at(0)].in.data(), kChestSlots, tables.item("stone"), 40);
    long long made = 0; int active = 0;
    Factory::WatchBelts({ { 9, 7 } });
    BeltSyncSnapshot snap;
    EXPECT_FALSE(Factory::BeltSnapshot(9, 7, snap));
    PublishBelts();
    ASSERT_TRUE(Factory::BeltSnapshot(9, 7, snap));
    EXPECT_TRUE(snap.tubes.empty());
    ASSERT_EQ(snap.lines.size(), 1u);
    BeltReplica rep;
    rep.reset(snap);
    for (int t = 0; t < 60; ++t) { TickPlot(*ps, 1, made, active); PublishBelts(); }
    std::vector<BeltSyncStep> steps; int64_t first = 0; uint32_t sum = 0;
    ASSERT_TRUE(Factory::BeltSteps(9, 7, snap.epoch, snap.step, 64, steps, first, sum));
    ASSERT_EQ((int)steps.size(), 60);
    EXPECT_EQ(sum, Belt_PlotChecksum(ps->belts)) << "the tubes are not mixed in";
    rep.push(snap.epoch, first, steps, sum);
    EXPECT_TRUE(rep.playAll());
    clearSync();
    MbReset();
}

// (#3699) The per-region table: one entry per plot, sorted by (body, plot); the same layout on two plots hashes the
// same, and a machine change moves only its own plot's entry.
TEST(Factory, RegionHashesAreSortedPerPlotAndCatchAMachineChange) {
    LoadRecipes();
    MbReset();
    ApplyLayout(BeltLayout({ PartType::Chest }, {})); // body 9, plot 7
    LayoutMsg other = BeltLayout({ PartType::Chest }, {});
    other.body = 9; other.plot = 8;
    ApplyLayout(other);
    auto table = Factory::RegionHashes();
    ASSERT_EQ(table.size(), 2u);
    ASSERT_EQ(table[0].first, (std::pair<uint64_t, uint32_t>{ 9, 7 }));
    ASSERT_EQ(table[1].first, (std::pair<uint64_t, uint32_t>{ 9, 8 }));
    EXPECT_EQ(table[0].second, table[1].second) << "the same layout hashes the same; the keys differ";
    const uint64_t h0 = table[0].second, h1 = table[1].second;
    PlotSim& ps = *FindPlot(9, 7);
    AddItems(ps.machines[ps.byPart.at(0)].in.data(), kChestSlots, tables.item("stone"), 10);
    table = Factory::RegionHashes();
    EXPECT_NE(table[0].second, h0) << "a machine changed moves its plot's checksum";
    EXPECT_EQ(table[1].second, h1) << "and not another plot's";
    MbReset();
}

TEST(Factory, PlotRegionOfFloorsSectionKeys) {
    EXPECT_EQ(Plot_RegionOf({ 0, 0, 0 }), (Int3{ 0, 0, 0 }));
    EXPECT_EQ(Plot_RegionOf({ 3, 4, -1 }), (Int3{ 0, 1, -1 }));
    EXPECT_EQ(Plot_RegionOf({ 4, 4, 4 }), (Int3{ 1, 1, 1 }));
    EXPECT_EQ(Plot_RegionOf({ -5, -1, 0 }), (Int3{ -2, -1, 0 }));
    EXPECT_EQ(Plot_RegionOf({ 15, 16, -4 }), (Int3{ 3, 4, -1 }));
    EXPECT_EQ(Plot_RegionOfCell({ 0, 0, 0 }), (Int3{ 0, 0, 0 }));
    EXPECT_EQ(Plot_RegionOfCell({ 63, 0, 0 }), (Int3{ 0, 0, 0 }));
    EXPECT_EQ(Plot_RegionOfCell({ 64, 0, 0 }), (Int3{ 1, 0, 0 }));
    EXPECT_EQ(Plot_RegionOfCell({ -1, 0, 0 }), (Int3{ -1, 0, 0 }));
}

TEST(Factory, ChestFoodAgesAndTurnsToRotAndSurvivesTheSave) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    const LayoutMsg layout = OracleLayout(5, { { PartType::Chest, 0, 0 } }, {}, {});
    ApplyLayout(layout);
    PlotSim* ps = FindPlot(9, 5);
    ASSERT_TRUE(ps);
    Machine& chest = ps->machines[0];
    const int meat = tables.item("raw_meat"), rot = tables.item("rot");
    int b = 0;
    // Pin freshLeft, tick, check decay (3 * 1 = 3)
    InsertInto(chest, meat, 4, false, b);
    ps->machines[0].in[0].freshLeft = 3000;
    long long made = 0; int active = 0;
    TickPlot(*ps, 1, made, active);
    EXPECT_EQ(ps->machines[0].in[0].freshLeft, 2997);
    // Pin freshLeft = 2, tick -> becomes rot
    ps->machines[0].in[0].freshLeft = 2;
    TickPlot(*ps, 1, made, active);
    EXPECT_EQ(ps->machines[0].in[0].item, rot);
    EXPECT_EQ(ps->machines[0].in[0].freshLeft, -1);
    // Lazy fill: fresh meat with no freshLeft gets filled to kTicksPerDay * days
    ps->machines[0].in[0] = Stack{};
    InsertInto(chest, meat, 2, false, b);
    TickPlot(*ps, 1, made, active);
    EXPECT_EQ(ps->machines[0].in[0].freshLeft, 288000); // raw_meat 4 days, lazy fill
    // Save round trip
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_fresh_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 9);
    rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    std::remove(path.c_str());
    bool foundFr = false;
    for (const std::string& l : lines) if (l.find(" fr 0 ") != std::string::npos) foundFr = true;
    EXPECT_TRUE(foundFr) << "saved line contains fr 0";
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    Factory::LoadSaved(9, lines);
    ApplyLayout(layout);
    ps = FindPlot(9, 5);
    ASSERT_TRUE(ps);
    EXPECT_EQ(ps->machines[0].in[0].freshLeft, 288000);
    plots.clear(); plotIndexDirty = true;
}

TEST(Factory, ChestFoodAgesInSummaryAndOnReturn) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    const LayoutMsg layout = OracleLayout(5, { { PartType::Chest, 0, 0 } }, {}, {});
    ApplyLayout(layout);
    PlotSim* ps = FindPlot(9, 5);
    ASSERT_TRUE(ps);
    Machine& chest = ps->machines[0];
    const int meat = tables.item("raw_meat"), rot = tables.item("rot");
    int b = 0;
    InsertInto(chest, meat, 4, false, b);
    ps->machines[0].in[0].freshLeft = 3000;
    ps->mode = PlotSim::Mode::Summary; ps->lastAdvance = 0;
    AdvanceSummary(*ps, 0, 10);
    EXPECT_EQ(ps->machines[0].in[0].freshLeft, 2970); // decay 3 * 10
    ps->lastAdvance = 10;
    SetNear(*ps, true, 20); // catch-up ages 10..20
    EXPECT_EQ(ps->machines[0].in[0].freshLeft, 2940);
    long long made = 0; int active = 0;
    TickPlot(*ps, 1, made, active);
    EXPECT_EQ(ps->machines[0].in[0].freshLeft, 2937); // only the one near tick aged
    ps->machines[0].in[0] = Stack{};
    InsertInto(chest, meat, 4, false, b);
    ps->machines[0].in[0].freshLeft = -1;
    AdvanceSummary(*ps, 20, 30);
    EXPECT_EQ(ps->machines[0].in[0].freshLeft, 288000); // raw_meat 4 days, lazy fill, no decay
    ps->machines[0].in[0].freshLeft = 5;
    AdvanceSummary(*ps, 30, 32);
    EXPECT_EQ(ps->machines[0].in[0].item, rot);
    EXPECT_EQ(ps->machines[0].in[0].freshLeft, -1);
    plots.clear(); plotIndexDirty = true;
}

TEST(Factory, SkipTicksDoesNotAgeSummaryChestFood) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    const LayoutMsg layout = OracleLayout(5, { { PartType::Chest, 0, 0 } }, {}, {});
    ApplyLayout(layout);
    PlotSim* ps = FindPlot(9, 5);
    ASSERT_TRUE(ps);
    Machine& chest = ps->machines[0];
    int b = 0;
    InsertInto(chest, tables.item("raw_meat"), 4, false, b);
    ps->machines[0].in[0].freshLeft = 3000;
    const long long savedTickCount = tickCount, savedTicksTaken = ticksTaken;
    tickCount = 0; ticksTaken = 0;
    ps->mode = PlotSim::Mode::Summary; ps->lastAdvance = 0;
    Factory::SkipTicks(10);
    AdvanceSummary(*ps, 0, 10);
    EXPECT_EQ(ps->machines[0].in[0].freshLeft, 3000); // paused ticks do not age
    Factory::SkipTicks(5);
    AdvanceSummary(*ps, 10, 20);
    EXPECT_EQ(ps->machines[0].in[0].freshLeft, 2985); // only the 5 real ticks aged: 3*5
    AdvanceSummary(*ps, 20, 25);
    EXPECT_EQ(ps->machines[0].in[0].freshLeft, 2970);
    ps->lastAdvance = 25;
    Factory::SkipTicks(10);
    SetNear(*ps, true, 35);
    EXPECT_EQ(ps->machines[0].in[0].freshLeft, 2970); // going near right after a pause ages no paused ticks
    long long made = 0; int active = 0;
    TickPlot(*ps, 1, made, active);
    EXPECT_EQ(ps->machines[0].in[0].freshLeft, 2967);
    tickCount = savedTickCount; ticksTaken = savedTicksTaken;
    plots.clear(); plotIndexDirty = true;
}

// (#3802) Freshness rides chest transfers through the factory messages.
TEST(Factory, ChestRoundTripKeepsFreshness) {
    LoadRecipes();
    Factory::Start();
    { LayoutMsg L{}; L.body = 12; L.plot = 2; L.version = 1;
      std::vector<Int3> cells;
      for (int dz = 0; dz < 2; ++dz) for (int dy = 0; dy < 2; ++dy) for (int dx = 0; dx < 2; ++dx) cells.push_back({ dx, dy, dz });
      L.machines.push_back({ 0, PartType::Chest }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
      std::lock_guard<std::mutex> q(queueMutex); layoutQueue.push_back(L); }
    Factory::WaitTicks(2);
    { std::lock_guard<std::mutex> v(viewMutex); results.clear(); }
    Factory::InsertSlot(12, 2, 0, "raw_meat", 2, 0, 0, 0, {}, 3000);
    Factory::WaitTicks(2);
    Factory::TakeSlot(12, 2, 0, 0, 0); // (body, plot, part, slot, which=0 inputs)
    Factory::WaitTicks(2);
    int64_t f = -2; int found = 0;
    { std::lock_guard<std::mutex> v(viewMutex); for (const ItemOut& r : results) if (tables.name(r.item & ~kHotItem) == "raw_meat") { f = r.fresh; ++found; } }
    EXPECT_EQ(found, 1);
    EXPECT_GE(f, 2800) << "the 3000 ticks rode the slot out; chest decay is 3 per tick at most";
    EXPECT_LE(f, 3000) << "not lazy-filled to raw_meat's full 4 days (288000), not untracked (-1)";
    Factory::Stop();
    plots.clear(); plotIndexDirty = true;
    { std::lock_guard<std::mutex> v(viewMutex); results.clear(); }
}

// (#3802) A kind-0 insert carries the stack's freshness; merging stacks of different ages
// averages by amount (never the younger stack's age).
TEST(Factory, ChestInsertKeepsFreshness) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    const LayoutMsg layout = OracleLayout(5, { { PartType::Chest, 0, 0 } }, {}, {});
    ApplyLayout(layout);
    PlotSim* ps = FindPlot(9, 5);
    ASSERT_TRUE(ps);
    const int meat = tables.item("raw_meat");
    int b = 0;
    InsertInto(ps->machines[0], meat, 1, false, b, 2500);
    EXPECT_EQ(ps->machines[0].in[0].freshLeft, 2500) << "the insert's freshness lands on the new stack";
    InsertInto(ps->machines[0], meat, 1, false, b, 5000);
    EXPECT_EQ(ps->machines[0].in[0].freshLeft, 3750) << "(2500*1 + 5000*1) / 2, weighted by amount";
    InsertInto(ps->machines[0], meat, 1, false, b, -1);
    EXPECT_EQ(ps->machines[0].in[0].freshLeft, 3750) << "an untracked insert keeps the tracked stack's age";
    plots.clear(); plotIndexDirty = true;
}

TEST(FactoryView, ChestFreshnessReachesThePublishedView) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    const LayoutMsg layout = OracleLayout(5, { { PartType::Chest, 0, 0 } }, {}, {});
    ApplyLayout(layout);
    PlotSim* ps = FindPlot(9, 5);
    ASSERT_TRUE(ps);
    int b = 0;
    InsertInto(ps->machines[0], tables.item("raw_meat"), 1, false, b);
    ps->machines[0].in[0].freshLeft = 72000;
    InsertInto(ps->machines[0], tables.item("dirt"), 1, false, b);
    // in[1] keeps default freshLeft = -1
    MachineView v;
    FillView(*ps, 0, v);
    EXPECT_EQ(v.inFresh.size(), v.inSlots.size());
    EXPECT_EQ(v.inFresh[0], 72000) << "the aged stack's ticks reach the view";
    EXPECT_EQ(v.inFresh[1], -1) << "an untracked stack stays -1";
    plots.clear(); plotIndexDirty = true;
}

TEST(Factory, AJoinedClientsWorkRateReadsTheRatesTheHostSent) { // (#4211, #1355)
    Factory::SetRemote(true);
    Factory::SetRemoteWorking(7, 2, { 3, 5, 8 });
    Factory::SetRemoteWorkRates(7, 2, { 3, 5, 8 }, { 100, 50, 0 });
    EXPECT_FLOAT_EQ(Factory::WorkRate(7, 2, 3), 1.0f); EXPECT_FLOAT_EQ(Factory::WorkRate(7, 2, 5), 0.5f); EXPECT_FLOAT_EQ(Factory::WorkRate(7, 2, 8), 0.0f);
    EXPECT_FLOAT_EQ(Factory::WorkRate(7, 2, 9), 1.0f); EXPECT_FLOAT_EQ(Factory::WorkRate(7, 3, 3), 1.0f); // not working / another plot: full speed
    Factory::SetRemoteWorking(7, 2, { 5 }); Factory::SetRemoteWorkRates(7, 2, { 5 }, { 25, 70 }); // extra rate dropped
    EXPECT_FLOAT_EQ(Factory::WorkRate(7, 2, 5), 0.25f); EXPECT_FLOAT_EQ(Factory::WorkRate(7, 2, 3), 1.0f); // old rate gone
    Factory::SetRemote(false);
}

// (#3001) A loaded recipe index is checked against the machine it lands on: out of range or another machine's recipe loads
// as none; a valid index of that machine's own stays.
TEST(Factory, LoadedRecipeIndexIsCheckedOnLoad) {
    LoadRecipes(); plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear();
    const LayoutMsg layout = OracleLayout(3, { { PartType::Macerator, 0, 0 } }, {}, {}); ApplyLayout(layout); PlotSim* ps = FindPlot(9, 3); ASSERT_TRUE(ps);
    int mac = -1, other = -1; // (the first macerator's recipe, and the first of another machine's)
    for (int i = 0; i < (int)tables.recipes.size(); ++i) {
        if (mac < 0 && tables.recipes[i].machine == PartType::Macerator) mac = i;
        if (other < 0 && tables.recipes[i].machine != PartType::Macerator) other = i;
    }
    ASSERT_GE(mac, 0); ASSERT_GE(other, 0);
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear(); // out of range
    Factory::LoadSaved(9, { "m 3 0 " + std::to_string((int)tables.recipes.size() + 5) + " 0 0 0 0 0" });
    ApplyLayout(layout); ps = FindPlot(9, 3); ASSERT_TRUE(ps);
    EXPECT_EQ(ps->machines[ps->byPart.at(0)].recipe, -1);
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear(); // another machine's recipe
    Factory::LoadSaved(9, { "m 3 0 " + std::to_string(other) + " 0 0 0 0 0" });
    ApplyLayout(layout); ps = FindPlot(9, 3); ASSERT_TRUE(ps);
    EXPECT_EQ(ps->machines[ps->byPart.at(0)].recipe, -1);
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear(); // its own machine's recipe
    Factory::LoadSaved(9, { "m 3 0 " + std::to_string(mac) + " 0 0 0 0 0" });
    ApplyLayout(layout); ps = FindPlot(9, 3); ASSERT_TRUE(ps);
    EXPECT_EQ(ps->machines[ps->byPart.at(0)].recipe, mac);
    plots.clear(); plotIndexDirty = true;
}

// (#5871) -1 is a saved machine with no recipe: it loads as none without reading the recipe table (game_tests_san sees the
// read before the table).
TEST(Factory, ASavedMachineWithNoRecipeLoadsAsNone) {
    LoadRecipes(); plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear();
    const LayoutMsg layout = OracleLayout(3, { { PartType::Macerator, 0, 0 } }, {}, {});
    for (const int saved : { -1, -2 }) {
        plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear();
        Factory::LoadSaved(9, { "m 3 0 " + std::to_string(saved) + " 0 0 0 0 0" });
        ApplyLayout(layout);
        PlotSim* ps = FindPlot(9, 3); ASSERT_TRUE(ps);
        EXPECT_EQ(ps->machines[ps->byPart.at(0)].recipe, -1) << saved;
    }
    plots.clear(); plotIndexDirty = true;
}

// (#5867) a removed part keeps its slot with type Count, and the waterworks scan asks about every slot.
TEST(Factory, ARemovedPartsSlotTakesNoWater) {
    EXPECT_FALSE(Factory::TakesWater(PartType::Count));
}

TEST(Factory, FractionalInsertsKeepFreshness) {
    LoadRecipes();
    Factory::Start();
    {
        LayoutMsg L{};
        L.body = 12; L.plot = 4; L.version = 1;
        const PartType types[2] = { PartType::Chest, PartType::Macerator };
        for (int i = 0; i < 2; ++i) {
            std::vector<Int3> cells;
            for (int dz = 0; dz < 2; ++dz) for (int dy = 0; dy < 2; ++dy) for (int dx = 0; dx < 2; ++dx) cells.push_back({ i * 3 + dx, dy, dz });
            L.machines.push_back({ i, types[i] }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
        }
        std::lock_guard<std::mutex> q(queueMutex);
        layoutQueue.push_back(L);
    }
    Factory::WaitTicks(2);
    { std::lock_guard<std::mutex> v(viewMutex); results.clear(); }

    Factory::Insert(12, 4, 0, "raw_meat", 0, 0, 50, {}, 100000);
    Factory::Insert(12, 4, 0, "raw_meat", 0, 0, 50, {}, 80000);
    Factory::WaitTicks(3);
    Factory::View(12, 4, 0); Factory::WaitTicks(2);
    const MachineView v = Factory::View(12, 4, 0);
    ASSERT_GE(v.inSlots.size(), 1u);
    EXPECT_LE(v.inFresh[0], 95000) << "not lazy-filled to 288000";
    EXPECT_GE(v.inFresh[0], 88000) << "not the sender's 80000 alone";
    { std::lock_guard<std::mutex> vv(viewMutex); results.clear(); }
    Factory::Insert(12, 4, 1, "raw_meat", 0, 0, 50, {}, 100000);
    Factory::WaitTicks(2);
    int64_t f = -2;
    { std::lock_guard<std::mutex> vv(viewMutex); for (const ItemOut& r : results) if (tables.name(r.item & ~kHotItem) == "raw_meat") f = r.fresh; }
    EXPECT_GE(f, 99000) << "leftover carried its 100000 ticks";

    Factory::Stop();
    plots.clear(); plotIndexDirty = true;
    { std::lock_guard<std::mutex> l(viewMutex); results.clear(); }
}

// (#3001) The first output name of a recipe is saved beside its index, and on load the index is checked against that name:
// if it no longer matches, the recipe is dropped.
TEST(Factory, SavedRecipeNameChecksTheIndexOnLoad) {
    LoadRecipes(); plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear();
    const LayoutMsg layout = OracleLayout(3, { { PartType::Macerator, 0, 0 } }, {}, {});
    ApplyLayout(layout);
    PlotSim* ps = FindPlot(9, 3);
    ASSERT_TRUE(ps);
    int mac = -1;
    for (int i = 0; i < (int)tables.recipes.size(); ++i) {
        if (mac < 0 && tables.recipes[i].machine == PartType::Macerator) mac = i;
    }
    ASSERT_GE(mac, 0);
    const std::string firstOut = tables.name(tables.recipes[mac].out[0].item);
    ASSERT_FALSE(firstOut.empty());
    ps->machines[ps->byPart.at(0)].recipe = mac;
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_recipe_name_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 9);
    rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    std::remove(path.c_str());
    int withRn = 0;
    for (const std::string& l : lines) withRn += l.find(" rn " + firstOut) != std::string::npos;
    EXPECT_EQ(withRn, 1);
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear();
    Factory::LoadSaved(9, lines);
    ApplyLayout(layout);
    ps = FindPlot(9, 3);
    ASSERT_TRUE(ps);
    EXPECT_EQ(ps->machines[ps->byPart.at(0)].recipe, mac);
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); refunds.clear();
    Factory::LoadSaved(9, { "m 3 0 " + std::to_string(mac) + " 0 0 0 0 0 rn dirt" });
    ApplyLayout(layout);
    ps = FindPlot(9, 3);
    ASSERT_TRUE(ps);
    EXPECT_EQ(ps->machines[ps->byPart.at(0)].recipe, -1);
    plots.clear(); plotIndexDirty = true;
}

// (#4875) The per-status tick counters: every machine adds dt to its kind's row at its status, every tick, asleep or not
// (pinned from the old per-machine map lookup).
TEST(Factory, StatusTicksCountEveryMachineEveryTickByKindAndStatus) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    ApplyLayout(OracleLayout(2, { { PartType::Generator, 0, 0 }, { PartType::Macerator, 3, 0 }, { PartType::Macerator, 6, 0 } }, {}, Row(0, 4, -1)));
    PlotSim& ps = *FindPlot(9, 2);
    long long made = 0; int active = 0;
    for (int t = 0; t < 50; ++t) TickPlot(ps, 1, made, active);
    for (int t = 0; t < 10; ++t) TickPlot(ps, 3, made, active);
    auto total = [&](PartType k) { long long n = 0; for (long long v : ps.stats.statusTicks[(int)k]) n += v; return n; };
    EXPECT_EQ(total(PartType::Generator), 50 + 30);
    EXPECT_EQ(total(PartType::Macerator), 2 * (50 + 30));
    EXPECT_EQ(ps.stats.statusTicks.size(), 2u) << "only kinds with a machine have a row";
    plots.clear(); plotIndexDirty = true;
}

// (#4875) Full ticks on item nets that sleep and wake (chest -> macerator -> chest groups, some short of coal or stone,
// refilled midway): after every tick the status counters match a separate recount of the machines' statuses.
TEST(Factory, StatusTicksMatchARecountOverSleepingAndWakingNets) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    constexpr int kGroups = 6;
    std::vector<OraclePart> parts;
    std::vector<Int3> conveyors, cables;
    for (int g = 0; g < kGroups; ++g) {
        const int z = g * 6;
        parts.push_back({ PartType::Generator, 0, z }); parts.push_back({ PartType::Chest, 3, z });
        parts.push_back({ PartType::Macerator, 6, z }); parts.push_back({ PartType::Chest, 9, z });
        for (const Int3& c : Row(3, 10, z + 2)) conveyors.push_back(c);
        for (const Int3& c : Row(0, 7, z - 1)) cables.push_back(c);
    }
    ApplyLayout(OracleLayout(43, parts, conveyors, cables));
    PlotSim& ps = *FindPlot(9, 43);
    int b = 0;
    auto M = [&](int g, int k) -> Machine& { return ps.machines[ps.byPart.at(g * 4 + k)]; };
    for (int g = 0; g < kGroups; ++g) {
        InsertInto(M(g, 0), tables.item("coal"), g % 3 == 1 ? 1 : 16, true, b);
        InsertInto(M(g, 1), tables.item("stone"), g % 2 == 0 ? 5 : 40, false, b);
    }
    long long made = 0; int active = 0;
    std::map<int, std::array<long long, 8>> want; // nothing writes a status after the count, so a recount here sees the same
    auto step = [&](int dt) {
        TickPlot(ps, dt, made, active);
        for (const Machine& m : ps.machines) want[(int)m.type][StatusSlot(m.status)] += dt;
        ASSERT_EQ(ps.stats.statusTicks, want);
    };
    for (int t = 0; t < 1500; ++t) step(1);
    for (int g = 0; g < kGroups; ++g) { InsertInto(M(g, 0), tables.item("coal"), 4, true, b); InsertInto(M(g, 1), tables.item("stone"), 10, false, b); }
    for (int t = 0; t < 600; ++t) step(1);
    for (int t = 0; t < 40; ++t) step(20);
    EXPECT_GT(made, 0);
    plots.clear(); plotIndexDirty = true;
}

TEST(Factory, ReadSavedJoinsLinesOver4095Chars) { // (#3469)
    const std::string big = "m 1 2 " + std::string(6000, 'x'); // over one 4095-char fgets piece
    FILE* f = tmpfile();
    ASSERT_NE(f, nullptr);
    fprintf(f, "machines 2\n%s\nm 3 4\n", big.c_str());
    fflush(f);
    rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    ASSERT_EQ(lines.size(), 2u);
    EXPECT_EQ(lines[0], big);
    EXPECT_EQ(lines[1], "m 3 4");
}

// (#4876 step 1) The derived region index: every machine sits once, in the region of its origin cell.
TEST(Factory, RegionsCoverEveryMachineExactlyOnce) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    ApplyLayout(OracleLayout(21, { { PartType::Chest, 0, 0 }, { PartType::Chest, 64, 0 }, { PartType::Chest, 200, 0 }, { PartType::Chest, -64, 0 } }, {}, {}));
    PlotSim* ps = FindPlot(9, 21);
    ASSERT_TRUE(ps);
    ASSERT_EQ(ps->regions.size(), 4u);
    EXPECT_EQ(ps->regions[(Int3{ 0, 0, 0 })], (std::vector<int>{ 0 }));
    EXPECT_EQ(ps->regions[(Int3{ 1, 0, 0 })], (std::vector<int>{ 1 }));
    EXPECT_EQ(ps->regions[(Int3{ 3, 0, 0 })], (std::vector<int>{ 2 }));
    EXPECT_EQ(ps->regions[(Int3{ -1, 0, 0 })], (std::vector<int>{ 3 }));
    std::vector<int> all;
    for (const auto& kv : ps->regions) for (int i : kv.second) all.push_back(i);
    std::sort(all.begin(), all.end());
    EXPECT_EQ(all, (std::vector<int>{ 0, 1, 2, 3 }));
    plots.clear(); plotIndexDirty = true;
}

// (#4876 step 1) The region index keys by each machine's origin cell, not by its part index: reversing the layout's machine
// list moves machines between list slots, so every region key stays the same and the machine indices only follow their cell.
TEST(Factory, RegionsStableUnderMachineReorder) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    ApplyLayout(OracleLayout(22, { { PartType::Chest, 0, 0 }, { PartType::Chest, 64, 0 }, { PartType::Chest, 200, 0 } }, {}, {}));
    PlotSim* ps = FindPlot(9, 22);
    ASSERT_TRUE(ps);
    auto snapshot = [](PlotSim& p) { // region key -> its machine indices, ascending
        std::vector<std::pair<Int3, std::vector<int>>> snap;
        for (const auto& kv : p.regions) { std::vector<int> v = kv.second; std::sort(v.begin(), v.end()); snap.push_back({ kv.first, v }); }
        return snap;
    };
    const auto before = snapshot(*ps);
    ASSERT_EQ(before.size(), 3u);
    LayoutMsg L = OracleLayout(22, { { PartType::Chest, 0, 0 }, { PartType::Chest, 64, 0 }, { PartType::Chest, 200, 0 } }, {}, {});
    ASSERT_EQ(L.machines.size(), 3u);
    std::reverse(L.machines.begin(), L.machines.end());
    std::reverse(L.machineCells.begin(), L.machineCells.end());
    std::reverse(L.machineVariant.begin(), L.machineVariant.end());
    std::reverse(L.machineHatch.begin(), L.machineHatch.end());
    std::reverse(L.machineTier.begin(), L.machineTier.end());
    L.version = 2;
    ApplyLayout(L);
    ps = FindPlot(9, 22);
    ASSERT_TRUE(ps);
    // The snapshot of the reordered plot: the same region keys, now holding the machine indices that sit in those cells.
    const auto after = snapshot(*ps);
    EXPECT_EQ(after.size(), before.size());
    for (size_t i = 0; i < std::min(after.size(), before.size()); ++i) {
        EXPECT_EQ(after[i].first, before[i].first) << "the region keys do not move with the machine list";
        EXPECT_EQ(after[i].second, (std::vector<int>{ (int)before.size() - 1 - before[i].second[0] })) << "the machine that moved into that cell takes its index";
    }
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
}

// (#4876 step 1) Derived data only: the region index is out of StateHash and out of the save, so dropping and rebuilding it
// changes neither a plot's hash nor its saved text.
TEST(Factory, RegionsNotHashedNorSaved) {
    LoadRecipes();
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
    ApplyLayout(OracleLayout(23, { { PartType::Chest, 0, 0 }, { PartType::Macerator, 64, 0 } }, {}, {}));
    PlotSim* ps = FindPlot(9, 23);
    ASSERT_TRUE(ps);
    ASSERT_FALSE(ps->regions.empty());
    int b = 0;
    InsertInto(ps->machines[ps->byPart.at(0)], tables.item("stone"), 10, false, b);
    const uint64_t h1 = StateHash(*ps);
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_regions_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 9);
    rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f);
    fclose(f);
    const std::string s1 = [&] { std::string t; for (size_t i = 0; i < lines.size(); ++i) { if (i) t += "\n"; t += lines[i]; } return t; }();
    std::remove(path.c_str());
    ps->regions.clear();
    EXPECT_EQ(StateHash(*ps), h1) << "the index is derived: it is out of the hash";
    f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 9);
    rewind(f);
    const std::vector<std::string> lines2 = Factory::ReadSaved(f);
    fclose(f);
    std::remove(path.c_str());
    const std::string s2 = [&] { std::string t; for (size_t i = 0; i < lines2.size(); ++i) { if (i) t += "\n"; t += lines2[i]; } return t; }();
    EXPECT_EQ(s2, s1) << "the index is derived: it is out of the save";
    RebuildRegions(*ps);
    EXPECT_EQ(StateHash(*ps), h1) << "rebuilding the index changes nothing the hash sees";
    f = fopen(path.c_str(), "w+");
    ASSERT_TRUE(f);
    Factory::Save(f, 9);
    rewind(f);
    const std::vector<std::string> lines3 = Factory::ReadSaved(f);
    fclose(f);
    std::remove(path.c_str());
    const std::string s3 = [&] { std::string t; for (size_t i = 0; i < lines3.size(); ++i) { if (i) t += "\n"; t += lines3[i]; } return t; }();
    EXPECT_EQ(s3, s1) << "and RebuildRegions leaves the save as it was";
    plots.clear(); plotIndexDirty = true; pendingStates.clear(); pendingBelts.clear(); depositLeft.clear(); refunds.clear();
}

// (#3361) Cooking: the food a player put on a campfire is reported as theirs when it is done, at their speed; food that
// nobody put there by hand (as a belt's) is nobody's.
TEST(Factory, CampfireCookBelongsToWhoStartedIt) {
    LoadRecipes();
    Factory::Start();
    {
        LayoutMsg L{};
        L.body = 13; L.plot = 1; L.version = 1;
        for (int i = 0; i < 2; ++i) {
            std::vector<Int3> cells;
            for (int dz = 0; dz < 2; ++dz) for (int dy = 0; dy < 2; ++dy) for (int dx = 0; dx < 2; ++dx) cells.push_back({ i * 3 + dx, dy, dz });
            L.machines.push_back({ i, PartType::Campfire }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
        }
        std::lock_guard<std::mutex> q(queueMutex);
        layoutQueue.push_back(L);
    }
    Factory::WaitTicks(2);
    { std::lock_guard<std::mutex> v(viewMutex); cookedResults.clear(); }
    Factory::SetCookSpeed(5, 200);
    Factory::Insert(13, 1, 0, "raw_meat", 2, 5);
    Factory::InsertFuel(13, 1, 0, "coal", 4, 9); // fuel under another's food on an unfuelled fire: they set it going
    Factory::Insert(13, 1, 1, "oak_log", 1, 5);  // charcoal is not cooking
    Factory::WaitTicks(2);
    {
        std::lock_guard<std::mutex> lock(simMutex);
        PlotSim* p = FindPlot(13, 1);
        ASSERT_TRUE(p);
        const Machine& m = p->machines[p->byPart.at(0)];
        EXPECT_EQ(m.cook, 9u);
        EXPECT_EQ(m.cookLeft, 2);
        EXPECT_EQ(p->machines[p->byPart.at(1)].cookLeft, 0);
    }
    Factory::SetFire(13, 1, 0, false, 9);
    Factory::SetFire(13, 1, 0, true, 5); // relit by the loader: their cook, at their speed
    Factory::WaitTicks(2);
    {
        std::lock_guard<std::mutex> lock(simMutex);
        const Machine& m = FindPlot(13, 1)->machines[FindPlot(13, 1)->byPart.at(0)];
        EXPECT_EQ(m.cook, 5u);
        EXPECT_EQ(m.cookPct, 200);
    }
    Factory::WaitTicks(300); // 2 x 250 recipe ticks, at twice the speed
    Factory::Stop();
    int made = 0;
    {
        std::lock_guard<std::mutex> v(viewMutex);
        for (const auto& [to, n] : cookedResults) { EXPECT_EQ(to, 5u); made += n; }
        cookedResults.clear(); results.clear(); madeResults.clear();
    }
    EXPECT_EQ(made, 2);
    plots.clear(); plotIndexDirty = true;
    std::lock_guard<std::mutex> l(cookSpeedMutex);
    cookSpeeds.clear();
}

// (#3361) Belt-fed food stays nobody's: relighting does not claim it, and hand-loaded food taken back is not replaced by it.
TEST(Factory, CampfireBeltFoodPaysNobody) {
    LoadRecipes();
    Factory::Start();
    {
        LayoutMsg L{};
        L.body = 14; L.plot = 1; L.version = 1;
        std::vector<Int3> cells;
        for (int dz = 0; dz < 2; ++dz) for (int dy = 0; dy < 2; ++dy) for (int dx = 0; dx < 2; ++dx) cells.push_back({ dx, dy, dz });
        L.machines.push_back({ 0, PartType::Campfire }); L.machineCells.push_back(cells); L.machineVariant.push_back("");
        std::lock_guard<std::mutex> q(queueMutex);
        layoutQueue.push_back(L);
    }
    Factory::WaitTicks(2);
    const auto belt = [](int count) {
        std::lock_guard<std::mutex> lock(simMutex);
        PlotSim* p = FindPlot(14, 1);
        int buckets = 0;
        InsertInto(p->machines[p->byPart.at(0)], tables.item("raw_meat"), count, false, buckets, -1);
    };
    const auto expect = [](int food, int left) {
        std::lock_guard<std::mutex> lock(simMutex);
        const Machine& m = FindPlot(14, 1)->machines[FindPlot(14, 1)->byPart.at(0)];
        EXPECT_EQ(CookableCount(m), food);
        EXPECT_EQ(m.cookLeft, left);
    };
    belt(2);
    Factory::SetFire(14, 1, 0, false, 5);
    Factory::SetFire(14, 1, 0, true, 5); // relit over belt food
    Factory::WaitTicks(2);
    expect(2, 0);
    Factory::Insert(14, 1, 0, "raw_meat", 3, 5);
    Factory::WaitTicks(2);
    expect(5, 3);
    Factory::TakeSlotToCursor(14, 1, 0, 0, 0, 3, 5); // the loader takes theirs back
    Factory::WaitTicks(2);
    expect(2, 0);
    Factory::Stop();
    {
        std::lock_guard<std::mutex> v(viewMutex);
        results.clear(); cursorResults.clear();
    }
    plots.clear(); plotIndexDirty = true;
}

TEST(Factory, StorageBuildFromFiber) { // (#3815) storage networks are built from Fiber runs
    LoadRecipes();
    const int stone = tables.item("stone");
    auto fiberRun = [] {
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } };
        return r;
    };
    auto layout = [&](const std::vector<PartType>& types) {
        LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1;
        for (size_t i = 0; i < types.size(); ++i) {
            L.machines.push_back({ (int)i, types[i] });
            L.machineCells.push_back({ { (int)i * 2, 0, 0 }, { (int)i * 2 + 1, 0, 0 } });
            L.machineVariant.push_back("");
        }
        L.belts = { fiberRun() };
        return L;
    };
    const std::vector<PartType> types{ PartType::Chest, PartType::StorageInterface, PartType::StorageDrive,
                                       PartType::StorageController, PartType::StorageInterface, PartType::Chest, PartType::Generator };
    MbReset();
    ApplyLayout(layout(types));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.storageNets.size(), 1u);
    EXPECT_EQ(ps.storageCtrl, (std::vector<int>{ 3 }));
    EXPECT_EQ(ps.storageDriveParts, (std::vector<std::vector<int>>{ { 2 } }));
    EXPECT_EQ(ps.storageIfaces, (std::vector<std::pair<int, int>>{ { 0, 1 }, { 0, 4 } }));
    ASSERT_EQ(ps.storageNets[0].drives.size(), 1u);
    EXPECT_EQ(ps.storageNets[0].drives[0].capacity, 65536);
    Storage_Insert(ps.storageNets[0], stone, 3);
    ApplyLayout(layout(types));
    PlotSim& ps2 = *FindPlot(9, 7);
    ASSERT_EQ(ps2.storageNets.size(), 1u);
    EXPECT_EQ(Storage_Count(ps2.storageNets[0], stone), 3);
    MbReset();
    ApplyLayout(layout({ PartType::Chest, PartType::StorageInterface, PartType::StorageDrive }));
    EXPECT_TRUE(FindPlot(9, 7)->storageNets.empty());
    MbReset();
}

TEST(Factory, StorageBentFiberConnectsAndPartnersPrecomputed) { // (#3815) a bent Fiber run connects every machine it touches; partners are precomputed
    LoadRecipes();
    auto fiberRun = [] {
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 4, 0, -1 }, { 108, 0, -1 } };
        return r;
    };
    LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1;
    const std::vector<PartType> types{ PartType::Chest, PartType::StorageInterface, PartType::StorageDrive,
                                       PartType::StorageController, PartType::StorageInterface, PartType::Chest, PartType::Generator };
    for (size_t i = 0; i < types.size(); ++i) {
        L.machines.push_back({ (int)i, types[i] });
        L.machineCells.push_back({ { (int)i * 2, 0, 0 }, { (int)i * 2 + 1, 0, 0 } });
        L.machineVariant.push_back("");
    }
    L.belts = { fiberRun() };
    MbReset();
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.storageNets.size(), 1u);
    EXPECT_EQ(ps.storageCtrl, (std::vector<int>{ 3 }));
    EXPECT_EQ(ps.storageDriveParts, (std::vector<std::vector<int>>{ { 2 } }));
    EXPECT_EQ(ps.storageIfaces, (std::vector<std::pair<int, int>>{ { 0, 1 }, { 0, 4 } }));
    EXPECT_EQ(ps.storagePartners, (std::vector<int>{ 0, 5 })); // iface 1 faces chest 0; iface 4 faces chest 5
    MbReset();
}

TEST(Factory, StoragePlacedPartsBuildNetwork) { // (#3815) storage parts placed in a Plot reach the sim via Sync's IsMachine scan
    LoadRecipes();
    Plot plot;
    const std::vector<PartType> types{ PartType::Chest, PartType::StorageInterface, PartType::StorageDrive,
                                       PartType::StorageController, PartType::StorageInterface, PartType::Chest, PartType::Generator };
    for (size_t i = 0; i < types.size(); ++i) plot.parts.push_back(Part{ types[i], { (int)i * 2, 0, 0 }, 0, 0 });
    ConduitRun fiber; fiber.id = 1; fiber.kind = ConduitKind::Fiber; fiber.material = "fiber"; fiber.size = 1;
    fiber.points = { { 4, 0, -8 }, { 108, 0, -8 } };
    plot.belts = { fiber };
    LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1;
    for (size_t i = 0; i < plot.parts.size(); ++i) {
        const Part& part = plot.parts[i];
        if (!IsMachine(part.type)) continue;
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(part, fp);
        std::vector<Int3> cells;
        for (auto& c : fp) cells.push_back(c.first);
        L.machines.push_back({ (int)i, part.type });
        L.machineCells.push_back(std::move(cells));
        L.machineVariant.push_back("");
    }
    L.belts = plot.belts;
    MbReset();
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.storageNets.size(), 1u);
    EXPECT_EQ(ps.storageCtrl, (std::vector<int>{ 3 }));
    ASSERT_EQ(ps.storageNets[0].drives.size(), 1u);
    MbReset();
}

TEST(Factory, StorageBuildRemovalKeepsDriveContents) { // (#3815) dropping an earlier part must not mis-key the old drives
    LoadRecipes();
    const int stone = tables.item("stone");
    auto fiberRun = [] {
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } };
        return r;
    };
    auto layout = [&](const std::vector<std::pair<int, PartType>>& parts) {
        LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1;
        for (const auto& [part, type] : parts) {
            L.machines.push_back({ part, type });
            L.machineCells.push_back({ { part * 2, 0, 0 }, { part * 2 + 1, 0, 0 } });
            L.machineVariant.push_back("");
        }
        L.belts = { fiberRun() };
        return L;
    };
    MbReset();
    ApplyLayout(layout({ { 0, PartType::Chest }, { 1, PartType::StorageInterface }, { 2, PartType::StorageDrive },
                         { 3, PartType::StorageController }, { 4, PartType::StorageInterface }, { 5, PartType::Chest }, { 6, PartType::Generator } }));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.storageNets.size(), 1u);
    Storage_Insert(ps.storageNets[0], stone, 3);
    // Re-ApplyLayout with part 0 dropped (parts 1..6, same cells/types).
    ApplyLayout(layout({ { 1, PartType::StorageInterface }, { 2, PartType::StorageDrive }, { 3, PartType::StorageController },
                         { 4, PartType::StorageInterface }, { 5, PartType::Chest }, { 6, PartType::Generator } }));
    PlotSim& ps2 = *FindPlot(9, 7);
    ASSERT_EQ(ps2.storageNets.size(), 1u);
    EXPECT_EQ(Storage_Count(ps2.storageNets[0], stone), 3);
    MbReset();
}

TEST(Factory, StorageDriveKeepsContentsWithoutController) { // drive contents belong to the drive part, not the network
    LoadRecipes();
    const int stone = tables.item("stone");
    auto fiberRun = [] {
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } };
        return r;
    };
    auto layout = [&](const std::vector<std::pair<int, PartType>>& parts) {
        LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1;
        for (const auto& [part, type] : parts) {
            L.machines.push_back({ part, type });
            L.machineCells.push_back({ { part * 2, 0, 0 }, { part * 2 + 1, 0, 0 } });
            L.machineVariant.push_back("");
        }
        L.belts = { fiberRun() };
        return L;
    };
    MbReset();
    ApplyLayout(layout({ { 0, PartType::Chest }, { 1, PartType::StorageInterface }, { 2, PartType::StorageDrive },
                         { 3, PartType::StorageController }, { 4, PartType::StorageInterface }, { 5, PartType::Chest }, { 6, PartType::Generator } }));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.storageNets.size(), 1u);
    Storage_Insert(ps.storageNets[0], stone, 3);
    ApplyLayout(layout({ { 0, PartType::Chest }, { 1, PartType::StorageInterface }, { 2, PartType::StorageDrive },
                         { 4, PartType::StorageInterface }, { 5, PartType::Chest }, { 6, PartType::Generator } })); // controller part 3 removed
    PlotSim& psNoCtrl = *FindPlot(9, 7);
    EXPECT_TRUE(psNoCtrl.storageNets.empty());
    ASSERT_EQ(psNoCtrl.driveContents.count(2), 1u);
    EXPECT_EQ(psNoCtrl.driveContents[2].contents[stone], 3);
    ApplyLayout(layout({ { 0, PartType::Chest }, { 1, PartType::StorageInterface }, { 2, PartType::StorageDrive },
                         { 3, PartType::StorageController }, { 4, PartType::StorageInterface }, { 5, PartType::Chest }, { 6, PartType::Generator } })); // controller back
    PlotSim& ps2 = *FindPlot(9, 7);
    ASSERT_EQ(ps2.storageNets.size(), 1u);
    EXPECT_EQ(Storage_Count(ps2.storageNets[0], stone), 3);
    MbReset();
}

TEST(Factory, StorageDriveRemovalRefundsToRemover) {
    LoadRecipes();
    const int stone = tables.item("stone");
    auto fiberRun = [] {
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } };
        return r;
    };
    auto layout = [&](const std::vector<std::pair<int, PartType>>& parts) {
        LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1;
        for (const auto& [part, type] : parts) {
            L.machines.push_back({ part, type });
            L.machineCells.push_back({ { part * 2, 0, 0 }, { part * 2 + 1, 0, 0 } });
            L.machineVariant.push_back("");
        }
        L.belts = { fiberRun() };
        return L;
    };
    MbReset();
    ApplyLayout(layout({ { 0, PartType::Chest }, { 1, PartType::StorageInterface }, { 2, PartType::StorageDrive },
                         { 3, PartType::StorageController }, { 4, PartType::StorageInterface }, { 5, PartType::Chest }, { 6, PartType::Generator } }));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.storageNets.size(), 1u);
    Storage_Insert(ps.storageNets[0], stone, 3);
    LayoutMsg L = layout({ { 0, PartType::Chest }, { 1, PartType::StorageInterface }, { 3, PartType::StorageController },
                           { 4, PartType::StorageInterface }, { 5, PartType::Chest }, { 6, PartType::Generator } });
    L.refundTo = 42;
    ApplyLayout(L); // drive part 2 removed
    ASSERT_EQ(refunds.size(), 1u);
    EXPECT_EQ(refunds[0].item, stone);
    EXPECT_EQ(refunds[0].count, 3);
    EXPECT_EQ(refunds[0].to, 42u);
    PlotSim& ps2 = *FindPlot(9, 7);
    EXPECT_EQ(ps2.driveContents.count(2), 0u);
    MbReset();
}

TEST(Factory, StorageDriveCarriedKeepsContentsNoRefund) {
    LoadRecipes();
    const int stone = tables.item("stone");
    auto fiberRun = [] {
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } };
        return r;
    };
    auto layout = [&](uint32_t plot, const std::vector<std::pair<int, PartType>>& parts) {
        LayoutMsg L{}; L.body = 9; L.plot = plot; L.version = 1;
        for (const auto& [part, type] : parts) {
            L.machines.push_back({ part, type });
            L.machineCells.push_back({ { part * 2, 0, 0 }, { part * 2 + 1, 0, 0 } });
            L.machineVariant.push_back("");
        }
        L.belts = { fiberRun() };
        return L;
    };
    MbReset();
    ApplyLayout(layout(7, { { 2, PartType::StorageDrive }, { 3, PartType::StorageController } }));
    ApplyLayout(layout(8, { { 2, PartType::StorageDrive }, { 3, PartType::StorageController } }));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.storageNets.size(), 1u);
    Storage_Insert(ps.storageNets[0], stone, 3);
    Factory::MoveMachines(9, 7, 9, 8, { 2 });
    std::vector<MoveMachinesMsg> drained;
    { std::lock_guard<std::mutex> q(queueMutex); drained.swap(moveMachinesQueue); }
    ApplyMoveMachines(drained);
    LayoutMsg empty = layout(7, {});
    empty.refundTo = 42;
    ApplyLayout(empty);
    EXPECT_TRUE(refunds.empty());
    ApplyLayout(layout(8, { { 2, PartType::StorageDrive }, { 3, PartType::StorageController } }));
    PlotSim& ps8 = *FindPlot(9, 8);
    ASSERT_EQ(ps8.storageNets.size(), 1u);
    EXPECT_EQ(Storage_Count(ps8.storageNets[0], stone), 3);
    EXPECT_TRUE(refunds.empty());
    MbReset();
}

TEST(Factory, StorageDriveEmptiedByLiftTakesNoInserts) {
    LoadRecipes();
    const int stone = tables.item("stone");
    auto layout = [&](uint32_t plot, const std::vector<std::pair<int, PartType>>& parts) {
        LayoutMsg L{}; L.body = 9; L.plot = plot; L.version = 1;
        for (const auto& [part, type] : parts) {
            L.machines.push_back({ part, type });
            L.machineCells.push_back({ { part * 2, 0, 0 }, { part * 2 + 1, 0, 0 } });
            L.machineVariant.push_back("");
        }
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } };
        L.belts = { r };
        return L;
    };
    MbReset();
    ApplyLayout(layout(7, { { 2, PartType::StorageDrive }, { 3, PartType::StorageController } }));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.storageNets.size(), 1u);
    Storage_Insert(ps.storageNets[0], stone, 3);
    Factory::MoveMachines(9, 7, 9, 8, { 2 });
    std::vector<MoveMachinesMsg> drained;
    { std::lock_guard<std::mutex> q(queueMutex); drained.swap(moveMachinesQueue); }
    ApplyMoveMachines(drained);
    PlotSim& ps2 = *FindPlot(9, 7);
    ASSERT_EQ(ps2.storageNets.size(), 1u);
    EXPECT_EQ(Storage_Insert(ps2.storageNets[0], stone, 5), 0);
    EXPECT_EQ(Storage_Count(ps2.storageNets[0], stone), 0);
    MbReset();
}

TEST(Factory, StorageDriveLiftAndLandSameTickKeepsContents) {
    LoadRecipes();
    const int stone = tables.item("stone");
    auto layout = [&](uint32_t plot) {
        LayoutMsg L{}; L.body = 9; L.plot = plot; L.version = 1;
        L.machines.push_back({ 2, PartType::StorageDrive });
        L.machineCells.push_back({ { 4, 0, 0 }, { 5, 0, 0 } });
        L.machineVariant.push_back("");
        L.machines.push_back({ 3, PartType::StorageController });
        L.machineCells.push_back({ { 6, 0, 0 }, { 7, 0, 0 } });
        L.machineVariant.push_back("");
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } };
        L.belts = { r };
        return L;
    };
    MbReset();
    ApplyLayout(layout(7));
    ApplyLayout(layout(8));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.storageNets.size(), 1u);
    Storage_Insert(ps.storageNets[0], stone, 3);
    Factory::MoveMachines(9, 7, 9, 8, { 2 });
    std::vector<MoveMachinesMsg> drained;
    { std::lock_guard<std::mutex> q(queueMutex); drained.swap(moveMachinesQueue); }
    ApplyMoveMachines(drained);
    Factory::MoveMachines(9, 8, 9, 7, { 2 });
    drained.clear();
    { std::lock_guard<std::mutex> q(queueMutex); drained.swap(moveMachinesQueue); }
    ApplyMoveMachines(drained);
    ApplyLayout(layout(7)); // identical: would be a no-op if the parked drive were ignored
    PlotSim& ps7 = *FindPlot(9, 7);
    ASSERT_EQ(ps7.storageNets.size(), 1u);
    EXPECT_EQ(Storage_Count(ps7.storageNets[0], stone), 3);
    MbReset();
}

TEST(Factory, StorageDriveKeepsContentsAcrossControllerChange) { // contents survive a different controller part
    LoadRecipes();
    const int stone = tables.item("stone");
    auto fiberRun = [] {
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } };
        return r;
    };
    auto layout = [&](const std::vector<std::pair<int, PartType>>& parts) {
        LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1;
        for (size_t i = 0; i < parts.size(); ++i) { // cells by position in the list, so the new part 7 still touches the fiber
            L.machines.push_back({ parts[i].first, parts[i].second });
            L.machineCells.push_back({ { (int)i * 2, 0, 0 }, { (int)i * 2 + 1, 0, 0 } });
            L.machineVariant.push_back("");
        }
        L.belts = { fiberRun() };
        return L;
    };
    MbReset();
    ApplyLayout(layout({ { 0, PartType::Chest }, { 1, PartType::StorageInterface }, { 2, PartType::StorageDrive },
                         { 3, PartType::StorageController }, { 4, PartType::StorageInterface }, { 5, PartType::Chest }, { 6, PartType::Generator } }));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.storageNets.size(), 1u);
    Storage_Insert(ps.storageNets[0], stone, 3);
    ApplyLayout(layout({ { 0, PartType::Chest }, { 1, PartType::StorageInterface }, { 2, PartType::StorageDrive },
                         { 4, PartType::StorageInterface }, { 5, PartType::Chest }, { 6, PartType::Generator }, { 7, PartType::StorageController } })); // new controller part 7, drive still part 2
    PlotSim& ps2 = *FindPlot(9, 7);
    ASSERT_EQ(ps2.storageNets.size(), 1u);
    EXPECT_EQ(Storage_Count(ps2.storageNets[0], stone), 3);
    MbReset();
}

TEST(Factory, StorageDriveClaimedOnceByFirstNetwork) { // a drive touching two sets joins only the first network
    LoadRecipes();
    const int stone = tables.item("stone");
    auto fiberRun = [](int id, int z) {
        ConduitRun r; r.id = id; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, z }, { 108, 0, z } };
        return r;
    };
    auto layout = [&](const std::vector<std::pair<int, PartType>>& parts) {
        LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1;
        for (const auto& [part, type] : parts) {
            L.machines.push_back({ part, type });
            L.machineCells.push_back({ { part * 2, 0, 0 }, { part * 2 + 1, 0, 0 } });
            L.machineVariant.push_back("");
        }
        L.belts = { fiberRun(1, -8), fiberRun(2, 8) };
        return L;
    };
    auto countPart2 = [](const PlotSim& ps) {
        int n = 0;
        for (const auto& driveParts : ps.storageDriveParts)
            for (int part : driveParts) if (part == 2) ++n;
        return n;
    };
    MbReset();
    ApplyLayout(layout({ { 2, PartType::StorageDrive }, { 3, PartType::StorageController }, { 4, PartType::StorageController } }));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.storageNets.size(), 2u);
    EXPECT_EQ(countPart2(ps), 1);
    Storage_Insert(ps.storageNets[0], stone, 3);
    ApplyLayout(layout({ { 2, PartType::StorageDrive }, { 3, PartType::StorageController }, { 4, PartType::StorageController }, { 5, PartType::Generator } }));
    PlotSim& ps2 = *FindPlot(9, 7);
    ASSERT_EQ(ps2.storageNets.size(), 2u);
    EXPECT_EQ(Storage_Count(ps2.storageNets[0], stone), 3);
    int total = 0;
    for (const auto& net : ps2.storageNets) total += Storage_Count(net, stone);
    EXPECT_EQ(total, 3);
    EXPECT_EQ(countPart2(ps2), 1);
    MbReset();
}

TEST(Factory, StorageInterfacePushPull) { // (#3815) chest -> interface -> network -> interface -> macerator, only when powered
    LoadRecipes();
    const int stone = tables.item("stone");
    auto fiberRun = [] {
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } };
        return r;
    };
    auto layout = [&](bool powered) {
        LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1;
        const std::vector<PartType> types{ PartType::Chest, PartType::StorageInterface, PartType::StorageDrive,
                                           PartType::StorageController, PartType::StorageInterface, PartType::Macerator, PartType::Generator };
        for (size_t i = 0; i < types.size(); ++i) {
            L.machines.push_back({ (int)i, types[i] });
            L.machineCells.push_back({ { (int)i * 2, 0, 0 }, { (int)i * 2 + 1, 0, 0 } });
            L.machineVariant.push_back("");
        }
        L.belts = { fiberRun() };
        if (powered) for (int x = 6; x <= 13; ++x) L.cables.push_back({ x, 0, -1 });
        return L;
    };
    auto run = [&](bool powered) {
        MbReset();
        ApplyLayout(layout(powered));
        PlotSim& ps = *FindPlot(9, 7);
        AddItems(ps.machines[0].in.data(), kChestSlots, stone, 5);
        if (powered) { int b = 0; InsertInto(ps.machines[6], tables.item("coal"), 64, true, b); }
        long long made = 0; int active = 0;
        for (int t = 0; t < 20; ++t) TickPlot(ps, 1, made, active);
        const int source = CountItems(ps.machines[0].in.data(), kChestSlots, stone);
        const int inNet = ps.storageNets.empty() ? 0 : Storage_Count(ps.storageNets[0], stone);
        const int inMac = CountItems(ps.machines[5].in.data(), kSlots, stone);
        MbReset();
        return std::tuple<int, int, int>(source, inNet, inMac);
    };
    const auto [source, inNet, inMac] = run(true);
    EXPECT_EQ(source, 0);
    EXPECT_EQ(source + inNet + inMac, 5);
    EXPECT_GT(inMac, 0);
    const auto [usource, uinNet, uinMac] = run(false);
    EXPECT_EQ(usource, 5);
    EXPECT_EQ(uinNet, 0);
    EXPECT_EQ(uinMac, 0);
}
TEST(Factory, StorageUnfuelledGeneratorMovesNothing) { // (#3815) cables + voltage but generator unfuelled: no share, nothing moves
    LoadRecipes();
    const int stone = tables.item("stone");
    MbReset();
    LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1;
    const std::vector<PartType> types{ PartType::Chest, PartType::StorageInterface, PartType::StorageDrive,
                                       PartType::StorageController, PartType::StorageInterface, PartType::Macerator, PartType::Generator };
    for (size_t i = 0; i < types.size(); ++i) {
        L.machines.push_back({ (int)i, types[i] });
        L.machineCells.push_back({ { (int)i * 2, 0, 0 }, { (int)i * 2 + 1, 0, 0 } });
        L.machineVariant.push_back("");
    }
    ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
    r.points = { { 4, 0, -8 }, { 108, 0, -8 } };
    L.belts = { r };
    for (int x = 6; x <= 13; ++x) L.cables.push_back({ x, 0, -1 });
    ApplyLayout(L);
    PlotSim& ps = *FindPlot(9, 7);
    AddItems(ps.machines[0].in.data(), kChestSlots, stone, 5);
    long long made = 0; int active = 0; // machine 6 NOT fuelled (no coal)
    for (int t = 0; t < 20; ++t) TickPlot(ps, 1, made, active);
    EXPECT_EQ(CountItems(ps.machines[0].in.data(), kChestSlots, stone), 5);
    EXPECT_EQ(ps.storageNets.empty() ? 0 : Storage_Count(ps.storageNets[0], stone), 0);
    EXPECT_EQ(CountItems(ps.machines[5].in.data(), kSlots, stone), 0);
    MbReset();
}
TEST(Factory, StorageDriveSaveFullSurvivesSaveLoad) {
    LoadRecipes();
    const int stone = tables.item("stone");
    auto layout = [] {
        LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1;
        L.machines.push_back({ 2, PartType::StorageDrive }); L.machineCells.push_back({ { 4, 0, 0 }, { 5, 0, 0 } }); L.machineVariant.push_back("");
        L.machines.push_back({ 3, PartType::StorageController }); L.machineCells.push_back({ { 6, 0, 0 }, { 7, 0, 0 } }); L.machineVariant.push_back("");
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } }; L.belts = { r };
        return L;
    };
    MbReset();
    ApplyLayout(layout());
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.storageNets.size(), 1u);
    EXPECT_EQ(Storage_Insert(ps.storageNets[0], stone, 65536), 65536);
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_drive_full_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+"); ASSERT_TRUE(f);
    Factory::Save(f, 9); rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f); fclose(f); std::remove(path.c_str());
    MbReset();
    Factory::LoadSaved(9, lines);
    ApplyLayout(layout());
    PlotSim& ps2 = *FindPlot(9, 7);
    ASSERT_EQ(ps2.driveContents.count(2), 1u);
    EXPECT_EQ(ps2.driveContents[2].contents[stone], 65536);
    MbReset();
}
TEST(Factory, StorageDriveSaveOldSaveWithoutDriveLineLoadsEmpty) {
    LoadRecipes();
    auto layout = [] {
        LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1;
        L.machines.push_back({ 2, PartType::StorageDrive }); L.machineCells.push_back({ { 4, 0, 0 }, { 5, 0, 0 } }); L.machineVariant.push_back("");
        L.machines.push_back({ 3, PartType::StorageController }); L.machineCells.push_back({ { 6, 0, 0 }, { 7, 0, 0 } }); L.machineVariant.push_back("");
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } }; L.belts = { r };
        return L;
    };
    MbReset();
    ApplyLayout(layout());
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_drive_old_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+"); ASSERT_TRUE(f);
    Factory::Save(f, 9); rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f); fclose(f); std::remove(path.c_str());
    for (const std::string& l : lines) EXPECT_EQ(l.rfind("s ", 0), std::string::npos);
    MbReset();
    Factory::LoadSaved(9, lines);
    ApplyLayout(layout());
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.driveContents.count(2), 1u);
    EXPECT_TRUE(ps.driveContents[2].contents.empty());
    MbReset();
}
TEST(Factory, StorageDriveSaveLoadSaveIdentical) {
    LoadRecipes();
    const int stone = tables.item("stone"), coal = tables.item("coal");
    auto layout = [] {
        LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1;
        L.machines.push_back({ 2, PartType::StorageDrive }); L.machineCells.push_back({ { 4, 0, 0 }, { 5, 0, 0 } }); L.machineVariant.push_back("");
        L.machines.push_back({ 3, PartType::StorageController }); L.machineCells.push_back({ { 6, 0, 0 }, { 7, 0, 0 } }); L.machineVariant.push_back("");
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } }; L.belts = { r };
        return L;
    };
    auto saveLines = []() -> std::vector<std::string> {
        const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_drive_identical_test.txt").string();
        FILE* f = fopen(path.c_str(), "w+"); if (!f) return {};
        Factory::Save(f, 9); rewind(f);
        const std::vector<std::string> lines = Factory::ReadSaved(f); fclose(f); std::remove(path.c_str());
        return lines;
    };
    MbReset();
    ApplyLayout(layout());
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.storageNets.size(), 1u);
    Storage_Insert(ps.storageNets[0], stone, 3);
    Storage_Insert(ps.storageNets[0], coal, 2);
    const std::vector<std::string> first = saveLines();
    MbReset();
    Factory::LoadSaved(9, first);
    ApplyLayout(layout());
    const std::vector<std::string> second = saveLines();
    EXPECT_EQ(second, first);
    MbReset();
}
TEST(Factory, StorageDriveSaveControllerlessSurvives) {
    LoadRecipes();
    const int stone = tables.item("stone");
    auto layout = [] {
        LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1;
        L.machines.push_back({ 2, PartType::StorageDrive }); L.machineCells.push_back({ { 4, 0, 0 }, { 5, 0, 0 } }); L.machineVariant.push_back("");
        return L;
    };
    MbReset();
    ApplyLayout(layout());
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.driveContents.count(2), 1u);
    ps.driveContents[2].contents[stone] = 3;
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_drive_controllerless_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+"); ASSERT_TRUE(f);
    Factory::Save(f, 9); rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f); fclose(f); std::remove(path.c_str());
    MbReset();
    Factory::LoadSaved(9, lines);
    ApplyLayout(layout());
    PlotSim& ps2 = *FindPlot(9, 7);
    ASSERT_EQ(ps2.driveContents.count(2), 1u);
    EXPECT_EQ(ps2.driveContents[2].contents[stone], 3);
    MbReset();
}
TEST(Factory, StorageDriveSaveLoadedThenMoveKeepsContents) {
    LoadRecipes();
    const int stone = tables.item("stone");
    auto layout = [&](uint32_t plot) {
        LayoutMsg L{}; L.body = 9; L.plot = plot; L.version = 1;
        L.machines.push_back({ 2, PartType::StorageDrive }); L.machineCells.push_back({ { 4, 0, 0 }, { 5, 0, 0 } }); L.machineVariant.push_back("");
        L.machines.push_back({ 3, PartType::StorageController }); L.machineCells.push_back({ { 6, 0, 0 }, { 7, 0, 0 } }); L.machineVariant.push_back("");
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } }; L.belts = { r };
        return L;
    };
    MbReset();
    Factory::LoadSaved(9, { "s 7 2 stone 3" });
    Factory::MoveMachines(9, 7, 9, 8, { 2 });
    std::vector<MoveMachinesMsg> drained;
    { std::lock_guard<std::mutex> q(queueMutex); drained.swap(moveMachinesQueue); }
    ApplyMoveMachines(drained);
    ApplyLayout(layout(8));
    PlotSim& ps = *FindPlot(9, 8);
    ASSERT_EQ(ps.storageNets.size(), 1u);
    EXPECT_EQ(Storage_Count(ps.storageNets[0], stone), 3);
    EXPECT_TRUE(refunds.empty());
    MbReset();
}
TEST(Factory, StorageDriveSaveMoveThenSaveKeepsContents) {
    LoadRecipes();
    const int stone = tables.item("stone");
    auto layout = [&](uint32_t plot) {
        LayoutMsg L{}; L.body = 9; L.plot = plot; L.version = 1;
        L.machines.push_back({ 2, PartType::StorageDrive }); L.machineCells.push_back({ { 4, 0, 0 }, { 5, 0, 0 } }); L.machineVariant.push_back("");
        L.machines.push_back({ 3, PartType::StorageController }); L.machineCells.push_back({ { 6, 0, 0 }, { 7, 0, 0 } }); L.machineVariant.push_back("");
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } }; L.belts = { r };
        return L;
    };
    MbReset();
    ApplyLayout(layout(7));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.storageNets.size(), 1u);
    Storage_Insert(ps.storageNets[0], stone, 5);
    Factory::MoveMachines(9, 7, 9, 8, { 2 });
    std::vector<MoveMachinesMsg> drained;
    { std::lock_guard<std::mutex> q(queueMutex); drained.swap(moveMachinesQueue); }
    ApplyMoveMachines(drained);
    ApplyLayout(layout(8));
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_drive_move_save_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+"); ASSERT_TRUE(f);
    Factory::Save(f, 9); rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f); fclose(f); std::remove(path.c_str());
    EXPECT_TRUE(std::find(lines.begin(), lines.end(), "s 8 2 stone 5") != lines.end());
    MbReset();
    Factory::LoadSaved(9, lines);
    ApplyLayout(layout(8));
    PlotSim& ps2 = *FindPlot(9, 8);
    ASSERT_EQ(ps2.storageNets.size(), 1u);
    EXPECT_EQ(Storage_Count(ps2.storageNets[0], stone), 5);
    MbReset();
}
TEST(Factory, StorageDriveSaveOrphanPendingRefunds) {
    LoadRecipes();
    const int stone = tables.item("stone");
    MbReset();
    Factory::LoadSaved(9, { "s 7 2 stone 3" });
    LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1; L.refundTo = 42;
    L.machines.push_back({ 3, PartType::StorageController }); L.machineCells.push_back({ { 6, 0, 0 }, { 7, 0, 0 } }); L.machineVariant.push_back("");
    ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
    r.points = { { 4, 0, -8 }, { 108, 0, -8 } }; L.belts = { r };
    ApplyLayout(L);
    ASSERT_EQ(refunds.size(), 1u);
    EXPECT_EQ(refunds[0].item, stone);
    EXPECT_EQ(refunds[0].count, 3);
    EXPECT_EQ(refunds[0].to, 42u);
    EXPECT_EQ(pendingDrives.count(std::make_tuple(uint64_t(9), uint32_t(7), 2)), 0u);
    MbReset();
}
TEST(Factory, StorageDriveSaveUnseenItemNameSurvives) { // (#3815) a saved drive item no recipe mentions is interned on load, not dropped
    LoadRecipes();
    auto layout = [] {
        LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1;
        L.machines.push_back({ 2, PartType::StorageDrive }); L.machineCells.push_back({ { 4, 0, 0 }, { 5, 0, 0 } }); L.machineVariant.push_back("");
        L.machines.push_back({ 3, PartType::StorageController }); L.machineCells.push_back({ { 6, 0, 0 }, { 7, 0, 0 } }); L.machineVariant.push_back("");
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } }; L.belts = { r };
        return L;
    };
    MbReset();
    ASSERT_EQ(tables.find("drive_only_artifact_3815_a"), -1); // not interned yet: find() would lose it
    Factory::LoadSaved(9, { "s 7 2 drive_only_artifact_3815_a 4" });
    ApplyLayout(layout());
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.driveContents.count(2), 1u);
    EXPECT_EQ(ps.driveContents[2].contents[tables.item("drive_only_artifact_3815_a")], 4);
    MbReset();
}
TEST(Factory, StorageDriveSaveUnseenItemNameOrphanRefunds) { // (#3815) the orphan-refund loop interns unseen names too
    LoadRecipes();
    MbReset();
    ASSERT_EQ(tables.find("drive_only_artifact_3815_b"), -1);
    Factory::LoadSaved(9, { "s 7 2 drive_only_artifact_3815_b 3" });
    LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1; L.refundTo = 42;
    L.machines.push_back({ 3, PartType::StorageController }); L.machineCells.push_back({ { 6, 0, 0 }, { 7, 0, 0 } }); L.machineVariant.push_back("");
    ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
    r.points = { { 4, 0, -8 }, { 108, 0, -8 } }; L.belts = { r };
    ApplyLayout(L);
    ASSERT_EQ(refunds.size(), 1u);
    EXPECT_EQ(refunds[0].item, tables.item("drive_only_artifact_3815_b"));
    EXPECT_EQ(refunds[0].count, 3);
    EXPECT_EQ(refunds[0].to, 42u);
    MbReset();
}
TEST(Factory, StorageDriveSaveAfterMoveBeforeLandingKeepsContents) { // (#3815) Save between a lift and the destination layout writes pendingDriveMoved
    LoadRecipes();
    const int stone = tables.item("stone");
    auto layout = [&](uint32_t plot) {
        LayoutMsg L{}; L.body = 9; L.plot = plot; L.version = 1;
        L.machines.push_back({ 2, PartType::StorageDrive }); L.machineCells.push_back({ { 4, 0, 0 }, { 5, 0, 0 } }); L.machineVariant.push_back("");
        L.machines.push_back({ 3, PartType::StorageController }); L.machineCells.push_back({ { 6, 0, 0 }, { 7, 0, 0 } }); L.machineVariant.push_back("");
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } }; L.belts = { r };
        return L;
    };
    MbReset();
    ApplyLayout(layout(7));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.storageNets.size(), 1u);
    Storage_Insert(ps.storageNets[0], stone, 5);
    Factory::MoveMachines(9, 7, 9, 8, { 2 }); // queued, not drained: Save must carry the parked contents itself
    const std::string path = (std::filesystem::temp_directory_path() / "raylibgame_factory_drive_move_noland_test.txt").string();
    FILE* f = fopen(path.c_str(), "w+"); ASSERT_TRUE(f);
    Factory::Save(f, 9); rewind(f);
    const std::vector<std::string> lines = Factory::ReadSaved(f); fclose(f); std::remove(path.c_str());
    EXPECT_TRUE(std::find(lines.begin(), lines.end(), "s 8 2 stone 5") != lines.end());
    MbReset();
    Factory::LoadSaved(9, lines);
    ApplyLayout(layout(8));
    PlotSim& ps2 = *FindPlot(9, 8);
    ASSERT_EQ(ps2.storageNets.size(), 1u);
    EXPECT_EQ(Storage_Count(ps2.storageNets[0], stone), 5);
    MbReset();
}
TEST(Factory, StorageDriveResetClearsPendingDrives) { // (#3815) Reset drops loaded-but-unplaced drives, so a reload does not double them
    LoadRecipes();
    const int stone = tables.item("stone");
    auto layout = [] {
        LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1;
        L.machines.push_back({ 2, PartType::StorageDrive }); L.machineCells.push_back({ { 4, 0, 0 }, { 5, 0, 0 } }); L.machineVariant.push_back("");
        L.machines.push_back({ 3, PartType::StorageController }); L.machineCells.push_back({ { 6, 0, 0 }, { 7, 0, 0 } }); L.machineVariant.push_back("");
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } }; L.belts = { r };
        return L;
    };
    MbReset();
    Factory::LoadSaved(9, { "s 7 2 stone 3" });
    Factory::Reset();
    ASSERT_EQ(pendingDrives.count(std::make_tuple(uint64_t(9), uint32_t(7), 2)), 0u) << "Reset must clear the pending drive, not leave it for the next load";
    Factory::LoadSaved(9, { "s 7 2 stone 3" });
    ApplyLayout(layout());
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.driveContents.count(2), 1u);
    EXPECT_EQ(ps.driveContents[2].contents[stone], 3);
    MbReset();
}
TEST(Factory, StorageDriveReloadBeforeLayoutDoesNotDouble) { // (#3815) the same "s" lines loaded twice before the layout: 3 stone, not 6
    LoadRecipes();
    const int stone = tables.item("stone");
    auto layout = [] {
        LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1;
        L.machines.push_back({ 2, PartType::StorageDrive }); L.machineCells.push_back({ { 4, 0, 0 }, { 5, 0, 0 } }); L.machineVariant.push_back("");
        L.machines.push_back({ 3, PartType::StorageController }); L.machineCells.push_back({ { 6, 0, 0 }, { 7, 0, 0 } }); L.machineVariant.push_back("");
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } }; L.belts = { r };
        return L;
    };
    MbReset();
    Factory::LoadSaved(9, { "s 7 2 stone 3" });
    Factory::LoadSaved(9, { "s 7 2 stone 3" }); // promote again before the first layout: replaces, not appends
    ApplyLayout(layout());
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.driveContents.count(2), 1u);
    EXPECT_EQ(ps.driveContents[2].contents[stone], 3);
    MbReset();
}
TEST(Factory, BeltReloadBeforeLayoutDoesNotDouble) { // (#7016) the same "b" lines loaded twice before the layout: one item, not two
    LoadRecipes();
    MbReset();
    Factory::LoadSaved(9, { "b 7 1 stone 16" }); // gap 16: a doubled copy would pass the minimum-gap check, so the count below really tests the replace
    Factory::LoadSaved(9, { "b 7 1 stone 16" }); // promote again before the first layout: replaces, not appends
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest }, { kBelt1 }));
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.belts.size(), 1u);
    EXPECT_EQ(OnBelts(ps), 1);
    EXPECT_EQ(ps.belts[0].items[0].item, tables.item("stone"));
    MbReset();
}
TEST(Factory, BeltReloadWithinOneCallStillAddsUp) { // (#7016) two "b" lines for one run in a single call both land
    LoadRecipes();
    MbReset();
    Factory::LoadSaved(9, { "b 7 1 stone 10", "b 7 1 dirt 16" });
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest }, { kBelt1 }));
    PlotSim& ps = *FindPlot(9, 7);
    EXPECT_EQ(OnBelts(ps), 2);
    MbReset();
}
TEST(Factory, TubeReloadBeforeLayoutDoesNotDouble) { // (#7016) one call with two "t" lines for one run, loaded twice before the layout: two packets, first line's cursors
    LoadRecipes();
    MbReset();
    const std::vector<std::string> call = { "t 7 1 1 2 stone 40 -1", "t 7 1 9 9 dirt 32 -1" }; // gaps small enough that a doubled copy would still fit the run; second line's cursors must be skipped, not loaded
    Factory::LoadSaved(9, call);
    Factory::LoadSaved(9, call); // promote again before the first layout: the first line replaces, the second still adds up
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest }, { kTube1 }));
    PlotSim& ps = *FindPlot(9, 7);
    EXPECT_EQ(InTubes(ps), 2);
    EXPECT_EQ(ps.tubes[0].rr, 1);
    EXPECT_EQ(ps.tubeSrcRR[0], 2);
    MbReset();
}
TEST(Factory, TubeReloadWithinOneCallStillAddsUp) { // (#7016) two "t" lines for one run in a single call: cursors once, both packets
    LoadRecipes();
    MbReset();
    Factory::LoadSaved(9, { "t 7 1 1 2 stone 100 -1", "t 7 1 9 9 dirt 90 -1" }); // second line's cursors must be skipped, not loaded
    ApplyLayout(BeltLayout({ PartType::Chest, PartType::Chest }, { kTube1 }));
    PlotSim& ps = *FindPlot(9, 7);
    EXPECT_EQ(InTubes(ps), 2);
    EXPECT_EQ(ps.tubes[0].rr, 1);
    EXPECT_EQ(ps.tubeSrcRR[0], 2);
    MbReset();
}
TEST(Factory, StorageDriveOverCapacityRefundsOneEntryPerItem) { // (#3815) a damaged huge count: one refund entry, clamped, no per-unit loop
    LoadRecipes();
    const int stone = tables.item("stone");
    auto layout = [] {
        LayoutMsg L{}; L.body = 9; L.plot = 7; L.version = 1; L.refundTo = 42;
        L.machines.push_back({ 2, PartType::StorageDrive }); L.machineCells.push_back({ { 4, 0, 0 }, { 5, 0, 0 } }); L.machineVariant.push_back("");
        L.machines.push_back({ 3, PartType::StorageController }); L.machineCells.push_back({ { 6, 0, 0 }, { 7, 0, 0 } }); L.machineVariant.push_back("");
        ConduitRun r; r.id = 1; r.kind = ConduitKind::Fiber; r.material = "fiber"; r.size = 1;
        r.points = { { 4, 0, -8 }, { 108, 0, -8 } }; L.belts = { r };
        return L;
    };
    MbReset();
    Factory::LoadSaved(9, { "s 7 2 stone 5000000000" }); // over capacity 65536 and over the int range
    ApplyLayout(layout());
    PlotSim& ps = *FindPlot(9, 7);
    ASSERT_EQ(ps.driveContents.count(2), 1u);
    EXPECT_EQ(ps.driveContents[2].contents[stone], 65536);
    ASSERT_EQ(refunds.size(), 1u) << "one refund entry for the whole excess, not one per unit";
    EXPECT_EQ(refunds[0].item, stone);
    EXPECT_EQ(refunds[0].count, INT_MAX); // clamped, not negative
    EXPECT_EQ(refunds[0].to, 42u);
    MbReset();
}
#endif
