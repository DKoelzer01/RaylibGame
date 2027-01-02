#ifndef FACTORY_H
#define FACTORY_H

// Factory simulation (milestone 4, design doc section 5).
//
// A deterministic simulation on its own thread at a fixed 20 ticks a second, separate from the
// renderer: integer item counts and energy, fixed iteration order, no floating point in the logic.
// The main thread sends each plot's layout when it changes (machines, conveyors, cables) and the
// player's position now and then; the simulation keeps machine state across layout changes, ticks,
// and publishes a snapshot the HUD reads. Item transfers by the player go through commands.
//
// Machines: chest (storage), combustion generator (burns wood into EU), electric furnace and
// macerator (recipes from resources/data/machine_recipes.txt), battery (stores EU).
// Networks: conveyor cells joined face to face form an item network that moves output items to
// machines that take them (a per-network throughput budget); cable cells form a power network:
// generators and batteries supply, consumers share any shortfall equally, and a machine whose tier
// is below the network's voltage refuses power (shows "overvoltage") rather than exploding.
// Plots far from the player tick once a second with a 20x step: the same rates and budgets, a
// twentieth of the cost, never more output than the full simulation.

#include "voxel.h" // Int3
#include "forge.h" // (#1613) ForgeState, ForgeMove
#include "beltsync.h" // (#1735 PR 4) BeltSyncSnapshot, BeltSyncStep
#include <array>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <tuple>
#include <raylib.h>
#include <string>
#include <vector>

struct ConduitPortDef; // conduit.h (#2559)

class Scene;
class Plot;
enum class PartType : uint8_t;

constexpr int kTicksPerSecond = 20;

enum class MachineStatus : uint8_t { Idle, Working, NoPower, Overvoltage, OutputFull, NoFuel, NoLoad, NoWater,
                                     NoDeposit, Depleted, TooClose, NoAnchor }; // (#2071) a drill's
const char* MachineStatusName(MachineStatus s);

// A campfire's fire (#1103): by itself it lights when it has fuel and something to cook; a player can light it with nothing
// to cook (it burns its fuel: light and warmth) or put it out (no burn, no cooking) until it is lit again or given
// something to cook. Lit, it goes back to by itself when its fuel runs out.
enum FireState : uint8_t { kFireAuto = 0, kFireLit = 1, kFireOut = 2 };

struct MachineView {             // published per machine each tick
    MachineStatus status = MachineStatus::Idle;
    int progress = 0, duration = 0; // recipe ticks done / needed
    int energy = 0, energyMax = 0;  // buffer (generators: fuel ticks left)
    std::string input, output;      // "iron_ore x3"
    std::vector<std::pair<std::string, int>> inSlots, outSlots; // per slot ("", 0 when empty); chests use inSlots
    std::vector<int> inCenti;                                   // (#1102) per input slot, a fraction more (hundredths): a chest's 0.4 dirt
    std::vector<std::string> inData;                            // (#1446 2b) per input slot, an item's own record ("" plain)
    std::vector<int64_t> inFresh; // (#3906) per input slot, ticks the stack stays fresh (Inventory::spoil); -1 untracked
    std::vector<std::string> outData;                           // (#1446 2c) per output slot, likewise (a composed item a machine made)
    bool hasFuelSlot = false;       // fuel-burning machines and generators (#194)
    std::pair<std::string, int> fuelSlot;
    int water = 0, waterMax = 0;    // litres in its tank (boilers, #229)
    int heat = 0, heatMax = 0;      // boilers warm up before they make full steam
    bool hotOutputs = false;        // its outputs come out hot (a furnace, kiln...: their icons glow, #580)
    bool canLight = false;          // a campfire: the screen offers to light it or put it out (#1103)
    uint8_t fire = kFireAuto;
    uint8_t mode = 0;               // (#1271 L6c) an assembler: 0 assembles, 1 disassembles
    std::string pick;               // (#1271 L6c) the recipe output a player chose ("": any)
    bool rotation = false;          // (#1269) a rotation machine: its shaft's speed and its network's load
    float rpm = 0.0f;
    int speedPercent = 100, stressPercent = 0;
    const char* rotStatus = "";     // "Running", "Slowed", "Too slow", "Stopped", "Jammed"
    const char* rotJam = "";        // (#1311) Rotation::JamName: why its network is jammed ("" if not)
    int capacity = 0, demand = 0;   // (#1311) its network's SU
    const char* rotLimit = "";      // (#5636) Rotation::LimitedName: the part whose speed limit holds the network back ("" none)
    std::string alt;                // (#2072) the alternate recipe chosen for it ("" the base recipes)
    long long depositLeft = -1;     // (#2071) a drill on a deposit: the units left in it (with its own unmined grant); -1: none
    std::string runLine;            // (#1401) an alchemy vessel's run line; the host fills it for a client's watched machine ("" none)
    bool valid = false;
};

// (#1269) A rotation part (shaft, cog, crank, gauge, rotation machine) on a plot near the player, as of the last tick.
struct RotationView {
    bool valid = false;
    float rpm = 0.0f;               // signed, about the plot axis it lies on
    const char* status = "";        // Rotation::StatusName
    const char* jam = "";           // why its network is jammed ("" if not)
    int stressPercent = 0;          // demand / capacity
    int speedPercent = 100;         // the network's stress ratio: every part turns at this share of its nominal speed
    int capacity = 0, demand = 0;   // SU
    const char* limit = "";         // (#5636) the part whose speed limit holds the network back ("" none)
};

// A cable's power network, for its look-at panel (#570): what is on it and what flowed in the last step.
struct CableView {
    bool valid = false;             // the cable is known to the simulation (false for a tick after asking)
    int voltage = 0;                // the network's (its highest generator or battery); 0: nothing feeds it
    int generators = 0, consumers = 0, batteries = 0;
    float supply = 0.0f, demand = 0.0f; // EU per tick made (with batteries' share) and wanted
};

struct FactoryStats {
    int machines = 0, activeMachines = 0, itemNetworks = 0, powerNetworks = 0;
    double avgTickMs = 0.0, maxTickMs = 0.0;
    long long ticks = 0;
    long long itemsMade = 0;
    // (#1207) the last minute of ticks (up to 1200), refreshed once a second: whole ticks and their phases (commands in,
    // the plots, the view block)
    int recentTicks = 0;
    double meanTickMs = 0.0, p99TickMs = 0.0, worstRecentMs = 0.0, cmdMs = 0.0, tickOnlyMs = 0.0, viewMs = 0.0;
};

// (#3564) layout-sync counter: only grows; reader zeroes it (main thread).
struct FactoryLayoutStats { long layoutPartsScanned = 0; long layoutApplies = 0, layoutNoOps = 0; /* (#4870) layouts applied in full / recognised as a repeat */ long netGraphsBuilt = 0, netGraphsReused = 0; /* (#5439) cable networks' graphs */ long netsPatched = 0; /* (#4876) layouts whose networks were patched, not flooded again */ };
FactoryLayoutStats& Factory_LayoutStats();

// (#1199) Production statistics (the Statistics screen, and the oracle the summary sim is checked against). Per item: made and
// used by machines (crafts, fuel burnt) and put in and taken out by players, per minute over a window and in total; per
// machine kind: how many there are, their status now, ticks spent in each status, EU made and used per tick.
enum class StatWindow : uint8_t { Minute, Hour, TenHours }; // the last minute (by seconds), hour (by minutes), 10 hours
struct StatLine {
    std::string item;
    bool estimated = false;                                        // (#1261) partly from far plots in the summary sim
    double madePerMin = 0, usedPerMin = 0, handInPerMin = 0, handOutPerMin = 0;
    long long made = 0, used = 0, handIn = 0, handOut = 0;      // totals since the world loaded (finished seconds)
    std::vector<float> madeSpark, usedSpark;                      // the window's buckets, oldest first (per bucket)
};
struct StatKind {
    int type = 0;                                                  // PartType
    int count = 0;
    int now[8] = {};                                               // machines per MachineStatus now
    long long ticks[8] = {};                                       // ticks per MachineStatus since the load
    double euMadePerTick = 0, euUsedPerTick = 0;                   // over the window
};
struct FactoryStatsView {
    StatWindow window = StatWindow::Minute;                        // the one shown (a longer one not filled yet falls back)
    double coveredMinutes = 0;                                     // how much of it has data
    long long tick = 0;                                            // (#5118) the factory tick the figures are from (rolled once a second)
    int plots = 0, estimatedPlots = 0;                             // (#1261) plots in the summary sim (their figures are estimates)
    std::vector<StatLine> items;                                   // by item name
    std::vector<StatKind> kinds;                                   // by PartType
    double euMadePerTick = 0, euUsedPerTick = 0, euDemandPerTick = 0;
    long long batteryEnergy = 0, batteryCapacity = 0;              // now
};

// (#6371) One water unit (500 L) in 1/255 ml: what a pump's remainder stays under.
constexpr int64_t kPumpUnitHeld = 500000 * 255; // 64 bit: a pump's units times this pass 2^31 at 17

namespace Factory {
    // (#3361 slice 2) The smith behind a forge request. cap 0: the local player's (SetSmithingSkillCap, SetSmithingPerks);
    // else a joined smith's own. repairPct: durability an anvil repair gives on top of half; savePct: chance (%) a forged
    // head keeps one unit of its metal.
    struct Smith { int cap, repairPct, savePct; Smith(int c = 0, int r = 0, int s = 0) : cap(c), repairPct(r), savePct(s) {} };
    void SetSmithingPerks(int repairPct, int savePct);
    void Start();                                    // spawns the simulation thread (idempotent)
    void Stop();
    void Reset();                                    // a new world / a load: forget every plot
    // Main thread, once a frame: send layouts of plots that changed, the player's position, and
    // take the results of item commands (into the inventory).
    void Sync(Scene& world);
    MachineView View(uint64_t bodyId, uint32_t plotId, int part);
    CableView Cable(uint64_t bodyId, uint32_t plotId, Int3 cell); // the network through that cable cell (#570); watched like View
    // Whether a machine on a plot near the player is working (any number of calls a frame: models, smoke).
    // View() follows one machine at a time (the open machine screen) - never call it for many machines.
    bool Working(uint64_t bodyId, uint32_t plotId, int part);
    // (#1613) The workpiece on an anvil of a near plot, drawn on it (any number of calls a frame): the finished piece, else
    // the last one put on; "" when bare (on a joined client until its host sends the plot's list, #3913).
    std::string Workpiece(uint64_t bodyId, uint32_t plotId, int part);
    // (#5123) The forge grid of an anvil's running session, drawn as voxels on its face (any number of calls a frame); false
    // with none. A joined client has only the anvil it watches (the host's ForgeState).
    using ForgeHeights = std::array<uint8_t, kForgeW * kForgeH>;
    bool ForgeGrid(uint64_t bodyId, uint32_t plotId, int part, ForgeHeights& out, int* heat = nullptr); // heat (permille): as of the last stroke
    FactoryStats Stats();
    void ResetTickStats();   // the tick-time ring starts empty (a timed window: mean, p99 and worst then cover only it)
    // (#1199) The production statistics over a window: every simulated plot (onePlot false) or one plot, as of
    // the last whole second of factory time (#5118: empty until the first; never waits for the sim thread).
    FactoryStatsView StatsView(StatWindow window, bool onePlot = false, uint64_t bodyId = 0, uint32_t plotId = 0);
    // Player item transfers (queued for the next tick).
    void Insert(uint64_t bodyId, uint32_t plotId, int part, const std::string& item, int count, uint32_t to = 0, int centi = 0, const std::string& data = {}, int64_t fresh = -1); // to (#332): leftovers to that player; centi (#1102): a fraction more (a chest keeps it) // fresh (#3802): ticks the sending stack carries, -1 = untracked
    // The same, into the fuel slot (Shift+click: an item that is both fuel and a recipe input goes to the inputs by default).
    void InsertFuel(uint64_t bodyId, uint32_t plotId, int part, const std::string& item, int count, uint32_t to = 0);
    // (#1193) Research labs, between ticks: a machine's one output (as a miner's ore; "" any), and its output stacks whose
    // item names start with `prefix` taken out (the game counts them). False / empty: not simulated (yet).
    bool SetVariant(uint64_t bodyId, uint32_t plotId, int part, const std::string& item);
    std::vector<std::pair<std::string, int>> DrainOutputs(uint64_t bodyId, uint32_t plotId, int part, const std::string& prefix);
    // (#2072) Ruin caches' alternate recipes (machine_recipes.txt rows flagged "alt <id>"): the one a machine tries first
    // ("" none; false: not simulated, or not an alternate of that machine), and the ids a machine type has. The team check
    // (Caches_TeamHasAlt) is the caller's.
    bool SetAlt(uint64_t bodyId, uint32_t plotId, int part, const std::string& id);
    std::vector<std::string> AltsOf(PartType type);
    // (#1103) Light a campfire (lit = true) or put it out; other machines ignore it.
    void SetFire(uint64_t bodyId, uint32_t plotId, int part, bool lit, uint32_t to = 0); // to: who (Cooking: a relit fire is their cook)
    // (#3361) Cooking: how fast (percent, 100 = as the recipe) the campfire cooks that player starts from now on run.
    // to 0: the local player. A cook already going keeps the speed it started with.
    void SetCookSpeed(uint32_t to, int percent);
    // (#2072) A sealed ruin cache with a power opener (cache_openers.txt) is a consumer on its plot: a cable or a battery bank
    // against it charges its lock, at most its cap a tick and only from a network at its voltage or more. CacheCharged: how
    // full (0..1; 0 until the sim has it), from the last tick, without waiting for the sim. CacheSpend empties it (opened).
    // Factory::Start hands both to CacheOpeners_SetPower; InstallCachePower does it again (after a test's own hooks).
    float CacheCharged(uint64_t bodyId, uint32_t plotId, int part);
    void CacheSpend(uint64_t bodyId, uint32_t plotId, int part);
    void InstallCachePower();
    // (#1269) A player turns a hand crank: it turns for 0.3 s after the last call (call it each frame RMB is held).
    void Crank(uint64_t bodyId, uint32_t plotId, int part);
    // (#1271 L2) A player strikes an anvil with a hammer: its recipe moves on by kStrikeTicks (two strikes can wait).
    void Strike(uint64_t bodyId, uint32_t plotId, int part, Smith smith = {}); // skillCap > 0 (a joined smith's, from the host): that cap scores a Quick forge's piece, not the local one
    // (#1613) Forging: a strike on a head's recipe (or a re-forge, SetMode 1 on an anvil holding a copy and a unit of its head's
    // material) plays one stroke of a forge session; when its strokes are done the piece's quality is Forge_Quality(pattern,
    // the anvil's cap Forge_AnvilCap, the skill cap) - heads carry it as q, a re-forge keeps the better of old and new and resets
    // wear. The skill cap defaults to 130 (none). An anvil set to the Quick forge (SetQuickForge) makes heads at Forge_QuickQuality() (95), capped as any, in one strike.
    void SetSmithingSkillCap(int cap);
    int SmithingSkillCap();
    bool SetQuickForge(uint64_t bodyId, uint32_t plotId, int part, bool quick);
    // (#1613 slice 3) The player's own strokes (the forge UI, forgeplay.h) instead of the solver's. ForgeSession: the session an
    // anvil has (false: none yet, or the sim is busy with no earlier view; pattern points into the game's pattern list). ForgeStroke queues one stroke (its tick is stamped
    // here); the first one makes the session the player's. ForgeFinish: the player calls the piece done, and the next tick scores it.
    struct ForgeSessionView { const ForgePattern* pattern = nullptr; ForgeState state; int anvilCap = 0, metalTier = 1; bool quick = false, finished = false; };
    bool ForgeSession(uint64_t bodyId, uint32_t plotId, int part, ForgeSessionView& out, bool wait = false); // wait: block for the sim (the host's sync), not a try-lock
    // (#1613 slice 4) skillCap > 0: the host's replay of a joined player's request, scored at that player's cap, not the local one.
    // At most kForgeMaxMoves strokes a session (Forge_Replay's own limit). On a joined client both return false (it asks the host).
    bool ForgeStroke(uint64_t bodyId, uint32_t plotId, int part, ForgeMove mv, Smith smith = {});
    bool ForgeFinish(uint64_t bodyId, uint32_t plotId, int part, Smith smith = {});
    constexpr int kForgeMaxMoves = 4096;
    void SetRemoteForge(uint64_t bodyId, uint32_t plotId, int part, const ForgeSessionView* v); // a joined client: the host's session for that anvil (nullptr: none)
    constexpr int kForgeStrokeQueue = 64; // strokes ForgeStroke holds between two ticks
    // (#5373) The item an anvil's strikes work on, for the hammer gate: the recipe in progress, else the one picked, else the
    // first input; "" with no inputs (no job: no wear). A composed copy on it (repair, re-forge) is its own job. A joined
    // client has no recipe in progress: it reads the one the watched anvil's inputs and pick allow.
    std::string AnvilJobItem(uint64_t bodyId, uint32_t plotId, int part);
    bool QuickForge(uint64_t bodyId, uint32_t plotId, int part); // a session on this anvil is set to the Quick forge (a sure read, unlike ForgeSession's try-lock)
    // (#1271 L6c) An assembler's mode: 0 assembles, 1 disassembles (#1427; until then a disassembling assembler idles).
    void SetMode(uint64_t bodyId, uint32_t plotId, int part, int mode);
    // (#3794) The ley grid's anchor count for a body (host-fed, unsaved): a glyph crusher needs an
    // anchor and enough of its body's stock to pay its job's cost.
    void SetLeyAnchors(uint64_t body, uint32_t anchors);
    uint32_t LeyGridMana(uint64_t body, uint32_t plot); // (#3794) legacy: the body's remaining factory-side ley mana; 0 if no such body
    // (#1271 L6c) A machine of several recipes makes only `item`'s (its first output); "" any (the first its inputs allow).
    void SetPick(uint64_t bodyId, uint32_t plotId, int part, const std::string& item);
    // (#1271 L6b) Machine recipes making these items never start (the team's research has not unlocked them); replaces the last list.
    void SetLockedOutputs(const std::vector<std::string>& outputs);
    // (#1270) A water wheel's or windmill's speed from its river or wind (signed RPM about its plot axis): rotationsources.*
    void SetSourceRpm(uint64_t bodyId, uint32_t plotId, int part, int rpm, int leastSu = 0);
    void SetGantryRunning(uint64_t bodyId, uint32_t plotId, int part, bool running);
    int GantryRunningQueued(uint64_t bodyId, uint32_t plotId, int part); // last queued kind-16 count for (body, plot, part), or -1 if none queued
    // (#1269) A rotation part's speed and its network's load (plots near the player; invalid otherwise).
    RotationView RotationAt(uint64_t bodyId, uint32_t plotId, int part);
    // (#1311) RotationAt for the part a player looks at: a joined client has no plots of its own, so it watches the part
    // (as View does) and reads the host's view of it (rpm unsigned; invalid until the first view arrives).
    RotationView RotationLookAt(uint64_t bodyId, uint32_t plotId, int part);
    // (#1269) Every rotation part of a near plot: (part, signed RPM about its plot axis). Empty if none or far.
    // (#1311) A joined client gets the host's turning parts only (SetRemoteSpeeds).
    void RotationSpeeds(uint64_t bodyId, uint32_t plotId, std::vector<std::pair<int, float>>& out);
    // (#2053) A near plot's belts as of the factory's last tick, for drawing: per line (in run id order) its run id, speed
    // and items, front first. Positions are 1/64 cell from the run's first point (beltsim.h), strictly decreasing.
    struct BeltLineView { int run = 0; int speed = 0; bool asleep = false; int64_t length = 0; std::vector<int64_t> pos; std::vector<int> items; };
    struct BeltPlotView {
        long long tick = -1;           // the ticks done when it was published (TickClock's units)
        std::vector<BeltLineView> lines;
        std::vector<std::pair<int, std::string>> names; // the item ids on these lines, by name
    };
    // False (out emptied) when the plot is far, has no belts, or the factory hasn't ticked it yet.
    bool BeltItems(uint64_t bodyId, uint32_t plotId, BeltPlotView& out);
    // (#3814) A joined client's replica as BeltItems gives a plot (belts, then tubes); tick is the replica's step.
    void ReplicaItems(const BeltReplica& rep, const BeltClient& names, BeltPlotView& out);
    // (#2053) Main thread: the factory's sim-time clock in ticks: the ticks done, granted and not yet done, and the fraction
    // of the next one the game's sim time has reached. TickClock() - view.tick is how far to carry a view on (deterministic
    // under --fixed-dt; above 1 while the factory thread is a tick behind).
    double TickClock();
    // Water piped into a machine's tank (boilers), in litres; what doesn't fit is lost.
    void AddWater(uint64_t bodyId, uint32_t plotId, int part, int litres);
    int TankRoom(uint64_t bodyId, uint32_t plotId, int part); // litres a boiler can still take (less water already sent); 0 if unknown
    // material: the part's (#2260: a fluid input hatch, an MbHatch whose material is a fluid_in kind, takes water too)
    bool TakesWater(PartType type, int material = 0);
    // Every machine recipe (machine_recipes.txt) by item id, for the in-game database (#354). ticks/eu: 20 ticks a
    // second; generators list their fuels as one-input recipes with eu = EU per tick produced.
    struct RecipeInfo { PartType machine; std::vector<std::pair<std::string, int>> in, out; std::vector<std::pair<std::string, float>> chance; int ticks = 0, eu = 0, tier = -1; }; // tier (#1427): its voltage tier (machine_tiers.txt); chance (#1734): outputs by chance, in percent a craft (#2211: fractions too)
    std::vector<RecipeInfo> RecipeList();
    std::vector<std::string> FuelsOf(PartType type); // item ids a machine burns (machines.txt)
    std::vector<ConduitPortDef> DeclaredPorts(PartType type); // (#2559) its ports: the machines.txt 7th column, else the default from its power kind
    std::vector<ConduitPortDef> DeclaredPorts(PartType type, int material); // (#3063) hatch ports by kind
    void Extract(uint64_t bodyId, uint32_t plotId, int part, uint32_t to = 0); // to (#332): the outputs to that player (0: this game)
    // Container screen: one slot's whole stack back to the inventory (next tick).
    // which: 0 inputs, 1 outputs, 2 the fuel slot.
    void TakeSlot(uint64_t bodyId, uint32_t plotId, int part, int slot, int which, uint32_t to = 0);
    // The same onto the cursor (#192: all inventories behave alike): `count` of the slot's stack (0 = all), delivered by
    // Sync to the cursor sink (the inventory screen's held stack) instead of the inventory.
    void TakeSlotToCursor(uint64_t bodyId, uint32_t plotId, int part, int slot, int which, int count, uint32_t to = 0);
    // (#862) `count` of item into one storage slot of a chest (empty, or the same item up to its cap), as a held stack is put
    // down in Minecraft; what doesn't fit goes back as Insert's leftovers do. Not a chest: as Insert (machines route inputs).
    void InsertSlot(uint64_t bodyId, uint32_t plotId, int part, const std::string& item, int count, int slot, uint32_t to = 0, int centi = 0, const std::string& data = {}, int64_t fresh = -1); // centi (#1102): a fraction more; fresh (#3802): ticks the sending stack carries, -1 = untracked
    void SetCursorSink(void (*sink)(const std::string& item, int count, float heat, const std::string& data, int64_t fresh)); // heat: 1 fresh out of a heating machine (#580); data (#1446): one item's record; fresh (#3802): ticks the stack carries, -1 = untracked
    void SetSpillSink(void (*sink)(const std::string& item, double amount, float heat, int64_t fresh)); // (#6951) what a `back` addAmount did not fit: drop it at the feet, not lose it
    void (*CursorSink())(const std::string& item, int count, float heat, const std::string& data, int64_t fresh); // (#854) the one set (a joined client puts a server take on the cursor)
    // Water pumps (waterworks): water units in a pump's outputs (as of the last tick), and removing
    // them as they go down its pipes.
    int PumpWater(uint64_t bodyId, uint32_t plotId, int part);
    // (#6371) The water a pump has of its next unit, in 1/255 ml (under kPumpUnitHeld; saved with it). PumpDrain: `units`
    // leave its outputs and its remainder changes by heldChange; it also ends a PumpDry (0, 0: it did not ask). PumpDry: it
    // found no water; a powered or idle pump shows "no water" while it holds a remainder. PumpHeldRemoved: what removed pumps held, gone with them (1/255 ml, since the last Reset).
    int64_t PumpHeld(uint64_t bodyId, uint32_t plotId, int part);
    void PumpDrain(uint64_t bodyId, uint32_t plotId, int part, int units, int heldChange);
    void PumpDry(uint64_t bodyId, uint32_t plotId, int part);
    int64_t PumpHeldRemoved();
    // Crafting and storing from nearby chests: take `count` of one item out of a chest (into the
    // inventory next tick), and what the chests of plots near the player hold (as of the last tick).
    void Take(uint64_t bodyId, uint32_t plotId, int part, const std::string& item, int count, uint32_t to = 0);
    std::vector<std::pair<std::string, int>> ChestContents(uint64_t bodyId, uint32_t plotId, int part);
    // Tests: put items straight into a machine (fuel, ore) before it runs.
    void Seed(uint64_t bodyId, uint32_t plotId, int part, const std::string& item, int count);
    // Whether a machine type takes an item (recipe input, fuel, or a chest). mode 1: an assembler set to disassemble, which
    // takes what it can take apart (#1427 L7c).
    bool Accepts(PartType type, const std::string& item, int mode = 0);
    void Advance(float simDt);                       // one simulation step (#315): grants the ticks it owes (20 Hz x speed)
    void WaitTicks(int n);                           // run n more ticks now and block until they have
    // (#2691) Move the clock n ticks on without running them (an empty server's pause ending): summary plots catch up by
    // rates on their next advance; plots outside the summary sim (multiblocks) stand still through the pause.
    void SkipTicks(long long n);
    // (#1015) A hash of every plot's simulated state (machines, item networks, shafts), between ticks; the same on every
    // machine and worker count. Scenarios compare it with a golden (ScenarioCtx::hashState, run with RAYLIBGAME_FACTORY_LOCKSTEP).
    uint64_t StateHash();
    // (#3699) Per-region checksums of the simulated state, sorted by (body, plot): each plot's StateHash (machines,
    // item networks, shafts, belts, drills) mixed with its power nets' layout state (voltage, machine count). Between
    // ticks. Slice 1 of #3699 (host-local): the per-region half of the desync table.
    std::vector<std::pair<std::pair<uint64_t, uint32_t>, uint64_t>> RegionHashes();
    void SetSpeed(int multiplier);                   // tests: run the 20 Hz clock this many times faster
    // Saves: machine contents per body index (the plots themselves are saved with the body).
    void Save(FILE* f, uint64_t bodyId);
    void Load(FILE* f, uint64_t bodyId);
    // The same in two steps, for bodies that exist only later (ring rocks loaded dormant, a rocket in
    // flight): read a "machines" block as text (empty if none), then attach it to a body id.
    std::vector<std::string> ReadSaved(FILE* f);
    void LoadSaved(uint64_t bodyId, const std::vector<std::string>& lines);
    // A plot moved to another body / id (a rocket launching or landing): its machines go with it.
    void MovePlot(uint64_t fromBody, uint32_t fromPlot, uint64_t toBody, uint32_t toPlot);
    // (#3839 C1b) The listed parts' machine state moves between plots without refund (a contraption carries them);
    // the destination places them by the same part indices. Ids and indices only, never a world pose.
    void MoveMachines(uint64_t fromBody, uint32_t fromPlot, uint64_t toBody, uint32_t toPlot, const std::vector<int>& parts, const std::vector<int>& toParts = {});
    // (#3839) Forget a plot that no longer exists (a landed contraption's moving plot), after the queued machine moves.
    void DropPlot(uint64_t body, uint32_t plot);

    // ---- Multiplayer (#332): the server simulates, clients see views ----
    // Server: more machines to publish a full view of each tick (the ones its players have open), as View does for one.
    using MachineKey = std::tuple<uint64_t, uint32_t, int>; // body id, plot id, part
    void WatchMany(const std::vector<MachineKey>& keys);
    MachineView Watched(const MachineKey& key);       // the last tick's view of a WatchMany machine (invalid until then)
    // Server: more places whose plots count as near (ticked every tick, their working machines published): its players.
    void SetNearPoints(const std::vector<Vector3>& renderPoints);
    void SetCameraNear(bool counts);                 // (#1302) false on a dedicated server: only its players make plots near
                                                    // (with nobody about, every plot runs in the summary sim)
    // The machines working on one plot now (near plots only): what clients get for animations (MachineStates).
    std::vector<int> WorkingParts(uint64_t bodyId, uint32_t plotId);
    std::vector<std::pair<int, std::string>> AnvilWorkpieces(uint64_t bodyId, uint32_t plotId); // (#3913) a near plot's anvils and the piece each shows
    // (#1243) The machines on a near plot stopped for a reason now (no power, overvoltage, output full, no fuel, no water;
    // not plain idle): machine sounds' stall cues. A joined client gets both lists from the host (#3914).
    std::vector<int> StalledParts(uint64_t bodyId, uint32_t plotId);
    // (#2773) Those of StalledParts stopped for no power (the machine models' unpowered look); as StalledParts, a joined
    // client gets it from the host (#3914).
    std::vector<int> UnpoweredParts(uint64_t bodyId, uint32_t plotId);
    // (#1356) A working machine's share (0..1) of its recipe's speed this tick; 1.0 when unknown.
    float WorkRate(uint64_t bodyId, uint32_t plotId, int part);
    // Client: the server's views stand in for the simulation (which then runs no ticks): View / Working read these.
    void SetRemote(bool remote);
    bool Remote();
    void SetRemoteView(const MachineKey& key, const MachineView& view);
    void SetRemoteWorking(uint64_t bodyId, uint32_t plotId, const std::vector<int>& parts); // that plot's working machines
    void SetRemoteAnvils(uint64_t bodyId, uint32_t plotId, const std::vector<std::pair<int, std::string>>& anvils); // (#3913) that plot's anvil workpieces
    void SetRemoteStalled(uint64_t bodyId, uint32_t plotId, const std::vector<int>& stalled, const std::vector<int>& unpowered); // (#3914) that plot's stalled and unpowered parts as the host sent them
    void SetRemoteWorkRates(uint64_t bodyId, uint32_t plotId, const std::vector<int>& working, const std::vector<uint8_t>& rates); // (#4211) parallel to SetRemoteWorking's list
    void SetRemoteSpeeds(uint64_t bodyId, uint32_t plotId, const std::vector<std::pair<int32_t, int32_t>>& speeds); // (#1311) that plot's turning parts: (part, signed tenths of RPM)
    // (#1735 PR 4) Server: belts for clients to replay (beltsync.h). WatchBelts: the plots whose belt steps are recorded
    // (the clients' near plots; replaces the set). BeltSnapshot: a watched plot's belts at a step boundary; false the first
    // time (asked for: ready after the next tick). BeltSteps: the recorded steps after `after` of that epoch (at most max)
    // and the checksum after the last; false when the client needs a snapshot (a new layout, or it fell out of the ring).
    void WatchBelts(const std::vector<std::pair<uint64_t, uint32_t>>& plots);
    bool BeltSnapshot(uint64_t bodyId, uint32_t plotId, BeltSyncSnapshot& out);
    bool BeltSteps(uint64_t bodyId, uint32_t plotId, uint32_t epoch, int64_t after, size_t max, std::vector<BeltSyncStep>& out, int64_t& first, uint32_t& sum);
    std::string ItemName(int id); // the factory's item ids (belt items) by name

    // ---- (#1254) Fluid in machine slots: alchemy's essences ----
    // Items whose names start with a registered prefix ("essence_") are fluid held in a machine's slots, not things: no
    // machine or chest accepts them from a conveyor or a hand, hands never take them out, and a removed machine's are lost
    // with it. Only MoveFluids moves them (pipes, phials); recipes make and use them as usual. Register before Start.
    void AddFluidPrefix(const std::string& prefix);
    bool IsFluidItem(const std::string& item);
    // Between ticks: each machine's fluid stacks (by item, summed) in its inputs and outputs, and its empty slots.
    struct FluidSlots { bool valid = false; std::vector<std::pair<std::string, int>> in, out; int freeIn = 0, freeOut = 0; };
    std::vector<FluidSlots> ReadFluids(const std::vector<MachineKey>& keys);
    // Between ticks, in order: up to `count` of a fluid item out of one machine's slots (which: 0 inputs, 1 outputs) into
    // another's. Either end may be absent (hasFrom / hasTo false: a phial poured in, a spill). Moves at most what the source
    // holds and what fits the target, keeping the target's total of the item at most `cap` (0: no cap). Returns each move's
    // amount.
    struct FluidMove { MachineKey from{}, to{}; bool hasFrom = false, hasTo = false; int fromWhich = 1, toWhich = 0; std::string item; int count = 0, cap = 0; };
    std::vector<int> MoveFluids(const std::vector<FluidMove>& moves);
}
// (#1254) More machine recipes, made by the game from its own data (alchemy: the distillery from aspects.txt, the cauldron
// from alchemy.txt): called once when the factory first loads its tables, after machine_recipes.txt. Set it before then.
inline std::function<void(std::vector<Factory::RecipeInfo>& out)> gFactoryExtraRecipes;
// Server: results for a player (Extract / TakeSlot / Take / leftovers with `to`) go here instead of this game's inventory.
inline std::function<void(uint32_t to, const std::string& item, double amount, float heat, const std::string& data, int64_t fresh)> gFactoryDeliver; // (#1102: an amount: a chest's fraction too; #1446: data, one item's record; #3906: fresh, as cursorSink's)
// (#5327) Server: a player (`to`) hand-took `count` of a transmutation circle's output (TakeSlot / TakeSlotToCursor), called
// from Factory::Sync for each take the sim performed.
inline std::function<void(uint32_t to, const std::string& item, int count)> gFactoryCircleTaken;
// (#1728) A machine finished a recipe (called from Factory::Sync on the main thread, once per finished output stack, in plot order;
// never for the far summary sim's production): quests count it for the plot's owner without anyone taking the item.
inline std::function<void(uint64_t bodyId, uint32_t plotId, const std::string& item, int count)> gFactoryMade;
// (#3361) A campfire finished food that a player put on it (to: who started the cook, 0 the local player; count: the food
// made). Called from Factory::Sync on the main thread.
inline std::function<void(uint32_t to, int count)> gFactoryCooked;
// Client (#332): the machine the screen or look-at panel views changed (Factory::View with SetRemote): ask the server for it.
inline std::function<void(uint64_t bodyId, uint32_t plotId, int part)> gFactoryRemoteWatch;

#endif
