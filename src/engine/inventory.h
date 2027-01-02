#ifndef INVENTORY_H
#define INVENTORY_H

#include <raylib.h>
#include <string>
#include <unordered_map>
#include <cstdint>
#include <vector>
#include <functional>

#include "voxel.h"
#include "microledger.h"
#include "packs.h"

// Item and recipe definitions, loaded from resources/data/*.txt so content can change without
// recompiling.
// What kind of thing an item is decides how it stacks in the inventory grid.
enum class ItemKind : uint8_t {
    Resource, // raw and processed materials: stacks of 8192, amounts to 0.01
    Block,    // placeable build parts (machines, conveyors, rocket parts...) and building blocks: 256
    Tool,     // never stacks
};
struct ItemDef {
    std::string id, name, description;
    ItemKind kind = ItemKind::Resource;
    Color color = GRAY;
};

struct Recipe {
    std::string output;
    int outputCount = 1;
    std::vector<std::pair<std::string, int>> inputs;
    std::string variant; // (#1614) a blueprint variant: the blueprint item id (3rd token of the recipes.txt output); empty = the base recipe
    bool formShape = false; // (#1614) made by the form table (forms.txt): a component shape, raw material to disassembly
};

// An item a save may still hold that the game no longer has, and what it becomes on load ("" = keep the id).
// #1090: lunacrete ("concrete") left the planet game; old stacks turn into stone, 1 for 1.
const char* RetiredItem(const std::string& id);

class ItemDB {
public:
    bool load(const char* itemsPath, const char* recipesPath);
    // More items in items.txt's format, added after load (#1250: magic_items.txt, only with RAYLIBGAME_MAGIC); ids already
    // known are kept as they were. False if the file can't be read.
    bool loadExtra(const char* itemsPath);
    bool loadExtraText(const std::string& text); // (#1254) the same from text (items the game makes from its data: alchemy)
    const ItemDef* find(const std::string& id) const;
    const std::vector<ItemDef>& items() const { return itemList; }
    const std::vector<Recipe>& recipes() const { return recipeList; }
    // (#2386) Recipe lines dropped for an unknown item or no inputs, since the last load().
    const std::vector<std::string>& rejected() const { return rejectedList; }
private:
    std::vector<ItemDef> itemList;
    std::unordered_map<std::string, size_t> byId;
    std::vector<Recipe> recipeList;
    std::vector<std::string> rejectedList;
};

extern ItemDB itemDB;

extern int (*gFoodShelfDays)(const std::string& id); // (#3802) shelf days of food id, 0 = not food; survival.cpp assigns it at static init
// (#3802) Ward hook: scales how fast tracked food stacks spoil. Return 1.0 = normal, 0.0 = stopped,
// between = slower. nullptr = no ward (normal). The stasis ward (#2409) and the tidy-and-keep ward
// (#3798) - not built yet - will assign it; Inventory::spoil and the chest food aging in factory.cpp
// consult it.
extern double (*gSpoilRateScale)();

struct InvSlot;
// (#3802) Ages one tracked stack by dtTicks (scaled by the ward hook); true when it just turned into rot.
bool SpoilStack(InvSlot& s, int64_t dtTicks);

// (#3802) The freshness of `a` hundredths at `fa` ticks joined by `b` at `fb`, by amount. A tracked side wins over an
// untracked (-1) one.
int64_t MixFresh(int64_t a, int64_t fa, int64_t b, int64_t fb);

// What mining a voxel material yields.
// `soil`: a living world (a planet, not a moon or an asteroid): its regolith is dirt.
const char* ItemForMaterial(VoxelMaterial m, bool soil = false);
bool HasSoil(const class Planetoid& p);
// Which ore a vein holds at a body-local point (deposits ~48 m across), from the body's seed.
const char* OreKindAt(Vector3 local, unsigned int seed);
// (#2788) The same for a named small body: its bodies.txt ores= profile if it has one, else OreKindAt.
const char* OreKindAtBody(Vector3 local, unsigned int seed, const std::string& bodyName);
// The ore at a body-local point: planets from their deposits and pockets (PlanetField::oreKind),
// other bodies by the old 48 m deposit hash (OreKindAt).
const char* OreKindOf(const class Planetoid& body, Vector3 local);

ItemKind KindOf(const std::string& id);
int StackLimit(const std::string& id); // whole units per slot
// Recipe wildcards: "any_planks" matches planks of any wood (oak_planks, ...), "any_log" any log.
bool ItemMatches(const std::string& want, const std::string& have);
// Wildcards (any_planks, any_log) are recipe tags matched by ItemMatches, not items: never added to an inventory or
// listed in the Creative tab (#269).
inline bool IsWildcardItem(const std::string& id) { return id.rfind("any_", 0) == 0; }

// One grid cell. Amounts are hundredths (2 decimal places), so resources can be fractional.
struct InvSlot {
    std::string id;
    int64_t centi = 0;
    float heat = 0.0f; // #580: 1 fresh out of a furnace, kiln or crucible, cooling to 0 (Inventory::cool); merges average it by amount
    std::string data;  // (#1446) this one item's own record (itemdata.h: parts, quality, sockets, wear); "" = a plain item.
                       // A cell with data holds exactly one unit and never merges with another.
    int64_t freshLeft = -1; // (#3802) ticks the stack stays fresh (Inventory::spoil); -1 = untracked, merges average it by amount
    bool empty() const { return centi <= 0 || id.empty(); }
    bool hasData() const { return !data.empty(); }
    double amount() const { return centi / 100.0; }
};

// How an item glows (#580): heat (a hot ingot: dark red -> orange -> yellow-white as it gets hotter) or a constant glow
// from resources/data/item_glow.txt (radioactive materials). strength 0 = no glow. Used by the held item; the inventory,
// hotbar and machine-slot icons can draw it over the icon.
struct ItemGlow { Color color = BLACK; float strength = 0.0f; };
ItemGlow Item_GlowOf(const std::string& id, float heat);
inline ItemGlow Item_Glow(const InvSlot& s) { return s.empty() ? ItemGlow{} : Item_GlowOf(s.id, s.heat); }

// (#5637) The pickup filter: per material collect (no rule, the default), keep up to N, or leave. It applies to what
// digging, drops and pickups would create (Inventory::pickUp), never to crafting, trading, machine takes or graves.
// Saved in the player record; a joined player's rules go to the host (MsgPickupRules), which applies them.
struct PickupFilter {
    std::unordered_map<std::string, int> keepUpTo; // item -> the most to hold; 0 = leave; no entry = collect
    void collect(const std::string& id) { keepUpTo.erase(id); }
    void leave(const std::string& id) { keepUpTo[id] = 0; }
    void keep(const std::string& id, int n) { keepUpTo[id] = n > 0 ? n : 0; }
    void clear() { keepUpTo.clear(); }
    // How much of `amount` to take while `held` is already carried.
    double allowed(const std::string& id, double held, double amount) const;
};

class Inventory {
public:
    // The 10 x 5 grid (as wide as the hotbar, #495), then the hotbar's 10 cells (#209: the hotbar holds real stacks;
    // keys 1-0 = cells kGrid..kSlots-1).
    static constexpr int kCols = 10, kRows = 5, kGrid = kCols * kRows, kHotbar = 10, kSlots = kGrid + kHotbar;
    // Saves before #495 had a 9 x 5 grid: their hotbar and off-hand cells sit kGrid - kOldGrid lower.
    static constexpr int kOldGrid = 45;
    static int SavedCell(int i, int savedCols) { return savedCols != kCols && i >= kOldGrid ? i + kGrid - kOldGrid : i; }
    // The off-hand cell (#165) after them: what the other hand holds (a shield: RMB blocks; a torch later). Nothing is
    // filled into it or taken from it except by hand, and it is used last when paying for something.
    static constexpr int kOffHand = kSlots, kCells = kSlots + 1;
    // (#3552) The most a slot or pack cell read from a save may hold, in hundredths. A stack is at most 819200 (8192 units);
    // this is a million times that, and int64 sums over every cell of every pack still cannot overflow.
    static constexpr int64_t kMaxSavedCenti = 1000000000000;
    int preferred = -1; // a cell used first when taking items out (the selected hotbar cell: the tool in hand wears)
    Inventory() : slots(kCells) {}
    const InvSlot& offHand() const { return slots[kOffHand]; }
    // Mining produces fractional amounts: hundredths go into the grid, smaller remainders carry over.
    void addFractional(const std::string& id, float amount);
    // Returns what did not fit (the grid is full); `overflowed` is set so the game can say so.
    // heat (#580): how hot what comes in is (0 cold .. 1 straight out of a furnace); stacks it joins average it by amount.
    // credit false (#1728): don't count it in `obtained` (a stack already counted when it went onto the cursor comes back in).
    // fresh (#3802): ticks to carry as-is (a stack that already aged somewhere); -1 (default) = compute from shelf days as today.
    double addAmount(const std::string& id, double amount, float heat = 0.0f, bool credit = true, int64_t fresh = -1);
    // (#1728) Count what was obtained without adding it to a cell: a machine take that goes straight onto the cursor never passes
    // addAmount. Credits `obtained` exactly as addAmount / addInstance do (an item with data: one, plus the old tool id a composed
    // tool counts as); never the pickup feed or onAdded (the cursor take is not a pickup; a server credits its joined players itself).
    void noteObtained(const std::string& id, double amount, const std::string& data = std::string());
    // (#5637) Pickups go in through these: only what the filter allows. What it leaves is not created (a pile keeps it).
    PickupFilter pickup;
    const InvSlot* onHand = nullptr; // the stack on the window's cursor: it counts toward "keep up to N"; the game window sets it
    double carried(const std::string& id) const { return this->amount(id) + countInstances(id) + (onHand && !onHand->empty() && onHand->id == id ? onHand->amount() : 0.0); }
    double wanted(const std::string& id, double amount) const { return pickup.allowed(id, carried(id), amount); }
    void pickUp(const std::string& id, int count) { addAmount(id, wanted(id, count)); }
    double pickUpFractional(const std::string& id, float amount); // as addFractional; returns what the filter let through
    void cool(float dt);           // hot stacks cool to nothing over kCoolSeconds (#580)
    static constexpr float kCoolSeconds = 90.0f;
    static constexpr int64_t kTicksPerDay = 72000; // (#3802) 1200 s day at 60 Hz
    void spoil(int64_t dtTicks); // (#3802) age tracked stacks; spent ones become rot
    // (#3906) A joined client's copy: it ages in step with the host's but never rots (the host's deltas say what did).
    void ageMirror(int64_t dtTicks);
    int64_t freshOf(const std::string& id) const;        // (#3906) the plain tracked stacks' freshness, by amount; -1 none
    int64_t freshOfAmount(const std::string& id, double amount) const; // (#6748) as freshOf, over only the cells removeAmount would take for `amount`
    void setFresh(const std::string& id, int64_t ticks); // (#3906) every plain stack of `id` takes it
    void add(const std::string& id, int count) { if (count > 0) addAmount(id, count); }
    bool remove(const std::string& id, int count) { return removeAmount(id, count); }
    // Plain items only (#1446): add, remove, count and amount never touch a cell with data, so paying for a recipe or a
    // build never takes someone's weapon. Items with data go in with addInstance and out with takeInstance (a cell).
    bool removeAmount(const std::string& id, double amount);
    // (#5638) With `packs` set, count, amount and removeAmount (so crafting and building too) include what the open packs
    // hold: 1 backpack and 2 pouches, the first in cell order. all() and the grid operations stay the inventory's own.
    // Not set on any player yet (slice 2, with the pack item).
    PackTable* packs = nullptr;
    // One host step each; false = refused and nothing changed: the pack is not held and open, the amount is not there, or
    // the other side has no room for all of it. Packs take plain items only, no tools.
    bool packPut(uint32_t n, int cell, double amount);      // from inventory cell `cell`
    bool packTake(uint32_t n, int packCell, double amount); // from the pack's cell, into the inventory
    // A what-if copy: its packs are a snapshot in `scratch`, so trying something on it never touches the real table.
    Inventory trial(PackTable& scratch) const;
    int count(const std::string& id) const;     // whole units
    double amount(const std::string& id) const; // with the fraction
    // (#1446) One item with its own record into an empty cell (a tool prefers an empty hotbar cell, as plain tools do).
    // Returns the cell, or -1 when no cell is free (overflowed is set). data "" adds one plain unit instead.
    int addInstance(const std::string& id, const std::string& data, float heat = 0.0f, bool credit = true); // credit false (#1728): see addAmount
    InvSlot takeInstance(int cell);             // the cell's item, record and all; the cell is emptied (an empty slot if none)
    int countInstances(const std::string& id) const; // items of `id` that carry data
    int held(const std::string& id) const { return count(id) + countInstances(id); } // (#1449) possession: plain ones and copies with data
    bool setInstanceData(int cell, const std::string& newData); // a held item's record changed (wear, sockets); false if no such item
    bool stampInstanceData(int cell, const std::string& newData); // (#3695) as setInstanceData, but a plain single-unit cell may gain its first record; false if empty, a multi-unit stack, or newData empty
    int findInstance(const std::string& id, const std::string& data) const; // the cell holding exactly that item, -1 none
    // (#1446) With `journal` on (a server, for each remote player), every change to an item with data is logged here:
    // +1 added, -1 taken, 0 its record changed to newData. The server drains it into InventoryDelta messages each tick.
    struct InstanceChange { std::string id; int sign = 0; std::string data, newData; };
    std::vector<InstanceChange> instanceLog;
    bool journal = false;
    bool canCraft(const Recipe& r) const;
    bool craft(const Recipe& r);
    // (#1613) Takes n of a composed class's head part: forged heads (with a record) first, the best quality first (then the
    // lowest cell), then plain ones. Returns the quality the tool gets (the average of the heads taken, a plain one 100,
    // rounded down; a sword takes 2 blades), or -1 (nothing taken) when there aren't n.
    int takeHeadParts(const std::string& id, int n);
    void clear() {
        if (journal) for (const InvSlot& s : slots) if (!s.empty() && s.hasData()) instanceLog.push_back({ s.id, -1, s.data, {} }); // (#1446)
        for (auto& s : slots) s = InvSlot{};
        partial.clear(); obtained.clear();
    }
    // Everything ever obtained (crafted, mined, taken from machines), whatever happened to it since:
    // quest tasks count these. Saved with the game.
    std::unordered_map<std::string, double> obtained;
    double obtainedTotal(const std::string& id) const {
        if (id.rfind("any_", 0) == 0) { double t = 0.0; for (const auto& kv : obtained) if (ItemMatches(id, kv.first)) t += kv.second; return t; }
        auto it = obtained.find(id); return it == obtained.end() ? 0.0 : it->second;
    }
    // Whole units of everything held (a copy).
    std::unordered_map<std::string, int> all() const;
    std::vector<InvSlot>& grid() { return slots; }
    const std::vector<InvSlot>& grid() const { return slots; }
    void swapSlots(int a, int b);  // move/swap two cells, merging same items up to the stack limit
    void sort();                   // the main grid by kind, then name; merges partial stacks (the hotbar stays as it is)
    bool overflowed = false;       // set when something did not fit; the game clears it after warning
    // Pickup feed (#208): called with what actually went in (not what overflowed); the game sets it on the player's
    // inventory. muted > 0 (loading a save) skips it.
    std::function<void(const std::string&, double)> onAdded;
    int muted = 0;
    MicroLedger microCredit; // (#3405) the sub-centi remainder a microblock charge or refund leaves (kept per player, saved with the slots)
    // The open packs into `out`; how many.
    int openPacks(uint32_t (&out)[kActivePacks]) const;
private:
    // Room for `id` across the grid in hundredths (existing stacks plus empty slots).
    int64_t room(const std::string& id) const;
    Pack* openPack(uint32_t n) const; // null: not held, closed, or no such pack
    int64_t packCenti(const std::string& id) const;
    std::vector<InvSlot> slots;
    std::unordered_map<std::string, float> partial;
};

extern Inventory& inventory;   // the local PlayerSession's (#313)

#endif
