#ifndef COMPOSED_H
#define COMPOSED_H

// (#1449, #1446, #1219) Composed items: one item per class (tool_pickaxe, weapon_sword, ...); each copy carries its parts in
// its own data (itemdata.h: h head, g handle, b binding materials; q quality %; s sockets; w wear used). Classes come from
// resources/data/composed_classes.txt, materials from part_materials.txt; every stat comes from the parts here, in one place.
// Old per-material tool ids (stone_pickaxe, bronze_axe ...) convert through Composed_FromLegacy.

#include <map>
#include <string>
#include <vector>
#include "tools.h"
#include "gear.h"

struct PartMaterial {
    std::string id, name;
    unsigned char r = 128, g = 128, b = 128;
    int tier = 0;
    float hardness = 0.0f, toughness = 0.0f, density = 0.0f;
    int sockets = 0;
    float factor = 1.0f; // as a handle or binding: its durability factor
};

struct ComposedClass {
    std::string id, role, toolType, weaponClass, headPart, noun;
};

// (#2232) One row of resources/data/gems.txt. status is a StatusKind word ("none", "burn", "chill", "shock", "bleed",
// "poison"; src/space/melee.cpp maps it); the x fields multiply the copy's stat (1 = no change); mineTier is added to
// a tool's mining tier (0 for weapons and most gems).
struct GemDef {
    std::string id, label, status;
    float durability = 1.0f, damage = 1.0f, poise = 1.0f;
    int mineTier = 0;
};

struct ComposedStats {
    bool valid = false;            // a known class with a known head
    std::string cls, head, handle, binding;
    ToolSpec tool;                 // type (Hands for weapons) and tier, from the class and the head
    int durability = 0;            // strokes before it breaks: 25 x head toughness x handle and binding factors x quality
    float damage = 0.0f;           // a light hit's base damage: (3 + 3 x head hardness) x quality
    float digSpeed = 1.0f;         // against its tier's usual (1 for the default parts)
    float weight = 0.0f;           // kg
    int sockets = 0;
    std::vector<std::string> gems; // (#1219) set in its sockets ("j="), at most sockets
    float quality = 1.0f;          // the anvil's quality (q %, 75-130, #1613; machines make 100)
    int qualityPct = 100;          // q clamped, for the grade (Forge_Grade: Crude, Common, Fine, Masterwork)
    int wear = 0;                  // strokes used (w)
    int headTier = 0;              // (#1613) the head material's tier, also for classes with no tool type (a hammer)
    std::string name;              // "Bronze pickaxe"
    GearMods mods;  // (#3351) the live affixes of the copy (empty when none, or when it is worn out)
};

// (#1613) The quality range: hand-forging scores 75..130 (Forge_Quality); a record's q is clamped to it.
constexpr int kComposedQualityMin = 75, kComposedQualityMax = 130;

bool Composed_Load(const char* classesPath = "resources/data/composed_classes.txt", const char* materialsPath = "resources/data/part_materials.txt", const char* gemsPath = "resources/data/gems.txt");
bool Composed_Is(const std::string& id);                    // a composed class
const ComposedClass* Composed_Class(const std::string& id);
const PartMaterial* Composed_Material(const std::string& id);
std::vector<std::string> Composed_MaterialIds(); // every part material, sorted (#1449: one icon per class and head)
std::string Composed_HeadOf(const std::string& id, const std::string& data); // a composed copy's head material, or ""
ComposedStats Composed_Stats(const std::string& id, const std::string& data);
// The record for a new item: head, handle and binding materials ("" handle or binding: the head's default), quality %.
std::string Composed_MakeData(const std::string& head, const std::string& handle = {}, const std::string& binding = {}, int qualityPct = 100);
// (#1449) The assembly hook: the record for a class made from part items, as a grid or anvil recipe consumes them. A part item
// is named <material>_<part>: the class's head part with '_' for spaces (bronze_pick_head, steel_blade, flint_spearhead), or
// handle / binding (wood_handle, leather_binding); the material is a part_materials.txt row. Other ingredients are ignored.
// A missing handle or binding takes the head's default; no head: "" (the recipe is wrong: the item stays plain).
std::string Composed_FromParts(const std::string& cls, const std::vector<std::string>& ingredients, int qualityPct = 100);
// (#1613) The smith's hammer (tool_hammer): forging at an anvil needs one in hand whose tier is at least the metal's
// (Forge_Apply's hammerTier). Its tier is its head's (stone 1 works copper and bronze, bronze and iron 2 work iron, steel 3
// works steel); 0 when the item isn't a hammer or is worn out.
int Composed_HammerTier(const std::string& id, const std::string& data);
// Wears a composed copy by `strokes` (a forging stroke each, a tool use each): the record with w raised. *broken is set
// when that used it up (wear >= durability; the caller removes the item, as a broken tool). "" if it isn't a valid copy.
std::string Composed_AddWear(const std::string& id, const std::string& data, int strokes, bool* broken = nullptr);
// Whether a player holding (heldId, heldData) may strike an anvil whose job is metalTier (Forge_MetalTier of the job's
// item; 0: any hammer): Ok, NoHammer (none in hand, or worn out), TooWeak (its tier is under the metal's).
enum class AnvilStrike { Ok, NoHammer, TooWeak };
AnvilStrike Composed_AnvilStrike(const std::string& heldId, const std::string& heldData, int metalTier);
// (#1613) A forged head is a part item with its own record ("q=<quality %>", from the anvil); hafting it gives the tool
// that quality. Whether an item is the class's head part (bronze_pick_head for tool_pickaxe), and a part record's q
// (clamped to 75..130; 100 for a plain part).
bool Composed_IsHeadPartOf(const std::string& cls, const std::string& itemId);
int Composed_PartQuality(const std::string& partData);
// (#1219) The gems a socket takes and a gem's words in a tooltip ("Ruby (burns)"); (#2232) the gems are the rows of resources/data/gems.txt.
bool Composed_IsGem(const std::string& id);
const GemDef* Composed_Gem(const std::string& id); // the gem's row from gems.txt, or nullptr
std::string Composed_GemText(const std::string& id);
// (#1219, user 2026-11-22: a gem dropped onto a weapon in the inventory) The copy's record with that gem set in a free
// socket; "" if it isn't a gem, the item isn't a valid composed copy, or every socket is taken.
std::string Composed_SetGem(const std::string& cls, const std::string& data, const std::string& gem);
// An old per-material tool id (stone_pickaxe, bronze_axe, titanium_hoe) as its class and record; false for anything else.
bool Composed_FromLegacy(const std::string& oldId, std::string& cls, std::string& data);
// (#1449 T1) The reverse: a tool class's copy as the old id its head makes it ("tool_pickaxe" with a bronze head:
// "bronze_pickaxe"), so quests and tasks naming old tools ("get stone_pickaxe 1") count it. "" for weapons, a head that
// had no old tool (flint, bone) or not a composed tool.
std::string Composed_LegacyId(const std::string& cls, const std::string& data);
class Inventory;
struct InvSlot;
// (#1449) The single conversion point for old tools: every cell holding an old per-material tool (stone_pickaxe ...) becomes its
// class with the default parts (one item per cell). wearUsed (the old per-id wear, may be null): each id's wear moves into
// the first copy converted, and its entry goes. Only classes the item table knows are converted. Returns how many.
int Composed_ConvertInventory(Inventory& inv, std::map<std::string, int>* wearUsed);
// (#1449 part 3) What the UI shows for an item: a composed copy's name from its head ("Bronze pickaxe"); "" for anything else
// (the caller shows the item table's name). Its parts in a few lines (head, handle, binding, quality, sockets, wear).
std::string Composed_DisplayName(const std::string& id, const std::string& data);
std::string Composed_PartsText(const std::string& id, const std::string& data);

// (#1723) Assembly window engine call (model only): consumes the slots' part items out of inv (counts per
// resources/data/assembly_slots.txt; heads follow the #1613 forged-first quality rule) and adds one copy of cls
// with Composed_MakeData's record (quality = average head q, plain heads 100), filling out with the created
// InvSlot. False leaves inv unchanged; why: NoHead (head slot empty) / WrongPart (a slot id is not this class's
// part or its material unknown, mods non-empty, binding given for a class without a binding slot, cls not a
// composed class with a slots row) / NotEnough (fewer parts held than needed) / NoRoom (no empty grid cell for
// the copy after the inputs are taken, mirroring Inventory::canCraft #1449).
// The parts one assembled copy of cls takes (assembly_slots.txt); false when the class has no row (armour). binding 0: no slot.
bool Composed_SlotCounts(const std::string& cls, int& head, int& handle, int& binding);
struct AssemblySlots {
    std::string head;    // "<material>_<head part>", e.g. "bronze_pick_head"; a forged head carries q= data
    std::string handle;  // "<material>_handle", e.g. "wood_handle"; material must be a part_materials.txt row
    std::string binding; // optional, "<material>_binding"; empty = the class default binding
    std::string mods;    // always empty (hidden until mods exist, #1723)
};
enum class AssemblyWhy { Ok, NoHead, WrongPart, NotEnough, NoRoom };
bool Composed_Assemble(const std::string& cls, const AssemblySlots& slots, Inventory& inv, InvSlot& out, AssemblyWhy* why);

#endif
