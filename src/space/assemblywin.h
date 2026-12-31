#ifndef ASSEMBLYWIN_H
#define ASSEMBLYWIN_H

// (#1723 s2) The tool/weapon assembly window: a model (no ImGui, unit-tested in assemblywin.cpp) and a minimal
// draw on top. Slots fill from inventory cells or from material picks that sub-craft the part through
// Crafting_Request (#854); assembling goes through Composed_Assemble (#1449). The window never forges, never
// toasts and has no mods slot. s3 opens it beside the crafting screen. Layout data:
// resources/data/assembly_slots.txt (class | head part | head | handle | binding).

#include <functional>
#include <string>
#include <vector>
#include "composed.h" // AssemblySlots, AssemblyWhy, Composed_Assemble

class Inventory;
struct InvSlot;
struct Recipe;

enum class AssemblyPartSlot { Head, Handle, Binding }; // the mods slot stays hidden until mods exist (#1723)

struct AssemblyWin {
    std::string cls;      // the composed class being assembled ("tool_pickaxe"); "" = none chosen
    AssemblySlots slots;  // the chosen part item ids ("" = empty slot)
    AssemblySlots last;   // the last successfully assembled slots ("same again")
    bool hasLast = false;
};

// The slot layout for cls from assembly_slots.txt; false when the class has no row.
bool AssemblyWin_SlotDef(const std::string& cls, std::string& headPart, int& headCount, int& handleCount, int& bindingCount);

// (#5530) The shapes: a class of assembly_slots.txt has its own cell on the Crafting screen, with no recipe line.
const std::vector<std::string>& AssemblyWin_Classes(); // in file order
// The cell is shown: one of its head parts (any material) has been had, and no unlock or research holds it back. Creative: always.
bool AssemblyWin_Known(const std::string& cls);
// What one copy with a `material` head takes, in the form of a recipe (wood handles, fibre binding where it has the slot).
Recipe AssemblyWin_ShapeRecipe(const std::string& cls, const std::string& material);
bool AssemblyWin_Takes(const std::string& cls, const std::string& itemId); // itemId fits one of its slots
// The material of the first head `inv` holds enough of for cls; "" when none.
std::string AssemblyWin_HeldHead(const std::string& cls, const Inventory& inv);
// It can be assembled now: a head is held, and the handles are held or one click crafts them (the binding may stay empty).
bool AssemblyWin_CanMake(const std::string& cls, const Inventory& inv);

struct AssemblyPartOption {
    std::string id;                   // the part item "<material>_<part>"
    int held = 0;                     // Inventory::held: plain stacks plus copies with data
    bool craftable = false;           // a recipe makes it and inv covers its inputs
    std::vector<std::string> missing; // "<n> more <want>" per unmet input; {"no recipe"}; empty when held > 0
};
// Every part item the slot can take for cls, in material order, with what the inventory holds and what is missing.
std::vector<AssemblyPartOption> AssemblyWin_Options(const std::string& cls, AssemblyPartSlot slot, Inventory& inv);
// Fill a slot from a held part id: it must be this class's part for the slot. False leaves the slot unchanged.
bool AssemblyWin_FillFromPart(AssemblyWin& w, AssemblyPartSlot slot, const std::string& partId, Inventory& inv);
// The recipe in itemDB.recipes() whose output is partId, -1 when none.
int AssemblyWin_PartRecipe(const std::string& partId);
// Sub-craft one partId through Crafting_Request on its recipe.
bool AssemblyWin_SubCraft(const std::string& partId);
// (#5589) Set while joined: Assemble goes to the server, whose inventory is the truth (the changes come back as deltas).
inline std::function<void(const std::string& cls, const AssemblySlots& slots)> gAssembleRequest;
// Assemble through Composed_Assemble; on success remembers the slots for "same again". Joined (gAssembleRequest set): the same
// checks run on a copy of inv, inv and out's source stay the server's to change, and the request is sent; true = it was sent.
bool AssemblyWin_Assemble(AssemblyWin& w, Inventory& inv, InvSlot& out, AssemblyWhy* why);
// Restore the last assembled slots; false when nothing was assembled yet.
bool AssemblyWin_SameAgain(AssemblyWin& w);
// The reason words for an assemble result (the caller toasts; this module never does).
std::string AssemblyWin_WhyText(AssemblyWhy why);
// The window (minimal ImGui over the model): slot rows, option buttons (disabled with their missing text when
// not held and not craftable), "Same again", "Assemble" with the last reason inline. Uses the global inventory.
void AssemblyWin_Draw(AssemblyWin& w);

#endif
