#pragma once

// Foci (#1253, casting slice c; the magic doc section 2): the wand, staff and scepter a spell is built into. A focus caps
// the complexity of a spell (parts, effects), holds a few spells and switches between them with the spell keys. The table
// is data (resources/data/foci.txt, in tier order). Pure rules here; the item, the editor and the cast message come later.

#include "spells.h"

#include <string>
#include <vector>

struct FocusType {
    std::string id, name;
    int maxParts = 0;        // shape + effects + modifiers a spell in it may have
    int maxEffects = 0;
    int slots = 0;           // spells it holds
    int windupPermille = 1000; // x the base wind-up (bigger foci are slower)
};

bool Foci_LoadText(const std::string& text, std::string& error);  // replaces the table only on success
bool Foci_Load(const char* path = "resources/data/foci.txt");
const std::vector<FocusType>& Foci_Types();
int Foci_Find(const std::string& id);   // -1 unknown

enum class FocusFit { Fits, Empty, TooManyParts, TooManyEffects, BadSlot };
FocusFit Focus_Fits(const FocusType& f, const Spell& sp);
const char* Focus_FitText(FocusFit fit);   // for the editor ("" when it fits)

// What a held focus carries: its type and the spells built into its slots (an empty Spell is an empty slot).
struct FocusState {
    int type = -1;                 // index into Foci_Types(), -1 none
    std::vector<Spell> spells;     // size = the type's slots
    int active = 0;                // the slot the cast key uses
};

FocusState Focus_Make(int type);
// Builds `sp` into `slot`: refused (state unchanged) when the slot is out of range or the spell doesn't fit.
FocusFit Focus_SetSpell(FocusState& s, int slot, const Spell& sp);
// The active spell, nullptr when the slot is empty or there is no focus.
const Spell* Focus_Active(const FocusState& s);
// Switches to `slot` (a spell key); false when out of range. Cycle steps to the next filled slot in a direction (+1 / -1).
bool Focus_Select(FocusState& s, int slot);
bool Focus_Cycle(FocusState& s, int dir);
// The wind-up of the active spell in this focus: Cast_WindupSeconds x the type's factor.
float Focus_WindupSeconds(const FocusState& s, const Spell& sp);
