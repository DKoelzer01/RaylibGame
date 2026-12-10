#pragma once

// Foci (#1253, casting slice c; the magic doc section 2): the wand, staff and scepter a spell is built into. A focus caps
// the complexity of a spell graph (nodes, effects, depth), holds a few spells and switches between them with the spell keys.
// The table is data (resources/data/foci.txt, in tier order). What a focus holds lives in its book (focusbooks.h); the v1
// spell model (parts, FocusState) went with #2596.

#include <string>
#include <vector>

struct FocusType {
    std::string id, name;
    int maxEffects = 0;      // effects one carrier may deliver
    int slots = 0;           // spells it holds
    int windupPermille = 1000; // x the base wind-up (bigger foci are slower)
    // (#2593, the spell grammar) What a spell graph may be in this focus (spellcompile.h); 0 = the table gives none.
    int maxNodes = 0;          // graph nodes, the root not counted
    int maxExpanded = 0;       // plan nodes a cast may expand to (repeats, twins and echoes count)
    int maxDepth = 0;          // trigger nesting
    int delayMs = 0;           // after a cast before the next may start
    int rechargeMs = 0;        // after the last filled slot's cast, before the first again
};

bool Foci_LoadText(const std::string& text, std::string& error);  // replaces the table only on success
bool Foci_Load(const char* path = "resources/data/foci.txt");
const std::vector<FocusType>& Foci_Types();
int Foci_Find(const std::string& id);   // -1 unknown
