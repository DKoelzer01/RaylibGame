#ifndef SPELLHOST_H
#define SPELLHOST_H

// (#2595, the spell grammar #2578; spec build/spec-spell-phase1.md section 4.4 and 5.1) The server side of spells: what the owner of
// a world (offline, a host, a dedicated server) does for a spell request. This file holds the pure rules a test can drive with an
// inventory and a tome; the hostserver and the offline game call them and do the sending.

#include "tome.h"

#include <cstdint>
#include <string>

class Inventory;

// The data a spell needs (mana kinds, spell tokens, foci), loaded on first use: nothing in the game loads them at start, only the
// tests did. Cheap when loaded; false when a table would not load (the caller refuses).
bool SpellHost_EnsureTables();

struct SpellEditResult {
    bool ok = false;
    std::string error;       // the text for "Inscribing failed: <error>" when !ok
    uint32_t book = 0;       // the book the slot now lives in (a new one after a plain copy was converted)
    bool converted = false;  // a plain copy became an inscribed one: the inventory changed (the caller sends the deltas first)
};

// Inscribes `program` (the text of a spell graph, or "" to clear the slot) into `slot` of the focus `item` the player holds.
// book 0: the player must hold a plain copy, it becomes an instance with a new book (a plain wand's book starts with the starter
// in slot 0); else the copy carrying that book's record must be in the inventory. Refused (nothing changed) when `item` is not a
// focus, the slot does not exist, `winding` (a cast is under way), the program does not parse or compile for this focus with the
// team's unlocked tokens (`allTokens`: creative), or the converted copy has no room. On success the book holds the canonical text.
SpellEditResult SpellHost_ApplyEdit(Inventory& inv, const std::string& item, uint32_t book, int slot, const std::string& program,
                                    const TomeState& team, bool allTokens, bool winding);

#endif
