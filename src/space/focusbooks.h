#ifndef FOCUSBOOKS_H
#define FOCUSBOOKS_H

// (#2595, the spell grammar #2578; spec build/spec-spell-phase1.md section 2.4) Focus books: where the spell programs of a focus live.
// Every record on an item is too short for a program (511 characters in a save slot and a grave token, 255 on the wire), so an
// inscribed focus carries only "b=<book id in base 36>" and the program text sits in this table, owned by the server and saved
// with the world. A plain focus (crafted, from the Catalog) has no record: a plain wand casts the starter spell from slot 0, a plain
// staff or scepter has empty slots. The client holds a mirror of the books it needs; the table type is the same.

#include "foci.h"

#include <cstdint>
#include <cstdio>
#include <string>

constexpr int kFocusBookSlots = 6;         // the most slots any focus has (the scepter)
constexpr int kFocusBookProgramChars = 415; // a program line in the save: SpellGraph's 400 characters with room to spare
constexpr int kFocusBookMax = 100000;      // books a save may hold: a bound for a corrupt or hostile file

uint32_t FocusBooks_New();                                    // a new empty book; its id is never 0 and never reused; saved
bool FocusBooks_Has(uint32_t book);
const std::string& FocusBooks_Get(uint32_t book, int slot);   // "" for an empty slot, an unknown book or a bad slot
// Stores the canonical program text of one slot ("" clears it). False (nothing changed) for an unknown book, a bad slot, or text
// that is too long or holds white space or control characters (a program has none).
bool FocusBooks_Set(uint32_t book, int slot, const std::string& canonical);
// A client mirror: creates the book with that id when it is missing (the server's ids are the truth) and sets the slot.
bool FocusBooks_Mirror(uint32_t book, int slot, const std::string& canonical);
void FocusBooks_Clear();
int FocusBooks_Count();

// The save block: "focus_books <next id>", one "fb <id> <slot> <program>" line a filled slot, "focus_books_end". Nothing when empty.
std::string FocusBooks_Text();
bool FocusBooks_LoadText(const std::string& text);            // replaces everything; false (table cleared) on a bad block
void FocusBooks_Save(FILE* f);
// For the world loader (beside Teams_LoadLine): true when `tok` was "focus_books", the whole block is read; lines may be any length.
bool FocusBooks_LoadLine(const char* tok, FILE* f);

// The item record of an inscribed focus ("b=<base 36>", at most 9 characters) and back; book 0: a plain copy, no record.
uint32_t Focus_BookId(const std::string& record);             // 0 when the record is not a book
std::string Focus_Record(uint32_t book);
// The program a focus casts from `slot`: the book's, or for a plain wand (book 0) the starter in slot 0. "" is an empty slot.
std::string Focus_Program(const FocusType& f, uint32_t book, int slot);

#endif
