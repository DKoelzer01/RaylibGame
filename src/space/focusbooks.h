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
#include <vector>

constexpr int kFocusBookSlots = 6;         // the most slots any focus has (the scepter)
constexpr int kFocusBookProgramChars = 415; // a program line in the save: SpellGraph's 400 characters with room to spare
constexpr int kFocusBookMax = 100000;      // books a save may hold: a bound for a corrupt or hostile file
constexpr int kFocusBookGraceSweeps = 2; // (#2922) GUESS: a book unreferenced in this many sweeps in a row is dropped

uint32_t FocusBooks_New();                                    // a new empty book; its id is never 0 and never reused; saved
bool FocusBooks_Has(uint32_t book);
const std::string& FocusBooks_Get(uint32_t book, int slot);   // "" for an empty slot, an unknown book or a bad slot
// Stores the canonical program text of one slot ("" clears it). False (nothing changed) for an unknown book, a bad slot, or text
// that is too long or holds white space or control characters (a program has none).
bool FocusBooks_Set(uint32_t book, int slot, const std::string& canonical);
// A client mirror: creates the book with that id when it is missing (the server's ids are the truth) and sets the slot.
bool FocusBooks_Mirror(uint32_t book, int slot, const std::string& canonical);
void FocusBooks_Remove(uint32_t book);                        // frees a book no item has named; its id is not reused
void FocusBooks_Clear();
int FocusBooks_Count();
// (#2922) One sweep: a book in referenced has its misses cleared; any other book gains a miss, and one that reaches kFocusBookGraceSweeps is erased (its id appended to *dropped when given). Returns how many were dropped.
int FocusBooks_Sweep(const std::vector<uint32_t>& referenced, std::vector<uint32_t>* dropped = nullptr);
// (#2922) Every book id named by a "b=<base 36>" token anywhere in text (a save's text), sorted, no duplicates. A token is "b=" and the run of [0-9a-z] after it; a run of 0 or more than 7 characters is not a record. Over-matching only keeps a book alive.
std::vector<uint32_t> FocusBooks_Referenced(const std::string& text);
// (#2922) The files whose item records keep books alive: the world save itself and every "<uuid>.player" file in playerDir (sorted), nothing else (no backups, .tmp or .bak). A missing playerDir: the world alone. {} when playerDir exists but cannot be listed.
std::vector<std::string> FocusBooks_SweepPaths(const std::string& worldSave, const std::string& playerDir);
// (#2922) One sweep over those files' text: -1 (nothing changed, one warning) when paths is empty or any file cannot be read; else FocusBooks_Sweep over FocusBooks_Referenced of the text, one log line per dropped book, the count. Lines of the focus_books block itself (first word "fb" or "fbm") are not scanned.
int FocusBooks_SweepFiles(const std::vector<std::string>& paths, std::vector<uint32_t>* dropped = nullptr);

// The save block: "focus_books <next id>", one "fb <id> <slot> <program>" line a filled slot, one "fbm <id> <misses>" line a book with misses > 0, "focus_books_end". Nothing when empty.
std::string FocusBooks_Text();
bool FocusBooks_LoadText(const std::string& text);            // replaces everything; false (table cleared) on a bad block
void FocusBooks_Save(FILE* f);
// For the world loader (beside Teams_LoadLine): true when `tok` was "focus_books", the whole block is read; lines may be any length.
bool FocusBooks_LoadLine(const char* tok, FILE* f);

// The item record of an inscribed focus ("b=<base 36>", at most 9 characters) and back; book 0: a plain copy, no record.
uint32_t Focus_BookId(const std::string& record);             // 0 when the record is not a book
std::string Focus_Record(uint32_t book);
class Inventory;
// (#3675) The cell holding the copy of `item` inscribed with `book`, whatever gear keys its record carries; -1 when none.
int Focus_FindCell(const Inventory& inv, const std::string& item, uint32_t book);
// The program a focus casts from `slot`: the book's, or for a plain wand (book 0) the starter in slot 0. "" is an empty slot.
std::string Focus_Program(const FocusType& f, uint32_t book, int slot);

#endif
