#ifndef SPELLLIBRARY_H
#define SPELLLIBRARY_H

// (#2920, the spell grammar #2578) Kept spells: each player's personal library and each team's spellbook, lists of
// (name, canonical program text, author). Server-owned. A put under a name the list already has replaces that entry (last
// write wins); every change raises the list's version. A locked token does not keep a spell out of a list (it can be
// viewed); inscribing it is what checks unlocks. The team's spellbook is the team store's "spells" section (teamstore.cpp);
// the personal libraries are "spell_library <uuid>" ... "spell_library_end" blocks of the world save.

#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

constexpr int kSpellLibraryMax = 32;   // GUESS: a player's own entries
constexpr int kSpellbookTeamMax = 64;  // GUESS: a team's entries
constexpr int kSpellEntryNameMax = 24; // bytes, of a name and of an author: TextSafe_MaxBytes(TextKind::Name)

struct SpellEntry { std::string name, program, author; };
struct SpellLibrary { uint32_t version = 0; std::vector<SpellEntry> entries; };

// "" when done, else why not (nothing changed). The program is stored in its canonical text; the name loses outer spaces.
std::string SpellLibrary_CleanName(const std::string& name); // the name as stored: sanitized, profanity masked, capped at kSpellEntryNameMax on whole UTF-8 sequences
std::string SpellLibrary_AuthorName(const std::string& name); // the author as stored: the session name, or "player" when it is empty, over-long or filtered
std::string SpellLibrary_Put(SpellLibrary& lib, int cap, const std::string& name, const std::string& program, const std::string& author);
std::string SpellLibrary_Remove(SpellLibrary& lib, const std::string& name);
// "version <n>" and one "spell<TAB>program<TAB>author<TAB>name" line an entry; "" for a list never written.
std::string SpellLibrary_Text(const SpellLibrary& lib);
void SpellLibrary_SetText(SpellLibrary& lib, const std::string& text); // replaces the list; bad lines are skipped

SpellLibrary& SpellLibrary_Personal(const std::string& uuid);
// Continuing a world as its owner on another PC: move the whole library from oldUuid to newUuid (overwriting it).
void SpellLibrary_ReplacePlayer(const std::string& oldUuid, const std::string& newUuid);
SpellLibrary& SpellLibrary_Team(int team);
std::string SpellLibrary_TeamText(int team);                        // the team store's section
void SpellLibrary_SetTeamText(int team, const std::string& text);
// A lone joiner's team spellbook goes into the new team's: names it lacks, while it has room.
void SpellLibrary_MergeTeam(int from, int into);
void SpellLibrary_Reset();                                          // every list (Teams_Reset)
void SpellLibrary_Save(FILE* f);                                    // the personal blocks
bool SpellLibrary_LoadLine(const char* tok, FILE* f);               // true when `tok` was "spell_library": the block is read

#endif
