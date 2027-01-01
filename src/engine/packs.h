#ifndef PACKS_H
#define PACKS_H

// (#5638 slice 1) Pouches and backpacks. The pack item's record holds only "pk=<n>"; what is in it lives here, in a table the
// host owns and saves with the world. So copying a pack's record (creative, a bug) makes a second handle to the same
// contents, never more items. Moving in and out: Inventory::packPut / packTake. No pack item exists yet (slice 2).

#include <cstdint>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

struct Inventory; // declared in inventory.h; Pack_Make only needs a reference

struct PackCell { std::string id; int64_t centi = 0; int64_t freshLeft = -1; }; // id "" = empty; hundredths, as InvSlot
struct Pack {
    int tier = 0;              // 0 pouch, 1-3 backpack I-III
    std::string upgrades;      // (slice 5) one token, "" = none
    std::vector<PackCell> cells;
};
int Pack_Cells(int tier);      // 40, 60, 80, 100 (GUESS, from the design)
constexpr int kPackTiers = 4, kPackCellUnits = 100;
constexpr int kActiveBackpacks = 1, kActivePouches = 2, kActivePacks = kActiveBackpacks + kActivePouches; // the rest stay closed

struct PackTable {
    std::map<uint32_t, Pack> packs;
    // A number is not handed out again: erased ones stay below `next`, and reading a player record raises it past the record's
    // pk= (a record can reach disk when the world file does not: a crash). A record not read yet is not covered.
    uint32_t next = 1;
    void seen(uint32_t n) { if (n >= next) next = n + 1; }
    uint32_t create(int tier); // a new empty pack's number
    // The pack was destroyed with no place to spill (as any stack lost there): its contents go with it, with a log line.
    // A path that does not call this leaves the entry in the table: an orphan, never an item lost by the table itself.
    void lose(uint32_t n, const char* why);
};
PackTable& Packs_Host();       // the world's table
void Packs_AttachLocal(Inventory& inv); // local/host inventory reads the world's table (#5638)
void Packs_Detach(Inventory& inv);      // a joined client's inventory has no local table
uint32_t Pack_Number(const std::string& itemData); // 0 = not a pack
const char* Pack_ItemId(int tier); // 0 pouch, 1-3 backpack_1..backpack_3; clamp tier to 0..3
bool Pack_Make(Inventory& inv, PackTable& table, int tier);
void Packs_Save(const PackTable& t, FILE* f);      // the world file's lines: pack, pack_cell, pack_next
bool Packs_LoadLine(PackTable& t, const char* tok, FILE* f);

#endif
