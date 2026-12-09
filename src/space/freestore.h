#pragma once
// (#3289 P11b) Free storage objects (free_objects.txt kinds with slots: crate, barrel): their cells live in the plot
// (Plot::freeStore, saved with it) and are moved by hand only, through the chest screen (gameui.cpp, GameUI_OpenFreeStore).
//
// The authority (single player, or the server for a joined player) changes the cells with FreeStore_Put / FreeStore_Take;
// the caller moves the items in and out of the player's inventory. A joined client never changes the cells or its
// inventory itself: FreeStoreAct_* send a part request (NetPartOp StorePut / StoreTake, gFreeStoreRequest) and the server
// answers with a PlotEdit StoreCell for every cell it changed (to everyone) and inventory deltas (to the requester).
// Items with their own record (data) are never stored (Plot::storePut refuses them).
#include <cstdint>
#include <functional>
#include <string>
#include "inventory.h"

class Plot;

// The kind's cell count (free_objects.txt slots), 0 when the object is not there or holds nothing.
int FreeStore_Slots(const Plot& plot, uint32_t freeId);
// The stack in a cell (empty when none).
InvSlot FreeStore_Cell(const Plot& plot, uint32_t freeId, int cell);

// Authority. Up to s.centi of s into `cell` (empty, or the same plain item, up to its stack limit); cell < 0: the cells
// holding that item first, then empty ones. Returns the hundredths placed (0: refused or full).
int64_t FreeStore_Put(Plot& plot, uint32_t freeId, int cell, const InvSlot& s);
// Authority. Up to `centi` (<= 0: all) out of `cell`. Returns what came out (empty if nothing).
InvSlot FreeStore_Take(Plot& plot, uint32_t freeId, int cell, int64_t centi);
// Authority. Up to `centi` of `item` out of whichever cells hold it (the last cell first). Returns what came out.
InvSlot FreeStore_TakeItem(Plot& plot, uint32_t freeId, const std::string& item, int64_t centi);
// A cell set to exactly `s` (a client applying the server's StoreCell). False when the object or cell is not there.
bool FreeStore_SetCell(Plot& plot, uint32_t freeId, int cell, const InvSlot& s);

// The player's actions (the UI). bodyId: the local Planetoid id.
// The caller has taken `s` off the cursor or out of the inventory. Returns the hundredths placed; what was not placed is
// the caller's to put back. Joined: the items go back into the inventory, the request goes out and the returned amount is
// what the server is asked to place (its inventory delta takes them again).
int64_t FreeStoreAct_Put(uint64_t bodyId, uint32_t plotId, uint32_t freeId, int cell, const InvSlot& s);
// Up to `centi` (<= 0: all) of a cell. held != nullptr: onto the cursor (`held`, which is empty or the same plain item),
// else into the inventory. Joined: into the inventory (the server's delta), then onto the cursor once it arrives.
void FreeStoreAct_Take(uint64_t bodyId, uint32_t plotId, uint32_t freeId, int cell, int64_t centi, InvSlot* held);
// Up to `count` of item out of the cells into the inventory (the scroll wheel's pull).
void FreeStoreAct_TakeItem(uint64_t bodyId, uint32_t plotId, uint32_t freeId, const std::string& item, int count);

// Set while joined (main.cpp): op 0 put (cell < 0: anywhere), 1 take a cell (item ""), 1 with cell < 0 take `item`
// from any cell; centi <= 0 on a take: all.
using FreeStoreRequest = std::function<void(uint64_t bodyId, uint32_t plotId, uint32_t freeId, int op, int cell, const std::string& item, int64_t centi)>;
extern FreeStoreRequest gFreeStoreRequest;
