#include "freestore.h"
#include "freecatalog.h"
#include "machineact.h" // MachineAct_ExpectOnCursor: a joined take onto the cursor
#include "plots.h"
#include "worldtypes.h" // Planetoid
#include <algorithm>

FreeStoreRequest gFreeStoreRequest;

int FreeStore_Slots(const Plot& plot, uint32_t freeId) {
    for (const FreeObj& f : plot.freeObjs)
        if (f.id == freeId) { const FreeKind* k = FreeCatalog_Get(f.kind); return k ? std::max(0, k->slots) : 0; }
    return 0;
}

InvSlot FreeStore_Cell(const Plot& plot, uint32_t freeId, int cell) {
    const auto it = plot.freeStore.find(freeId);
    if (it == plot.freeStore.end() || cell < 0 || cell >= (int)it->second.size()) return InvSlot{};
    return it->second[(size_t)cell];
}

namespace {
// One cell: what `s` can add to it (hundredths), 0 when the cell holds something else or the stack is full.
int64_t RoomIn(const InvSlot& c, const InvSlot& s) {
    if (!c.empty() && (c.id != s.id || c.hasData())) return 0;
    return std::max<int64_t>(0, (int64_t)StackLimit(s.id) * 100 - (c.empty() ? 0 : c.centi));
}
int64_t PutCell(Plot& plot, uint32_t freeId, int cell, const InvSlot& s, int slots) {
    const InvSlot have = FreeStore_Cell(plot, freeId, cell);
    const int64_t k = std::min(s.centi, RoomIn(have, s));
    if (k <= 0) return 0;
    InvSlot merged = have.empty() ? InvSlot{ s.id, 0, 0.0f, {} } : have;
    merged.heat = (float)((merged.heat * merged.centi + s.heat * k) / (double)(merged.centi + k)); // by amount, as merges do (#580)
    merged.centi += k;
    const InvSlot old = plot.storeTake(freeId, cell);
    if (!plot.storePut(freeId, cell, merged, slots)) { if (!old.empty()) plot.storePut(freeId, cell, old, slots); return 0; }
    return k;
}
}

int64_t FreeStore_Put(Plot& plot, uint32_t freeId, int cell, const InvSlot& s) {
    const int slots = FreeStore_Slots(plot, freeId);
    if (slots <= 0 || s.empty() || s.hasData() || cell >= slots) return 0; // (records: never, Plot::storePut)
    if (cell >= 0) return PutCell(plot, freeId, cell, s, slots);
    int64_t placed = 0;
    for (int pass = 0; pass < 2 && placed < s.centi; ++pass) // onto the same item first, then empty cells
        for (int i = 0; i < slots && placed < s.centi; ++i) {
            const InvSlot c = FreeStore_Cell(plot, freeId, i);
            if (pass == 0 ? c.empty() || c.id != s.id : !c.empty()) continue;
            InvSlot rest = s; rest.centi = s.centi - placed;
            placed += PutCell(plot, freeId, i, rest, slots);
        }
    return placed;
}

InvSlot FreeStore_Take(Plot& plot, uint32_t freeId, int cell, int64_t centi) {
    const int slots = FreeStore_Slots(plot, freeId);
    if (slots <= 0 || cell < 0 || cell >= slots) return InvSlot{};
    InvSlot all = plot.storeTake(freeId, cell);
    if (all.empty() || centi <= 0 || centi >= all.centi) return all;
    InvSlot out = all; out.centi = centi;
    all.centi -= centi;
    plot.storePut(freeId, cell, all, slots);
    return out;
}

InvSlot FreeStore_TakeItem(Plot& plot, uint32_t freeId, const std::string& item, int64_t centi) {
    const int slots = FreeStore_Slots(plot, freeId);
    InvSlot out;
    for (int i = slots - 1; i >= 0 && (centi <= 0 || out.centi < centi); --i) {
        const InvSlot c = FreeStore_Cell(plot, freeId, i);
        if (c.empty() || c.id != item) continue;
        const InvSlot got = FreeStore_Take(plot, freeId, i, centi <= 0 ? 0 : centi - out.centi);
        if (got.empty()) continue;
        if (out.empty()) { out = got; continue; }
        out.heat = (float)((out.heat * out.centi + got.heat * got.centi) / (double)(out.centi + got.centi));
        out.centi += got.centi;
    }
    return out;
}

bool FreeStore_SetCell(Plot& plot, uint32_t freeId, int cell, const InvSlot& s) {
    const int slots = FreeStore_Slots(plot, freeId);
    if (slots <= 0 || cell < 0 || cell >= slots) return false;
    plot.storeTake(freeId, cell);
    return s.empty() || plot.storePut(freeId, cell, s, slots);
}

// ---- The player's actions ----
namespace {
Plot* FindPlot(uint64_t bodyId, uint32_t plotId) {
    Planetoid* b = Planetoid::find(bodyId);
    return b && b->plots ? b->plots->byId(plotId) : nullptr;
}
}

int64_t FreeStoreAct_Put(uint64_t bodyId, uint32_t plotId, uint32_t freeId, int cell, const InvSlot& s) {
    if (s.empty() || s.hasData()) return 0;
    Plot* plot = FindPlot(bodyId, plotId);
    if (!plot) return 0;
    if (gFreeStoreRequest) {
        // Joined: the cells as we see them say how much fits; the items go back into the inventory, the server takes them
        // from the one it keeps (its delta then takes them here too) and tells everyone the cells.
        int64_t fits = 0;
        const int slots = FreeStore_Slots(*plot, freeId);
        for (int i = 0; i < slots; ++i) if (cell < 0 || i == cell) fits += RoomIn(FreeStore_Cell(*plot, freeId, i), s);
        const int64_t n = std::min(s.centi, fits) / 100 * 100; // whole units (the fraction stays in the inventory)
        if (n <= 0) return 0;
        ++inventory.muted; inventory.addAmount(s.id, n / 100.0, s.heat, false); --inventory.muted;
        gFreeStoreRequest(bodyId, plotId, freeId, 0, cell, s.id, n);
        return n;
    }
    return FreeStore_Put(*plot, freeId, cell, s);
}

void FreeStoreAct_Take(uint64_t bodyId, uint32_t plotId, uint32_t freeId, int cell, int64_t centi, InvSlot* held) {
    Plot* plot = FindPlot(bodyId, plotId);
    if (!plot) return;
    const InvSlot here = FreeStore_Cell(*plot, freeId, cell);
    if (here.empty() || (held && !held->empty() && held->id != here.id)) return;
    if (gFreeStoreRequest) {
        const int64_t want = centi <= 0 ? here.centi : std::min(centi, here.centi);
        if (held && want >= 100) MachineAct_ExpectOnCursor(here.id, (int)(want / 100)); // onto the cursor once its delta comes
        gFreeStoreRequest(bodyId, plotId, freeId, 1, cell, std::string(), held ? want / 100 * 100 : (centi <= 0 ? 0 : want));
        return;
    }
    InvSlot got = FreeStore_Take(*plot, freeId, cell, centi);
    if (got.empty()) return;
    if (held) {
        if (held->empty()) { *held = got; return; }
        held->heat = (float)((held->heat * held->centi + got.heat * got.centi) / (double)(held->centi + got.centi));
        held->centi += got.centi;
        return;
    }
    const double over = inventory.addAmount(got.id, got.amount(), got.heat);
    if (over > 0.0) { InvSlot back = got; back.centi = (int64_t)(over * 100.0 + 0.5); FreeStore_Put(*plot, freeId, cell, back); } // what didn't fit stays
}

void FreeStoreAct_TakeItem(uint64_t bodyId, uint32_t plotId, uint32_t freeId, const std::string& item, int count) {
    if (count <= 0 || item.empty()) return;
    Plot* plot = FindPlot(bodyId, plotId);
    if (!plot) return;
    if (gFreeStoreRequest) { gFreeStoreRequest(bodyId, plotId, freeId, 1, -1, item, (int64_t)count * 100); return; }
    const InvSlot got = FreeStore_TakeItem(*plot, freeId, item, (int64_t)count * 100);
    if (got.empty()) return;
    const double over = inventory.addAmount(got.id, got.amount(), got.heat);
    if (over > 0.0) { InvSlot back = got; back.centi = (int64_t)(over * 100.0 + 0.5); FreeStore_Put(*plot, freeId, -1, back); }
}
