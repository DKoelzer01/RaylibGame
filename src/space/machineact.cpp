#include "machineact.h"
#include "factory.h"
#include "inventory.h"
#include "playersession.h"
#include "settlementfood.h" // (#3780) settlers leave a hand-fed millstone alone
#include <raylib.h>
#include <algorithm>
#include <vector>
#include <cstdio>

bool MachineAct_Remote() { return (bool)gMachineRequest; }

void MachineAct_Insert(uint64_t body, uint32_t plot, int part, const std::string& item, int count, bool fuel, int centi, const std::string& data, int64_t fresh) {
    if (!data.empty()) { // (#1446 2b) one item with its record (never fuel)
        if (gMachineRequest) { inventory.addInstance(item, data); if (gMachineInsertData) gMachineInsertData(body, plot, part, 1, item, 0, data); return; }
        Factory::Insert(body, plot, part, item, 1, 0, 0, data);
        SettlementFood_HandInsert(body, plot, part); // (#3780) (a client's goes through the host)
        return;
    }
    if (count <= 0 && centi <= 0) return;
    if (gMachineRequest) {
        inventory.addAmount(item, count + centi / 100.0); // back: the server takes it from the inventory it keeps, and its delta from ours
        if (centi > 0 && gMachineInsertFraction) gMachineInsertFraction(body, plot, part, 1, item, count, 0, centi); // (#1324)
        else gMachineRequest(body, plot, part, fuel ? 3 : 1, item, count, 0, 0);
        return;
    }
    if (fuel) { Factory::InsertFuel(body, plot, part, item, count); return; }
    Factory::Insert(body, plot, part, item, count, 0, centi, {}, fresh);
    SettlementFood_HandInsert(body, plot, part);
}

void MachineAct_InsertSlot(uint64_t body, uint32_t plot, int part, const std::string& item, int count, int slot, int centi, const std::string& data, int64_t fresh) {
    if (!data.empty()) { // (#1446 2b) one item with its record into that chest slot
        if (gMachineRequest) { inventory.addInstance(item, data); if (gMachineInsertData) gMachineInsertData(body, plot, part, 8, item, slot, data); return; }
        Factory::InsertSlot(body, plot, part, item, 1, slot, 0, 0, data);
        SettlementFood_HandInsert(body, plot, part);
        return;
    }
    if (count <= 0 && centi <= 0) return;
    if (gMachineRequest) {
        inventory.addAmount(item, count + centi / 100.0); // back, as Insert: the server takes it from the inventory it keeps
        if (centi > 0 && gMachineInsertFraction) gMachineInsertFraction(body, plot, part, 8, item, count, slot, centi); // (#1324)
        else gMachineRequest(body, plot, part, 8, item, count, slot, 0);
        return;
    }
    Factory::InsertSlot(body, plot, part, item, count, slot, 0, centi, {}, fresh);
    SettlementFood_HandInsert(body, plot, part);
}

void MachineAct_Take(uint64_t body, uint32_t plot, int part, const std::string& item, int count) {
    if (count <= 0) return;
    if (gMachineRequest) { gMachineRequest(body, plot, part, 9, item, count, 0, 0); return; }
    Factory::Take(body, plot, part, item, count);
}

void MachineAct_Extract(uint64_t body, uint32_t plot, int part) {
    if (gMachineRequest) { gMachineRequest(body, plot, part, 4, std::string(), 0, 0, 0); return; }
    Factory::Extract(body, plot, part);
}
void MachineAct_SetFire(uint64_t body, uint32_t plot, int part, bool lit) {
    if (gMachineRequest) { gMachineRequest(body, plot, part, 10, std::string(), lit ? 1 : 0, 0, 0); return; }
    Factory::SetFire(body, plot, part, lit);
}
void MachineAct_SetAlt(uint64_t body, uint32_t plot, int part, const std::string& id) {
    if (gMachineRequest) { gMachineRequest(body, plot, part, kMachineActChooseAlt, id, 0, 0, 0); return; }
    Factory::SetAlt(body, plot, part, id); // (the caller offers only the team's alternates)
}
void MachineAct_SetMode(uint64_t body, uint32_t plot, int part, int mode) { // (#1271 L6c)
    if (gMachineRequest) { gMachineRequest(body, plot, part, kMachineActAssemblerMode, std::string(), mode, 0, 0); return; }
    Factory::SetMode(body, plot, part, mode);
}
void MachineAct_SetPick(uint64_t body, uint32_t plot, int part, const std::string& item) { // (#1271 L6c)
    if (gMachineRequest) { gMachineRequest(body, plot, part, kMachineActPickRecipe, item, 0, 0, 0); return; }
    Factory::SetPick(body, plot, part, item);
}

// (#854) a joined client's take onto the cursor: the server puts it in the inventory it keeps; when its delta has brought
// it here, it moves from the inventory onto the cursor (the cursor is this screen's: the server never knew it).
namespace {
    // data (#1730): one item with its own record; base then counts the copies with a record (plain counts never see them)
    struct CursorTake { std::string item; int count = 0, base = 0; double until = 0.0; std::string data; };
    std::vector<CursorTake> cursorTakes;
    int cursorMoves = 0;
}

void MachineAct_Update() {
    for (size_t i = 0; i < cursorTakes.size();) {
        CursorTake& t = cursorTakes[i];
        auto sink = Factory::CursorSink();
        if (!t.data.empty()) { // (#1730) the server's delta has brought that one item (with its record): onto the cursor with it
            const int cell = inventory.countInstances(t.item) > t.base ? inventory.findInstance(t.item, t.data) : -1;
            if (cell >= 0) {
                const InvSlot one = inventory.takeInstance(cell);
                if (sink) { sink(one.id, 1, one.heat, one.data, one.freshLeft); ++cursorMoves; } else inventory.addInstance(one.id, one.data, one.heat);
                cursorTakes.erase(cursorTakes.begin() + i);
                continue;
            }
        } else if (inventory.count(t.item) >= t.base + t.count) {
            if (sink && inventory.removeAmount(t.item, t.count)) { sink(t.item, t.count, 0.0f, std::string(), -1); ++cursorMoves; }
            cursorTakes.erase(cursorTakes.begin() + i);
            continue;
        }
        if (GetTime() > t.until) { cursorTakes.erase(cursorTakes.begin() + i); continue; } // (it stays in the inventory)
        ++i;
    }
}

void MachineAct_TakeSlot(uint64_t body, uint32_t plot, int part, int slot, int which, int cursorCount) {
    if (gMachineRequest) {
        if (cursorCount >= 0) { // onto the cursor: that much of the slot as we see it (the server's view)
            const MachineView v = Factory::View(body, plot, part);
            const auto& slots = which == 1 ? v.outSlots : v.inSlots;
            const std::pair<std::string, int> s = which == 2 ? v.fuelSlot : (slot >= 0 && slot < (int)slots.size() ? slots[slot] : std::pair<std::string, int>{});
            const int n = cursorCount > 0 ? std::min(cursorCount, s.second) : s.second;
            if (s.first.empty()) return;
            if (n <= 0) { // (#1324) only a fraction in the slot: it goes to the inventory, as a local take's
                if (which == 0 && slot >= 0 && slot < (int)v.inCenti.size() && v.inCenti[slot] > 0) gMachineRequest(body, plot, part, 5, std::string(), 0, slot, which);
                return;
            }
            const std::vector<std::string>& datas = which == 1 ? v.outData : v.inData;
            const std::string data = which != 2 && slot >= 0 && slot < (int)datas.size() ? datas[slot] : std::string();
            if (!data.empty()) cursorTakes.push_back({ s.first, 1, inventory.countInstances(s.first), GetTime() + 3.0, data }); // (#1730)
            else cursorTakes.push_back({ s.first, n, inventory.count(s.first), GetTime() + 3.0 });
            gMachineRequest(body, plot, part, 5, std::string(), n, slot, which);
            return;
        }
        gMachineRequest(body, plot, part, 5, std::string(), 0, slot, which);
        return;
    }
    if (cursorCount >= 0) Factory::TakeSlotToCursor(body, plot, part, slot, which, cursorCount);
    else Factory::TakeSlot(body, plot, part, slot, which);
}

void MachineAct_ExpectOnCursor(const std::string& item, int count) {
    if (count > 0 && !item.empty()) cursorTakes.push_back({ item, count, inventory.count(item), GetTime() + 3.0 });
}

int MachineAct_CursorMoves() { return cursorMoves; }
