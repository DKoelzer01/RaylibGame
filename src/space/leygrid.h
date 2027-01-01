#pragma once

// LeyGrid (#3808 late magic step 1): links between anchor stones over the ley lines, and the grid's strength.
// Pure: explicit inputs only, no hooks, no state, no save.

#include <cstdint>
#include <raylib.h>
#include <vector>

class ManaField; // forward declaration

struct LeyAnchor {
    int nodeId = -1;
    Vector3 dir{};
    int kind = -1;
    float strength = 0;
};
// dir unit body-local; kind = ManaBase 0..3 of the anchor's ley line (from a ManaNode's a/b); strength 0..1

struct LeyLink {
    int a = -1, b = -1;
    float strength = 0;
};
// anchor-vector indices, a < b

// Coverage: the share of anchors with a link. Balance: aspect spread. Strength: coverage x balance. All 0..1.
std::vector<LeyLink> LeyGrid_Links(const std::vector<LeyAnchor>& anchors, const ManaField& field);
float LeyGrid_Coverage(const std::vector<LeyAnchor>& anchors, const ManaField& field);
float LeyGrid_Balance(const std::vector<LeyAnchor>& anchors);
float LeyGrid_Strength(const std::vector<LeyAnchor>& anchors, const ManaField& field);

// Host-only grid state: integers only (permille), so no float drift and no save format. Clients never rebuild.
struct LeyGridState { uint32_t permille = 0; uint32_t anchorCount = 0; }; // 0..1000
int LeyGrid_Permille(float strength); // lround(strength*1000), clamped 0..1000
bool LeyGrid_AnchorFromLocal(const ManaField& field, Vector3 local, LeyAnchor& out); // nearest ManaNode within 8 m
LeyGridState LeyGrid_Rebuild(uint64_t body, const ManaField& field, const std::vector<Vector3>& stoneLocals); // body-local points of placed AnchorStone parts
LeyGridState LeyGrid_Get(uint64_t body); // stored state, else {0,0}
void LeyGrid_Clear(); // drop every stored state (host stop: a new world starts empty)

// Grid-mana stock (#3794): host-only, integer, unsaved. Filled per anchor by node strength, spent by glyph works.
uint32_t LeyGridMana_Stock(uint64_t body); // current stock, else 0
uint32_t LeyGridMana_Fill(uint64_t body, const std::vector<LeyAnchor>& anchors, uint32_t ticks); // adds per anchor per tick max(1, permille/10) when strength > 0, capped at 100000; returns new stock
uint32_t LeyGridMana_FillFromLocals(uint64_t body, const ManaField& field, const std::vector<Vector3>& stoneLocals, uint32_t ticks); // derives anchors via LeyGrid_AnchorFromLocal, then fills; returns new stock
bool LeyGridMana_TrySpend(uint64_t body, uint32_t cost); // deducts iff stock >= cost; false and unchanged otherwise
