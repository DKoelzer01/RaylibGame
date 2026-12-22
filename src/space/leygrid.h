#pragma once

// LeyGrid (#3808 late magic step 1): links between anchor stones over the ley lines, and the grid's strength.
// Pure: explicit inputs only, no hooks, no state, no save.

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
