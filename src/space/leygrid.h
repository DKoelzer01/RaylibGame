#pragma once

// LeyGrid header + LeyGrid_Links (#3808 late magic step 1; pure: explicit inputs only, no hooks, no state, no save)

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

// Define LeyGrid_Links only; the other three are defined in a later chunk of this batch.
std::vector<LeyLink> LeyGrid_Links(const std::vector<LeyAnchor>& anchors, const ManaField& field);
float LeyGrid_Coverage(const std::vector<LeyAnchor>& anchors, const ManaField& field);
float LeyGrid_Balance(const std::vector<LeyAnchor>& anchors);
float LeyGrid_Strength(const std::vector<LeyAnchor>& anchors, const ManaField& field);
