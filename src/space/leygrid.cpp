#include "leygrid.h"
#include "manafield.h"

#include <raymath.h>
#include <cmath>
#include <vector>

// Anonymous namespace for constants
namespace {
    constexpr float kLeyLinkRangeM = 60.0f; // GUESS: m a line of the kind may pass from an anchor and still count (kNodeReach is 60 m)
    constexpr int kLeyLinkSamples = 16; // GUESS: samples along the straight path between two anchors
    constexpr float kLeyGapFlow = 0.02f; // GUESS: lineFlow under this at a sample is an unattuned gap that breaks the link
}
// LeyGrid_Links: connect anchors of the same kind if they're close enough and a line can flow between them
std::vector<LeyLink> LeyGrid_Links(const std::vector<LeyAnchor>& anchors, const ManaField& field) {
    std::vector<LeyLink> links;
    
    for (size_t i = 0; i < anchors.size(); ++i) {
        for (size_t j = i + 1; j < anchors.size(); ++j) {
            // Must be same kind and kind >= 0
            if (anchors[i].kind != anchors[j].kind || anchors[i].kind < 0) {
                continue;
            }
            
            // Step 1: check lineDistance for both anchors
            float distI = field.lineDistance(anchors[i].kind, anchors[i].dir);
            float distJ = field.lineDistance(anchors[j].kind, anchors[j].dir);
            if (distI > kLeyLinkRangeM || distJ > kLeyLinkRangeM) {
                continue; // no link if either is too far from a line
            }
            
            // Step 2: sample along the path and check for unattuned gaps
            float minFlow = 1.0f;
            bool hasGap = false;
            for (int k = 0; k < kLeyLinkSamples; ++k) {
                float t = (float)k / (kLeyLinkSamples - 1);
                Vector3 s = Vector3Normalize(Vector3Lerp(anchors[i].dir, anchors[j].dir, t));
                float flow = field.lineFlow(anchors[i].kind, s);
                
                if (flow < kLeyGapFlow) {
                    hasGap = true;
                    break;
                }
                
                minFlow = std::min(minFlow, flow);
            }
            
            if (hasGap) {
                continue; // unattuned gap breaks the link
            }
            
            // Step 3: push the link with minimum flow as strength
            LeyLink link;
            link.a = (int)i;
            link.b = (int)j;
            link.strength = minFlow;
            links.push_back(link);
        }
    }
    
    return links;
}
// LeyGrid_Coverage: fraction of anchors that link to at least one neighbour
float LeyGrid_Coverage(const std::vector<LeyAnchor>& anchors, const ManaField& field) {
    if (anchors.size() < 2) return 0.0f;
    const std::vector<LeyLink> links = LeyGrid_Links(anchors, field);
    std::vector<bool> linked(anchors.size(), false);
    for (const LeyLink& l : links) {
        linked[l.a] = true;
        linked[l.b] = true;
    }
    size_t count = 0;
    for (const bool b : linked) if (b) ++count;
    return count / (float)anchors.size();
}
// LeyGrid_Balance: 0..1 aspect spread of anchor directions over the sphere
float LeyGrid_Balance(const std::vector<LeyAnchor>& anchors) {
    if (anchors.empty()) return 0.0f;
    Vector3 sum{};
    for (const LeyAnchor& a : anchors) sum = Vector3Add(sum, Vector3Normalize(a.dir));
    sum = Vector3Scale(sum, 1.0f / (float)anchors.size());
    return std::clamp(1.0f - Vector3Length(sum), 0.0f, 1.0f); // clustered anchors: 0, spread over the sphere: 1
}
// LeyGrid_Strength: coverage of the grid weighted by how evenly its anchors are spread
float LeyGrid_Strength(const std::vector<LeyAnchor>& anchors, const ManaField& field) {
    return LeyGrid_Coverage(anchors, field) * LeyGrid_Balance(anchors);
}
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

// Helper: create a test ManaField
ManaField TestField() {
    ManaFieldParams p;
    p.seed = 42;
    p.radius = 47000.0f;
    return ManaField(p);
}

// Helper: find two segments of the same base that are close to each other (neighbours)
bool NeighbourPair(const ManaField& f, const std::vector<ManaSegment>& segs, const ManaSegment*& u, const ManaSegment*& v) {
    float bestDist = 1e9f;
    u = nullptr;
    v = nullptr;
    
    for (size_t i = 0; i < segs.size(); ++i) {
        for (size_t j = i + 1; j < segs.size(); ++j) {
            // Must be same base
            if (segs[i].base != segs[j].base) {
                continue;
            }
            
            // Compute minimum distance between the four endpoint pairs
            float d1 = Vector3Length(segs[i].a - segs[j].a);
            float d2 = Vector3Length(segs[i].a - segs[j].b);
            float d3 = Vector3Length(segs[i].b - segs[j].a);
            float d4 = Vector3Length(segs[i].b - segs[j].b);
            float d = std::min({ d1, d2, d3, d4 });
            
            if (d < bestDist) {
                bestDist = d;
                u = &segs[i];
                v = &segs[j];
            }
        }
    }
    
    return bestDist < 150.0f;
}

TEST(LeyGrid, LinksAlongSharedLine) {
    ASSERT_TRUE(Mana_Load());
    
    ManaField f = TestField();
    
    std::vector<ManaSegment> segs;
    f.lineSegments(Vector3Normalize({ -0.4f, 0.5f, 0.77f }), 6000.0f, 50.0f, 0.0f, segs);
    ASSERT_FALSE(segs.empty());
    
    const ManaSegment *u, *v;
    ASSERT_TRUE(NeighbourPair(f, segs, u, v));
    
    std::vector<LeyAnchor> as = {
        { 0, u->a, u->base, 1.0f },
        { 1, v->b, v->base, 1.0f }
    };
    
    auto links = LeyGrid_Links(as, f);
    ASSERT_EQ(links.size(), 1u);
    EXPECT_GT(links[0].strength, 0.0f);
    
    // Change the second anchor's kind to a different base (should not link)
    as[1].kind = (u->base + 1) % kManaBases;
    EXPECT_TRUE(LeyGrid_Links(as, f).empty()) << "different kinds never link";
}

TEST(LeyGrid, StrengthCoverageAndBalance) {
    ASSERT_TRUE(Mana_Load());
    ManaField f = TestField();
    std::vector<ManaSegment> segs;
    f.lineSegments(Vector3Normalize({ -0.4f, 0.5f, 0.77f }), 6000.0f, 50.0f, 0.0f, segs);
    ASSERT_FALSE(segs.empty());
    const ManaSegment *u, *v;
    ASSERT_TRUE(NeighbourPair(f, segs, u, v));
    std::vector<LeyAnchor> two = { { 0, u->a, u->base, 1.0f }, { 1, v->b, v->base, 1.0f } };
    EXPECT_NEAR(LeyGrid_Coverage(two, f), 1.0f, 1e-6f);
    const float bal = LeyGrid_Balance(two);
    EXPECT_GE(bal, 0.0f);
    EXPECT_LT(bal, 1.0f);
    EXPECT_NEAR(LeyGrid_Strength(two, f), bal, 1e-6f);
    Vector3 farDir{};
    bool found = false;
    for (int k = 0; k < 512 && !found; ++k) {
        const Vector3 d = Vector3Normalize({ sinf(k * 0.7f), cosf(k * 1.1f), sinf(k * 0.3f + 2.0f) });
        found = f.lineDistance(u->base, d) > 1000.0f;
        if (found) farDir = d;
    }
    ASSERT_TRUE(found);
    std::vector<LeyAnchor> four = two;
    four.push_back({ 2, farDir, u->base, 1.0f });
    four.push_back({ 3, farDir, u->base, 1.0f });
    EXPECT_NEAR(LeyGrid_Coverage(four, f), 0.5f, 1e-6f) << "the pair far from every line links to nothing";
    EXPECT_NEAR(LeyGrid_Strength(four, f), 0.5f * LeyGrid_Balance(four), 1e-6f);
}

TEST(LeyGrid, EmptyGridIsZero) {
    ASSERT_TRUE(Mana_Load());
    ManaField f = TestField();
    const std::vector<LeyAnchor> empty;
    EXPECT_TRUE(LeyGrid_Links(empty, f).empty());
    EXPECT_NEAR(LeyGrid_Coverage(empty, f), 0.0f, 1e-6f);
    EXPECT_NEAR(LeyGrid_Balance(empty), 0.0f, 1e-6f);
    EXPECT_NEAR(LeyGrid_Strength(empty, f), 0.0f, 1e-6f);
    const std::vector<LeyAnchor> one = { { 0, Vector3Normalize({ 1.0f, 0.0f, 0.0f }), 0, 1.0f } };
    EXPECT_TRUE(LeyGrid_Links(one, f).empty());
    EXPECT_NEAR(LeyGrid_Coverage(one, f), 0.0f, 1e-6f);
    EXPECT_NEAR(LeyGrid_Strength(one, f), 0.0f, 1e-6f);
}

#endif // RAYLIBGAME_UNIT_TESTS
