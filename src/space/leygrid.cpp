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

#endif // RAYLIBGAME_UNIT_TESTS
