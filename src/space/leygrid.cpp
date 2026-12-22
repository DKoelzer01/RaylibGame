#include "leygrid.h"
#include "manafield.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <vector>

// Anonymous namespace for constants
namespace {
    constexpr float kLeyLinkRangeM = 60.0f; // GUESS: m a line of the kind may pass from an anchor and still count (kNodeReach is 60 m)
    constexpr float kLeySampleStepM = 30.0f; // GUESS: m between lineFlow samples on the path (ManaField::kLineWidth), so a gap is not stepped over
    constexpr float kLeyGapFlow = 0.02f; // GUESS: lineFlow under this at a sample is an unattuned gap that breaks the link
}
// LeyGrid_Links: two anchors of one kind, each near a line of it, with flow of it all along the straight path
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
            const float lengthM = Vector3Distance(anchors[i].dir, anchors[j].dir) * field.params().radius;
            const int samples = 1 + std::max(1, (int)std::ceil(lengthM / kLeySampleStepM));
            for (int k = 0; k < samples; ++k) {
                float t = (float)k / (samples - 1);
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
// LeyGrid_Balance: aspect spread, the anchors' summed strength against all four bases matching the strongest one.
// GUESS: the measure; one base alone gives 1/4 (so a young grid is weak, not dead), four equal bases give 1.
float LeyGrid_Balance(const std::vector<LeyAnchor>& anchors) {
    float total[kManaBases] = {};
    for (const LeyAnchor& a : anchors)
        if (a.kind >= 0 && a.kind < kManaBases) total[a.kind] += std::clamp(a.strength, 0.0f, 1.0f);
    float sum = 0.0f, most = 0.0f;
    for (const float t : total) { sum += t; most = std::max(most, t); }
    return most > 0.0f ? sum / (kManaBases * most) : 0.0f;
}
// LeyGrid_Strength: coverage x aspect balance
float LeyGrid_Strength(const std::vector<LeyAnchor>& anchors, const ManaField& field) {
    return LeyGrid_Coverage(anchors, field) * LeyGrid_Balance(anchors);
}
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
    ManaField TestField() {
        ManaFieldParams p;
        p.seed = 42;
        p.radius = 47000.0f;
        return ManaField(p);
    }

    std::vector<ManaSegment> TestSegments(const ManaField& f) {
        std::vector<ManaSegment> segs;
        f.lineSegments(Vector3Normalize({ -0.4f, 0.5f, 0.77f }), 6000.0f, 50.0f, 0.0f, segs);
        return segs;
    }

    // Two points on lines of one base, minM..maxM apart, whose straight midpoint is within (onLine) or without flow.
    bool PointPair(const ManaField& f, float minM, float maxM, bool onLine, ManaSegment& u, ManaSegment& v) {
        const std::vector<ManaSegment> segs = TestSegments(f);
        for (size_t i = 0; i < segs.size(); ++i)
            for (size_t j = i + 1; j < segs.size(); ++j) {
                if (segs[i].base != segs[j].base) continue;
                const float m = Vector3Distance(segs[i].a, segs[j].a) * f.params().radius;
                if (m < minM || m > maxM) continue;
                const Vector3 mid = Vector3Normalize(Vector3Add(segs[i].a, segs[j].a));
                const bool match = onLine ? f.lineDistance(segs[i].base, mid) < 20.0f
                                          : f.lineFlow(segs[i].base, mid) == 0.0f;
                if (!match) continue;
                u = segs[i];
                v = segs[j];
                return true;
            }
        return false;
    }
}

TEST(LeyGrid, LinksAlongSharedLine) {
    ASSERT_TRUE(Mana_Load());
    ManaField f = TestField();
    ManaSegment u{}, v{};
    ASSERT_TRUE(PointPair(f, 200.0f, 300.0f, true, u, v));

    std::vector<LeyAnchor> as = { { 0, u.a, u.base, 1.0f }, { 1, v.a, v.base, 1.0f } };
    const std::vector<LeyLink> links = LeyGrid_Links(as, f);
    ASSERT_EQ(links.size(), 1u);
    EXPECT_GT(links[0].strength, 0.0f);

    as[1].kind = (u.base + 1) % kManaBases;
    EXPECT_TRUE(LeyGrid_Links(as, f).empty()) << "different kinds never link";
}

TEST(LeyGrid, GapBetweenTwoLinesBreaksTheLink) {
    ASSERT_TRUE(Mana_Load());
    ManaField f = TestField();
    ManaSegment u{}, v{};
    ASSERT_TRUE(PointPair(f, 1500.0f, 6000.0f, false, u, v));
    EXPECT_TRUE(LeyGrid_Links({ { 0, u.a, u.base, 1.0f }, { 1, v.a, v.base, 1.0f } }, f).empty());
}

TEST(LeyGrid, AnchorBeyondRangeOfTheLineDoesNotLink) {
    ASSERT_TRUE(Mana_Load());
    ManaField f = TestField();
    ManaSegment u{}, v{};
    ASSERT_TRUE(PointPair(f, 200.0f, 300.0f, true, u, v));
    // Move one anchor sideways off its line: still inside the line's halo, but past the link range.
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(u.a, Vector3Subtract(u.b, u.a)));
    Vector3 off{};
    bool found = false;
    for (float m = 70.0f; m <= 160.0f && !found; m += 5.0f)
        for (const float sign : { 1.0f, -1.0f }) {
            const Vector3 d = Vector3Normalize(Vector3Add(u.a, Vector3Scale(side, sign * m / f.params().radius)));
            const float dist = f.lineDistance(u.base, d);
            if (dist > 70.0f && dist < 160.0f && f.lineFlow(u.base, d) > 0.03f) { off = d; found = true; break; }
        }
    ASSERT_TRUE(found);
    EXPECT_TRUE(LeyGrid_Links({ { 0, off, u.base, 1.0f }, { 1, v.a, v.base, 1.0f } }, f).empty());
}

TEST(LeyGrid, StrengthCoverageAndBalance) {
    ASSERT_TRUE(Mana_Load());
    ManaField f = TestField();
    ManaSegment u{}, v{};
    ASSERT_TRUE(PointPair(f, 200.0f, 300.0f, true, u, v));
    const std::vector<LeyAnchor> two = { { 0, u.a, u.base, 1.0f }, { 1, v.a, v.base, 1.0f } };
    EXPECT_NEAR(LeyGrid_Coverage(two, f), 1.0f, 1e-6f);
    EXPECT_NEAR(LeyGrid_Balance(two), 0.25f, 1e-6f) << "one aspect";
    EXPECT_NEAR(LeyGrid_Strength(two, f), 0.25f, 1e-6f);

    Vector3 farDir{};
    bool found = false;
    for (int k = 0; k < 512 && !found; ++k) {
        const Vector3 d = Vector3Normalize({ sinf(k * 0.7f), cosf(k * 1.1f), sinf(k * 0.3f + 2.0f) });
        found = f.lineDistance(u.base, d) > 1000.0f;
        if (found) farDir = d;
    }
    ASSERT_TRUE(found);
    std::vector<LeyAnchor> four = two;
    four.push_back({ 2, farDir, u.base, 1.0f });
    four.push_back({ 3, farDir, u.base, 1.0f });
    EXPECT_NEAR(LeyGrid_Coverage(four, f), 0.5f, 1e-6f) << "the pair far from every line links to nothing";
    EXPECT_NEAR(LeyGrid_Strength(four, f), 0.5f * 0.25f, 1e-6f);

    const Vector3 x = { 1.0f, 0.0f, 0.0f };
    const std::vector<LeyAnchor> even = { { 0, x, 0, 0.5f }, { 1, x, 1, 0.5f }, { 2, x, 2, 0.5f }, { 3, x, 3, 0.5f } };
    EXPECT_NEAR(LeyGrid_Balance(even), 1.0f, 1e-6f) << "every aspect alike, wherever the anchors are";
    EXPECT_NEAR(LeyGrid_Balance({ { 0, x, 0, 1.0f }, { 1, x, 1, 0.5f } }), 0.375f, 1e-6f) << "weighted by strength";
    EXPECT_EQ(LeyGrid_Balance({ { 0, x, -1, 1.0f }, { 1, x, 0, 0.0f } }), 0.0f) << "nothing to weigh";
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
