#include "leygrid.h"
#include "manafield.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <unordered_map>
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
// Host-only rebuild entry point (later wired on place, removal, and after factory load; clients never call it).
int LeyGrid_Permille(float strength) {
    return std::clamp((int)std::lround(strength * 1000.0f), 0, 1000);
}
bool LeyGrid_AnchorFromLocal(const ManaField& field, Vector3 local, LeyAnchor& out) {
    if (Vector3Length(local) < 1.0f) return false; // no direction to look along
    const Vector3 dir = Vector3Normalize(local);
    std::vector<ManaNode> nodes;
    field.nodesNear(dir, 8.0f, nodes); // nearest node within 8 m, or no anchor
    if (nodes.empty()) return false;
    const ManaNode* best = &nodes.front();
    float bestChord = Vector3Distance(best->dir, dir);
    for (const ManaNode& n : nodes) {
        const float chord = Vector3Distance(n.dir, dir);
        if (chord < bestChord) { bestChord = chord; best = &n; }
    }
    out = { (int)best->id, best->dir, best->a, std::clamp(best->strength, 0.0f, 1.0f) };
    return true;
}
namespace {
    std::unordered_map<uint64_t, LeyGridState>& LeyGrid_Store() { // host-only; no floats stored, no save
        static std::unordered_map<uint64_t, LeyGridState> store;
        return store;
    }
}
LeyGridState LeyGrid_Rebuild(uint64_t body, const ManaField& field, const std::vector<Vector3>& stoneLocals) {
    auto& store = LeyGrid_Store();
    std::vector<LeyAnchor> anchors;
    for (const Vector3& local : stoneLocals) {
        LeyAnchor anchor;
        if (LeyGrid_AnchorFromLocal(field, local, anchor)) anchors.push_back(anchor); // skip stones with no node within 8 m
    }
    const float strength = LeyGrid_Strength(anchors, field); // one call, however many stones
    const LeyGridState state{ (uint32_t)LeyGrid_Permille(strength), (uint32_t)anchors.size() };
    store[body] = state;
    return state;
}
LeyGridState LeyGrid_Get(uint64_t body) {
    const auto& store = LeyGrid_Store();
    const auto it = store.find(body);
    return it != store.end() ? it->second : LeyGridState{};
}
namespace {
    std::unordered_map<uint64_t, uint32_t>& LeyGridMana_Store() { static std::unordered_map<uint64_t, uint32_t> stock; return stock; }
    constexpr uint32_t kLeyManaCap = 100000; // GUESS: a body's grid-mana stock cap
}
void LeyGrid_Clear() { LeyGrid_Store().clear(); LeyGridMana_Store().clear(); }
uint32_t LeyGridMana_Stock(uint64_t body) {
    const auto it = LeyGridMana_Store().find(body);
    return it != LeyGridMana_Store().end() ? it->second : 0;
}
uint32_t LeyGridMana_Fill(uint64_t body, const std::vector<LeyAnchor>& anchors, uint32_t ticks) {
    uint32_t total = LeyGridMana_Stock(body);
    for (const LeyAnchor& a : anchors) {
        const int permille = LeyGrid_Permille(a.strength);
        if (permille <= 0) continue;
        total += std::max(1u, (uint32_t)permille / 10u) * ticks;
    }
    total = std::min(total, kLeyManaCap);
    LeyGridMana_Store()[body] = total;
    return total;
}
uint32_t LeyGridMana_FillFromLocals(uint64_t body, const ManaField& field, const std::vector<Vector3>& stoneLocals, uint32_t ticks) {
    std::vector<LeyAnchor> anchors;
    for (const Vector3& local : stoneLocals) { LeyAnchor a; if (LeyGrid_AnchorFromLocal(field, local, a)) anchors.push_back(a); }
    return LeyGridMana_Fill(body, anchors, ticks);
}
bool LeyGridMana_TrySpend(uint64_t body, uint32_t cost) {
    auto& stock = LeyGridMana_Store();
    auto it = stock.find(body);
    if (it == stock.end() || it->second < cost) return false;
    it->second -= cost;
    return true;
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

namespace {
    // A triple of distinct nodes: two of one valid a, 200..600 m apart, with a line of that a through their
    // midpoint, plus a third node of a different valid a. False if the sweep finds none.
    bool FindTriple(const ManaField& f, std::vector<LeyAnchor>& anchors, std::vector<Vector3>& locals) {
        std::vector<ManaNode> nodes;
        std::vector<uint32_t> seen;
        for (int k = 0; k < 512; ++k) {
            const Vector3 d = Vector3Normalize({ sinf(k * 0.7f), cosf(k * 1.1f), sinf(k * 0.3f + 2.0f) });
            std::vector<ManaNode> near;
            f.nodesNear(d, 6000.0f, near);
            for (const ManaNode& n : near)
                if (std::find(seen.begin(), seen.end(), n.id) == seen.end()) { seen.push_back(n.id); nodes.push_back(n); }
        }
        auto valid = [](const ManaNode& n) { return n.a >= 0 && n.a < kManaBases; };
        for (size_t i = 0; i < nodes.size(); ++i)
            for (size_t j = i + 1; j < nodes.size(); ++j) {
                if (!valid(nodes[i]) || nodes[i].a != nodes[j].a) continue;
                const float m = Vector3Distance(nodes[i].dir, nodes[j].dir) * f.params().radius;
                if (m < 200.0f || m > 600.0f) continue;
                const Vector3 mid = Vector3Normalize(Vector3Add(nodes[i].dir, nodes[j].dir));
                if (f.lineDistance(nodes[i].a, mid) >= 20.0f) continue;
                for (size_t k = 0; k < nodes.size(); ++k) {
                    if (!valid(nodes[k]) || nodes[k].a == nodes[i].a) continue;
                    anchors = { { (int)nodes[i].id, nodes[i].dir, nodes[i].a, std::clamp(nodes[i].strength, 0.0f, 1.0f) },
                                { (int)nodes[j].id, nodes[j].dir, nodes[j].a, std::clamp(nodes[j].strength, 0.0f, 1.0f) },
                                { (int)nodes[k].id, nodes[k].dir, nodes[k].a, std::clamp(nodes[k].strength, 0.0f, 1.0f) } };
                    locals = { Vector3Scale(nodes[i].dir, f.params().radius),
                               Vector3Scale(nodes[j].dir, f.params().radius),
                               Vector3Scale(nodes[k].dir, f.params().radius) };
                    return true;
                }
            }
        return false;
    }
}

TEST(LeyGrid, RebuildOneAnchorIsZero) {
    ASSERT_TRUE(Mana_Load());
    ManaField f = TestField();
    std::vector<ManaNode> nodes;
    f.nodesNear(Vector3Normalize({ 1.0f, 0.2f, 0.3f }), 6000.0f, nodes);
    ASSERT_FALSE(nodes.empty());
    const LeyGridState state = LeyGrid_Rebuild(7, f, { Vector3Scale(nodes.front().dir, f.params().radius) });
    EXPECT_EQ(state.permille, 0u);
    EXPECT_EQ(state.anchorCount, 1u);
    EXPECT_EQ(LeyGrid_Get(7).permille, state.permille);
    EXPECT_EQ(LeyGrid_Get(7).anchorCount, state.anchorCount);
}

TEST(LeyGrid, RebuildDifferentKindsGivePositive) {
    ASSERT_TRUE(Mana_Load());
    ManaField f = TestField();
    std::vector<LeyAnchor> anchors;
    std::vector<Vector3> locals;
    ASSERT_TRUE(FindTriple(f, anchors, locals)) << "no triple in the sweep";
    ASSERT_GT(LeyGrid_Strength(anchors, f), 0.0f);
    const LeyGridState state = LeyGrid_Rebuild(9, f, locals);
    EXPECT_EQ(state.permille, (uint32_t)LeyGrid_Permille(LeyGrid_Strength(anchors, f)));
    EXPECT_EQ(state.anchorCount, 3u);
    EXPECT_GT(state.permille, 0u);
}

TEST(LeyGrid, RebuildAfterRemovalUpdates) {
    ASSERT_TRUE(Mana_Load());
    ManaField f = TestField();
    std::vector<LeyAnchor> anchors;
    std::vector<Vector3> locals;
    ASSERT_TRUE(FindTriple(f, anchors, locals)) << "no triple in the sweep";
    const LeyGridState full = LeyGrid_Rebuild(11, f, locals);
    EXPECT_GT(full.permille, 0u);
    EXPECT_EQ(full.anchorCount, 3u);
    const LeyGridState one = LeyGrid_Rebuild(11, f, { locals.front() });
    EXPECT_EQ(one.permille, 0u);
    EXPECT_EQ(one.anchorCount, 1u);
    const LeyGridState none = LeyGrid_Rebuild(11, f, {});
    EXPECT_EQ(none.permille, 0u);
    EXPECT_EQ(none.anchorCount, 0u);
}

TEST(LeyGrid, ClearResetsStoredState) {
    ASSERT_TRUE(Mana_Load());
    ManaField f = TestField();
    std::vector<ManaNode> nodes;
    f.nodesNear(Vector3Normalize({ 1.0f, 0.2f, 0.3f }), 6000.0f, nodes);
    ASSERT_FALSE(nodes.empty());
    LeyGrid_Rebuild(13, f, { Vector3Scale(nodes.front().dir, f.params().radius) });
    EXPECT_EQ(LeyGrid_Get(13).anchorCount, 1u);
    LeyGrid_Clear();
    EXPECT_EQ(LeyGrid_Get(13).permille, 0u);
    EXPECT_EQ(LeyGrid_Get(13).anchorCount, 0u);
}

TEST(LeyGridMana, FillScalesWithStrengthAndTicks) {
    LeyGrid_Clear();
    const std::vector<LeyAnchor> strong{ LeyAnchor{ 1, { 1.0f, 0.0f, 0.0f }, 0, 1.0f } };
    const std::vector<LeyAnchor> weak{ LeyAnchor{ 2, { 1.0f, 0.0f, 0.0f }, 0, 0.5f } };
    EXPECT_EQ(LeyGridMana_Fill(21, strong, 1), 100u); // permille 1000 / 10
    EXPECT_EQ(LeyGridMana_Fill(22, weak, 1), 50u);
    EXPECT_EQ(LeyGridMana_Fill(22, weak, 2), 150u);
    EXPECT_EQ(LeyGridMana_Fill(23, {}, 10), 0u); // no anchors: nothing fills
    EXPECT_EQ(LeyGridMana_Fill(24, { LeyAnchor{ 3, { 1.0f, 0.0f, 0.0f }, 0, 0.0f } }, 10), 0u);
}
TEST(LeyGridMana, TrySpendDeductsOnlyWhenCovered) {
    LeyGrid_Clear();
    LeyGridMana_Fill(31, { LeyAnchor{ 1, { 1.0f, 0.0f, 0.0f }, 0, 1.0f } }, 1); // 100
    EXPECT_FALSE(LeyGridMana_TrySpend(31, 101));
    EXPECT_EQ(LeyGridMana_Stock(31), 100u);
    EXPECT_TRUE(LeyGridMana_TrySpend(31, 100));
    EXPECT_EQ(LeyGridMana_Stock(31), 0u);
    EXPECT_FALSE(LeyGridMana_TrySpend(32, 1)); // never filled
}
TEST(LeyGridMana, FillCapsAndClearResets) {
    LeyGrid_Clear();
    const std::vector<LeyAnchor> strong{ LeyAnchor{ 1, { 1.0f, 0.0f, 0.0f }, 0, 1.0f } };
    EXPECT_EQ(LeyGridMana_Fill(41, strong, 100000), 100000u);
    LeyGrid_Clear();
    EXPECT_EQ(LeyGridMana_Stock(41), 0u);
}
TEST(LeyGrid, PermilleRoundsAndClamps) {
    EXPECT_EQ(LeyGrid_Permille(0.25f), 250);
    EXPECT_EQ(LeyGrid_Permille(1.0f), 1000);
    EXPECT_EQ(LeyGrid_Permille(1.5f), 1000);
    EXPECT_EQ(LeyGrid_Permille(-0.1f), 0);
    EXPECT_EQ(LeyGrid_Permille(0.0004f), 0);
    EXPECT_EQ(LeyGrid_Permille(0.0005f), 1);
}

#endif // RAYLIBGAME_UNIT_TESTS
