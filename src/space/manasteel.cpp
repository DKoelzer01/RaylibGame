// (#4308) mana_steel in the ground: pockets of it under each mana node (ManaField), as PlanetField's ore hook. The engine
// library can't see src/space, so the game layer registers the hook here. Seed-pure: the nodes come from the field's seed and
// radius alone (never live ManaField state), and the pocket's shape from a hash of the node's id, so every mesh worker, the
// server and every client place the same ore with no messages and nothing in the save.
#include "manasteel.h"

#include "manafield.h"
#include "magic.h"
#include "ores.h"
#include "voxel.h"

#include <raymath.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <memory>
#include <map>
#include <mutex>
#include <tuple>
#include <vector>

namespace {
    // First guesses (tune in play): a pocket is an ellipsoid under the node, centred 60-120 m down, never shallower than 35 m.
    constexpr float kPocketRadius = 40.0f;  // m, sideways
    constexpr float kPocketHalfDepth = 25.0f; // m, vertically
    constexpr float kMinCentreDepth = 60.0f, kCentreDepthSpan = 60.0f;
    constexpr float kMinDepth = 35.0f;      // m: no mana_steel shallower than this
    constexpr float kMaxDepth = kMinCentreDepth + kCentreDepthSpan + kPocketHalfDepth;
    constexpr float kCell = 5.0f;           // m: one cell is all ore or all rock
    constexpr float kPeakChance = 0.6f;     // a cell at the pocket's heart
    constexpr float kCacheSlack = 200.0f;   // m: a thread re-fetches nodes after moving this far from where it last did

    struct State {
        std::mutex mu;
        // (#5842) One per set of inputs, never dropped (other threads hold pointers): a later world in this process
        // has its own seed and settings, not the first one's.
        std::map<std::tuple<unsigned int, float, bool, bool>, std::unique_ptr<ManaField>> fields;
        std::atomic<int> kind{ -2 }; // mana_steel's row in ores.txt (-2: not looked up yet)
    };

    uint32_t Mix(uint32_t a, uint32_t b, uint32_t c, uint32_t d) {
        uint32_t h = a * 0x9e3779b1u ^ (b + 0x7f4a7c15u) * 0x85ebca6bu ^ (c + 0x165667b1u) * 0xc2b2ae35u ^ (d + 0x27d4eb2fu) * 0x9e3779b1u;
        h ^= h >> 15; h *= 0x2c1b3c6du; h ^= h >> 12; h *= 0x297a2d39u; h ^= h >> 15;
        return h;
    }
    float Unit(uint32_t h) { return (float)(h >> 8) * (1.0f / 16777216.0f); }

    // What one thread remembers: the nodes around where it last asked (a chunk's vertices are close together).
    // Keyed by the state's address AND the field's inputs: a freed state's address can be reused by one with another seed.
    struct NodeCache {
        const State* st = nullptr; unsigned int seed = 0; float radius = 0.0f; bool volcanoes = false, karst = false;
        Vector3 centre{}; std::vector<ManaNode> nodes;
    };

    int Hook(State& st, const PlanetField& pf, Vector3 p, float depth) {
        if (depth < kMinDepth || depth > kMaxDepth) return -1; // (nearly every vertex leaves here)
        int kind = st.kind.load(std::memory_order_acquire);
        if (kind == -2) { // (looked up here, not at start-up: ores.txt may load after the first field exists)
            kind = -1;
            for (int i = 0; i < Ores_Count(); ++i) if (Ores_Get(i)->id == "mana_steel") kind = i;
            if (kind < 0) return -1; // (try again next time)
            st.kind.store(kind, std::memory_order_release);
        }
        if (kind < 0) return -1;
        const ManaField* field;
        {
            std::lock_guard<std::mutex> lock(st.mu);
            auto& slot = st.fields[{ pf.terrainSeed(), pf.radius, pf.gen.volcanoes, pf.gen.karst }];
            if (!slot) {
                if (!Magic_Enabled()) { st.kind.store(-1); return -1; }
                ManaFieldParams mp; // (no climate: it only decides a node's kind, never where it is)
                mp.seed = pf.terrainSeed(); mp.radius = pf.radius; mp.volcanoes = pf.gen.volcanoes; mp.karst = pf.gen.karst;
                slot = std::make_unique<ManaField>(mp);
            }
            field = slot.get();
        }
        // (#1802) never destroyed, as the deposit cache in voxel.cpp
        thread_local NodeCache* cacheP = nullptr;
        if (!cacheP) cacheP = new NodeCache();
        NodeCache& cache = *cacheP;
        const float r = std::max(Vector3Length(p), 1.0f);
        const Vector3 dir = Vector3Scale(p, 1.0f / r);
        const unsigned int seed = pf.terrainSeed();
        if (cache.st != &st || cache.seed != seed || cache.radius != pf.radius || cache.volcanoes != pf.gen.volcanoes || cache.karst != pf.gen.karst
            || Vector3Distance(dir, cache.centre) * pf.radius > kCacheSlack) {
            cache.nodes.clear();
            field->nodesNear(dir, kCacheSlack + kPocketRadius + 10.0f, cache.nodes);
            cache.st = &st; cache.seed = seed; cache.radius = pf.radius; cache.volcanoes = pf.gen.volcanoes; cache.karst = pf.gen.karst; cache.centre = dir;
        }
        for (const ManaNode& n : cache.nodes) {
            const float side = Vector3Distance(dir, n.dir) * pf.radius; // (the chord: close enough at these ranges)
            if (side >= kPocketRadius) continue;
            const float centre = kMinCentreDepth + kCentreDepthSpan * Unit(Mix(n.id, seed, 1u, 0x4308u));
            const float e = sqrtf((side / kPocketRadius) * (side / kPocketRadius) + ((depth - centre) / kPocketHalfDepth) * ((depth - centre) / kPocketHalfDepth));
            if (e >= 1.0f) continue;
            const uint32_t h = Mix((uint32_t)(int)floorf(p.x / kCell), (uint32_t)(int)floorf(p.y / kCell), (uint32_t)(int)floorf(p.z / kCell), n.id ^ seed);
            if (Unit(h) < kPeakChance * (1.0f - e)) return kind;
        }
        return -1;
    }

    struct Registrar {
        Registrar() { ManaSteel_Register(); }
    } registrar;
}

void ManaSteel_Register() {
    PlanetField::SetDefaultOreHook([st = std::make_shared<State>()](const PlanetField& pf, Vector3 p, float depth) { return Hook(*st, pf, p, depth); });
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
    // A seed's field with the hook, and a node of its mana field.
    struct World {
        explicit World(unsigned int seed) : pf((ManaSteel_Register(), seed), 47000.0f, false) {} // (a field made after registering gets the hook)
        PlanetField pf;
    };
    int Steel() { for (int i = 0; i < Ores_Count(); ++i) if (Ores_Get(i)->id == "mana_steel") return i; return -1; }
    bool FindNode(const PlanetField& pf, ManaNode& out) {
        ManaFieldParams mp; mp.seed = pf.terrainSeed(); mp.radius = pf.radius;
        ManaField f(mp);
        for (int i = 0; i < 40; ++i) {
            std::vector<ManaNode> ns;
            f.nodesNear(Vector3Normalize({ cosf(i * 0.7f), sinf(i * 1.3f), cosf(i * 0.4f) + 0.1f }), 6000.0f, ns);
            if (!ns.empty()) { out = ns[0]; return true; }
        }
        return false;
    }
    // mana_steel points on a grid of `half` m around a point `side` m from the node, at `depth`.
    int Count(const PlanetField& pf, Vector3 nodeDir, float side, float depth, float half) {
        Vector3 e = Vector3Normalize(Vector3CrossProduct(nodeDir, { 0, 1, 0.3f }));
        const Vector3 centreDir = Vector3Normalize(Vector3Add(nodeDir, Vector3Scale(e, side / pf.radius)));
        int n = 0;
        Vector3 f = Vector3Normalize(Vector3CrossProduct(centreDir, e));
        for (float a = -half; a <= half; a += 3.0f)
            for (float b = -half; b <= half; b += 3.0f)
                for (float d = depth - 30.0f; d <= depth + 30.0f; d += 3.0f) {
                    const Vector3 p = Vector3Add(Vector3Scale(centreDir, pf.radius - d), Vector3Add(Vector3Scale(e, a), Vector3Scale(f, b)));
                    n += pf.oreKind(p, d) == Steel();
                }
        return n;
    }
}

TEST(ManaSteel, AppearsUnderAManaNodeAndNotFarFromOne) {
    World w(42);
    ASSERT_GE(Steel(), 0);
    ASSERT_TRUE((bool)w.pf.oreHook);
    ManaNode n;
    ASSERT_TRUE(FindNode(w.pf, n));
    int near = 0;
    for (float d = 60.0f; d <= 120.0f; d += 10.0f) near += Count(w.pf, n.dir, 0.0f, d, 20.0f);
    EXPECT_GT(near, 0) << "no mana_steel under the node";
    EXPECT_EQ(Count(w.pf, n.dir, 600.0f, 90.0f, 20.0f), 0) << "mana_steel 600 m from the node";
    EXPECT_EQ(Count(w.pf, n.dir, 0.0f, 10.0f, 20.0f), 0) << "mana_steel above the minimum depth";
}

TEST(ManaSteel, IsAPureFunctionOfTheSeedAndTheMagicLayerHasNoSay) {
    World a(42), b(42), c(7);
    ManaNode n;
    ASSERT_TRUE(FindNode(a.pf, n));
    { ManaFieldParams mp; mp.seed = 42; mp.radius = 47000.0f; ManaField live(mp); std::vector<ManaNode> ns; live.nodesNear(n.dir, 5000.0f, ns); } // (a live field has run first)
    int differ = 0, hitsA = 0, hitsC = 0;
    for (float d = 60.0f; d <= 120.0f; d += 7.0f)
        for (float x = -30.0f; x <= 30.0f; x += 3.0f)
            for (float y = -30.0f; y <= 30.0f; y += 3.0f) {
                Vector3 e = Vector3Normalize(Vector3CrossProduct(n.dir, { 0, 1, 0.3f }));
                Vector3 f = Vector3CrossProduct(n.dir, e);
                const Vector3 p = Vector3Add(Vector3Scale(n.dir, 47000.0f - d), Vector3Add(Vector3Scale(e, x), Vector3Scale(f, y)));
                const int ka = a.pf.oreKind(p, d);
                ASSERT_EQ(ka, b.pf.oreKind(p, d));
                hitsA += ka == Steel(); hitsC += c.pf.oreKind(p, d) == Steel();
                differ += ka != c.pf.oreKind(p, d);
            }
    EXPECT_GT(hitsA, 0);
    EXPECT_EQ(hitsC, 0) << "another seed has its own nodes";
    EXPECT_GT(differ, 0);
}

TEST(ManaSteel, AFreshFieldAfterAFreedOneNeverReusesItsCachedNodes) {
    // (the per-thread node cache must not outlive a field: a new state may land at the freed one's address)
    ManaNode n; int hits42 = 0, hits7 = 0;
    for (unsigned int seed : { 42u, 7u }) {
        auto w = std::make_unique<World>(seed);
        if (seed == 42u) ASSERT_TRUE(FindNode(w->pf, n));
        int& hits = seed == 42u ? hits42 : hits7;
        for (float d = 60.0f; d <= 120.0f; d += 10.0f) hits += Count(w->pf, n.dir, 0.0f, d, 20.0f);
    }
    EXPECT_GT(hits42, 0);
    EXPECT_EQ(hits7, 0) << "seed 7 used seed 42's cached nodes";
}
#endif
