#include "magicmachines.h"

#include "manafield.h"
#include "inventory.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <vector>

std::string MagicMachines_SiphonJar(const ManaField& f, Vector3 local) {
    const float r = Vector3Length(local);
    if (r < 1.0f) return "jar_none";
    const Vector3 dir = Vector3Scale(local, 1.0f / r);
    std::vector<ManaNode> nodes;
    f.nodesNear(dir, 8.0f, nodes);
    const ManaNode* best = nullptr; float bestD = 1e9f;
    for (const ManaNode& n : nodes) {
        const float d = Mana_Angle(dir, n.dir);
        if (d < bestD) { bestD = d; best = &n; }
    }
    if (!best) return "jar_none";
    int kind = best->kind;
    if (kind < 0 || !Mana_Kind(kind).slice) kind = Mana_Find(best->a == kManaEarth ? "earth" : best->a == kManaWater ? "water" : best->a == kManaFire ? "fire" : "air");
    return kind >= 0 ? "jar_" + Mana_Kind(kind).id : "jar_none";
}

static const ManaNode* MagicMachines_SiphonNodeHelper(const ManaField& f, Vector3 local, std::vector<ManaNode>& out) {
    const float r = Vector3Length(local);
    if (r < 1.0f) return nullptr;
    const Vector3 dir = Vector3Scale(local, 1.0f / r);
    out.clear();
    f.nodesNear(dir, 8.0f, out);
    const ManaNode* best = nullptr; float bestD = 1e9f;
    for (const ManaNode& n : out) {
        const float d = Mana_Angle(dir, n.dir);
        if (d < bestD) { bestD = d; best = &n; }
    }
    return best;
}

uint32_t MagicMachines_SiphonNode(const ManaField& f, Vector3 local) {
    std::vector<ManaNode> nodes;
    const ManaNode* best = MagicMachines_SiphonNodeHelper(f, local, nodes);
    return best ? best->id + 1 : 0;
}

bool MagicMachines_NearLeyNode(const ManaField& f, Vector3 local) {
    std::vector<ManaNode> nodes;
    return MagicMachines_SiphonNodeHelper(f, local, nodes) != nullptr;
}

bool MagicMachines_SiphonsTurn(int ordinal, int count, double now) {
    if (count <= 1) return true;
    if (ordinal < 0 || ordinal >= count) return false;
    return ((long long)std::floor(now / kSiphonSlotSeconds) % count) == ordinal;
}

// ---- The game ----
#include "factory.h"
#include "magic.h"
#include "net.h"
#include "player.h"
#include "plots.h"
#include "world.h"
#include "worldtypes.h"

namespace {
double nextAt = 0.0;
bool nearTable = false;
// (#2772) A siphon and its node, body-local, for magic sight's stream.
struct Stream { const Planetoid* body; Vector3 from, to; int kind; bool turn; };
std::vector<Stream> streams;
int streamsDrawn = 0;
}

float MagicMachines_MoteAlong(int mote, double t) {
    const double a = t * kSiphonMoteSpeed + (double)mote / kSiphonMotes;
    return (float)(a - std::floor(a));
}
float MagicMachines_MoteAlpha(float along) { return std::clamp(std::min(along, 1.0f - along) * 5.0f, 0.0f, 1.0f); }

bool MagicMachines_NearResearchTable() { return nearTable; }

struct SiphonInfo {
    Planetoid* body;
    uint32_t node;
    uint32_t plotId;
    int part;
    Vector3 at;
};

void MagicMachines_Update(Scene& world, double now) {
    if (!Magic_Enabled()) return;
    if (nextAt - now > 1.0) nextAt = now; // (the sim clock went back: a new world or a load)
    if (now < nextAt) return;
    nextAt = now + 0.5;
    bool near = false;
    std::vector<SiphonInfo> siphons;
    streams.clear();
    for (auto& o : world.objects) {
        Planetoid* body = dynamic_cast<Planetoid*>(o.get());
        if (!body || !body->plots) continue;
        const ManaField* f = Magic_FieldFor(*body);
        const Vector3 me = body->toLocalOf(player.position, world.renderOrigin);
        for (auto& plot : body->plots->plots) {
            for (size_t i = 0; i < plot->parts.size(); ++i) {
                const Part& part = plot->parts[i];
                if (part.type != PartType::ManaSiphon && part.type != PartType::ResearchTable) continue;
                const Int3 c = part.origin;
                const Vector3 at = plot->toBody({ (c.x + 1) * kCellSize, (c.y + 1) * kCellSize, (c.z + 1) * kCellSize });
                if (part.type == PartType::ResearchTable) { near = near || Vector3Distance(at, me) <= 6.0f; continue; }
                if (f) { // (#2772) the stream magic sight shows (clients too: the field is seed-pure)
                    std::vector<ManaNode> nodes;
                    const auto* pf = dynamic_cast<const PlanetField*>(body->field.get());
                    if (const ManaNode* n = MagicMachines_SiphonNodeHelper(*f, at, nodes); n && pf) {
                        const Vector3 glow = Vector3Scale(n->dir, pf->radius + pf->elevation(n->dir) + 1.5f); // (magic sight's node glow)
                        streams.push_back({ body, glow, Vector3Add(at, Vector3Scale(Vector3Normalize(at), 0.5f)), n->kind >= 0 ? n->kind : Mana_Aether(), gNetRole == NetRole::Client });
                    }
                }
                if (gNetRole == NetRole::Client) continue; // (the server steers the machines)
                siphons.push_back({ body, f ? MagicMachines_SiphonNode(*f, at) : 0, plot->id, (int)i, at });
            }
        }
    }
    std::sort(siphons.begin(), siphons.end(), [](const SiphonInfo& a, const SiphonInfo& b) {
        if (a.node != b.node) return a.node < b.node;
        if (a.plotId != b.plotId) return a.plotId < b.plotId;
        return a.part < b.part;
    });
    size_t i = 0;
    while (i < siphons.size()) {
        const uint32_t node = siphons[i].node;
        size_t j = i;
        while (j < siphons.size() && siphons[j].node == node) ++j;
        const int count = (int)(j - i);
        if (node == 0) {
            for (int k = 0; k < count; ++k) {
                const SiphonInfo& s = siphons[i + k];
                Factory::SetVariant(s.body->id, s.plotId, s.part, std::string("jar_none"));
            }
        } else {
            for (int k = 0; k < count; ++k) {
                const bool turn = MagicMachines_SiphonsTurn(k, count, now);
                const SiphonInfo& s = siphons[i + k];
                for (Stream& st : streams) // (#2772) its stream runs bright on its turn
                    if (st.body == s.body && Vector3Distance(Vector3Subtract(st.to, Vector3Scale(Vector3Normalize(s.at), 0.5f)), s.at) < 0.01f) st.turn = turn;
                const ManaField* f = Magic_FieldFor(*s.body);
                Factory::SetVariant(s.body->id, s.plotId, s.part, turn && f ? MagicMachines_SiphonJar(*f, s.at) : std::string("jar_none"));
            }
        }
        i = j;
    }
    nearTable = near;
}

int MagicMachines_StreamsDrawn() { return streamsDrawn; }

void MagicMachines_DrawStreams(Scene& world) {
    streamsDrawn = 0;
    if (streams.empty()) return;
    const double t = SimTime();
    rlDrawRenderBatchActive();
    BeginBlendMode(BLEND_ADDITIVE);
    rlDisableDepthMask();
    for (const Stream& s : streams) {
        // Under the body's model at the siphon (exact at 60 km); the path in metres off it.
        const Matrix m = s.body->localModel(DVec3{ s.to.x, s.to.y, s.to.z }, world.renderOrigin);
        if (!world.inView(Vector3Transform({ 0, 0, 0 }, m), Vector3Distance(s.from, s.to) + 2.0f)) continue;
        const Vector3 from = Vector3Subtract(s.from, s.to), up = Vector3Normalize(s.to);
        const uint32_t c = Mana_Kind(s.kind).colour;
        const float bright = s.turn ? 1.0f : 0.35f; // an idle siphon (another's turn) draws faintly
        rlPushMatrix();
        rlMultMatrixf(MatrixToFloat(m));
        for (int k = 0; k < kSiphonMotes; ++k) {
            const float a = MagicMachines_MoteAlong(k, t);
            const Vector3 p = Vector3Add(Vector3Scale(from, 1.0f - a), Vector3Scale(up, kSiphonArcM * 4.0f * a * (1.0f - a)));
            const unsigned char al = (unsigned char)(255.0f * 0.8f * bright * MagicMachines_MoteAlpha(a));
            DrawSphereEx(p, 0.06f + 0.04f * bright, 6, 6, Color{ (unsigned char)(c >> 16), (unsigned char)(c >> 8), (unsigned char)c, al });
        }
        rlDrawRenderBatchActive();
        rlPopMatrix();
        ++streamsDrawn;
    }
    rlEnableDepthMask();
    EndBlendMode();
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1252): a siphon fills the jar of the node it stands on, and idles elsewhere ----
#include <gtest/gtest.h>

TEST(MagicMachines, ASiphonFillsItsNodesJar) {
    ASSERT_TRUE(Mana_Load());
    ManaFieldParams p; p.seed = 42; p.radius = 47000.0f;
    ManaField f(p);
    std::vector<ManaNode> nodes;
    f.nodesNear(Vector3Normalize({ 1.0f, 0.2f, 0.3f }), 6000.0f, nodes);
    ASSERT_FALSE(nodes.empty());
    int checked = 0;
    for (const ManaNode& n : nodes) {
        const std::string jar = MagicMachines_SiphonJar(f, Vector3Scale(n.dir, p.radius + 30.0f));
        ASSERT_NE(jar, "jar_none") << "on a node";
        const std::string kind = jar.substr(4);
        const int k = Mana_Find(kind);
        ASSERT_GE(k, 0) << jar;
        EXPECT_TRUE(Mana_Kind(k).slice) << "only the first slice's jars: " << jar;
        if (n.kind >= 0 && Mana_Kind(n.kind).slice) { EXPECT_EQ(k, n.kind) << "the node's own kind"; }
        if (++checked >= 20) break;
    }
    // Far from any node: idle.
    int idle = 0;
    for (int i = 0; i < 50; ++i) {
        const Vector3 d = Vector3Normalize({ sinf(i * 1.7f), cosf(i * 0.9f), sinf(i * 0.4f + 2.0f) });
        std::vector<ManaNode> nn; f.nodesNear(d, 8.0f, nn);
        if (nn.empty()) { EXPECT_EQ(MagicMachines_SiphonJar(f, Vector3Scale(d, p.radius)), "jar_none"); ++idle; }
    }
    EXPECT_GT(idle, 30) << "most places are not on a node";
}

TEST(MagicMachines, StreamMotesRunFromTheNodeToTheSiphonAndFadeAtTheEnds) {
    // Evenly spaced along the path, moving toward the siphon, wrapping back to the node.
    EXPECT_NEAR(MagicMachines_MoteAlong(1, 0.0) - MagicMachines_MoteAlong(0, 0.0), 1.0f / kSiphonMotes, 1e-5f);
    EXPECT_GT(MagicMachines_MoteAlong(0, 0.5), MagicMachines_MoteAlong(0, 0.0));
    EXPECT_NEAR(MagicMachines_MoteAlong(0, 1.0 / kSiphonMoteSpeed), MagicMachines_MoteAlong(0, 0.0), 1e-5f) << "one lap per 1/speed s";
    for (int k = 0; k < kSiphonMotes; ++k) { const float a = MagicMachines_MoteAlong(k, 123.4); EXPECT_GE(a, 0.0f); EXPECT_LT(a, 1.0f); }
    EXPECT_FLOAT_EQ(MagicMachines_MoteAlpha(0.0f), 0.0f);
    EXPECT_FLOAT_EQ(MagicMachines_MoteAlpha(0.5f), 1.0f);
    EXPECT_NEAR(MagicMachines_MoteAlpha(0.999f), 0.0f, 0.01f);
}

TEST(MagicMachines, SiphonsTakeTurns) {
    // count 1 is true for any now
    EXPECT_TRUE(MagicMachines_SiphonsTurn(0, 1, 0.0));
    EXPECT_TRUE(MagicMachines_SiphonsTurn(0, 1, 17.5));
    EXPECT_TRUE(MagicMachines_SiphonsTurn(0, 1, 1e6));
    // count 3: each ordinal's turn lasts exactly 72 of the 216 steps (36 s of a 108 s cycle)
    for (int ordinal = 0; ordinal < 3; ++ordinal) {
        int turns = 0;
        for (int step = 0; step < 216; ++step) {
            double now = step * 0.5;
            if (MagicMachines_SiphonsTurn(ordinal, 3, now)) ++turns;
        }
        EXPECT_EQ(turns, 72) << "ordinal " << ordinal;
    }
    // ordinal 1 is true at now 40.0 and false at now 10.0 and 80.0
    EXPECT_TRUE(MagicMachines_SiphonsTurn(1, 3, 40.0));
    EXPECT_FALSE(MagicMachines_SiphonsTurn(1, 3, 10.0));
    EXPECT_FALSE(MagicMachines_SiphonsTurn(1, 3, 80.0));
    // out of range
    EXPECT_FALSE(MagicMachines_SiphonsTurn(5, 3, 0.0));
    EXPECT_FALSE(MagicMachines_SiphonsTurn(-1, 3, 0.0));
}

TEST(MagicMachines, NearLeyNodeWithinEightMetres) {
    ASSERT_TRUE(Mana_Load());
    ManaFieldParams p; p.seed = 42; p.radius = 47000.0f;
    ManaField f(p);
    std::vector<ManaNode> nodes;
    f.nodesNear(Vector3Normalize({ 1.0f, 0.2f, 0.3f }), 6000.0f, nodes);
    ASSERT_FALSE(nodes.empty());
    EXPECT_TRUE(MagicMachines_NearLeyNode(f, Vector3Scale(nodes[0].dir, p.radius + 30.0f))) << "on a node";
    int far = 0;
    for (int i = 0; i < 50 && far < 5; ++i) {
        const Vector3 d = Vector3Normalize({ sinf(i * 1.7f), cosf(i * 0.9f), sinf(i * 0.4f + 2.0f) });
        std::vector<ManaNode> nn; f.nodesNear(d, 8.0f, nn);
        if (nn.empty()) { EXPECT_FALSE(MagicMachines_NearLeyNode(f, Vector3Scale(d, p.radius))); ++far; }
    }
    EXPECT_GE(far, 1) << "found a direction with no node within 8 m";
}

TEST(MagicMachines, SiphonNodeAgreesWithJar) {
    ASSERT_TRUE(Mana_Load());
    ManaFieldParams p; p.seed = 42; p.radius = 47000.0f;
    ManaField f(p);
    std::vector<ManaNode> nodes;
    f.nodesNear(Vector3Normalize({ 1.0f, 0.2f, 0.3f }), 6000.0f, nodes);
    ASSERT_FALSE(nodes.empty());
    const ManaNode* n = &nodes[0];
    const Vector3 point = Vector3Scale(n->dir, p.radius + 30.0f);
    std::vector<ManaNode> nn;
    f.nodesNear(n->dir, 8.0f, nn);
    ASSERT_EQ(nn.size(), 1u) << "only one node within 8 m";
    const uint32_t nodeId = MagicMachines_SiphonNode(f, point);
    EXPECT_NE(nodeId, 0u) << "node found";
    EXPECT_EQ(nodeId, n->id + 1) << "correct node id";
    const std::string jar = MagicMachines_SiphonJar(f, point);
    EXPECT_NE(jar, "jar_none") << "jar not none";
    EXPECT_EQ(nodeId, n->id + 1) << "node id matches jar";
}
#endif
