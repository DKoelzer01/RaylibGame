// terrain/edit-batches (#6170 step 1): edit batches are recorded only. One frame's calls sharing a node
// are one batch; a later player edit drops an old batch; other requests keep held members.
#include "scenario.h"
#include "world.h"
#include <algorithm>
#include <raymath.h>
#include <cstdlib>
#include <string>
#include <tuple>
#include <vector>
namespace {
Vector3 ground{ 0, 0, 0 };
uint64_t firstId = 0;
std::vector<NodeKey> firstMembers;
std::vector<EditBatchInfo> Batches(ScenarioCtx& c) { return World_EditBatches(c.body->id); }
bool Has(const std::vector<EditBatchInfo>& v, uint64_t id) { for (const auto& b : v) if (b.id == id) return true; return false; }
void Dig(ScenarioCtx& c, Vector3 at, float r, EditCause cause) { ApplyTerrainEdit(*c.body, { at, r, -1.0f, true }, cause); }
// Up to three points where eight existing level-0 nodes meet, no node shared between points, nearest the ground
// point first. A stroke there reaches eight fine nodes of its own, wherever the LOD has put them.
std::vector<Vector3> BlockCorners(ScenarioCtx& c) {
    std::vector<NodeKey> corners;
    for (const auto& n : c.body->nodes) {
        const NodeKey& k = n.first;
        if (k.level != 0) continue;
        int have = 0;
        for (int i = 0; i < 8; ++i) have += (int)c.body->nodes.count({ 0, k.x - (i & 1), k.y - ((i >> 1) & 1), k.z - ((i >> 2) & 1) });
        if (have == 8) corners.push_back(k);
    }
    auto dist = [](const NodeKey& k) { return Vector3Distance(k.origin(), ground); };
    std::sort(corners.begin(), corners.end(), [&](const NodeKey& l, const NodeKey& r) {
        const float dl = dist(l), dr = dist(r);
        return dl != dr ? dl < dr : std::tie(l.x, l.y, l.z) < std::tie(r.x, r.y, r.z); });
    std::vector<NodeKey> picked;
    for (const NodeKey& k : corners) {
        bool apart = true;
        for (const NodeKey& o : picked) apart = apart && std::max({ std::abs(k.x - o.x), std::abs(k.y - o.y), std::abs(k.z - o.z) }) >= 2;
        if (apart) picked.push_back(k);
        if (picked.size() == 3) break;
    }
    std::vector<Vector3> out;
    for (const NodeKey& k : picked) out.push_back(k.origin());
    return out;
}
// Waits for an idle world and no open batch, then starts a new edit frame.
bool Settled(ScenarioCtx& c) {
    c.waitingFor("the earlier batches to drain");
    if (!WorldIdle() || !Batches(c).empty()) return false;
    World_AdvanceEditFrame();
    return true;
}
}
SCENARIO("terrain/edit-batches") {
    s.tags = { "world" }; s.world = ScenarioWorld::Sandbox; s.args = { "--day" }; s.timeout = 180.0;
    s.step("one player edit: one batch holding the touched nodes", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world"); if (c.T < 1.0 || !WorldIdle() || !Batches(c).empty()) return false;
        const Vector3 d = Vector3Normalize(c.spawnDirLocal());
        ground = Vector3Scale(d, c.field->radius + c.field->elevation(d));
        World_AdvanceEditFrame();
        Dig(c, ground, 1.5f, EditCause::Player);
        const auto b = Batches(c);
        if (!c.check("exactly one open batch", b.size() == 1)) return true;
        c.check("the batch holds every touched node", b[0].members.size() >= 2 && b[0].members.size() == World_LastEditTouchedNodes(),
                std::to_string(b[0].members.size()) + " of " + std::to_string(World_LastEditTouchedNodes()));
        firstId = b[0].id; firstMembers = b[0].members; return true; });
    s.step("arrived results carry the batch id; the batch ends", 60.0, [](ScenarioCtx& c) {
        if (!Settled(c)) return false;
        size_t found = 0, withId = 0;
        const auto drained = World_DrainedBatchArrivals();
        for (const auto& a : drained) if (a.first == firstId) ++withId;
        for (const NodeKey& k : firstMembers)
            for (const auto& a : drained) if (a.first == firstId && a.second == k) { ++found; break; }
        c.check("drained with the id: exactly the members", found == firstMembers.size() && withId == found,
                std::to_string(found) + "/" + std::to_string(firstMembers.size()) + ", " + std::to_string(withId) + " results");
        return true; });
    s.step("same frame, fluid and player in both orders: one batch; a later player edit drops it", 60.0, [](ScenarioCtx& c) {
        if (!Settled(c)) return false;
        Dig(c, ground, 1.5f, EditCause::Fluid);
        const uint64_t fluidId = Batches(c).empty() ? 0 : Batches(c)[0].id;
        Dig(c, ground, 1.5f, EditCause::Player);
        if (!c.check("fluid then player: the same one batch", Batches(c).size() == 1 && Has(Batches(c), fluidId))) return true;
        World_AdvanceEditFrame();
        const uint64_t old = Batches(c)[0].id;
        Dig(c, ground, 1.5f, EditCause::Player);
        if (!c.check("later player edit: old batch dropped, one new", Batches(c).size() == 1 && !Has(Batches(c), old))) return true;
        const uint64_t made = Batches(c)[0].id;
        Dig(c, ground, 1.5f, EditCause::Fluid);
        c.check("player then fluid: still that one batch", Batches(c).size() == 1 && Has(Batches(c), made));
        return true; });
    s.step("a remesh and a later non-player edit keep the members", 60.0, [](ScenarioCtx& c) {
        if (!Settled(c)) return false;
        Dig(c, ground, 1.5f, EditCause::Fluid);
        if (!c.check("a held batch", Batches(c).size() == 1)) return true;
        const uint64_t id = Batches(c)[0].id;
        const size_t members = Batches(c)[0].members.size();
        World_AdvanceEditFrame();
        RequestRemesh(*c.body, ground, 5.0f);
        c.check("remesh: same batch, no new one", Batches(c).size() == 1 && Has(Batches(c), id) && Batches(c)[0].members.size() == members);
        Dig(c, ground, 1.5f, EditCause::Fluid);
        c.check("later non-player edit: same batch, no new one", Batches(c).size() == 1 && Has(Batches(c), id) && Batches(c)[0].members.size() == members);
        return true; });
    s.step("a non-player call touching two held batches leaves both", 60.0, [](ScenarioCtx& c) {
        if (!Settled(c)) return false;
        const auto at = BlockCorners(c);
        if (!c.check("three separate blocks of fine nodes", at.size() == 3, std::to_string(at.size()))) return true;
        const Vector3 a = at[0], b = at[1];
        Dig(c, a, 1.5f, EditCause::Fluid);
        World_AdvanceEditFrame(); // the coarse nodes both reach stay in the first batch, so the two are separate
        Dig(c, b, 1.5f, EditCause::Fluid);
        const auto two = Batches(c);
        if (!c.check("two separate batches", two.size() == 2, std::to_string(two.size()))) return true;
        World_AdvanceEditFrame();
        const TerrainEdit all[3] = { { a, 1.5f, -1.0f, true }, { b, 1.5f, -1.0f, true }, { at[2], 1.5f, -1.0f, true } };
        ApplyTerrainEdits(*c.body, all, 3, EditCause::Fluid);
        const auto after = Batches(c);
        bool kept = true;
        for (const auto& old : two) {
            bool same = false;
            for (const auto& now : after) if (now.id == old.id) same = now.members.size() == old.members.size();
            kept = kept && same;
        }
        c.check("both held batches unchanged", kept);
        size_t unheld = 0, held = two[0].members.size() + two[1].members.size();
        for (const auto& now : after) if (now.id != two[0].id && now.id != two[1].id) unheld += now.members.size();
        const size_t expect = World_LastEditTouchedNodes() - held;
        c.check("the call's unheld nodes formed their own batch", expect >= 2 && after.size() == 3 && unheld == expect,
                std::to_string(unheld) + " of " + std::to_string(expect) + " unheld");
        return true; });
}
