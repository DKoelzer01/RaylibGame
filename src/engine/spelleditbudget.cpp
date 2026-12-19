#include "spelleditbudget.h"
#include <utility>
#include <vector>

namespace {
SpellEditBudget::ApplyFn gApply = nullptr;
int gUsed = 0;
std::vector<std::pair<uint64_t, TerrainEdit>> gQueue;
}

void SpellEditBudget::SetApply(ApplyFn fn) { gApply = fn; }
SpellEditBudget::ApplyFn SpellEditBudget::GetApply() { return gApply; }
void SpellEditBudget::BeginFrame() { gUsed = 0; }
bool SpellEditBudget::Allow() {
    if (gUsed >= kMaxEditsPerFrame) return false;
    ++gUsed;
    return true;
}
void SpellEditBudget::Defer(uint64_t bodyNetId, const TerrainEdit& e) { gQueue.emplace_back(bodyNetId, e); }
size_t SpellEditBudget::Queued() { return gQueue.size(); }
void SpellEditBudget::Drain() {
    if (!gApply) {
        gQueue.clear();
        return;
    }
    size_t kept = 0;
    for (size_t i = 0; i < gQueue.size(); ++i) {
        if (!Allow()) {
            gQueue[kept++] = std::move(gQueue[i]);
        } else {
            gApply(gQueue[i].first, gQueue[i].second);
        }
    }
    gQueue.resize(kept);
}
void SpellEditBudget::Clear() {
    gQueue.clear();
    gUsed = 0;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
namespace {
std::vector<uint64_t> gIds;
void FakeApply(uint64_t id, const TerrainEdit&) { gIds.push_back(id); }
}
TEST(SpellEditBudget, AllowCountsToTheCapThenRefusesUntilBeginFrame) {
    auto prev = SpellEditBudget::GetApply();
    SpellEditBudget::SetApply(&FakeApply);
    SpellEditBudget::Clear();
    SpellEditBudget::BeginFrame();
    for (int i = 0; i < SpellEditBudget::kMaxEditsPerFrame; ++i) EXPECT_TRUE(SpellEditBudget::Allow());
    EXPECT_FALSE(SpellEditBudget::Allow());
    SpellEditBudget::BeginFrame();
    EXPECT_TRUE(SpellEditBudget::Allow());
    SpellEditBudget::Clear();
    SpellEditBudget::SetApply(prev);
}
TEST(SpellEditBudget, DrainAppliesQueuedEditsInOrderUpToTheBudget) {
    auto prev = SpellEditBudget::GetApply();
    SpellEditBudget::SetApply(&FakeApply);
    gIds.clear();
    SpellEditBudget::Clear();
    SpellEditBudget::BeginFrame();
    for (int i = 0; i < SpellEditBudget::kMaxEditsPerFrame; ++i) SpellEditBudget::Allow();
    for (int i = 0; i < 5; ++i) SpellEditBudget::Defer((uint64_t)(100 + i), TerrainEdit{ Vector3{ (float)i, 0.0f, 0.0f }, (float)i, 0.0f });
    SpellEditBudget::Drain();
    EXPECT_EQ(SpellEditBudget::Queued(), (size_t)5); // budget spent: nothing drains
    EXPECT_TRUE(gIds.empty());
    SpellEditBudget::BeginFrame();
    SpellEditBudget::Drain();
    EXPECT_EQ(SpellEditBudget::Queued(), (size_t)0);
    ASSERT_EQ(gIds.size(), (size_t)5);
    for (int i = 0; i < 5; ++i) EXPECT_EQ(gIds[i], (uint64_t)(100 + i)); // FIFO order kept
    SpellEditBudget::Clear();
    SpellEditBudget::SetApply(prev);
}
#endif
