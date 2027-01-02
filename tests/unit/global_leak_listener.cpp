// Report-only: a test that leaves a shared global changed is reported on stderr at program end.
// Never fails a test, never changes the exit code, and restores nothing.
#include <gtest/gtest.h>

#include <algorithm>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

#include "player.h"
#include "inventory.h"
#include "terraintool.h"

extern Player& player;
extern Inventory& inventory;
extern TerrainToolSettings& terrainTool;

namespace {

struct GlobalSnapshot {
    std::vector<InvSlot> slots;
    bool overflowed = false;
    DVec3 position{};
    Planetoid* nearest = nullptr;
    bool creative = false;
};

GlobalSnapshot CaptureGlobals() {
    GlobalSnapshot s;
    s.slots = inventory.grid();
    s.overflowed = inventory.overflowed;
    s.position = player.position;
    s.nearest = player.nearest;
    s.creative = terrainTool.creative;
    return s;
}

std::vector<std::string> ChangedGlobals(const GlobalSnapshot& before, const GlobalSnapshot& after) {
    std::vector<std::string> changed;
    bool inventoryChanged = before.overflowed != after.overflowed || before.slots.size() != after.slots.size();
    for (size_t i = 0; !inventoryChanged && i < before.slots.size() && i < after.slots.size(); ++i) {
        const InvSlot& a = before.slots[i];
        const InvSlot& b = after.slots[i];
        inventoryChanged = a.id != b.id || a.centi != b.centi || a.heat != b.heat || a.data != b.data ||
                           a.freshLeft != b.freshLeft;
    }
    if (inventoryChanged) changed.push_back("inventory");
    if (before.position.x != after.position.x || before.position.y != after.position.y ||
        before.position.z != after.position.z)
        changed.push_back("player.position");
    if (before.nearest != after.nearest) changed.push_back("player.nearest");
    if (before.creative != after.creative) changed.push_back("terrainTool.creative");
    return changed;
}

class GlobalLeakListener : public ::testing::EmptyTestEventListener {
public:
    GlobalSnapshot snapshot;
    std::vector<std::pair<std::string, std::string>> leaks; // (test, global)

    void OnTestStart(const ::testing::TestInfo&) override { snapshot = CaptureGlobals(); }

    void OnTestEnd(const ::testing::TestInfo& t) override {
        const std::string name = std::string(t.test_suite_name()) + "." + t.name();
        for (const std::string& global : ChangedGlobals(snapshot, CaptureGlobals()))
            leaks.push_back({name, global});
    }

    void OnTestProgramEnd(const ::testing::UnitTest&) override {
        std::vector<std::string> distinct;
        for (const auto& leak : leaks) {
            fprintf(stderr, "global-leak: %s left %s changed\n", leak.first.c_str(), leak.second.c_str());
            if (std::find(distinct.begin(), distinct.end(), leak.first) == distinct.end())
                distinct.push_back(leak.first);
        }
        fprintf(stderr, "global-leak: %zu tests left a global changed\n", distinct.size());
    }
};

// The test main is gtest_main's: the listener registers itself before it runs (gtest owns and deletes it).
[[maybe_unused]] const bool gRegistered = (::testing::UnitTest::GetInstance()->listeners().Append(new GlobalLeakListener), true);

} // namespace

TEST(GlobalLeakListener, DetectsChangedGlobalAndRestoresIt) {
    const DVec3 savedPosition = player.position;
    const bool savedCreative = terrainTool.creative;
    const bool savedOverflowed = inventory.overflowed;
    const GlobalSnapshot before = CaptureGlobals();

    player.position.x += 1.0; // 1.0 world unit
    terrainTool.creative = !terrainTool.creative;
    inventory.overflowed = !inventory.overflowed;

    const std::vector<std::string> changed = ChangedGlobals(before, CaptureGlobals());
    EXPECT_EQ(changed.size(), 3u);
    EXPECT_NE(std::find(changed.begin(), changed.end(), "player.position"), changed.end());
    EXPECT_NE(std::find(changed.begin(), changed.end(), "terrainTool.creative"), changed.end());
    EXPECT_NE(std::find(changed.begin(), changed.end(), "inventory"), changed.end());

    player.position = savedPosition;
    terrainTool.creative = savedCreative;
    inventory.overflowed = savedOverflowed;
    EXPECT_TRUE(ChangedGlobals(before, CaptureGlobals()).empty());
}
