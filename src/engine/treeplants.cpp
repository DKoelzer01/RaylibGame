#include "treeplants.h"
#include <unordered_map>
#include <algorithm>

bool TreePlantStore::Add(uint64_t bodyId, const PlantedTree& p) {
    auto& ids = bodies[bodyId];
    if (ids.count(p.id)) return false;
    ids[p.id] = p;
    if (changed) changed(bodyId, p, true);
    return true;
}

bool TreePlantStore::Remove(uint64_t bodyId, uint64_t id) {
    auto it = bodies.find(bodyId);
    if (it == bodies.end()) return false;
    auto& ids = it->second;
    auto idIt = ids.find(id);
    if (idIt == ids.end()) return false;
    if (changed) changed(bodyId, idIt->second, false);
    ids.erase(idIt);
    if (ids.empty()) bodies.erase(it);
    return true;
}

const PlantedTree* TreePlantStore::Find(uint64_t bodyId, uint64_t id) const {
    auto it = bodies.find(bodyId);
    if (it == bodies.end()) return nullptr;
    auto idIt = it->second.find(id);
    if (idIt == it->second.end()) return nullptr;
    return &idIt->second;
}

std::vector<PlantedTree> TreePlantStore::OnBody(uint64_t bodyId) const {
    auto it = bodies.find(bodyId);
    if (it == bodies.end()) return {};
    std::vector<PlantedTree> result;
    result.reserve(it->second.size());
    for (auto& kv : it->second) result.push_back(kv.second);
    std::sort(result.begin(), result.end(), [](const PlantedTree& a, const PlantedTree& b) {
        return a.id < b.id;
    });
    return result;
}

std::vector<std::pair<uint64_t, PlantedTree>> TreePlantStore::All() const {
    std::vector<std::pair<uint64_t, PlantedTree>> result;
    for (auto& kv : bodies) {
        for (auto& idv : kv.second) {
            result.emplace_back(kv.first, idv.second);
        }
    }
    std::sort(result.begin(), result.end(), [](const auto& a, const auto& b) {
        if (a.first != b.first) return a.first < b.first;
        return a.second.id < b.second.id;
    });
    return result;
}

size_t TreePlantStore::Count() const {
    size_t total = 0;
    for (auto& kv : bodies) total += kv.second.size();
    return total;
}

void TreePlantStore::Clear() {
    bodies.clear();
}

TreePlantStore gTreePlants;

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(TreePlants, AddFindRemove) {
    TreePlantStore store;
    EXPECT_TRUE(store.Add(7, { 100, 3, 12.5 }));
    const PlantedTree* found = store.Find(7, 100);
    ASSERT_NE(found, nullptr);
    EXPECT_EQ(found->variant, 3);
    EXPECT_DOUBLE_EQ(found->plantedAt, 12.5);
    EXPECT_FALSE(store.Add(7, { 100, 3, 12.5 }));
    EXPECT_TRUE(store.Add(8, { 100, 3, 12.5 }));
    EXPECT_TRUE(store.Remove(7, 100));
    EXPECT_EQ(store.Find(7, 100), nullptr);
    EXPECT_FALSE(store.Remove(7, 100));
}

TEST(TreePlants, ChangeFeed) {
    TreePlantStore store;
    uint64_t lastBody = 0;
    PlantedTree lastRecord;
    bool lastAdded = false;
    store.changed = [&](uint64_t bodyId, const PlantedTree& p, bool added) {
        lastBody = bodyId; lastRecord = p; lastAdded = added;
    };
    store.Add(5, { 42, 1, 3.0 });
    EXPECT_EQ(lastBody, 5u);
    EXPECT_EQ(lastRecord.id, 42u);
    EXPECT_TRUE(lastAdded);
    store.Remove(5, 42);
    EXPECT_EQ(lastBody, 5u);
    EXPECT_EQ(lastRecord.id, 42u);
    EXPECT_FALSE(lastAdded);
}

TEST(TreePlants, OnBodySortedAndAll) {
    TreePlantStore store;
    store.Add(2, { 10, 0, 1.0 });
    store.Add(2, { 5, 0, 2.0 });
    store.Add(2, { 8, 0, 3.0 });
    store.Add(1, { 20, 0, 4.0 });
    store.Add(1, { 15, 0, 5.0 });
    auto body2 = store.OnBody(2);
    ASSERT_EQ(body2.size(), 3u);
    EXPECT_EQ(body2[0].id, 5u);
    EXPECT_EQ(body2[1].id, 8u);
    EXPECT_EQ(body2[2].id, 10u);
    auto all = store.All();
    ASSERT_EQ(all.size(), 5u);
    EXPECT_EQ(all[0].first, 1u); EXPECT_EQ(all[0].second.id, 15u);
    EXPECT_EQ(all[1].first, 1u); EXPECT_EQ(all[1].second.id, 20u);
    EXPECT_EQ(all[2].first, 2u); EXPECT_EQ(all[2].second.id, 5u);
    EXPECT_EQ(all[3].first, 2u); EXPECT_EQ(all[3].second.id, 8u);
    EXPECT_EQ(all[4].first, 2u); EXPECT_EQ(all[4].second.id, 10u);
    EXPECT_EQ(store.Count(), 5u);
    store.Clear();
    EXPECT_EQ(store.Count(), 0u);
}
#endif
