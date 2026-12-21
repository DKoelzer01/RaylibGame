#include "treeplants.h"
#include <cstdio>
#include <cstring>
#include <string>
#include <unordered_map>
#include <algorithm>

bool TreePlantStore::Add(uint64_t bodyId, const PlantedTree& p) {
    auto& ids = bodies[bodyId];
    if (ids.count(p.id)) return false;
    ids[p.id] = p;
    ++revision;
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
    ++revision;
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
    ++revision;
    bodies.clear();
    if (cleared) cleared();
}

TreePlantStore gTreePlants;

void TreePlants_Save(FILE* f, const std::function<std::string(uint64_t)>& nameOf) {
    for (const auto& kv : gTreePlants.All()) {
        const std::string name = nameOf(kv.first);
        if (name.empty()) continue; // unnamed body: not saved
        fprintf(f, "plant %s %llu %d %.4f\n", name.c_str(), (unsigned long long)kv.second.id, kv.second.variant, kv.second.plantedAt);
    }
}
bool TreePlants_LoadLine(const char* tok, FILE* f, const std::function<uint64_t(const char*)>& idOf) {
    if (strcmp(tok, "plant") != 0) return false;
    char name[256] = {};
    unsigned long long id = 0; int variant = 0; double at = 0.0;
    if (fscanf(f, " %255s %llu %d %lf", name, &id, &variant, &at) == 4) {
        const uint64_t bodyId = idOf(name);
        if (bodyId != 0) gTreePlants.Add(bodyId, { id, variant, at });
    }
    int ch; while ((ch = fgetc(f)) != EOF && ch != '\n') {} // consume the whole line: leftovers must not reach the token loop
    return true;
}
void TreePlants_Reset() { gTreePlants.Clear(); }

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

TEST(TreePlants, ClearFiresClearedHook) {
    TreePlantStore store;
    int clears = 0;
    store.cleared = [&] { ++clears; };
    store.Add(5, { 42, 1, 3.0 });
    EXPECT_EQ(clears, 0);
    store.Clear();
    EXPECT_EQ(clears, 1);
    EXPECT_EQ(store.Count(), 0u);
    store.Clear();
    EXPECT_EQ(clears, 2); // also on an empty store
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

TEST(TreePlants, SaveRoundTrip) {
    TreePlants_Reset();
    auto nameOf = [](uint64_t bodyId) -> std::string {
        if (bodyId == 101) return "alpha";
        if (bodyId == 202) return "beta";
        return "";
    };
    auto idOf = [](const char* name) -> uint64_t {
        if (strcmp(name, "alpha") == 0) return 101;
        if (strcmp(name, "beta") == 0) return 202;
        return 0;
    };
    EXPECT_TRUE(gTreePlants.Add(101, { 7, 2, 12.5 }));
    EXPECT_TRUE(gTreePlants.Add(202, { 7, 0, 3.25 }));
    EXPECT_TRUE(gTreePlants.Add(303, { 9, 1, 1.0 })); // unnamed body: must not survive the round trip
    FILE* f = tmpfile();
    ASSERT_NE(f, nullptr);
    TreePlants_Save(f, nameOf);
    fflush(f);
    rewind(f);
    TreePlants_Reset();
    char tok[64] = {};
    while (fscanf(f, " %63s", tok) == 1) TreePlants_LoadLine(tok, f, idOf);
    fclose(f);
    auto all = gTreePlants.All(); // sorted by (bodyId, id)
    ASSERT_EQ(all.size(), 2u);
    EXPECT_EQ(all[0].first, 101u); EXPECT_EQ(all[0].second.id, 7u);
    EXPECT_EQ(all[0].second.variant, 2); EXPECT_DOUBLE_EQ(all[0].second.plantedAt, 12.5);
    EXPECT_EQ(all[1].first, 202u); EXPECT_EQ(all[1].second.id, 7u);
    EXPECT_EQ(all[1].second.variant, 0); EXPECT_DOUBLE_EQ(all[1].second.plantedAt, 3.25);
    EXPECT_EQ(gTreePlants.Find(303, 9), nullptr); // 303 stays out
    EXPECT_NE(gTreePlants.Find(101, 7), gTreePlants.Find(202, 7)); // same id on two bodies stays separate
    TreePlants_Reset();
}

TEST(TreePlants, LoadSkipsUnknownAndMalformed) {
    TreePlants_Reset();
    auto idOf = [](const char* name) -> uint64_t {
        if (strcmp(name, "alpha") == 0) return 101;
        return 0;
    };
    FILE* f = tmpfile();
    ASSERT_NE(f, nullptr);
    fputs("plant beta 1 0 1.0\nplant alpha 2 x 3.0\nplant alpha 3 1 -4.5\n", f);
    rewind(f);
    int consumed = 0;
    char tok[64] = {};
    while (fscanf(f, " %63s", tok) == 1) if (TreePlants_LoadLine(tok, f, idOf)) ++consumed;
    fclose(f);
    EXPECT_EQ(consumed, 3);
    EXPECT_EQ(gTreePlants.Count(), 1u);
    const PlantedTree* p = gTreePlants.Find(101, 3);
    ASSERT_NE(p, nullptr);
    EXPECT_EQ(p->variant, 1);
    EXPECT_DOUBLE_EQ(p->plantedAt, -4.5);
    EXPECT_EQ(gTreePlants.Find(101, 2), nullptr); // malformed fields: not added
    TreePlants_Reset();
}
#endif
