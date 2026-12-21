#ifndef TREEPLANTS_H
#define TREEPLANTS_H

// A planted tree is an overlay record (#3256, trees.h:10-15), keyed by its stable plant id
// (trees.cpp:986) within a body.

#include <cstdio>
#include <functional>
#include <string>
#include <utility>
#include <vector>
#include <cstdint>
#include <unordered_map>
struct PlantedTree { uint64_t id = 0; int variant = 0; double plantedAt = 0.0; }; // variant: trees.h; plantedAt: world s
class TreePlantStore {
public:
    bool Add(uint64_t bodyId, const PlantedTree& p);            // false when that body already has p.id
    bool Remove(uint64_t bodyId, uint64_t id);                  // false when absent
    const PlantedTree* Find(uint64_t bodyId, uint64_t id) const;
    std::vector<PlantedTree> OnBody(uint64_t bodyId) const;     // sorted by id
    std::vector<std::pair<uint64_t, PlantedTree>> All() const;  // sorted by (bodyId, id)
    size_t Count() const;
    uint64_t Revision() const { return revision; }              // bumped by every Add, Remove and Clear: a reader that sees it move re-reads OnBody
    void Clear();
    std::function<void(uint64_t bodyId, const PlantedTree& p, bool added)> changed; // set by Add and Remove; unset by default
    std::function<void()> cleared; // fires in Clear(); unset by default (#4325: a load must reach joined clients)
private:
    uint64_t revision = 0;
    std::unordered_map<uint64_t, std::unordered_map<uint64_t, PlantedTree>> bodies;
};
extern TreePlantStore gTreePlants; // defined in treeplants.cpp
void TreePlants_Save(FILE* f, const std::function<std::string(uint64_t)>& nameOf);
bool TreePlants_LoadLine(const char* tok, FILE* f, const std::function<uint64_t(const char*)>& idOf);
void TreePlants_Reset(); // gTreePlants.Clear()
#endif
