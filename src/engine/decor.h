#ifndef DECOR_H
#define DECOR_H

#include <string>
#include <vector>

// The decor catalog (#3244 E3): the placeable decorations a culture can drop, loaded from
// resources/data/decor.txt by decor.cpp.
struct DecorEntry {
    std::string name, item, model, breakTable;
    int count = 1;
    bool tall = false;
    std::vector<std::string> cultures;
};
int Decor_Count();
const DecorEntry* Decor_Get(int index); // nullptr when out of range
int Decor_Find(const std::string& name); // 0-based file-order index, -1 when absent
struct Part; // plots.h: the placed part whose decor entry is looked up
// The loot table a placed Decor part breaks open into (decor.txt break=), or "" for any other part or an entry without one.
std::string Decor_PartBreakTable(const Part& p);

#endif // DECOR_H
