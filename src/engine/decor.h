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

#endif // DECOR_H
