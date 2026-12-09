#pragma once
// (#3289 P2) Free-object catalog: resources/data/free_objects.txt, one line per kind; the kind index is
// the line's order - append only, never reorder or remove (saves and net use indices).
#include <string>
#include <vector>

struct FreeKind {
    std::string name, item;
    float box[3]; // full extents, metres
    bool collide; // collide=box
    float light;  // reach in metres, 0 = none
    int slots;    // container slots, 0 = none
};

bool FreeCatalog_Load(const char* path);       // false: unopenable or malformed
int FreeCatalog_Count();
const FreeKind* FreeCatalog_Get(int kind);     // nullptr if out of range
int FreeCatalog_Find(const std::string& name); // -1 if unknown
