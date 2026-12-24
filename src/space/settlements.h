#ifndef SETTLEMENTS_H
#define SETTLEMENTS_H
// Settlements (#3777): shared food stock and per-settler needs registry, keyed by body netId.
#include "settlerneeds.h"
#include <cstdint>
#include <cstdio>
#include <functional>
#include <map>
#include <vector>

class Scene;

struct SettlerRecord {
    SettlerNeeds needs;
    NeedsEnv env{}; // the environment assembled on the last tick; all false before the first tick
};
struct Settlement {
    int food = 0;                               // the settlement's shared food stock
    std::map<uint64_t, SettlerRecord> settlers; // settler id (its creature's netId) -> record, registration order
    std::vector<uint64_t> leavers;              // ids that began leaving on the last tick; TakeLeavers swaps it out
};

void Settlements_Register(Scene& world, uint64_t body, uint64_t settlerId); // body = the body's netId
void Settlements_AddFood(Scene& world, uint64_t body, int n);               // n may be negative; the stock never goes below 0
void Settlements_Tick(Scene& world, double dt);
int Settlements_Food(uint64_t body);                        // 0 for an unknown body
double Settlements_Mood(uint64_t body, uint64_t settlerId); // 0.0 when absent
NeedsEnv Settlements_Env(uint64_t body, uint64_t settlerId); // all false when absent
bool Settlements_Unfed(uint64_t body, uint64_t settlerId);  // (#3780) over a day without a meal and the stock empty
std::vector<uint64_t> Settlements_TakeLeavers(uint64_t body); // empties the body's leaver list
void Settlements_Remove(uint64_t body, uint64_t settlerId); // (#5270) drops one record; the food stays
void Settlements_DropOrphans(const std::function<bool(uint64_t)>& exists); // (#5270) drops every record whose settler does not exist
void Settlements_Reset();                                   // clears the whole registry (tests, world unload)
void Settlements_Save(FILE* f);
bool Settlements_LoadLine(FILE* f, const char* tok);
#endif
