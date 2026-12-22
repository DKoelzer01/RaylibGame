#ifndef SETTLEMENTFOOD_H
#define SETTLEMENTFOOD_H
// Settlement food chain (#3780): for each millstone of a served body, ripe grain within reach is harvested and resown,
// ground two at a time (a batch goes only into a mill with empty inputs), and the flour goes into the settlement's food stock (1 flour = 1 meal). Any millstone counts,
// hand-cranked too. Keyed by body netId; main thread; the host or single player only.
#include <cstdint>
#include <cstdio>

class Scene;

enum class SettlementFedBy { None, Mill };

// The settlement on this body takes food from its mills (call with Settlements_Register; saved with the grain pool).
void SettlementFood_Serve(uint64_t body);
void SettlementFood_Tick(Scene& world, double dt);   // acts at most every few seconds of dt
SettlementFedBy SettlementFood_FedBy(uint64_t body); // Mill: a mill delivered flour within the last day
int SettlementFood_Grain(uint64_t body);             // grain waiting to be ground (0 for an unserved body)
int SettlementFood_Seeds(uint64_t body);             // surplus grain seeds from the harvests
void SettlementFood_Reset();                         // clears everything (tests, world unload)
void SettlementFood_Save(FILE* f);
bool SettlementFood_LoadLine(FILE* f, const char* tok);
#endif
