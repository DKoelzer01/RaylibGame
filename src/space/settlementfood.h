#ifndef SETTLEMENTFOOD_H
#define SETTLEMENTFOOD_H
// Settlement food chain (#3780): on a served body, only the settlers' base plot (Settler_BasePlot) is used. Ripe grain
// inside that plot's bounds is harvested and resown, ground two at a time in its millstones (a batch goes only into a mill
// with empty inputs), and the flour goes into the settlement's food stock (1 flour = 1 meal). Any millstone there counts,
// hand-cranked too. A millstone a player put something into by hand is left alone until it has been emptied. The player
// is told what was taken, at most once a day. Keyed by body netId; main thread; the host or single player only.
#include <cstdint>
#include <cstdio>
#include <vector>

class Scene;

enum class SettlementFedBy { None, Mill };

// The settlement on this body takes food from its mills (call with Settlements_Register; saved with the grain pool).
void SettlementFood_Serve(uint64_t body);
// A player's hand put something into that machine (factory keys). Only millstones are remembered.
void SettlementFood_HandInsert(uint64_t factoryBody, uint32_t plot, int part);
// A plot went to another body under a new id (a rocket): its hand marks go along. Body netIds.
// `only` (#4326, a rocket leaving a pad plot): just these parts' marks; the rest stay.
void SettlementFood_MovePlot(uint64_t fromBody, uint32_t fromPlot, uint64_t toBody, uint32_t toPlot, const std::vector<int>* only = nullptr);
void SettlementFood_Tick(Scene& world, double dt);   // acts at most every few seconds of dt
void SettlementFood_Notify();                        // the message about what was taken, if one is due and the toast line is free
SettlementFedBy SettlementFood_FedBy(uint64_t body); // Mill: a mill delivered flour within the last day
int SettlementFood_Grain(uint64_t body);             // grain waiting to be ground (0 for an unserved body)
int SettlementFood_Seeds(uint64_t body);             // surplus grain seeds from the harvests
void SettlementFood_Reset();                         // clears everything (tests, world unload)
void SettlementFood_Save(FILE* f);
bool SettlementFood_LoadLine(FILE* f, const char* tok);
#endif
