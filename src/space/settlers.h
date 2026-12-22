#ifndef SETTLERS_H
#define SETTLERS_H
// Settler goals (#3776 slice 1): where the beds, tables and workstations of a settlement are, in body space.
// Derived from the plots, never saved; the schedule that reads them is settlersched.h.
#include "plots.h"
#include <vector>
class Planetoid;
struct SettlerGoals { std::vector<Vector3> bed, table, work; };
// One point per distinct part of `plot` whose type is Bed (bed), Table (#3775, src/engine/plots.h:90), Cauldron or
// Campfire (table), Bench, Anvil, Kiln, Bloomery or ForgeHammer (work) - the furniture table of settlementrooms.h:14-22.
// The point is the centre of that part's cell in body space: plot.toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize,
// (c.z + 0.5f) * kCellSize }), c the part's cell. In plot.parts order.
SettlerGoals Settler_Goals(const Plot& plot);
// The first of the body's plots that holds a bed, else nullptr: the player's base (#3778). GUESS: plots carry no saved
// player-built marker, and worldgen ruins and meteorite sites place no bed.
const Plot* Settler_BasePlot(const Planetoid& body);
// The goals of that plot (the body's first plot when none has a bed), cached on the address of `body` and rebuilt when
// the chosen plot or its cells.size() changes. Empty vectors when the body has no plot.
const SettlerGoals& Settler_GoalsFor(const Planetoid& body);
// Drops that cache (another world may reuse a body's address); references Settler_GoalsFor returned are then invalid.
void Settler_GoalsReset();
#endif // SETTLERS_H
