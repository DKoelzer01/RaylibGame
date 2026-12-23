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
// The player's base on this body (#3778): of the plots a player founded (PlotSet::playerPlots), the one with the most
// beds; on a tie, or with no beds, the one founded first. nullptr when a player founded none. Only the host calls it: a
// joined client has the founding numbers of the join blob's plots, none for a plot founded after it joined.
const Plot* Settler_BasePlot(const Planetoid& body);
// Whether player plot `a` makes a better base than `b`, by that rule (also across bodies).
bool Settler_BetterBase(const Plot& a, const Plot& b);
// The goals of the base plot, cached on the address of `body` and rebuilt when the chosen plot or its cells.size()
// changes. Empty vectors when the body has no base.
const SettlerGoals& Settler_GoalsFor(const Planetoid& body);
// Drops that cache (another world may reuse a body's address); references Settler_GoalsFor returned are then invalid.
void Settler_GoalsReset();
#endif // SETTLERS_H
