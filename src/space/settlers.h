#ifndef SETTLERS_H
#define SETTLERS_H
// Settler goals (#3776 slice 1): where the beds, tables and workstations of a settlement are, in body space.
// Derived from the plots, never saved; the schedule that reads them is settlersched.h.
#include "plots.h"
#include <vector>
class Planetoid;
struct SettlerGoals { std::vector<Vector3> bed, table, work; };
// One point per distinct part of `plot` whose type is Bed (bed), Cauldron or Campfire (table: no Table part type
// exists, src/engine/plots.h:39-90, so the kitchen furniture of settlementrooms.h:18 stands in until slice 2), or
// Anvil, Kiln, Bloomery or ForgeHammer (work) - the furniture table of settlementrooms.h:14-20. The point is the
// centre of that part's cell in body space: plot.toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize,
// (c.z + 0.5f) * kCellSize }), c the part's cell. In plot.parts order.
SettlerGoals Settler_Goals(const Plot& plot);
// The goals of the body's first plot, as src/space/animals.cpp:423 walks body.plots->plots, cached on the address
// of `body` and rebuilt when that plot's cells.size() changes. Empty vectors when the body has no plot.
const SettlerGoals& Settler_GoalsFor(const Planetoid& body);
#endif // SETTLERS_H
