#ifndef CONTRAPTION_H
#define CONTRAPTION_H

// (#3839) Contraption assembly core (C1). This chunk declares ConnectedParts only; the Contraption
// struct and the entry points come next.

#include <cstdint>
#include <cstdio>
#include <initializer_list>
#include <string>
#include <vector>

class Plot;
class PlotSet;
class Scene;

// (#3839) The part indices connected to `anchor`, sorted ascending; `anchor` is in the result when it
// is live (in range, not removed) and is always expanded. Two parts connect when a cell of one is
// face-adjacent to a cell of the other across a face perpendicular to one of the plot axes in `axes`
// (0 = x, 1 = y, 2 = z; both signs). A neighbour is entered only when every cell of its
// Plot::Footprint is full (CellShape::full); a part that is not full (a turning shaft, a slab, a
// ladder) or removed (PartType::Count) stops the walk. A dead anchor gives an empty result.
// Breadth-first over pl.partAt(); each part is visited at most once.
std::vector<int> ConnectedParts(const Plot& pl, int anchor, std::initializer_list<int> axes);

constexpr double kPistonSpeedM = 0.5; // (#3839 C1d) piston extension speed, m/s
constexpr double kPistonMaxM = 1.0;   // (#3839 C1d) piston extension limit, m

// (#3839) One assembled body: the plot it was gathered from, the driving part's index and the part
// indices it carries. It does not move yet: C1 gathers and releases.
struct Contraption {
    uint32_t plotId = 0;    // Plot::id the body was gathered from
    uint64_t netId = 0;     // (#3839) the owning body's Planetoid::netId: plot ids repeat across bodies
    int anchor = -1;        // the driving part's index in that plot
    std::vector<int> parts; // the part indices it carries, sorted ascending (ConnectedParts' result)
    bool assembled = false; // false once Disassemble has run
    int axis = 1;           // (#3839 C1d) piston push axis (0=x, 1=y, 2=z)
    int dir = 1;            // (#3839 C1d) sign along axis, from the orientation
    double extension = 0.0; // (#3839 C1d) metres extended, 0..kPistonMaxM (double: planet scale)
    bool powered = false;   // (#3839 C1d) rotation part adjacent at last Assemble/Update
};

// (#3839) Gather around `anchor`: out gets plotId, anchor and ConnectedParts(pl, anchor, axes);
// true and registered in Contraption_All() when parts is not empty, else false, nothing registered.
bool Contraption_Assemble(Plot& pl, uint64_t netId, int anchor, std::initializer_list<int> axes, Contraption& out);
// (#3839) Release: drop the first Contraption_All() entry with the same plotId and anchor, clear
// out.parts, assembled false. The parts never left the grid in C1. True when an entry was dropped.
bool Contraption_Disassemble(Plot& pl, Contraption& c);
// (#3839) The registered bodies, in assembly order.
const std::vector<Contraption>& Contraption_All();
// (#3839 C1d) Advance assembled bodies from pl: powered extends toward kPistonMaxM, unpowered
// retracts at twice kPistonSpeedM (1.0 m/s with kPistonSpeedM 0.5); a dead anchor releases.
void Contraption_Update(Plot& pl, uint64_t netId, float dt);
// (#3839 C1) Step every registered body on every plot of every loaded body; main thread only.
void Contraption_UpdateWorld(Scene& world, float dt);
// (#3839 C1d) Save writes one "contraption ..." line per registered body; LoadLine parses one such
// line and registers the body. The save-file wiring comes with C1e.
void Contraption_Save(FILE* f);
bool Contraption_LoadLine(const std::string& line);
// (#3839 C1e) The registered bodies on any plot of `set`, and their lines in Contraption_Save's format.
int Contraption_CountFor(const PlotSet& set, uint64_t bodyNetId = 0);
void Contraption_SaveFor(const PlotSet& set, FILE* f, uint64_t bodyNetId = 0);

#endif
