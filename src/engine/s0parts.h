// (#5863) Placed blocks and parts as S0 rock (swe::RockOf::Parts), so they dam S0 water.
//
// The old water has no placement events: it polls each plot's version and reads the sections that changed (fluid.cpp,
// part snaps). Tracker does the same, so a place, a removal, a plot that goes and a loaded save all arrive here. It knows
// no water: the caller maps body points to its own columns and hands the changed columns to its SetColumns (the spot:
// s0spot::SendParts; a moving window: one Tracker per region with the region's columns, and World::SetColumns).

#pragma once

#include "plots.h"
#include "swe_tier.h"

#include <array>
#include <deque>
#include <functional>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace s0parts {

// The column over a body-local point and the point's height over z = 0, um (s0spot::ColumnAt). False: no column there.
using Place = std::function<bool(Vector3 local, int& i, int& j, int64_t& zUm)>;

using Footprint = swe::Footprint;

// (#6092) What the parts leave open in column (i, j) over ground at bedUm. Its square metre is sampled 16 x 16. A sample in or on
// the edge of a cell (1 cm wider all round: float noise at a planet's radius) is shut, and so is the step between two samples that
// a cell cuts through, so cells that touch, even at a corner, leave no way between them. (#6298) The column has a floor L: the bed,
// or a part's top under the column's top, raised only for what the lower one had not: an open quarter (#6336: a placed floor under
// a wall), or a way across (W to E, S to N). What stands at or under L
// is open (a sill, a floor slab, a step), and L > bedUm is ground: the first span of `solid`. Of what is open the largest connected
// piece is kept (equal ones: the first sample's): water that gets from one
// column to the next has a real gap all the way. A part that hangs over the piece (a deck across a gap) is a roof, not a wall.
// Whole numbers only; the order of the cells changes nothing. Open or shut depends on the parts and the ground alone, never on the
// water: only an edit may switch it, so no opening shuts while water runs through it.
struct Opening {
    std::vector<swe::SolidSpan> solid;  // the parts the cut does not stand for: the floor { bedUm, L } if L > bedUm, and roofs over
                                        // the opening (the water's lid is the lowest underside, also under cut.topUm); if under a quarter of the column is left, first the
                                        // ground's own { bedUm, the parts' top }: the column is shut, as without #6092
    bool isCut = false;
    swe::Cut cut;                       // if isCut
};
Opening OpeningOf(const std::vector<Footprint>& cells, int i, int j, int64_t bedUm);

// (#6092) Where footprints are wanted: a body point in the caller's columns, um, also past their edge (false: no such place), and
// the columns there are, [0, nx) x [0, ny).
struct Ground {
    std::function<bool(Vector3 local, int64_t& xUm, int64_t& yUm, int64_t& zUm)> point;
    int nx = 0, ny = 0;
};

// A column is solid over a part cell's whole height wherever the cell overlaps its square: walls of one 0.5 m block hold
// at any angle, and a hole narrower than a column can stay shut. Solid cells: a full shape or one holding the cell's
// centre (the old water's test), no microblocks, no conduits. (#6008) S0 also leaves out the part kinds that PartS0Water
// (plots.h) lists as Open; the old water still counts those, water wheels too. Main thread.
class Tracker {
public:
    // Looks for changed plots (null: none left), then reads changed sections up to maxCells cells; a section is read
    // whole, one that would go over waits for the next call (the first of a call is read whatever its size). place must map the same way on every call (else Clear).
    // ground (#6092): keeps the cells' footprints too; given on every call or on none.
    void Read(const PlotSet* plots, const Place& place, int maxCells, const Ground* ground = nullptr);
    // At most maxColumns of the columns that changed, longest waiting first, each with every part span in it now and, read with
    // a Ground, its cells (ColumnRock::cells).
    std::vector<swe::ColumnRock> Next(int maxColumns);
    swe::ColumnRock Column(int i, int j) const; // the parts in this column now (a window's new strip)
    std::vector<Footprint> Footprints(int i, int j) const;   // (#6092) the cells over this column, for OpeningOf (any thread)
    bool Idle() const { return queue.empty() && dirty.empty(); }
    void Clear(); // forgets all: the next Read sees every plot as new

private:
    struct PlotState {
        uint32_t version = 0;
        SectionCursor cursor;
        std::unordered_map<Int3, std::vector<int64_t>> secs; // section -> the columns its cells are in
        std::unordered_set<Int3> waiting;                    // sections in queue
    };
    struct Entry { uint64_t plot; Int3 sec; swe::SolidSpan span; };
    struct Area { uint64_t plot; Int3 sec; Footprint cell; };
    void Drop(uint64_t plot, PlotState& state, Int3 sec);
    void Mark(int64_t key);

    std::unordered_map<uint64_t, PlotState> states; // by Plot::serial
    std::deque<std::pair<uint64_t, Int3>> queue;
    std::unordered_map<int64_t, std::vector<Entry>> columns;
    std::unordered_map<int64_t, std::vector<Area>> areas;    // (#6092) with a Ground: a cell can be in more columns than in `columns`
    std::deque<int64_t> dirty;
    std::unordered_set<int64_t> isDirty;
};

} // namespace s0parts
