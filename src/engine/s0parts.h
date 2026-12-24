// (#5863) Placed blocks and parts as S0 rock (swe::RockOf::Parts), so they dam S0 water.
//
// The old water has no placement events: it polls each plot's version and reads the sections that changed (fluid.cpp,
// part snaps). Tracker does the same, so a place, a removal, a plot that goes and a loaded save all arrive here. It knows
// no water: the caller maps body points to its own columns and hands the changed columns to its SetColumns (the spot:
// s0spot::SendParts; a moving window: one Tracker per region with the region's columns, and World::SetColumns).

#pragma once

#include "plots.h"
#include "swe_tier.h"

#include <deque>
#include <functional>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace s0parts {

// The column over a body-local point and the point's height over z = 0, um (s0spot::ColumnAt). False: no column there.
using Place = std::function<bool(Vector3 local, int& i, int& j, int64_t& zUm)>;

// A column is solid over a part cell's whole height wherever the cell overlaps its square: walls of one 0.5 m block hold
// at any angle, and a hole narrower than a column can stay shut. Solid cells: a full shape or one holding the cell's
// centre (the old water's test), no microblocks, no conduits. (#6008) S0 also leaves out the part kinds that PartS0Water
// (plots.h) lists as Open; the old water still counts those, water wheels too. Main thread.
class Tracker {
public:
    // Looks for changed plots (null: none left), then reads changed sections until maxCells cells are read; a section is
    // read whole, the rest waits for the next call. place must map the same way on every call (else Clear).
    void Read(const PlotSet* plots, const Place& place, int maxCells);
    // At most maxColumns of the columns that changed, longest waiting first, each with every part span in it now.
    std::vector<swe::ColumnRock> Next(int maxColumns);
    swe::ColumnRock Column(int i, int j) const; // the parts in this column now (a window's new strip)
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
    void Drop(uint64_t plot, PlotState& state, Int3 sec);
    void Mark(int64_t key);

    std::unordered_map<uint64_t, PlotState> states; // by Plot::serial
    std::deque<std::pair<uint64_t, Int3>> queue;
    std::unordered_map<int64_t, std::vector<Entry>> columns;
    std::deque<int64_t> dirty;
    std::unordered_set<int64_t> isDirty;
};

} // namespace s0parts
