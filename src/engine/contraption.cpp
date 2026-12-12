// (#3839) Contraption assembly core: ConnectedParts walks a plot's parts out from an anchor.
#include "contraption.h"

#include <algorithm>
#include <vector>

#include "plots.h"

namespace {

// (#3839) A part conducts the walk when every cell of its footprint is full: shapes that only fill
// part of a cell keep their neighbour's face, so the walk stops at them (plots.cpp PartCells).
bool Conducts(const Part& p) {
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(p, fp);
    if (fp.empty()) return false;
    for (const auto& c : fp) if (!c.second.full) return false;
    return true;
}

} // namespace

std::vector<int> ConnectedParts(const Plot& pl, int anchor, std::initializer_list<int> axes) {
    std::vector<int> out;
    if (anchor < 0 || anchor >= (int)pl.parts.size() || pl.parts[anchor].type == PartType::Count) return out;
    std::vector<char> seen(pl.parts.size(), 0); // one slot per part index
    std::vector<int> queue{ anchor };
    seen[anchor] = 1;
    out.push_back(anchor);
    for (size_t head = 0; head < queue.size(); ++head) {
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(pl.parts[queue[head]], fp);
        for (const auto& cell : fp)
            for (int axis : axes) {
                if (axis < 0 || axis > 2) continue;
                for (int s = -1; s <= 1; s += 2) {
                    const Int3 dir = axis == 0 ? Int3{ s, 0, 0 } : (axis == 1 ? Int3{ 0, s, 0 } : Int3{ 0, 0, s });
                    const int next = pl.partAt({ cell.first.x + dir.x, cell.first.y + dir.y, cell.first.z + dir.z });
                    if (next < 0 || seen[next]) continue;
                    seen[next] = 1;
                    if (pl.parts[next].type == PartType::Count || !Conducts(pl.parts[next])) continue; // stops here
                    out.push_back(next);
                    queue.push_back(next);
                }
            }
    }
    std::sort(out.begin(), out.end());
    return out;
}

static std::vector<Contraption> gContraptions; // (#3839) the registered bodies, in assembly order

bool Contraption_Assemble(Plot& pl, int anchor, std::initializer_list<int> axes, Contraption& out) {
    out = Contraption();
    out.plotId = pl.id;
    out.anchor = anchor;
    out.parts = ConnectedParts(pl, anchor, axes); // the c1 function above: never redefine it here
    out.assembled = !out.parts.empty();
    if (out.assembled) gContraptions.push_back(out);
    return out.assembled;
}

bool Contraption_Disassemble(Plot& pl, Contraption& c) {
    (void)pl; // the parts never leave the grid in C1; the plot comes back when bodies move (C1d)
    bool found = false;
    for (size_t i = 0; i < gContraptions.size(); ++i)
        if (gContraptions[i].plotId == c.plotId && gContraptions[i].anchor == c.anchor) {
            gContraptions.erase(gContraptions.begin() + (ptrdiff_t)i);
            found = true;
            break;
        }
    c.parts.clear();
    c.assembled = false;
    return found;
}

const std::vector<Contraption>& Contraption_All() { return gContraptions; }

void Contraption_Update(float dt) { (void)dt; } // stub (#3839): the bodies move later

void Contraption_Save(FILE* f) { (void)f; } // stub (#3839): no save-format change

bool Contraption_LoadLine(const std::string& line) { (void)line; return false; } // stub: nothing matches

#ifdef RAYLIBGAME_UNIT_TESTS
#include <string>
#include "unit_helpers.h"

namespace {
// (#3839) the failure text prints the actual vector
std::string PartsStr(const std::vector<int>& v) {
    std::string s = "{";
    for (size_t i = 0; i < v.size(); ++i) { if (i) s += ", "; s += std::to_string(v[i]); }
    return s + "}";
}
} // namespace

TEST(Contraption, ConnectedPartsWalksFacesStopsAndDeadAnchors) {
    Plot pl;
    EXPECT_EQ(pl.place({ PartType::Piston, { 0, 0, 0 }, 0, 0 }), 0); // the anchor: one full cell at the origin
    EXPECT_EQ(pl.place({ PartType::Cube, { 1, 0, 0 }, 0, 0 }), 1);   // across the anchor's +x face
    EXPECT_EQ(pl.place({ PartType::Shaft, { 0, 1, 0 }, 0, 0 }), 2);  // above: not full, the walk stops there
    EXPECT_EQ(pl.place({ PartType::Cube, { 0, -1, 0 }, 0, 0 }), 3);  // across the anchor's -y face
    EXPECT_EQ(pl.place({ PartType::Cube, { 0, 2, 0 }, 0, 0 }), 4);   // beyond the shaft: never reached

    // axes {1} (y): part 3 across the -y face; the shaft above stops the +y walk
    EXPECT_EQ(ConnectedParts(pl, 0, { 1 }), (std::vector<int>{ 0, 3 })) << PartsStr(ConnectedParts(pl, 0, { 1 }));
    EXPECT_EQ(ConnectedParts(pl, 0, { 0 }), (std::vector<int>{ 0, 1 })) << PartsStr(ConnectedParts(pl, 0, { 0 }));
    // both axes: {0, 1, 3}; the shaft (2) and cube (4) stay out.
    EXPECT_EQ(ConnectedParts(pl, 0, { 0, 1 }), (std::vector<int>{ 0, 1, 3 })) << PartsStr(ConnectedParts(pl, 0, { 0, 1 }));
    // an empty axis list gives only the anchor.
    EXPECT_EQ(ConnectedParts(pl, 0, { }), (std::vector<int>{ 0 })) << PartsStr(ConnectedParts(pl, 0, { }));

    // removed, out-of-range and negative anchors give nothing.
    EXPECT_TRUE(pl.remove(3));
    EXPECT_EQ(ConnectedParts(pl, 3, { 1 }), (std::vector<int>{ })) << "a removed anchor";
    EXPECT_EQ(ConnectedParts(pl, 99, { 1 }), (std::vector<int>{ })) << "out of range";
    EXPECT_EQ(ConnectedParts(pl, -1, { 1 }), (std::vector<int>{ })) << "negative";
    // with part 3 gone the y walk gives {0}.
    EXPECT_EQ(ConnectedParts(pl, 0, { 1 }), (std::vector<int>{ 0 })) << PartsStr(ConnectedParts(pl, 0, { 1 }));
}

// (#3839) Assemble gathers a registered body; a dead anchor gathers nothing; Disassemble drops the
// entry and clears the body; the stubs are inert.
TEST(Contraption, AssembleRegistersTheBodyAndDisassembleClearsIt) {
    Plot pl;
    pl.id = 7;
    EXPECT_EQ(pl.place({ PartType::Piston, { 0, 0, 0 }, 0, 0 }), 0);
    EXPECT_EQ(pl.place({ PartType::Cube, { 0, -1, 0 }, 0, 0 }), 1);
    EXPECT_EQ(Contraption_All().size(), 0u);

    Contraption c;
    EXPECT_TRUE(Contraption_Assemble(pl, 0, { 1 }, c)) << PartsStr(c.parts);
    EXPECT_EQ(c.plotId, 7u);
    EXPECT_EQ(c.anchor, 0);
    EXPECT_EQ(c.parts, (std::vector<int>{ 0, 1 })) << PartsStr(c.parts);
    EXPECT_TRUE(c.assembled);
    ASSERT_EQ(Contraption_All().size(), 1u);

    // a dead anchor gathers nothing
    EXPECT_TRUE(pl.remove(1));
    Contraption dead;
    EXPECT_FALSE(Contraption_Assemble(pl, 1, { 1 }, dead));
    EXPECT_FALSE(dead.assembled);
    EXPECT_TRUE(dead.parts.empty());
    EXPECT_EQ(Contraption_All().size(), 1u);

    EXPECT_TRUE(Contraption_Disassemble(pl, c));
    EXPECT_FALSE(c.assembled);
    EXPECT_TRUE(c.parts.empty());
    EXPECT_EQ(Contraption_All().size(), 0u);
    EXPECT_FALSE(Contraption_Disassemble(pl, c)) << "already gone";

    // the stubs are inert
    Contraption_Update(0.5f);
    FILE* f = tmpfile();
    ASSERT_NE(f, nullptr);
    Contraption_Save(f);
    EXPECT_EQ(ftell(f), 0);
    fclose(f);
    EXPECT_FALSE(Contraption_LoadLine("contraption 7 0 0 1"));
    EXPECT_FALSE(Contraption_LoadLine(""));
}

// (#3839) Assemble, Disassemble, assemble again: the parts never left the grid, so they keep the same
// plot indices the whole time and the second gather returns the identical index set; dropping one
// carried part changes the set exactly by that index.
TEST(Contraption, AssembleThenDisassembleReturnsTheSameIndices) {
    Plot pl;
    EXPECT_EQ(pl.place({ PartType::Piston, { 0, 0, 0 }, 0, 0 }), 0);
    EXPECT_EQ(pl.place({ PartType::Cube, { 1, 0, 0 }, 0, 0 }), 1);
    EXPECT_EQ(pl.place({ PartType::Cube, { 0, -1, 0 }, 0, 0 }), 2);

    Contraption a;
    ASSERT_TRUE(Contraption_Assemble(pl, 0, { 0, 1 }, a)) << PartsStr(a.parts);
    const std::vector<int> first = a.parts;
    EXPECT_EQ(first, (std::vector<int>{ 0, 1, 2 })) << PartsStr(first);

    ASSERT_TRUE(Contraption_Disassemble(pl, a));
    // the parts never left the grid: same indices, same cells
    EXPECT_EQ(pl.partAt({ 0, 0, 0 }), 0);
    EXPECT_EQ(pl.partAt({ 1, 0, 0 }), 1);
    EXPECT_EQ(pl.partAt({ 0, -1, 0 }), 2);

    // the second gather returns the same indices
    Contraption b;
    ASSERT_TRUE(Contraption_Assemble(pl, 0, { 0, 1 }, b));
    EXPECT_EQ(b.parts, first) << PartsStr(b.parts);

    // remove one carried part: the next gather drops it
    EXPECT_TRUE(pl.remove(2));
    Contraption d;
    ASSERT_TRUE(Contraption_Assemble(pl, 0, { 0, 1 }, d));
    EXPECT_EQ(d.parts, (std::vector<int>{ 0, 1 })) << PartsStr(d.parts);
    EXPECT_EQ(pl.partAt({ 1, 0, 0 }), 1);
}
#endif
