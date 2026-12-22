// (#3839) Contraption assembly core: ConnectedParts walks a plot's parts out from an anchor.
#include "contraption.h"

#include <algorithm>
#include <sstream>
#include <vector>

#include "plots.h"
#include "scene.h"
#include "worldtypes.h"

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

// (#3839 C1d) The piston's facing: its local +z through Orientation(p.orient) (row-major, v'=M v),
// the image of +z being column 2. Writes the plot axis (0/1/2) and its sign (+1/-1).
void PistonFacing(const Part& p, int& axis, int& dir) {
    const int* M = Orientation(p.orient);
    const int v[3] = { M[2], M[5], M[8] };
    int found = -1, sign = 1, nz = 0;
    for (int i = 0; i < 3; ++i) if (v[i]) { ++nz; found = i; sign = v[i] > 0 ? 1 : -1; }
    if (nz == 1) { axis = found; dir = sign; } else { axis = 1; dir = 1; }
}

// (#3839 C1d) True when a face-neighbour of any cell of the anchor's footprint is a rotation part.
bool PistonPowered(const Plot& pl, int anchor) {
    if (anchor < 0 || anchor >= (int)pl.parts.size() || pl.parts[anchor].type == PartType::Count) return false;
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(pl.parts[anchor], fp);
    static const Int3 dirs[6] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    for (const auto& cell : fp)
        for (const Int3& d : dirs) {
            const int n = pl.partAt({ cell.first.x + d.x, cell.first.y + d.y, cell.first.z + d.z });
            if (n >= 0 && n < (int)pl.parts.size() && pl.parts[n].type != PartType::Count && IsRotationPart(pl.parts[n].type)) return true;
        }
    return false;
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

bool Contraption_Assemble(Plot& pl, uint64_t netId, int anchor, std::initializer_list<int> axes, Contraption& out) {
    out = Contraption();
    out.plotId = pl.id;
    out.netId = netId;
    out.anchor = anchor;
    out.parts = ConnectedParts(pl, anchor, axes); // the c1 function above: never redefine it here
    out.assembled = !out.parts.empty();
    if (out.assembled && pl.parts[anchor].type == PartType::Piston) { // (#3839 C1d) piston state
        PistonFacing(pl.parts[anchor], out.axis, out.dir);
        out.powered = PistonPowered(pl, anchor);
    }
    if (out.assembled) gContraptions.push_back(out);
    return out.assembled;
}

bool Contraption_Disassemble(Plot& pl, Contraption& c) {
    (void)pl; // the parts never leave the grid in C1; the plot comes back when bodies move (C1d)
    bool found = false;
    for (size_t i = 0; i < gContraptions.size(); ++i)
        if (gContraptions[i].netId == c.netId && gContraptions[i].plotId == c.plotId && gContraptions[i].anchor == c.anchor) {
            gContraptions.erase(gContraptions.begin() + (ptrdiff_t)i);
            found = true;
            break;
        }
    c.parts.clear();
    c.assembled = false;
    return found;
}

const std::vector<Contraption>& Contraption_All() { return gContraptions; }

void Contraption_Update(Plot& pl, uint64_t netId, float dt) {
    // (#3839 C1d) Advance this plot's bodies: a piston extends at kPistonSpeedM when powered and
    // retracts twice as fast when not; a dead anchor releases the body. Disassemble erases entry i,
    // so continue without ++i.
    for (size_t i = 0; i < gContraptions.size();) {
        Contraption& c = gContraptions[i];
        if (c.netId != netId || c.plotId != pl.id) { ++i; continue; }
        const bool alive = c.anchor >= 0 && c.anchor < (int)pl.parts.size()
            && pl.parts[c.anchor].type != PartType::Count;
        if (!alive) { Contraption_Disassemble(pl, c); continue; }
        if (pl.parts[c.anchor].type == PartType::Piston) {
            c.powered = PistonPowered(pl, c.anchor);
            c.extension += (c.powered ? kPistonSpeedM : -2.0 * kPistonSpeedM) * (double)dt;
            if (c.extension < 0.0) c.extension = 0.0;
            if (c.extension > kPistonMaxM) c.extension = kPistonMaxM;
        }
        ++i;
    }
}

void Contraption_UpdateWorld(Scene& world, float dt) {
    for (auto& obj : world.objects) {
        auto* p = dynamic_cast<Planetoid*>(obj.get());
        if (!p || !p->plots) continue;
        for (auto& pl : p->plots->plots) if (pl) Contraption_Update(*pl, p->netId, dt);
    }
}

static void Contraption_SaveLine(FILE* f, const Contraption& c) {
    fprintf(f, "contraption %llu %u %d %d %d %.6f %d", (unsigned long long)c.netId, c.plotId, c.anchor, c.axis, c.dir, c.extension, (int)c.parts.size());
    for (int p : c.parts) fprintf(f, " %d", p);
    fprintf(f, "\n");
}

void Contraption_Save(FILE* f) {
    // (#3839 C1d) One line per registered body; the save-file wiring comes with C1e.
    for (const Contraption& c : gContraptions) Contraption_SaveLine(f, c);
}

// (#3839 C1e) Plot ids are per-PlotSet counters: two bodies can share one id (a known C1 limit).
static bool BodyInSet(const PlotSet& set, const Contraption& c) {
    for (const auto& p : set.plots) if (p->id == c.plotId) return true;
    return false;
}
static bool OwnedBy(const PlotSet& set, const Contraption& c, uint64_t bodyNetId) { return bodyNetId != 0 ? c.netId == bodyNetId : BodyInSet(set, c); }
int Contraption_CountFor(const PlotSet& set, uint64_t bodyNetId) {
    int n = 0;
    for (const Contraption& c : gContraptions) if (OwnedBy(set, c, bodyNetId)) ++n;
    return n;
}
void Contraption_SaveFor(const PlotSet& set, FILE* f, uint64_t bodyNetId) {
    for (const Contraption& c : gContraptions) if (OwnedBy(set, c, bodyNetId)) Contraption_SaveLine(f, c);
}

bool Contraption_LoadLine(const std::string& line) {
    // (#3839 C1d) Parse one "contraption ..." line and register the body: assembled true, powered
    // false (the next Update recomputes it). False for any other or malformed line.
    std::istringstream is(line);
    std::string tag;
    if (!(is >> tag) || tag != "contraption") return false;
    Contraption c;
    unsigned pid = 0;
    unsigned long long nid = 0;
    int n = 0;
    if (!(is >> nid >> pid >> c.anchor >> c.axis >> c.dir >> c.extension >> n)) return false;
    if (n < 0 || n > 4096) return false;
    if (c.dir != 1 && c.dir != -1) return false; // an old-format line must not parse
    c.netId = nid;
    c.plotId = pid;
    c.parts.assign((size_t)n, 0);
    for (int i = 0; i < n; ++i) if (!(is >> c.parts[(size_t)i])) return false;
    c.assembled = true;
    gContraptions.push_back(c);
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <memory>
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

// (#3839) gContraptions is one process-wide registry, so a test that leaves a body behind breaks the
// next one. Every test clears it first and last; Disassemble needs no plot, only a matching netId, plotId, anchor.
static void ClearContraptionRegistry() {
    while (!Contraption_All().empty()) {
        Contraption c = Contraption_All()[0];
        Plot pl;
        if (!Contraption_Disassemble(pl, c)) break; // no match: never spin on a stuck entry
    }
}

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
    ClearContraptionRegistry();
    Plot pl;
    pl.id = 7;
    EXPECT_EQ(pl.place({ PartType::Piston, { 0, 0, 0 }, 0, 0 }), 0);
    EXPECT_EQ(pl.place({ PartType::Cube, { 0, -1, 0 }, 0, 0 }), 1);
    EXPECT_EQ(Contraption_All().size(), 0u);

    Contraption c;
    EXPECT_TRUE(Contraption_Assemble(pl, 0, 0, { 1 }, c)) << PartsStr(c.parts);
    EXPECT_EQ(c.plotId, 7u);
    EXPECT_EQ(c.anchor, 0);
    EXPECT_EQ(c.parts, (std::vector<int>{ 0, 1 })) << PartsStr(c.parts);
    EXPECT_TRUE(c.assembled);
    ASSERT_EQ(Contraption_All().size(), 1u);

    // a dead anchor gathers nothing
    EXPECT_TRUE(pl.remove(1));
    Contraption dead;
    EXPECT_FALSE(Contraption_Assemble(pl, 0, 1, { 1 }, dead));
    EXPECT_FALSE(dead.assembled);
    EXPECT_TRUE(dead.parts.empty());
    EXPECT_EQ(Contraption_All().size(), 1u);

    EXPECT_TRUE(Contraption_Disassemble(pl, c));
    EXPECT_FALSE(c.assembled);
    EXPECT_TRUE(c.parts.empty());
    EXPECT_EQ(Contraption_All().size(), 0u);
    EXPECT_FALSE(Contraption_Disassemble(pl, c)) << "already gone";

    // the stubs are inert
    Contraption_Update(pl, 0, 0.5f);
    FILE* f = tmpfile();
    ASSERT_NE(f, nullptr);
    Contraption_Save(f);
    EXPECT_EQ(ftell(f), 0);
    fclose(f);
    EXPECT_FALSE(Contraption_LoadLine("contraption 7 0 0 1"));
    EXPECT_FALSE(Contraption_LoadLine(""));
    ClearContraptionRegistry();
}

// (#3839) Assemble, Disassemble, assemble again: the parts never left the grid, so they keep the same
// plot indices the whole time and the second gather returns the identical index set; dropping one
// carried part changes the set exactly by that index.
TEST(Contraption, AssembleThenDisassembleReturnsTheSameIndices) {
    ClearContraptionRegistry();
    Plot pl;
    EXPECT_EQ(pl.place({ PartType::Piston, { 0, 0, 0 }, 0, 0 }), 0);
    EXPECT_EQ(pl.place({ PartType::Cube, { 1, 0, 0 }, 0, 0 }), 1);
    EXPECT_EQ(pl.place({ PartType::Cube, { 0, -1, 0 }, 0, 0 }), 2);

    Contraption a;
    ASSERT_TRUE(Contraption_Assemble(pl, 0, 0, { 0, 1 }, a)) << PartsStr(a.parts);
    const std::vector<int> first = a.parts;
    EXPECT_EQ(first, (std::vector<int>{ 0, 1, 2 })) << PartsStr(first);

    ASSERT_TRUE(Contraption_Disassemble(pl, a));
    // the parts never left the grid: same indices, same cells
    EXPECT_EQ(pl.partAt({ 0, 0, 0 }), 0);
    EXPECT_EQ(pl.partAt({ 1, 0, 0 }), 1);
    EXPECT_EQ(pl.partAt({ 0, -1, 0 }), 2);

    // the second gather returns the same indices
    Contraption b;
    ASSERT_TRUE(Contraption_Assemble(pl, 0, 0, { 0, 1 }, b));
    EXPECT_EQ(b.parts, first) << PartsStr(b.parts);

    // remove one carried part: the next gather drops it
    EXPECT_TRUE(pl.remove(2));
    Contraption d;
    ASSERT_TRUE(Contraption_Assemble(pl, 0, 0, { 0, 1 }, d));
    EXPECT_EQ(d.parts, (std::vector<int>{ 0, 1 })) << PartsStr(d.parts);
    EXPECT_EQ(pl.partAt({ 1, 0, 0 }), 1);
    ClearContraptionRegistry();
}

TEST(Contraption, AssembleRecordsPistonFacingAndPower) {
    ClearContraptionRegistry();
    Plot pl; pl.id = 21;
    EXPECT_EQ(pl.place({ PartType::Piston, { 0, 0, 0 }, 0, 0 }), 0);
    EXPECT_EQ(pl.place({ PartType::Cube, { 0, 0, -1 }, 0, 0 }), 1);
    EXPECT_EQ(pl.place({ PartType::Shaft, { 0, 0, 1 }, 0, 0 }), 2);
    Contraption c;
    ASSERT_TRUE(Contraption_Assemble(pl, 0, 0, { 2 }, c)) << PartsStr(c.parts);
    EXPECT_EQ(c.parts, (std::vector<int>{ 0, 1 })) << PartsStr(c.parts);
    EXPECT_EQ(c.axis, 2); EXPECT_EQ(c.dir, 1); // orient 0 faces +z
    EXPECT_TRUE(c.powered); // the shaft at (0,0,1) is a rotation part
    EXPECT_DOUBLE_EQ(c.extension, 0.0);
    EXPECT_TRUE(pl.remove(2));
    EXPECT_FALSE(PistonPowered(pl, 0)) << "no rotation neighbour left";
    ASSERT_TRUE(Contraption_Disassemble(pl, c));
    EXPECT_EQ(Contraption_All().size(), 0u);
    ClearContraptionRegistry();
}

TEST(Contraption, UpdateExtendsPoweredPistonRettractsAndReleasesDeadAnchor) {
    ClearContraptionRegistry();
    Plot pl; pl.id = 31;
    EXPECT_EQ(pl.place({ PartType::Piston, { 0, 0, 0 }, 0, 0 }), 0);
    EXPECT_EQ(pl.place({ PartType::Shaft, { 0, 0, 1 }, 0, 0 }), 1); // rotation neighbour: powered
    Contraption c;
    ASSERT_TRUE(Contraption_Assemble(pl, 0, 0, { 2 }, c)) << PartsStr(c.parts);
    EXPECT_EQ(c.parts, (std::vector<int>{ 0 })) << "the shaft does not conduct";
    Contraption_Update(pl, 0, 1.0f);
    ASSERT_EQ(Contraption_All().size(), 1u);
    EXPECT_DOUBLE_EQ(Contraption_All()[0].extension, 0.5); // kPistonSpeedM * 1 s
    Contraption_Update(pl, 0, 2.0f);
    EXPECT_DOUBLE_EQ(Contraption_All()[0].extension, 1.0) << "clamped at kPistonMaxM";
    EXPECT_TRUE(pl.remove(1)); // no rotation neighbour left: retracts
    Contraption_Update(pl, 0, 0.5f);
    EXPECT_DOUBLE_EQ(Contraption_All()[0].extension, 0.5);
    Contraption_Update(pl, 0, 1.0f);
    EXPECT_DOUBLE_EQ(Contraption_All()[0].extension, 0.0);
    Contraption_Update(pl, 0, 1.0f);
    EXPECT_DOUBLE_EQ(Contraption_All()[0].extension, 0.0) << "never below 0";
    EXPECT_TRUE(pl.remove(0)); // dead anchor: the body releases
    Contraption_Update(pl, 0, 0.5f);
    EXPECT_EQ(Contraption_All().size(), 0u);
    ClearContraptionRegistry();
}

TEST(Contraption, SaveWritesOneLinePerBodyAndLoadLineRestoresIt) {
    ClearContraptionRegistry();
    Plot pl; pl.id = 42;
    EXPECT_EQ(pl.place({ PartType::Piston, { 0, 0, 0 }, 0, 0 }), 0);
    EXPECT_EQ(pl.place({ PartType::Cube, { 1, 0, 0 }, 0, 0 }), 1);
    EXPECT_EQ(pl.place({ PartType::Shaft, { 0, 0, 1 }, 0, 0 }), 2); // powered: extends
    Contraption c;
    ASSERT_TRUE(Contraption_Assemble(pl, 0, 0, { 0 }, c)) << PartsStr(c.parts);
    Contraption_Update(pl, 0, 1.0f); // registry entry extends to 0.5 (kPistonSpeedM * 1 s)
    FILE* f = tmpfile();
    ASSERT_NE(f, nullptr);
    Contraption_Save(f);
    fflush(f);
    rewind(f);
    char buf[256];
    ASSERT_NE(fgets(buf, sizeof buf, f), nullptr);
    EXPECT_STREQ(buf, "contraption 0 42 0 2 1 0.500000 2 0 1\n");
    EXPECT_EQ(fgets(buf, sizeof buf, f), nullptr) << "one line per body";
    fclose(f);
    ASSERT_TRUE(Contraption_Disassemble(pl, c));
    ASSERT_EQ(Contraption_All().size(), 0u);
    EXPECT_TRUE(Contraption_LoadLine("contraption 0 42 0 2 1 0.500000 2 0 1"));
    ASSERT_EQ(Contraption_All().size(), 1u);
    const Contraption& r = Contraption_All()[0];
    EXPECT_EQ(r.plotId, 42u);
    EXPECT_EQ(r.anchor, 0);
    EXPECT_EQ(r.axis, 2); EXPECT_EQ(r.dir, 1);
    EXPECT_DOUBLE_EQ(r.extension, 0.5);
    EXPECT_EQ(r.parts, (std::vector<int>{ 0, 1 })) << PartsStr(r.parts);
    EXPECT_TRUE(r.assembled);
    EXPECT_FALSE(r.powered) << "the next Update recomputes it";
    EXPECT_FALSE(Contraption_LoadLine("contraption 42 0 2 1")) << "incomplete";
    EXPECT_FALSE(Contraption_LoadLine("plot 42"));
    EXPECT_FALSE(Contraption_LoadLine(""));
    EXPECT_FALSE(Contraption_LoadLine("contraption 42 0 2 1 0.500000 2 0 1"));
    Contraption loaded; loaded.plotId = 42; loaded.anchor = 0;
    EXPECT_TRUE(Contraption_Disassemble(pl, loaded));
    EXPECT_EQ(Contraption_All().size(), 0u);
    ClearContraptionRegistry();
}

TEST(Contraption, PlotSaveRoundTripKeepsExtension) {
    ClearContraptionRegistry();
    auto plot = std::make_unique<Plot>();
    plot->id = 61; plot->origin = DVec3(0.0, 100.0, 0.0);
    plot->up = { 0, 1, 0 }; plot->east = { 1, 0, 0 }; plot->north = { 0, 0, 1 };
    EXPECT_EQ(plot->place({ PartType::Piston, { 0, 0, 0 }, 0, 0 }), 0);
    EXPECT_EQ(plot->place({ PartType::Shaft, { 0, 0, 1 }, 0, 0 }), 1);
    Contraption c;
    ASSERT_TRUE(Contraption_Assemble(*plot, 0, 0, { 2 }, c)) << PartsStr(c.parts);
    Contraption_Update(*plot, 0, 1.0f);
    ASSERT_DOUBLE_EQ(Contraption_All()[0].extension, 0.5);
    PlotSet set;
    set.plots.push_back(std::move(plot));
    const char* path = "plot_contraption_test.tmp";
    FILE* f = fopen(path, "w");
    ASSERT_NE(f, nullptr);
    set.save(f);
    fclose(f);
    ClearContraptionRegistry();
    PlotSet back;
    f = fopen(path, "r");
    ASSERT_NE(f, nullptr);
    ASSERT_TRUE(back.load(f)) << "the plots10 section did not load";
    fclose(f);
    std::remove(path);
    ASSERT_EQ(back.plots.size(), 1u);
    ASSERT_EQ(Contraption_All().size(), 1u) << "no contraption line survived the plot save";
    const Contraption& r = Contraption_All()[0];
    EXPECT_EQ(r.plotId, 61u);
    EXPECT_EQ(r.anchor, 0);
    EXPECT_EQ(r.axis, 2); EXPECT_EQ(r.dir, 1);
    EXPECT_DOUBLE_EQ(r.extension, 0.5);
    EXPECT_EQ(r.parts, (std::vector<int>{ 0 })) << PartsStr(r.parts);
    EXPECT_FALSE(r.powered);
    ClearContraptionRegistry();
}

TEST(Contraption, UpdateWorldStepsBodiesOnLoadedPlanetoids) {
    ClearContraptionRegistry();
    Scene& world = UnitTest::FieldOnlyScene();
    world.objects.clear();
    auto* b = new Planetoid("snap", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 100.0f);
    b->field = std::make_shared<PlanetField>(7u, 100.0f, false);
    b->plots = std::make_unique<PlotSet>();
    Plot* pl = b->plots->createAt(7u, { 0.0f, 0.0f, 0.0f });
    ASSERT_NE(pl, nullptr);
    EXPECT_EQ(pl->place({ PartType::Piston, { 0, 0, 0 }, 0, 0 }), 0);
    EXPECT_EQ(pl->place({ PartType::Shaft, { 1, 0, 0 }, 0, 0 }), 1); // powers the piston
    world.objects.push_back(std::unique_ptr<Object>(b));
    Contraption c;
    ASSERT_TRUE(Contraption_Assemble(*pl, 0, 0, { 1 }, c));
    Contraption_UpdateWorld(world, 0.5f); // powered: extends at kPistonSpeedM
    EXPECT_NEAR(Contraption_All()[0].extension, 0.25, 1e-12);
    ClearContraptionRegistry();
}

TEST(Contraption, SamePlotIdOnTwoBodiesDoesNotCollide) {
    ClearContraptionRegistry();
    // Two bodies whose plots share one id: netId joins the registry key, so the bodies stay apart.
    auto a = std::make_unique<Plot>();
    auto b = std::make_unique<Plot>();
    a->id = 9; b->id = 9; // plot ids repeat across bodies
    EXPECT_EQ(a->place({ PartType::Piston, { 0, 0, 0 }, 0, 0 }), 0);
    EXPECT_EQ(a->place({ PartType::Cube, { 0, -1, 0 }, 0, 0 }), 1);
    EXPECT_EQ(b->place({ PartType::Piston, { 0, 0, 0 }, 0, 0 }), 0);
    EXPECT_EQ(b->place({ PartType::Shaft, { 0, 0, 1 }, 0, 0 }), 1); // a rotation neighbour: powered
    Contraption ca, cb;
    EXPECT_TRUE(Contraption_Assemble(*a, 501, 0, { 1 }, ca));
    EXPECT_TRUE(Contraption_Assemble(*b, 502, 0, { 2 }, cb));
    EXPECT_EQ(Contraption_All().size(), 2u);
    EXPECT_TRUE(Contraption_Disassemble(*a, ca));
    ASSERT_EQ(Contraption_All().size(), 1u);
    EXPECT_EQ(Contraption_All()[0].netId, 502u); // only b's body remains
    Contraption_Update(*b, 501, 1.0f); // the wrong netId: b's body does not move
    EXPECT_DOUBLE_EQ(Contraption_All()[0].extension, 0.0);
    Contraption_Update(*b, 502, 1.0f);
    EXPECT_DOUBLE_EQ(Contraption_All()[0].extension, 0.5);
    PlotSet setB;
    setB.plots.push_back(std::move(b));
    EXPECT_EQ(Contraption_CountFor(setB, 502), 1);
    FILE* f = tmpfile();
    ASSERT_NE(f, nullptr);
    Contraption_SaveFor(setB, f, 502);
    fflush(f);
    rewind(f);
    char buf[256];
    ASSERT_NE(fgets(buf, sizeof buf, f), nullptr);
    EXPECT_STREQ(buf, "contraption 502 9 0 2 1 0.500000 1 0\n");
    EXPECT_EQ(fgets(buf, sizeof buf, f), nullptr) << "exactly one line";
    fclose(f);
    EXPECT_EQ(Contraption_CountFor(setB, 501), 0);
    ClearContraptionRegistry();
}

TEST(PlotSetSave, ContraptionSectionFiltersByBodyNetId) {
    ClearContraptionRegistry();
    // Two bodies' plot sets with the same plot id 9: each save carries only its own body's contraption.
    PlotSet sets[2];
    const uint64_t ids[2] = { 501, 502 };
    for (int i = 0; i < 2; ++i) {
        auto pl = std::make_unique<Plot>();
        pl->id = 9;
        EXPECT_EQ(pl->place({ PartType::Piston, { 0, 0, 0 }, 0, 0 }), 0);
        EXPECT_EQ(pl->place({ PartType::Cube, { 0, 0, -1 }, 0, 0 }), 1);
        Contraption c;
        EXPECT_TRUE(Contraption_Assemble(*pl, ids[i], 0, { 2 }, c));
        sets[i].plots.push_back(std::move(pl));
    }
    ASSERT_EQ(Contraption_All().size(), 2u);
    for (int i = 0; i < 2; ++i) {
        FILE* f = tmpfile();
        ASSERT_NE(f, nullptr);
        sets[i].save(f, ids[i]);
        fflush(f);
        rewind(f);
        std::string text;
        char buf[256];
        while (fgets(buf, sizeof buf, f)) text += buf;
        fclose(f);
        EXPECT_NE(text.find("contraptions 1\n"), std::string::npos) << text;
        const std::string own = "contraption " + std::to_string(ids[i]) + " 9 ";
        const std::string other = "contraption " + std::to_string(ids[1 - i]) + " 9 ";
        EXPECT_NE(text.find(own), std::string::npos) << text;
        EXPECT_EQ(text.find(other), std::string::npos) << text;
    }
    ClearContraptionRegistry();
}
#endif
