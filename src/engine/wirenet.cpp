#include "wirenet.h"

#include <algorithm>
#include <cstdlib>
#include <set>
#include <sstream>
#include <string>

// A wire run is a polyline of axis-aligned centreline slots; the 1x1 wire owns exactly those slots. The checks below only
// read what they are given, so the game and the tests pass their own occupancy and runs.

namespace {
std::string Trim(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && (s[a] == ' ' || s[a] == '\t' || s[a] == '\r')) ++a;
    while (b > a && (s[b - 1] == ' ' || s[b - 1] == '\t' || s[b - 1] == '\r')) --b;
    return s.substr(a, b - a);
}
std::vector<std::string> Words(const std::string& s) {
    std::vector<std::string> w;
    std::istringstream is(s);
    std::string t;
    while (is >> t) w.push_back(t);
    return w;
}
bool ParseInt(const std::string& s, int& v) {
    if (s.empty()) return false;
    char* e = nullptr;
    const long r = strtol(s.c_str(), &e, 10);
    if (*e != 0) return false;
    v = (int)r;
    return true;
}

int Get(const CInt3& p, int a) { return a == 0 ? p.x : a == 1 ? p.y : p.z; }
void Set(CInt3& p, int a, int v) { (a == 0 ? p.x : a == 1 ? p.y : p.z) = v; }
CInt3 Add(CInt3 p, int a, int d) { Set(p, a, Get(p, a) + d); return p; }

// The axis a segment runs along, -1 when it is zero-length or diagonal.
int AxisOf(const CInt3& a, const CInt3& b) {
    int axis = -1, n = 0;
    for (int i = 0; i < 3; ++i) if (Get(a, i) != Get(b, i)) { axis = i; ++n; }
    return n == 1 ? axis : -1;
}
} // namespace

bool Wire_ValidRun(const WireRun& run, std::string* why) {
    auto fail = [&](const std::string& m) { if (why) *why = m; return false; };
    if (run.points.size() < 2) return fail("a run needs at least 2 points");
    int prevAxis = -1, prevDir = 0;
    for (size_t i = 1; i < run.points.size(); ++i) {
        const int axis = AxisOf(run.points[i - 1], run.points[i]);
        if (axis < 0) return fail("segment " + std::to_string(i) + " is zero-length or diagonal");
        const int dir = Get(run.points[i], axis) > Get(run.points[i - 1], axis) ? 1 : -1;
        if (axis == prevAxis && dir == -prevDir) return fail("segment " + std::to_string(i) + " reverses onto the previous one");
        prevAxis = axis;
        prevDir = dir;
    }
    if (why) *why = "";
    return true;
}

std::vector<CInt3> Wire_Slots(const WireRun& run) {
    std::vector<CInt3> out;
    if (!Wire_ValidRun(run, nullptr)) return out;
    // A 1x1 wire's slots are exactly its centreline slots: every slot from one point to the next.
    for (size_t i = 1; i < run.points.size(); ++i) {
        const CInt3& a = run.points[i - 1];
        const CInt3& b = run.points[i];
        const int axis = AxisOf(a, b);
        const int dir = Get(b, axis) > Get(a, axis) ? 1 : -1;
        const int len = std::abs(Get(b, axis) - Get(a, axis));
        for (int t = 0; t <= len; ++t) out.push_back(Add(a, axis, dir * t));
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

// ---- save text ----

std::string Wire_SaveRuns(const std::vector<WireRun>& runs) {
    std::ostringstream os;
    for (const WireRun& r : runs) {
        os << "wire " << r.id << ' ' << r.points.size();
        for (const CInt3& p : r.points) os << ' ' << p.x << ' ' << p.y << ' ' << p.z;
        os << '\n';
    }
    return os.str();
}

bool Wire_LoadRuns(const std::string& text, std::vector<WireRun>& out, std::string* why) {
    std::vector<WireRun> tmp;
    std::vector<std::string> errors;
    std::istringstream in(text);
    std::string raw;
    int lineNo = 0;
    bool clean = true;
    while (std::getline(in, raw)) {
        ++lineNo;
        const std::string line = Trim(raw);
        if (line.empty() || line[0] == '#') continue;
        // A bad line is reported and skipped: one malformed run must not lose the rest of the save.
        auto fail = [&](const std::string& m) { errors.push_back("line " + std::to_string(lineNo) + ": " + m); clean = false; };
        const std::vector<std::string> w = Words(line);
        if (w.empty()) continue; // whitespace Trim does not strip (e.g. \v): a blank line, skipped like the rest
        WireRun r;
        int n = 0;
        if (w[0] != "wire" || w.size() < 3) { fail("expected 'wire <id> <n> x y z ...'"); continue; }
        if (!ParseInt(w[1], r.id)) { fail("bad id"); continue; }
        if (!ParseInt(w[2], n) || n < 0) { fail("bad point count"); continue; }
        if (w.size() != 3 + (size_t)n * 3) { fail("expected " + std::to_string(n) + " points"); continue; }
        for (int i = 0; i < n; ++i) {
            CInt3 p;
            if (!ParseInt(w[3 + i * 3], p.x) || !ParseInt(w[4 + i * 3], p.y) || !ParseInt(w[5 + i * 3], p.z)) { fail("bad coordinate"); break; }
            r.points.push_back(p);
        }
        std::string v;
        if (!Wire_ValidRun(r, &v)) { fail(v); continue; }
        tmp.push_back(r);
    }
    out = tmp;
    if (why) {
        for (size_t i = 0; i < errors.size(); ++i) { if (i) *why += "\n"; *why += errors[i]; }
    }
    return clean;
}

// ---- placement ----

namespace {
// A wire end meets another end, a port slot or a connector within kWireJoinSlots (1 slot) along at most one axis.
bool EndNear(CInt3 a, CInt3 b) {
    const int dx = std::abs(a.x - b.x);
    const int dy = std::abs(a.y - b.y);
    const int dz = std::abs(a.z - b.z);
    const int n = (dx > 0 ? 1 : 0) + (dy > 0 ? 1 : 0) + (dz > 0 ? 1 : 0);
    return n <= 1 && std::max(dx, std::max(dy, dz)) <= kWireJoinSlots;
}
} // namespace

WirePlaceResult Wire_CheckPlace(const WireRun& run, const ConduitOccupancy& occ, const std::map<int, WireRun>& runs,
                                const std::function<bool(CInt3 cell)>& solidCell, const std::vector<WireConnector>& connectors) {
    (void)runs; // wires of any id join: there is no kind or material to compare
    WirePlaceResult res;
    if (!Wire_ValidRun(run, &res.why)) return res;

    // The two ends: the point and the run id owning it there (0 = free). An end sitting on another run joins it.
    const CInt3 front = run.points.front();
    const CInt3 back = run.points.back();
    int endOwner[2] = { occ.ownerAt(front), occ.ownerAt(back) };
    if (endOwner[0] == run.id) endOwner[0] = 0;
    if (endOwner[1] == run.id) endOwner[1] = 0;
    if (endOwner[0] != 0) res.joinsRuns.push_back(endOwner[0]);
    if (endOwner[1] != 0) res.joinsRuns.push_back(endOwner[1]);

    std::set<CInt3> blocked;
    for (const CInt3& s : Wire_Slots(run)) {
        const int o = occ.ownerAt(s);
        if (o != 0 && o != run.id) {
            // An end already meeting that run may cover its slot; anywhere else along the run is a crossing.
            const bool meets = (s == front && endOwner[0] == o) || (s == back && endOwner[1] == o);
            if (!meets) { blocked.insert(Conduit_CellOf(s)); continue; }
        }
        const CInt3 cell = Conduit_CellOf(s);
        if (solidCell && solidCell(cell)) blocked.insert(cell);
    }

    for (int e = 0; e < 2; ++e) {
        const CInt3 end = e == 0 ? front : back;
        for (size_t i = 0; i < connectors.size(); ++i)
            if (EndNear(end, connectors[i].slot)) { res.portIdx.push_back((int)i); break; } // the first connector, as Wire_ConnectorHits picks
    }

    std::sort(res.joinsRuns.begin(), res.joinsRuns.end());
    res.joinsRuns.erase(std::unique(res.joinsRuns.begin(), res.joinsRuns.end()), res.joinsRuns.end());
    std::sort(res.portIdx.begin(), res.portIdx.end());
    res.portIdx.erase(std::unique(res.portIdx.begin(), res.portIdx.end()), res.portIdx.end());
    res.blocked.assign(blocked.begin(), blocked.end());
    res.ok = res.blocked.empty();
    if (!res.ok) res.why = std::to_string(res.blocked.size()) + " cell(s) blocked";
    return res;
}

// ---- graph ----

std::vector<ConduitPortHit> Wire_ConnectorHits(const std::vector<WireRun>& runs, const std::vector<WireConnector>& connectors) {
    std::vector<ConduitPortHit> out;
    for (const WireConnector& c : connectors) {
        bool hit = false;
        for (const WireRun& r : runs) {
            if (r.points.size() < 2) continue;
            // At most one wire reaches a connector: the first run whose end is near its slot.
            if (!hit && (EndNear(r.points.front(), c.slot) || EndNear(r.points.back(), c.slot))) {
                out.push_back({ c.slot, c.owner, c.port });
                hit = true;
            }
        }
    }
    return out;
}

SignalGraph Wire_Graph(const std::vector<WireRun>& runs, const std::vector<WireConnector>& connectors) {
    return Signal_BuildGraph(runs, Wire_ConnectorHits(runs, connectors));
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

namespace {
WireRun WireRunOf(int id, std::vector<CInt3> pts) {
    WireRun r; r.id = id; r.points = std::move(pts);
    return r;
}
ConduitRun CableRun(int id, int size, std::vector<CInt3> pts) {
    ConduitRun r; r.id = id; r.kind = ConduitKind::Cable; r.material = "copper"; r.size = size; r.points = std::move(pts);
    return r;
}
} // namespace

TEST(Wire, ValidRunAcceptsStraightAndBent) {
    const WireRun w = WireRunOf(4, { {0,0,0}, {8,0,0}, {8,0,8} });
    std::string why = "x";
    EXPECT_TRUE(Wire_ValidRun(w, &why));
    EXPECT_EQ(why, "");
}

TEST(Wire, ValidRunRejectsShortAndReversed) {
    std::string why;
    EXPECT_FALSE(Wire_ValidRun(WireRunOf(1, { {0,0,0} }), &why));
    EXPECT_EQ(why, "a run needs at least 2 points");
    why = "x";
    EXPECT_FALSE(Wire_ValidRun(WireRunOf(1, { {0,0,0}, {4,0,0}, {2,0,0} }), &why));
    EXPECT_EQ(why, "segment 2 reverses onto the previous one");
    why = "x";
    EXPECT_FALSE(Wire_ValidRun(WireRunOf(1, { {0,0,0}, {1,1,0} }), &why));
    EXPECT_EQ(why, "segment 1 is zero-length or diagonal");
}

TEST(Wire, SlotsMatchACableOfTheSamePoints) {
    const WireRun w = WireRunOf(5, { {0,0,0}, {8,0,0}, {8,0,8} });
    const ConduitRun c = CableRun(5, 1, { {0,0,0}, {8,0,0}, {8,0,8} });
    const std::vector<CInt3> slots = Wire_Slots(w);
    EXPECT_EQ(slots.size(), 17u);
    EXPECT_EQ(slots, Conduit_Slots(c));
}

TEST(Wire, CheckPlaceBlocksSolidCell) {
    const std::function<bool(CInt3)> solid = [](CInt3 c) { return c == CInt3{ 1, 0, 0 }; }; // cell x 8..15
    ConduitOccupancy occ;
    const std::map<int, WireRun> runs;
    const std::vector<WireConnector> connectors;

    WirePlaceResult r = Wire_CheckPlace(WireRunOf(1, { {0,0,0}, {4,0,0} }), occ, runs, solid, connectors);
    EXPECT_TRUE(r.ok) << r.why;
    EXPECT_TRUE(r.blocked.empty());

    r = Wire_CheckPlace(WireRunOf(1, { {0,0,0}, {8,0,0} }), occ, runs, solid, connectors);
    EXPECT_FALSE(r.ok);
    EXPECT_EQ(r.blocked, std::vector<CInt3>({ {1,0,0} }));
    EXPECT_EQ(r.why, "1 cell(s) blocked");
}

TEST(Wire, CheckPlaceJoinsAnotherRunAndReportsItsId) {
    ConduitOccupancy occ;
    occ.add(CableRun(5, 1, { {16,0,0}, {16,0,8} }));
    const std::map<int, WireRun> runs;
    const std::function<bool(CInt3)> none = [](CInt3) { return false; };
    const std::vector<WireConnector> connectors;

    const WirePlaceResult r = Wire_CheckPlace(WireRunOf(6, { {8,0,0}, {16,0,0} }), occ, runs, none, connectors);
    EXPECT_TRUE(r.ok) << r.why;
    EXPECT_EQ(r.joinsRuns, std::vector<int>({ 5 }));
}

TEST(Wire, CheckPlaceEndReachesConnector) {
    ConduitOccupancy occ;
    const std::map<int, WireRun> runs;
    const std::function<bool(CInt3)> none = [](CInt3) { return false; };
    const std::vector<WireConnector> both = { { {8,0,0}, 3, 1 }, { {10,0,0}, 4, 0 } };
    const std::vector<WireConnector> far = { { {10,0,0}, 4, 0 } };

    EXPECT_EQ(Wire_CheckPlace(WireRunOf(1, { {0,0,0}, {8,0,0} }), occ, runs, none, both).portIdx, std::vector<int>({ 0 }));
    EXPECT_TRUE(Wire_CheckPlace(WireRunOf(1, { {0,0,0}, {8,0,0} }), occ, runs, none, far).portIdx.empty());
}

TEST(Wire, GraphJoinsTwoRunsThroughAConnector) {
    const std::vector<WireRun> runs = {
        WireRunOf(0, { {0,0,0}, {8,0,0} }),
        WireRunOf(1, { {8,0,0}, {8,0,8} })
    };
    const std::vector<WireConnector> connectors = { { {8,0,0}, 2, 1 } };

    const SignalGraph g = Wire_Graph(runs, connectors);
    ASSERT_EQ(g.portNode.size(), 1u);
    ASSERT_GE(g.portNode[0], 0);
    EXPECT_EQ(g.networks, 1);
    EXPECT_EQ(g.nodes[g.portNode[0]].at, (CInt3{ 8, 0, 0 }));
    EXPECT_EQ(g.nodes[g.portNode[0]].owner, 2);
    EXPECT_EQ(g.nodes[g.portNode[0]].port, 1);
}

TEST(Wire, SaveThenLoadRoundTrips) {
    const std::vector<WireRun> runs = {
        WireRunOf(0, { {0,0,0}, {8,0,0}, {8,0,8} }),
        WireRunOf(3, { {16,4,0}, {16,4,12} })
    };
    EXPECT_EQ(Wire_SaveRuns(runs), "wire 0 3 0 0 0 8 0 0 8 0 8\nwire 3 2 16 4 0 16 4 12\n");

    std::vector<WireRun> out;
    std::string why;
    ASSERT_TRUE(Wire_LoadRuns(Wire_SaveRuns(runs), out, &why)) << why;
    EXPECT_TRUE(why.empty()) << why;
    ASSERT_EQ(out.size(), runs.size());
    for (size_t i = 0; i < runs.size(); ++i) {
        EXPECT_EQ(out[i].id, runs[i].id);
        ASSERT_EQ(out[i].points.size(), runs[i].points.size());
        for (size_t k = 0; k < runs[i].points.size(); ++k) EXPECT_EQ(out[i].points[k], runs[i].points[k]);
    }
}

TEST(Wire, LoadSkipsBadLineAndReportsIt) {
    std::vector<WireRun> out;
    std::string why;
    EXPECT_FALSE(Wire_LoadRuns("wire 9 2 0 0 0 4 0 0\nwire 1 2 0 0 0 1 1 0\nnonsense\n", out, &why));
    ASSERT_EQ(out.size(), 1u);
    EXPECT_EQ(out[0].id, 9);
    EXPECT_NE(why.find("line 2: segment 1 is zero-length or diagonal"), std::string::npos) << why;
    EXPECT_NE(why.find("line 3: expected"), std::string::npos) << why;
}

TEST(Wire, LoadSkipsWhitespaceOnlyLine) {
    // '\v' is whitespace to Words (istringstream >>) but Trim does not strip it: the line survives empty-check,
    // Words returns no tokens, and the parser must skip it like a blank line instead of reading w[0] out of bounds.
    std::vector<WireRun> out;
    std::string why;
    EXPECT_TRUE(Wire_LoadRuns("\v\nwire 1 2 0 0 0 1 0 0\n\v", out, &why)) << why;
    EXPECT_TRUE(why.empty()) << why;
    ASSERT_EQ(out.size(), 1u);
    EXPECT_EQ(out[0].id, 1);
}
#endif // RAYLIBGAME_UNIT_TESTS
