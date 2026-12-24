#include "tubesim.h"
#include "beltsim.h" // kBeltSub (1/64-cell units per conduit slot)

#include <algorithm>
#include <cstdlib>
#include <queue>

namespace {
const int64_t kInf = ((int64_t)1 << 60);
constexpr int kAnyItem = -1; // (#1695) routing with the filters aside, for a packet they would strand

bool Passable(const std::vector<TubeLine>& lines, int node, int item) {
    return node >= 0 && node < (int)lines.size() && (item == kAnyItem || Tube_FilterAccepts(lines[node].filter, item));
}

// From the end of `start` to the end of each line: a line entered at out.pos is only travelled from there.
std::vector<int64_t> Distances(const std::vector<TubeLine>& lines, int start, int item) {
    const int n = (int)lines.size();
    std::vector<int64_t> dist(n, kInf);
    if (start < 0 || start >= n) return dist;
    dist[start] = 0;
    // (#3814) A heap, not a scan of every line: a client replays these searches (out.pos <= length, so no step is negative).
    typedef std::pair<int64_t, int> At;
    std::priority_queue<At, std::vector<At>, std::greater<At>> open;
    open.push({ 0, start });
    while (!open.empty()) {
        const auto [d, i] = open.top();
        open.pop();
        if (d > dist[i]) continue;
        for (const TubeOut& out : lines[i].outs) {
            const int next = out.line;
            if (!Passable(lines, next, item)) continue;
            const int64_t alt = d + lines[next].length - out.pos;
            if (alt < dist[next]) { dist[next] = alt; open.push({ alt, next }); }
        }
    }
    return dist;
}

int64_t DistanceToSink(const std::vector<TubeLine>& lines, int node, int dest, int item) {
    const std::vector<int64_t> dist = Distances(lines, node, item);
    int64_t best = kInf;
    for (int i = 0; i < (int)lines.size(); ++i) {
        if (Passable(lines, i, item) && lines[i].end == TubeEnd::Sink && lines[i].sink == dest && dist[i] < best) {
            best = dist[i];
        }
    }
    return best;
}

// Backed up to its entrance (a moving line's entrance is only busy, which must not send packets the long way).
bool BackedUp(const TubeLine& line) {
    return !line.packets.empty() && line.tailPos < kTubeGap && line.packets.front().gap <= 0;
}

template <typename RR>
int ChooseTied(const std::vector<int>& tied, RR& rr) {
    if (tied.empty()) return -1;
    const int index = tied[rr % (int)tied.size()];
    ++rr;
    return index;
}
} // namespace

bool Tube_FilterAccepts(const std::vector<int>& filter, int item) {
    if (filter.empty()) return true;
    return std::find(filter.begin(), filter.end(), item) != filter.end();
}

namespace {
// The way out of `from` for `item` along lines whose filters take it, or -1.
int ChooseWay(std::vector<TubeLine>& lines, int from, int item, int dest) {
    if (from < 0 || from >= (int)lines.size()) return -1;
    if (lines[from].outs.empty()) return -1;
    if (dest < 0) { // no destination: the first way whose filter takes it
        for (int k = 0; k < (int)lines[from].outs.size(); ++k)
            if (Passable(lines, lines[from].outs[k].line, item)) return k;
        return -1;
    }

    std::vector<int64_t> costs(lines[from].outs.size(), kInf);
    int64_t minCost = kInf;
    for (int k = 0; k < (int)lines[from].outs.size(); ++k) {
        const TubeOut& candidate = lines[from].outs[k];
        int64_t cost = kInf;
        if (candidate.sink == dest) {
            cost = 0;
        } else if (candidate.line >= 0 && candidate.line < (int)lines.size() && Passable(lines, candidate.line, item)) {
            const int64_t lineDist = DistanceToSink(lines, candidate.line, dest, item);
            if (lineDist < kInf) cost = lines[candidate.line].length - candidate.pos + lineDist;
        }
        costs[k] = cost;
        if (cost < minCost) minCost = cost;
    }
    std::vector<int> tied;
    if (minCost < kInf) for (int k = 0; k < (int)costs.size(); ++k) if (costs[k] == minCost) tied.push_back(k);
    return ChooseTied(tied, lines[from].rr);
}
} // namespace

// (#1695) Filters steer what is sent; a packet already in the tubes is never stopped by one: with no way that takes it, it
// goes on as if there were none.
int Tube_ChooseOut(std::vector<TubeLine>& lines, int from, int item, int dest) {
    const int way = ChooseWay(lines, from, item, dest);
    return way >= 0 ? way : ChooseWay(lines, from, kAnyItem, dest);
}

int Tube_ChooseDest(std::vector<TubeLine>& lines, int from, int item, int& srcRR,
                    const std::function<bool(int dest, int item)>& canAccept, bool skipFull) {
    if (from < 0 || from >= (int)lines.size()) return -1;
    const std::vector<int64_t> dist = Distances(lines, from, item);
    std::vector<int> tied; // the nearest destinations that take it
    int64_t nearest = kInf;
    for (int i = 0; i < (int)lines.size(); ++i) {
        const TubeLine& line = lines[i];
        const bool full = skipFull && BackedUp(line);
        if (line.end != TubeEnd::Sink || line.sink < 0 || !Passable(lines, i, item) || full || dist[i] >= kInf ||
            dist[i] > nearest || !canAccept(line.sink, item)) continue;
        if (dist[i] < nearest) tied.clear();
        nearest = dist[i];
        tied.push_back(i);
    }
    return ChooseTied(tied, srcRR);
}

bool Tube_Reaches(const std::vector<TubeLine>& lines, int from, int item, int dest) {
    return DistanceToSink(lines, from, dest, item) < kInf;
}

int Tube_Redirect(std::vector<TubeLine>& lines, int from, int item, int dest) {
    const auto all = [](int, int) { return true; };
    int cursor = 0;
    int to = Tube_ChooseDest(lines, from, item, cursor, all, false);
    if (to < 0) {
        if (dest >= 0 && Tube_Reaches(lines, from, kAnyItem, dest)) return dest;
        to = Tube_ChooseDest(lines, from, kAnyItem, cursor, all, false);
    }
    return to >= 0 ? lines[to].sink : -1;
}

uint32_t Tube_Checksum(const TubeLine& line) {
    uint32_t h = 2166136261u;
    auto mix = [&](uint64_t v) {
        for (int b = 0; b < 8; ++b) { h ^= (uint32_t)(v & 0xff); h *= 16777619u; v >>= 8; }
    };
    mix((uint64_t)(int64_t)line.id);
    mix((uint64_t)(int64_t)line.length);
    mix((uint64_t)(int64_t)line.speed);
    mix((uint64_t)(int)line.end);
    mix((uint64_t)(int64_t)line.sink);
    mix(line.packets.size());
    for (const TubePacket& it : line.packets) {
        mix((uint64_t)(int64_t)it.item);
        mix((uint64_t)it.gap);
        mix((uint64_t)(int64_t)it.dest);
    }
    mix((uint64_t)(int64_t)line.rr);
    mix((uint64_t)(int64_t)line.wait);
    return h;
}

uint32_t Tube_PlotChecksum(const std::vector<TubeLine>& lines) {
    uint32_t h = 2166136261u;
    for (const TubeLine& l : lines) {
        uint32_t v = Tube_Checksum(l);
        for (int b = 0; b < 4; ++b) { h ^= v & 0xff; h *= 16777619u; v >>= 8; }
    }
    return h;
}

TubeLine Tube_MakeLine(const ConduitRun& run, int speed) {
    TubeLine l;
    l.id = run.id;
    l.length = (int)(Conduit_Length(run) * kBeltSub); // the run's slots, in 1/64-cell units
    l.speed = speed;
    return l; // end defaults to None: a caller sets the end it wants
}

namespace {
// Where a packet at pos would go (the index of the first packet behind it), or -1 when a packet is closer than kTubeGap.
// *ahead: the position of the packet ahead of it (the line's length when it would be the front). Behind the tail (the
// loader at 0, the usual case) it's O(1): the tail is the last and lowest position.
int InsertIndex(const TubeLine& line, int64_t pos, int64_t* ahead) {
    if (pos < 0 || pos > line.length) return -1;
    *ahead = line.length;
    if (line.packets.empty()) return 0;
    if (pos <= line.tailPos) {
        if (pos > line.tailPos - kTubeGap) return -1;
        *ahead = line.tailPos;
        return (int)line.packets.size();
    }
    int64_t at = line.length;
    for (size_t k = 0; k < line.packets.size(); ++k) {
        at -= line.packets[k].gap;
        if (std::llabs(at - pos) < kTubeGap) return -1;
        if (at < pos) return (int)k;
        *ahead = at;
    }
    return (int)line.packets.size();
}

// (#5789) The front packet of junction `from` is held: take the nearest destination that accepts it now along a way other
// than `blocked` whose entrance has room (ties take turns). True when it left, with its new destination.
bool Reroute(std::vector<TubeLine>& lines, int from, int blocked, const TubeSinkFn& canAccept) {
    TubePacket p = lines[from].packets.front();
    std::vector<int> ways, dests; // the tied (out, destination) pairs
    int64_t nearest = kInf;
    for (int k = 0; k < (int)lines[from].outs.size(); ++k) {
        const TubeOut& out = lines[from].outs[k];
        if (k == blocked || out.line == from || !Passable(lines, out.line, p.item) || !Tube_HasRoom(lines[out.line], out.pos))
            continue;
        const std::vector<int64_t> dist = Distances(lines, out.line, p.item);
        for (int i = 0; i < (int)lines.size(); ++i) {
            const TubeLine& to = lines[i];
            if (to.end != TubeEnd::Sink || to.sink < 0 || !Passable(lines, i, p.item) || BackedUp(to) || dist[i] >= kInf)
                continue;
            const int64_t cost = lines[out.line].length - out.pos + dist[i];
            if (cost > nearest || (canAccept && !canAccept(to.sink, p.item))) continue;
            if (cost < nearest) { ways.clear(); dests.clear(); }
            nearest = cost;
            ways.push_back(k);
            dests.push_back(to.sink);
        }
    }
    if (ways.empty()) return false;
    const int t = lines[from].rr++ % (int)ways.size();
    const TubeOut& out = lines[from].outs[ways[t]];
    p.dest = dests[t];
    return Tube_TryInsert(lines[out.line], p, out.pos);
}
} // namespace

bool Tube_TryInsert(TubeLine& line, const TubePacket& p, int64_t pos) {
    int64_t ahead = 0;
    const int k = InsertIndex(line, pos, &ahead);
    if (k < 0) return false;
    // The gap of the new packet (to the packet ahead, or to the end) and of the packet behind it (now to the new one).
    TubePacket b = p;
    b.gap = ahead - pos;
    if (k < (int)line.packets.size()) line.packets[k].gap -= b.gap;
    else line.tailPos = pos;
    line.packets.insert(line.packets.begin() + k, b);
    line.asleep = false;
    return true;
}

bool Tube_HasRoom(const TubeLine& line, int64_t pos) { int64_t a; return InsertIndex(line, pos, &a) >= 0; }

void Tube_Wake(TubeLine& line) { line.asleep = false; }

namespace {
// One tick of movement; true when any packet moved.
bool MovePackets(TubeLine& L) {
    const size_t n = L.packets.size();
    const int64_t speed = std::max(0, L.speed);
    int64_t d = std::min(speed, L.packets[0].gap);
    L.packets[0].gap -= d;
    bool moved = d > 0;
    size_t i = 1;
    for (; i < n && d < speed; ++i) {
        const int64_t nd = std::min(speed, L.packets[i].gap - kTubeGap + d);
        L.packets[i].gap += d - nd;
        d = nd;
        if (nd > 0) moved = true;
    }
    const int64_t lastMove = i < n ? speed : d; // the walk stopped at full speed: everything behind moved the full speed
    if (lastMove > 0) moved = true;
    L.tailPos += lastMove;
    return moved;
}
} // namespace

void Tube_Step(std::vector<TubeLine>& lines, const TubeSinkFn& sink, const TubeSinkFn& canAccept) {
    std::vector<char> changed(lines.size(), 0);
    for (size_t i = 0; i < lines.size(); ++i) {
        TubeLine& L = lines[i];
        if (L.asleep) continue;
        if (L.packets.empty()) { L.asleep = true; continue; }
        bool moved = false;
        bool held = false; // (#5789) the front packet is waiting to choose again

        // The front packet leaves first when it is at the end, so the packets behind it can close up this same tick.
        bool left = false;
        if (L.packets.front().gap <= 0) {
            if (L.end == TubeEnd::Sink && sink) {
                left = sink(L.sink, L.packets.front().item);
            } else if (L.end == TubeEnd::Out) {
                const int rr = L.rr;
                const int c = Tube_ChooseOut(lines, (int)i, L.packets.front().item, L.packets.front().dest);
                if (c >= 0 && c < (int)L.outs.size() && L.outs[c].line >= 0 && (size_t)L.outs[c].line < lines.size() &&
                    (size_t)L.outs[c].line != i) {
                    // The target's own packets have the right of way.
                    left = Tube_TryInsert(lines[L.outs[c].line], L.packets.front(), L.outs[c].pos);
                    if (left) changed[L.outs[c].line] = 1;
                }
                // A packet that stays takes no turn: retries aren't saved, so counting them would diverge after a load.
                if (!left) L.rr = rr;
                if (!left && L.outs.size() > 1 && L.packets.front().dest >= 0) {
                    held = true;
                    if (++L.wait > kTubeRechooseTicks) {
                        L.wait = 1; // none accepts it: look again after as long
                        left = Reroute(lines, (int)i, c, canAccept);
                        if (left) for (const TubeOut& out : L.outs) if (out.line >= 0 && (size_t)out.line < lines.size()) changed[out.line] = 1;
                    }
                }
            }
            if (left) {
                L.packets.pop_front(); // the next packet's gap to it becomes its gap to the end (the front was at the end)
                L.packed = false;
                moved = true;
            }
        }

        if (left || !held) L.wait = 0;
        if (!L.packets.empty() && MovePackets(L)) moved = true;
        if (moved) changed[i] = 1;
        else L.asleep = !held; // a held junction stays awake to count
    }
    // A line that changed may have made room for the lines merging into it.
    for (size_t i = 0; i < lines.size(); ++i) {
        TubeLine& L = lines[i];
        if (L.asleep && L.end == TubeEnd::Out) {
            for (const TubeOut& out : L.outs) {
                if (out.line >= 0 && (size_t)out.line < lines.size() && changed[out.line]) {
                    L.asleep = false;
                    break;
                }
            }
        }
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#include "beltsim.h" // kBeltGap, for the kTubeGap == kBeltGap assert

TEST(TubeSim, TypesDefault) {
    TubePacket p;
    EXPECT_EQ(p.item, 0);
    EXPECT_EQ(p.gap, 0);
    EXPECT_EQ(p.dest, -1);
    TubeLine l;
    EXPECT_EQ(l.id, 0);
    EXPECT_TRUE(l.end == TubeEnd::None);
    EXPECT_FALSE(l.asleep);
    EXPECT_EQ(l.rr, 0);
    EXPECT_EQ(kTubeGap, kBeltGap);
}

TEST(TubeSim, MakeLineLengthAndSpeed) {
    ConduitRun run;
    run.id = 5;
    run.points = { CInt3{0, 0, 0}, CInt3{4, 0, 0} };
    const TubeLine l = Tube_MakeLine(run, 3);
    EXPECT_EQ(l.id, 5);
    EXPECT_EQ(l.length, 32);
    EXPECT_EQ(l.speed, 3);
    EXPECT_TRUE(l.end == TubeEnd::None);
}

TEST(TubeSim, TryInsertSpacingAndBounds) {
    TubeLine line;
    line.length = 64;
    // Insert first packet at 0
    EXPECT_TRUE(Tube_TryInsert(line, { 1, 0, -1 }, 0));
    EXPECT_EQ(line.packets.size(), 1u);
    EXPECT_EQ(line.packets[0].gap, 64);
    EXPECT_EQ(line.tailPos, 0);
    // Insert second packet at 16
    EXPECT_TRUE(Tube_TryInsert(line, { 2, 0, 5 }, 16));
    EXPECT_EQ(line.packets.size(), 2u);
    EXPECT_EQ(line.packets[0].item, 2);
    EXPECT_EQ(line.packets[0].gap, 48);
    EXPECT_EQ(line.packets[0].dest, 5);
    EXPECT_EQ(line.packets[1].item, 1);
    EXPECT_EQ(line.packets[1].gap, 16);
    EXPECT_EQ(line.packets[1].dest, -1);
    EXPECT_EQ(line.tailPos, 0);
    // Insert at 8: too close to packet at 16
    EXPECT_FALSE(Tube_TryInsert(line, { 3, 0, -1 }, 8));
    // Insert beyond length
    EXPECT_FALSE(Tube_TryInsert(line, { 3, 0, -1 }, 65));
}

TEST(TubeSim, StepMovesPacketsAndSinksAtEnd) {
    // Single packet moves by speed
    {
        std::vector<TubeLine> lines(1);
        lines[0].length = 32;
        lines[0].speed = 8;
        lines[0].end = TubeEnd::None;
        lines[0].packets.push_back({ 4, 24, -1 });
        lines[0].tailPos = 8; // length - gap = 32 - 24 = 8
        Tube_Step(lines, nullptr);
        EXPECT_EQ(lines[0].packets.size(), 1u);
        EXPECT_EQ(lines[0].packets[0].gap, 16);
    }
    // Sink takes the front packet when it returns true
    {
        std::vector<TubeLine> lines(1);
        lines[0].length = 32;
        lines[0].end = TubeEnd::Sink;
        lines[0].sink = 9;
        lines[0].packets.push_back({ 4, 0, -1 });
        lines[0].tailPos = 32;
        bool called = false;
        Tube_Step(lines, [&](int sink, int item) { called = true; EXPECT_EQ(sink, 9); EXPECT_EQ(item, 4); return true; });
        EXPECT_TRUE(called);
        EXPECT_EQ(lines[0].packets.size(), 0u);
    }
    // Sink refuses: packet stays
    {
        std::vector<TubeLine> lines(1);
        lines[0].length = 32;
        lines[0].end = TubeEnd::Sink;
        lines[0].sink = 9;
        lines[0].packets.push_back({ 4, 0, -1 });
        lines[0].tailPos = 32;
        Tube_Step(lines, [](int, int) { return false; });
        EXPECT_EQ(lines[0].packets.size(), 1u);
        EXPECT_EQ(lines[0].packets[0].item, 4);
    }
}

TEST(TubeSim, StepRoutesThroughJunctionByShortestPath) {
    std::vector<TubeLine> lines(4);
    lines[0].length = 40;
    lines[0].end = TubeEnd::Out;
    lines[0].outs = { { 1, -1, 0 }, { 2, -1, 0 } };
    lines[0].packets.push_back({ 7, 0, 9 });
    lines[0].tailPos = 40;

    lines[1].length = 500;
    lines[1].end = TubeEnd::Sink;
    lines[1].sink = 9;

    lines[2].length = 20;
    lines[2].end = TubeEnd::Out;
    lines[2].outs = { { 3, -1, 0 } };

    lines[3].length = 20;
    lines[3].end = TubeEnd::Sink;
    lines[3].sink = 9;

    Tube_Step(lines, [](int, int) { return true; });

    EXPECT_EQ(lines[0].packets.size(), 0u);
    EXPECT_EQ(lines[2].packets.size(), 1u);
    EXPECT_EQ(lines[2].packets.front().item, 7);
    EXPECT_EQ(lines[2].packets.front().dest, 9);
    EXPECT_EQ(lines[2].packets.front().gap, 20);
    EXPECT_EQ(lines[1].packets.size(), 0u);
    EXPECT_EQ(lines[3].packets.size(), 0u);
}

TEST(TubeSim, StepWaitsWhenNextLineFull) {
    std::vector<TubeLine> lines(2);
    lines[0].length = 32;
    lines[0].end = TubeEnd::Out;
    lines[0].outs = { { 1, -1, 0 } };
    lines[0].packets.push_back({ 7, 0, -1 });
    lines[0].tailPos = 32;

    // line1 is full: tailPos 0, packet gap 32; inserting at pos 0 fails because 0 > tailPos - kTubeGap (0 > -16)
    lines[1].length = 32;
    lines[1].end = TubeEnd::Sink;
    lines[1].sink = 9;
    lines[1].packets.push_back({ 2, 32, -1 });
    lines[1].tailPos = 0;

    Tube_Step(lines, [](int, int) { return true; });

    // Both lines unchanged: line0's packet couldn't leave (blocked), line1's packet couldn't move (speed 0)
    EXPECT_EQ(lines[0].packets.size(), 1u);
    EXPECT_EQ(lines[0].packets[0].item, 7);
    EXPECT_EQ(lines[0].packets[0].gap, 0);
    EXPECT_EQ(lines[1].packets.size(), 1u);
    EXPECT_EQ(lines[1].packets[0].item, 2);
    EXPECT_EQ(lines[1].packets[0].gap, 32);
}

TEST(TubeSim, PlotChecksumDeterministic) {
    auto makeLines = []() {
        std::vector<TubeLine> lines(2);
        lines[0].id = 1;
        lines[0].length = 64;
        lines[0].speed = 4;
        lines[0].end = TubeEnd::Sink;
        lines[0].sink = 7;
        lines[0].rr = 2;
        lines[0].packets.push_back({ 1, 16, -1 });
        lines[1].id = 2;
        lines[1].length = 32;
        lines[1].speed = 2;
        lines[1].rr = 3;
        lines[1].packets.push_back({ 5, 32, 8 });
        return lines;
    };

    const uint32_t h1 = Tube_PlotChecksum(makeLines());
    const uint32_t h2 = Tube_PlotChecksum(makeLines());
    EXPECT_EQ(h1, h2);

    auto modified = makeLines();
    modified[0].rr = 5;
    EXPECT_NE(Tube_PlotChecksum(modified), h1);

    modified = makeLines();
    modified[1].packets[0].dest = -1;
    EXPECT_NE(Tube_PlotChecksum(modified), h1);

    EXPECT_EQ(Tube_PlotChecksum({}), 2166136261u);
}

TEST(TubeSim, APacketWithoutADestinationTakesTheFirstOpenWay) {
    std::vector<TubeLine> lines(3);
    lines[0].outs = { { 1, -1, 0 }, { 2, -1, 0 } };
    lines[1].filter = { 8 };
    EXPECT_EQ(Tube_ChooseOut(lines, 0, 7, -1), 1);
    lines[2].filter = { 8 };
    EXPECT_EQ(Tube_ChooseOut(lines, 0, 7, -1), 0) << "(#1695) none takes it: it passes, never stranded";
}

TEST(TubeSim, FilterAcceptsEmptyAndListed) {
    EXPECT_TRUE(Tube_FilterAccepts({}, 7));
    EXPECT_TRUE(Tube_FilterAccepts({ 3, 7 }, 7));
    EXPECT_FALSE(Tube_FilterAccepts({ 3, 7 }, 4));
}

TEST(TubeSim, ChooseOutTakesTheShortestPath) {
    std::vector<TubeLine> lines(3);
    lines[0].outs = { { 2, -1, 0 }, { 1, -1, 0 } }; // index 0 costs 110 (10 + 100), index 1 costs 100
    lines[1].length = 100;
    lines[1].end = TubeEnd::Sink;
    lines[1].sink = 9;
    lines[2].length = 10;
    lines[2].end = TubeEnd::Out;
    lines[2].outs = { { 1, -1, 0 } };

    EXPECT_EQ(Tube_ChooseOut(lines, 0, 7, 9), 1);
    EXPECT_EQ(lines[0].rr, 1);
}

TEST(TubeSim, ChooseOutRotatesRoundRobinOnTies) {
    std::vector<TubeLine> lines(3);
    lines[0].outs = { { 1, -1, 0 }, { 2, -1, 0 } };
    lines[1].length = 50;
    lines[1].end = TubeEnd::Sink;
    lines[1].sink = 9;
    lines[2].length = 50;
    lines[2].end = TubeEnd::Sink;
    lines[2].sink = 9;

    EXPECT_EQ(Tube_ChooseOut(lines, 0, 7, 9), 0);
    EXPECT_EQ(Tube_ChooseOut(lines, 0, 7, 9), 1);
    EXPECT_EQ(Tube_ChooseOut(lines, 0, 7, 9), 0);
    EXPECT_EQ(lines[0].rr, 3);

    lines[2].filter = { 8 };
    EXPECT_EQ(Tube_ChooseOut(lines, 0, 7, 9), 0);
    EXPECT_EQ(lines[0].rr, 4);
}

TEST(TubeSim, ChooseOutExcludesMoreExpensiveCandidate) {
    std::vector<TubeLine> lines(4);
    lines[0].outs = { { 1, -1, 0 }, { 2, -1, 0 }, { 3, -1, 0 } };
    lines[1].length = 500; lines[1].end = TubeEnd::Sink; lines[1].sink = 9; // candidate 0: cost 500
    lines[2].length = 100; lines[2].end = TubeEnd::Sink; lines[2].sink = 9; // candidate 1: cost 100
    lines[3].length = 500; lines[3].end = TubeEnd::Out; lines[3].outs = { { 2, -1, 0 } }; // candidate 2: 500 + 100 = 600
    EXPECT_EQ(Tube_ChooseOut(lines, 0, 7, 9), 1); // the only minimum; buggy code returns 0 (tied = [0,1,2], rr = 0)
    EXPECT_EQ(Tube_ChooseOut(lines, 0, 7, 9), 1); // rr = 1, still a singleton tie
    EXPECT_EQ(lines[0].rr, 2);
}

TEST(TubeSim, ChooseOutEqualMinimaRotateRoundRobin) {
    std::vector<TubeLine> lines(4);
    lines[0].outs = { { 1, -1, 0 }, { 2, -1, 0 } }; // both cost 100; rr starts at 1
    lines[0].rr = 1;
    lines[1].length = 100; lines[1].end = TubeEnd::Sink; lines[1].sink = 9;
    lines[2].length = 10; lines[2].end = TubeEnd::Out; lines[2].outs = { { 3, -1, 0 } };
    lines[3].length = 90; lines[3].end = TubeEnd::Sink; lines[3].sink = 9;
    EXPECT_EQ(Tube_ChooseOut(lines, 0, 7, 9), 1); // tied = [0,1], rr = 1 -> tied[1]
    EXPECT_EQ(Tube_ChooseOut(lines, 0, 7, 9), 0); // rr = 2 -> tied[0]
    EXPECT_EQ(Tube_ChooseOut(lines, 0, 7, 9), 1); // rr = 3 -> tied[1]
    EXPECT_EQ(lines[0].rr, 4);
}

TEST(TubeSim, ABlockedJunctionKeepsItsTurnAcrossASave) {
    std::vector<TubeLine> lines(3);
    lines[0].length = 32;
    lines[0].speed = 8;
    lines[0].end = TubeEnd::Out;
    lines[0].outs = { { 1, -1, 0 }, { 2, -1, 0 } };
    lines[0].packets.push_back({ 7, 0, 9 });
    lines[0].tailPos = 32;
    for (int i = 1; i < 3; ++i) { // equal ways to the same sink, both blocked at their entrance
        lines[i].length = 32;
        lines[i].speed = 8;
        lines[i].end = TubeEnd::Sink;
        lines[i].sink = 9;
        lines[i].packets.push_back({ 2, 32, 9 });
    }
    const auto refuse = [](int, int) { return false; };
    lines[1].speed = lines[2].speed = 0;
    for (int t = 0; t < 3; ++t) { Tube_Wake(lines[0]); Tube_Step(lines, refuse); }
    EXPECT_EQ(lines[0].rr, 0);

    std::vector<TubeLine> loaded = lines; // a load: the same packets and cursors, every line awake
    for (TubeLine& l : loaded) l.asleep = false;
    for (std::vector<TubeLine>* v : { &lines, &loaded }) {
        for (int i = 1; i < 3; ++i) { (*v)[i].speed = 8; Tube_Wake((*v)[i]); }
        for (int t = 0; t < 8; ++t) Tube_Step(*v, refuse);
    }
    EXPECT_EQ(lines[0].packets.size(), 0u);
    EXPECT_EQ(lines[0].rr, 1);
    EXPECT_EQ(Tube_PlotChecksum(lines), Tube_PlotChecksum(loaded));
}

namespace {
// A junction (line 0) with its packet bound for sink 9 (line 1, backed up and refusing); line 2 ends at sink 8.
std::vector<TubeLine> HeldJunction() {
    std::vector<TubeLine> lines(3);
    for (TubeLine& l : lines) { l.length = 32; l.speed = 8; }
    lines[0].end = TubeEnd::Out;
    lines[0].outs = { { 1, -1, 0 }, { 2, -1, 0 } };
    lines[0].packets.push_back({ 7, 0, 9 });
    lines[0].tailPos = 32;
    lines[1].end = TubeEnd::Sink;
    lines[1].sink = 9;
    lines[1].packets.push_back({ 2, 0, 9 });
    lines[1].packets.push_back({ 2, 16, 9 });
    lines[1].packets.push_back({ 2, 16, 9 });
    lines[2].end = TubeEnd::Sink;
    lines[2].sink = 8;
    return lines;
}
} // namespace

TEST(TubeSim, AHeldPacketChoosesAnotherDestinationAfterTheWait) {
    std::vector<TubeLine> lines = HeldJunction();
    const auto refuse = [](int, int) { return false; };
    const auto only8 = [](int sink, int) { return sink == 8; };
    for (int t = 0; t < kTubeRechooseTicks; ++t) Tube_Step(lines, refuse, only8);
    ASSERT_EQ(lines[0].packets.size(), 1u);
    EXPECT_EQ(lines[0].wait, kTubeRechooseTicks);
    EXPECT_FALSE(lines[0].asleep);
    Tube_Step(lines, refuse, only8);
    EXPECT_TRUE(lines[0].packets.empty());
    EXPECT_EQ(lines[0].wait, 0);
    ASSERT_EQ(lines[2].packets.size(), 1u);
    EXPECT_EQ(lines[2].packets.front().dest, 8);
}

TEST(TubeSim, AHeldPacketKeepsWaitingWithoutAnAcceptingBranch) {
    std::vector<TubeLine> lines = HeldJunction();
    const auto refuse = [](int, int) { return false; };
    for (int t = 0; t < 5 * kTubeRechooseTicks; ++t) Tube_Step(lines, refuse, refuse);
    ASSERT_EQ(lines[0].packets.size(), 1u);
    EXPECT_EQ(lines[0].packets.front().dest, 9);
    EXPECT_EQ(lines[0].rr, 0);
    EXPECT_GT(lines[0].wait, 0);
    EXPECT_TRUE(lines[2].packets.empty());
}

TEST(TubeSim, AHeldPacketsWaitContinuesAcrossASave) {
    std::vector<TubeLine> lines = HeldJunction();
    const auto refuse = [](int, int) { return false; };
    const auto only8 = [](int sink, int) { return sink == 8; };
    for (int t = 0; t < kTubeRechooseTicks / 2; ++t) Tube_Step(lines, refuse, only8);
    std::vector<TubeLine> loaded = lines; // a load: the saved state, every line awake
    for (TubeLine& l : loaded) l.asleep = false;
    for (int t = 0; t < kTubeRechooseTicks; ++t) {
        Tube_Step(lines, refuse, only8);
        Tube_Step(loaded, refuse, only8);
        ASSERT_EQ(Tube_PlotChecksum(lines), Tube_PlotChecksum(loaded)) << t;
    }
    EXPECT_TRUE(lines[0].packets.empty());
}

TEST(TubeSim, AMergeCountsOnlyTheRestOfTheLineEntered) {
    std::vector<TubeLine> lines(4);
    lines[0].outs = { { 1, -1, 0 }, { 2, -1, 0 } };
    lines[1].length = 100; lines[1].end = TubeEnd::Sink; lines[1].sink = 8;
    lines[2].length = 10; lines[2].end = TubeEnd::Out; lines[2].outs = { { 3, -1, 90 } }; // 10 + 10 to the sink
    lines[3].length = 100; lines[3].end = TubeEnd::Sink; lines[3].sink = 9;
    int rr = 0;
    EXPECT_EQ(Tube_ChooseDest(lines, 0, 7, rr, [](int, int) { return true; }), 3);
    lines[1].sink = 9;
    EXPECT_EQ(Tube_ChooseOut(lines, 0, 7, 9), 1);
    lines[0].outs = { { 1, -1, 0 }, { 3, -1, 90 } }; // merging straight from the junction
    EXPECT_EQ(Tube_ChooseOut(lines, 0, 7, 9), 1);
}

TEST(TubeSim, ChooseDestSkipsAFullDestination) {
    std::vector<TubeLine> lines(3);
    lines[0].outs = { { 1, -1, 0 }, { 2, -1, 0 } };
    lines[1].end = TubeEnd::Sink;
    lines[1].sink = 9;
    lines[1].packets.push_back({ 2, 0, -1 });
    lines[1].tailPos = 0;
    lines[2].end = TubeEnd::Sink;
    lines[2].sink = 8;

    const auto accepts8And9 = [](int dest, int) { return dest == 8 || dest == 9; };
    EXPECT_EQ(Tube_ChooseDest(lines, 0, 7, lines[0].rr, accepts8And9), 2);

    int srcRR = 5;
    const auto rejects8 = [](int dest, int) { return dest == 9; };
    EXPECT_EQ(Tube_ChooseDest(lines, 0, 7, srcRR, rejects8), -1);
    EXPECT_EQ(srcRR, 5);
}

TEST(TubeSim, ChooseDestTakesTheNearestAndRotatesTies) {
    std::vector<TubeLine> lines(3);
    lines[0].outs = { { 1, -1, 0 }, { 2, -1, 0 } };
    lines[1].length = 100; lines[1].end = TubeEnd::Sink; lines[1].sink = 9;
    lines[2].length = 50;  lines[2].end = TubeEnd::Sink; lines[2].sink = 8;
    const auto any = [](int, int) { return true; };
    int rr = 0;
    EXPECT_EQ(Tube_ChooseDest(lines, 0, 7, rr, any), 2);
    EXPECT_EQ(Tube_ChooseDest(lines, 0, 7, rr, any), 2);
    lines[1].length = 50;
    EXPECT_EQ(Tube_ChooseDest(lines, 0, 7, rr, any), 1); // rr = 2 -> tied[0]
    EXPECT_EQ(Tube_ChooseDest(lines, 0, 7, rr, any), 2);
}

TEST(TubeSim, ChecksumCoversItemGapAndDest) {
    TubeLine l;
    l.id = 3;
    l.length = 64;
    l.speed = 4;
    l.end = TubeEnd::Sink;
    l.sink = 7;
    l.rr = 2;
    l.packets.push_back({ 1, 16, -1 });
    l.packets.push_back({ 2, 32, 5 });

    const uint32_t h = Tube_Checksum(l);
    EXPECT_EQ(Tube_Checksum(l), h);

    l.packets.front().item = 2;
    EXPECT_NE(Tube_Checksum(l), h);
    l.packets.front().item = 1;

    l.packets.front().gap = 32;
    EXPECT_NE(Tube_Checksum(l), h);
    l.packets.front().gap = 16;

    l.packets.back().dest = -1;
    EXPECT_NE(Tube_Checksum(l), h);

    TubeLine empty;
    EXPECT_NE(Tube_Checksum(empty), h);
}
#endif
