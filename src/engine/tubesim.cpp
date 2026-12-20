#include "tubesim.h"
#include <algorithm>

namespace {
const int64_t kInf = ((int64_t)1 << 60);

bool Passable(const std::vector<TubeLine>& lines, int node, int item) {
    return node >= 0 && node < (int)lines.size() && Tube_FilterAccepts(lines[node].filter, item);
}

std::vector<int64_t> Distances(const std::vector<TubeLine>& lines, int start, int item) {
    const int n = (int)lines.size();
    std::vector<int64_t> dist(n, kInf);
    std::vector<bool> visited(n, false);
    if (start < 0 || start >= n) return dist;
    dist[start] = 0;
    for (int step = 0; step < n; ++step) {
        int best = -1;
        int64_t bestDist = kInf;
        for (int i = 0; i < n; ++i) {
            if (!visited[i] && dist[i] < bestDist) {
                best = i;
                bestDist = dist[i];
            }
        }
        if (best < 0) break;
        visited[best] = true;
        for (const TubeOut& out : lines[best].outs) {
            const int next = out.line;
            if (!Passable(lines, next, item)) continue;
            const int64_t alt = dist[best] + lines[next].length;
            if (alt < dist[next]) dist[next] = alt;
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

int Tube_ChooseOut(std::vector<TubeLine>& lines, int from, int item, int dest) {
    if (from < 0 || from >= (int)lines.size()) return -1;
    if (lines[from].outs.empty()) return -1;
    if (dest < 0) return 0;

    std::vector<int> tied;
    for (int k = 0; k < (int)lines[from].outs.size(); ++k) {
        const TubeOut& candidate = lines[from].outs[k];
        int64_t cost = kInf;
        if (candidate.sink == dest) {
            cost = 0;
        } else if (candidate.line >= 0 && candidate.line < (int)lines.size() && Passable(lines, candidate.line, item)) {
            const int64_t lineDist = DistanceToSink(lines, candidate.line, dest, item);
            if (lineDist < kInf) cost = (int64_t)lines[candidate.line].length + lineDist;
        }
        if (cost < kInf) tied.push_back(k);
    }
    return ChooseTied(tied, lines[from].rr);
}

int Tube_ChooseDest(std::vector<TubeLine>& lines, int from, int item, int& srcRR,
                    const std::function<bool(int dest, int item)>& canAccept) {
    if (from < 0 || from >= (int)lines.size()) return -1;
    const std::vector<int64_t> dist = Distances(lines, from, item);
    std::vector<int> tied;
    for (int i = 0; i < (int)lines.size(); ++i) {
        const TubeLine& line = lines[i];
        const bool passable = Passable(lines, i, item);
        const bool hasRoom = line.packets.empty() || line.tailPos >= kTubeGap;
        if (line.end == TubeEnd::Sink && line.sink >= 0 && passable && hasRoom && canAccept(line.sink, item) &&
            dist[i] < kInf) {
            tied.push_back(i);
        }
    }
    return ChooseTied(tied, srcRR);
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

TEST(TubeSim, FilterAcceptsEmptyAndListed) {
    EXPECT_TRUE(Tube_FilterAccepts({}, 7));
    EXPECT_TRUE(Tube_FilterAccepts({ 3, 7 }, 7));
    EXPECT_FALSE(Tube_FilterAccepts({ 3, 7 }, 4));
}

TEST(TubeSim, ChooseOutTakesTheShortestPath) {
    std::vector<TubeLine> lines(3);
    lines[0].outs = { { 1, -1, 0 }, { 2, -1, 0 } };
    lines[1].length = 100;
    lines[1].end = TubeEnd::Sink;
    lines[1].sink = 9;
    lines[2].length = 10;
    lines[2].end = TubeEnd::Out;
    lines[2].outs = { { 1, -1, 0 } };

    EXPECT_EQ(Tube_ChooseOut(lines, 0, 7, 9), 0);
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
