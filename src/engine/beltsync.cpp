#include "beltsync.h"

#include <algorithm>

uint32_t Belt_PlotChecksum(const std::vector<BeltLine>& lines) {
    uint32_t h = 2166136261u;
    for (const BeltLine& l : lines) {
        uint32_t v = Belt_Checksum(l);
        for (int b = 0; b < 4; ++b) { h ^= v & 0xff; h *= 16777619u; v >>= 8; }
    }
    return h;
}

bool TubeSync_Fits(const std::vector<ConduitRun>& runs, const std::vector<BeltLine>& lines,
                   const std::vector<ConduitRun>& tubeRuns, const std::vector<TubeLine>& tubes) {
    if (tubes.size() > kTubeSyncMaxLines || tubeRuns.size() != tubes.size()) return false;
    // Worst-case bytes: a line's header, its run's points (3 varints), its outs, and a full line of items or packets.
    uint64_t bytes = 0, outs = 0, packets = 0;
    for (const ConduitRun& r : runs) bytes += 96 + 15 * (uint64_t)r.points.size();
    for (const BeltLine& l : lines) bytes += 9 * (uint64_t)(l.length / kBeltGap + 1);
    for (size_t i = 0; i < tubes.size(); ++i) {
        const TubeLine& l = tubes[i];
        if (l.outs.size() > kTubeSyncMaxOuts || l.filter.size() > (size_t)kTubeFilterMax) return false;
        const uint64_t room = (uint64_t)(l.length / kTubeGap + 1);
        outs += l.outs.size();
        packets += room;
        bytes += 96 + 15 * (uint64_t)tubeRuns[i].points.size() + 5 * (uint64_t)l.filter.size() + 10 * (uint64_t)l.outs.size() + 11 * room;
    }
    return outs <= kTubeSyncMaxTotalOuts && packets <= kTubeSyncMaxPackets && bytes <= kTubeSyncMaxBytes;
}

uint32_t BeltSync_Checksum(uint32_t belts, const std::vector<TubeLine>& tubes) {
    return tubes.empty() ? belts : (belts ^ Tube_PlotChecksum(tubes)) * 16777619u;
}

void TubeSync_Step(std::vector<TubeLine>& tubes, const TubeSinkFn& sink, const TubeSinkFn& canAccept, BeltSyncStep* rec) {
    if (!rec) { Tube_Step(tubes, sink, canAccept); return; }
    int sinks = 0, cans = 0;
    Tube_Step(tubes, [&](int part, int item) {
        const bool yes = sink(part, item);
        if (yes) rec->tubeSinks.push_back(sinks);
        ++sinks;
        return yes;
    }, [&](int part, int item) {
        const bool yes = canAccept(part, item);
        if (yes) rec->tubeCans.push_back(cans);
        ++cans;
        return yes;
    });
}

bool TubeSync_Replay(std::vector<TubeLine>& tubes, const BeltSyncStep& s) {
    const int n = (int)tubes.size();
    for (int w : s.tubeWakes) { if (w < 0 || w >= n) return false; Tube_Wake(tubes[w]); }
    for (const TubeSyncLoad& l : s.tubeLoads)
        if (l.line < 0 || l.line >= n || !Tube_TryInsert(tubes[l.line], { l.item, 0, l.dest }, 0)) return false;
    int sinks = 0, cans = 0;
    size_t nextSink = 0, nextCan = 0;
    auto answer = [](const std::vector<int>& yes, size_t& next, int& call) {
        const bool y = next < yes.size() && yes[next] == call;
        if (y) ++next;
        ++call;
        return y;
    };
    Tube_Step(tubes, [&](int, int) { return answer(s.tubeSinks, nextSink, sinks); },
              [&](int, int) { return answer(s.tubeCans, nextCan, cans); });
    return nextSink == s.tubeSinks.size() && nextCan == s.tubeCans.size(); // every yes found its call
}

void BeltReplica::reset(const BeltSyncSnapshot& s) {
    valid_ = true; resync_ = false;
    epoch_ = s.epoch; step_ = s.step; acc_ = 0.0f;
    runs_ = s.runs; lines_ = s.lines;
    for (size_t i = 0; i < lines_.size(); ++i) {
        BeltLine& l = lines_[i];
        if (l.end == BeltEnd::Sink) l.sink = (int)i;
        l.packed = 0; // a cache: 0 is always right (beltsim recomputes it)
        int64_t pos = l.length;
        for (const BeltItem& it : l.items) pos -= it.gap;
        l.tailPos = pos;
    }
    tubeRuns_ = s.tubeRuns; tubes_ = s.tubes;
    for (TubeLine& l : tubes_) {
        int64_t pos = l.length;
        for (const TubePacket& p : l.packets) pos -= p.gap;
        l.tailPos = pos;
    }
    queue_.clear(); sums_.clear();
}

void BeltReplica::push(uint32_t epoch, int64_t first, const std::vector<BeltSyncStep>& steps, uint32_t checksum) {
    if (!valid_ || steps.empty()) return;
    if (epoch != epoch_ || first != received() + 1) {
        if (epoch != epoch_ || first > received() + 1) resync_ = true; // a new layout, or steps missed
        return;                                                         // (an old repeat: already have it)
    }
    queue_.insert(queue_.end(), steps.begin(), steps.end());
    sums_[received()] = checksum;
}

bool BeltReplica::play(int n) {
    for (int k = 0; k < n && !queue_.empty() && !resync_; ++k) {
        const BeltSyncStep s = std::move(queue_.front());
        queue_.pop_front();
        const int nl = (int)lines_.size();
        for (int w : s.wakes) { if (w < 0 || w >= nl) { resync_ = true; break; } Belt_Wake(lines_[w]); }
        for (const auto& [li, item] : s.loads)
            if (resync_ || li < 0 || li >= nl || !Belt_TryInsert(lines_[li], item, 0)) { resync_ = true; break; }
        if (resync_) break;
        size_t next = 0; // the takes come in line order, as Belt_Step asks the sinks
        bool order = true;
        std::vector<int> taken;
        Belt_Step(lines_, [&](int line, int) {
            if (next < s.takes.size() && s.takes[next] == line) { ++next; return true; }
            for (size_t j = next; j < s.takes.size(); ++j) if (s.takes[j] == line) order = false; // asked out of order
            return false;
        }, &taken);
        ++step_;
        if (!order || taken != s.takes || !TubeSync_Replay(tubes_, s)) { resync_ = true; break; }
        const auto sum = sums_.find(step_);
        if (sum != sums_.end()) {
            if (sum->second != BeltSync_Checksum(Belt_PlotChecksum(lines_), tubes_)) resync_ = true;
            sums_.erase(sums_.begin(), std::next(sum));
        }
    }
    return !resync_;
}

bool BeltReplica::advance(float dt) {
    if (!valid_ || resync_) return !resync_;
    acc_ += std::max(0.0f, dt) * kStepsPerSecond;
    int n = (int)acc_;
    acc_ -= (float)n;
    const int64_t ahead = (int64_t)queue_.size();
    if (ahead - n > 2 * kPlayout) n = (int)(ahead - kPlayout); // far behind (a burst, a stall): catch up to the playout
    if (n >= ahead) { n = (int)ahead; if (ahead == 0) acc_ = 0.0f; } // starved: wait at the last step (no drift ahead)
    return play(n);
}

bool BeltReplica::playAll() { return play((int)queue_.size()); }

void BeltClient::learn(const Names& names) { for (const auto& [id, name] : names) names_[id] = name; }

void BeltClient::onSnapshot(Key k, const BeltSyncSnapshot& s, const Names& names, double now) {
    learn(names);
    Entry& e = plots_[k];
    e.rep.reset(s); e.heard = now; e.orphan = false;
    ++snapshots;
}

void BeltClient::onSteps(Key k, uint32_t epoch, int64_t first, const std::vector<BeltSyncStep>& steps, uint32_t checksum, const Names& names, double now) {
    learn(names);
    Entry& e = plots_[k];
    e.heard = now;
    if (!e.rep.valid()) { e.orphan = true; return; } // (forgotten here while the server still sends: ask for a snapshot)
    e.rep.push(epoch, first, steps, checksum);
    ++stepMsgs;
}

std::vector<BeltClient::Key> BeltClient::advance(float dt, double now) {
    std::vector<Key> ask;
    for (auto it = plots_.begin(); it != plots_.end();) {
        Entry& e = it->second;
        if (now - e.heard > kForgetAfter) { it = plots_.erase(it); continue; }
        const bool ok = e.rep.valid() ? e.rep.advance(dt) : !e.orphan;
        if (!ok && now - e.asked >= kResyncEvery) { e.asked = now; ask.push_back(it->first); ++resyncs; }
        ++it;
    }
    return ask;
}

const BeltReplica* BeltClient::find(Key k) const {
    const auto it = plots_.find(k);
    return it != plots_.end() && it->second.rep.valid() ? &it->second.rep : nullptr;
}

const std::string& BeltClient::itemName(int id) const {
    static const std::string none;
    const auto it = names_.find(id);
    return it != names_.end() ? it->second : none;
}

void BeltSyncRing::add(uint32_t ep, int64_t step, BeltSyncStep s, uint32_t sum) {
    if (ep != epoch || step != first + (int64_t)steps.size()) { epoch = ep; first = step; steps.clear(); sums.clear(); }
    steps.push_back(std::move(s));
    sums.push_back(sum);
    while (steps.size() > kMax) { steps.pop_front(); sums.pop_front(); ++first; }
}

bool BeltSyncRing::since(uint32_t ep, int64_t after, size_t max, std::vector<BeltSyncStep>& out, int64_t& firstOut, uint32_t& sumOut) const {
    out.clear();
    if (ep != epoch || after + 1 < first) return false;
    const int64_t last = first + (int64_t)steps.size() - 1;
    if (after > last) return false;      // ahead of the ring: can't be (a reset)
    firstOut = after + 1;
    for (int64_t s = after + 1; s <= last && out.size() < max; ++s) out.push_back(steps[(size_t)(s - first)]);
    if (!out.empty()) sumOut = sums[(size_t)(firstOut + (int64_t)out.size() - 1 - first)];
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#include <random>

namespace {
// A server plot: random lines (some ending in a sink, some merging into a lower or higher line), random loaders, sinks that
// take at random, and random machine wakes; it records each step's events as the factory does.
struct Server {
    std::vector<ConduitRun> runs;
    std::vector<BeltLine> lines;
    std::mt19937 rng;
    int64_t step = 0;
    explicit Server(unsigned seed) : rng(seed) {
        const int n = 3 + (int)(rng() % 8);
        for (int i = 0; i < n; ++i) {
            ConduitRun r; r.id = i + 1; r.kind = ConduitKind::Belt; r.material = "basic"; r.size = kBeltWidth;
            const int len = 2 * (4 + (int)(rng() % 40));
            r.points = { { 0, 0, 2 * i }, { len, 0, 2 * i } };
            BeltLine l = Belt_MakeLine(r, 2 + (int)(rng() % 10));
            if (i > 0 && rng() % 3 == 0) { l.end = BeltEnd::Belt; l.outLine = (int)(rng() % n); if (l.outLine == i) l.outLine = 0; l.outPos = 8 * (int64_t)(rng() % 8); }
            else if (rng() % 4 != 0) { l.end = BeltEnd::Sink; l.sink = 100 + i; }
            runs.push_back(r);
            lines.push_back(l);
        }
    }
    BeltSyncSnapshot snapshot() const { BeltSyncSnapshot s; s.epoch = 1; s.step = step; s.runs = runs; s.lines = lines; return s; }
    BeltSyncStep tick() {
        BeltSyncStep s;
        for (size_t i = 0; i < lines.size(); ++i) if (rng() % 10 == 0) { Belt_Wake(lines[i]); s.wakes.push_back((int)i); }
        for (size_t i = 0; i < lines.size(); ++i)
            if (rng() % 3 == 0 && Belt_HasRoom(lines[i], 0)) { const int item = 1 + (int)(rng() % 5); Belt_TryInsert(lines[i], item, 0); s.loads.push_back({ (int)i, item }); }
        Belt_Step(lines, [&](int, int) { return rng() % 3 != 0; }, &s.takes);
        ++step;
        return s;
    }
};
} // namespace

// The replica fed only the snapshot and the events stays identical to the server, every step, sleep flags too; whether the
// steps arrive one at a time or in bundles.
TEST(BeltSync, AReplicaReplaysTheServerExactly) {
    for (unsigned seed = 1; seed <= 30; ++seed) {
        Server srv(seed);
        for (int t = 0; t < 50; ++t) srv.tick(); // join a running plot
        BeltReplica rep;
        rep.reset(srv.snapshot());
        const int bundle = 1 + (int)(seed % 4);
        std::vector<BeltSyncStep> pending;
        int64_t first = srv.step + 1;
        for (int t = 0; t < 1500; ++t) {
            pending.push_back(srv.tick());
            if ((int)pending.size() < bundle) continue;
            rep.push(1, first, pending, Belt_PlotChecksum(srv.lines));
            pending.clear();
            first = srv.step + 1;
            ASSERT_TRUE(rep.playAll()) << "seed " << seed << " step " << srv.step;
            ASSERT_EQ(rep.step(), srv.step);
            ASSERT_EQ(Belt_PlotChecksum(rep.lines()), Belt_PlotChecksum(srv.lines)) << "seed " << seed << " step " << srv.step;
            for (size_t i = 0; i < srv.lines.size(); ++i) ASSERT_EQ(rep.lines()[i].asleep, srv.lines[i].asleep) << "seed " << seed << " line " << i;
        }
    }
}

// A drift (a missed take), a missed run of steps and a new epoch each ask for a snapshot; a snapshot clears it.
TEST(BeltSync, DriftGapsAndNewLayoutsAskForASnapshot) {
    Server srv(7);
    BeltReplica rep;
    rep.reset(srv.snapshot());
    BeltSyncStep s;
    int guard = 0;
    do { s = srv.tick(); } while (s.takes.empty() && ++guard < 1000);
    ASSERT_FALSE(s.takes.empty());
    // replay everything up to the step with a take, but drop that take
    BeltReplica bad;
    { Server again(7); bad.reset(again.snapshot()); }
    {
        Server again(7);
        for (int64_t k = 1; k < srv.step; ++k) { BeltSyncStep e = again.tick(); bad.push(1, k, { e }, Belt_PlotChecksum(again.lines)); }
        BeltSyncStep e = again.tick();
        e.takes.clear();
        bad.push(1, srv.step, { e }, Belt_PlotChecksum(again.lines));
    }
    EXPECT_FALSE(bad.playAll());
    EXPECT_TRUE(bad.needResync()) << "a missed take";
    // a gap
    const BeltSyncStep later = srv.tick();
    rep.push(1, 5, { later }, 0);
    EXPECT_TRUE(rep.needResync()) << "steps 1 .. 4 missing";
    rep.reset(srv.snapshot());
    EXPECT_FALSE(rep.needResync());
    const BeltSyncStep e = srv.tick();
    rep.push(2, srv.step, { e }, Belt_PlotChecksum(srv.lines));
    EXPECT_TRUE(rep.needResync()) << "a new epoch";
}

// Playout: at 20 steps a second it keeps a few steps in hand, never plays steps it hasn't got, and catches up after a burst.
TEST(BeltSync, PlaysAtTheTickRateBehindTheNewest) {
    Server srv(3);
    BeltReplica rep;
    rep.reset(srv.snapshot());
    auto next = [&] { const BeltSyncStep e = srv.tick(); rep.push(1, srv.step, { e }, Belt_PlotChecksum(srv.lines)); }; // (tick first: argument order is unspecified)
    for (int k = 0; k < 6; ++k) next();
    EXPECT_TRUE(rep.advance(0.1f));
    EXPECT_EQ(rep.step(), 2) << "0.1 s: two steps";
    EXPECT_TRUE(rep.advance(1.0f));
    EXPECT_EQ(rep.step(), 6) << "never past the newest";
    for (int k = 0; k < 40; ++k) next();
    EXPECT_TRUE(rep.advance(0.05f));
    EXPECT_EQ(rep.received() - rep.step(), BeltReplica::kPlayout) << "a burst: caught up to the playout";
}

// The client registry: replays a plot from its messages, asks for a snapshot once a second while drifted or orphaned, and
// forgets a plot it hasn't heard of for kForgetAfter.
TEST(BeltSync, TheClientRegistryReplaysAsksAndForgets) {
    Server srv(11);
    BeltClient bc;
    const BeltClient::Key k{ 77, 3 };
    bc.onSnapshot(k, srv.snapshot(), { { 1, "stone" } }, 0.0);
    double now = 0.0;
    for (int t = 0; t < 100; ++t) {
        const BeltSyncStep e = srv.tick();
        bc.onSteps(k, 1, srv.step, { e }, Belt_PlotChecksum(srv.lines), {}, now);
        now += 0.05;
        EXPECT_TRUE(bc.advance(0.05f, now).empty()) << "step " << srv.step;
    }
    for (int t = 0; t < 10; ++t) { now += 0.05; bc.advance(0.05f, now); } // play out the last steps in hand
    ASSERT_NE(bc.find(k), nullptr);
    EXPECT_EQ(bc.find(k)->step(), srv.step);
    EXPECT_EQ(Belt_PlotChecksum(bc.find(k)->lines()), Belt_PlotChecksum(srv.lines));
    EXPECT_EQ(bc.itemName(1), "stone");
    EXPECT_EQ(bc.itemName(2), "");
    // a drift: asked at once, then not again within a second
    const BeltSyncStep e = srv.tick();
    bc.onSteps(k, 1, srv.step, { e }, Belt_PlotChecksum(srv.lines) ^ 1u, {}, now);
    int asks = 0;
    for (int t = 0; t < 30; ++t) { now += 0.05; asks += (int)bc.advance(0.05f, now).size(); bc.onSteps(k, 1, 1, {}, 0, {}, now); }
    EXPECT_EQ(asks, 2) << "1.5 s drifted: at 0 s and 1 s";
    // steps for a plot it has no snapshot of: ask
    bc.onSteps({ 77, 4 }, 1, 5, { e }, 0, {}, now);
    const auto ask = bc.advance(0.05f, now);
    EXPECT_EQ(std::count(ask.begin(), ask.end(), BeltClient::Key{ 77, 4 }), 1);
    // silence: forgotten
    bc.advance(0.05f, now + BeltClient::kForgetAfter + 1.0);
    EXPECT_EQ(bc.size(), 0u);
}

TEST(BeltSync, TheRingGivesTheStepsSinceAClientsLast) {
    BeltSyncRing ring;
    for (int64_t s = 1; s <= 250; ++s) { BeltSyncStep e; e.takes = { (int)s }; ring.add(3, s, e, (uint32_t)s * 7); }
    std::vector<BeltSyncStep> out; int64_t first = 0; uint32_t sum = 0;
    EXPECT_FALSE(ring.since(3, 10, 100, out, first, sum)) << "step 11 fell out of the ring";
    ASSERT_TRUE(ring.since(3, 240, 100, out, first, sum));
    EXPECT_EQ(first, 241);
    ASSERT_EQ(out.size(), 10u);
    EXPECT_EQ(out[0].takes[0], 241);
    EXPECT_EQ(sum, 250u * 7);
    ASSERT_TRUE(ring.since(3, 250, 100, out, first, sum));
    EXPECT_TRUE(out.empty()) << "up to date";
    EXPECT_FALSE(ring.since(4, 240, 100, out, first, sum)) << "another epoch";
}

namespace {
// (#3814) A server plot of tubes: a trunk loaded at its start, junctions with random ways and filters, sinks that accept or
// refuse per machine and change their minds (so fronts wait, reroute and back up), and random wakes.
struct TubeServer {
    std::vector<ConduitRun> runs;
    std::vector<TubeLine> tubes;
    std::mt19937 rng;
    int64_t step = 0;
    bool open[8] = {};
    explicit TubeServer(unsigned seed) : rng(seed) {
        const int n = 5 + (int)(rng() % 5);
        for (int i = 0; i < n; ++i) {
            ConduitRun r; r.id = i + 1; r.kind = ConduitKind::Tube; r.material = "tube"; r.size = 2;
            const int len = 2 * (3 + (int)(rng() % 12));
            r.points = { { 0, 0, 2 * i }, { len, 0, 2 * i } };
            TubeLine l = Tube_MakeLine(r, 2 + (int)(rng() % 8));
            if (i < n / 2) { // a junction: two ways further on
                l.end = TubeEnd::Out;
                for (int k = 0; k < 2; ++k) l.outs.push_back({ i + 1 + (int)(rng() % (unsigned)(n - i - 1)), -1, 0 });
            } else { l.end = TubeEnd::Sink; l.sink = i % 8; }
            if (i > 0 && rng() % 4 == 0) l.filter = std::vector<int>{ 1, 2 };
            runs.push_back(r);
            tubes.push_back(l);
        }
    }
    BeltSyncSnapshot snapshot() const { BeltSyncSnapshot s; s.epoch = 1; s.step = step; s.tubeRuns = runs; s.tubes = tubes; return s; }
    BeltSyncStep tick() {
        BeltSyncStep s;
        for (bool& o : open) if (rng() % 40 == 0) o = !o;
        for (size_t i = 0; i < tubes.size(); ++i) if (rng() % 16 == 0) { Tube_Wake(tubes[i]); s.tubeWakes.push_back((int)i); }
        if (rng() % 2 == 0) {
            const int item = 1 + (int)(rng() % 3), dest = (int)(rng() % 8);
            if (Tube_TryInsert(tubes[0], { item, 0, dest }, 0)) s.tubeLoads.push_back({ 0, item, dest });
        }
        TubeSync_Step(tubes, [&](int sink, int) { return open[sink]; }, [&](int sink, int) { return open[sink]; }, &s);
        ++step;
        return s;
    }
    uint32_t sum() const { return BeltSync_Checksum(Belt_PlotChecksum({}), tubes); }
};
} // namespace

// (#3814) The tube replica, fed only the snapshot and the events, matches the server every step: packets, cursors, waits and
// sleep flags.
TEST(BeltSync, ATubeReplicaReplaysTheServerExactly) {
    int rerouted = 0, taken = 0, waited = 0;
    for (unsigned seed = 1; seed <= 40; ++seed) {
        TubeServer srv(seed);
        for (int t = 0; t < 70; ++t) srv.tick();
        BeltReplica rep;
        rep.reset(srv.snapshot());
        for (int t = 0; t < 1500; ++t) {
            const BeltSyncStep e = srv.tick();
            rerouted += (int)e.tubeCans.size(); taken += (int)e.tubeSinks.size();
            for (const TubeLine& l : srv.tubes) waited += l.wait > 0;
            rep.push(1, srv.step, { e }, srv.sum());
            ASSERT_TRUE(rep.playAll()) << "seed " << seed << " step " << srv.step;
            ASSERT_EQ(Tube_PlotChecksum(rep.tubes()), Tube_PlotChecksum(srv.tubes)) << "seed " << seed << " step " << srv.step;
            for (size_t i = 0; i < srv.tubes.size(); ++i) ASSERT_EQ(rep.tubes()[i].asleep, srv.tubes[i].asleep) << "seed " << seed << " line " << i;
        }
    }
    EXPECT_GT(taken, 0);
    EXPECT_GT(waited, 0) << "junctions held their fronts";
    EXPECT_GT(rerouted, 0) << "and some chose again (canAccept said yes)";
}

TEST(BeltSync, ATubeEventThatDoesNotFitAsksForASnapshot) {
    TubeServer srv(5);
    for (int kind = 0; kind < 4; ++kind) {
        BeltReplica rep;
        rep.reset(srv.snapshot());
        BeltSyncStep e;
        if (kind == 0) e.tubeWakes.push_back(99);
        if (kind == 1) e.tubeLoads = { { -1, 1, 0 } };
        if (kind == 2) e.tubeSinks.push_back(1000);
        if (kind == 3) e.tubeCans.push_back(1000);
        rep.push(1, srv.step + 1, { e }, 0);
        EXPECT_FALSE(rep.playAll()) << kind;
        EXPECT_TRUE(rep.needResync()) << kind;
    }
}

// (#3814) A replica whose tube state drifted from the server's (another destination or item in a packet) asks for a snapshot.
TEST(BeltSync, ATubeStateDriftAsksForASnapshot) {
    ConduitRun run; run.id = 1; run.kind = ConduitKind::Tube; run.material = "tube"; run.size = 2; run.points = { { 0, 0, 0 }, { 40, 0, 0 } };
    TubeLine line = Tube_MakeLine(run, 4);
    line.end = TubeEnd::Sink; line.sink = 2;
    ASSERT_TRUE(Tube_TryInsert(line, { 1, 0, 2 }, 0));
    std::vector<TubeLine> server = { line };
    TubeSync_Step(server, [](int, int) { return false; }, [](int, int) { return false; }, nullptr);
    const uint32_t sum = BeltSync_Checksum(Belt_PlotChecksum({}), server);
    for (int drift = 0; drift < 3; ++drift) { // none, the packet's destination, its item
        BeltSyncSnapshot snap; snap.epoch = 1; snap.tubeRuns = { run }; snap.tubes = { line };
        if (drift == 1) snap.tubes[0].packets[0].dest = 3;
        if (drift == 2) snap.tubes[0].packets[0].item = 5;
        BeltReplica rep;
        rep.reset(snap);
        rep.push(1, 1, { BeltSyncStep{} }, sum);
        EXPECT_EQ(rep.playAll(), drift == 0) << drift;
        EXPECT_EQ(rep.needResync(), drift != 0) << drift;
    }
}
#endif
