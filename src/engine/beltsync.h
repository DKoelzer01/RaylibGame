#ifndef BELTSYNC_H
#define BELTSYNC_H

// (#1735 PR 4) Belts in multiplayer: a joined client runs no factory, but it replays the server's belt sim exactly. A plot's
// belts are a snapshot (every line with its items, ends and sleep flags) plus, per belt step, the events the client can't
// work out itself: the lines a machine woke, the items loaders put on, and the lines whose front a machine took. Movement
// and side merges follow from the state (beltsim is deterministic). A checksum after the steps catches a drift; the client
// then asks for a new snapshot. The layout's epoch changes whenever the lines are rebuilt (the client needs a snapshot).
//
// (#3814) The plot's item tubes (tubesim.h) ride the same snapshot, steps, epoch and resync. A client has no machines, so a
// step also carries the loads with their destinations and which of Tube_Step's sink / canAccept calls the server answered yes.
//
// Pure logic: the factory records, the net layer carries (item ids are the factory's; the wire uses names), the client's
// replica replays.

#include "beltsim.h"
#include "tubesim.h"

#include <cstdint>
#include <deque>
#include <map>
#include <string>
#include <utility>
#include <vector>

struct TubeSyncLoad {
    int line = 0, item = 0, dest = -1;
    bool operator==(const TubeSyncLoad& o) const { return line == o.line && item == o.item && dest == o.dest; }
};

// (#3814) What a plot's tubes may hold to be synced; over any of these the server leaves them out (belts still go) and the
// reader refuses the message. They bound a client's replay: every held junction searches the lines once per way out, every
// tick. Real tubes leave a point at most 6 ways (one per direction).
constexpr uint64_t kTubeSyncMaxLines = 512;
constexpr uint64_t kTubeSyncMaxOuts = 16;        // ways out of one line
constexpr uint64_t kTubeSyncMaxTotalOuts = 1024; // over all of a plot's lines
constexpr uint64_t kTubeSyncMaxPackets = 32768;  // as many as the lines can hold
constexpr uint64_t kTubeSyncMaxBytes = 480 * 1024; // worst-case snapshot, under the 512 KB reliable message limit

struct BeltSyncStep {
    std::vector<int> wakes;                   // lines a machine woke since the step before (Belt_Wake), before the loads
    std::vector<std::pair<int, int>> loads;   // (line, item) put on at 0, in loader order, before the step
    std::vector<int> takes;                   // lines whose front went into its machine this step, in line order
    // (#3814) Tubes, applied after the belts' events in the same order: wakes, loads, then Tube_Step with the answers.
    std::vector<int> tubeWakes;               // tube lines woken (Tube_Wake)
    std::vector<TubeSyncLoad> tubeLoads;      // packets put on at 0, in loader order
    std::vector<int> tubeSinks;               // Tube_Step's sink calls answered yes: their ordinals in the step, rising
    std::vector<int> tubeCans;                // the same for its canAccept calls
    bool operator==(const BeltSyncStep& o) const {
        return wakes == o.wakes && loads == o.loads && takes == o.takes && tubeWakes == o.tubeWakes && tubeLoads == o.tubeLoads
            && tubeSinks == o.tubeSinks && tubeCans == o.tubeCans;
    }
};

struct BeltSyncSnapshot {
    uint32_t epoch = 0;
    int64_t step = 0;                         // the steps done so far: the next one is step + 1
    std::vector<ConduitRun> runs;             // parallel to lines
    std::vector<BeltLine> lines;
    std::vector<ConduitRun> tubeRuns;         // (#3814) parallel to tubes
    std::vector<TubeLine> tubes;
};

// (#3814) Whether the tubes can ride the sync. Uses only what the layout fixes (lengths, never what is in them now), so
// the answer holds for a whole epoch.
bool TubeSync_Fits(const std::vector<ConduitRun>& runs, const std::vector<BeltLine>& lines,
                   const std::vector<ConduitRun>& tubeRuns, const std::vector<TubeLine>& tubes);
// FNV-1a over every line's checksum, in line order.
uint32_t Belt_PlotChecksum(const std::vector<BeltLine>& lines);
// (#3814) A step's checksum: the belts' (Belt_PlotChecksum), with the tubes' (Tube_PlotChecksum) mixed in when there are any.
uint32_t BeltSync_Checksum(uint32_t belts, const std::vector<TubeLine>& tubes);
// (#3814) Server: Tube_Step, noting in rec (when not null) which calls were answered yes.
void TubeSync_Step(std::vector<TubeLine>& tubes, const TubeSinkFn& sink, const TubeSinkFn& canAccept, BeltSyncStep* rec);
// (#3814) Client: one recorded step's tube events and movement; false when they don't fit these lines.
bool TubeSync_Replay(std::vector<TubeLine>& tubes, const BeltSyncStep& s);

// A client's copy of one plot's belts.
class BeltReplica {
public:
    static constexpr int kStepsPerSecond = 20;  // the factory's tick rate: one belt step a tick
    static constexpr int kPlayout = 4;          // steps kept in hand behind the newest received (smooth over jitter)

    // Takes the snapshot's lines (sinks become the line's own index: the takes say which line gives up its front).
    void reset(const BeltSyncSnapshot& s);
    // Steps first .. first + n - 1 and the checksum after the last. Ignored when it isn't the next run of steps of this
    // epoch (a gap or a new epoch: the replica then needs a snapshot).
    void push(uint32_t epoch, int64_t first, const std::vector<BeltSyncStep>& steps, uint32_t checksum);
    // Plays the queued steps at kStepsPerSecond, keeping about kPlayout in hand (catching up when far behind). False once
    // a step didn't replay (a load found no room, a take had no front at the end, a checksum differed): needResync.
    bool advance(float dt);
    bool playAll();                              // every queued step now (tests)

    bool valid() const { return valid_; }
    bool needResync() const { return resync_; }
    uint32_t epoch() const { return epoch_; }
    int64_t step() const { return step_; }       // the steps played
    int64_t received() const { return step_ + (int64_t)queue_.size(); }
    float fraction() const { return acc_; }      // 0..1 of the way to the next step (drawing interpolates)
    const std::vector<ConduitRun>& runs() const { return runs_; }
    const std::vector<BeltLine>& lines() const { return lines_; }
    const std::vector<ConduitRun>& tubeRuns() const { return tubeRuns_; }
    const std::vector<TubeLine>& tubes() const { return tubes_; }

private:
    bool play(int n);
    bool valid_ = false, resync_ = false;
    uint32_t epoch_ = 0;
    int64_t step_ = 0;
    float acc_ = 0.0f;
    std::vector<ConduitRun> runs_;
    std::vector<BeltLine> lines_;
    std::vector<ConduitRun> tubeRuns_;
    std::vector<TubeLine> tubes_;
    std::deque<BeltSyncStep> queue_;
    std::map<int64_t, uint32_t> sums_;           // step -> the server's checksum after it
};

// A client's belts: a replica per plot the server sends (keyed by the server's body net id and the plot id), and the item
// names (the server's ids). The net layer feeds it; drawing (#2053) reads replicas and names.
class BeltClient {
public:
    typedef std::pair<uint64_t, uint32_t> Key;
    typedef std::vector<std::pair<int32_t, std::string>> Names;
    static constexpr double kResyncEvery = 1.0;   // s: at most one snapshot request a second per plot
    static constexpr double kForgetAfter = 5.0;   // s without a message: the plot is out of range (the server forgot it too)

    void onSnapshot(Key k, const BeltSyncSnapshot& s, const Names& names, double now);
    void onSteps(Key k, uint32_t epoch, int64_t first, const std::vector<BeltSyncStep>& steps, uint32_t checksum, const Names& names, double now);
    // Plays every replica dt on; the plots to ask a snapshot for (drifted, or steps for one it has no snapshot of).
    std::vector<Key> advance(float dt, double now);
    const BeltReplica* find(Key k) const;
    const std::string& itemName(int id) const;    // "" when not told
    size_t size() const { return plots_.size(); }
    void clear() { plots_.clear(); names_.clear(); }
    int snapshots = 0, stepMsgs = 0, resyncs = 0;

private:
    struct Entry { BeltReplica rep; double heard = 0.0, asked = -1e9; bool orphan = false; };
    void learn(const Names& names);
    std::map<Key, Entry> plots_;
    std::map<int, std::string> names_;
};

// Server side: one plot's recent steps (a ring the net layer reads from).
struct BeltSyncRing {
    static constexpr size_t kMax = 200;           // 10 s of steps: a client further behind gets a snapshot
    uint32_t epoch = 0;
    int64_t first = 1;                            // the step number of steps[0]
    std::deque<BeltSyncStep> steps;
    std::deque<uint32_t> sums;                    // the checksum after each step
    void add(uint32_t ep, int64_t step, BeltSyncStep s, uint32_t sum);
    // The steps after `after` (at most max): false when they aren't all here any more (or the epoch moved on).
    bool since(uint32_t ep, int64_t after, size_t max, std::vector<BeltSyncStep>& out, int64_t& firstOut, uint32_t& sumOut) const;
};

#endif
