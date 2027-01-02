#include "world.h"
#include <cstdio>
#include <cstdlib>
#include "profiler.h"
#include "mainbudget.h"
#include "frames.h"
#include "netid.h"
#include "gamerng.h"
#include "terrainarena.h"
#include "ring.h"
#include "player.h"
#include "jobsystem.h"
#include "utils/cputhreads.h"
#include "utils/logger.h"
#include "startphases.h"
#include "worldtypes.h"
#include "factory.h"
#include "contraption.h"
#include "fluid.h"
#include "fluid_render.h"
#include "saveversion.h"
#include "s0save.h"
#include "savemigrate.h"
#include "net.h"
#include "rivers.h"
#include "s0surface.h"
#include "s0spot.h"
#include "rotationsources.h"
#include "s0world.h"
#include "terraingpu.h"
#include "gputimer.h"
#include "scenetarget.h"
#include "waterfield.h"
#include "waterhf.h"
#include "translucent.h"
#include "uniformcache.h"
#include "manadrift.h"
#include <array>
#include <chrono>
#include <filesystem>
#include <utility>
#include <vector>

#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <chrono>
#include <cmath>
#include <cstdio>
#include "starmath.h"
#include <cstring>
#include <deque>
#include <list>
#include <map>
#include <mutex>
#include <future>
#include <string>
#include <random>
#include <unordered_set>
#include <atomic>
#include <chrono>
#include <thread>
#include "erosion.h"

const int CHUNK_SIZE = 32;

WorldGenSettings worldGen;
std::function<void(FILE*)> saveExtrasHook;
std::function<void(FILE*)> loadExtrasHook;
std::function<void()> loadDoneHook;
static long gArrivalFrame = 0; // (#6170 step 0) worldUpdate calls so far
struct ArrivalMember { uint64_t body; NodeKey key; uint32_t version; };
static std::vector<ArrivalMember> gLastEditMembers, gWatch; // (#6170 step 0) last request set / pending watch
static EditArrivalStats gWatchStats; // (#6170 step 0)
double World_ArrivalNowMs() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
long World_ArrivalFrame() { return gArrivalFrame; }
static void NoteArrival(uint64_t body, const NodeKey& key, uint32_t version, bool anyVersion) {
    for (size_t i = 0; i < gWatch.size(); ++i) if (gWatch[i].body == body && gWatch[i].key == key && (anyVersion || version >= gWatch[i].version)) {
        const double ms = World_ArrivalNowMs();
        if (gWatchStats.arrived == 0) { gWatchStats.firstMs = ms; gWatchStats.firstFrame = gArrivalFrame; }
        gWatchStats.lastMs = ms; gWatchStats.lastFrame = gArrivalFrame;
        ++gWatchStats.arrived; gWatch.erase(gWatch.begin() + (std::ptrdiff_t)i);
        gWatchStats.complete = gWatch.empty() && gWatchStats.members > 0; return;
    }
}
// (#6170 step 1) Edit-batch bookkeeping, record only: which nodes' rebuilds belong together. No effect on uploads or swaps.
// A node is a member of at most one batch. A batch ends when every member has arrived or was freed.
struct EditBatchMember { uint32_t version = 0; bool arrived = false; bool staged = false; uint64_t stagedEditRev = 0; }; // version: the newest request; arrival is never undone
struct EditBatchRec { uint64_t body, id; long frame; std::unordered_map<NodeKey, EditBatchMember> members; double startMs = -1, firstArrivalMs = -1; }; // steady_clock ms
// (#6170 step 2) Hold: only the exact string "0" disables it; any other value (including invalid ones) keeps it on.
static bool BatchHoldEnabled() { static const bool enabled = [] { const char* e = getenv("RAYLIBGAME_BATCH_HOLD"); return !e || std::string(e) != "0"; }(); return enabled; }
// 143 ms = worst first-to-last arrival over all edit kinds (block placed), step 0 table in PR #6797; D = max(200 ms, 1.5 x 143 ms) = 215 ms.
static constexpr double kBatchHoldDelayMs = 215.0; // ms after first arrival; the deadline is also capped at startMs + 2000 ms
static std::vector<EditBatchRec> gEditBatches;
// (#6170 diagnostic) HOLEPROBE: gated by RAYLIBGAME_HOLEPROBE=1, off by default; logging only.
static bool HoleProbeEnabled() { static const bool on = getenv("RAYLIBGAME_HOLEPROBE") && std::string(getenv("RAYLIBGAME_HOLEPROBE")) == "1"; return on; }
struct HoleProbePending { NodeKey key; double releaseMs = 0.0; }; // (#6170 diagnostic) non-staged, non-arrived member awaiting arrival
struct HoleProbeState {
    bool active = false;
    bool armedOnce = false; // kept for compatibility; every count>=10 edit re-arms
    uint64_t body = 0;
    long startFrame = 0; // gArrivalFrame when armed
    double armMs = 0.0; // World_ArrivalNowMs() when armed
    uint64_t editRev = 0; // edit-log revision captured when armed
    Vector3 lo{}, hi{}; // edit bbox, body-local (m)
    std::vector<NodeKey> touched;
    std::unordered_map<NodeKey, long> firstExists, firstRequested, firstNewMesh; // first-seen gArrivalFrame
    std::unordered_map<NodeKey, std::array<double, 6>> phases; // 0 request, 1 prep, 2 gpuQueued, 3 gpuDone, 4 meshed, 5 uploaded; -1 not reached, seconds since arming
    std::vector<HoleProbePending> pending; // members snapshotted at release, awaiting arrival
    bool released = false; // a touched batch has been released
    double releaseMs = 0.0; // World_ArrivalNowMs() at the latest release snapshot
    std::unordered_set<NodeKey> batchSet; // members of the armed edit's batch
    Vector3 gapMid{}, gapFloor{}; // body-local (m), targets of the camera ray
};
static HoleProbeState gHoleProbe;
static std::mutex gHoleProbeM; // worker jobs mark phases; the main thread reads them
static void HoleProbeResetLocked() {
    gHoleProbe.active = false; gHoleProbe.body = 0; gHoleProbe.startFrame = 0; gHoleProbe.armMs = 0.0;
    gHoleProbe.editRev = 0; gHoleProbe.lo = {}; gHoleProbe.hi = {}; gHoleProbe.touched.clear();
    gHoleProbe.firstExists.clear(); gHoleProbe.firstRequested.clear(); gHoleProbe.firstNewMesh.clear();
    gHoleProbe.phases.clear(); gHoleProbe.pending.clear(); gHoleProbe.released = false; gHoleProbe.releaseMs = 0.0;
    gHoleProbe.batchSet.clear();
}
static std::string HoleProbeKeyStr(const NodeKey& k) { char buf[48]; std::snprintf(buf, sizeof buf, "L%d:%d,%d,%d", k.level, k.x, k.y, k.z); return buf; }
static std::string HoleProbeMembersStr(const std::unordered_map<NodeKey, EditBatchMember>& members) {
    std::string s;
    for (const auto& m : members) { if (!s.empty()) s += ' '; s += HoleProbeKeyStr(m.first); }
    return s;
}
static void HoleProbeRecord(std::unordered_map<NodeKey, long>& seen, const NodeKey& k, bool now) {
    if (now && !seen.count(k)) seen[k] = gArrivalFrame;
}
static bool HoleProbeTouched(const NodeKey& k) {
    for (const NodeKey& t : gHoleProbe.touched) if (t == k) return true;
    return false;
}
static void HoleProbeMark(uint64_t body, const NodeKey& key, int idx) {
    if (!HoleProbeEnabled() || !gHoleProbe.active || body != gHoleProbe.body) return;
    std::lock_guard<std::mutex> lock(gHoleProbeM);
    if (!gHoleProbe.active || body != gHoleProbe.body || !HoleProbeTouched(key)) return;
    auto it = gHoleProbe.phases.find(key);
    if (it == gHoleProbe.phases.end()) { std::array<double, 6> ph; ph.fill(-1.0); it = gHoleProbe.phases.emplace(key, ph).first; }
    auto& ph = it->second;
    if (ph[idx] >= 0.0) return;
    ph[idx] = std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count() - gHoleProbe.armMs / 1000.0;
}
static std::string HoleProbePhasesStr(const NodeKey& k) {
    char buf[256];
    std::array<double, 6> ph; ph.fill(-1.0);
    { std::lock_guard<std::mutex> lock(gHoleProbeM); auto it = gHoleProbe.phases.find(k); if (it != gHoleProbe.phases.end()) ph = it->second; }
    std::snprintf(buf, sizeof buf, "HOLEPROBE member-phases key=%s request=%.3f prep=%.3f gpuQueued=%.3f gpuDone=%.3f meshed=%.3f uploaded=%.3f",
                  HoleProbeKeyStr(k).c_str(), ph[0], ph[1], ph[2], ph[3], ph[4], ph[5]);
    return buf;
}
// A mesh of the armed edit's revision reached the GPU (staged or swapped in): log the member's times.
static void HoleProbeUploaded(uint64_t body, const NodeKey& key, uint64_t editRev, double callMs) {
    if (!HoleProbeEnabled() || !gHoleProbe.active || body != gHoleProbe.body || editRev < gHoleProbe.editRev) return;
    {
        std::lock_guard<std::mutex> lock(gHoleProbeM);
        auto it = gHoleProbe.phases.find(key);
        if (it == gHoleProbe.phases.end() || it->second[5] >= 0.0) return;
    }
    HoleProbeMark(body, key, 5);
    std::array<double, 6> ph;
    { std::lock_guard<std::mutex> lock(gHoleProbeM); ph = gHoleProbe.phases[key]; }
    double afterRelease = -1.0; // -1: arrived before the release (or not yet released)
    for (const auto& w : gHoleProbe.pending) if (w.key == key) afterRelease = ph[5] * 1000.0 - (w.releaseMs - gHoleProbe.armMs);
    LOG_INFO("HOLEPROBE", "%s frame=%ld workerWait=%.3f meshing=%.3f uploadWait=%.3f uploadCallMs=%.2f arrivedAfterReleaseMs=%.1f\n",
             HoleProbePhasesStr(key).c_str(), gArrivalFrame, ph[1] >= 0 ? ph[1] - ph[0] : -1.0, ph[4] >= 0 && ph[1] >= 0 ? ph[4] - ph[1] : -1.0,
             ph[4] >= 0 ? ph[5] - ph[4] : -1.0, callMs, afterRelease);
}
static std::vector<std::pair<uint64_t, NodeKey>> gDrainedBatchArrivals; // (batch id, node), for tests; the newest kMaxDrained
static long gEditFrame = 0;
static uint64_t gNextEditBatchId = 1;
void World_AdvanceEditFrame() { ++gEditFrame; }
std::vector<EditBatchInfo> World_EditBatches(uint64_t body) {
    std::vector<EditBatchInfo> out;
    for (const auto& b : gEditBatches) {
        if (b.body != body) continue;
        EditBatchInfo info; info.id = b.id; info.frame = b.frame;
        for (const auto& m : b.members) info.members.push_back(m.first);
        out.push_back(std::move(info));
    }
    return out;
}
size_t World_HeldBatchCount(uint64_t body) {
    size_t n = 0;
    for (const auto& b : gEditBatches) if (b.body == body && b.members.size() >= 2) ++n;
    return n;
}
size_t World_StagedNodeCount(uint64_t body) {
    size_t n = 0;
    for (const auto& b : gEditBatches) if (b.body == body) for (const auto& m : b.members) if (m.second.staged) ++n;
    return n;
}
std::vector<std::pair<uint64_t, NodeKey>> World_DrainedBatchArrivals() { return gDrainedBatchArrivals; }
static void ClearEditBatches() { gEditBatches.clear(); gDrainedBatchArrivals.clear(); }
static EditBatchRec* FindEditBatch(uint64_t body, const NodeKey& key) {
    for (auto& b : gEditBatches) if (b.body == body && b.members.count(key)) return &b;
    return nullptr;
}
template <class Pred> static void EraseEditBatchesIf(Pred pred) {
    gEditBatches.erase(std::remove_if(gEditBatches.begin(), gEditBatches.end(), pred), gEditBatches.end());
}
static void DropResolvedEditBatches() {
    EraseEditBatchesIf([](const EditBatchRec& b) {
        if (BatchHoldEnabled() && b.members.size() >= 2) return false; // held: ReleaseBatches swaps it together
        for (const auto& m : b.members) if (!m.second.arrived) return false;
        return true;
    });
}
static void ReleaseBatch(Planetoid* p, EditBatchRec* batch, const char* reason = "?"); // defined below
static void EraseEditBatchMember(uint64_t body, const NodeKey& key) {
    if (EditBatchRec* b = FindEditBatch(body, key)) {
        const uint64_t id = b->id;
        b->members.erase(key);
        if (b->members.size() < 2) { // losing hold must not drop a staged/arrived member uncommitted
            bool any = false;
            for (const auto& m : b->members) if (m.second.staged || m.second.arrived) any = true;
            if (any)
                if (Planetoid* p = Planetoid::find(body))
                    for (auto& bb : gEditBatches) if (bb.id == id) { ReleaseBatch(p, &bb, "member-freed"); return; }
        }
        DropResolvedEditBatches();
    }
}
static void NoteEditBatchDrained(const ChunkMeshData& r) {
    constexpr size_t kMaxDrained = 4096;
    if (r.editBatchId != 0) {
        if (gDrainedBatchArrivals.size() >= kMaxDrained) gDrainedBatchArrivals.erase(gDrainedBatchArrivals.begin(), gDrainedBatchArrivals.begin() + kMaxDrained / 2);
        gDrainedBatchArrivals.push_back({ r.editBatchId, r.key });
    }
    // By node, not by the result's id: a merge renames the batch of nodes whose build is already on the way.
    EditBatchRec* b = FindEditBatch(r.planetoidId, r.key);
    if (!b) return;
    EditBatchMember& m = b->members[r.key];
    bool usable = r.version >= m.version; // superseded but newer than drawn is still usable
    if (!usable) if (Planetoid* p = Planetoid::find(r.planetoidId))
        if (auto n = p->nodes.find(r.key); n != p->nodes.end() && r.version > n->second->drawnVersion) usable = true;
    if (usable) { if (!m.arrived && b->firstArrivalMs < 0) b->firstArrivalMs = World_ArrivalNowMs(); m.arrived = true; DropResolvedEditBatches(); }
}
static void NoteNodeFreed(uint64_t body, const NodeKey& key) { NoteArrival(body, key, 0, true); EraseEditBatchMember(body, key); }
void World_WatchLastEdit() { gWatch = gLastEditMembers; gWatchStats = EditArrivalStats{}; gWatchStats.members = gWatch.size(); gWatchStats.complete = gWatch.empty(); }
EditArrivalStats World_EditArrivalStats() { return gWatchStats; }
static std::vector<std::function<void()>>& UnloadHooks() { static std::vector<std::function<void()>> h; return h; }
void World_AddUnloadHook(std::function<void()> hook) { UnloadHooks().push_back(std::move(hook)); }
LodSettings lodSettings;
std::unordered_set<const Chunk*> gOcclusionSkip; // #134 experiment (main.cpp RAYLIBGAME_OCC_SKIP)
std::unordered_set<uint32_t> gOcclusionSkipPlots; // #134 experiment: plot ids left out (parts and machines)

namespace {
    std::random_device rd;
    std::mt19937 gen(rd()); // reseeded by generateWorld()

    // ---- Async chunk pipeline -------------------------------------------------------------
    // Declared before the job system so it is destroyed after the workers are joined.
    std::mutex resultsMutex;
    std::atomic<long long> gRequests{ 0 }, gBuilt{ 0 }, gSkipped{ 0 }, gDropped{ 0 }; // streaming counters (#258)
    long long gLodFades = 0; // nodes faded out into their replacements (#243)
    // (#4895) The unedited density block of nodes that were edit-remeshed, kept so the next stroke on the node skips
    // the height grid, the GPU round trip and the cave/island prep. The block holds no player edits (they are added on a
    // copy in BuildChunkMeshFromBase), so what fully determines it is the field (the world's immutable terrain) and the
    // node: a new world/field never hits (the weak_ptr expires or points elsewhere), edits need no invalidation.
    // Bounded LRU; entries are shared_ptrs to immutable data, so a hit is used on a worker without holding the lock.
    class BaseBlockCache {
    public:
        struct Hit { std::shared_ptr<const std::vector<float>> base; std::shared_ptr<const PlanetField::BlockGrid> grid; };
        static constexpr size_t kMax = 64; // about 12 MB at 190 KB a block
        Hit find(const std::shared_ptr<const DensityField>& field, const NodeKey& key) {
            std::lock_guard<std::mutex> lock(m);
            for (auto it = lru.begin(); it != lru.end(); ++it) {
                if (!(it->key == key) || it->field.lock() != field) continue;
                lru.splice(lru.begin(), lru, it); // most recent first
                ++hits;
                return { it->base, it->grid };
            }
            ++misses;
            return {};
        }
        // Copies the block (the batch it came from holds many blocks and is freed with the readback).
        void put(const std::shared_ptr<const DensityField>& field, const NodeKey& key, const float* base, size_t count, std::shared_ptr<const PlanetField::BlockGrid> grid) {
            auto copy = std::make_shared<const std::vector<float>>(base, base + count); // outside the lock
            std::lock_guard<std::mutex> lock(m);
            for (auto it = lru.begin(); it != lru.end(); ++it)
                if (it->key == key && it->field.lock() == field) { lru.erase(it); break; }
            lru.push_front({ key, field, std::move(copy), std::move(grid) });
            while (lru.size() > kMax) lru.pop_back();
        }
        void clear() { std::lock_guard<std::mutex> lock(m); lru.clear(); }
        size_t size() { std::lock_guard<std::mutex> lock(m); return lru.size(); }
        std::atomic<long long> hits{ 0 }, misses{ 0 };
    private:
        struct Entry { NodeKey key; std::weak_ptr<const DensityField> field; std::shared_ptr<const std::vector<float>> base; std::shared_ptr<const PlanetField::BlockGrid> grid; };
        std::mutex m;
        std::list<Entry> lru;
    };
    BaseBlockCache gBaseBlocks;
    // RAYLIBGAME_STREAM_OLD=1: the streaming before #258/#261 (no request cap, no retention, no telescope keep, no free
    // cap, FIFO uploads), an A/B switch for --bench-fly.
    const bool gStreamOld = [] { const char* e = getenv("RAYLIBGAME_STREAM_OLD"); return e && e[0] == '1'; }();
    long long gEvicted = 0;                    // cache evictions (#295)
    bool gPreloadUrgent = false;               // spawn preload (#294): ring builds without the spare-time gate
    bool gZoomUrgent = false;                  // (#1424) a zoom change: the view re-selects at once, unbudgeted until its nodes are built
    std::atomic<int> gForegroundBuilds{ 0 };   // view/edit builds whose closures are alive (#296)
    struct ForegroundToken {
        ForegroundToken() { ++gForegroundBuilds; }
        ~ForegroundToken() { --gForegroundBuilds; }
    };
    std::vector<ChunkMeshData> results;        // filled by workers
    std::vector<ChunkMeshData> pendingUploads; // main thread only; unordered (#387: worldUpdate picks the nearest each frame)
    constexpr size_t kUploadBacklogCap = 4096; // results waiting for upload past which no new GPU batches go out (#387)
    double gUploadMaxMs = 0.0, gUploadLoopMs = 0.0, gWaterUpdMs = 0.0; // the [jobs] line: the slowest upload, the loop total, the slowest UpdateWater (#509)
    std::vector<ChunkMeshData> waterResults;   // water-only rebuilds (#360), filled by workers (resultsMutex)
    // (#2723) The traced node (World_TraceNode): one atomic test on the hot path while no trace runs.
    std::atomic<bool> gTraceOn{ false };
    std::mutex gTraceM;
    uint64_t gTraceBody = 0;
    NodeKey gTraceKey{};
    std::chrono::steady_clock::time_point gTraceT0;
    NodeTrace gTrace;
    void TraceMark(uint64_t body, const NodeKey& key, double NodeTrace::*at) {
        if (!gTraceOn.load(std::memory_order_relaxed)) return;
        std::lock_guard<std::mutex> lock(gTraceM);
        if (body != gTraceBody || !(key == gTraceKey) || gTrace.*at >= 0.0) return;
        gTrace.*at = std::chrono::duration<double>(std::chrono::steady_clock::now() - gTraceT0).count();
    }
    std::atomic<long long> gWaterBuilds{ 0 };  // water-only rebuilds done, and their worker time (ms x 1000)
    std::atomic<long long> gWaterUs{ 0 };
    std::atomic<int> gWaterInFlight{ 0 };      // water-only rebuilds queued or running (capped: they go ahead of view builds)
    std::atomic<long long> gWaterFullBuilds{ 0 }; // full chunk builds asked for by water (a node without its water cache)
    struct WaterToken { WaterToken() { ++gWaterInFlight; } ~WaterToken() { --gWaterInFlight; } }; // held by a water job's closure (run or dropped)
    // The shared pool (#4978). jobsPtr is read lock-free, written under jobsM. jobsState: 0 open, 1 closing (WorldJobs_Shutdown is
    // joining the workers), 2 closed. Only an open state may create the pool, so a job running during the join cannot build a new one.
    std::atomic<JobSystem*> jobsPtr{ nullptr };
    std::atomic<int> jobsState{ 0 };
    std::mutex jobsM;

    std::unordered_map<uint64_t, Planetoid*> planetoidRegistry; // main thread only
    uint64_t nextPlanetoidId = 1;

    WorldStats stats;
    double generationStart = -1.0; // GetTime() when a (re)generation started; <0 once reported
    double buildMsTotal = 0.0, sampleMsTotal = 0.0;
    long buildCount = 0;

    JobSystem& Jobs() {
        if (JobSystem* p = jobsPtr.load(std::memory_order_acquire)) return *p;
        std::lock_guard<std::mutex> lock(jobsM);
        if (JobSystem* p = jobsPtr.load(std::memory_order_acquire)) return *p;
        if (jobsState.load() != 0) { fprintf(stderr, "WorldJobs() after WorldJobs_Shutdown(): the pool is closed (#4978)\n"); std::abort(); }
        JobSystem* np = new JobSystem();
        np->setBackgroundFrom(kBackgroundPriority); // ring builds are background (#296)
        jobsPtr.store(np, std::memory_order_release);
        return *np;
    }
}

JobSystem& WorldJobs() { return Jobs(); }
// (#4978) A worker still running a tree-tile job read the function-local static CaveCache (voxel.cpp Caves()) while exit()
// destroyed it. The pool is constant-initialised, so it was destroyed after that static. Called at the end of main, with the
// statics alive: queued jobs are dropped, running ones finish, the workers are joined. The state turns closing before the join and
// jobsPtr stays set until it ends: a running job that calls WorldJobs() gets the pool being destroyed (its submits are dropped,
// ParallelParts then runs every part on the caller) and never builds a second pool.
void WorldJobs_Shutdown() {
    JobSystem* p;
    {
        std::lock_guard<std::mutex> lock(jobsM);
        if (jobsState.load() != 0) return; // already closing or closed
        p = jobsPtr.load();
        jobsState.store(p ? 1 : 2);
    }
    if (!p) return;
    delete p; // joins the workers
    std::lock_guard<std::mutex> lock(jobsM);
    jobsPtr.store(nullptr, std::memory_order_release);
    jobsState.store(2);
}
bool WorldJobs_Closed() { return jobsState.load() == 2 && jobsPtr.load() == nullptr; }
void WorldJobs_ReopenForTests() { std::lock_guard<std::mutex> lock(jobsM); if (jobsState.load() == 2) jobsState.store(0); }

// ---------------------------------------------------------------------------------------------
// Planetoid
// ---------------------------------------------------------------------------------------------

Planetoid::Planetoid(std::string name, DVec3 wp, Vector3 rotation, float scale, unsigned int seed_, float radius_)
    : Object("planetoid", name, wp.toFloat(), rotation, WHITE, scale),
      id(nextPlanetoidId++), seed(seed_), radius(radius_),
      field(std::make_shared<PlanetoidField>(seed_, radius_)),
      edits(std::make_shared<TerrainDeltas>()) {
    worldPos = wp;
    hasWorldPos = true;
    surfaceGravity = AutoSurfaceGravity(BodyKind::Asteroid, radius_ * scale); // generateWorld may override
    gravityRadius = radius_ * scale * PlanetoidField::MEAN_SURFACE;         // the terrain's mean surface
    // Smallest level whose 2x2x2 root nodes (coords -1..0) cover the body plus room for added material.
    while (kVoxelSize * (float)(CHUNK_SIZE << rootLevel) < radius + 24.0f) rootLevel++;
    planetoidRegistry[id] = this;
    auto small = std::const_pointer_cast<DensityField>(field); // (#2788) no worker has the field yet
    if (auto* pf = dynamic_cast<PlanetoidField*>(small.get())) { pf->oreSeed = seed_; pf->bodyName = name; }
}

Planetoid::~Planetoid() { EraseEditBatchesIf([this](const EditBatchRec& b) { return b.body == id; }); planetoidRegistry.erase(id); }

Planetoid::Planetoid(std::string name, DVec3 wp, std::shared_ptr<const EmptyField> empty, float radius_)
    : Object("vehicle", name, wp.toFloat(), { 0, 0, 0 }, WHITE, 1.0f),
      id(nextPlanetoidId++), seed(0), radius(radius_), field(empty), edits(std::make_shared<TerrainDeltas>()) {
    worldPos = wp;
    hasWorldPos = true;
    surfaceGravity = 0.0f;
    gravityRadius = 1.0f;
    vehicle = true;
    while (kVoxelSize * (float)(CHUNK_SIZE << rootLevel) < radius + 4.0f) rootLevel++;
    planetoidRegistry[id] = this;
}

Planetoid::Planetoid(std::string name, DVec3 wp, std::shared_ptr<const TerrainField> terrain)
    : Object("terrain", name, wp.toFloat(), { 0, 0, 0 }, WHITE, 1.0f),
      id(nextPlanetoidId++), seed(0), radius(1e9f), field(terrain), edits(std::make_shared<TerrainDeltas>()) {
    worldPos = wp;
    hasWorldPos = true;
    flat = true;
    minHeight = terrain->minHeight;
    maxHeight = terrain->maxHeight;
    rootLevel = 4 + kVoxelShift; // 512 m root tiles, a 5x5 grid around the camera (~1.3 km view range)
    planetoidRegistry[id] = this;
}

Planetoid* Planetoid::find(uint64_t id) {
    auto it = planetoidRegistry.find(id);
    return it == planetoidRegistry.end() ? nullptr : it->second;
}

// A body's fingerprint samples: the CPU density field at fixed directions and heights. (#2735) On a server the 294 samples
// of the planet took 28-46 s (up to 2.4 s one sample; -O1 sandbox), held the main thread in every join's Hello and outlasted
// the client's 10 s connect timeout. The field never changes (edits are apart), so they are taken once per field and kept;
// WorldFingerprint_Warm takes them on a worker before anyone joins.
namespace {
using FieldPtr = decltype(Planetoid::field);
struct FingerprintSamples { std::weak_ptr<const FieldPtr::element_type> field; bool flat = false; std::vector<float> d; };
std::mutex gFingerprintMutex;
std::vector<FingerprintSamples> gFingerprintCache;
std::future<void> gFingerprintWarm;
bool gFingerprintWarmExpected = false; // (#2824) not started yet (the world is still loading)

std::vector<float> TakeFingerprintSamples(const FieldPtr& field, bool flat) {
    // Heights where the surface is: around sea level (planets, moons), else through the outer half (asteroids).
    const float sea = field->seaLevelRadius(), top = field->maxRadius();
    const float heights[3] = { sea > 0.0f ? sea - 40.0f : top * 0.5f, sea > 0.0f ? sea + 15.0f : top * 0.75f, sea > 0.0f ? sea + 150.0f : top * 0.95f };
    // (#1905) Directions from integer lattice points (every primitive one in [-2, 2]^3: 98), normalised with sqrtf, which
    // IEEE rounds exactly: the same bits on every platform. The old Fibonacci sphere took them from cosf/sinf, whose
    // last bits differ between the C libraries (MinGW, glibc), so a Windows client and a Linux server could sample
    // different points before the terrain was even asked.
    auto gcd = [](int a, int b) { a = std::abs(a); b = std::abs(b); while (b) { const int t = a % b; a = b; b = t; } return a; };
    std::vector<Vector3> at;
    for (int x = -2; x <= 2; ++x) for (int y = -2; y <= 2; ++y) for (int z = -2; z <= 2; ++z) {
        if (gcd(gcd(x, y), z) != 1) continue; // the origin, and repeats like (2, 2, 0) of (1, 1, 0)
        const Vector3 dir = Vector3Normalize({ (float)x, (float)y, (float)z });
        for (float hgt : heights) at.push_back(Vector3Scale(dir, flat ? 0.0f : hgt));
    }
    // (#2824) On a few threads: each sample under ground builds the cave cells round it (nearly all of the warm-up's minutes),
    // and the directions are too far apart to share them. Each value has its own slot, so the order stays; the field takes
    // concurrent samples (the mesh workers').
    std::vector<float> out(at.size());
    std::atomic<size_t> next{ 0 };
    auto work = [&] { for (size_t i; (i = next++) < at.size();) out[i] = field->baseDensity(at[i]); };
    std::vector<std::future<void>> helpers;
    for (unsigned t = 1; t < std::min(4u, (unsigned)(CpuThreads() / 2)); ++t) helpers.push_back(std::async(std::launch::async, work));
    work();
    for (std::future<void>& h : helpers) h.get();
    return out;
}
std::vector<float> FingerprintSamplesOf(const FieldPtr& field, bool flat) {
    {
        std::lock_guard<std::mutex> lock(gFingerprintMutex);
        for (const FingerprintSamples& c : gFingerprintCache) if (c.flat == flat && c.field.lock() == field) return c.d;
    }
    std::vector<float> d = TakeFingerprintSamples(field, flat);
    std::lock_guard<std::mutex> lock(gFingerprintMutex);
    gFingerprintCache.erase(std::remove_if(gFingerprintCache.begin(), gFingerprintCache.end(), [](const FingerprintSamples& c) { return c.field.expired(); }), gFingerprintCache.end());
    gFingerprintCache.push_back({ field, flat, d });
    return d;
}
}

void WorldFingerprint_ExpectWarm() { gFingerprintWarmExpected = true; }
bool WorldFingerprint_Ready() {
    return !gFingerprintWarmExpected && (!gFingerprintWarm.valid() || gFingerprintWarm.wait_for(std::chrono::seconds(0)) == std::future_status::ready);
}

void WorldFingerprint_Warm(const Scene& world) {
    gFingerprintWarmExpected = false;
    std::vector<std::pair<FieldPtr, bool>> fields;
    for (const auto& obj : world.objects)
        if (const auto* p = dynamic_cast<const Planetoid*>(obj.get()); p && NetId_Kind(p->netId) == NetKind::Body && p->field) fields.push_back({ p->field, p->flat });
    // (#2824) And the start: each join's SpawnRemote asks findSpawnDir on it, whose first call scores its spots (seconds at
    // -O1, on the main thread after the Welcome) and keeps the pick.
    FieldPtr start;
    unsigned int startSeed = 0;
    for (const auto& obj : world.objects)
        if (const auto* p = dynamic_cast<const Planetoid*>(obj.get())) { start = p->field; startSeed = p->seed; break; } // (the host's StartBody)
    const char* e = getenv("RAYLIBGAME_FINGERPRINT_HOLD"); // tests (#2824): a slow warm-up, held until this file exists
    const std::string hold = e ? e : "";
    gFingerprintWarm = std::async(std::launch::async, [fields, start, startSeed, hold]() {
        const auto t0 = std::chrono::steady_clock::now();
        for (int i = 0; !hold.empty() && i < 3000 && !std::filesystem::exists(hold); ++i) std::this_thread::sleep_for(std::chrono::milliseconds(100)); // (5 min at most)
        for (const auto& [f, flat] : fields) FingerprintSamplesOf(f, flat);
        if (const auto* pf = dynamic_cast<const PlanetField*>(start.get())) pf->findSpawnDir(startSeed);
        printf("server: the world fingerprint's samples took %.1f s (on a worker)\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    });
}

void WorldFingerprint_FinishWarm() { gFingerprintWarm = {}; } // (releasing a std::async future waits for its worker)

uint64_t WorldFingerprint(const Scene& world) {
    // FNV-1a over the seed and, per generated body, its id, kind and size plus the CPU density field sampled at fixed
    // directions and heights (no edits: that is what every machine regenerates from the seed). Float bits are hashed as is.
    if (gFingerprintWarm.valid()) gFingerprintWarm.wait(); // (a join before the warm-up is done: its samples, not a second take)
    uint64_t h = 1469598103934665603ull;
    auto mix = [&](const void* data, size_t n) { const uint8_t* b = (const uint8_t*)data; for (size_t i = 0; i < n; ++i) { h ^= b[i]; h *= 1099511628211ull; } };
    mix(&worldGen.lastSeed, sizeof(worldGen.lastSeed));
    for (const auto& obj : world.objects) {
        const auto* p = dynamic_cast<const Planetoid*>(obj.get());
        if (!p || NetId_Kind(p->netId) != NetKind::Body || !p->field) continue;
        mix(&p->netId, sizeof(p->netId));
        const int kind = (int)p->kind;
        mix(&kind, sizeof(kind));
        mix(&p->radius, sizeof(p->radius));
        for (const float d : FingerprintSamplesOf(p->field, p->flat)) mix(&d, sizeof(d));
    }
    return h;
}

Planetoid* Planetoid::findNet(uint64_t netId) {
    if (netId == 0) return nullptr;
    for (const auto& kv : planetoidRegistry) if (kv.second->netId == netId) return kv.second;
    return nullptr;
}

std::vector<Planetoid*> Planetoid::All() {
    std::vector<Planetoid*> out;
    for (const auto& kv : planetoidRegistry) out.push_back(kv.second);
    return out;
}

// The rotation of localTransform() (raymath's MatrixRotateXYZ) in double: world = R * (scale * local).
static void BodyRotationD(const Vector3& rotationDeg, double r[3][3]) {
    const double ax = -(double)rotationDeg.x * DEG2RAD, ay = -(double)rotationDeg.y * DEG2RAD, az = -(double)rotationDeg.z * DEG2RAD;
    const double cx = cos(ax), sx = sin(ax), cy = cos(ay), sy = sin(ay), cz = cos(az), sz = sin(az);
    // Rows of R are (m0, m4, m8), (m1, m5, m9), (m2, m6, m10) of MatrixRotateXYZ.
    r[0][0] = cz * cy;                 r[0][1] = sz * cy;                 r[0][2] = -sy;
    r[1][0] = cz * sy * sx - sz * cx;  r[1][1] = sz * sy * sx + cz * cx;  r[1][2] = cy * sx;
    r[2][0] = cz * sy * cx + sz * sx;  r[2][1] = sz * sy * cx - cz * sx;  r[2][2] = cy * cx;
}

static void BodyRotationDd(double rx, double ry, double rz, double r[3][3]);

// Plan 11 F1 (#667): RAYLIBGAME_FRAMES=1 builds a spinning body's rotation from its double spin angle (advanceBodies keeps
// phase + spin * time in double) instead of the float Euler `rotation` stored from it: float degrees near 360 step by
// 3.05e-5 deg, up to ~3 cm at Terra's surface, and frames/still saw the standing player jump 13-31 mm in single steps.
// The double angle is used while it is current - advanceBodies wrote `rotation` from it - and the float angles otherwise
// (a load, a script or a test set `rotation`).
// (The switch is Frames_On(), read on first use: frames.cpp.)
struct BodyAngles { double x, y, z; };
static BodyAngles AnglesOf(const Planetoid& p) {
    if (Frames_On() && p.spinAngleSet && (float)p.spinAngle[0] == p.rotation.x && (float)p.spinAngle[1] == p.rotation.y && (float)p.spinAngle[2] == p.rotation.z)
        return { p.spinAngle[0], p.spinAngle[1], p.spinAngle[2] };
    return { p.rotation.x, p.rotation.y, p.rotation.z };
}
static void BodyRotationOf(const Planetoid& p, double r[3][3]) { const BodyAngles a = AnglesOf(p); BodyRotationDd(a.x, a.y, a.z, r); }
// A rotation matrix (body-local -> world, rows of R) as raymath's Matrix, times a scale: MatrixRotateXYZ's layout.
static Matrix RotationMatrix(const double r[3][3], double s = 1.0) {
    return { (float)(r[0][0] * s), (float)(r[0][1] * s), (float)(r[0][2] * s), 0.0f,
             (float)(r[1][0] * s), (float)(r[1][1] * s), (float)(r[1][2] * s), 0.0f,
             (float)(r[2][0] * s), (float)(r[2][1] * s), (float)(r[2][2] * s), 0.0f,
             0.0f, 0.0f, 0.0f, 1.0f };
}

// The same rotation, cached per thread for the last body and angles: toLocal / toWorld run in hot loops (collision, tools,
// chunk jobs), and six double cos/sin a call would add up.
static const double (*BodyRotationCached(const Planetoid& p))[3] {
    thread_local const Planetoid* body = nullptr;
    thread_local BodyAngles rot{ NAN, NAN, NAN };
    thread_local double r[3][3];
    const BodyAngles a = AnglesOf(p);
    if (body != &p || rot.x != a.x || rot.y != a.y || rot.z != a.z) { body = &p; rot = a; BodyRotationDd(a.x, a.y, a.z, r); }
    return r;
}

// Render space <-> body-local in double (#1072): the float path (MatrixInvert(localTransform()), a float rotation applied to
// a translation ~60 km from the render origin) was off by mm to ~2 cm, and differently every step as the planet turned, so
// the player's collision - its solid test, push-out and ground probe, all sampling the density through toLocal - see-sawed
// while standing still and the camera bobbed. Now R^T (c - position) / scale with the rotation in double: the body's render
// position (a float) only changes its rounding when the render origin re-centres, so the samples hold still with the ground.
Vector3 Planetoid::toLocal(Vector3 world) const {
    const double (*r)[3] = BodyRotationCached(*this);
    const double dx = (double)world.x - position.x, dy = (double)world.y - position.y, dz = (double)world.z - position.z;
    const double inv = 1.0 / scale;
    return { (float)((r[0][0] * dx + r[1][0] * dy + r[2][0] * dz) * inv), (float)((r[0][1] * dx + r[1][1] * dy + r[2][1] * dz) * inv),
             (float)((r[0][2] * dx + r[1][2] * dy + r[2][2] * dz) * inv) };
}
Vector3 Planetoid::toWorld(Vector3 local) const {
    const double (*r)[3] = BodyRotationCached(*this);
    const double s = scale, lx = local.x, ly = local.y, lz = local.z;
    return { (float)(position.x + (r[0][0] * lx + r[0][1] * ly + r[0][2] * lz) * s), (float)(position.y + (r[1][0] * lx + r[1][1] * ly + r[1][2] * lz) * s),
             (float)(position.z + (r[2][0] * lx + r[2][1] * ly + r[2][2] * lz) * s) };
}

double SecondsToSunElevation(const Planetoid& body, Vector3 localPoint, Vector3 sunDir, float elevDeg, bool rising) {
    const Vector3 s = body.spin;
    const double rate = std::max({ fabs((double)s.x), fabs((double)s.y), fabs((double)s.z) });
    const double len = sqrt((double)localPoint.x * localPoint.x + (double)localPoint.y * localPoint.y + (double)localPoint.z * localPoint.z);
    if (rate < 1e-9 || len < 1e-6) return -1.0;
    const double period = 360.0 / rate;
    const double ux = localPoint.x / len, uy = localPoint.y / len, uz = localPoint.z / len;
    const double sl = sqrt((double)sunDir.x * sunDir.x + (double)sunDir.y * sunDir.y + (double)sunDir.z * sunDir.z);
    auto elevation = [&](double t) { // degrees, after t more seconds of spin
        const Vector3 rot = { (float)fmod(body.rotation.x + s.x * t, 360.0), (float)fmod(body.rotation.y + s.y * t, 360.0), (float)fmod(body.rotation.z + s.z * t, 360.0) };
        double r[3][3];
        BodyRotationD(rot, r);
        const double wx = r[0][0] * ux + r[0][1] * uy + r[0][2] * uz, wy = r[1][0] * ux + r[1][1] * uy + r[1][2] * uz, wz = r[2][0] * ux + r[2][1] * uy + r[2][2] * uz;
        const double d = (wx * sunDir.x + wy * sunDir.y + wz * sunDir.z) / std::max(sl, 1e-9);
        return asin(std::clamp(d, -1.0, 1.0)) * RAD2DEG;
    };
    const int n = 2880; // 30 s steps on a one-hour day
    double t0 = 0.0, e0 = elevation(0.0);
    for (int i = 1; i <= n; ++i) {
        const double t1 = period * i / n, e1 = elevation(t1);
        const bool crosses = (e0 - elevDeg) * (e1 - elevDeg) <= 0.0 && e0 != e1 && (rising ? e1 > e0 : e1 < e0);
        if (crosses && i > 1) { // (not the sample we start on: "dawn" pressed at dawn goes to the next one)
            double a = t0, b = t1;
            for (int k = 0; k < 40; ++k) { const double m = 0.5 * (a + b); if ((elevation(a) - elevDeg) * (elevation(m) - elevDeg) <= 0.0) b = m; else a = m; }
            return 0.5 * (a + b);
        }
        t0 = t1; e0 = e1;
    }
    return -1.0;
}

namespace {
    const Planetoid* NearestBody(const Scene& world, Vector3& local) {
        const Planetoid* best = nullptr;
        float bestGap = 1e30f;
        for (const auto& obj : world.objects) {
            const auto* p = dynamic_cast<const Planetoid*>(obj.get());
            if (!p || p->vehicle) continue;
            const Vector3 l = p->toLocal(world.camera.position);
            const float gap = Vector3Length(l) - p->radius;
            if (gap < bestGap) { bestGap = gap; best = p; local = l; }
        }
        return best;
    }
}

double SecondsToSunElevationAtCamera(const Scene& world, float elevDeg, bool rising) {
    Vector3 local{};
    const Planetoid* p = NearestBody(world, local);
    return p ? SecondsToSunElevation(*p, local, world.sunDirection, elevDeg, rising) : -1.0;
}

double BodyDaySeconds(const Scene& world) {
    Vector3 local{};
    const Planetoid* p = NearestBody(world, local);
    if (!p) return 0.0;
    const double rate = std::max({ fabs((double)p->spin.x), fabs((double)p->spin.y), fabs((double)p->spin.z) });
    return rate > 1e-9 ? 360.0 / rate : 0.0;
}

double BodyHourSeconds(const Scene& world) { return BodyDaySeconds(world) / 24.0; }

float SunElevationAtCamera(const Scene& world) {
    Vector3 local{};
    const Planetoid* p = NearestBody(world, local);
    if (!p || Vector3Length(local) < 1e-3f) return 0.0f;
    const Vector3 up = p->dirToWorld(Vector3Normalize(local));
    return asinf(std::clamp(Vector3DotProduct(up, Vector3Normalize(world.sunDirection)), -1.0f, 1.0f)) * RAD2DEG;
}

DVec3 Planetoid::toWorldD(const DVec3& l) const {
    double r[3][3];
    BodyRotationOf(*this, r);
    const double s = scale;
    return worldPos + DVec3((r[0][0] * l.x + r[0][1] * l.y + r[0][2] * l.z) * s,
                            (r[1][0] * l.x + r[1][1] * l.y + r[1][2] * l.z) * s,
                            (r[2][0] * l.x + r[2][1] * l.y + r[2][2] * l.z) * s);
}

DVec3 Planetoid::toLocalD(const DVec3& w) const {
    double r[3][3];
    BodyRotationOf(*this, r);
    const DVec3 d = w - worldPos;
    const double inv = 1.0 / scale;
    return DVec3((r[0][0] * d.x + r[1][0] * d.y + r[2][0] * d.z) * inv,  // R is orthonormal: R^-1 = R^T
                 (r[0][1] * d.x + r[1][1] * d.y + r[2][1] * d.z) * inv,
                 (r[0][2] * d.x + r[1][2] * d.y + r[2][2] * d.z) * inv);
}

Vector3 Planetoid::toLocalOf(const DVec3& worldAbs, const DVec3& renderOrigin) const {
    if (Frames_On()) return toLocalD(worldAbs).toFloat();
    return toLocal((worldAbs - renderOrigin).toFloat());
}

DVec3 Planetoid::toLocalRenderD(Vector3 renderPos, const DVec3& renderOrigin) const {
    if (Frames_On()) return toLocalD(renderOrigin + DVec3(renderPos));
    return DVec3(toLocal(renderPos));
}

// Places a body's chunks in render space. Rotation and scale act on chunk-local vertices (small
// numbers), so float is fine there; the translation is the chunk origin's render-space position,
// computed in double so chunks far from the body centre neither jitter nor open seams as the
// camera moves. Built once per body per pass (the trigonometry is shared by every chunk).
namespace {
    struct ChunkPlacer {
        Matrix rs;
        double r[3][3];
        DVec3 offset;  // body position - render origin
        double s;
        ChunkPlacer(const Planetoid& p, const DVec3& renderOrigin)
            : rs(MatrixMultiply(MatrixScale(p.scale, p.scale, p.scale), MatrixRotateXYZ({ DEG2RAD * p.rotation.x, DEG2RAD * p.rotation.y, DEG2RAD * p.rotation.z }))),
              offset(p.worldPos - renderOrigin), s(p.scale) {
            BodyRotationOf(p, r);
            if (Frames_On()) rs = RotationMatrix(r, p.scale); // (#667) the vertices turned by the same double pose as the translation
        }
        Matrix model(const NodeKey& key) const { const Vector3 o = key.origin(); return modelAt(DVec3(o)); }
        Matrix modelAt(const DVec3& o) const {
            Matrix m = rs;
            m.m12 = (float)(offset.x + (r[0][0] * o.x + r[0][1] * o.y + r[0][2] * o.z) * s);
            m.m13 = (float)(offset.y + (r[1][0] * o.x + r[1][1] * o.y + r[1][2] * o.z) * s);
            m.m14 = (float)(offset.z + (r[2][0] * o.x + r[2][1] * o.y + r[2][2] * o.z) * s);
            return m;
        }
        // The same placement for the terrain arena's GPU culling pass (chunk_cull.comp).
        ArenaBody arena(float texScale) const {
            ArenaBody b;
            for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) b.rot[i * 3 + j] = r[i][j];
            b.scale = s;
            b.offset[0] = offset.x; b.offset[1] = offset.y; b.offset[2] = offset.z;
            b.rs = rs;
            b.texPeriod = TexOriginPeriod(texScale); // (#5241) long wrap for fragMacro; lighting.vs re-folds fragTexPos
            return b;
        }
    };
}

Matrix Planetoid::localModel(const DVec3& anchorLocal, const DVec3& renderOrigin) const {
    return ChunkPlacer(*this, renderOrigin).modelAt(anchorLocal);
}

Matrix Planetoid::chunkModel(const Chunk& chunk, const DVec3& renderOrigin) const {
    return ChunkPlacer(*this, renderOrigin).model(chunk.key);
}

VoxelMaterial Planetoid::materialAt(Vector3 local) const {
    if (edits) { const int m = edits->materialAt(local); if (m >= 0) return (VoxelMaterial)m; }
    return field->material(local, field->baseDensity(local));
}

VoxelMaterial Planetoid::materialAt(Vector3 local, Vector3 normal) const {
    if (edits) { const int m = edits->materialAt(local); if (m >= 0) return (VoxelMaterial)m; }
    if (Vector3LengthSqr(normal) < 1e-6f) return field->material(local, field->baseDensity(local));
    // #636: material() assumes level ground (fallbackUp), so on a cliff the crosshair (and the dig yield) said grass or
    // gravel where the mesh, picked with its real normal, draws rock.
    return field->materialLod(local, field->baseDensity(local), 0.0f, Vector3Normalize(normal));
}

float Planetoid::densityAt(Vector3 local) const {
    densityCalls.fetch_add(1, std::memory_order_relaxed); // (#768)
    return field->density(local, edits.get());
}

// BodyRotationD with double angles (deg): r maps body-local into world (dirToWorld's matrix). (#872)
static void BodyRotationDd(double rx, double ry, double rz, double r[3][3]) {
    const double ax = -rx * DEG2RAD, ay = -ry * DEG2RAD, az = -rz * DEG2RAD;
    const double cx = cos(ax), sx = sin(ax), cy = cos(ay), sy = sin(ay), cz = cos(az), sz = sin(az);
    r[0][0] = cz * cy;                 r[0][1] = sz * cy;                 r[0][2] = -sy;
    r[1][0] = cz * sy * sx - sz * cx;  r[1][1] = sz * sy * sx + cz * cx;  r[1][2] = cy * sx;
    r[2][0] = cz * sy * cx + sz * sx;  r[2][1] = sz * sy * cx - cz * sx;  r[2][2] = cy * cx;
}

// Omega (rad/s, world) of a body with these Euler angles turning at `spin` deg/s: the skew part of dR/dt * R^T, dR/dt
// by a central difference over +-1 ms of the angles, all in double (#872: the float quaternion route, 2 acos(w) with w
// within 4e-7 of 1, lost up to 1.5% for bodies spinning about several axes).
static DVec3 AngularVelocityD(Vector3 rotation, Vector3 spin) {
    constexpr double h = 1e-3;
    double r0[3][3], rp[3][3], rm[3][3];
    BodyRotationDd(rotation.x, rotation.y, rotation.z, r0);
    BodyRotationDd(rotation.x + (double)spin.x * h, rotation.y + (double)spin.y * h, rotation.z + (double)spin.z * h, rp);
    BodyRotationDd(rotation.x - (double)spin.x * h, rotation.y - (double)spin.y * h, rotation.z - (double)spin.z * h, rm);
    double w[3][3] = {};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            for (int k = 0; k < 3; ++k) w[i][j] += (rp[i][k] - rm[i][k]) / (2.0 * h) * r0[j][k];
    return DVec3{ 0.5 * (w[2][1] - w[1][2]), 0.5 * (w[0][2] - w[2][0]), 0.5 * (w[1][0] - w[0][1]) };
}

void BodyRotationFromAngles(double rx, double ry, double rz, double r[3][3]) { BodyRotationDd(rx, ry, rz, r); }
DVec3 BodyAngularVelocity(Vector3 rotationDeg, Vector3 spinDegPerS) { return AngularVelocityD(rotationDeg, spinDegPerS); }

// Plan 11 (frames.h, #667): a body's orientation (rows: body-local -> world) and angular velocity (world, rad/s) in double,
// from the double spin angle while it is current (whatever RAYLIBGAME_FRAMES says: only frame code asks for this).
void BodyRotationAndSpin(const Planetoid& p, double r[3][3], DVec3& omega) {
    const bool current = p.spinAngleSet && (float)p.spinAngle[0] == p.rotation.x && (float)p.spinAngle[1] == p.rotation.y && (float)p.spinAngle[2] == p.rotation.z;
    const double ax = current ? p.spinAngle[0] : p.rotation.x, ay = current ? p.spinAngle[1] : p.rotation.y, az = current ? p.spinAngle[2] : p.rotation.z;
    BodyRotationDd(ax, ay, az, r);
    if (p.spin.x == 0.0f && p.spin.y == 0.0f && p.spin.z == 0.0f) { omega = DVec3{ 0, 0, 0 }; return; }
    omega = AngularVelocityD(p.rotation, p.spin);
}

Vector3 Planetoid::surfaceVelocity(Vector3 renderPoint) const {
    // The body's own motion (orbit) plus its spin: omega x (point - centre), omega taken as a vector (differentiating
    // positions in float lost ~0.4 m/s at 60 km), in double (#872).
    if (spin.x == 0.0f && spin.y == 0.0f && spin.z == 0.0f) return linearVelocity;
    const DVec3 w = AngularVelocityD(rotation, spin);
    const double dx = (double)renderPoint.x - position.x, dy = (double)renderPoint.y - position.y, dz = (double)renderPoint.z - position.z;
    return Vector3Add(linearVelocity, Vector3{ (float)(w.y * dz - w.z * dy), (float)(w.z * dx - w.x * dz), (float)(w.x * dy - w.y * dx) });
}

bool SurfaceVelocity_SelfTest() { // (#872) every orientation and spin: omega x r against the motion of a surface point
    uint32_t rng = 777; auto rnd = [&rng] { rng = rng * 1664525u + 1013904223u; return (rng >> 8) / 16777216.0f; };
    double worst = 0.0, worstY = 0.0, worstFrame = 0.0;
    for (int i = 0; i < 1000; ++i) {
        const Vector3 rot = { rnd() * 360.0f, rnd() * 360.0f, rnd() * 360.0f };
        const bool yOnly = i < 500;
        const Vector3 spin = yOnly ? Vector3{ 0, 0.004f + 0.02f * rnd(), 0 } : Vector3{ (rnd() - 0.5f) * 2.0f, (rnd() - 0.5f) * 2.0f, (rnd() - 0.5f) * 2.0f };
        const double L[3] = { (rnd() - 0.5) * 2.0, (rnd() - 0.5) * 2.0, (rnd() - 0.5) * 2.0 };
        const double len = sqrt(L[0] * L[0] + L[1] * L[1] + L[2] * L[2]);
        auto worldAt = [&](double t, double out[3]) { // the surface point (59 km out) at time t, the angles advanced by spin * t
            double m[3][3];
            BodyRotationDd(rot.x + spin.x * t, rot.y + spin.y * t, rot.z + spin.z * t, m);
            for (int a = 0; a < 3; ++a) out[a] = (m[a][0] * L[0] + m[a][1] * L[1] + m[a][2] * L[2]) / len * 59000.0;
        };
        double a[3], b[3], c[3];
        worldAt(-0.01, a); worldAt(0.01, b); worldAt(0.0, c);
        const DVec3 w = AngularVelocityD(rot, spin);
        const double v[3] = { w.y * c[2] - w.z * c[1], w.z * c[0] - w.x * c[2], w.x * c[1] - w.y * c[0] };
        const double ref[3] = { (b[0] - a[0]) / 0.02, (b[1] - a[1]) / 0.02, (b[2] - a[2]) / 0.02 };
        const double rl = sqrt(ref[0] * ref[0] + ref[1] * ref[1] + ref[2] * ref[2]);
        const double err = sqrt((v[0] - ref[0]) * (v[0] - ref[0]) + (v[1] - ref[1]) * (v[1] - ref[1]) + (v[2] - ref[2]) * (v[2] - ref[2])) / std::max(rl, 1e-9);
        if (yOnly) worstY = std::max(worstY, err); else worst = std::max(worst, err);
        // the frame: BodyRotationDd is dirToWorld's matrix (the body's real local -> world)
        double r[3][3]; BodyRotationD(rot, r); double m[3][3]; BodyRotationDd(rot.x, rot.y, rot.z, m);
        for (int x = 0; x < 3; ++x) for (int y = 0; y < 3; ++y) worstFrame = std::max(worstFrame, fabs(r[x][y] - m[x][y]));
    }
    const bool ok = worst < 1e-3 && worstY < 1e-3 && worstFrame < 1e-9;
    printf("bench: surface velocity: worst error %.5f%% (spin about Y), %.5f%% (about all three axes) over 500 orientations each; frame %.1e: %s\n",
           worstY * 100.0, worst * 100.0, worstFrame, ok ? "PASS" : "FAIL");
    return ok;
}

// Directions only rotate (no translation): transforming two points and subtracting lost ~0.2 deg in
// float with the body centre tens of km from the render origin (hundreds of metres on the surface).
Vector3 Planetoid::dirToLocal(Vector3 worldDir) const {
    double r[3][3];
    BodyRotationOf(*this, r);
    const Vector3 d = worldDir;
    return Vector3Normalize({ (float)(r[0][0] * d.x + r[1][0] * d.y + r[2][0] * d.z),
                              (float)(r[0][1] * d.x + r[1][1] * d.y + r[2][1] * d.z),
                              (float)(r[0][2] * d.x + r[1][2] * d.y + r[2][2] * d.z) });
}

Vector3 Planetoid::dirToWorld(Vector3 localDir) const {
    double r[3][3];
    BodyRotationOf(*this, r);
    const Vector3 d = localDir;
    return Vector3Normalize({ (float)(r[0][0] * d.x + r[0][1] * d.y + r[0][2] * d.z),
                              (float)(r[1][0] * d.x + r[1][1] * d.y + r[1][2] * d.z),
                              (float)(r[2][0] * d.x + r[2][1] * d.y + r[2][2] * d.z) });
}

Quaternion Planetoid::rotationQuat() const {
    if (!Frames_On()) return QuaternionFromMatrix(MatrixRotateXYZ({ DEG2RAD * rotation.x, DEG2RAD * rotation.y, DEG2RAD * rotation.z }));
    double r[3][3];
    BodyRotationOf(*this, r); // (#667) the double pose: a grounded player's view turns with it step by step, unquantised
    return QuaternionFromMatrix(RotationMatrix(r));
}

bool Planetoid::useFarSphere(const RenderContext& ctx) const {
    if (!farSphere || !ctx.farShader || !farSphere->isReady()) return false;
    return Vector3Distance(position, ctx.cameraPos) / std::max(1.0f, lodSettings.zoom) > kFarSphereRadii * radius * scale;
}

// (#3564) Delta fold threshold: base cells / 64, clamped to [32, 1024]. Town plots fold at 32, mega plots at 1024.
constexpr int kGrassCompactMin = 32, kGrassCompactMax = 1024;
constexpr int kGrassIdleFoldMaxBase = 16384; // (#3564) cells: larger plots fold only past GrassCompactLimit (compact() copies the base)
constexpr int kGrassBaseCellsPerSync = 4096; // (#6693) cells: base-build budget per sync, spread over syncs
static int GrassCompactLimit(const GrassPlotState& st) {
    const int n = st.cells.base ? (int)st.cells.base->size() : 0;
    return std::max(kGrassCompactMin, std::min(kGrassCompactMax, n / 64));
}
static int gGrassCompacts = 0; // (#3564) in-apply folds run by SyncGrassBlockers

static bool GrassSmallBase(const GrassPlotState& st) { return !st.cells.base || (int)st.cells.base->size() <= kGrassIdleFoldMaxBase; }

static void GrassBuildBase(const Plot& pl, GrassPlotState& st) {
    std::unordered_set<Int3> cellsSet, solidSet, fullSet;
    for (const auto& kv : pl.cells) {
        cellsSet.insert(kv.first);
        if (PartBlocksSky(pl.parts[kv.second.part])) {
            solidSet.insert(kv.first);
            if (kv.second.shape.full) fullSet.insert(kv.first);
        }
        const Int3 c = kv.first;
        st.radius = std::max(st.radius, sqrtf((float)(c.x * c.x + c.y * c.y + c.z * c.z)) * kCellSize + kCellSize);
    }
    st.cells.base = std::make_shared<const std::unordered_set<Int3>>(std::move(cellsSet));
    st.solid.base = std::make_shared<const std::unordered_set<Int3>>(std::move(solidSet));
    st.full.base = std::make_shared<const std::unordered_set<Int3>>(std::move(fullSet));
    st.cells.delta.clear(); st.cells.nAdded = 0;
    st.solid.delta.clear(); st.solid.nAdded = 0;
    st.full.delta.clear(); st.full.nAdded = 0;
}

GrassBlockerStats& GrassBlocker_Stats() { static GrassBlockerStats s; return s; } // (#3564)

// #830: when parts were placed or removed, the grass scatter gets the body's new part cells and the chunks under the
// changes are rebuilt (their grass redone). One remesh per changed plot, over the changed cells' extent.
static void SyncGrassBlockers(Planetoid& p) {
    bool changed = false;
    for (const auto& pl : p.plots->plots) changed = changed || !pl->changedCells.empty();
    // (#6693) Collect pending bases before building any: a plot with cells but no base in any of the three sets.
    std::vector<const Plot*> pending;
    for (const auto& pl : p.plots->plots) {
        if (pl->cells.empty()) continue;
        auto it = p.grassStates.find(pl->id);
        if (it == p.grassStates.end() || (!it->second.cells.base && !it->second.solid.base && !it->second.full.base)) pending.push_back(pl.get());
    }
    const bool hadPendingBases = !pending.empty();
    std::stable_sort(pending.begin(), pending.end(), [](const Plot* a, const Plot* b) {
        const double da = a->origin.x * a->origin.x + a->origin.y * a->origin.y + a->origin.z * a->origin.z;
        const double db = b->origin.x * b->origin.x + b->origin.y * b->origin.y + b->origin.z * b->origin.z;
        return da < db;
    });
    std::unordered_set<uint32_t> builtBase;
    {
        long total = 0;
        for (const Plot* pl : pending) {
            if (!builtBase.empty() && total + (long)pl->cells.size() > kGrassBaseCellsPerSync) break; // budget: at least one, nearest first
            GrassBuildBase(*pl, p.grassStates[pl->id]);
            builtBase.insert(pl->id);
            total += (long)pl->cells.size();
        }
    }
    if (!changed && !hadPendingBases) {
        // (#3564) Idle frame: fold leftover deltas into the base. No publish: held snapshots are immutable.
        bool pendingFold = false;
        for (const auto& kv : p.grassStates)
            if (GrassSmallBase(kv.second) && (!kv.second.cells.delta.empty() || !kv.second.solid.delta.empty() || !kv.second.full.delta.empty())) { pendingFold = true; break; }
        if (!pendingFold) return;
        PROFILE_SCOPE("grass blockers");
        for (auto& kv : p.grassStates)
            if (GrassSmallBase(kv.second)) { kv.second.cells.compact(); kv.second.solid.compact(); kv.second.full.compact(); }
        return;
    }
    PROFILE_SCOPE("grass blockers");
    // (#3564) apply: O(changed) per edit, not O(plot)
    std::unordered_set<uint32_t> processed;
    for (const auto& pl : p.plots->plots) {
        if (pl->changedCells.empty()) continue;
        if (builtBase.count(pl->id)) { processed.insert(pl->id); continue; } // (#6693) base already holds current cells: no re-apply
        auto it = p.grassStates.find(pl->id);
        if (it == p.grassStates.end() || (!it->second.cells.base && !it->second.solid.base && !it->second.full.base)) continue; // (#6693) deferred base: leave changedCells
        GrassPlotState& st = it->second;
        GrassBlocker_Stats().grassBlockerCells += (long)pl->changedCells.size(); // (#3564) cells applied, not the whole plot
        for (const Int3 c : pl->changedCells) {
            const auto it2 = pl->cells.find(c); // the CURRENT cells map and parts: O(1)
            const bool present = it2 != pl->cells.end();
            const bool blk = present && PartBlocksSky(pl->parts[it2->second.part]);
            st.cells.set(c, present); st.solid.set(c, blk); st.full.set(c, blk && it2->second.shape.full);
            if (present) st.radius = std::max(st.radius, sqrtf((float)(c.x * c.x + c.y * c.y + c.z * c.z)) * kCellSize + kCellSize);
        }
        // (#3564) at most one fold per plot per sync, after every changed cell is applied
        if ((int)st.cells.delta.size() >= GrassCompactLimit(st)) { ++gGrassCompacts; st.cells.compact(); st.solid.compact(); st.full.compact(); }
        processed.insert(pl->id);
    }
    // (#3564) publish: shared immutable bases, copied deltas
    ++GrassBlocker_Stats().grassBlockerRebuilds; // (#3564) one snapshot publish (the cells it applied are counted above)
    auto snap = std::make_shared<GrassBlockers>();
    for (const auto& pl : p.plots->plots) {
        auto it = p.grassStates.find(pl->id);
        if (it == p.grassStates.end()) continue; // (#6693) stateless plots get no base build here
        if (pl->changedCells.empty() && GrassSmallBase(it->second)
            && (!it->second.cells.delta.empty() || !it->second.solid.delta.empty() || !it->second.full.delta.empty()))
            { it->second.cells.compact(); it->second.solid.compact(); it->second.full.compact(); } // (#3564)
        if (pl->cells.empty()) continue; // as the old loop did (line 603)
        GrassBlockPlot g;
        g.origin = pl->origin; g.east = pl->east; g.up = pl->up; g.north = pl->north;
        g.cells = it->second.cells; g.solid = it->second.solid; g.full = it->second.full; // (#908) solid: roofs shade the ground
        g.radius = it->second.radius; // grow-only bound
        snap->push_back(std::move(g));
    }
    Grass_SetBlockers(static_cast<const DensityField*>(p.field.get()), snap);
    for (const auto& pl : p.plots->plots) {
        if (pl->changedCells.empty() || !processed.count(pl->id)) continue; // (#6693) remesh only processed plots
        Vector3 lo{ 1e30f, 1e30f, 1e30f }, hi{ -1e30f, -1e30f, -1e30f };
        for (const Int3& c : pl->changedCells) {
            const Vector3 at = pl->toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize });
            lo = Vector3Min(lo, at); hi = Vector3Max(hi, at);
        }
        pl->changedCells.clear();
        ++GrassBlocker_Stats().grassBlockerRemeshes; // (#3564) one remesh per changed plot
        RequestRemesh(p, Vector3Scale(Vector3Add(lo, hi), 0.5f), 0.5f * Vector3Distance(lo, hi) + kCellSize + 8.0f, 1.0f); // (#908) +8 m: the ground under a roof (its sky)
    }
}

// (#2581) Translucent ground (a spell's mana field, ChunkMeshData::trans*): one translucent-queue item per node that has
// some, drawn with the parts shader in its field mode (parts.fs `translucent` 2: fresnel rim, glow, a slow pattern, fading
// out 100-150 m off). Not a node fading out (#243): its replacement draws the field. Casts no shadow (not in the depth pass).
static void SubmitTranslucentGround(const Planetoid& p, const RenderContext& ctx, const ChunkPlacer& placer) {
    const Vector3 c = (p.worldPos - ctx.renderOrigin).toFloat();
    const float scale = p.scale;
    const std::array<float, 4> occluder = { c.x, c.y, c.z, (p.kind == BodyKind::Planet || p.kind == BodyKind::Moon) ? std::max(0.0f, p.radius - 60.0f) * scale : 0.0f };
    const double now = SimTime(); // (#2840) the dissolve runs on game time (Chunk::transFadeT0)
    // fade: 1 for a standing field, falling to 0 while an expired one dissolves (#2775, parts.fs fieldFade).
    auto submit = [&](const Mesh& mesh, const Matrix& model, Vector3 centre, float fade) {
        const Shader shader = *ctx.partShader;
        const int occluderLoc = ctx.partOccluderLoc;
        const std::function<void(Shader&)> bind = ctx.bindSunLighting;
        int* calls = ctx.drawCalls;
        Translucent_Submit(Vector3DistanceSqr(centre, ctx.cameraPos), [mesh, shader, occluderLoc, occluder, bind, model, calls, fade] {
            static Material material = LoadMaterialDefault();
            Shader sh = shader;
            material.shader = sh;
            rlEnableShader(sh.id);
            Translucent_BindOnce(bind, sh);
            SetShaderValue(sh, occluderLoc, occluder.data(), SHADER_UNIFORM_VEC4);
            const int field = 2, off = 0;
            const ManaDrift drift = ManaDriftAt(GetTime());
            const float whole = 1.0f;
            static UniformLocs<4> cache; // (#4854)
            const int* locs = cache.get(sh, { "translucent", "fieldFade", "driftInner", "driftOuter" });
            const int loc = locs[0], fadeLoc = locs[1];
            SetShaderValue(sh, locs[2], drift.inner.data(), SHADER_UNIFORM_VEC3);
            SetShaderValue(sh, locs[3], drift.outer.data(), SHADER_UNIFORM_VEC3);
            SetShaderValue(sh, fadeLoc, &fade, SHADER_UNIFORM_FLOAT);
            SetShaderValue(sh, loc, &field, SHADER_UNIFORM_INT);
            DrawMesh(mesh, material, model);
            SetShaderValue(sh, loc, &off, SHADER_UNIFORM_INT);
            SetShaderValue(sh, fadeLoc, &whole, SHADER_UNIFORM_FLOAT);
            if (calls) ++*calls;
        });
    };
    PROFILE_SCOPE("drawList:translucent"); // (#4869) one zone per pass over the draw list
    for (Chunk* ch : p.drawList) {
        if (ch->transFading.vaoId > 0 && now - ch->transFadeT0 >= Chunk::kFieldFadeSeconds) { UnloadMesh(ch->transFading); ch->transFading = Mesh{}; }
        if ((ch->transMesh.vaoId == 0 && ch->transFading.vaoId == 0) || ch->fadeOut || !ch->isActive) continue;
        const Matrix model = placer.model(ch->key);
        const float h = ch->key.size() * 0.5f;
        const Vector3 centre = Vector3Transform({ h, h, h }, model);
        if (ctx.frustum && !ctx.frustum->sphereVisible(centre, h * 1.7320508f * scale)) continue;
        if (ch->transMesh.vaoId > 0) submit(ch->transMesh, model, centre, 1.0f);
        if (ch->transFading.vaoId > 0) submit(ch->transFading, model, centre, 1.0f - (float)((now - ch->transFadeT0) / Chunk::kFieldFadeSeconds));
    }
}

void Planetoid::draw(const RenderContext& ctx) {
    if (!isActive) return;
    if (plots && field && profile && profile->foliage) SyncGrassBlockers(*this); // (#830) grass only grows on worlds with foliage (#1274)
    else if (plots) for (auto& pl : plots->plots) pl->changedCells.clear(); // (#3564) a body without foliage never syncs: drain the edits instead of piling them up
    const bool probeOn = PartsProbe_On(); // (#3564) gate on the env flag: Windows test processes read GetTime() ~0 (kb core.gotcha-headless-gettime)
    const double probeKids0 = probeOn ? GetTime() : 0.0; // (#3564)
    for (const auto& objPtr : children) objPtr->draw(ctx);
    if (probeOn) Profiler_Sample("probe:parts children", (GetTime() - probeKids0) * 1000.0); // (#3564)
    if (farSphere && ctx.farShader) farSphere->ready(); // uploads the bake once it is done
    if (useFarSphere(ctx)) { farSphere->draw(*this, ctx, *ctx.farShader); return; }
    if (plots && ctx.partShader) {
        const Vector3 c = (worldPos - ctx.renderOrigin).toFloat();
        const float occluder[4] = { c.x, c.y, c.z, (kind == BodyKind::Planet || kind == BodyKind::Moon) ? std::max(0.0f, radius - 60.0f) * scale : 0.0f };
        SetShaderValue(*ctx.partShader, ctx.partOccluderLoc, occluder, SHADER_UNIFORM_VEC4);
        if (ctx.bindSunLighting && !plots->plots.empty()) {
            // Shadow cascades on texture slots 6-7 (DrawMesh's default material only binds slot 0).
            rlDrawRenderBatchActive();
            rlEnableShader(ctx.partShader->id);
            ctx.bindSunLighting(*ctx.partShader);
        }
        plots->farUpdate(*this, ctx); // (#3564 B) the far tile frame state, jobs and uploads, before the near draws read farSkipTiles
        { // (#5690) section meshing, a frame's budget of it: a whole factory plot in one frame froze the screen for seconds
            const Matrix inv = MatrixInvert(rlGetMatrixModelview());
            plots->meshDirty(*this, ctx.renderOrigin, { inv.m12, inv.m13, inv.m14 }, gPlotMeshBudgetMs);
        }
        for (auto& pl : plots->plots) if (gOcclusionSkipPlots.empty() || !gOcclusionSkipPlots.count(pl->id)) pl->draw(*this, ctx, *ctx.partShader); // (#134 experiment skip)
        PlotSetFarDraw(*plots, *this, ctx); // (#3564 B) the far tiles take the place of the sections Plot::draw skipped
        GpuTimer_Mark("parts"); // #134: parts timed apart from the terrain after them
    }
    if (drawList.empty() || !ctx.terrainMaterial) return;
    // #4834 (LOD pop meter): a scenario can draw a chosen list (e.g. prevDrawList) with this frame's context.
    const std::vector<Chunk*>* list = &drawList;
    if (gScenarioDrawTerrain) if (const std::vector<Chunk*>* chosen = gScenarioDrawTerrain(prevDrawList, ctx)) list = chosen;
    const ChunkPlacer placer(*this, ctx.renderOrigin);
    if (ctx.partShader) SubmitTranslucentGround(*this, ctx, placer);
    ChunkBatch batch(*ctx.terrainMaterial, ctx.terrainLayers, ctx.terrainLayersLoc); // bound once for all chunks
    // Earthlike worlds use the texture-layer palette (dirt, sand, grass, ...); other bodies the scene's (world file `palette`, #1274).
    const int palette = profile && profile->planetPalette ? 2 : ctx.scenePalette;
    batch.setUniform(ctx.paletteLoc, &palette, SHADER_UNIFORM_INT);
    // Planets and moons shadow their own night side at any distance (the shadow map is local): a
    // sphere 60 m below sea level blocks the sun. Other bodies clear it (the uniform persists).
    float occluder[4] = { 0, 0, 0, 0 };
    if (kind == BodyKind::Planet || kind == BodyKind::Moon) {
        const Vector3 c = (worldPos - ctx.renderOrigin).toFloat();
        occluder[0] = c.x; occluder[1] = c.y; occluder[2] = c.z;
        occluder[3] = std::max(0.0f, radius - 60.0f) * scale;
    }
    batch.setUniform(ctx.sunOccluderLoc, occluder, SHADER_UNIFORM_VEC4);
    RenderContext c2 = ctx;
    c2.batch = &batch;
    // Arena chunks are only listed: placement and culling run on the GPU (chunk_cull.comp), one multi-draw.
    const double now = GetTime();
    // #243: nodes done fading out leave the list here, each frame, cheaply (re-running the LOD selection every frame while
    // a fade lasted cost walking ~2 ms of CPU); the next LOD pass frees them as undesired.
    { PROFILE_SCOPE("drawList:fade erase");
    if (std::any_of(drawList.begin(), drawList.end(), [&](const Chunk* c) { return c->fadeOut && now - c->fadeT0 >= Chunk::kLodFadeSeconds; })) {
        drawList.erase(std::remove_if(drawList.begin(), drawList.end(), [&](Chunk* c) {
            if (!c->fadeOut || now - c->fadeT0 < Chunk::kLodFadeSeconds) return false;
            c->fadeOut = false; c->fadeT0 = -1.0;
            return true;
        }), drawList.end());
        syncDrawRecs(); // only when something left: an unconditional rebuild walks every chunk each frame
    }
    }
    if (drawRecs.size() != drawList.size()) syncDrawRecs(); // a list set by hand (tests)
    { PROFILE_SCOPE("drawList:queue");
    const bool own = list == &drawList; // else a scenario's chosen list: read the chunks
    for (size_t i = 0; i < list->size(); ++i) {
        Chunk* c = (*list)[i];
        if (!gOcclusionSkip.empty() && gOcclusionSkip.count(c)) continue; // #134 experiment
        const DrawRec r = own ? drawRecs[i] : c->drawRec();
        if (r.slot >= 0) { if (r.active) TerrainArena_Queue(r.slot, r.clip, Chunk::LodFade(r.fadeT0, r.fadeOut, now)); continue; }
        if (r.fadeOut || !r.ownMesh) continue; // per-chunk draws (RAYLIBGAME_ARENA=0) have no cross-fade: the new node only (#243)
        c->drawChunk(c2, placer.model(c->key));
    }
    }
    ArenaCull cull;
    cull.frustum = ctx.frustum;
    // Hi-Z occlusion (#134): last frame's depth pyramid, tested with the placement this body had in that same frame.
    const ArenaBody bodyNow = placer.arena(ctx.texScale);
    {
        unsigned tex = 0; int w = 0, h = 0, levels = 0; Matrix vp{};
        const long long pyramidFrame = SceneTarget_HiZFrame();
        if (pyramidFrame >= 0 && hizBodyFrame == pyramidFrame && SceneTarget_HiZ(tex, w, h, levels, vp)) {
            cull.hizTex = tex; cull.hizW = w; cull.hizH = h; cull.hizLevels = levels; cull.hizViewProj = vp; cull.hizBody = hizBody;
            // (#910) Not the nodes near the camera: walking moves the eye between frames, and ground hidden from last frame's eye
            // was culled for a frame while visible from this one (grass over nothing). RAYLIBGAME_HIZ_NEAR (m, default 64).
            static const float hizNear = getenv("RAYLIBGAME_HIZ_NEAR") ? (float)atof(getenv("RAYLIBGAME_HIZ_NEAR")) : 64.0f;
            cull.hizCam = toLocal(ctx.cameraPos);
            cull.hizNear = Taa::HiZGuard(hizNear, Vector3Distance(cull.hizCam, hizCamLocal)); // (#4842) scales with the eye step
        }
    }
    const int n = TerrainArena_Flush(ctx.terrainMaterial->shader.id, false, bodyNow, cull);
    if (hizBodyFrame != SceneTarget_Frame()) { hizBody = bodyNow; hizCamLocal = toLocal(ctx.cameraPos); hizBodyFrame = SceneTarget_Frame(); } // the first draw this frame
    if (ctx.drawCalls) *ctx.drawCalls += n; // listed (the GPU culls some of them)
}

namespace {
// (#4176) While it lives, both water programs leave the old water out where S0's window stands in for it on `body`
// (water.fs s0Win). Nothing is touched where there is no cover (switch off, nothing drawing S0, another body).
// (#5985) In the game only s0surface::Pass marks the window drawn (SetShown), and it then does the leave-out itself, so this path is
// for scenarios that call SetDrawn themselves (world/s0-old-water).
class S0HidesOldWater {
public:
    // drawn: S0's pass draws the window and leaves the old water out itself (#5985), over the ground only: caves stay wet
    S0HidesOldWater(const Planetoid& body, const RenderContext& ctx, bool drawn) : ctx(ctx) {
        s0world::Cover c;
        if (drawn || !s0world::CoverNow(body, c)) return;
        active = true;
        const Vector3 centre = (body.toWorldD(DVec3{ 0, 0, 0 }) - ctx.renderOrigin).toFloat();
        auto axis = [&](Vector3 local) { return Vector3Normalize(Vector3Subtract((body.toWorldD(DVec3(local)) - ctx.renderOrigin).toFloat(), centre)); };
        const Vector3 up = axis(Vector3Scale(c.anchor.up, c.anchor.radius)), east = axis(Vector3Scale(c.anchor.east, c.anchor.radius)),
                      north = axis(Vector3Scale(c.anchor.north, c.anchor.radius));
        const float frame[4] = { c.anchor.radius, c.floorRadius, (float)c.layers, 0.0f };
        const float mx = 0.5f * (float)c.regionNx, my = 0.5f * (float)c.regionNy;
        const float rect[4] = { c.x0 - mx, c.y0 - my, c.x1 - mx, c.y1 - my };
        each([&](Shader& s) {
            set(s, "s0WinCentre", &centre, SHADER_UNIFORM_VEC3);
            set(s, "s0WinUp", &up, SHADER_UNIFORM_VEC3);
            set(s, "s0WinEast", &east, SHADER_UNIFORM_VEC3);
            set(s, "s0WinNorth", &north, SHADER_UNIFORM_VEC3);
            set(s, "s0WinFrame", frame, SHADER_UNIFORM_VEC4);
            set(s, "s0WinRect", rect, SHADER_UNIFORM_VEC4);
        });
        on(1);
    }
    ~S0HidesOldWater() { if (active) on(0); }
    S0HidesOldWater(const S0HidesOldWater&) = delete;
    S0HidesOldWater& operator=(const S0HidesOldWater&) = delete;

private:
    template <class F> void each(F f) {
        f(ctx.waterMaterial->shader);
        if (ctx.waterSurfaceShader) f(*ctx.waterSurfaceShader);
    }
    static void set(Shader& s, const char* name, const void* v, int type) { SetShaderValue(s, GetShaderLocation(s, name), v, type); }
    void on(int v) { each([&](Shader& s) { set(s, "s0Win", &v, SHADER_UNIFORM_INT); }); }
    const RenderContext& ctx;
    bool active = false;
};
} // namespace

void Planetoid::drawTransparent(const RenderContext& ctx) {
    // Every body with water meshes, not only those with a sea (#670: simulated water on the sandbox plane, or poured on a moon,
    // was simulated but never drawn). Chunks without water add nothing.
    if (!isActive || drawList.empty() || !ctx.waterMaterial || useFarSphere(ctx)) return;
    const ChunkPlacer placer(*this, ctx.renderOrigin);
    const Vector3 c = (worldPos - ctx.renderOrigin).toFloat();
    const float occluder[4] = { c.x, c.y, c.z, (kind == BodyKind::Planet || kind == BodyKind::Moon) ? std::max(0.0f, radius - 60.0f) * scale : 0.0f }; // night side, planets and moons only, as for terrain (#1859 L9)
    // The height surface of near simulated water (#3451; off by default): before the chunks, so under the scene's stencil
    // it claims its pixels and the marched surface it stands in for shows only round it.
    // Hand-over (#3453, RAYLIBGAME_WATER_HF_HANDOVER=1): the tiles are not drawn first but among the chunks, nearest first, so a
    // nearer marched surface (a fall's sheet, a column that is not simple) claims its pixels before a pond behind it; the
    // chunks hold back the top surface the grid draws, and draw it last for the pixels nobody claimed (below).
    const bool handOver = ctx.waterSurfaceShader && Fluid::SurfaceHandOverOn();
    s0surface::Pass s0(*this, ctx); // (#5756) the S0 spot's surface or (#5985) window (off by default); declared first: resets after the batch
    const S0HidesOldWater s0Hides(*this, ctx, s0.window()); // (#4176) declared first: reset after the batch
    int tiles = 0;
    if (handOver) tiles = WaterHF::Prepare(*this, ctx);
    else if (ctx.waterSurfaceShader) WaterHF::Draw(*this, ctx, occluder);
    ChunkBatch batch(*ctx.waterMaterial);
    batch.setUniform(ctx.waterOccluderLoc, occluder, SHADER_UNIFORM_VEC4);
    if (ctx.bindSunLighting) ctx.bindSunLighting(ctx.waterMaterial->shader); // cliffs and builds shade the water (slots 6-7)
    Fluid::BindKindUniforms(ctx.waterMaterial->shader); // per-vertex fluid kinds (oil, ...): their colours
    RenderContext c2 = ctx;
    c2.batch = &batch;
    c2.waterHandOver = tiles > 0;
    // Nearest first: with the stencil set up by the scene (one water layer per pixel), the closest
    // surface claims the pixel and overlapping LOD copies of the sea behind it are skipped.
    std::vector<std::pair<float, Chunk*>> order;
    { PROFILE_SCOPE("drawList:water collect");
    for (Chunk* ch : drawList) {
        if (ch->waterMesh.vaoId == 0 || ch->fadeOut) continue; // a node fading out (#243): its replacement draws the water
        const Matrix m = placer.model(ch->key);
        const float h = ch->key.size() * 0.5f;
        order.push_back({ Vector3DistanceSqr(Vector3Transform({ h, h, h }, m), ctx.cameraPos), ch });
    }
    }
    std::sort(order.begin(), order.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    if (!c2.waterHandOver) {
        for (auto& o : order) { s0.draw(c2, batch, o.first); o.second->drawWater(c2, placer.model(o.second->key)); }
        s0.draw(c2, batch, 1e30f);
        return;
    }
    int next = 0; // the next tile to draw (they are sorted by their distance as the chunks are by theirs)
    // The tiles and (#5756) S0's up to a distance, nearest first.
    const auto drawTo = [&](float d2) {
        for (;;) {
            const float s0Next = s0.nextDist2();
            int to = next;
            while (to < tiles && WaterHF::TileDist2(to) <= std::min(d2, s0Next)) ++to;
            if (to > next) { WaterHF::DrawTiles(*this, ctx, occluder, next, to); batch.rebind(); next = to; }
            if (s0Next > d2) return;
            s0.draw(c2, batch, next < tiles ? std::min(d2, WaterHF::TileDist2(next)) : d2);
        }
    };
    std::vector<Chunk*> late; // chunks that held their flagged top surface back
    for (auto& o : order) {
        drawTo(o.first);
        if (o.second->drawWater(c2, placer.model(o.second->key))) late.push_back(o.second);
    }
    drawTo(1e30f);
    // What the grid did not claim of the flagged surface (its column stopped being simple, the tile is out of view or capacity)
    // shows from the marched mesh after all: the stencil keeps it off every pixel something drew.
    for (Chunk* ch : late) ch->drawWater(c2, placer.model(ch->key), 1);
    WaterHF::NoteHandOver((int)late.size(), tiles);
    const int all = 0;
    batch.setUniform(ctx.waterHandLoc, &all, SHADER_UNIFORM_INT);
}

void Planetoid::drawFoliage(const RenderContext& ctx) {
    if (!isActive || drawList.empty() || !ctx.grassShader) return;
    const ChunkPlacer placer(*this, ctx.renderOrigin);
    const Vector3 c = (worldPos - ctx.renderOrigin).toFloat();
    const float occluder[4] = { c.x, c.y, c.z, (kind == BodyKind::Planet || kind == BodyKind::Moon) ? std::max(0.0f, radius - 60.0f) * scale : 0.0f }; // night side, planets and moons only, as for terrain (#1859 L9)
    rlSetUniform(ctx.grassOccluderLoc, occluder, RL_SHADER_UNIFORM_VEC4, 1);
    PROFILE_SCOPE("drawList:foliage");
    for (Chunk* ch : drawList) if (ch->key.stride() <= 1.0f && !ch->fadeOut) ch->drawGrass(ctx, placer.model(ch->key)); // the levels that carry grass (foliage.cpp); not a node fading out (#243)
}

void Planetoid::drawDepthOnly(const RenderContext& ctx) {
    if (!isActive) return;
    for (const auto& objPtr : children) objPtr->drawDepthOnly(ctx);
    if (plots && ctx.depthMaterial) {
        for (auto& pl : plots->plots) pl->drawDepth(*this, ctx, *ctx.depthMaterial); // parts cast shadows
        PlotSetFarDepth(*plots, *this, ctx); // (#3564 B) the far tiles cast in place of the sections they replaced
    }
    if (drawList.empty() || !ctx.depthMaterial) return;
    const ChunkPlacer placer(*this, ctx.renderOrigin);
    ChunkBatch batch(*ctx.depthMaterial);
    RenderContext c2 = ctx;
    c2.batch = &batch;
    // Pre-cull against the light box's column in body-local space: most chunks of the draw list lie far
    // outside it, and working out their model matrix (double precision) was most of the pass's CPU time.
    const bool column = ctx.cullAxisRadius > 0.0f;
    const Vector3 pL = column ? toLocal(ctx.cullAxisPoint) : Vector3{}, dL = column ? dirToLocal(ctx.cullAxisDir) : Vector3{};
    const float rL = column ? ctx.cullAxisRadius / std::max(scale, 1e-6f) : 0.0f;
    if (drawRecs.size() != drawList.size()) syncDrawRecs();
    { PROFILE_SCOPE("drawList:depth"); // once per body and cascade
    for (size_t i = 0; i < drawRecs.size(); ++i) {
        const DrawRec& r = drawRecs[i];
        // (#2340) A node fading out (#243) casts no shadow: the main pass splits the pixels between it and its replacement
        // by screen noise, but the shadow map would hold both surfaces, and where the old one lies in front of the new one
        // it shadows the new one's pixels: dithered dark patches on cliffs for the fade's 0.35 s.
        if (r.fadeOut) continue;
        if (column) {
            // Cheap and drops most of the list: done here, so the GPU pass gets no zero-instance commands for them.
            const Vector3 v = Vector3Subtract(r.mid, pL);
            const float along = Vector3DotProduct(v, dL), reach = rL + r.half * 1.75f;
            if (Vector3LengthSqr(v) - along * along > reach * reach) continue;
        }
        if (r.slot >= 0) { if (r.active) TerrainArena_Queue(r.slot, r.clip); continue; } // frustum-culled on the GPU (depth ignores the clip)
        if (r.ownMesh) drawList[i]->drawChunkDepth(c2, placer.model(drawList[i]->key));
    }
    }
    ArenaCull cull;
    cull.frustum = ctx.frustum;
    TerrainArena_Flush(ctx.depthMaterial->shader.id, true, placer.arena(ctx.texScale), cull);
}

// ---------------------------------------------------------------------------------------------
// Node requests / results
// ---------------------------------------------------------------------------------------------

static float DistanceToBox(Vector3 p, Vector3 lo, Vector3 hi);
// (#4900) True when every sample of the GPU block provably reads as air, so the density pass can be skipped. A sample's
// density is ISO + G * (surface - d) plus terms that all vanish more than 15 m over the ground, except the 3D terrain band
// (up to 50 m over the ground; zero where a column's mask is 0) and floating islands (the block's list; each lies inside a
// ball). `surface` is interpolated from the grid's nodes, so it never exceeds their maximum. The margin (8 m) covers rounding.
static bool BlockProvablyAir(const PlanetField& pf, const GpuBlockJob& job) {
    if (job.grid.h.empty() || job.grid.cols.size() != job.grid.h.size()) return false;
    const Vector3 o = job.block.origin;
    const float ext = job.block.stride * (float)(job.block.E - 1);
    const Vector3 lo = o, hi = { o.x + ext, o.y + ext, o.z + ext };
    float hmax = 0.0f, mmax = 0.0f; // 0: above the sea too, so no generated water
    for (float v : job.grid.h) hmax = std::max(hmax, v);
    for (const auto& c : job.grid.cols) mmax = std::max(mmax, c.mask);
    const float dmin = sqrtf(Vector3LengthSqr({ std::max({ lo.x, 0.0f, -hi.x }), std::max({ lo.y, 0.0f, -hi.y }), std::max({ lo.z, 0.0f, -hi.z }) }));
    if (!(dmin > pf.radius + hmax + (mmax > 0.0f ? 50.0f : 15.0f) + 8.0f)) return false;
    for (size_t i = 0; i + 12 <= job.islands.size(); i += 12) { // cell x, y, z, ok; dir xyz, waist; r, depth, 0, 0
        const float* e = &job.islands[i];
        const Vector3 c = { e[4] * e[7], e[5] * e[7], e[6] * e[7] };
        const float reach = sqrtf((1.5f * e[8]) * (1.5f * e[8]) + std::max(30.0f, e[9] + 6.0f) * std::max(30.0f, e[9] + 6.0f)) + 8.0f;
        if (!(DistanceToBox(c, lo, hi) > reach)) return false;
    }
    return true;
}

// (#6170 step 1) One edit call's touched nodes, before they are requested (record only).
static void PlanEditBatch(uint64_t body, const std::vector<NodeKey>& touched, EditCause cause) {
    // A player edit ends the batches of earlier frames that it touches.
    if (cause == EditCause::Player)
        EraseEditBatchesIf( [&](const EditBatchRec& b) {
            if (b.body != body || b.frame >= gEditFrame) return false;
            for (const NodeKey& k : touched) if (b.members.count(k)) return true;
            return false;
        });
    // Held nodes of earlier frames stay where they are. This frame's batches that the call touches become one,
    // with the call's unheld nodes; without such a batch the unheld nodes form their own, if two or more.
    std::vector<NodeKey> unheld;
    std::vector<uint64_t> sameFrame;
    for (const NodeKey& k : touched) {
        const EditBatchRec* b = FindEditBatch(body, k);
        if (!b) unheld.push_back(k);
        else if (b->frame == gEditFrame && std::find(sameFrame.begin(), sameFrame.end(), b->id) == sameFrame.end()) sameFrame.push_back(b->id);
    }
    if (sameFrame.empty()) {
        if (unheld.size() < 2) return;
        gEditBatches.push_back(EditBatchRec{ body, gNextEditBatchId++, gEditFrame, {}, World_ArrivalNowMs(), -1 });
        sameFrame.push_back(gEditBatches.back().id);
    }
    double earliestStart = -1;
    for (auto& b : gEditBatches)
        if (std::find(sameFrame.begin(), sameFrame.end(), b.id) != sameFrame.end() && b.startMs >= 0 && (earliestStart < 0 || b.startMs < earliestStart)) earliestStart = b.startMs;
    EditBatchRec joined{ body, sameFrame[0], gEditFrame, {}, earliestStart >= 0 ? earliestStart : World_ArrivalNowMs(), -1 };
    // Preserve firstArrivalMs from a joined batch with the earliest such stamp.
    for (auto& b : gEditBatches)
        if (std::find(sameFrame.begin(), sameFrame.end(), b.id) != sameFrame.end() && b.firstArrivalMs >= 0 && (joined.firstArrivalMs < 0 || b.firstArrivalMs < joined.firstArrivalMs)) joined.firstArrivalMs = b.firstArrivalMs;
    for (auto& b : gEditBatches)
        if (std::find(sameFrame.begin(), sameFrame.end(), b.id) != sameFrame.end()) joined.members.merge(b.members);
    for (const NodeKey& k : unheld) joined.members[k] = {};
    EraseEditBatchesIf( [&](const EditBatchRec& b) { return std::find(sameFrame.begin(), sameFrame.end(), b.id) != sameFrame.end(); });
    const uint64_t joinedId = joined.id;
    const size_t joinedMembers = joined.members.size();
    const std::string joinedKeys = HoleProbeMembersStr(joined.members);
    gEditBatches.push_back(std::move(joined));
    if (HoleProbeEnabled() && gHoleProbe.active && body == gHoleProbe.body)
        for (const auto& m : gEditBatches.back().members) gHoleProbe.batchSet.insert(m.first);
    if (HoleProbeEnabled())
        LOG_INFO("HOLEPROBE", "HOLEPROBE batch-create id=%llu frame=%ld body=%llu members=%zu hold=%d %s\n",
                 (unsigned long long)joinedId, gArrivalFrame, (unsigned long long)body, joinedMembers, BatchHoldEnabled() ? 1 : 0, joinedKeys.c_str());
    DropResolvedEditBatches();
}
static void RequestNode(Planetoid& p, const NodeKey& key, float priority) {
    HoleProbeMark(p.id, key, 0);
    ++gRequests;
    if (gTraceOn.load(std::memory_order_relaxed)) {
        std::lock_guard<std::mutex> lock(gTraceM);
        if (p.id == gTraceBody && key == gTraceKey) {
            if (gTrace.request < 0.0) { gTrace.request = std::chrono::duration<double>(std::chrono::steady_clock::now() - gTraceT0).count(); gTrace.priority = priority; }
            ++gTrace.requests;
        }
    }
    const uint32_t version = ++p.requestedVersion[key];
    // (#6170) Any request of a held node (edit, remesh, water full build, streaming) keeps it in its batch.
    uint64_t batchId = 0;
    if (EditBatchRec* b = FindEditBatch(p.id, key)) { b->members[key].version = version; batchId = b->id; }
    if (p.nodes.find(key) == p.nodes.end()) {
        auto chunk = std::make_unique<Chunk>();
        chunk->key = key;
        chunk->parent = &p;
        p.nodes.emplace(key, std::move(chunk));
    }
    std::shared_ptr<const DensityField> field = p.field;
    std::shared_ptr<const TerrainDeltas> edits = p.edits;
    const uint64_t rev = p.editLog.revision();
    const uint64_t id = p.id;
    Chunk& node = *p.nodes.at(key);
    node.background = priority >= kBackgroundPriority;
    std::shared_ptr<std::atomic<uint32_t>> wanted = node.wanted;
    wanted->store(version);
    // View and edit builds hold a token until their closures are gone (built, skipped, or dropped inside the GPU
    // pump): WorldIdle waits for those only, not for the preload ring's background builds (#296).
    std::shared_ptr<ForegroundToken> token = node.background ? nullptr : std::make_shared<ForegroundToken>();
    // Plan 6 step 4: planets sample the density block on the GPU (terraingpu.h). The worker prepares the
    // height grid and submits; the main thread's pump dispatches batches and queues the second half
    // (edits, marching cubes) back on the workers. Identical results to the CPU path.
    const bool gpu = TerrainGpu_Available();
    JobSystem::tagNext(JobTag::ChunkPrep);
    Jobs().submit(priority, [field, edits, rev, id, key, version, wanted, gpu, priority, token, batchId] {
        if (wanted->load() != version) { ++gSkipped; return; } // superseded or freed while queued
        PROFILE_SCOPE("Build chunk");
        TraceMark(id, key, &NodeTrace::prep);
        HoleProbeMark(id, key, 1);
        ChunkMeshData data;
        data.planetoidId = id;
        data.key = key;
        data.version = version;
        data.editBatchId = batchId;
        data.priority = priority;
        data.editRev = rev;
        const auto* pf = gpu ? dynamic_cast<const PlanetField*>(field.get()) : nullptr;
        if (pf) {
            // (#4895) An edited node's unedited block from an earlier stroke: straight to the mesh build.
            const BaseBlockCache::Hit hit = gBaseBlocks.find(field, key);
            if (hit.base) {
                BuildChunkMeshFromBase(*field, *edits, data, hit.base->data(), 0.0f, hit.grid.get(), hit.grid);
                TraceMark(id, key, &NodeTrace::meshed);
                HoleProbeMark(id, key, 4);
                std::lock_guard<std::mutex> lock(resultsMutex);
                results.push_back(std::move(data));
                ++gBuilt;
                return;
            }
            const auto t0 = std::chrono::steady_clock::now();
            GpuBlockJob job;
            job.block = ChunkBlockOf(key);
            // (#1058) Counted for cost checks: blocks on the GPU, and those the cave-segment limit (kGpuCaveSegsMax) sends to the CPU path.
            static std::atomic<int> gCaveGpuBlocks{ 0 }, gCaveCpuBlocks{ 0 }, gCaveMaxSegs{ 0 };
            static const bool caveCountReport = (atexit([] { printf("bench: cave blocks: %d on the GPU, %d over the %d-segment limit (CPU path), most segments in one block %d\n", gCaveGpuBlocks.load(), gCaveCpuBlocks.load(), PlanetField::kGpuCaveSegsMax, gCaveMaxSegs.load()); }), true);
            (void)caveCountReport;
            const bool prepOk = pf->prepareBlock(job.block.origin, job.block.stride, job.block.E, job.block.footprint, job.grid) &&
                                pf->blockIslands(job.block.origin, job.block.stride, job.block.E, job.islands, 64);
            const bool caveOk = prepOk && pf->blockCaveSegs(job.block.origin, job.block.stride, job.block.E, job.block.footprint, job.caveSegs, PlanetField::kGpuCaveSegsMax);
            if (prepOk) { const int n = (int)(job.caveSegs.size() / 24); int m = gCaveMaxSegs.load(); while (n > m && !gCaveMaxSegs.compare_exchange_weak(m, n)) {} } // (#4896) the list is filled even when over the cap
            if (caveOk) ++gCaveGpuBlocks; else if (prepOk) ++gCaveCpuBlocks;
            // (#4900) A block far over the ground (and clear of islands, edits and water) is all air: build its mesh from a constant
            // air block, no GPU pass. The result is kept only if it holds nothing that depends on the density values, else the
            // normal path runs. Edit remeshes (priority < 0) keep the base block, so they always sample.
            static const bool skipAirOn = !(getenv("RAYLIBGAME_SKIP_AIR") && getenv("RAYLIBGAME_SKIP_AIR")[0] == '0'); // A/B
            static std::atomic<int> gAirTried{ 0 }, gAirSkipped{ 0 };
            static const bool airReport = (atexit([] { printf("bench: uniform-air blocks (#4900): %d skipped the GPU of %d tried\n", gAirSkipped.load(), gAirTried.load()); }), true);
            (void)airReport;
            if (caveOk && skipAirOn && priority >= 0.0f && BlockProvablyAir(*pf, job)) {
                ++gAirTried;
                const float pad = 3.0f * job.block.stride + 1.0f, ext = job.block.stride * (float)(job.block.E - 1);
                std::vector<std::pair<TerrainDeltas::Key, const DeltaChunk*>> nearEdits;
                edits->chunksIn(Vector3AddValue(job.block.origin, -pad), Vector3AddValue(job.block.origin, ext + pad), nearEdits);
                if (nearEdits.empty()) {
                    const size_t n = (size_t)job.block.E * job.block.E * job.block.E;
                    const std::vector<float> air(n, ISO_LEVEL - DENSITY_GRADIENT * 8.0f);
                    ChunkMeshData tmp = data;
                    BuildChunkMeshFromBase(*field, *edits, tmp, air.data(), 0.0f, &job.grid);
                    if (tmp.positions.empty() && tmp.waterPositions.empty() && tmp.transPositions.empty() && tmp.grass.empty() && tmp.indices.empty() &&
                        tmp.waterIndices.empty() && !tmp.waterCache && !tmp.overflow) {
                        ++gAirSkipped;
                        TraceMark(id, key, &NodeTrace::meshed);
                        HoleProbeMark(id, key, 4);
                        std::lock_guard<std::mutex> lock(resultsMutex);
                        results.push_back(std::move(tmp));
                        ++gBuilt;
                        return;
                    }
                }
            }
            // (#5829) the shader knows no building footprints: a block whose rocks they clear is sampled on the CPU
            if (caveOk && !pf->blockRocksCleared(job.block.origin, job.block.stride, job.block.E, job.block.footprint, job.grid.h)) { // (#615) else the CPU path
                const float prepMs = std::chrono::duration<float, std::milli>(std::chrono::steady_clock::now() - t0).count();
                job.keep = field;
                job.field = pf;
                job.wanted = [wanted, version] { return wanted->load() == version; };
                job.priority = priority; // edits (negative) go ahead of background LOD builds
                auto shared = std::make_shared<ChunkMeshData>(std::move(data));
                auto grid = std::make_shared<const PlanetField::BlockGrid>(job.grid); // the materials read the surface from it (#148)
                job.done = [field, edits, shared, wanted, version, priority, prepMs, token, grid, key, E = job.block.E](std::shared_ptr<const float> batch, size_t offset) {
                    TraceMark(shared->planetoidId, shared->key, &NodeTrace::gpuDone);
                    HoleProbeMark(shared->planetoidId, shared->key, 3);
                    JobSystem::tagNext(JobTag::ChunkMesh);
                    Jobs().submit(priority, [field, edits, shared, wanted, version, prepMs, batch, offset, token, grid, key, E, priority] {
                        if (wanted->load() != version) { ++gSkipped; return; }
                        if (priority < 0.0f) gBaseBlocks.put(field, key, batch.get() + offset, (size_t)E * E * E, grid); // an edit remesh (#4895)
                        BuildChunkMeshFromBase(*field, *edits, *shared, batch.get() + offset, prepMs, grid.get(), grid);
                        TraceMark(shared->planetoidId, shared->key, &NodeTrace::meshed);
                        HoleProbeMark(shared->planetoidId, shared->key, 4);
                        std::lock_guard<std::mutex> lock(resultsMutex);
                        results.push_back(std::move(*shared));
                        ++gBuilt;
                    });
                };
                TraceMark(id, key, &NodeTrace::gpuQueued);
                HoleProbeMark(id, key, 2);
                TerrainGpu_Submit(std::move(job));
                return;
            }
        }
        BuildChunkMesh(*field, *edits, data);
        HoleProbeMark(id, key, 4);
        if (gTraceOn.load(std::memory_order_relaxed)) {
            TraceMark(id, key, &NodeTrace::meshed);
            std::lock_guard<std::mutex> lock(gTraceM);
            if (id == gTraceBody && key == gTraceKey) gTrace.cpuPath = true;
        }
        std::lock_guard<std::mutex> lock(resultsMutex);
        results.push_back(std::move(data));
        ++gBuilt;
    });
}

static float DistanceToBox(Vector3 p, Vector3 lo, Vector3 hi) {
    const float dx = std::max({ lo.x - p.x, 0.0f, p.x - hi.x });
    const float dy = std::max({ lo.y - p.y, 0.0f, p.y - hi.y });
    const float dz = std::max({ lo.z - p.z, 0.0f, p.z - hi.z });
    return sqrtf(dx * dx + dy * dy + dz * dz);
}

// True if the whole box lies behind the opaque sphere of radius ro (centred on the body origin) as
// seen from cam: every corner inside the sphere's shadow cone and beyond its tangent plane (that
// region is convex, so the box between the corners is hidden too).
static bool BehindHorizon(Vector3 cam, Vector3 lo, Vector3 hi, float ro) {
    if (ro <= 0.0f) return false;
    const Vector3 cv = Vector3Scale(cam, 1.0f / ro);
    const float vhMagSq = Vector3DotProduct(cv, cv) - 1.0f;
    if (vhMagSq <= 0.0f) return false; // camera inside the occluder
    for (int i = 0; i < 8; ++i) {
        const Vector3 c = { (i & 1) ? hi.x : lo.x, (i & 2) ? hi.y : lo.y, (i & 4) ? hi.z : lo.z };
        const Vector3 vt = Vector3Subtract(Vector3Scale(c, 1.0f / ro), cv);
        const float vtDotVc = -Vector3DotProduct(vt, cv);
        if (!(vtDotVc > vhMagSq && vtDotVc * vtDotVc / Vector3DotProduct(vt, vt) > vhMagSq)) return false;
    }
    return true;
}

// Octree descent from the 8 root nodes: split while the camera is closer than lodFactor * node size.
// The camera as the LOD sees it (body-local). With a zoomed view (telescope), nodes inside the view
// cone are refined as if they were `zoom` times closer.
// (#1603 step 3) The nodes a selection split, per body: the next selection keeps them split until kMergeSlack farther than
// the split distance (hysteresis), so a node at the threshold doesn't flip between levels as the camera hovers there.
struct NodeKeyHashH {
    size_t operator()(const NodeKey& k) const {
        uint64_t h = (uint64_t)(uint32_t)k.x * 0x9E3779B97F4A7C15ull ^ (uint64_t)(uint32_t)k.y * 0xC2B2AE3D27D4EB4Full ^
                     (uint64_t)(uint32_t)k.z * 0x165667B19E3779F9ull ^ (uint64_t)(uint32_t)k.level * 0x27D4EB2F165667C5ull;
        h ^= h >> 31; h *= 0xBF58476D1CE4E5B9ull; h ^= h >> 29;
        return (size_t)h;
    }
};
using SplitSet = std::unordered_set<NodeKey, NodeKeyHashH>;
constexpr float kMergeSlack = 1.2f; // GUESS: merge back only 20% past the split distance

struct LodView {
    const SplitSet* prevSplit = nullptr; // (#1603) last selection's split nodes (hysteresis)
    SplitSet* split = nullptr;           //   this selection's
    Vector3 cam;
    Vector3 dir = { 0, 0, 1 };  // view direction (body-local)
    float zoom = 1.0f;
    float halfAngle = 0.0f;     // view cone half-angle (rad), to the screen corners
};

constexpr float kMaxLodZoom = 16.0f; // (#1579) the most a telescope's zoom refines the LOD (GUESS)

static float LodDistance(const LodView& v, Vector3 lo, Vector3 hi) {
    const float d = DistanceToBox(v.cam, lo, hi);
    if (v.zoom <= 1.0f || d <= 0.0f) return d;
    const Vector3 to = Vector3Subtract(Vector3Scale(Vector3Add(lo, hi), 0.5f), v.cam);
    const float len = Vector3Length(to), r = 0.87f * (hi.x - lo.x);
    if (len <= r) return d / v.zoom;
    const float ang = acosf(std::clamp(Vector3DotProduct(to, v.dir) / len, -1.0f, 1.0f));
    return ang <= v.halfAngle + asinf(std::min(1.0f, r / len)) ? d / v.zoom : d;
}

static void CollectDesired(const Planetoid& p, const NodeKey& key, const LodView& v, std::vector<NodeKey>& out) {
    const Vector3 lo = key.origin();
    const Vector3 hi = Vector3AddValue(lo, key.size());
    if (p.flat) {
        if (hi.y < p.minHeight - 8.0f || lo.y > p.maxHeight + 8.0f) return;      // outside the terrain band
    } else {
        // No surface possible: wholly above the highest terrain (+ room for built material), or
        // wholly inside the lowest possible surface (a planet's mantle).
        if (DistanceToBox({ 0, 0, 0 }, lo, hi) > p.field->maxRadius() + 24.0f) return;
        const float far = Vector3Length({ std::max(fabsf(lo.x), fabsf(hi.x)), std::max(fabsf(lo.y), fabsf(hi.y)), std::max(fabsf(lo.z), fabsf(hi.z)) });
        if (far < p.field->minRadius()) return;
        if (BehindHorizon(v.cam, lo, hi, p.field->occluderRadius() * p.scale)) return; // over the horizon
    }
    float lodDist = LodDistance(v, lo, hi);
    static const bool altOn = !(getenv("RAYLIBGAME_LOD_ALT") && getenv("RAYLIBGAME_LOD_ALT")[0] == '0'); // A/B
    if (altOn && !p.flat && v.zoom <= 1.0f) {
        // Altitude counts (#257): the box reaches far above the thin surface shell inside it, so rising barely moved the
        // box distance. No surface in this node is farther out than the highest terrain (or the node's farthest
        // corner): the camera is at least |cam| - that from it. Near the ground this changes nothing; above the
        // terrain band (flying, rockets) the LOD coarsens with height.
        const float farBox = Vector3Length({ std::max(fabsf(lo.x), fabsf(hi.x)), std::max(fabsf(lo.y), fabsf(hi.y)), std::max(fabsf(lo.z), fabsf(hi.z)) });
        lodDist = std::max(lodDist, Vector3Length(v.cam) - std::min(p.field->maxRadius() + 24.0f, farBox));
    }
    // (#1603) Hysteresis: split last time -> stays split until kMergeSlack x farther.
    const float slack = v.prevSplit && v.prevSplit->count(key) ? kMergeSlack : 1.0f;
    if (key.level > 0 && lodDist < lodSettings.lodFactor * key.size() * slack) {
        if (v.split) v.split->insert(key);
        for (int i = 0; i < 8; ++i)
            CollectDesired(p, { key.level - 1, key.x * 2 + (i & 1), key.y * 2 + ((i >> 1) & 1), key.z * 2 + ((i >> 2) & 1) }, v, out);
        return;
    }
    out.push_back(key);
}

// The root nodes a selection descends from: the body's 2x2x2 roots, or (open world) a grid of root tiles around
// the camera spanning the terrain height band.
template <class F>
static void ForEachRoot(const Planetoid& p, Vector3 camLocal, F&& f) {
    if (p.flat) {
        const float rs = kVoxelSize * (float)(CHUNK_SIZE << p.rootLevel);
        const int cx = (int)floorf(camLocal.x / rs), cz = (int)floorf(camLocal.z / rs);
        const int y0 = (int)floorf(p.minHeight / rs), y1 = (int)floorf(p.maxHeight / rs);
        for (int z = cz - 2; z <= cz + 2; ++z)
            for (int x = cx - 2; x <= cx + 2; ++x)
                for (int y = y0; y <= y1; ++y) f(NodeKey{ p.rootLevel, x, y, z });
    } else {
        for (int i = 0; i < 8; ++i) f(NodeKey{ p.rootLevel, -1 + (i & 1), -1 + ((i >> 1) & 1), -1 + ((i >> 2) & 1) });
    }
}

// Preload ring (#294): every node CollectDesired would pick from SOME camera point of a region around the player -
// all level-0 chunks near it plus the coarser shells around them - so walking anywhere in it needs no new builds. A
// node is picked from q when q is at least lodFactor * size away and its parent is split from q; over the region that
// is (nearest point) dmin < lodFactor * parent size and (farthest) dmax >= lodFactor * size.
// The region follows the ground on planets: points within r of the centre along the surface and from kRingBelow under
// to kRingAbove over the ground (walking and jumping; the margin below covers overhangs and the height map's missing
// fine detail). A ball of radius r instead reached 300 m down into the caves: 415k nodes, 80 M vertices (#294).
// Elsewhere (asteroids, open world) it is the ball. Runs on a worker: it samples the ground once per node visited.
struct RingParams {
    std::shared_ptr<const DensityField> field;
    const PlanetField* planet = nullptr; // the ground-following region; null: the ball
    bool flat = false;
    float minHeight = 0, maxHeight = 0, occluder = 0, lodFactor = 2.0f;
    int rootLevel = 0;
    Vector3 c{}, cHigh{}, up{};  // centre, the region's highest point (horizon test), the local vertical
    float r = 0;
    size_t cap = SIZE_MAX;       // (#1603) the most nodes it keeps (the nearest and coarsest first)
};
static constexpr float kRingBelow = 8.0f, kRingAbove = 8.0f, kRingBand = 12.0f;
static constexpr float kRingMaxSpeed = 15.0f; // m/s: faster than running, the ring pauses

// Nearest and farthest distance from the region to the box (both approximate, erring towards more nodes).
// Returns whether the box reaches the ground band (kRingBand around the height map): only those are preloaded, the
// rest (caves under the walking region, which the view also builds within 32 m but nobody sees) loads on demand.
static bool RingDistances(const RingParams& rp, const NodeKey& key, Vector3 lo, Vector3 hi, float& dmin, float& dmax) {
    if (!rp.planet) {
        const float d = DistanceToBox(rp.c, lo, hi);
        dmin = d - rp.r; dmax = d + rp.r;
        return true;
    }
    const float half = 0.5f * key.size(), hd = 1.7320508f * half;
    const Vector3 b = Vector3AddValue(lo, half);
    const float rb = Vector3Length(b);
    const float ground = rp.planet->radius + rp.planet->elevation(Vector3Scale(b, 1.0f / std::max(rb, 1e-3f)), key.size());
    const Vector3 w = Vector3Subtract(b, rp.c);
    const float wv = Vector3DotProduct(w, rp.up);
    const float wh = Vector3Length(Vector3Subtract(w, Vector3Scale(rp.up, wv)));
    const float dh = std::max(0.0f, wh - rp.r);
    const float dv = std::max({ 0.0f, ground - kRingBelow - rb, rb - (ground + kRingAbove) });
    dmin = sqrtf(dh * dh + dv * dv) - hd;
    const float fv = std::max(fabsf(rb - (ground - kRingBelow)), fabsf(rb - (ground + kRingAbove)));
    dmax = sqrtf((wh + rp.r) * (wh + rp.r) + fv * fv);
    return fabsf(rb - ground) < hd + kRingBand;
}

static void CollectRing(const RingParams& rp, const NodeKey& key, std::vector<NodeKey>& out) {
    const Vector3 lo = key.origin();
    const Vector3 hi = Vector3AddValue(lo, key.size());
    if (rp.flat) {
        if (hi.y < rp.minHeight - 8.0f || lo.y > rp.maxHeight + 8.0f) return;
    } else {
        if (DistanceToBox({ 0, 0, 0 }, lo, hi) > rp.field->maxRadius() + 24.0f) return;
        const float far = Vector3Length({ std::max(fabsf(lo.x), fabsf(hi.x)), std::max(fabsf(lo.y), fabsf(hi.y)), std::max(fabsf(lo.z), fabsf(hi.z)) });
        if (far < rp.field->minRadius()) return;
        if (BehindHorizon(rp.cHigh, lo, hi, rp.occluder)) return;
    }
    float dmin, dmax;
    if (!RingDistances(rp, key, lo, hi, dmin, dmax)) return;
    const float split = rp.lodFactor * key.size();
    if (key.level == 0 || dmax >= split) out.push_back(key);
    if (key.level > 0 && dmin < split)
        for (int i = 0; i < 8; ++i)
            CollectRing(rp, { key.level - 1, key.x * 2 + (i & 1), key.y * 2 + ((i >> 1) & 1), key.z * 2 + ((i >> 2) & 1) }, out);
}

// A body's preload ring (#294/#296): its node keys (nearest/coarsest first), requested in spare streaming time,
// kept resident but not drawn. Main thread only.
struct PreloadRing {
    Vector3 centre = { 1e30f, 1e30f, 1e30f }; // body-local
    std::vector<NodeKey> keys;
    size_t cursor = 0;   // keys before it have been requested (or were already there)
    int ready = 0;       // keys flagged inRing that have a build (counted as they are flagged or built)
    bool complete = true;
    struct Job { Vector3 centre{}; std::vector<NodeKey> keys; std::atomic<bool> done{ false }; };
    std::shared_ptr<Job> job; // the next ring, being collected on a worker
    Vector3 lastCam = { 1e30f, 1e30f, 1e30f }; double lastTime = 0.0; float speed = 0.0f; // camera speed against the body, smoothed
};
static std::unordered_map<uint64_t, PreloadRing> gPreload;
// (#1603, user: "we should never have that many chunks loaded at once") Residency budgets shared by every body, scaled by the
// terrain detail as (detail / Medium's 2.5)^2: a finer setting picks ~that many more nodes. The preload ring held ~40 k
// nodes at Medium, 43 k at High (and ~300 k around a huge ring rock, #1560), uncapped and never evicted; the chunk cache's
// 8 M vertices / 40 k nodes were per body. GUESS values, measured in the PR.
constexpr size_t kRingCapMedium = 16000;
static float DetailScale() { const float k = lodSettings.detailFactor / 2.5f; return k * k; }
static size_t Residency_RingCap() { return (size_t)(kRingCapMedium * DetailScale()); }
static std::unordered_map<uint64_t, std::pair<long long, size_t>> gCacheUse; // per body: cached vertices, nodes (its last sweep)
static std::unordered_map<uint64_t, int> gCachedCount; // per body, from its last LOD update (#295)
static std::unordered_map<uint64_t, int> gLodUncovered; // (#1418) per body: desired nodes neither ready nor covered by a kept node (gaps)
static double gCamJumpAt = -1e9; // (#2802) GetTime() of the last camera jump (over 50 m in one frame: teleport, respawn)

// Decide which nodes to build and draw. Old nodes stay on screen until every desired node that
// overlaps them is ready, so LOD changes never open holes; near the camera they give way a level at a time, through
// bridge nodes (#2723). Returns how many builds it requested.
// (#5302) Phase 1 of a split selection: collect, request, telescope set. Stores the pending
// selection in the Planetoid; returns the number of requests made.
// (#5302) Record a part's elapsed ms into the body's running worst for that part.
static void LodPartMax(double& slot, std::chrono::steady_clock::time_point t0) {
    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    if (ms > slot) slot = ms;
}
static int LodPhase1(Planetoid& p, const Vector3& camLocal, const LodView& view) {
    const auto partT0 = std::chrono::steady_clock::now();
    const double now = GetTime();
    std::vector<NodeKey> desired;
    { PROFILE_SCOPE("UpdateLod: collect"); ForEachRoot(p, camLocal, [&](const NodeKey& r) { CollectDesired(p, r, view, desired); }); }
    { static size_t peak = 0; if (desired.size() > peak) { peak = desired.size(); if (getenv("RAYLIBGAME_LOD_LOG")) printf("lod: %s desired %zu (zoom %.0f)\n", p.name.c_str(), desired.size(), view.zoom); } }
    // New builds, nearest and coarsest first, at most kMaxNewRequests a frame (#258): flying fast asked for every
    // newly desired node at once and filled the queue with builds that were stale before they started.
    const size_t kMaxNewRequests = gStreamOld ? SIZE_MAX : 96;
    std::vector<std::pair<float, NodeKey>> toRequest;
    for (const NodeKey& k : desired) {
        if (p.requestedVersion.find(k) != p.requestedVersion.end()) {
            // Queued by the preload ring (background priority) and not built yet: the view wants it now (#296).
            auto n = p.nodes.find(k);
            if (n == p.nodes.end() || n->second->ready || !n->second->background) continue;
        }
        const Vector3 lo = k.origin();
        const float dist = LodDistance(view, lo, Vector3AddValue(lo, k.size()));
        toRequest.push_back({ dist / (1.0f + k.level), k });
    }
    if (toRequest.size() > kMaxNewRequests) {
        std::partial_sort(toRequest.begin(), toRequest.begin() + kMaxNewRequests, toRequest.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        toRequest.resize(kMaxNewRequests);
        p.lodDirty = true; // the rest next frame
    }
    for (const auto& r : toRequest) RequestNode(p, r.second, r.first);
    for (const NodeKey& k : desired) if (auto it = p.nodes.find(k); it != p.nodes.end()) it->second->lastWanted = now;
    // Telescope (#261): while zoomed, the normal selection stays resident (not drawn), so closing it has nothing
    // to regenerate - closing froze the game while the coarse nodes in the view cone were built again.
    std::vector<NodeKey> keep;
    if (view.zoom > 1.0f && !gStreamOld) {
        std::vector<NodeKey> unzoomed;
        LodView plain; plain.cam = camLocal;
        ForEachRoot(p, camLocal, [&](const NodeKey& r) { CollectDesired(p, r, plain, unzoomed); });
        for (const NodeKey& k : unzoomed) if (auto it = p.nodes.find(k); it != p.nodes.end()) { keep.push_back(k); it->second->lastWanted = now; }
    }

    p.lodPendDesired = std::move(desired);
    p.lodPendKeep = std::move(keep);
    p.lodPendCam = camLocal; p.lodPendNow = now;
    LodPartMax(p.lodMaxPhase1Ms, partT0);
    return (int)toRequest.size();
}

// (#5302) Phase 2 of a split selection: keep and draw, publish. Uses the pending state from
// phase 1; returns the number of bridge requests made.
static int LodPhase2(Planetoid& p) {
    const auto partT0 = std::chrono::steady_clock::now();
    PROFILE_SCOPE("UpdateLod: keepDraw");
    // Previously drawn nodes that are no longer desired, kept while a desired overlap is pending.
    // Overlap tests walk ancestors through hash sets (comparing every drawn node with every desired
    // one cost ~3 ms a frame with thousands of nodes while flying).
    const auto& desired = p.lodPendDesired;
    const Vector3& camLocal = p.lodPendCam;
    const double now = p.lodPendNow;
    static FlatKeySet desiredSet, keepSet; // buffers live on between selections (as on staging); swapped with the body below
    desiredSet.reset(desired.size());
    for (const NodeKey& k : desired) desiredSet.insert(k);
    keepSet.reset(p.lodPendKeep.size() + 64);
    for (const NodeKey& k : p.lodPendKeep) keepSet.insert(k);
    auto parentOf = [](const NodeKey& k) { return NodeKey{ k.level + 1, k.x >> 1, k.y >> 1, k.z >> 1 }; };
    static FlatKeySet pendingDesired, pendingWithin; // pending nodes, and every node containing one
    pendingDesired.reset(desired.size()); pendingWithin.reset(desired.size());
    for (const NodeKey& d : desired) {
        if (auto n = p.nodes.find(d); n != p.nodes.end() && n->second->ready) continue; // not requested yet (the per-frame cap) counts as pending
        pendingDesired.insert(d);
        for (NodeKey k = d; k.level <= p.rootLevel; k = parentOf(k))
            if (!pendingWithin.insert(k)) break; // its ancestors are in already
    }
    // (#2723) Refining near the camera a level at a time. A kept coarse node hides every ready desired node inside it, so
    // after a jump the level-7 node (~2 km) over the camera stayed until the whole near field was built: 2.5-4.6 s
    // (perf/teleport-refine), though the node under the eye was uploaded after 0.1 s. Now a kept node near the camera is
    // drawn as the finest ready nodes that tile it, and the children of each node on the way down to the camera are built
    // as bridges (at most 8 a level, kept from the frees by keepSet), so each level takes over once its 8 are in.
    // RAYLIBGAME_LOD_BRIDGE=0: off (A/B).
    static const bool bridgeOn = !gStreamOld && !(getenv("RAYLIBGAME_LOD_BRIDGE") && getenv("RAYLIBGAME_LOD_BRIDGE")[0] == '0');
    static FlatKeySet desiredWithin; // desired nodes and every node containing one (built on first use)
    bool withinBuilt = false;
    auto childOf = [](const NodeKey& k, int i) { return NodeKey{ k.level - 1, k.x * 2 + (i & 1), k.y * 2 + ((i >> 1) & 1), k.z * 2 + ((i >> 2) & 1) }; };
    auto readyNode = [&](const NodeKey& k) -> Chunk* { auto n = p.nodes.find(k); return n != p.nodes.end() && n->second->ready ? n->second.get() : nullptr; };
    std::vector<std::pair<float, NodeKey>> bridges;
    // The ready nodes tiling k, finest where every piece is in. Desired ones are left to the draw loop below (it skips
    // those under a kept node); the others (bridges, cached nodes) go to `out`. False: no tiling yet.
    std::function<bool(const NodeKey&, std::vector<Chunk*>&)> cover = [&](const NodeKey& k, std::vector<Chunk*>& out) -> bool {
        if (desiredSet.count(k)) return readyNode(k) != nullptr;
        if (!desiredWithin.count(k)) return true; // nothing desired in it: nothing drawn there
        const size_t mark = out.size();
        bool all = true;
        for (int i = 0; i < 8 && all; ++i) all = cover(childOf(k, i), out);
        if (all) return true;
        out.resize(mark);
        if (Chunk* c = readyNode(k)) { out.push_back(c); return true; }
        return false;
    };
    // The bridges under k: each level's 8 children (those with desired nodes inside, not desired themselves), going down
    // through the child nearest the camera until a desired node.
    auto requestBridges = [&](NodeKey k) {
        while (k.level > 0 && !desiredSet.count(k)) {
            NodeKey next{}; float best = 1e30f;
            for (int i = 0; i < 8; ++i) {
                const NodeKey ch = childOf(k, i);
                if (!desiredWithin.count(ch)) continue;
                const Vector3 lo = ch.origin();
                const float d = DistanceToBox(camLocal, lo, Vector3AddValue(lo, ch.size()));
                if (d < best) { best = d; next = ch; }
                if (desiredSet.count(ch)) continue; // requested as a desired node
                if (!keepSet.insert(ch)) continue;  // seen already this selection (a fading copy of the same kept node)
                if (auto n = p.nodes.find(ch); n != p.nodes.end()) {
                    n->second->lastWanted = now;
                    if (n->second->ready || !n->second->background) continue; // built or building for the view
                }
                bridges.push_back({ 0.0f, ch }); // first: a level takes over only once all 8 are in
            }
            if (best >= 1e30f) break;
            k = next;
        }
    };
    std::vector<Chunk*> retained;
    static FlatKeySet retainedSet;
    retainedSet.reset(256);
    for (Chunk* c : p.drawList) {
        if (desiredSet.count(c->key)) continue;
        bool keep = pendingWithin.count(c->key) > 0;                // a pending desired node lies inside it
        for (NodeKey k = parentOf(c->key); !keep && k.level <= p.rootLevel; k = parentOf(k))
            keep = pendingDesired.count(k) > 0;                      // inside a pending desired node
        if (!keep) continue;
        const Vector3 lo = c->key.origin();
        // (#2723) near the camera: within a quarter of its own size (GUESS)
        if (bridgeOn && c->key.level > 0 && pendingWithin.count(c->key) && DistanceToBox(camLocal, lo, Vector3AddValue(lo, c->key.size())) <= 0.25f * c->key.size()) {
            if (!withinBuilt) {
                desiredWithin.reset(desired.size() * 2);
                for (const NodeKey& d : desired)
                    for (NodeKey k = d; k.level <= p.rootLevel; k = parentOf(k)) if (!desiredWithin.insert(k)) break;
                withinBuilt = true;
            }
            requestBridges(c->key);
            std::vector<Chunk*> tiles;
            bool ok = true;
            for (int i = 0; i < 8 && ok; ++i) ok = cover(childOf(c->key, i), tiles);
            if (ok) {
                for (Chunk* t : tiles) if (retainedSet.insert(t->key)) retained.push_back(t);
                continue;
            }
        }
        if (retainedSet.insert(c->key)) retained.push_back(c);
    }
    std::vector<std::pair<float, NodeKey>> toRequest;
    for (const auto& b : bridges) { RequestNode(p, b.second, b.first); toRequest.push_back(b); }
    std::vector<Chunk*> draw = retained;
    for (const NodeKey& d : desired) {
        auto n = p.nodes.find(d);
        if (n == p.nodes.end()) continue; // requested on a later frame (#258 cap)
        Chunk* c = n->second.get();
        if (!c->ready) continue;
        bool coveredByCoarser = false;
        if (!retainedSet.empty())
            for (NodeKey k = parentOf(d); !coveredByCoarser && k.level <= p.rootLevel; k = parentOf(k)) coveredByCoarser = retainedSet.count(k) > 0;
        if (!coveredByCoarser) draw.push_back(c);
    }
    // LOD cross-fade (#243): a node leaving the list because a finer or coarser one now covers its place stays drawn for
    // Chunk::kLodFadeSeconds, dissolving into its replacement (the pair split the pixels by one screen noise, lighting.fs), so the
    // switch is no longer a pop. Nodes leaving for other reasons (out of range) just go. RAYLIBGAME_LOD_FADE=0: off.
    static const bool lodFadeOn = !(getenv("RAYLIBGAME_LOD_FADE") && getenv("RAYLIBGAME_LOD_FADE")[0] == '0');
    // Not while the camera moves fast (lodSettings.fast, > 15 m/s): flying swaps ~20 nodes a frame, and keeping each for the
    // fade cost ~0.5 ms of CPU a frame (quiet-window A/B) for pops nobody sees at that speed. Nodes dropped then lose any
    // fade-out mark, so one coming back later isn't drawn half faded.
    // (#2802) Nor for 1 s after a camera jump (GUESS): the whole view changed, so there is no pop to hide, and each level
    // arriving at the eye (7 -> 6 -> ... -> 0 within ~0.3 s, perf/teleport-refine) kept the coarse one dissolving for
    // another 0.35 s: level 0 settled at the eye after a median 0.38 s, but the last coarse node went only at 0.74 s.
    // RAYLIBGAME_LOD_JUMP_FADE=1: fade after jumps too (A/B).
    static const bool jumpFade = getenv("RAYLIBGAME_LOD_JUMP_FADE") && getenv("RAYLIBGAME_LOD_JUMP_FADE")[0] == '1';
    const bool afterJump = !jumpFade && GetTime() - gCamJumpAt < 1.0;
    if (lodFadeOn && (lodSettings.fast || afterJump)) {
        for (Chunk* c : p.drawList) if (c->fadeOut) { c->fadeOut = false; c->fadeT0 = -1.0; }
    } else if (lodFadeOn && !p.drawList.empty()) {
        const double now = GetTime();
        static FlatKeySet newSet, newWithin, oldSet, goneSet, goneWithin; // new list (+ ancestors), old list, replaced (+ ancestors)
        newSet.reset(draw.size()); newWithin.reset(draw.size());
        for (Chunk* c : draw) { newSet.insert(c->key); for (NodeKey k = parentOf(c->key); k.level <= p.rootLevel; k = parentOf(k)) if (!newWithin.insert(k)) break; }
        oldSet.reset(p.drawList.size()); goneSet.reset(64); goneWithin.reset(64);
        std::vector<Chunk*> keep;
        for (Chunk* c : p.drawList) {
            oldSet.insert(c->key);
            if (newSet.count(c->key)) { if (c->fadeOut) { c->fadeOut = false; c->fadeT0 = -1.0; } continue; } // still (or again) in the list
            if (c->fadeOut) { // fading out already
                if (now - c->fadeT0 < Chunk::kLodFadeSeconds) keep.push_back(c); else { c->fadeOut = false; c->fadeT0 = -1.0; }
                continue;
            }
            bool replaced = newWithin.count(c->key) > 0; // finer nodes now inside it
            for (NodeKey k = parentOf(c->key); !replaced && k.level <= p.rootLevel; k = parentOf(k)) replaced = newSet.count(k) > 0; // a coarser one over it
            if (!replaced) continue;
            c->fadeOut = true; c->fadeT0 = now; keep.push_back(c); ++gLodFades;
            goneSet.insert(c->key);
            for (NodeKey k = parentOf(c->key); k.level <= p.rootLevel; k = parentOf(k)) if (!goneWithin.insert(k)) break;
        }
        if (!goneSet.empty())
            for (Chunk* c : draw) { // the replacements: new in the list where a node went away
                if (oldSet.count(c->key)) continue;
                bool overlaps = goneWithin.count(c->key) > 0;
                for (NodeKey k = parentOf(c->key); !overlaps && k.level <= p.rootLevel; k = parentOf(k)) overlaps = goneSet.count(k) > 0;
                if (overlaps) { c->fadeT0 = now; c->fadeOut = false; }
            }
        for (Chunk* c : keep) draw.push_back(c);
        // (Faded-out nodes leave the list in Planetoid::draw, not by re-running this every frame: #243 walk cost.)
    }
    // Nearest first (front to back): the depth test then rejects most of the terrain hidden behind
    // nearer hills before the (costly) terrain shader runs on it. Unsorted, much of the screen was
    // shaded two or three times over: about a quarter of the frame.
    {
        std::vector<std::pair<float, Chunk*>> byDist;
        byDist.reserve(draw.size());
        for (Chunk* c : draw) { const Vector3 lo = c->key.origin(); byDist.push_back({ DistanceToBox(camLocal, lo, Vector3AddValue(lo, c->key.size())), c }); }
        std::sort(byDist.begin(), byDist.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        for (size_t i = 0; i < draw.size(); ++i) draw[i] = byDist[i].second;
    }
    {   // (#1418) Gaps: desired nodes not ready that no kept node covers (an ancestor kept, or a kept node inside it). The
        // finer kept nodes' ancestors in a set, so the test is a walk up each desired node's ancestors, not all pairs.
        static FlatKeySet keptWithin;
        keptWithin.reset(retained.size() * 4 + 16);
        for (const Chunk* r : retained)
            for (NodeKey k = r->key; k.level <= p.rootLevel; k = parentOf(k)) if (!keptWithin.insert(k)) break;
        int uncovered = 0;
        for (const NodeKey& d : desired) {
            auto n = p.nodes.find(d);
            if (n != p.nodes.end() && n->second->ready) continue;
            bool covered = keptWithin.count(d) > 0;
            for (NodeKey k = parentOf(d); !covered && k.level <= p.rootLevel; k = parentOf(k)) covered = retainedSet.count(k) > 0;
            if (!covered) ++uncovered;
        }
        gLodUncovered[p.id] = uncovered;
    }
    if (gScenarioDrawTerrain) p.prevDrawList = p.drawList; // #4834: keep the outgoing list for the LOD pop meter only when a scenario hook is set (default: no copy)
    p.drawList = std::move(draw);

    // Clip the one-cell overlap on axes where the +neighbour is drawn at the same level (it would
    // duplicate that neighbour's surface and z-fight); keep it toward other levels to hide cracks.
    static FlatKeySet drawn; // also "on screen" for the frees below; buffers live on, swapped with the body
    drawn.reset(p.drawList.size());
    for (Chunk* c : p.drawList) drawn.insert(c->key);
    for (Chunk* c : p.drawList) {
        const NodeKey k = c->key;
        const Vector3 o = k.origin();
        // Keep a quarter cell past the shared face: each chunk has its own model matrix, so vertices
        // on the face can land a hair apart; both build this strip from the same samples, so the
        // duplicated sliver is identical surface and does not z-fight.
        const float s = k.size() + 0.25f * (float)k.stride();
        c->clipMax.x = drawn.count({ k.level, k.x + 1, k.y, k.z }) ? o.x + s : 1e30f;
        c->clipMax.y = drawn.count({ k.level, k.x, k.y + 1, k.z }) ? o.y + s : 1e30f;
        c->clipMax.z = drawn.count({ k.level, k.x, k.y, k.z + 1 }) ? o.z + s : 1e30f;
    }
    p.syncDrawRecs(); // (#4869) the list, its fades and clips are final

    p.lodPendDrawn.clear();
    for (Chunk* c : p.drawList) p.lodPendDrawn.push_back(c->key);
    // (#5302) Keep this published selection's sets on the body for the free sweeps: keepSet here
    // includes the bridge nodes (inserted by requestBridges), so a bridge still building is
    // spared by the sweep instead of being freed and re-requested (#2723).
    // Swap, not move: the body's old buffers serve the next selection.
    std::swap(p.lodDesiredSet, desiredSet);
    std::swap(p.lodKeepSet, keepSet);
    std::swap(p.lodDrawnSet, drawn);
    LodPartMax(p.lodMaxKeepDrawMs, partT0);
    return (int)toRequest.size();
}

// (#5302) The free sweep, on its own frame in a split selection. Uses the pending sets of the
// last published selection of this body.
static void LodSweep(Planetoid& p, double now) {
    PROFILE_SCOPE("UpdateLod: sweep");
    // Free nodes that are neither desired, on screen, kept for the telescope nor in the preload ring (late results for
    // them are dropped). A node still building is freed at once, which cancels its queued work. Built ones go to the
    // chunk cache (#295): they stay until the cached nodes hold more than cacheVertices or the body has more than
    // cacheNodes nodes, then the least recently wanted go first - turning around or doubling back reuses them
    // instead of building them again (it was a fixed 4 s hold, #258). At most kMaxFrees a frame: freeing thousands at
    // once (closing the telescope) hitched.
    const int kMaxFrees = gStreamOld ? INT_MAX : 256;
    // The full pass costs ~1-3 ms with the preload ring's ~40k nodes: at most 4 times a second (or straight on when it
    // stopped at kMaxFrees). Undesired builds are cancelled up to 0.25 s later. Due check first:
    // the sets below are the body's stored ones, built once in LodPhase2.
    if (!gStreamOld && now - p.lastFreeSweep < 0.25) return;
    p.lastFreeSweep = now;
    const auto& desiredSet = p.lodDesiredSet; const auto& drawn = p.lodDrawnSet; const auto& keepSet = p.lodKeepSet;
    std::vector<std::pair<double, NodeKey>> cached;
    int frees = 0;

    auto vertsOf = [](const Chunk& c) -> long long { return c.arena.valid() ? c.arena.vCount : c.mesh.vertexCount; };
    long long cachedVerts = 0; // the cache's own vertices: the preload ring and the view are not counted against it
    const auto walkT0 = std::chrono::steady_clock::now();
    for (auto it = p.nodes.begin(); it != p.nodes.end();) {
        const Chunk* c = it->second.get();
        if (c->inRing) { ++it; continue; } // most nodes: no lookups
        const bool keep = desiredSet.count(it->first) || drawn.count(it->first) || keepSet.count(it->first);
        if (keep) { ++it; continue; }
        if (c->ready && !gStreamOld) { cached.push_back({ c->lastWanted, it->first }); cachedVerts += vertsOf(*c); ++it; continue; }
        if (frees >= kMaxFrees) { p.lodDirty = true; p.lastFreeSweep = -1e9; ++it; continue; } // the rest next frame
        NoteNodeFreed(p.id, it->first);
        p.requestedVersion.erase(it->first);
        it = p.nodes.erase(it);
        ++frees;
    }
    LodPartMax(p.lodMaxSweepWalkMs, walkT0);
    const auto freesT0 = std::chrono::steady_clock::now();

    size_t cachedCount = cached.size();
    // Also while the terrain arena is over 85% full: the cache must never make it regrow (a GB-sized copy: a 30 ms frame
    // closing the telescope, whose zoomed nodes all landed in the cache at once). The old 4 s hold had this check.
    const ArenaStats as = TerrainArena_Stats();
    long long arenaUsed = as.vertices;
    const long long arenaLimit = (long long)as.vertexCapacity * 85 / 100;
    // (#1603) One cache budget for all bodies (the others' cached nodes as of their last sweep count against it too).
    long long othersVerts = 0; size_t othersCount = 0;
    for (const auto& [id, use] : gCacheUse) if (id != p.id) { othersVerts += use.first; othersCount += use.second; }
    const long long budgetVerts = (long long)(lodSettings.cacheVertices * DetailScale());
    const size_t budgetNodes = (size_t)(lodSettings.cacheNodes * DetailScale());
    auto over = [&] { return cachedVerts + othersVerts > budgetVerts || cachedCount + othersCount > budgetNodes || (as.vertexCapacity > 0 && arenaUsed > arenaLimit); };
    if (!cached.empty() && over()) {
        std::sort(cached.begin(), cached.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        size_t i = 0;
        for (; i < cached.size() && over(); ++i) {
            if (frees >= kMaxFrees) { p.lodDirty = true; p.lastFreeSweep = -1e9; break; }
            auto it = p.nodes.find(cached[i].second);
            cachedVerts -= vertsOf(*it->second);
            arenaUsed -= vertsOf(*it->second);
            NoteNodeFreed(p.id, it->first);
            p.requestedVersion.erase(it->first);
            p.nodes.erase(it);
            --cachedCount;
            ++frees;
            ++gEvicted;
        }
        cached.erase(cached.begin(), cached.begin() + (std::ptrdiff_t)i);
    }
    LodPartMax(p.lodMaxSweepFreesMs, freesT0);
    gCachedCount[p.id] = (int)cached.size();
    gCacheUse[p.id] = { cachedVerts, cached.size() }; // (#1603) its share of the shared budget
}

static int gLodSplitTest = -1; // -1: ask the environment; tests set 0/1 and restore -1 (MinGW has no setenv)
static bool LodSplitOn() {
    if (gLodSplitTest >= 0) return gLodSplitTest == 1;
    static const bool on = getenv("RAYLIBGAME_LOD_SPLIT") && getenv("RAYLIBGAME_LOD_SPLIT")[0] == '1'; return on;
}

// (#5302) The free sweep sliced by bucket: each sweep frame walks one eighth of the
// unordered_map's buckets (begin(b) .. end(b)), collecting ready candidates (key, lastWanted,
// vertex count) and freeing unready nodes at once. After the last slice the list is sorted
// once and freed from a read position, at most 256 a frame and at most 512 entries looked at.
// The pass ends when the list is used up or the body is under budget again; only then does the
// next walk start. Every free re-checks the node is
// still there, not in the ring, not in the body's current desired/drawn/keep sets, and its
// lastWanted is unchanged. A changed bucket count restarts the walk; more than 3 restarts in
// a row finish the walk in one frame. No iterator is kept between frames.
static void LodSweepSliced(Planetoid& p, double now) {
    const auto walkT0 = std::chrono::steady_clock::now();
    PROFILE_SCOPE("UpdateLod: sweep");
    auto vertsOf = [](const Chunk& c) -> long long { return c.arena.valid() ? c.arena.vCount : c.mesh.vertexCount; };
    const int kMaxFrees = 256, kMaxLook = 512;
    if (!p.lodSweepActive) {
        if (now - p.lastFreeSweep < 0.25) return; // not due
        p.lodSweepActive = true; p.lodSweepBucket = 0; p.lodSweepRestarts = 0;
        p.lodSweepBucketCount = p.nodes.bucket_count();
        p.lodSweepPending.clear(); p.lodSweepPendingPos = 0; p.lodSweepCached.clear(); p.lodSweepPos = 0; p.lodSweepVerts = 0;
        p.lastFreeSweep = now;
    }
    bool finishAll = false;
    if (p.lodSweepBucket <= 7 && p.nodes.bucket_count() != p.lodSweepBucketCount) {
        // Bucket count changed mid-walk: start again from the first bucket.
        if (++p.lodSweepRestarts > 3) {
            finishAll = true; // finish this walk in one frame, so it can't restart forever
            p.lodSweepBucket = 0; p.lodSweepPending.clear(); p.lodSweepPendingPos = 0; p.lodSweepCached.clear();
            p.lodSweepPos = 0; p.lodSweepVerts = 0; p.lodSweepBucketCount = p.nodes.bucket_count();
        } else {
            p.lodSweepBucket = 0; p.lodSweepPending.clear(); p.lodSweepPendingPos = 0; p.lodSweepCached.clear();
            p.lodSweepPos = 0; p.lodSweepVerts = 0; p.lodSweepBucketCount = p.nodes.bucket_count();
        }
    }
    int frees = 0;
    auto processKey = [&](const NodeKey& k) -> bool { // false = cap hit, resume this key next frame
        auto it = p.nodes.find(k);
        if (it == p.nodes.end()) return true;
        const Chunk* c = it->second.get();
        if (c->inRing) return true;
        if (p.lodDesiredSet.count(k) || p.lodDrawnSet.count(k) || p.lodKeepSet.count(k)) return true;
        if (c->ready) { p.lodSweepCached.push_back({ c->lastWanted, k, vertsOf(*c) }); p.lodSweepVerts += vertsOf(*c); return true; }
        if (frees >= kMaxFrees) return false;
        NoteNodeFreed(p.id, k);
        p.requestedVersion.erase(k); p.nodes.erase(it); ++frees; return true;
    };
    while (p.lodSweepBucket <= 7) {
        if (!p.lodSweepPending.empty()) {
            // Resume a cap-hit slice from its pending keys (read position, no erase): once drained,
            // advance to the next bucket range instead of collecting this one again.
            while (p.lodSweepPendingPos < p.lodSweepPending.size() && frees < kMaxFrees) {
                if (!processKey(p.lodSweepPending[p.lodSweepPendingPos])) break;
                ++p.lodSweepPendingPos;
            }
            if (p.lodSweepPendingPos < p.lodSweepPending.size()) break; // cap hit again: resume next frame
            p.lodSweepPending.clear(); p.lodSweepPendingPos = 0;
            ++p.lodSweepBucket;
            if (!finishAll || frees >= kMaxFrees) break;
            continue;
        }
        if (frees >= kMaxFrees) break;
        const size_t total = p.nodes.bucket_count();
        const size_t b0 = total * (size_t)p.lodSweepBucket / 8, b1 = total * (size_t)(p.lodSweepBucket + 1) / 8;
        std::vector<NodeKey> slice;
        for (size_t b = b0; b < b1; ++b)
            for (auto it = p.nodes.begin((size_t)b); it != p.nodes.end((size_t)b); ++it) slice.push_back(it->first);
        for (size_t i = 0; i < slice.size(); ++i) {
            if (!processKey(slice[i])) { // cap hit: keep this key and the rest for next frame, no re-collection
                p.lodSweepPending.assign(slice.begin() + (std::ptrdiff_t)i, slice.end());
                p.lodSweepPendingPos = 0;
                break;
            }
        }
        if (p.lodSweepPending.empty()) ++p.lodSweepBucket;
        if (!finishAll || frees >= kMaxFrees || !p.lodSweepPending.empty()) break;
    }
    LodPartMax(p.lodMaxSweepWalkMs, walkT0);
    if (p.lodSweepBucket <= 7) return; // walk continues next frame
    if (p.lodSweepBucket == 8) { // walk done: sort once, then free from the list
        std::sort(p.lodSweepCached.begin(), p.lodSweepCached.end(), [](const auto& a, const auto& b) { return a.lastWanted < b.lastWanted; });
        p.lodSweepBucket = 9;
    }
    const ArenaStats as = TerrainArena_Stats();
    long long arenaUsed = as.vertices;
    const long long arenaLimit = (long long)as.vertexCapacity * 85 / 100;
    long long othersVerts = 0; size_t othersCount = 0;
    for (const auto& [id, use] : gCacheUse) if (id != p.id) { othersVerts += use.first; othersCount += use.second; }
    const long long budgetVerts = (long long)(lodSettings.cacheVertices * DetailScale());
    const size_t budgetNodes = (size_t)(lodSettings.cacheNodes * DetailScale());
    auto over = [&] { return p.lodSweepVerts + othersVerts > budgetVerts || (p.lodSweepCached.size() - p.lodSweepPos) + othersCount > budgetNodes || (as.vertexCapacity > 0 && arenaUsed > arenaLimit); };
    const auto freesT0 = std::chrono::steady_clock::now();
    int looked = 0;
    while (p.lodSweepPos < p.lodSweepCached.size() && over() && frees < kMaxFrees && looked < kMaxLook) {
        const auto cand = p.lodSweepCached[p.lodSweepPos];
        auto it = p.nodes.find(cand.key);
        ++looked;
        if (it == p.nodes.end()) { p.lodSweepVerts -= cand.verts; ++p.lodSweepPos; continue; } // gone already
        const Chunk* c = it->second.get();
        if (c->inRing || c->lastWanted != cand.lastWanted || p.lodDesiredSet.count(cand.key) || p.lodDrawnSet.count(cand.key) || p.lodKeepSet.count(cand.key)) {
            p.lodSweepVerts -= cand.verts; ++p.lodSweepPos; continue; // no longer a candidate
        }
        p.lodSweepVerts -= cand.verts; arenaUsed -= cand.verts;
        NoteNodeFreed(p.id, it->first);
        p.requestedVersion.erase(it->first); p.nodes.erase(it);
        ++p.lodSweepPos; ++frees; ++gEvicted;
    }
    LodPartMax(p.lodMaxSweepFreesMs, freesT0);
    // A pass ends when the candidate list is used up or the body is under budget again (as the
    // unsliced sweep does): publish what is left in the list first, then drop the list.
    gCachedCount[p.id] = (int)(p.lodSweepCached.size() - p.lodSweepPos);
    gCacheUse[p.id] = { p.lodSweepVerts, p.lodSweepCached.size() - p.lodSweepPos }; // (#1603) its share of the shared budget
    if (p.lodSweepPos >= p.lodSweepCached.size() || !over()) {
        p.lodSweepCached.clear(); p.lodSweepPos = 0; p.lodSweepVerts = 0;
        p.lodSweepActive = false; p.lodSweepBucket = 0; ++p.lodSweepPasses;
    }
}
static bool LodOneFrame(Planetoid& p, const Vector3& camLocal) {
    return p.drawList.empty() || gStreamOld || lodSettings.zoom > 1.0f || GetTime() - gCamJumpAt < 1.0 ||
           (p.lodPhase != 0 && p.field.get() != p.lodPendField);
}
static int UpdateLod(Planetoid& p, Vector3 cameraRender) {
    PROFILE_FUNCTION();
    const Vector3 camLocal = p.toLocal(cameraRender);
    LodView view; view.cam = camLocal;
    if (lodSettings.zoom > 1.0f) {
        view.dir = p.dirToLocal(lodSettings.zoomDir);
        // (#1579, telescope 64x at ~10 FPS) The LOD refines what's in view as if at most 16x closer (GUESS): 64x asked for far
        // more nodes than the view shows and the selection cost several ms a frame.
        view.zoom = std::min(lodSettings.zoom, kMaxLodZoom);
        view.halfAngle = lodSettings.zoomHalfAngle;
    }
    if (LodSplitOn() && !LodOneFrame(p, camLocal)) {
        if (p.lodSweepActive && p.lodPhase != 1) LodSweepSliced(p, GetTime()); // no sweep while a selection is pending: it would read the previous selection's sets and free a node only the pending one wants; frame 3 starts it after LodPhase2
        if (p.lodPhase == 1) { // frame 2: keep and draw, publish
            ++p.lodSplitPhases;
            const int bridges = LodPhase2(p);
            p.lodPhase = 2;
            return bridges;
        }
        if (p.lodPhase == 2) { // frame 3: start the sliced sweep if it is due
            ++p.lodSplitPhases;
            if (!p.lodSweepActive) LodSweepSliced(p, GetTime());
            p.lodPhase = 0;
            return 0;
        }
        if (!p.lodDirty && Vector3DistanceSqr(camLocal, p.lodCamLocal) < 1.0f) return 0;
        const double nowSel = GetTime();
        if (lodSettings.zoom > 1.0f && Vector3DistanceSqr(camLocal, p.lodCamLocal) < 1.0f && nowSel - p.lodSelectedAt < 0.1) return 0;
        p.lodSelectedAt = nowSel;
        p.lodDirty = false;
        p.lodCamLocal = camLocal;
        p.lodPendField = p.field.get();
        ++p.lodSplitPhases;
        const int req = LodPhase1(p, camLocal, view);
        p.lodPhase = 1;
        return req;
    }
    if (p.lodPhase != 0) { p.lodPhase = 0; p.lodDirty = true; } // one-frame case in the middle: drop the running selection and do a whole one below this frame (frame 1 already cleared lodDirty)
    // Nothing to do while the camera (in body space) stays within 1 m of the last selection and no
    // results or edits arrived: the smallest node splits at lodFactor * 32 m, so 1 m is invisible.
    if (!p.lodDirty && Vector3DistanceSqr(camLocal, p.lodCamLocal) < 1.0f) return 0;
    const double nowSel = GetTime();
    // (#1579) Zoomed, the streaming's arriving builds made it dirty every frame, and each zoomed selection costs several ms:
    // with the camera still (under 1 m), re-select at most 10 times a second (it stays dirty meanwhile).
    if (lodSettings.zoom > 1.0f && Vector3DistanceSqr(camLocal, p.lodCamLocal) < 1.0f && nowSel - p.lodSelectedAt < 0.1) return 0;
    p.lodSelectedAt = nowSel;
    p.lodDirty = false;
    p.lodCamLocal = camLocal;
    p.lodPendField = p.field.get();
    const int req = LodPhase1(p, camLocal, view);
    const int bridges = LodPhase2(p);
    if (LodSplitOn() && p.lodSweepActive) LodSweepSliced(p, GetTime()); // a sliced walk goes on until done, even on a one-frame selection
    else LodSweep(p, GetTime());
    return req + bridges;
}

// Preload ring step (#294/#296) for one body: re-centre on the camera when it moved a quarter of the radius, then
// request up to `spare` ring nodes nobody asked for yet (background priority, so the view's builds go first).
static void UpdatePreload(Planetoid& p, Vector3 cameraRender, int& spare) {
    PreloadRing& ring = gPreload[p.id];
    const float r = lodSettings.preloadRadius / std::max(p.scale, 1e-6f);
    const Vector3 c = p.toLocal(cameraRender);
    bool near = r > 0.0f && !gStreamOld && !p.vehicle && p.field;
    if (near && !p.flat) {
        const float dc = Vector3Length(c); // the ball must reach the terrain band
        near = dc - r < p.field->maxRadius() + 24.0f && dc + r > p.field->minRadius();
    }
    if (!near) {
        if (!ring.keys.empty()) { // its nodes go to the cache
            for (const NodeKey& k : ring.keys) if (auto it = p.nodes.find(k); it != p.nodes.end()) it->second->inRing = false;
            ring = PreloadRing{}; p.lodDirty = true;
        }
        return;
    }
    const double now = GetTime();
    // Paused while the camera moves faster than running pace against the body (flying, falling): the ring there would
    // be stale before it was built, and its builds cost ~1.7 ms of GPU time a frame flying at 55 m/s (#296). The spawn
    // preload ignores this.
    {
        const double dt = now - ring.lastTime;
        if (ring.lastCam.x < 1e29f && dt > 0.0 && dt < 1.0 && Vector3DistanceSqr(c, ring.lastCam) < 50.0f * 50.0f) { // a bigger step is a teleport
            const float v = Vector3Distance(c, ring.lastCam) / (float)dt, a = (float)std::min(1.0, dt * 4.0);
            ring.speed += (v - ring.speed) * a;
        }
        ring.lastCam = c; ring.lastTime = now;
    }
    const bool paused = !gPreloadUrgent && ring.speed > kRingMaxSpeed;
    // Moved a quarter of the radius from the ring (or the one being collected): collect the next one on a worker.
    const Vector3 aimed = ring.job ? ring.job->centre : ring.centre;
    if (!ring.job && !paused && Vector3DistanceSqr(c, aimed) > r * r / 16.0f) {
        RingParams rp;
        rp.field = p.field;
        rp.planet = p.flat ? nullptr : dynamic_cast<const PlanetField*>(p.field.get());
        rp.flat = p.flat; rp.minHeight = p.minHeight; rp.maxHeight = p.maxHeight;
        rp.occluder = p.field->occluderRadius() * p.scale;
        rp.lodFactor = lodSettings.detailFactor; // the walking detail: the ring is paused when moving fast anyway (#297)
        rp.cap = Residency_RingCap();
        rp.rootLevel = p.rootLevel;
        rp.c = c; rp.r = r;
        const float lc = Vector3Length(c);
        rp.up = p.flat ? Vector3{ 0, 1, 0 } : lc > 1e-3f ? Vector3Scale(c, 1.0f / lc) : Vector3{ 0, 1, 0 };
        rp.cHigh = p.flat ? c : Vector3Add(c, Vector3Scale(rp.up, rp.planet ? kRingAbove + 64.0f : r));
        auto job = std::make_shared<PreloadRing::Job>();
        job->centre = c;
        ring.job = job;
        ring.complete = false;
        std::vector<NodeKey> roots;
        ForEachRoot(p, c, [&](const NodeKey& k) { roots.push_back(k); });
        JobSystem::tagNext(JobTag::RingCollect);
        Jobs().submit(0.0f, /* background (#296): not counted by WorldIdle */ [rp, job, roots] {
            PROFILE_SCOPE("Preload ring");
            for (const NodeKey& k : roots) CollectRing(rp, k, job->keys);
            std::vector<std::pair<float, NodeKey>> order;
            order.reserve(job->keys.size());
            for (const NodeKey& k : job->keys) {
                const Vector3 lo = k.origin();
                order.push_back({ DistanceToBox(rp.c, lo, Vector3AddValue(lo, k.size())) / (1.0f + k.level), k });
            }
            std::sort(order.begin(), order.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            if (order.size() > rp.cap) order.resize(rp.cap); // (#1603) capped: the far, fine nodes go first (the order is distance / (1 + level))
            job->keys.resize(order.size());
            for (size_t i = 0; i < order.size(); ++i) job->keys[i] = order[i].second;
            job->done.store(true);
        }, true);
    }
    if (ring.job && ring.job->done.load()) {
        for (const NodeKey& k : ring.keys) // the old ring becomes the freshest part of the cache
            if (auto it = p.nodes.find(k); it != p.nodes.end()) { it->second->lastWanted = now; it->second->inRing = false; }
        ring.centre = ring.job->centre;
        ring.keys = std::move(ring.job->keys);
        ring.job.reset();
        // Flag the new ring's existing nodes (kept from now on) and count the built ones; nodes flagged later are
        // counted when flagged (the cursor below) or when their first build arrives (IntegrateResult).
        ring.ready = 0;
        for (const NodeKey& k : ring.keys)
            if (auto it = p.nodes.find(k); it != p.nodes.end()) { it->second->inRing = true; ring.ready += it->second->ready ? 1 : 0; }
        ring.cursor = 0; ring.complete = false;
        p.lodDirty = true; // the free loop now protects the new ring
        // Room for it in the terrain arena now, while the ring is still mostly unbuilt: growing later, full, is a
        // GB-sized copy (a 30 ms frame closing the telescope at Medium detail). ~770 vertices a ring node (seed 42,
        // Medium), plus a full cache and the view: a re-centred ring's old part goes to the cache.
        const ArenaStats as = TerrainArena_Stats();
        // The estimate is generous (26 M of 44.6 M used on seed 42): regrow only when it passes the capacity by more than
        // 10%, with 10% headroom. A re-centred ring 2 nodes larger than the spawn ring regrew it whole: a 57 ms frame (#364).
        // (#1603) In use now plus the ring at the vertices a node really averages (many ring nodes are all air or rock: 0), with a
        // quarter to spare. It was the ring x 800 + the whole cache budget (8 M) + 4 M on top: the arena reserved ~2x what it used.
        const WorldStats& wsr = GetWorldStats();
        const double perNode = wsr.nodes > 1000 && as.vertices > 0 ? (double)as.vertices / wsr.nodes : 800.0;
        long long need = (long long)as.vertices + (long long)(ring.keys.size() * perNode * 1.25);
        if (need > as.vertexCapacity + as.vertexCapacity / 10) { // (Reserve creates the arena if it is not up yet)
            need += need / 10;
            // (#1560) A ring near a ring asteroid asked for 146.7 M vertices (880 M indices, ~4.9 GB) with 11 M in use, and the
            // allocation aborted the game. Say which ring, and grow at most by half at a time: this is a head start, not a
            // need (an upload that doesn't fit still grows the arena itself).
            const long long cap = std::max<long long>((long long)as.vertexCapacity * 3 / 2, 8 << 20);
            if (need > cap) {
                LOG_WARN("Arena", "preload ring of %s: %zu nodes (scale %.3g, radius %.0f local) would reserve %.1f M vertices with %.1f M in use: capped at %.1f M\n",
                         p.name.c_str(), ring.keys.size(), p.scale, r, need / 1e6, as.vertices / 1e6, cap / 1e6);
                need = cap;
            }
            const double ipv = std::max(6.0, as.vertices > 0 ? (double)as.indices / as.vertices : 6.0);
            TerrainArena_Reserve((int)std::min<long long>(need, INT_MAX / 2), (int)std::min<long long>((long long)(need * ipv), INT_MAX / 2));
        }
    }
    while (!paused && spare > 0 && ring.cursor < ring.keys.size()) {
        const NodeKey& k = ring.keys[ring.cursor++];
        if (p.requestedVersion.find(k) != p.requestedVersion.end()) { // built, building or cached already
            if (auto it = p.nodes.find(k); it != p.nodes.end() && !it->second->inRing) {
                it->second->inRing = true; // the view made it after the ring was installed
                ring.ready += it->second->ready ? 1 : 0;
            }
            continue;
        }
        const Vector3 lo = k.origin();
        RequestNode(p, k, kBackgroundPriority + DistanceToBox(c, lo, Vector3AddValue(lo, k.size())) / (1.0f + k.level));
        p.nodes.at(k)->inRing = true;
        --spare;
    }
    if (!ring.job) ring.complete = ring.cursor >= ring.keys.size() && ring.ready >= (int)ring.keys.size();
}

static void IntegrateResult(const ChunkMeshData& r) {
    Planetoid* p = Planetoid::find(r.planetoidId);
    if (!p) return;                                                        // planetoid was destroyed
    auto v = p->requestedVersion.find(r.key);
    if (v == p->requestedVersion.end() || v->second != r.version) { ++gDropped; return; } // superseded or freed
    auto it = p->nodes.find(r.key);
    if (it == p->nodes.end()) return;

    buildMsTotal += r.buildMs;
    sampleMsTotal += r.sampleMs;
    buildCount++;
    if (r.overflow) LOG_ERROR("World", "Node L%d (%d,%d,%d) exceeds 65535 vertices; skipped\n", r.key.level, r.key.x, r.key.y, r.key.z);
    const bool wasReady = it->second->ready;
    const double probeMs = World_ArrivalNowMs();
    it->second->setMesh(r);
    if (!r.waterOnly) { it->second->builtEditRev = r.editRev; HoleProbeUploaded(p->id, r.key, r.editRev, World_ArrivalNowMs() - probeMs); } // water-only results don't rebuild ground
    TraceMark(r.planetoidId, r.key, &NodeTrace::uploaded);
    if (!wasReady && it->second->inRing)
        if (auto ring = gPreload.find(p->id); ring != gPreload.end()) ++ring->second.ready; // (#294 progress)
    // Readiness changed: the draw list may change. Not for a preload-ring build (#296): the view did not ask for
    // it (it re-requests a ring node it wants), and re-selecting after every background upload cost frame time.
    if (!it->second->background) p->lodDirty = true;
}

// (#6170 step 2) Commit one held member: swap its staged mesh in if it is not older than what is drawn.
static void CommitStagedMember(Planetoid* p, const NodeKey& key, EditBatchMember& m) {
    auto node = p->nodes.find(key);
    if (node == p->nodes.end()) return; // freed node: Chunk dtor already dropStaged()ed
    Chunk* chunk = node->second.get();
    if (!chunk->hasStaged) return;
    if (chunk->stagedVersion < chunk->drawnVersion) { chunk->dropStaged(); return; } // never apply older than drawn
    const bool wasReady = chunk->ready;
    chunk->commitStaged();
    chunk->builtEditRev = m.stagedEditRev;
    ++buildCount; TraceMark(p->id, key, &NodeTrace::uploaded);
    if (!wasReady && chunk->inRing) if (auto ring = gPreload.find(p->id); ring != gPreload.end()) ++ring->second.ready;
    if (!chunk->background) p->lodDirty = true;
}
// (#6170 step 2) Swap a whole batch together (or, for unstaged arrived members, integrate their pending result).
static void ReleaseBatch(Planetoid* p, EditBatchRec* batch, const char* reason) {
    if (HoleProbeEnabled()) {
        size_t staged = 0, arrived = 0; // counted just before the release acts on the members
        for (const auto& m : batch->members) { if (m.second.staged) ++staged; if (m.second.arrived) ++arrived; }
        LOG_INFO("HOLEPROBE", "HOLEPROBE batch-release id=%llu frame=%ld reason=%s members=%zu staged=%zu arrived=%zu hold=%d %s\n",
                 (unsigned long long)batch->id, gArrivalFrame, reason, batch->members.size(), staged, arrived, BatchHoldEnabled() ? 1 : 0,
                 HoleProbeMembersStr(batch->members).c_str());
    }
    if (HoleProbeEnabled() && gHoleProbe.active && p->id == gHoleProbe.body)
        for (const auto& m : batch->members) {
            if (!gHoleProbe.batchSet.count(m.first)) continue;
            gHoleProbe.released = true; gHoleProbe.releaseMs = World_ArrivalNowMs();
            if (!m.second.staged && !m.second.arrived) gHoleProbe.pending.push_back({ m.first, gHoleProbe.releaseMs });
            LOG_INFO("HOLEPROBE", "HOLEPROBE member-release id=%llu frame=%ld key=%s level=%d staged=%d arrived=%d sinceEditMs=%.1f\n",
                     (unsigned long long)batch->id, gArrivalFrame, HoleProbeKeyStr(m.first).c_str(), m.first.level, m.second.staged ? 1 : 0,
                     m.second.arrived ? 1 : 0, gHoleProbe.releaseMs - gHoleProbe.armMs);
        }
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<NodeKey> keys;
    for (const auto& m : batch->members) keys.push_back(m.first);
    for (const NodeKey& key : keys) {
        EditBatchMember& m = batch->members[key];
        if (m.staged) { CommitStagedMember(p, key, m); m.staged = false; }
        else if (m.arrived) {
            for (size_t i = 0; i < pendingUploads.size(); ++i) {
                const ChunkMeshData& r = pendingUploads[i];
                if (r.planetoidId != p->id || !(r.key == key)) continue; // drawn check below still applies
                auto node = p->nodes.find(key);
                if (node != p->nodes.end() && r.version < node->second->drawnVersion) continue; // never apply older than drawn
                IntegrateResult(pendingUploads[i]);
                pendingUploads.erase(pendingUploads.begin() + (std::ptrdiff_t)i);
                break;
            }
        }
    }
    gUploadMaxMs = std::max(gUploadMaxMs, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count()); // flush/deadline may exceed budget
    EraseEditBatchesIf([batch](const EditBatchRec& b) { return b.id == batch->id && b.body == batch->body; });
}
static void ReleaseBatches(double nowMs) {
    if (!BatchHoldEnabled()) return;
    for (size_t i = 0; i < gEditBatches.size(); ++i) {
        EditBatchRec& b = gEditBatches[i];
        if (b.members.size() < 2) continue;
        bool allStaged = !b.members.empty(); // normal release needs every member staged; deadline may release unstaged
        for (const auto& m : b.members) if (!m.second.staged) { allStaged = false; break; }
        double deadline = b.startMs >= 0 ? b.startMs + 2000.0 : 1e18; // ms; never extended
        if (b.firstArrivalMs >= 0) deadline = std::min(deadline, b.firstArrivalMs + kBatchHoldDelayMs);
        if (!allStaged && nowMs < deadline) continue;
        if (Planetoid* p = Planetoid::find(b.body)) ReleaseBatch(p, &b, allStaged ? "all-staged" : b.firstArrivalMs >= 0 ? "deadline-D" : "cap-2s"); else gEditBatches.erase(gEditBatches.begin() + (std::ptrdiff_t)i);
        if (i >= gEditBatches.size()) break; // ReleaseBatch erased it
        --i;
    }
}
// Idle for the view: no view or edit build alive, no other foreground job (tree tiles, water classification, the
// far-sphere bake, minimap rows: #296 review), and none of their results waiting for upload. The preload ring's
// background builds do not count (#296): loading screens and scripted tests would wait seconds for the ring.
static bool PipelineIdle() {
    if (BatchHoldEnabled()) for (const auto& b : gEditBatches) if (b.members.size() >= 2) return false;
    if (gForegroundBuilds.load() != 0) return false; // a result is pushed before its build's token is released
    if (!Jobs().foregroundIdle()) return false;
    std::lock_guard<std::mutex> lock(resultsMutex);
    for (const ChunkMeshData& r : results) if (r.priority < kBackgroundPriority) return false;
    for (const ChunkMeshData& r : pendingUploads) if (r.priority < kBackgroundPriority) return false;
    return true;
}

static bool AnyLodPending(Scene& world) {
    for (auto& obj : world.objects)
        if (auto* p = dynamic_cast<Planetoid*>(obj.get()))
            for (auto& n : p->nodes) if (!n.second->ready && !n.second->background) return true;
    return false;
}

void SetLodZoom(Scene& world, float zoom, Vector3 dir, float halfAngle) {
    zoom = std::max(1.0f, zoom);
    LodSettings& s = lodSettings;
    // Re-select when the zoom changes, or the aim moves a quarter of the view (finer is wasted work).
    const bool changed = fabsf(zoom - s.zoom) > 0.01f * zoom ||
                         (zoom > 1.0f && Vector3DotProduct(dir, s.zoomDir) < cosf(std::max(halfAngle, 1e-3f) * 0.25f));
    s.zoom = zoom;
    s.zoomHalfAngle = halfAngle;
    if (!changed) return;
    s.zoomDir = dir;
    // (#1424) Opening or closing the telescope re-selects much of the view in one go: its builds bypass the streaming budget until
    // the view's nodes are in (the budget saw the slow frames of the swap and throttled them: closing took 200-350 ms, was ~25).
    static const bool zoomUrgentOn = !(getenv("RAYLIBGAME_ZOOM_URGENT") && getenv("RAYLIBGAME_ZOOM_URGENT")[0] == '0');
    if (zoomUrgentOn) gZoomUrgent = true;
    for (auto& obj : world.objects)
        if (auto* p = dynamic_cast<Planetoid*>(obj.get())) p->lodDirty = true;
}

namespace { double worldTime = 0.0, followOffset = 0.0, followLag = 0.0; }
double WorldTime() { return worldTime; }
void SetWorldTime(double t) { worldTime = t; followOffset = 0.0; }
// #339: a client follows the server's world clock. Offsets under 2 s are slewed in at 10% of the frame time (spin, orbits,
// the sun and weather never jump); larger ones (a join, a long stall) are taken at once.
void WorldTime_Follow(double serverNow) { followLag = serverNow - worldTime; followOffset = followLag; if (fabs(followOffset) > 2.0) { worldTime = serverNow; followOffset = 0.0; } }
double WorldTime_Lag() { return followLag; }
double WorldTime_Pending() { return followOffset; }

// Place an orbiting body for the current world time (its parent must already be placed).
void PlaceBodyOnOrbit(Planetoid& p) {
    if (!p.orbitParent || Planetoid::find(p.orbitParentId) != p.orbitParent) { p.orbitParent = nullptr; return; }
    const Planetoid& parent = *p.orbitParent;
    const double a = p.orbitPhase + p.orbitRate * worldTime;
    const double c = cos(a), s = sin(a);
    p.worldPos = parent.worldPos + DVec3(c * p.orbitRadius, p.orbitHeight, s * p.orbitRadius);
    const double v = p.orbitRate * p.orbitRadius;
    p.linearVelocity = Vector3Add(parent.linearVelocity, { (float)(-s * v), 0.0f, (float)(c * v) });
}

// (#1279 part 3) A captured Belt rock moves ballistically under its orbit parent's gravity, in
// fixed steps of kCaptureStep s (deterministic; leftover time carries in capturedAccum).
constexpr double kCaptureStep = 0.05; // s: one integration step

double CaptureMu(const Planetoid& b) { // as rocket.cpp's Mu: surface gravity times R squared, m^3/s^2
    const double R = b.gravityRadius > 0.0f ? b.gravityRadius : (double)b.radius * b.scale;
    return (double)b.surfaceGravity * R * R;
}

void CaptureStep(Planetoid& p, double dt) {
    Planetoid* parent = p.orbitParent && Planetoid::find(p.orbitParentId) == p.orbitParent ? p.orbitParent : nullptr;
    p.capturedAccum += dt;
    while (p.capturedAccum >= kCaptureStep) {
        p.capturedAccum -= kCaptureStep;
        if (parent) {
            const DVec3 rel = p.worldPos - parent->worldPos;
            const double r = rel.length();
            if (r > 1.0) p.linearVelocity = Vector3Add(p.linearVelocity, DVec3(rel * (-CaptureMu(*parent) / (r * r * r)) * kCaptureStep).toFloat());
        }
        p.worldPos = p.worldPos + DVec3(p.linearVelocity) * kCaptureStep;
    }
}

// (#1279 part 3) Anchor a captured Belt rock: circularise it at its current radius about its orbit
// parent, prograde in the parent's equatorial (XZ) plane as PlaceBodyOnOrbit does (the formula of
// BeltCapture's anchor-velocity helper (chunk 1 adds it), inlined: engine does not include
// space headers). The rock stays
// captured: it rides the circular orbit ballistically; orbitRadius/orbitPhase stay as they are (a
// captured rock never uses the analytic path). False when not captured, no valid orbit parent, or
// on the parent's axis (no XZ radius).
bool CaptureAnchor(Planetoid& p) {
    if (!p.captured || !p.orbitParent || Planetoid::find(p.orbitParentId) != p.orbitParent) return false;
    const Planetoid& parent = *p.orbitParent;
    const DVec3 rel = p.worldPos - parent.worldPos;
    const double r = rel.length(), tl = sqrt(rel.x * rel.x + rel.z * rel.z);
    if (r <= 1.0 || tl <= 0.0) return false;
    const double v = CaptureMu(parent) > 0.0 ? sqrt(CaptureMu(parent) / r) : 0.0; // m/s at radius r
    p.linearVelocity = Vector3Add(parent.linearVelocity, DVec3(-rel.z * (v / tl), 0.0, rel.x * (v / tl)).toFloat());
    p.capturedAccum = 0.0; // start the fixed steps fresh on the new circular orbit
    return true;
}

void advanceBodies(Scene& world, float dt) {
    // Runs at the start of the frame, before the player/ship update, so riders follow this
    // frame's transform (spinning here after they moved left them one frame behind the surface).
    // Orbits are evaluated from the world clock (not integrated), so they never drift.
    worldTime += dt;
    if (followOffset != 0.0 && dt > 0.0f) { // #339: slewing toward the server's clock
        const double step = std::clamp(followOffset, -0.1 * dt, 0.1 * dt);
        worldTime += step; followOffset -= step;
    }
    bool moved = false;
    for (auto& obj : world.objects) {
        auto* p = dynamic_cast<Planetoid*>(obj.get());
        if (!p) continue;
        if (p->spin.x != 0.0f || p->spin.y != 0.0f || p->spin.z != 0.0f) {
            float* r[3] = { &p->rotation.x, &p->rotation.y, &p->rotation.z };
            const float s[3] = { p->spin.x, p->spin.y, p->spin.z };
            const bool spinChanged = p->spin.x != p->spinPhaseFor.x || p->spin.y != p->spinPhaseFor.y || p->spin.z != p->spinPhaseFor.z;
            for (int k = 0; k < 3; ++k) {
                // The angle is a function of the world clock (#315): phase + spin * time. Something else (a load, a script)
                // set the angle, or the spin changed: take the angle over as the phase at the time before this step.
                if (!p->spinAngleSet || spinChanged || (float)p->spinAngle[k] != *r[k])
                    p->spinPhase[k] = (double)*r[k] - (double)s[k] * (worldTime - (double)dt);
                double a = fmod(p->spinPhase[k] + (double)s[k] * worldTime, 360.0);
                if (a < 0.0) a += 360.0;
                p->spinAngle[k] = a;
                *r[k] = (float)a;
            }
            p->spinPhaseFor = p->spin;
            p->spinAngleSet = true;
        }
        if (p->captured) { CaptureStep(*p, (double)dt); moved = true; } // (#1279 part 3) captured: ballistic, not the analytic path
        else if (p->orbitParent) { PlaceBodyOnOrbit(*p); moved = true; } // parents come first in the list
    }
    if (moved) world.syncRenderPositions();
    if (Star_Active()) world.sunDirection = Star_SunDirection(worldTime).toFloat(); // (#1273) light from the star's position
}

// ---------------------------------------------------------------------------------------------
// Water redraws (#360): the chunk mesher draws every fluid surface from the one water field (waterfield.h). The
// simulation publishes the boxes whose cells changed; the nodes there (every level, found by key arithmetic) are
// marked, and the drawn ones redraw their water alone - at most every 0.1 s near (0.2 / 0.5 / 1 s coarser) - from the
// terrain density they kept (ChunkWaterCache). A node without that cache gets one full rebuild instead.
// ---------------------------------------------------------------------------------------------

static void MarkWaterDirty(Planetoid& p, Vector3 lo, Vector3 hi, int mag, double now) {
    for (int level = 0; level <= p.rootLevel; ++level) {
        const float s = kVoxelSize * (float)(CHUNK_SIZE << level);
        // Nodes whose samples ([origin, origin + (CHUNK_SIZE + 1) * stride]) reach the box: exactly what the chunk's
        // ChunkSampler tests, so a marked node finds the simulated water (#382 review: a wider margin marked coarse nodes
        // that found none, and those got a full rebuild every time).
        const float margin = s / CHUNK_SIZE;
        const int x0 = (int)floorf((lo.x - margin) / s), x1 = (int)floorf(hi.x / s);
        const int y0 = (int)floorf((lo.y - margin) / s), y1 = (int)floorf(hi.y / s);
        const int z0 = (int)floorf((lo.z - margin) / s), z1 = (int)floorf(hi.z / s);
        if ((long long)(x1 - x0 + 1) * (y1 - y0 + 1) * (z1 - z0 + 1) > 4096) continue;
        for (int z = z0; z <= z1; ++z)
            for (int y = y0; y <= y1; ++y)
                for (int x = x0; x <= x1; ++x) {
                    auto it = p.nodes.find(NodeKey{ level, x, y, z });
                    if (it == p.nodes.end()) continue;
                    Chunk& c = *it->second;
                    if (!c.waterDirty) { c.waterDirty = true; c.waterDirtySince = now; c.waterMag = 0; }
                    // Summed, not the largest (#469): each publish is a cell's change of 6+ units since it was last published,
                    // so a slow rise came as 6-7 at a time and never reached a coarse node's gate (8+): it waited the 3 s
                    // fallback. Jitter under 6 never publishes, so the sum doesn't add it up.
                    c.waterMag = std::min(255, c.waterMag + mag);
                }
    }
}

// Water jobs queue by distance like view builds (#382 review: at -0.5 they went ahead of every view build).
static void RequestWater(Planetoid& p, Chunk& c, float priority) {
    c.waterBusy = true;
    c.waterDirty = false;
    c.waterMag = 0;
    std::shared_ptr<const DensityField> field = p.field;
    std::shared_ptr<const ChunkWaterCache> cache = c.waterCache();
    const uint64_t id = p.id;
    const NodeKey key = c.key;
    auto token = std::make_shared<WaterToken>();
    JobSystem::tagNext(JobTag::WaterRebuild);
    Jobs().submit(priority, [field, cache, id, key, token] {
        ChunkMeshData d;
        d.planetoidId = id;
        d.key = key;
        d.waterCache = cache; // which terrain it was cut by: dropped if the chunk has newer terrain by now
        BuildChunkWater(*field, *cache, d);
        ++gWaterBuilds;
        gWaterUs += (long long)(d.buildMs * 1000.0f);
        std::lock_guard<std::mutex> lock(resultsMutex);
        waterResults.push_back(std::move(d));
    });
}

// (#5604) The nodes whose water may lack Minimal's sun flags: a water mesh, a water rebuild or the first build under way.
static bool NeedsSunShutRebuild(const Chunk& c) { return c.waterMesh.vaoId > 0 || c.waterBusy || !c.ready; }

// (#5604) Minimal asked for after meshes were built (gSunShutRefresh): rebuild water, part and micro meshes with its flags.
// The terrain's flag is always written.
static void RefreshSunShutMeshes(Scene& world) {
    static uint32_t seen = 0;
    const uint32_t want = gSunShutRefresh.load();
    if (seen == want) return;
    seen = want;
    for (auto& obj : world.objects) {
        auto* p = dynamic_cast<Planetoid*>(obj.get());
        if (!p) continue;
        if (p->plots)
            for (auto& plot : p->plots->plots) plot->remeshAll();
        const Vector3 cam = p->toLocal(world.camera.position);
        for (auto& [key, c] : p->nodes)
            if (NeedsSunShutRebuild(*c))
                RequestNode(*p, key, c->background ? kBackgroundPriority : DistanceToBox(cam, key.origin(), Vector3AddValue(key.origin(), key.size())) / (1.0f + key.level));
    }
}

static void UpdateWater(Scene& world) {
    const double now = GetTime();
    std::vector<WaterField::Dirty> dirty;
    WaterField::TakeDirty(dirty);
    for (const WaterField::Dirty& d : dirty)
        if (Planetoid* p = Planetoid::find(d.body)) MarkWaterDirty(*p, d.lo, d.hi, d.mag, now);
    std::vector<ChunkMeshData> done;
    { std::lock_guard<std::mutex> lock(resultsMutex); done.swap(waterResults); }
    for (ChunkMeshData& r : done) {
        Planetoid* p = Planetoid::find(r.planetoidId);
        if (!p) continue;
        auto it = p->nodes.find(r.key);
        if (it == p->nodes.end()) continue;
        Chunk& c = *it->second;
        c.waterBusy = false;
        c.waterBuiltAt = now;
        // Cut by terrain the chunk no longer has (a full build after an edit landed meanwhile): drawn again (#382 review).
        if (r.waterCache != c.waterCache()) { c.waterDirty = true; c.waterMag = 255; c.waterDirtySince = now; continue; }
        if (r.waterSeq >= c.waterSeq) c.uploadWater(r);
    }
    // Water caches only for nodes on screen (#382 review: ring and cached nodes kept ~160 KB each, past 128 MB): a node
    // out of the draw list for 5 s drops it; drawn again, its next water change costs one full build.
    // (#4867) A pass starts every 2 s, walks only the chunks that hold a cache and is spread over kSweepSlices frames (freeing
    // many at once, or walking the ~40k-node ring, was a periodic hitch).
    static double lastSweep = 0.0;
    static size_t sweepCursor = 0, sweepStep = 0; // cursor 0: no pass running
    constexpr size_t kSweepSlices = 16;
    if (sweepCursor == 0 && now - lastSweep > 2.0) {
        lastSweep = now;
        sweepCursor = Chunk::waterCachedCount();
        sweepStep = (sweepCursor + kSweepSlices - 1) / kSweepSlices;
    }
    if (sweepCursor > 0) {
        PROFILE_SCOPE("water: sweep"); // (#4867)
        sweepCursor = Chunk::sweepWaterCaches(now, sweepCursor, sweepStep);
    }
    int budget = 64; // water jobs a frame
    // In flight at once: half the workers, so streaming always has the rest (a draining pond kept hundreds a second going).
    const int maxInFlight = std::max(1, (int)Jobs().threadCount() / 2);
    for (auto& obj : world.objects) {
        auto* p = dynamic_cast<Planetoid*>(obj.get());
        if (!p || !p->isActive) continue;
        const Vector3 cam = p->toLocal(world.camera.position);
        PROFILE_SCOPE("drawList:water update");
        for (Chunk* c : p->drawList) {
            c->waterDrawnAt = now;
            if (!c->waterDirty || c->waterBusy || !c->ready || budget <= 0 || gWaterInFlight.load() >= maxInFlight) continue;
            const Vector3 lo = c->key.origin();
            const float dist = DistanceToBox(cam, lo, Vector3AddValue(lo, c->key.size()));
            // Redraw rate by level and by distance (#381): 10 a second within 10 m, down to once a second from 100 m.
            const double byLevel = c->key.level == 0 ? 0.1 : c->key.level <= 2 ? 0.2 : c->key.level <= 4 ? 0.5 : 1.0;
            const double every = std::max(byLevel, std::clamp((double)dist / 100.0, 0.1, 1.0));
            if (now - c->waterBuiltAt < every) continue;
            // Coarser nodes wait for a change they can show (their samples are 0.5-8 m apart: a 2.5 cm step is invisible
            // there), or 3 s (#381).
            static const int kShowMag[5] = { 0, 8, 13, 26, 51 };
            if (c->waterMag < kShowMag[std::min(c->key.level, 4)] && now - c->waterDirtySince < 3.0) continue;
            --budget;
            const float priority = dist / (1.0f + c->key.level);
            if (c->waterCache()) { RequestWater(*p, *c, priority); continue; }
            c->waterDirty = false; c->waterBuiltAt = now;
            // No cache: a full build keeps one - unless no simulated water reaches the node (then nothing to redraw).
            const WaterField::SnapshotPtr snap = WaterField::Current();
            const WaterField::ChunkSampler probe(snap.get(), p->id, lo, Vector3AddValue(lo, (CHUNK_SIZE + 1) * c->key.stride()), true);
            if (!probe.any()) continue;
            ++gWaterFullBuilds;
            RequestNode(*p, c->key, priority);
        }
    }
}

// (#939) Tree update gate: true when TreeSystem::update must run this frame. frame: frames since
// the last run (0 = never); forced: a tree-affecting event since.
static bool TreeUpdateDue(Vector3 camLocal, const Vector3& lastCam, uint64_t frame, bool forced) {
    if (frame == 0 || forced) return true;
    if (frame % 10 == 0) return true; // safety net
    return Vector3Distance(camLocal, lastCam) > 0.25f; // a cut/teleport moves it far
}
struct TreeGateState { Vector3 lastCam{ 0.0f, 0.0f, 0.0f }; uint64_t frame = 0; std::shared_ptr<const TerrainDeltas> lastEdits; };
// One frame of the gate: true = run update now. A run sets frame to 1 (0 stays "never ran"); a skip counts up, so the
// tenth call after a run runs again.
static bool TreeGateStep(TreeGateState& g, Vector3 camLocal, bool forced) {
    if (!TreeUpdateDue(camLocal, g.lastCam, g.frame, forced)) { ++g.frame; return false; }
    g.frame = 1; g.lastCam = camLocal;
    return true;
}
static std::unordered_map<uint64_t, TreeGateState> gTreeGates; // (#939) per body, keyed by body id

// (#6170 diagnostic) Per-frame HOLEPROBE dump for the armed edit; no-op unless enabled and within 60 frames.
static void HoleProbeDump(Scene& world) {
    if (!HoleProbeEnabled() || !gHoleProbe.active) return;
    const long rel = gArrivalFrame - gHoleProbe.startFrame;
    Planetoid* p = Planetoid::find(gHoleProbe.body);
    if (!p) { gHoleProbe.active = false; return; }
    const Vector3 cam = p->toLocal(world.camera.position);
    for (int target = 0; target < 2; ++target) for (int off = -3; off <= 3; off += 3) {
        const Vector3 aim = target ? gHoleProbe.gapFloor : gHoleProbe.gapMid;
        const Vector3 q = Vector3Add(aim, Vector3Scale(Vector3Normalize(Vector3Subtract(aim, cam)), (float)off));
        std::string s;
        for (int level = 0; level <= 7; ++level) {
            const float sz = kVoxelSize * (float)(CHUNK_SIZE << level);
            const NodeKey k{ level, (int)std::floor(q.x / sz), (int)std::floor(q.y / sz), (int)std::floor(q.z / sz) };
            auto n = p->nodes.find(k);
            if (n == p->nodes.end()) continue;
            const bool drawn = std::find(p->drawList.begin(), p->drawList.end(), n->second.get()) != p->drawList.end();
            s += ' ' + HoleProbeKeyStr(k) + (drawn ? "[draw=1" : "[draw=0") + (n->second->hasMesh() ? " mesh=1" : " mesh=0") +
                 (gHoleProbe.batchSet.count(k) ? " batch=in]" : " batch=not]");
        }
        LOG_INFO("HOLEPROBE", "HOLEPROBE ray frame=%ld target=%s off=%d%s\n", gArrivalFrame, target ? "floor" : "mid", off, s.empty() ? " no-node" : s.c_str());
    }
    bool allIn = gHoleProbe.released;
    {
        std::lock_guard<std::mutex> lock(gHoleProbeM);
        for (const auto& w : gHoleProbe.pending) { auto it = gHoleProbe.phases.find(w.key); if (it == gHoleProbe.phases.end() || it->second[5] < 0.0) allIn = false; }
    }
    const double nowMs = World_ArrivalNowMs();
    if (rel > 60 && (allIn || (gHoleProbe.released ? nowMs - gHoleProbe.releaseMs > 5000.0 : nowMs - gHoleProbe.armMs > 10000.0))) {
        for (const NodeKey& k : gHoleProbe.batchSet) LOG_INFO("HOLEPROBE", "%s final\n", HoleProbePhasesStr(k).c_str());
        LOG_INFO("HOLEPROBE", "HOLEPROBE end frame=%ld released=%d allIn=%d\n", gArrivalFrame, gHoleProbe.released ? 1 : 0, allIn ? 1 : 0);
        gHoleProbe.active = false; return;
    }
    if (rel > 60) return;
    size_t batches = 0;
    for (const auto& b : gEditBatches) if (b.body == p->id) ++batches;
    LOG_INFO("HOLEPROBE", "HOLEPROBE frame=%ld rel=%ld frameMs=%.2f hold=%d batches=%zu\n",
             gArrivalFrame, rel, GetFrameTime() * 1000.0f, BatchHoldEnabled() ? 1 : 0, batches);
    std::unordered_set<NodeKey> inDraw;
    for (Chunk* c : p->drawList) inDraw.insert(c->key);
    auto firstSeen = [](const std::unordered_map<NodeKey, long>& seen, const NodeKey& k) -> long {
        auto it = seen.find(k); return it == seen.end() ? -1 : it->second;
    };
    for (const NodeKey& k : gHoleProbe.touched) {
        auto node = p->nodes.find(k);
        const bool exists = node != p->nodes.end();
        const bool requested = p->requestedVersion.count(k) != 0;
        const bool arrived = exists && node->second->ready;
        const bool drawn = inDraw.count(k) != 0;
        HoleProbeRecord(gHoleProbe.firstExists, k, exists);
        HoleProbeRecord(gHoleProbe.firstRequested, k, requested);
        // Pre-existing nodes are already ready/drawn, so first-seen arrived/drawn is meaningless;
        // record instead when the node first carries a mesh built from the armed edit's revision.
        HoleProbeRecord(gHoleProbe.firstNewMesh, k, exists && node->second->builtEditRev >= gHoleProbe.editRev);
        LOG_INFO("HOLEPROBE", "HOLEPROBE node %s exists=%d requested=%u ready=%d hasMesh=%d drawnVersion=%u hasStaged=%d inDraw=%d builtEditRev=%llu firstExists=%ld firstRequested=%ld newMesh=%ld\n",
                 HoleProbeKeyStr(k).c_str(), exists ? 1 : 0,
                 requested ? p->requestedVersion.at(k) : 0,
                 arrived ? 1 : 0, exists && node->second->hasMesh() ? 1 : 0,
                 exists ? node->second->drawnVersion : 0, exists && node->second->hasStaged ? 1 : 0,
                 drawn ? 1 : 0, exists ? (unsigned long long)node->second->builtEditRev : 0,
                 firstSeen(gHoleProbe.firstExists, k), firstSeen(gHoleProbe.firstRequested, k),
                 firstSeen(gHoleProbe.firstNewMesh, k));
    }
    for (Chunk* c : p->drawList) {
        const Vector3 o = c->key.origin();
        const float s = c->key.size();
        if (o.x < gHoleProbe.hi.x && o.x + s > gHoleProbe.lo.x && o.y < gHoleProbe.hi.y && o.y + s > gHoleProbe.lo.y && o.z < gHoleProbe.hi.z && o.z + s > gHoleProbe.lo.z)
            LOG_INFO("HOLEPROBE", "HOLEPROBE cover level=%d %s origin=(%.1f,%.1f,%.1f) size=%.1f\n",
                     c->key.level, HoleProbeKeyStr(c->key).c_str(), o.x, o.y, o.z, s);
    }
    for (int level = 0; level <= 4; ++level) {
        const float s = kVoxelSize * (float)(CHUNK_SIZE << level);
        const int x0 = (int)std::floor(gHoleProbe.lo.x / s), x1 = (int)std::floor(gHoleProbe.hi.x / s);
        const int y0 = (int)std::floor(gHoleProbe.lo.y / s), y1 = (int)std::floor(gHoleProbe.hi.y / s);
        const int z0 = (int)std::floor(gHoleProbe.lo.z / s), z1 = (int)std::floor(gHoleProbe.hi.z / s);
        size_t missing = 0; std::string firstFew;
        for (int x = x0; x <= x1; ++x) for (int y = y0; y <= y1; ++y) for (int z = z0; z <= z1; ++z) {
            NodeKey k{ level, x, y, z };
            const Vector3 o = k.origin();
            if (!(o.x < gHoleProbe.hi.x && o.x + s > gHoleProbe.lo.x && o.y < gHoleProbe.hi.y && o.y + s > gHoleProbe.lo.y && o.z < gHoleProbe.hi.z && o.z + s > gHoleProbe.lo.z)) continue;
            if (!p->nodes.count(k) || !inDraw.count(k)) {
                ++missing;
                if (missing <= 5) { if (!firstFew.empty()) firstFew += ' '; firstFew += HoleProbeKeyStr(k); }
            }
        }
        LOG_INFO("HOLEPROBE", "HOLEPROBE missing level=%d count=%zu first=%s\n", level, missing, firstFew.c_str());
    }
}
void worldUpdate(Scene& world, float uploadBudgetMs) {
    PROFILE_FUNCTION();
    ++gArrivalFrame; // (#6170 step 0) arrival-watch frame clock
    GpuTimer_CpuMark("w-before");
    TerrainGpu_SetBackground(kBackgroundPriority, !gPreloadUrgent); // preload-ring blocks: gently, except during the spawn preload
    {   // (#1122) New GPU density batches by the frame time: both slots while frames are quick, one past 7 ms, one every other
        // frame past 12 ms. Fast flight high up (300 m, 250 m/s) asked for a batch in every free slot every frame and the
        // density compute plus its uploads ate the frame (66 FPS, still falling); the terrain's detail now lags a little
        // instead. Not during the spawn preload or a load. RAYLIBGAME_STREAM_BUDGET=0: as before (A/B).
        static const bool budgetOn = !(getenv("RAYLIBGAME_STREAM_BUDGET") && getenv("RAYLIBGAME_STREAM_BUDGET")[0] == '0');
        static long frameNo = 0;
        ++frameNo;
        // (#545) The frame's busy time, not GetFrameTime: that includes the frame-rate cap's or vsync's wait, so a capped game
        // (60 Hz vsync: 16.7 ms) was throttled as if overloaded while the GPU idled, to ~16 blocks a frame, and the view's
        // terrain fell behind in flight (gaps for a few frames: ~3500 nodes waiting at 60 m/s and 30 FPS).
        // RAYLIBGAME_STREAM_BUDGET_BUSY=0: GetFrameTime as before (A/B).
        static const bool busyOn = !(getenv("RAYLIBGAME_STREAM_BUDGET_BUSY") && getenv("RAYLIBGAME_STREAM_BUDGET_BUSY")[0] == '0');
        // A frame no longer than the cap's (or vsync's) target was held by it, not by work: its CPU busy time says how loaded it
        // was. A frame past the target was really late (CPU, or the GPU at the swap: #1122's flight): its full time, as before.
        const float wallMs = GetFrameTime() * 1000.0f;
        const bool heldByCap = gTargetFrameMs > 0.0f && wallMs <= gTargetFrameMs * 1.1f + 1.0f;
        const float frameMs = busyOn && heldByCap && gFrameBusyMs > 0.0f ? gFrameBusyMs : wallMs;
        // The cap's wait is time the frame had to spare: 7 ms or more of it, both slots (a per-frame limit scales the terrain's
        // throughput with the frame rate: at 30-60 FPS one batch a frame was too few for flight whatever the busy time).
        const bool slack = busyOn && heldByCap && gFrameBusyMs > 0.0f && gTargetFrameMs - gFrameBusyMs >= 7.0f;
        int limit = 2;
        if (budgetOn && !gPreloadUrgent && !gZoomUrgent && generationStart < 0.0 && !slack) limit = frameMs > 12.0f ? (frameNo % 2 == 0 ? 1 : 0) : frameMs > 7.0f ? 1 : 2;
        static const bool budgetLog = getenv("RAYLIBGAME_BUDGET_LOG") && getenv("RAYLIBGAME_BUDGET_LOG")[0] == '1';
        static double lastBudgetLog = 0.0;
        if (budgetLog && GetTime() - lastBudgetLog > 2.0) {
            lastBudgetLog = GetTime();
            printf("budget: wall %.1f ms, busy %.1f ms, target %.1f ms, held by the cap %d, slack %d -> launch limit %d; gpu density queue %d\n",
                   wallMs, gFrameBusyMs, gTargetFrameMs, heldByCap ? 1 : 0, slack ? 1 : 0, limit, TerrainGpu_Pending());
        }
        TerrainGpu_SetLaunchLimit(limit);
        // (#1924) And by their GPU time: the batches a frame launches take only the blocks that fit kDensityMs of GPU at the
        // measured cost per block. A laptop GPU (RTX 2060 Mobile) had the "pre-draw" span at 24.8 ms p95 while streaming: a
        // full batch landed on one frame. Same exceptions as the launch limit. RAYLIBGAME_GPU_DENSITY_MS=N sets it (0: off).
        static const float kDensityMs = getenv("RAYLIBGAME_GPU_DENSITY_MS") ? (float)atof(getenv("RAYLIBGAME_GPU_DENSITY_MS")) : 2.0f; // GUESS
        TerrainGpu_SetFrameBudget(budgetOn && !gPreloadUrgent && !gZoomUrgent && generationStart < 0.0 && !slack ? kDensityMs : 0.0f);
    }
    TerrainGpu_Pump(); // GPU density blocks (Plan 6 step 4): finished batches back to the workers, the next batch out
    GpuTimer_CpuMark("w-gpu-pump");
    // Ring rocks near the camera and near every interest centre (every player, #318) become voxel bodies (and back)
    // before this frame's LOD selection.
    if (!Rings().empty()) {
        std::vector<DVec3> foci{ world.renderOrigin + world.camera.position };
        for (const InterestCentre& c : gInterestCentres)
            if (const Planetoid* b = Planetoid::find(c.body)) foci.push_back(b->toWorldD(DVec3(c.local)));
        for (auto& ring : Rings()) ring->update(world, foci);
    }
    GpuTimer_CpuMark("w-rings");

    const auto tUploads = std::chrono::steady_clock::now(); // (#2437) the "terrain uploads" budget: the pick and the uploads
    {
        std::lock_guard<std::mutex> lock(resultsMutex);
        for (const ChunkMeshData& r : results) { NoteArrival(r.planetoidId, r.key, r.version, false); NoteEditBatchDrained(r); } // (#6170 step 0) drained = arrived
        for (ChunkMeshData& r : results) pendingUploads.push_back(std::move(r));
        results.clear();
    }

    // Uploads nearest first (#258): edits, then by the distance from the camera now (the queue was FIFO, so near
    // ground waited behind far nodes requested earlier). Nodes nobody wants any more drop out in IntegrateResult.
    // #387: only the few that fit this frame are picked (an O(n) rank + nth_element), not the whole backlog sorted and
    // moved every frame (15-26 ms a frame at 12-18k pending, which slowed the frames that drain it: a spiral).
    static const float kBudgetOverride = getenv("RAYLIBGAME_UPLOAD_BUDGET_MS") ? (float)atof(getenv("RAYLIBGAME_UPLOAD_BUDGET_MS")) : -1.0f; // tests: force a backlog
    if (kBudgetOverride >= 0.0f) uploadBudgetMs = kBudgetOverride;
    const size_t kPick = gPreloadUrgent ? 1024 : 64; // at most this many uploads a frame (the spawn preload takes more)
    std::vector<size_t> pick;
    if (!pendingUploads.empty()) {
        std::unordered_map<uint64_t, Vector3> camOf;
        for (auto& obj : world.objects)
            if (auto* p = dynamic_cast<Planetoid*>(obj.get())) camOf[p->id] = p->toLocal(world.camera.position);
        auto rank = [&](const ChunkMeshData& d) {
            if (d.priority < 0.0f) return d.priority - 1e9f;
            if (d.priority >= kBackgroundPriority) return d.priority + 1e9f; // preload ring (#296): after the view's
            auto it = camOf.find(d.planetoidId);
            if (it == camOf.end()) return 1e9f;
            const Vector3 lo = d.key.origin();
            return DistanceToBox(it->second, lo, Vector3AddValue(lo, d.key.size())) / (1.0f + d.key.level);
        };
        std::vector<std::pair<float, size_t>> order;
        order.reserve(pendingUploads.size());
        for (size_t i = 0; i < pendingUploads.size(); ++i) order.push_back({ gStreamOld ? (float)i : rank(pendingUploads[i]), i });
        const size_t k = std::min(kPick, order.size());
        auto byRank = [](const auto& a, const auto& b) { return a.first < b.first || (a.first == b.first && a.second < b.second); };
        if (k < order.size()) std::nth_element(order.begin(), order.begin() + (k - 1), order.end(), byRank);
        std::sort(order.begin(), order.begin() + k, byRank);
        for (size_t i = 0; i < k; ++i) pick.push_back(order[i].second);
    }
    // GPU uploads are the only main-thread cost; cap them per frame so streaming never hitches.
    const auto t0 = std::chrono::steady_clock::now();
    int uploads = 0;
    // Preload-ring results (ranked last) get at most 1 ms of it outside the spawn preload: spare time only (#296).
    const float backgroundBudgetMs = gPreloadUrgent ? uploadBudgetMs : std::min(uploadBudgetMs, 1.0f);
    std::vector<size_t> done;
    for (size_t idx : pick) {
        const float elapsed = std::chrono::duration<float, std::milli>(std::chrono::steady_clock::now() - t0).count();
        if (uploads > 0 && pendingUploads[idx].priority >= kBackgroundPriority && elapsed > backgroundBudgetMs) break;
        const auto u0 = std::chrono::steady_clock::now();
        // StageHeld (#6170 step 2): a non-water result of a >=2-member batch whose version matches the
        // newest request is held (staged) instead of swapped, until the batch releases.
        bool staged = false;
        if (BatchHoldEnabled() && !pendingUploads[idx].waterOnly && TerrainArena_Available()) {
            ChunkMeshData& r = pendingUploads[idx];
            if (EditBatchRec* b = FindEditBatch(r.planetoidId, r.key)) {
                if (b->members.size() >= 2) {
                    if (Planetoid* p = Planetoid::find(r.planetoidId)) {
                        if (auto node = p->nodes.find(r.key); node != p->nodes.end()) {
                            Chunk* chunk = node->second.get();
                            if (r.version > chunk->drawnVersion && (!chunk->hasStaged || r.version >= chunk->stagedVersion) && chunk->stageMesh(r)) {
                                EditBatchMember& m = b->members[r.key];
                                m.staged = true; m.stagedEditRev = r.editRev; // treat as done: no IntegrateResult
                                staged = true;
                                HoleProbeUploaded(r.planetoidId, r.key, r.editRev, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - u0).count());
                            } // arena full: fall through to IntegrateResult below
                        }
                    }
                }
            }
        }
        if (!staged) IntegrateResult(pendingUploads[idx]);
        gUploadMaxMs = std::max(gUploadMaxMs, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - u0).count());
        done.push_back(idx);
        uploads++;
        if (std::chrono::duration<float, std::milli>(std::chrono::steady_clock::now() - t0).count() > uploadBudgetMs) break;
    }
    // Out of the backlog: swap-remove, highest index first so the indices still to remove stay valid.
    std::sort(done.begin(), done.end(), std::greater<size_t>());
    for (size_t idx : done) {
        if (idx + 1 != pendingUploads.size()) pendingUploads[idx] = std::move(pendingUploads.back());
        pendingUploads.pop_back();
    }
    ReleaseBatches(World_ArrivalNowMs()); // (#6170 step 2) after the upload loop, before LOD
    // Back-pressure (#387): while the upload backlog is long, no new GPU density batches (finished ones are still
    // collected), so results can't pile up faster than frames take them.
    TerrainGpu_SetHold(pendingUploads.size() > kUploadBacklogCap);
    if (gTraceOn.load(std::memory_order_relaxed)) { // (#2723) the pipeline's state while the traced node is on its way
        const int gpuQueue = TerrainGpu_Pending();
        std::lock_guard<std::mutex> lock(gTraceM);
        if (gTrace.uploaded < 0.0) {
            gTrace.holdFrames += pendingUploads.size() > kUploadBacklogCap ? 1 : 0;
            gTrace.gpuQueuePeak = std::max(gTrace.gpuQueuePeak, gpuQueue);
            gTrace.uploadBacklogPeak = std::max(gTrace.uploadBacklogPeak, (int)pendingUploads.size());
        }
    }
    // (#2437) Its own budget row, so streaming at speed is named, not "unattributed" (#2412 round 2): the frame's upload
    // budget plus one upload's overshoot (the loop stops after the one that crossed it).
    MainBudget_Record("terrain uploads", uploadBudgetMs + 3.0, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tUploads).count());
    GpuTimer_CpuMark("w-integrate");

    const auto w0 = std::chrono::steady_clock::now();
    RefreshSunShutMeshes(world); // (#5604)
    UpdateWater(world); // simulated water: chunks redraw their water surface (#360)
    gUploadLoopMs += std::chrono::duration<double, std::milli>(w0 - t0).count();
    gWaterUpdMs = std::max(gWaterUpdMs, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - w0).count());
    GpuTimer_CpuMark("w-water");
    // LOD after uploads, so this frame's draw list already includes nodes that just finished.
    // Terrain detail (#297): the player's setting, at most fastFactor while the camera moves fast against the nearest
    // body (hysteresis between slowSpeed and fastSpeed). A change re-selects every body; a changed setting also
    // re-collects the preload rings (they are built at the setting's detail).
    {
        LodSettings& s = lodSettings;
        static Vector3 lastLocal{}; static uint64_t lastBody = 0; static double lastT = 0.0; static float speed = 0.0f;
        static float lastDetail = -1.0f;
        const double now = GetTime();
        if (Planetoid* nb = NearestPlanetoid(world, world.camera.position)) {
            const Vector3 l = nb->toLocal(world.camera.position);
            const double dt = now - lastT;
            if (nb->id == lastBody && dt > 0.0 && dt < 1.0 && Vector3DistanceSqr(l, lastLocal) < 50.0f * 50.0f) // a bigger step is a teleport
                speed += (Vector3Distance(l, lastLocal) / (float)dt - speed) * (float)std::min(1.0, dt * 4.0);
            else if (nb->id == lastBody && dt > 0.0) gCamJumpAt = now; // (#2802) no LOD cross-fade just after it
            lastLocal = l; lastBody = nb->id;
        }
        lastT = now;
        if (s.fast ? speed < s.slowSpeed : speed > s.fastSpeed) s.fast = !s.fast;
        const float factor = gStreamOld ? s.detailFactor : s.fast ? std::min(s.detailFactor, s.fastFactor) : s.detailFactor;
        if (factor != s.lodFactor) {
            s.lodFactor = factor;
            for (auto& obj : world.objects) if (auto* p = dynamic_cast<Planetoid*>(obj.get())) p->lodDirty = true;
        }
        if (s.detailFactor != lastDetail) {
            if (lastDetail >= 0.0f) for (auto& [id, ring] : gPreload) { ring.centre = { 1e30f, 1e30f, 1e30f }; ring.job.reset(); }
            lastDetail = s.detailFactor;
        }
    }
    int viewRequests = 0;
    for (auto& obj : world.objects)
        if (auto* p = dynamic_cast<Planetoid*>(obj.get())) viewRequests += UpdateLod(*p, world.camera.position);
    GpuTimer_CpuMark("w-lod");
    // Preload rings (#294/#296) get the request budget the view left unused this frame, and only while the build
    // queue is short, so they never hold up what is on screen. During the spawn preload they run at full rate.
    {
        const int kViewCap = 96, kUrgentCap = 256;
        const int backlog = (int)Jobs().queued() + TerrainGpu_Pending();
        int spare = gPreloadUrgent ? kUrgentCap - viewRequests
                                   : (backlog < 2 * (int)Jobs().threadCount() ? kViewCap - viewRequests : 0);
        spare = std::max(spare, 0);
        std::unordered_set<uint64_t> alive;
        for (auto& obj : world.objects)
            if (auto* p = dynamic_cast<Planetoid*>(obj.get())) { UpdatePreload(*p, world.camera.position, spare); alive.insert(p->id); }
        for (auto it = gPreload.begin(); it != gPreload.end();) it = alive.count(it->first) ? std::next(it) : gPreload.erase(it);
        for (auto it = gCachedCount.begin(); it != gCachedCount.end();) it = alive.count(it->first) ? std::next(it) : gCachedCount.erase(it);
        for (auto it = gCacheUse.begin(); it != gCacheUse.end();) it = alive.count(it->first) ? std::next(it) : gCacheUse.erase(it); // (#1603)
        stats.preloadNodes = stats.preloadReady = stats.cachedNodes = 0;
        bool complete = true;
        for (auto& [id, ring] : gPreload) { stats.preloadNodes += (int)ring.keys.size(); stats.preloadReady += ring.ready; complete &= ring.complete; }
        for (auto& [id, n] : gCachedCount) stats.cachedNodes += n;
        stats.lodUncovered = 0;
        for (auto it = gLodUncovered.begin(); it != gLodUncovered.end();) it = alive.count(it->first) ? std::next(it) : gLodUncovered.erase(it);
        for (auto& [id, n] : gLodUncovered) stats.lodUncovered += n;
        stats.evicted = gEvicted;
        stats.waterBuilds = gWaterBuilds.load(); stats.waterMs = gWaterUs.load() / 1000.0;
        stats.waterFullBuilds = gWaterFullBuilds.load(); stats.waterCacheBytes = ChunkWaterCacheBytes();
        if (gPreloadUrgent && complete) {
            gPreloadUrgent = false;
            // Still behind the loading screen: grow the terrain arena once to the real ring plus a full cache and the
            // view (the estimate at the ring install may be short), so it never regrows (a GB-sized copy) mid-walk.
            const ArenaStats as = TerrainArena_Stats();
            if (as.vertices > 0) {
                const double ipv = (double)as.indices / as.vertices;
                const long long v = (long long)as.vertices + as.vertices / 4 + (2 << 20); // (#1603) use + a quarter (was + the whole 8 M cache budget + 4 M)
                TerrainArena_Reserve((int)std::min<long long>(v, INT_MAX / 2), (int)std::min<long long>((long long)(v * ipv), INT_MAX / 2));
            }
        }
    }
    TerrainArena_MaybeShrink(); // (#1603) give arena memory back once it has stayed mostly empty
    GpuTimer_CpuMark("w-preload");
    for (auto& obj : world.objects)
        if (auto* p = dynamic_cast<Planetoid*>(obj.get()); p && p->trees) {
            std::vector<Vector3> extra; // other interest centres on this body (#318)
            for (const InterestCentre& c : gInterestCentres) if (c.body == p->id) extra.push_back(c.local);
            p->trees->setInterest(std::move(extra));
            TreeGateState& g = gTreeGates[p->id]; // (#939)
            const Vector3 camLocal = p->toLocal(world.camera.position);
            const bool forced = g.lastEdits != p->edits; // an edit or a load swapped the body's deltas
            if (TreeGateStep(g, camLocal, forced)) {
                g.lastEdits = p->edits;
                p->trees->update(*p, camLocal);
            }
        }

    GpuTimer_CpuMark("w-trees");
    PROFILE_SCOPE("world stats"); // (#2265) the tail: a 1 Hz 50-125 ms stall on a laptop landed here; zones name its part
    stats.queuedJobs = (int)Jobs().queued();
    stats.runningJobs = Jobs().running();
    stats.pendingUploads = (int)pendingUploads.size();
    stats.uploadsLastFrame = uploads;
    stats.workerThreads = (int)Jobs().threadCount();
    stats.requests = gRequests; stats.built = gBuilt; stats.skippedStale = gSkipped; stats.droppedResults = gDropped; stats.lodFades = gLodFades;
    stats.avgBuildMs = buildCount ? (float)(buildMsTotal / buildCount) : 0.0f;
    stats.avgSampleMs = buildCount ? (float)(sampleMsTotal / buildCount) : 0.0f;
    stats.chunks = stats.nodes = stats.edits = 0; stats.lodSplitPhases = 0; stats.lodSweepPasses = 0; ++stats.statsSeq; // (#5668) one bump per stats pass
    for (auto& obj : world.objects) {
        if (auto* p = dynamic_cast<Planetoid*>(obj.get())) {
            stats.nodes += (int)p->nodes.size();
            stats.lodSplitPhases += p->lodSplitPhases;
            stats.lodSweepPasses += p->lodSweepPasses;
            { PROFILE_SCOPE("drawList:stats"); for (Chunk* c : p->drawList) stats.chunks += c->hasMesh() ? 1 : 0; }
            stats.edits += (int)p->edits->strokes;
        }
    }
    if (gJobLog) {
        // #387: every second, the job queue and what was submitted / finished per kind, to log.txt and stdout.
        static double t0 = -1.0;
        static long long sub0[(int)JobTag::Count] = {}, done0[(int)JobTag::Count] = {};
        static long long req0 = 0, built0 = 0;
        static long long staged0 = 0, direct0 = 0;
        static double ftSum = 0.0, ftMax = 0.0; static int ftN = 0;
        ftSum += GetFrameTime(); ftMax = std::max(ftMax, (double)GetFrameTime()); ++ftN;
        const double now = GetTime();
        if (t0 < 0.0) t0 = now;
        if (now - t0 >= 1.0) {
            std::string mix;
            for (int k = 0; k < (int)JobTag::Count; ++k) {
                const JobTag tg = (JobTag)k;
                const long long s = Jobs().submittedOf(tg), d = Jobs().doneOf(tg), q = Jobs().queuedOf(tg);
                if (s - sub0[k] || d - done0[k] || q)
                    mix += TextFormat(" %s q%lld +%lld -%lld", JobTagName(tg), q, s - sub0[k], d - done0[k]);
                sub0[k] = s; done0[k] = d;
            }
            const ArenaStats as = TerrainArena_Stats();
            const char* line = TextFormat("[jobs] %.0f s: frame avg %.1f max %.1f ms; queued %d running %d fg %s | gpu pending %d, uploads pending %d%s (staged +%lld direct +%lld, slowest %.1f ms, loop %.0f ms, water max %.1f ms) | requests +%lld built +%lld, nodes %d |%s\n",
                                          now, 1000.0 * ftSum / std::max(1, ftN), 1000.0 * ftMax, (int)Jobs().queued(), Jobs().running(), Jobs().foregroundIdle() ? "idle" : "busy", TerrainGpu_Pending(),
                                          (int)pendingUploads.size(), pendingUploads.size() > kUploadBacklogCap ? " (hold)" : "", as.staged - staged0, as.direct - direct0, gUploadMaxMs, gUploadLoopMs, gWaterUpdMs, (long long)gRequests - req0, (long long)gBuilt - built0, stats.nodes, mix.c_str());
            Log_Echo(line); // (#2265) stdout from the log's writer thread: never a slow console's wait here
            LOG_INFO("Perf", "%s", line);
            req0 = gRequests; built0 = gBuilt; staged0 = as.staged; direct0 = as.direct; gUploadMaxMs = gUploadLoopMs = gWaterUpdMs = 0.0; ftSum = ftMax = 0.0; ftN = 0;
            t0 = now;
        }
    }

    PROFILE_SCOPE("world idle checks");
    if (gZoomUrgent && !AnyLodPending(world)) gZoomUrgent = false; // (#1424) the zoomed (or unzoomed) view is in: budget again
    if (generationStart >= 0.0 && PipelineIdle() && !AnyLodPending(world)) {
        stats.lastGenerationSeconds = (float)(GetTime() - generationStart);
        LOG_INFO("World", "ready in %.2f s (%d meshes drawn, %d nodes, avg build %.2f ms on %d threads)\n",
                    stats.lastGenerationSeconds, stats.chunks, stats.nodes, stats.avgBuildMs, stats.workerThreads);
        TraceLog(LOG_WARNING, "World ready in %.2f s (%d meshes)", stats.lastGenerationSeconds, stats.chunks);
        // (#2433) the streaming-in of the first chunks (spawn preload and the visible nodes), with the average chunk build
        char sb[80];
        snprintf(sb, sizeof sb, "%d nodes, avg build %.2f ms", stats.nodes, stats.avgBuildMs);
        StartPhases::Add("world-stream", stats.lastGenerationSeconds * 1000.0, sb);
        generationStart = -1.0;
    }
    HoleProbeDump(world);
}

// False until a (re)generation has fully streamed in, and while edits/LOD changes are building.
bool WorldIdle() { return generationStart < 0.0 && PipelineIdle(); }

WorldIdleWait WorldIdleWaitInfo() {
    WorldIdleWait w;
    w.generationActive = generationStart >= 0.0 ? 1 : 0;
    w.foregroundBuilds = gForegroundBuilds.load();
    w.foregroundJobsBusy = !Jobs().foregroundIdle();
    std::lock_guard<std::mutex> lock(resultsMutex);
    for (const ChunkMeshData& r : results) if (r.priority < kBackgroundPriority) ++w.foregroundResults;
    for (const ChunkMeshData& r : pendingUploads) if (r.priority < kBackgroundPriority) ++w.foregroundPendingUploads;
    return w;
}

void BeginSpawnPreload() {
    gPreloadUrgent = lodSettings.preloadRadius > 0.0f && !gStreamOld;
    for (auto& [id, ring] : gPreload) { ring.centre = { 1e30f, 1e30f, 1e30f }; ring.job.reset(); } // re-centre on the camera as it is now
}

bool SpawnPreloadPending(float* progress) {
    if (progress) *progress = stats.preloadNodes ? (float)stats.preloadReady / (float)stats.preloadNodes : 1.0f;
    return gPreloadUrgent;
}

const WorldStats& GetWorldStats() { return stats; }

// (#5668) Near-area readiness for the loading screen: counts the nodes whose box centre falls within `radius` (m) of
// `camLocal` (body-local), and of those how many are ready. True iff at least one such node exists and all are ready.
bool World_NearReadyWithin(const Planetoid& p, Vector3 camLocal, float radius, int& ready, int& total) {
    ready = 0; total = 0;
    for (const auto& [key, node] : p.nodes) {
        const Vector3 centre = Vector3Add(key.origin(), Vector3Scale(Vector3{ 1.0f, 1.0f, 1.0f }, key.size() * 0.5f));
        if (Vector3Distance(centre, camLocal) > radius) continue;
        ++total;
        if (node && node->ready) ++ready;
    }
    return total > 0 && ready == total;
}

void World_TraceNode(uint64_t body, const NodeKey& key) {
    std::lock_guard<std::mutex> lock(gTraceM);
    gTraceBody = body;
    gTraceKey = key;
    gTrace = NodeTrace{};
    gTraceT0 = std::chrono::steady_clock::now();
    gTraceOn.store(true);
}

NodeTrace World_NodeTrace() {
    std::lock_guard<std::mutex> lock(gTraceM);
    return gTrace;
}

// ---------------------------------------------------------------------------------------------
// Raycast + edits
// ---------------------------------------------------------------------------------------------

bool RaycastTerrain(Scene& world, Ray ray, float maxDistance, TerrainHit& hit) {
    PROFILE_FUNCTION();
    bool found = false;
    float best = maxDistance;
    for (auto& obj : world.objects) {
        Planetoid* p = dynamic_cast<Planetoid*>(obj.get());
        if (!p) continue;
        // Work in planetoid-local space; step lengths are in local voxels.
        const Vector3 o = p->toLocal(ray.position);
        const Vector3 farPoint = p->toLocal(Vector3Add(ray.position, Vector3Scale(ray.direction, best)));
        const float localLen = Vector3Distance(o, farPoint);
        if (localLen <= 0.0f) continue;
        const Vector3 d = Vector3Scale(Vector3Subtract(farPoint, o), 1.0f / localLen);

        // Bounding sphere (highest terrain + room for added material).
        float t = 0.0f, tEnd = localLen;
        if (!p->flat) {
            const float R = p->field->maxRadius() + 16.0f;
            const float b = Vector3DotProduct(o, d);
            const float c = Vector3DotProduct(o, o) - R * R;
            const float disc = b * b - c;
            if (disc < 0.0f) continue;
            t = std::max(0.0f, -b - sqrtf(disc));
            tEnd = std::min(localLen, -b + sqrtf(disc));
        }

        // Every field has the same density gradient (DENSITY_GRADIENT per metre across a surface), so
        // the density says roughly how far the surface is: step half that gap (0.5..64 m), which
        // crosses kilometres of air above a planet in a few dozen samples instead of thousands.
        float prevT = t;
        float dens = p->densityAt(Vector3Add(o, Vector3Scale(d, t)));
        if (dens >= ISO_LEVEL) continue; // starting inside rock
        for (; t <= tEnd; prevT = t, t += std::clamp((ISO_LEVEL - dens) / DENSITY_GRADIENT * 0.5f, 0.5f, 64.0f)) {
            dens = p->densityAt(Vector3Add(o, Vector3Scale(d, t)));
            if (dens >= ISO_LEVEL) {
                float lo = prevT, hi = t; // refine the crossing
                for (int i = 0; i < 8; ++i) {
                    const float mid = 0.5f * (lo + hi);
                    if (p->densityAt(Vector3Add(o, Vector3Scale(d, mid))) >= ISO_LEVEL) hi = mid; else lo = mid;
                }
                const Vector3 local = Vector3Add(o, Vector3Scale(d, hi));
                const Vector3 worldPoint = p->toWorld(local);
                const float dist = Vector3Distance(ray.position, worldPoint);
                if (dist < best) {
                    best = dist;
                    found = true;
                    hit.planetoid = p;
                    hit.local = local;
                    hit.point = worldPoint;
                    hit.distance = dist;
                    const Vector3 nLocal = p->field->normal(local, p->edits.get());
                    hit.normal = Vector3Normalize(Vector3Subtract(p->toWorld(Vector3Add(local, nLocal)), worldPoint));
                    hit.material = p->materialAt(local, nLocal); // as drawn (#636)
                }
                break;
            }
        }
    }
    return found;
}

void ApplyTerrainEdit(Planetoid& p, const TerrainEdit& edit, EditCause cause) { ApplyTerrainEdits(p, &edit, 1, cause); }

uint64_t World_EditRevision(const Planetoid& p) { return p.editLog.revision(); }
static size_t gLastEditTouchedNodes = 0; // (#6170) measurement only
size_t World_LastEditTouchedNodes() { return gLastEditTouchedNodes; }

DrawnOver World_DrawnOver(const Planetoid& p, Vector3 local, uint64_t minRev) {
    DrawnOver d;
    for (Chunk* c : p.drawList) {
        const Vector3 o = c->key.origin();
        const Vector3 hi = Vector3AddValue(o, c->key.size());
        if (local.x < o.x || local.x > hi.x || local.y < o.y || local.y > hi.y || local.z < o.z || local.z > hi.z) continue;
        ++d.nodes;
        if (c->key.level < d.finestLevel) d.finestLevel = c->key.level;
        if (!c->ready) ++d.notReady; else if (c->builtEditRev < minRev) ++d.stale;
    }
    return d;
}

// After a new snapshot is in: everything that shows the strokes rebuilds (nodes, trees, flowing water).
static void AfterTerrainEdits(Planetoid& p, const TerrainEdit* edits, size_t count, EditCause cause);

// (#3343) One record in the body's edit log per resolved batch. Records only: nothing reads the log yet.
static void NoteTerrainEdits(Planetoid& p, EditCause cause, const TerrainEdit* edits, size_t count,
                             const std::unordered_set<TerrainDeltas::Key>& chunks) {
    PROFILE_SCOPE("edits: log");
    EditRecord r;
    r.cause = cause;
    r.strokes = (uint32_t)count;
    r.bodyId = p.id;
    r.worldTime = WorldTime();
    if (count > 0) {
        r.lo = r.hi = edits[0].center;
        for (size_t i = 0; i < count; ++i) {
            const Vector3 reach = { edits[i].radius, edits[i].radius, edits[i].radius };
            r.lo = Vector3Min(r.lo, Vector3Subtract(edits[i].center, reach));
            r.hi = Vector3Max(r.hi, Vector3Add(edits[i].center, reach));
        }
    }
    r.setChunks(chunks);
    p.editLog.append(std::move(r));
}

void ApplyTerrainEdits(Planetoid& p, const TerrainEdit* edits, size_t count, EditCause cause) {
    if (count == 0) return;
    // Fold the strokes into the delta lattice: a new snapshot sharing every untouched chunk (the
    // old one may still be in use by worker builds).
    {
        PROFILE_SCOPE("edits: fold"); // (#1791) the parts of a big edit, by name in a profile
        TerrainDeltasBuilder b(*p.edits);
        std::unordered_set<TerrainDeltas::Key> touchedChunks;
        for (size_t i = 0; i < count; ++i) b.apply(edits[i], *p.field, &touchedChunks);
        p.edits = b.finish();
        for (TerrainDeltas::Key k : touchedChunks) p.dirtyRegions.insert(TerrainDeltas::RegionOf(k));
        NoteTerrainEdits(p, cause, edits, count, touchedChunks);
    }
    AfterTerrainEdits(p, edits, count, cause);
}

std::shared_ptr<TerrainFold> FoldTerrainEditsAsync(Planetoid& p, std::vector<TerrainEdit> edits, EditCause cause) {
    auto fold = std::make_shared<TerrainFold>();
    fold->edits = std::move(edits);
    fold->cause = cause;
    fold->base = p.edits;
    // The worker holds the field and the base snapshot (both immutable), so the body may go (a world change) meanwhile.
    std::shared_ptr<const DensityField> field = p.field;
    WorldJobs().submit(-2.0f, [fold, field] { // ahead of chunk builds: a site's parts wait on it
        TerrainDeltasBuilder b(*fold->base);
        for (const TerrainEdit& e : fold->edits) b.apply(e, *field, &fold->touched);
        fold->result = b.finish();
        fold->done.store(true, std::memory_order_release);
    }, false, JobTag::TerrainFold);
    return fold;
}

bool PublishTerrainFold(Planetoid& p, TerrainFold& fold) {
    if (!fold.done.load(std::memory_order_acquire) || p.edits != fold.base) return false;
    PROFILE_SCOPE("edits: publish");
    p.edits = fold.result;
    for (TerrainDeltas::Key k : fold.touched) p.dirtyRegions.insert(TerrainDeltas::RegionOf(k));
    if (!fold.edits.empty()) {
        NoteTerrainEdits(p, fold.cause, fold.edits.data(), fold.edits.size(), fold.touched);
        AfterTerrainEdits(p, fold.edits.data(), fold.edits.size(), fold.cause);
    }
    return true;
}

static void AfterTerrainEdits(Planetoid& p, const TerrainEdit* edits, size_t count, EditCause cause) {
    p.lodDirty = true;

    // Rebuild every existing node (any level) whose samples or normals the strokes reach. Nodes
    // that do not exist yet are built later with the new deltas anyway.
    Vector3 lo = edits[0].center, hi = edits[0].center;
    float rmax = 0.0f;
    for (size_t i = 0; i < count; ++i) { lo = Vector3Min(lo, edits[i].center); hi = Vector3Max(hi, edits[i].center); rmax = std::max(rmax, edits[i].radius); }
    std::vector<NodeKey> touched;
    for (auto& entry : p.nodes) {
        const NodeKey& k = entry.first;
        const Vector3 nlo = k.origin();
        const Vector3 nhi = Vector3AddValue(nlo, k.size() * (CHUNK_SIZE + 1.0f) / CHUNK_SIZE);
        const float margin = rmax + (k.level > 0 ? 3.0f : 1.0f) * k.stride() + 1.0f; // coarse nodes read edits 2 strides along their columns (#679)
        if (hi.x + margin < nlo.x || lo.x - margin > nhi.x || hi.y + margin < nlo.y || lo.y - margin > nhi.y || hi.z + margin < nlo.z || lo.z - margin > nhi.z) continue;
        if (count == 1 && DistanceToBox(edits[0].center, nlo, nhi) > margin) continue;
        touched.push_back(k);
    }
    gLastEditTouchedNodes = touched.size(); // (#6170) measurement only
    if (HoleProbeEnabled() && count >= 10) { // (#6170 diagnostic) every big-gap edit re-arms, resetting all probe state
        std::lock_guard<std::mutex> lock(gHoleProbeM);
        HoleProbeResetLocked();
        gHoleProbe.armedOnce = true;
        gHoleProbe.active = true; gHoleProbe.body = p.id; gHoleProbe.startFrame = gArrivalFrame; gHoleProbe.armMs = World_ArrivalNowMs(); gHoleProbe.editRev = p.editLog.revision();
        gHoleProbe.lo = lo; gHoleProbe.hi = hi; gHoleProbe.touched = touched;
        Vector3 mid{}; float floorR = 1e30f;
        for (size_t i = 0; i < count; ++i) { mid = Vector3Add(mid, edits[i].center); floorR = std::min(floorR, Vector3Length(edits[i].center) - edits[i].radius); }
        gHoleProbe.gapMid = Vector3Scale(mid, 1.0f / (float)count);
        gHoleProbe.gapFloor = Vector3Scale(Vector3Normalize(gHoleProbe.gapMid), floorR);
        LOG_INFO("HOLEPROBE", "HOLEPROBE edit frame=%ld body=%llu cause=%d count=%zu touched=%zu editRev=%llu bbox=(%.1f,%.1f,%.1f)-(%.1f,%.1f,%.1f) hold=%d\n",
                 gArrivalFrame, (unsigned long long)p.id, (int)cause, count, touched.size(), (unsigned long long)gHoleProbe.editRev, lo.x, lo.y, lo.z, hi.x, hi.y, hi.z, BatchHoldEnabled() ? 1 : 0);
    }
    if (cause == EditCause::Player && BatchHoldEnabled()) { // Flush (#6170 step 2): release earlier-frame batches touching this edit before new requests raise versions.
        std::vector<uint64_t> toRelease;
        for (const auto& b : gEditBatches)
            if (b.body == p.id && b.frame < gEditFrame) for (const NodeKey& k : touched) if (b.members.count(k)) { toRelease.push_back(b.id); break; }
        for (uint64_t id : toRelease)
            if (EditBatchRec* b = [&]{ for (auto& bb : gEditBatches) if (bb.id == id) return &bb; return (EditBatchRec*)nullptr; }()) ReleaseBatch(&p, b, "player-flush");
    }
    PlanEditBatch(p.id, touched, cause);
    { PROFILE_SCOPE("edits: remesh");
    for (const NodeKey& k : touched) RequestNode(p, k, -1.0f - (float)k.level * 0.01f); // ahead of background work
    }
    gLastEditMembers.clear(); // (#6170 step 0) arrival-watch request set
    for (const NodeKey& k : touched) if (auto v = p.requestedVersion.find(k); v != p.requestedVersion.end()) gLastEditMembers.push_back({ p.id, k, v->second });
    if (p.trees) { PROFILE_SCOPE("edits: trees"); // (#1791) one pass, each tile once: per stroke it was 24 ms for a site
        std::vector<Vector4> spheres(count);
        for (size_t i = 0; i < count; ++i) spheres[i] = { edits[i].center.x, edits[i].center.y, edits[i].center.z, edits[i].radius };
        p.trees->onEdits(spheres, p.edits); }
    // Flowing water: wake it, or start it where the edit opens space next to water.
    PROFILE_SCOPE("edits: fluid");
    for (size_t i = 0; i < count; i += std::max<size_t>(1, count / 64))
        Fluid::OnTerrainEdit(p, edits[i].center, edits[i].radius, !edits[i].carve && edits[i].strength > 0.0f); // adding ground: may dam a river (#361)
    s0spot::TerrainEdited(p, edits, count); // (#5863) S0 water: every stroke, its columns are rescanned from the next frame
    s0world::TerrainEdited(p, edits, count); // (#5863) S0 water's window: the columns are rescanned
    for (size_t i = 0; i < count; ++i) // (#6429)
        if (!edits[i].till) RotationSources_Edited(p.id, edits[i].center, edits[i].radius, true);
}

void RequestRemesh(Planetoid& p, Vector3 c, float r, float strideReach) {
    std::vector<NodeKey> touched;
    for (auto& entry : p.nodes) {
        const NodeKey& k = entry.first;
        const Vector3 nlo = k.origin();
        const Vector3 nhi = Vector3AddValue(nlo, k.size() * (CHUNK_SIZE + 1.0f) / CHUNK_SIZE);
        if (DistanceToBox(c, nlo, nhi) > r + strideReach * k.stride() + 1.0f) continue;
        touched.push_back(k);
    }
    for (const NodeKey& k : touched) RequestNode(p, k, -1.0f - (float)k.level * 0.01f);
}

// ---------------------------------------------------------------------------------------------
// Shared physics helpers
// ---------------------------------------------------------------------------------------------

// Approximate distance from world point c to the iso-surface of p (world units, + outside), with the
// outward surface normal. Treats density as locally linear: (ISO - density) / |gradient|.
bool TerrainSurfaceDistance(Planetoid& p, Vector3 c, float& dist, Vector3& normal) {
    const Vector3 l = p.toLocal(c);
    const float d = p.densityAt(l);
    const float e = 0.25f;
    const Vector3 g = {
        (p.densityAt({ l.x + e, l.y, l.z }) - p.densityAt({ l.x - e, l.y, l.z })) / (2 * e),
        (p.densityAt({ l.x, l.y + e, l.z }) - p.densityAt({ l.x, l.y - e, l.z })) / (2 * e),
        (p.densityAt({ l.x, l.y, l.z + e }) - p.densityAt({ l.x, l.y, l.z - e })) / (2 * e),
    };
    const float glen = Vector3Length(g);
    if (glen < 1e-5f) return false;
    dist = (ISO_LEVEL - d) / glen * p.scale;
    normal = Vector3Normalize(Vector3Subtract(p.toWorld(Vector3Add(l, Vector3Scale(g, -1.0f / glen))), c));
    return true;
}

Planetoid* NearestPlanetoid(Scene& world, Vector3 p) {
    Planetoid* best = nullptr;
    float bestDist = 1e30f;
    for (auto& obj : world.objects) {
        Planetoid* b = dynamic_cast<Planetoid*>(obj.get());
        if (!b || b->vehicle) continue; // a rocket in flight has no ground
        // Distance to its mean surface (gravityRadius: an asteroid's is ~0.72 of its bounding radius): by the
        // bounding radius a big rock 200 m off "won" over the small one underfoot, and the player fell
        // through it at the difference of their orbits.
        const float surface = b->gravityRadius > 0.0f ? b->gravityRadius : b->radius * b->scale;
        const float d = b->flat ? -1e30f : Vector3Distance(p, b->position) - surface; // terrain is always "under you"
        if (d < bestDist) { bestDist = d; best = b; }
    }
    return best;
}

Vector3 BodyGravityAt(const Planetoid& b, Vector3 p) {
    if (b.flat) return { 0.0f, -b.surfaceGravity, 0.0f }; // open-world terrain: uniform, straight down
    const Vector3 toC = Vector3Subtract(b.position, p);
    const float d = Vector3Length(toC);
    if (d < 1e-4f) return { 0, 0, 0 };
    const float R = b.gravityRadius > 0.0f ? b.gravityRadius : b.radius * b.scale;
    // Uniform-density sphere of the body's mean surface radius: inverse-square outside, falling
    // linearly to zero at the centre inside (continuous at R, where it equals surfaceGravity).
    const float g = d >= R ? b.surfaceGravity * (R * R) / (d * d) : b.surfaceGravity * d / R;
    return Vector3Scale(toC, g / d);
}

Vector3 GravityAt(Scene& world, Vector3 p) {
    Vector3 g = { 0, 0, 0 };
    for (auto& obj : world.objects)
        if (const Planetoid* b = dynamic_cast<const Planetoid*>(obj.get())) g = Vector3Add(g, BodyGravityAt(*b, p));
    return g;
}


// ---------------------------------------------------------------------------------------------
// Generation
// ---------------------------------------------------------------------------------------------

static std::vector<std::unique_ptr<RingSystem>> gRings;
std::vector<std::unique_ptr<RingSystem>>& Rings() { return gRings; }

void worldHandler(Scene& world) {
    // Rings draw through the scene's extra-geometry hooks (band in the far pass, rocks in the others).
    world.farExtraRange = [&world](double& dmin, double& dmax) {
        bool any = false;
        dmin = 1e300; dmax = 0.0;
        for (auto& ring : gRings) {
            double a, b;
            if (ring->bandRange(world, a, b)) { any = true; dmin = std::min(dmin, a); dmax = std::max(dmax, b); }
        }
        return any;
    };
    world.drawFarExtra = [&world](const RenderContext& ctx) { for (auto& ring : gRings) ring->drawBand(world, ctx); };
    world.drawPassExtra = [&world](const RenderContext& ctx, bool rebuild) { for (auto& ring : gRings) ring->drawRocks(world, ctx, rebuild); };
    world.camera.position = { 0.0f, 10.0f, 10.0f };
    world.camera.target = { 0.0f, 0.0f, 0.0f };
    world.camera.up = { 0.0f, 1.0f, 0.0f };
    world.camera.fovy = 45.0f;
    world.camera.projection = CAMERA_PERSPECTIVE;

    world.loadTerrainTextures();
    loadWorld(world);
    // No bodies yet (#503): New Game generates them (the erosion bake behind its screen), Load Game rebuilds them from the
    // save, a multiplayer client on its first join. Benches generate at start (main.cpp).
}

bool ReloadSystemDef() {
    WorldProfile_ClearCache(); // the world files are read again with the bodies file (#1274)
    SystemDef sys;
    const bool ok = LoadSystemDef(worldGen.bodiesPath, sys);
    if (!ok) {
        if (worldGen.systemLoaded) {
            LOG_INFO("Bodies", "keeping the current system\n");
            return false;
        }
        LOG_WARN("Bodies", "falling back to the built-in start system\n");
        sys = LegacySystemDef(8, 50, 1500.0f, 3.0f, { 64.0f, 0.0f, 0.0f });
    }
    // Command-line overrides (bench): first single body and first ring.
    BodyDef* start = nullptr;
    BodyDef* ring = nullptr;
    int singles = 0;
    for (BodyDef& b : sys.bodies) {
        if (b.kind == BodyKind::Ring) { if (!ring) ring = &b; }
        else if (b.kind == BodyKind::Star) continue; // not a body in the scene
        else { ++singles; if (!start) start = &b; }
    }
    if (start && worldGen.size > 0) start->radius = (float)worldGen.size;
    if (start && worldGen.hasFirst) { start->hasPosition = true; start->position = worldGen.first; start->orbitParent.clear(); }
    if (worldGen.count >= 0) {
        const int want = std::max(0, worldGen.count - singles);
        if (ring) ring->count = want;
        else if (want > 0) {
            BodyDef r = LegacySystemDef(2, worldGen.size > 0 ? worldGen.size : 50, 1500.0f, 3.0f, {}).bodies[1];
            r.count = want;
            sys.bodies.push_back(r);
            ring = &sys.bodies.back();
        }
    }
    if (ring && worldGen.size > 0) ring->radius = (float)worldGen.size;
    if (ring && worldGen.systemRadius > 0.0f) ring->extent = worldGen.systemRadius;
    worldGen.system = sys;
    worldGen.systemLoaded = true;
    return ok;
}

std::function<void(float, const char*)> gWorldGenWait;

static bool ErosionCacheOverridden(); // below, with the save path
// src copied to dst through a temp name per writer and renamed: a reader never sees half a file (#2371, #2261).
static bool CopyWholeFile(const std::string& src, const std::string& dst) {
    std::error_code ec;
    const std::string tmp = dst + ".copy" + std::to_string(std::random_device{}() & 0xFFFFFu);
    if (!std::filesystem::copy_file(src, tmp, std::filesystem::copy_options::overwrite_existing, ec)) return false;
    std::filesystem::rename(tmp, dst, ec);
    if (ec) { std::filesystem::remove(tmp, ec); return false; }
    return true;
}
// (#2371) The shared bake around a save's own one: before, a save with none gets the shared copy (true: copied); after,
// a run that baked (or a shared copy that is missing) puts the save's bake there. shared "" = off.
bool SharedBake_Before(const std::string& cache, const std::string& shared) {
    std::error_code ec;
    if (shared.empty()) return false;
    // (#4894) The river network sits beside the bake (<cache>.rivers, keyed on its own): it comes along, or every new save rebuilds it.
    if (!std::filesystem::exists(cache + ".rivers", ec) && std::filesystem::exists(shared + ".rivers", ec)) CopyWholeFile(shared + ".rivers", cache + ".rivers");
    return !std::filesystem::exists(cache, ec) && std::filesystem::exists(shared, ec) && CopyWholeFile(shared, cache);
}
void SharedBake_After(const std::string& cache, const std::string& shared, bool baked) {
    std::error_code ec;
    if (shared.empty()) return;
    const std::filesystem::path dir = std::filesystem::path(shared).parent_path();
    if (std::filesystem::exists(cache, ec) && (baked || !std::filesystem::exists(shared, ec))) {
        if (!dir.empty()) std::filesystem::create_directories(dir, ec);
        CopyWholeFile(cache, shared);
    }
    if (std::filesystem::exists(cache + ".rivers", ec) && (baked || !std::filesystem::exists(shared + ".rivers", ec))) {
        if (!dir.empty()) std::filesystem::create_directories(dir, ec);
        CopyWholeFile(cache + ".rivers", shared + ".rivers");
    }
}

void generateWorld(Scene& world) {
    PROFILE_FUNCTION();
    if (!worldGen.systemLoaded) ReloadSystemDef();
    gRings.clear();
    Star_Clear();
    NetId_Reset(); // a new world: allocated ids start again (a load sets the counter from its save, #317)
    worldGen.lastSeed = worldGen.seed ? worldGen.seed : rd();
    gen.seed(worldGen.lastSeed);
    GameRng_Seed(worldGen.lastSeed); // gameplay rolls follow the seed (a load restores the saved stream, #316)
    LOG_INFO("World", "Generating world (seed %u, %zu definitions from %s)...\n", worldGen.lastSeed, worldGen.system.bodies.size(), worldGen.bodiesPath.c_str());

    // Every body draws the same values in the same order (3 position values, its terrain seed,
    // a size value for ring members, a spin value), so a seed reproduces the system exactly.
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    std::unordered_map<std::string, Planetoid*> byName;
    int index = 0;
    auto add = [&](const BodyDef& d, BodyKind kind, const std::string& name, DVec3 pos, float radius, unsigned int seed, float spin) {
        auto p = std::make_unique<Planetoid>(name, pos, Vector3{ 0, 0, 0 }, 1.0f, seed, radius);
        p->kind = kind;
        p->profile = WorldProfile_For(name, kind); // (#1274) planets and moons: resources/data/worlds/<name>.txt over the kind's default
        if (p->profile) {
            const WorldProfile& wp = *p->profile;
            // Planet terrain: radius is sea level, where gravity's reference surface sits too; the
            // LOD root must also cover the highest mountains.
            auto field = std::make_shared<PlanetField>(seed, radius, wp.airless);
            field->setBodyResources(wp.resources); // (#1276) a moon places the ores its world file's resources list names (Luna: anorthite)
            const bool sandbox = gSandboxWorld && kind == BodyKind::Planet; // #662: a flat test plane (no bake, no trees)
            if (wp.newWorld) field->setGenParams(WorldGenParams_ForSave(WorldSavePath())); // #504: the New World screen's choice (defaults without one)
            if (sandbox) field->setSandbox();
            if (gErosionPrototype && wp.erosion && !wp.airless && field->gen.erosion) {
                // Plan 7 (#355): the save's bake, or a new one (~60 s). On a thread (#362, the #355 review): the main
                // thread keeps drawing the loading screen through gWorldGenWait instead of freezing the window. The field
                // is only shared (p->field below) once the bake is done.
                const std::string cache = ErosionCachePath();
                // (#2371) A new save has no bake of its own, but another save of the same world may: a shared copy keyed by
                // the planet's seed, radius and world-gen settings (saves/bakes) comes in first, and a run that baked puts
                // its bake there. The save's own file stays the one read (its key checks still decide); MP and scenarios
                // set their own cache path and skip this.
                const std::string shared = ErosionCacheOverridden() ? std::string() :
                    JoinedErosionCachePath("saves/bakes", seed, WorldGenParams_ToText(field->gen), { name + " " + std::to_string(radius) }, "");
                if (SharedBake_Before(cache, shared)) LOG_INFO("World", "the bake cache of this world from %s (#2371)\n", shared.c_str());
                const int bakesBefore = ErosionBakeCount();
                std::atomic<bool> baked{ false };
                std::thread bake([&] { field->bakeErosion(cache); field->rivers(); baked.store(true); }); // (#4894) the network is built (or loaded) here, inside the loading screen, so the shared copy below has it
                while (!baked.load()) {
                    // A cache read (a save's own bake) is "loading"; only a real bake says it shapes the world (#505).
                    if (gWorldGenWait) gWorldGenWait(ErosionBaking() ? ErosionBakeProgress() : 0.0f, ErosionBaking() ? "Shaping the world (erosion)" : "Loading the world's terrain");
                    else std::this_thread::sleep_for(std::chrono::milliseconds(20));
                }
                bake.join();
                SharedBake_After(cache, shared, ErosionBakeCount() > bakesBefore);
            }
            p->gravityRadius = radius;
            p->rootLevel = 0;
            while (kVoxelSize * (float)(CHUNK_SIZE << p->rootLevel) < field->maxRadius() + 24.0f) p->rootLevel++;
            p->field = field;
            if (wp.foliage && !sandbox) {
                field->foliage = true;
                field->foliageSeed = seed ^ 0x7aee5u;
                p->trees = std::make_unique<TreeSystem>(field, field->foliageSeed);
            }
            p->farSphere = std::make_unique<FarSphere>(field, field->foliage, field->foliageSeed); // bakes on the workers
        }
        p->spin = { 0.0f, spin, 0.0f };
        p->surfaceGravity = d.gravity >= 0.0f ? d.gravity : AutoSurfaceGravity(kind, radius);
        p->parent = &world.rootObject;
        p->netId = NetId_Make(NetKind::Body, (uint64_t)index); // the creation order: the same for every run of the system (#317)
        byName[name] = p.get();
        world.objects.push_back(std::move(p));
        ++index;
    };
    // Circular orbit in the parent's equatorial plane at the speed its gravity gives:
    // omega = sqrt(GM / r^3), GM = surface gravity * gravity radius^2.
    auto setOrbit = [](Planetoid* p, Planetoid* parent, double radius, double phase, double height) {
        const double gr = parent->gravityRadius > 0.0f ? parent->gravityRadius : parent->radius * parent->scale;
        const double gm = parent->surfaceGravity * gr * gr;
        p->orbitParent = parent;
        p->orbitParentId = parent->id;
        p->orbitRadius = radius;
        p->orbitHeight = height;
        const double r = sqrt(radius * radius + height * height);
        p->orbitRate = sqrt(gm / (r * r * r));
        p->orbitPhase = phase;
        PlaceBodyOnOrbit(*p);
    };
    for (const BodyDef& d : worldGen.system.bodies) {
        Planetoid* parent = nullptr;
        if (!d.orbitParent.empty()) {
            auto it = byName.find(d.orbitParent);
            if (it != byName.end()) parent = it->second;
        }
        if (d.kind == BodyKind::Star) { // (#1273) not a Planetoid yet: it drives the sun direction (starmath.h); no draws, so seeds stay
            Star_Configure(d.radius, d.luminosity, d.distance, d.yearSeconds);
            continue;
        }
        if (d.kind == BodyKind::Ring && parent) {
            // An orbiting ring (ring.h): its rocks are instances, promoted to voxel bodies up close.
            // Seeded from the world seed and the ring's position in the file (no draws from `gen`,
            // so the bodies after it keep their seeds).
            gRings.push_back(std::make_unique<RingSystem>(d, *parent, worldGen.lastSeed ^ (uint32_t)(gRings.size() * 2654435761u), (int)gRings.size()));
            continue;
        }
        if (d.kind == BodyKind::Ring) {
            // A loose "belt": random directions, distances up to `extent`. Doubles keep these exact.
            for (int k = 0; k < d.count; ++k) {
                const double x = (unit(gen) - 0.5) * 2.0 * d.extent;
                const double y = (unit(gen) - 0.5) * (2.0 * d.flatten) * d.extent;
                const double z = (unit(gen) - 0.5) * 2.0 * d.extent;
                const unsigned int seed = (unsigned int)gen();
                const float radius = d.radius * (float)(d.sizeMin + (d.sizeMax - d.sizeMin) * unit(gen));
                const float spin = (float)(unit(gen) - 0.5) * 2.0f * d.maxSpinDegPerSec;
                add(d, BodyKind::Asteroid, d.name + "_" + std::to_string(index), { x, y, z }, radius, seed, spin);
            }
            continue;
        }
        for (int i = 0; i < 3; ++i) (void)unit(gen); // position draws (kept so seeds reproduce)
        const unsigned int drawnSeed = (unsigned int)gen();
        (void)unit(gen);                               // spin draw
        DVec3 pos = DVec3(d.position);
        add(d, d.kind, d.name, pos, d.radius, d.hasSeed ? d.seed : drawnSeed, d.spinDegPerSec);
        if (parent) setOrbit(byName[d.name], parent, parent->radius * parent->scale + d.orbitAltitude, d.orbitPhaseDeg * DEG2RAD, 0.0);
    }
    // Big bodies orbiting inside a ring clear their lanes in it.
    for (auto& ring : gRings)
        for (auto& obj : world.objects)
            if (auto* p = dynamic_cast<Planetoid*>(obj.get()); p && p->orbitParent && p->ringRock < 0) {
                const int n = ring->clearLane(p->orbitRadius, p->orbitHeight, p->radius * p->scale);
                if (n > 0) LOG_INFO("World", "%s clears %d rocks from ring %s\n", p->name.c_str(), n, ring->name.c_str());
            }
    world.syncRenderPositions();
    generationStart = GetTime();
    buildMsTotal = sampleMsTotal = 0.0;
    buildCount = 0;
}

void BeginWorldStreaming() { generationStart = GetTime(); buildMsTotal = sampleMsTotal = 0.0; buildCount = 0; }

// #387: everything queued for the old world's streaming: the GPU density queue (its blocks stayed wanted and kept the old
// world and its bake alive), finished results and the upload backlog (18k stayed pending at the menu after a quit).
void World_ClearStreamingQueues() {
    ClearEditBatches();
    for (Planetoid* p : Planetoid::All()) for (auto& n : p->nodes) n.second->dropStaged();
    TerrainGpu_ClearQueued();
    gBaseBlocks.clear();
    { std::lock_guard<std::mutex> lock(resultsMutex); results.clear(); waterResults.clear(); }
    pendingUploads.clear();
    TerrainGpu_SetHold(false);
}

void unloadWorld(Scene& world) {
    FlushRequestedSave(); // (#6244) while the old world is whole
    for (auto& h : UnloadHooks()) h(); // (#902) pointers into the old world dropped before it goes
    Jobs().clearQueued();  // in-flight jobs finish; their results are dropped (planetoid ids are gone)
    World_ClearStreamingQueues(); // #387 (first: nothing queued to wait for; again below for what lands meanwhile)
    // The builds already running on the workers (CPU only: a GPU density block is a callback on the main thread, never a
    // blocked worker) take a few ms; give them up to 300 ms of wall clock, then go on without them (their results are
    // dropped). Never a count of short sleeps: a 1 ms sleep lasts ~15 ms on Windows, and the old 3000-step cap became a
    // 23.6 s frame (#270).
    const auto waitUntil = std::chrono::steady_clock::now() + std::chrono::milliseconds(300);
    while (Jobs().running() > 0 && std::chrono::steady_clock::now() < waitUntil) std::this_thread::yield();
    Factory::Reset();      // machines belong to the old bodies
    Contraption_Reset();   // (#3839) so do assembled bodies
    Fluid::Reset();        // so does flowing water
    s0spot::Reset();       // (#5655) and the S0 spot's
    s0world::Reset();      // (#4176) and S0 round the player
    s0world::ClearDrawn(); // (#6014) a scenario's own SetDrawn does not outlive its world
    s0save::OnWorldUnload(); // (#5739) and the S0 window's
    player.nearest = nullptr; // every body goes (the player refinds its ground next update)
    gRings.clear();        // before their parent bodies go
    world.objects.clear(); // releases chunk meshes (and their arena ranges)
    World_ClearStreamingQueues(); // #387: queued GPU blocks, results and uploads of the old world
    gPreload.clear();      // the preload rings and cache counts of the old bodies
    gCachedCount.clear();
    // The GPU side of the old world (#270): the terrain arena (grown to the last world's size: hundreds of MB) and the GPU
    // density batches, abandoned, not waited for (they point at the old field; their builds' bodies are gone). Both come
    // back on the next world's first use.
    TerrainArena_Unload();
    TerrainGpu_Unload();
}

void regenerateWorld(Scene& world) {
    unloadWorld(world);
    generateWorld(world);
}

// ---------------------------------------------------------------------------------------------
// Save / load: the world is fully determined by the generation settings + each planetoid's
// edit list, so a save is tiny and replays exactly.
// ---------------------------------------------------------------------------------------------

static std::string SAVE_PATH_STR = "saves/world.sav";
#define SAVE_PATH SAVE_PATH_STR.c_str()
static std::string gErosionCacheOverride;
void SetWorldSavePath(const char* path) {
    if (SAVE_PATH_STR != path) FlushRequestedSave(); // (#6244) it was asked for under the old path
    SAVE_PATH_STR = path;
    gErosionCacheOverride.clear();
}
const char* WorldSavePath() { return SAVE_PATH_STR.c_str(); }
void SetErosionCachePath(const char* path) { gErosionCacheOverride = path ? path : ""; }
std::string ErosionCachePath() { return gErosionCacheOverride.empty() ? SAVE_PATH_STR + ".erosion" : gErosionCacheOverride; }
static bool ErosionCacheOverridden() { return !gErosionCacheOverride.empty(); }
std::string JoinedErosionCachePath(const std::string& dir, unsigned seed, const std::string& worldgen, const std::vector<std::string>& bodies, const std::string& legacy) {
    uint64_t h = 1469598103934665603ull; // FNV-1a over each string and a separator
    auto mix = [&h](const std::string& s) { for (unsigned char c : s) { h ^= c; h *= 1099511628211ull; } h ^= 0xFF; h *= 1099511628211ull; };
    mix(worldgen);
    for (const std::string& b : bodies) mix(b);
    char name[64];
    snprintf(name, sizeof name, "world_%u_%016llx.erosion", seed, (unsigned long long)h);
    const std::string bake = dir + "/" + name;
    std::error_code ec;
    if (!legacy.empty() && !std::filesystem::exists(bake, ec) && std::filesystem::exists(legacy, ec)) {
        // Copied, not moved (the old name's own save may still want it), through a temp name per writer: two clients on one
        // PC adopting at once both rename a whole file into place.
        const std::string tmp = bake + ".copy" + std::to_string(std::random_device{}() & 0xFFFFFu);
        if (std::filesystem::copy_file(legacy, tmp, ec)) { std::filesystem::rename(tmp, bake, ec); if (ec) std::filesystem::remove(tmp, ec); }
    }
    return bake;
}
bool gSandboxWorld = false;

// ---------------------------------------------------------------------------------------------
// Region files: a body's edited delta chunks, 16^3 chunks per file, each chunk compressed.
//   "RGN3", int32 count, then per chunk: int32 cx, cy, cz, int32 payload bytes, run-length payload
//   (RGN2, the same in 1/256 steps, and RGN1, DEFLATE-compressed, are still read).
// ---------------------------------------------------------------------------------------------

static std::string RegionDir() { return SAVE_PATH_STR + ".regions"; }

static std::string RegionFile(const std::string& dir, int body, TerrainDeltas::Key region) {
    int rx, ry, rz;
    TerrainDeltas::Unpack(region, rx, ry, rz);
    return TextFormat("%s/b%d_%d_%d_%d.rgn", dir.c_str(), body, rx, ry, rz);
}

// RGN2/3 chunk payload: run-length coded, repeating [uint16 zero run][uint16 count][count x int16].
// Edited chunks are mostly zeros around a band of changed samples; this is compact and ~100x
// faster than DEFLATE (which made a 100k-stroke save take seconds).
static void EncodeChunk(const DeltaChunk& c, std::vector<uint16_t>& out) {
    out.clear();
    const int n = kDeltaChunk * kDeltaChunk * kDeltaChunk;
    thread_local std::vector<int16_t>* denseP = nullptr; if (!denseP) denseP = new std::vector<int16_t>(DeltaChunk::kN); auto& dense = *denseP; // (#1133, #485: MinGW frees thread_local storage before running its destructor at thread exit: never destroyed)
    c.toDense(dense.data());
    const int16_t* d = dense.data();
    int i = 0;
    while (i < n) {
        int zeros = 0;
        while (i < n && d[i] == 0 && zeros < 65535) { ++i; ++zeros; }
        const int start = i;
        while (i < n && d[i] != 0 && i - start < 65535) ++i;
        out.push_back((uint16_t)zeros);
        out.push_back((uint16_t)(i - start));
        for (int k = start; k < i; ++k) out.push_back((uint16_t)d[k]);
    }
}

static bool DecodeChunk(const uint16_t* in, size_t words, DeltaChunk& c) {
    const int n = kDeltaChunk * kDeltaChunk * kDeltaChunk;
    thread_local std::vector<int16_t>* denseP = nullptr; if (!denseP) denseP = new std::vector<int16_t>(DeltaChunk::kN); auto& dense = *denseP; // (#1133, #485: MinGW frees thread_local storage before running its destructor at thread exit: never destroyed)
    std::fill(dense.begin(), dense.end(), (int16_t)0);
    int i = 0;
    size_t w = 0;
    while (w + 1 < words) {
        const int zeros = in[w++], count = in[w++];
        if (i + zeros + count > n || w + count > words) return false;
        i += zeros;
        for (int k = 0; k < count; ++k) dense[i++] = (int16_t)in[w++];
    }
    c.fromDense(dense.data());
    return true;
}

// The placed-material channel: the same run-length layout, one uint16 per material byte.
static void EncodeMaterials(const DeltaChunk& c, std::vector<uint16_t>& out) {
    out.clear();
    const int n = kDeltaChunk * kDeltaChunk * kDeltaChunk;
    int i = 0;
    bool any = false;
    for (int k = 0; k < n && !any; ++k) any = c.mat(k) != 0;
    if (!any) return; // nothing placed: an empty channel
    while (i < n) {
        int zeros = 0;
        while (i < n && c.mat(i) == 0 && zeros < 65535) { ++i; ++zeros; }
        const int start = i;
        while (i < n && c.mat(i) != 0 && i - start < 65535) ++i;
        out.push_back((uint16_t)zeros);
        out.push_back((uint16_t)(i - start));
        for (int k = start; k < i; ++k) out.push_back((uint16_t)c.mat(k));
    }
}

static bool DecodeMaterials(const uint16_t* in, size_t words, DeltaChunk& c) {
    const int n = kDeltaChunk * kDeltaChunk * kDeltaChunk;
    int i = 0;
    size_t w = 0;
    while (w + 1 < words) {
        const int zeros = in[w++], count = in[w++];
        if (i + zeros + count > n || w + count > words) return false;
        i += zeros;
        for (int k = 0; k < count; ++k, ++w) c.setMat(i++, (uint8_t)(std::min<int>(in[w] & 0x7F, (int)VoxelMaterial::Count) | (in[w] & kMatState))); // (#1097) bit 7 kept
    }
    return true;
}

static bool WriteRegion(const std::string& path, const std::vector<std::pair<TerrainDeltas::Key, const DeltaChunk*>>& chunks) {
    FILE* f = fopen(path.c_str(), "wb");
    if (!f) return false;
    // RGN5: RGN4 (RGN3's run-length densities, then the placed-material channel coded the same way)
    // on the kVoxelSize lattice.
    fwrite("RGN5", 1, 4, f);
    const int32_t n = (int32_t)chunks.size();
    fwrite(&n, 4, 1, f);
    std::vector<uint16_t> enc, encM;
    for (const auto& c : chunks) {
        int cx, cy, cz;
        TerrainDeltas::Unpack(c.first, cx, cy, cz);
        EncodeChunk(*c.second, enc);
        EncodeMaterials(*c.second, encM);
        const int32_t hdr[5] = { cx, cy, cz, (int32_t)(enc.size() * 2), (int32_t)(encM.size() * 2) };
        fwrite(hdr, 4, 5, f);
        fwrite(enc.data(), 2, enc.size(), f);
        if (!encM.empty()) fwrite(encM.data(), 2, encM.size(), f); // (#3560) no materials: data() may be null, UB for fwrite
    }
    fclose(f);
    return true;
}

// (#3532) A chunk's byte counts must fit in what is left of the file.
static bool RegionSizesFit(int32_t densityBytes, int32_t materialBytes, long long remaining) {
    return densityBytes > 0 && materialBytes >= 0 && (long long)densityBytes + (long long)materialBytes <= remaining;
}

// (#3552) A chunk coordinate from a file or the wire. Chunks are 8 m; the largest body (the star) has a radius of
// 1,000,000 m = 125,000 chunks. This limit is over four times that and inside KeyOf's 21 bits (+-1,048,576).
static bool SaneLoadedChunk(int x, int y, int z) {
    constexpr int kMax = 1 << 19;
    return x >= -kMax && x <= kMax && y >= -kMax && y <= kMax && z >= -kMax && z <= kMax;
}

static bool ReadRegion(const std::string& path, TerrainDeltasBuilder& b) {
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) return false;
    char magic[4];
    int32_t n = 0;
    bool ok = fread(magic, 1, 4, f) == 4 && fread(&n, 4, 1, f) == 1;
    long long fileSize = 0; { const long at = ftell(f); fseek(f, 0, SEEK_END); fileSize = ftell(f); fseek(f, at, SEEK_SET); }
    // RGN5: run-length, deltas in 1/64 steps, + the placed-material channel. RGN1-4 sit on the old 1 m lattice: their edits
    // would land in the wrong place on the kVoxelSize one (a save-breaking change, 2026-11-12), so they are skipped.
    if (ok && memcmp(magic, "RGN5", 4) != 0) { LOG_WARN("World", "%s: terrain edits on the old 1 m lattice, skipped\n", path.c_str()); fclose(f); return true; }
    std::vector<unsigned char> comp;
    for (int32_t i = 0; ok && i < n; ++i) {
        int32_t hdr[5] = {};
        if (fread(hdr, 4, 5, f) != 5 || hdr[3] <= 0 || hdr[4] < 0 || !SaneLoadedChunk(hdr[0], hdr[1], hdr[2])) { ok = false; break; }
        if (!RegionSizesFit(hdr[3], hdr[4], fileSize - (long long)ftell(f))) { ok = false; break; } // (#3532)
        comp.resize((size_t)hdr[3]);
        if (fread(comp.data(), 1, comp.size(), f) != comp.size()) { ok = false; break; }
        auto chunk = std::make_shared<DeltaChunk>();
        if (!DecodeChunk((const uint16_t*)comp.data(), comp.size() / 2, *chunk)) { ok = false; break; }
        if (hdr[4] > 0) {
            std::vector<unsigned char> mats((size_t)hdr[4]);
            if (fread(mats.data(), 1, mats.size(), f) != mats.size() || !DecodeMaterials((const uint16_t*)mats.data(), mats.size() / 2, *chunk)) { ok = false; break; }
        }
        b.setChunk(TerrainDeltas::KeyOf(hdr[0], hdr[1], hdr[2]), chunk);
    }
    fclose(f);
    return ok;
}

// Writes a body's changed regions (all of them, after removing old files, the first time it is
// saved to this directory). Returns the number of region files written.
int SaveRegionsFor(const TerrainDeltas& edits, std::unordered_set<TerrainDeltas::Key>& dirty, bool& allDirty, std::string& savedTo, int body, const std::string& dir) {
    const bool full = allDirty || savedTo != dir;
    if (full) {
        const std::string prefix = TextFormat("b%d_", body);
        FilePathList files = LoadDirectoryFiles(dir.c_str());
        for (unsigned int i = 0; i < files.count; ++i)
            if (std::string(GetFileName(files.paths[i])).rfind(prefix, 0) == 0) std::remove(files.paths[i]);
        UnloadDirectoryFiles(files);
    }
    std::unordered_map<TerrainDeltas::Key, std::vector<std::pair<TerrainDeltas::Key, const DeltaChunk*>>> byRegion;
    for (const auto& kv : edits.chunks) {
        const TerrainDeltas::Key r = TerrainDeltas::RegionOf(kv.first);
        if (full || dirty.count(r)) byRegion[r].push_back({ kv.first, kv.second.get() });
    }
    int written = 0;
    for (const auto& kv : byRegion) written += WriteRegion(RegionFile(dir, body, kv.first), kv.second) ? 1 : 0;
    // (#1843) A changed region with no chunks left (its edits cleared): its old file goes, or the next load brings them back.
    if (!full)
        for (const TerrainDeltas::Key r : dirty) if (!byRegion.count(r)) std::remove(RegionFile(dir, body, r).c_str());
    dirty.clear();
    allDirty = false;
    savedTo = dir;
    return written;
}
static int SaveBodyRegions(Planetoid& p, int body, const std::string& dir) {
    return SaveRegionsFor(*p.edits, p.dirtyRegions, p.allRegionsDirty, p.regionsSavedTo, body, dir);
}

// Reads every region file of a body into a new delta snapshot.
std::shared_ptr<const TerrainDeltas> LoadRegionsFor(int body, const std::string& dir, size_t strokes) {
    TerrainDeltasBuilder b(TerrainDeltas{});
    if (DirectoryExists(dir.c_str())) {
        const std::string prefix = TextFormat("b%d_", body);
        FilePathList files = LoadDirectoryFiles(dir.c_str());
        for (unsigned int i = 0; i < files.count; ++i)
            if (std::string(GetFileName(files.paths[i])).rfind(prefix, 0) == 0 && !ReadRegion(files.paths[i], b))
                LOG_ERROR("World", "%s: damaged region file\n", files.paths[i]);
        UnloadDirectoryFiles(files);
    }
    b.state().strokes = strokes;
    return b.finish();
}

// ---- Late-join sync (#776): regions in memory, as the save writes them ----

std::vector<TerrainDeltas::Key> Regions_List(const TerrainDeltas& d) {
    std::unordered_set<TerrainDeltas::Key> set;
    for (const auto& kv : d.chunks) set.insert(TerrainDeltas::RegionOf(kv.first));
    std::vector<TerrainDeltas::Key> out(set.begin(), set.end());
    std::sort(out.begin(), out.end());
    return out;
}

// RGN5 bytes of one region's chunks (the save's layout), chunks in key order: the same content always encodes the same,
// so its hash compares across machines.
std::vector<uint8_t> Region_Encode(const TerrainDeltas& d, TerrainDeltas::Key region) {
    std::vector<std::pair<TerrainDeltas::Key, const DeltaChunk*>> chunks;
    for (const auto& kv : d.chunks) if (TerrainDeltas::RegionOf(kv.first) == region) chunks.push_back({ kv.first, kv.second.get() });
    std::sort(chunks.begin(), chunks.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    std::vector<uint8_t> out;
    auto put = [&](const void* p, size_t n) { const uint8_t* b = (const uint8_t*)p; out.insert(out.end(), b, b + n); };
    put("RGN5", 4);
    const int32_t n = (int32_t)chunks.size();
    put(&n, 4);
    std::vector<uint16_t> enc, encM;
    for (const auto& c : chunks) {
        int cx, cy, cz;
        TerrainDeltas::Unpack(c.first, cx, cy, cz);
        EncodeChunk(*c.second, enc);
        EncodeMaterials(*c.second, encM);
        const int32_t hdr[5] = { cx, cy, cz, (int32_t)(enc.size() * 2), (int32_t)(encM.size() * 2) };
        put(hdr, sizeof hdr);
        put(enc.data(), enc.size() * 2);
        put(encM.data(), encM.size() * 2);
    }
    return out;
}

uint64_t Region_Hash(const std::vector<uint8_t>& bytes) {
    uint64_t h = 14695981039346656037ull;
    for (uint8_t b : bytes) { h ^= b; h *= 1099511628211ull; }
    return h;
}

// (#3699) The terrain half of the region table: one hash per edited region (Region_Hash of its RGN5 bytes),
// sorted by region key (Regions_List sorts).
std::vector<std::pair<TerrainDeltas::Key, uint64_t>> TerrainRegionHashes(const TerrainDeltas& deltas) {
    std::vector<std::pair<TerrainDeltas::Key, uint64_t>> out;
    for (const TerrainDeltas::Key r : Regions_List(deltas)) out.push_back({ r, Region_Hash(Region_Encode(deltas, r)) });
    return out;
}

// Replace one region's chunks on a body with these RGN5 bytes (empty: clear it) and rebuild what shows it.
bool Region_Install(Planetoid& p, TerrainDeltas::Key region, const uint8_t* data, size_t size) {
    std::vector<std::pair<TerrainDeltas::Key, std::shared_ptr<DeltaChunk>>> got;
    if (size > 0) {
        size_t at = 0;
        auto take = [&](void* dst, size_t n) { if (at + n > size) return false; memcpy(dst, data + at, n); at += n; return true; };
        char magic[4]; int32_t n = 0;
        if (!take(magic, 4) || memcmp(magic, "RGN5", 4) != 0 || !take(&n, 4) || n < 0 || n > kRegionChunks * kRegionChunks * kRegionChunks) return false;
        for (int32_t i = 0; i < n; ++i) {
            int32_t hdr[5];
            if (!take(hdr, sizeof hdr) || hdr[3] <= 0 || hdr[4] < 0 || at + (size_t)hdr[3] + (size_t)hdr[4] > size || (hdr[3] & 1) || (hdr[4] & 1) || !SaneLoadedChunk(hdr[0], hdr[1], hdr[2])) return false;
            auto chunk = std::make_shared<DeltaChunk>();
            std::vector<uint16_t> words((size_t)hdr[3] / 2), mats((size_t)hdr[4] / 2);
            take(words.data(), (size_t)hdr[3]);
            take(mats.data(), (size_t)hdr[4]);
            if (!DecodeChunk(words.data(), words.size(), *chunk)) return false;
            if (!mats.empty() && !DecodeMaterials(mats.data(), mats.size(), *chunk)) return false;
            const TerrainDeltas::Key k = TerrainDeltas::KeyOf(hdr[0], hdr[1], hdr[2]);
            if (TerrainDeltas::RegionOf(k) != region) return false; // (a chunk outside the region it claims)
            got.push_back({ k, chunk });
        }
        if (at != size) return false;
    }
    PROFILE_SCOPE("edits: fold"); // (#1791) the parts of a big edit, by name in a profile
    TerrainDeltasBuilder b(*p.edits);
    for (auto it = b.state().chunks.begin(); it != b.state().chunks.end();)
        it = TerrainDeltas::RegionOf(it->first) == region ? b.state().chunks.erase(it) : std::next(it);
    for (auto& [k, c] : got) b.setChunk(k, c);
    p.edits = b.finish();
    p.dirtyRegions.insert(region);
    p.lodDirty = true;
    // Rebuild the region's nodes (and its trees' cover) with the new deltas.
    int rx, ry, rz;
    TerrainDeltas::Unpack(region, rx, ry, rz);
    const float side = kRegionChunks * kDeltaChunk * kVoxelSize; // metres
    const Vector3 centre{ (rx + 0.5f) * side, (ry + 0.5f) * side, (rz + 0.5f) * side };
    const float reach = side * 0.8661f + 2.0f;
    { // (#3343) one record for the whole region: its box, no chunk list
        EditRecord r;
        r.cause = EditCause::RegionInstall;
        r.bodyId = p.id;
        r.worldTime = WorldTime();
        r.lo = { rx * side, ry * side, rz * side };
        r.hi = { (rx + 1) * side, (ry + 1) * side, (rz + 1) * side };
        p.editLog.append(std::move(r));
    }
    RequestRemesh(p, centre, reach);
    if (p.trees) p.trees->onEdit(centre, reach, p.edits);
    return true;
}

static bool WriteWorldSave(Scene& world) {
    const auto saveStart = std::chrono::steady_clock::now(); // (#6244) for the S0 timing line
    if (gBeforeSaveWorld) gBeforeSaveWorld(); // (#1183) queued foundations land first (their terrain is saved with them)
    if (!DirectoryExists("saves")) MakeDirectory("saves");
    // (#6244) The S0 sidecar first: a worker writes its .tmp while the world file is written here.
    s0save::WorldSave s0(SAVE_PATH_STR);
    // Written to <save>.tmp and renamed over the save when complete (#346): a crash mid-save leaves the last save whole.
    const std::string tmpPath = SAVE_PATH_STR + ".tmp";
    FILE* f = fopen(tmpPath.c_str(), "w");
    if (!f) return false;
    const DVec3 camWorld = world.renderOrigin + world.camera.position;
    const DVec3 tgtWorld = world.renderOrigin + world.camera.target;
    // v4: the system definition is stored in the save, so a save reloads the system it was made in
    // even if bodies.txt has changed since.
    fprintf(f, "RAYLIBGAME_SAVE %d\n", kSaveVersion); // 13 (#346): the player's state in their record (<save>.players/), teams; 12 (#360): ponds' water bricks saved even drained
    fprintf(f, "seed %u\nbodies %zu\n", worldGen.lastSeed, worldGen.system.bodies.size());
    for (const BodyDef& b : worldGen.system.bodies) fprintf(f, "%s\n", FormatBodyDef(b).c_str());
    fprintf(f, "time %.17g\n", worldTime); // v5: the world clock (orbits); (#2082) all of the double: 1 us was ~1 mm of Luna's orbit
    fprintf(f, "camera %.6f %.6f %.6f %.6f %.6f %.6f\n", camWorld.x, camWorld.y, camWorld.z, tgtWorld.x, tgtWorld.y, tgtWorld.z);
    fprintf(f, "%s\n", PartPalette_Line().c_str()); // v14 (#1881): part numbers below are indices into these names
    // Game-specific state (player, inventory, ...) written by whoever registered the hook.
    fprintf(f, "extras\n");
    if (saveExtrasHook) saveExtrasHook(f);
    fprintf(f, "end_extras\n");
    // v7: terrain edits live in region files next to the save (RegionDir), written incrementally:
    // only regions changed since the last save, unless the body has never been saved there.
    const std::string dir = RegionDir();
    if (!DirectoryExists(dir.c_str())) MakeDirectory(dir.c_str());
    int index = 0, regionsWritten = 0;
    size_t totalStrokes = 0;
    for (auto& obj : world.objects) {
        Planetoid* p = dynamic_cast<Planetoid*>(obj.get());
        if (!p || p->ringRock >= 0 || p->vehicle) continue; // promoted ring rocks: saved with their ring (below); rockets: by the game
        const int bodyIndex = index++;
        // (#346) the body's NetId too: a load finds the body by it, not by its place in the list
        // (Plan 11 F7b, #2082) The angle in double (the spin's own, while current): a float angle rounded to 1e-6 deg put
        // everything on the body up to cm off after a load.
        const bool exact = p->spinAngleSet && (float)p->spinAngle[0] == p->rotation.x && (float)p->spinAngle[1] == p->rotation.y && (float)p->spinAngle[2] == p->rotation.z;
        const double ang[3] = { exact ? p->spinAngle[0] : p->rotation.x, exact ? p->spinAngle[1] : p->rotation.y, exact ? p->spinAngle[2] : p->rotation.z };
        fprintf(f, "planetoid %d netid %llu rot %.17g %.17g %.17g strokes %zu\n", bodyIndex, (unsigned long long)p->netId, ang[0], ang[1], ang[2], p->edits->strokes);
        totalStrokes += p->edits->strokes;
        // v6: chopped / harvested plants (id, world time removed); they regrow from that time.
        const PlantRemovals none;
        const PlantRemovals& rm = p->trees ? p->trees->removals() : none;
        fprintf(f, "plants %zu\n", rm.size());
        for (const auto& kv : rm) fprintf(f, "%llu %.3f\n", (unsigned long long)kv.first, kv.second);
        // v8: build plots and their parts.
        if (p->plots) p->plots->save(f, p->netId); else fprintf(f, "plots 0\n");
        Factory::Save(f, p->id); // v9: machine contents
        Fluid::Save(f, p->id);   // v11: flowing water
        regionsWritten += SaveBodyRegions(*p, bodyIndex, dir);
    }
    // v10: ring rocks a visit changed (edits, plots), whether they are voxel bodies now or not.
    for (auto& ring : gRings) ring->save(f, dir);
    // (#6244) Last, where a build from before it stops reading. None: this save leaves the sidecar as it is.
    if (s0.serial()) fprintf(f, "s0serial %llu\n", (unsigned long long)s0.serial());
    const bool written = fflush(f) == 0 && !ferror(f);
    if (fclose(f) != 0 || !written) { std::error_code ec; std::filesystem::remove(tmpPath, ec); LOG_ERROR("World", "%s: could not write the save\n", SAVE_PATH); return false; }
    std::error_code ec;
    const auto waitStart = std::chrono::steady_clock::now();
    s0.Wait(); // (#6244) both .tmp files are complete before either rename
    const std::chrono::duration<double, std::milli> waited = std::chrono::steady_clock::now() - waitStart;
    std::filesystem::rename(tmpPath, SAVE_PATH_STR, ec); // replaces the old save in one step
    if (ec) { LOG_ERROR("World", "%s: could not replace the save: %s\n", SAVE_PATH, ec.message().c_str()); return false; }
    s0.Commit(); // (#5739) S0 water, beside the save
    LOG_INFO("World", "saved %zu strokes to %s (%d region files written)\n", totalStrokes, SAVE_PATH, regionsWritten);
    BackupSave();
    if (s0.serial())
        LOG_INFO("World", "S0 save: waited %.1f ms for the .s0 worker, %.1f ms for the whole save on the main thread\n", waited.count(),
                 std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - saveStart).count());
    return true;
}

namespace {
constexpr int kSaveWaitFrames = 60; // then the save blocks for the step
struct { Scene* world = nullptr; std::vector<void (*)(bool)> done; int frames = 0; } gAskedSave;
} // namespace

bool SaveWorld(Scene& world) {
    const auto asked = std::exchange(gAskedSave, {}); // this save is the one asked for
    if (asked.world) s0world::EndSaveHold();
    const bool ok = WriteWorldSave(world);
    for (auto* done : asked.done) done(ok);
    return ok;
}

void RequestSaveWorld(Scene& world, void (*done)(bool ok)) {
    gAskedSave.world = &world;
    // an autosave must not drop a pending F5's messages: one save, every caller's result
    auto& all = gAskedSave.done;
    if (done && std::find(all.begin(), all.end(), done) == all.end()) all.push_back(done);
    if (!s0world::HoldForSave()) FlushRequestedSave();
}

void RequestedSave_Frame() {
    if (gAskedSave.world && (!s0world::HoldForSave() || ++gAskedSave.frames >= kSaveWaitFrames)) FlushRequestedSave();
}

void FlushRequestedSave() {
    if (gAskedSave.world) SaveWorld(*gAskedSave.world);
}

// Backups (#346, user: the newest 5): after each save, the world file and the player records (<save>.players/) are copied
// into <save>.backups/<date-time>/, and only the newest kBackups are kept. The regions are not copied (large, and written
// in place chunk by chunk). RAYLIBGAME_BACKUPS=N keeps N (0: none).
int BackupsKept() { static const int n = getenv("RAYLIBGAME_BACKUPS") ? std::max(0, atoi(getenv("RAYLIBGAME_BACKUPS"))) : 5; return n; }
std::string BackupDir() { return SAVE_PATH_STR + ".backups"; }
std::string BackupSaveAt(const std::string& savePath, const std::string& prefix, bool withRegions, bool* saveCopied) {
    namespace fs = std::filesystem;
    std::error_code ec;
    // The name sorts by time: date, time, milliseconds (two saves in one second still get their own).
    const auto now = std::chrono::system_clock::now();
    const std::time_t t = std::chrono::system_clock::to_time_t(now);
    const int ms = (int)(std::chrono::duration_cast<std::chrono::milliseconds>(now.time_since_epoch()).count() % 1000);
    std::tm tm{};
#ifdef _WIN32
    localtime_s(&tm, &t);
#else
    localtime_r(&t, &tm);
#endif
    char stamp[40];
    snprintf(stamp, sizeof(stamp), "%04d%02d%02d-%02d%02d%02d-%03d", tm.tm_year + 1900, tm.tm_mon + 1, tm.tm_mday, tm.tm_hour, tm.tm_min, tm.tm_sec, ms);
    const fs::path to = fs::path(savePath + ".backups") / (prefix + stamp);
    fs::create_directories(to, ec);
    const fs::path save = savePath;
    fs::copy_file(save, to / save.filename(), fs::copy_options::overwrite_existing, ec);
    if (saveCopied) *saveCopied = !ec;
    // The backup a switch back asks for (with regions) is whole or not there: no half folder stays.
    auto failed = [&] { std::error_code gone; if (withRegions) fs::remove_all(to, gone); return std::string(); };
    if (ec) { LOG_WARN("World", "backup of %s: %s\n", savePath.c_str(), ec.message().c_str()); return failed(); }
    std::vector<fs::path> parts = { savePath + ".players", s0save::PathFor(savePath) }; // (#5739)
    if (withRegions) parts.push_back(savePath + ".regions");
    bool all = true;
    for (const fs::path& part : parts) {
        const bool there = fs::exists(part, ec);
        if (!ec && !there) continue;
        if (!ec) fs::copy(part, to / part.filename(), fs::copy_options::recursive | fs::copy_options::overwrite_existing, ec);
        if (ec) { LOG_WARN("World", "backup of %s: %s\n", part.string().c_str(), ec.message().c_str()); all = false; }
    }
    return all ? to.string() : failed();
}

void BackupSave(const char* prefix) {
    namespace fs = std::filesystem;
    const int keep = BackupsKept();
    if (keep <= 0) return;
    bool copied = false; // a player record or S0 water that would not copy (a locked file) still lets the old ones go
    BackupSaveAt(SAVE_PATH_STR, prefix, false, &copied);
    if (!copied) return;
    std::error_code ec;
    std::vector<fs::path> all;
    for (const auto& e : fs::directory_iterator(BackupDir(), ec)) if (e.is_directory() && e.path().filename().string().rfind("pre-", 0) != 0) all.push_back(e.path());
    std::sort(all.begin(), all.end());
    for (size_t i = 0; i + keep < all.size(); ++i) fs::remove_all(all[i], ec); // the oldest beyond the newest `keep`
}

static LoadPhases gLastLoad;
const LoadPhases& LastLoadPhases() { return gLastLoad; }

static std::string gLastLoadError;
const std::string& LastLoadError() { return gLastLoadError; }

bool LoadWorldSave(Scene& world) {
    FlushRequestedSave(); // (#6244) a load right after F5 reads that save
    gLastLoadError.clear();
    FILE* f = fopen(SAVE_PATH, "r");
    if (!f) return false;
    int version = 0;
    if (fscanf(f, "RAYLIBGAME_SAVE %d", &version) != 1) {
        fclose(f);
        gLastLoadError = std::string(SAVE_PATH) + " is not a save file";
        LOG_ERROR("World", "%s: no save header\n", SAVE_PATH);
        return false;
    }
    // (#1693) Refuse what this build cannot read before anything is touched: a newer build's save, or one older than 13.
    {
        std::string why;
        if (!Save_VersionSupported(version, why)) {
            fclose(f);
            gLastLoadError = why;
            LOG_ERROR("World", "%s: %s\n", SAVE_PATH, why.c_str());
            return false;
        }
    }
    // An older save (13 on) is brought to the current format in memory: the backup first (the file on disk stays as it is;
    // the upgraded save is written by the next save), then the lines go through the migration chain into a temporary file
    // that the one reader parses. A multiplayer client never migrates: the host's save is the only one.
    std::string migratedPath, upgradeNote;
    struct RemoveWhenDone { const std::string& path; ~RemoveWhenDone() { if (!path.empty()) { std::error_code ec; std::filesystem::remove(path, ec); } } } removeMigrated{ migratedPath }; // (every return below has closed `f` first)
    if (version < kSaveVersion) {
        if (gNetRole == NetRole::Client) {
            fclose(f);
            gLastLoadError = "A multiplayer client does not upgrade saves (this one is version " + std::to_string(version) + ")";
            LOG_ERROR("World", "%s: %s\n", SAVE_PATH, gLastLoadError.c_str());
            return false;
        }
        fclose(f);
        BackupSave(("pre-v" + std::to_string(version) + "-").c_str()); // (#1693) kept: the newest-5 rotation skips "pre-v" folders
        std::vector<std::string> lines;
        MigrateContext ctx;
        std::string error;
        migratedPath = SAVE_PATH_STR + ".migrating";
        if (!Save_ReadLines(SAVE_PATH_STR, lines) || !Save_Migrate(version, lines, ctx, error) || !Save_WriteLines(migratedPath, lines)) {
            if (error.empty()) error = "could not read or write the save";
            gLastLoadError = "Could not upgrade this save from version " + std::to_string(version) + ": " + error;
            LOG_ERROR("World", "%s: %s\n", SAVE_PATH, gLastLoadError.c_str());
            std::error_code ec;
            std::filesystem::remove(migratedPath, ec);
            return false;
        }
        upgradeNote = Save_UpgradeNote(ctx);
        LOG_WARN("World", "%s: %s\n", SAVE_PATH, upgradeNote.c_str());
        f = fopen(migratedPath.c_str(), "r");
        if (!f) { gLastLoadError = "could not read the upgraded save"; return false; }
        if (fscanf(f, "RAYLIBGAME_SAVE %d", &version) != 1) { fclose(f); return false; }
    }
    Save_SetLoadingVersion(version);
    Fluid::Reset(); // the save carries its own water
    s0spot::Reset(); // (#5655) not saved: the spot refills
    unsigned int seed = 0;
    SystemDef sys;
    double c[6];
    bool ok = false;
    {
        // seed, then "bodies N" and N definition lines (same syntax as bodies.txt).
        size_t n = 0;
        ok = fscanf(f, " seed %u bodies %zu", &seed, &n) == 2;
        int ch;
        while (ok && (ch = fgetc(f)) != '\n' && ch != EOF) {} // rest of the "bodies" line
        char line[1024];
        for (size_t i = 0; ok && i < n; ++i) {
            BodyDef d;
            std::string error;
            ok = fgets(line, sizeof(line), f) != nullptr;
            if (ok) {
                std::string s(line);
                while (!s.empty() && (s.back() == '\n' || s.back() == '\r')) s.pop_back();
                ok = ParseBodyDef(s, d, error);
                if (!ok) LOG_WARN("World", "%s: body %zu: %s\n", SAVE_PATH, i, error.c_str());
                else sys.bodies.push_back(d);
            }
        }
    }
    double savedTime = 0.0;
    if (ok) ok = fscanf(f, " time %lf", &savedTime) == 1;
    ok = ok && fscanf(f, " camera %lf %lf %lf %lf %lf %lf", &c[0], &c[1], &c[2], &c[3], &c[4], &c[5]) == 6;
    // v14 (#1881): the part types' names in the order this file numbers them; every part number below goes through it
    // (a v13 file got the old order from its migration). Back to identity when the load ends, however it ends.
    std::vector<PartType> palette;
    if (ok) {
        static char pline[16384];
        ok = fscanf(f, " ") == 0 && fgets(pline, sizeof pline, f) && PartPalette_Parse(pline, palette);
        if (!ok) LOG_ERROR("World", "%s: no part palette after the camera line\n", SAVE_PATH);
    }
    PartPalette_Set(palette);
    struct PaletteReset { ~PaletteReset() { PartPalette_Set({}); } } paletteReset;
    if (!ok) { fclose(f); LOG_ERROR("World", "%s: could not read the header\n", SAVE_PATH); gLastLoadError = std::string(SAVE_PATH) + ": could not read the header"; return false; }

    worldTime = savedTime; // before regenerating: orbiting bodies are placed for this time
    worldGen.seed = seed;
    worldGen.system = sys;
    worldGen.systemLoaded = true;
    // RAYLIBGAME_LOAD_PROFILE=1: where the load's time goes (--test-persist's load gate).
    using lclk = std::chrono::steady_clock;
    static const bool loadProfile = getenv("RAYLIBGAME_LOAD_PROFILE") && getenv("RAYLIBGAME_LOAD_PROFILE")[0] == '1';
    auto lms = [](lclk::time_point a) { return std::chrono::duration<double, std::milli>(lclk::now() - a).count(); };
    const auto lt0 = lclk::now();
    double regionsMs = 0.0, fluidMs = 0.0, plotsMs = 0.0;
    regenerateWorld(world);
    const double regenMs = lms(lt0);
    world.setCameraWorld(DVec3(c[0], c[1], c[2]), DVec3(c[3], c[4], c[5]));

    {
        char tok[64] = {};
        if (fscanf(f, " %63s", tok) == 1 && std::string(tok) == "extras") {
            if (loadExtrasHook) loadExtrasHook(f); // must consume through "end_extras"
            else while (fscanf(f, " %63s", tok) == 1 && std::string(tok) != "end_extras") {}
        }
    }

    // Edits are attached before the next worldUpdate() requests nodes, so each node is built
    // once with its edits already applied.
    std::vector<Planetoid*> planetoids;
    for (auto& obj : world.objects) if (auto* p = dynamic_cast<Planetoid*>(obj.get())) planetoids.push_back(p);
    int index = 0;
    size_t editCount = 0;
    double rot[3] = {};
    char kind[16] = {};
    const std::string dir = RegionDir();
    while (fscanf(f, " planetoid %d", &index) == 1) {
        // (#346) "netid <id>" since format 13's step 3: the body is found by it; a save from before it by its place in the list
        unsigned long long netid = 0;
        const long at = ftell(f);
        if (fscanf(f, " netid %llu", &netid) != 1) { fseek(f, at, SEEK_SET); netid = 0; }
        if (fscanf(f, " rot %lf %lf %lf %15s %zu", &rot[0], &rot[1], &rot[2], kind, &editCount) != 5) break;
        Planetoid* body = netid ? Planetoid::findNet((NetId)netid) : nullptr;
        if (!body) body = index >= 0 && index < (int)planetoids.size() ? planetoids[index] : nullptr;
        std::shared_ptr<const TerrainDeltas> deltas;
        if (std::string(kind) != "strokes") { LOG_ERROR("World", "%s: planetoid %d: unknown edit record \"%s\"\n", SAVE_PATH, index, kind); break; }
        // The deltas are in the region files.
        {
            const auto rt = lclk::now();
            deltas = LoadRegionsFor(index, dir, editCount);
            regionsMs += lms(rt);
        }
        PlantRemovals plants;
        size_t plantCount = 0;
        if (fscanf(f, " plants %zu", &plantCount) == 1) {
            for (size_t i = 0; i < plantCount; ++i) {
                unsigned long long id = 0;
                double t = 0.0;
                if (fscanf(f, " %llu %lf", &id, &t) != 2) break;
                plants[(uint64_t)id] = t;
            }
        }
        // Build plots.
        const auto pt = lclk::now();
        auto plots = std::make_unique<PlotSet>();
        if (!plots->load(f)) LOG_ERROR("World", "%s: damaged plot data\n", SAVE_PATH);
        if (body) body->plots = plots->plots.empty() ? nullptr : std::move(plots);
        Factory::Load(f, body ? body->id : 0); // machine contents, applied when the layouts reach the simulation
        plotsMs += lms(pt);
        const auto ft = lclk::now();
        Fluid::Load(f, body ? body->id : 0); // flowing water (classified again as it loads)
        fluidMs += lms(ft);
        if (body) {
            body->edits = deltas;
            // (F7b, #2082) The double angle and its phase at the saved clock, so advanceBodies continues the rotation from
            // exactly where it was (it re-derives the phase only from an angle set elsewhere).
            body->rotation = { (float)rot[0], (float)rot[1], (float)rot[2] };
            const float sp[3] = { body->spin.x, body->spin.y, body->spin.z };
            for (int k = 0; k < 3; ++k) { body->spinAngle[k] = rot[k]; body->spinPhase[k] = rot[k] - (double)sp[k] * worldTime; }
            body->spinPhaseFor = body->spin;
            body->spinAngleSet = true;
            body->dirtyRegions.clear();
            body->allRegionsDirty = false;
            body->regionsSavedTo = dir;
            // (#2789) Conjured mana fields were saved while they stood; their timers are not, so they expire on load (the
            // ground as it was before them; no save format change). The regions they were in save again without them.
            if (body->field) {
                TerrainDeltasBuilder b(*body->edits);
                std::unordered_set<TerrainDeltas::Key> touched;
                if (b.unfillAll(*body->field, &touched) > 0) {
                    body->edits = b.finish();
                    for (TerrainDeltas::Key k : touched) body->dirtyRegions.insert(TerrainDeltas::RegionOf(k));
                }
            }
            if (body->trees) body->trees->setRemovals(plants);
        }
    }
    // Ring rocks with edits or plots (kept as the ring's dormant state until promoted).
    int ringNo = 0, rock = 0;
    size_t rockStrokes = 0;
    while (fscanf(f, " ringrock %d %d strokes %zu", &ringNo, &rock, &rockStrokes) == 3) {
        if (ringNo >= 0 && ringNo < (int)gRings.size()) gRings[ringNo]->loadRock(f, rock, rockStrokes, dir);
        else { PlotSet skip; skip.load(f); Factory::ReadSaved(f); }
    }
    unsigned long long s0Serial = 0;
    if (fscanf(f, " s0serial %llu", &s0Serial) != 1) s0Serial = 0; // (#6244)
    fclose(f);
    gLastLoad = { regenMs, regionsMs, plotsMs, fluidMs };
    if (loadProfile) printf("load: %.0f ms: regenerate the world %.0f, region deltas %.0f, plots + machines %.0f, fluid %.0f, rest %.0f\n",
                            lms(lt0), regenMs, regionsMs, plotsMs, fluidMs, lms(lt0) - regenMs - regionsMs - plotsMs - fluidMs);
    // Every body is in its saved state now (rotation above): positions kept in a body's frame go back to world space here
    // (#901: the player's record was read in the extras, before the rotation came back, and stood on the wrong ground).
    Contraption_LoadDone(world); // (#3839) lifted bodies join the world, posed on their parents' saved rotation
    if (loadDoneHook) loadDoneHook();
    // (#5739) After every body's saved edits are attached (#5863): an S0 spot or window is built after this, from them,
    // so saved water goes back onto the dug ground.
    s0save::AfterWorldLoad(s0Serial);
    LOG_INFO("World", "loaded %s (seed %u)\n", SAVE_PATH, seed);
    if (!upgradeNote.empty() && gSaveNoticeHook) gSaveNoticeHook(upgradeNote); // (#1693) the one toast after an upgrade
    return true;
}

void loadWorld(Scene& world) {
    // Load the world scene from a file or initialize it
    LOG_INFO("Scene", "Loading world scene...\n");
    std::ifstream file("assets/scenes/world");
    if (!file.is_open()) {
        std::cerr << "Failed to open world scene file." << std::endl;
        return;
    }

    std::string line;
    while (getline(file, line)) {
        if (line.empty()) continue; // Skip empty lines

        LOG_DEBUG("Scene", "Processing line: %s\n", line.c_str());
        std::stringstream ss(line);
        std::string cell;
        std::vector<std::string> result;
        while(std::getline(ss, cell, ',')) {
            result.push_back(cell);
        }
        if (result.size() == 13) {
            std::string type = result[0];
            std::string name = result[1];
            Vector3 position = { std::stof(result[2]), std::stof(result[3]), std::stof(result[4]) };
            Vector3 rotation = { std::stof(result[5]), std::stof(result[6]), std::stof(result[7]) };
            Color color = { static_cast<unsigned char>(std::stoi(result[8])),
                            static_cast<unsigned char>(std::stoi(result[9])),
                            static_cast<unsigned char>(std::stoi(result[10])),
                            static_cast<unsigned char>(std::stoi(result[11])) };
            float scale = std::stof(result[12]);

            if (type == "gameobject") {
                LOG_DEBUG("Scene", "Creating GameObject: %s\n", name.c_str());
                std::string modelPath = "assets/models/" + name + "/" + name + ".obj";
                std::string texturePath = "assets/models/" + name + "/diffuse.png";
                Model model;
                if (!FileExists(modelPath.c_str())) {
                    std::cerr << "Model file does not exist: " << modelPath << std::endl;
                    continue;
                } else {
                    model = LoadModel(modelPath.c_str());
                    LOG_DEBUG("Scene", "meshCount: %d, materialCount: %d, boneCount: %d\n", model.meshCount, model.materialCount, model.boneCount);
                    LOG_DEBUG("Scene", "bones: %p, bindPose: %p\n", model.bones, model.bindPose);
                    if (model.boneCount > 0 && (model.bones == nullptr || model.bindPose == nullptr)) {
                        model.boneCount = 0;
                        model.bones = nullptr;
                        model.bindPose = nullptr;
                    }
                }

                if (model.meshCount == 0 || model.materialCount == 0) {
                    std::cerr << "Failed to load model or materials: " << modelPath << std::endl;
                    continue;
                }

                if (FileExists(texturePath.c_str()) && model.materials != nullptr && model.materials[0].maps != nullptr) {
                    model.materials[0].maps[MATERIAL_MAP_DIFFUSE].texture = LoadTexture(texturePath.c_str());
                } else {
                    LOG_WARN("Scene", "Texture file does not exist or materials/maps not allocated: %s\n", texturePath.c_str());
                }
                world.objects.push_back(std::make_unique<GameObject>(type, name, position, rotation, color, scale, model));
                LOG_DEBUG("Scene", "GameObject created: %s\n", name.c_str());
            } else if (type == "text") {
                world.uiObjects.push_back(std::make_unique<TextObject>(name, position, rotation, color, scale, static_cast<int>(scale * 20))); // Assuming scale is used for font size
            } else if (type == "cube" || type == "sphere") {
                world.objects.push_back(std::make_unique<GameObject>(type, name, position, rotation, color, scale));
            } else {
                std::cerr << "Unknown object type: " << type << std::endl;
                continue; // Skip unknown types
            }
        } else {
            std::cerr << "Invalid line format: " << line << std::endl;
            continue; // Skip invalid lines
        }
    }
    file.close();
}


Vector3 RiverCurrent(Planetoid* p, Vector3 renderPoint) {
    if (!p || !p->field) return { 0, 0, 0 };
    const Vector3 local = p->toLocal(renderPoint);
    if (s0spot::Sample s; s0world::Query(*p, local, s)) { // (#5655, #4176) where S0 is, its water answers, m/s
        const float v = Vector3Length(s.velocity);
        return v > 0.0f ? Vector3Scale(p->dirToWorld(Vector3Scale(s.velocity, 1.0f / v)), v) : Vector3{ 0, 0, 0 };
    }
    const auto* pf = dynamic_cast<const PlanetField*>(p->field.get());
    const RiverNetwork* net = pf ? pf->rivers() : nullptr;
    if (!net) return { 0, 0, 0 };
    const float d = Vector3Length(local);
    if (d < 1.0f || Fluid::Simulated(*p, local)) return { 0, 0, 0 };
    if (s0world::Owns(*p) && !s0world::NoWindow(*p, local)) { // S0 only: no stand-in where a window stands
        s0world::Miss(s0world::Missing::Current);
        return { 0, 0, 0 };
    }
    if (s0world::Owns(*p)) { // (#6216) a far take booked the river dry: FarLevel says dry (surfR NaN)
        float surf, bed;
        if (s0world::FarLevel(*p, local, surf, bed) && std::isnan(surf)) return { 0, 0, 0 };
    }
    const Vector3 dir = Vector3Scale(local, 1.0f / d);
    if (pf->waterSourceAt(dir).kind != 1) return { 0, 0, 0 };   // rivers only
    const RiverNetwork::Hit h = net->nearest(dir, 60.0f);
    if (!h.found || h.dist >= h.halfWidth + 3.0f) return { 0, 0, 0 };
    Vector3 flow = Vector3Subtract(h.down, Vector3Scale(dir, Vector3DotProduct(h.down, dir)));
    const float fl = Vector3Length(flow);
    if (fl < 1e-4f) return { 0, 0, 0 };
    const float speed = sqrtf(std::max(0.0f, 1.0f - h.dist / (h.halfWidth + 3.0f))); // as water.fs shows it (voxel.cpp)
    return Vector3Scale(p->dirToWorld(Vector3Scale(flow, 1.0f / fl)), speed); // dirToWorld normalizes: scale after (#2205)
}

Vector3 RiverCurrentBody(Planetoid* p, Vector3 renderFeet, Vector3 up, float heightM) {
    // (#6647) asked at feet + 0.9 m, as RiverCurrent was: only the velocity is replaced by the band feet..head
    // when that point lies in a box column with cells. Without a box the answer is bit for bit today's.
    const Vector3 sample = Vector3Add(renderFeet, Vector3Scale(up, 0.9f));
    if (p && p->field && heightM > 0) {
        s0spot::Sample s;
        if (s0world::BodyCurrent(*p, p->toLocal(sample), p->toLocal(renderFeet),
                                 p->toLocal(Vector3Add(renderFeet, Vector3Scale(up, heightM))), s)) {
            const float v = Vector3Length(s.velocity);
            return v > 0.0f ? Vector3Scale(p->dirToWorld(Vector3Scale(s.velocity, 1.0f / v)), v) : Vector3{ 0, 0, 0 };
        }
        return RiverCurrent(p, sample);
    }
    return RiverCurrent(p, sample);
}

bool IsUnderwater(Scene& world, Vector3 renderPoint) {
    Planetoid* p = NearestPlanetoid(world, renderPoint);
    return p && IsUnderwaterAt(*p, p->toLocal(renderPoint));
}

bool IsUnderwaterAt(const Planetoid& body, Vector3 local) {
    const Planetoid* p = &body;
    if (!p->field) return false;
    const auto* pf = dynamic_cast<const PlanetField*>(p->field.get());
    if (!pf) return false;
    if (s0spot::Sample s; s0world::Query(*p, local, s)) return s.underwater; // (#5655, #4176) one water level where S0 is
    const float d = Vector3Length(local);
    if (float surf, bed; s0world::FarLevel(*p, local, surf, bed)) return d < surf; // (#5991) as the far take; NaN: dry
    const float sea = pf->seaLevelRadius();
    if (sea <= 0.0f || d < 1.0f) return false;
    if (Fluid::Wet(*p, local)) return true; // simulated water
    if (Fluid::Simulated(*p, local)) return false; // a simulated cell decides (#360: a drained pond is dry)
    const Vector3 dir = Vector3Scale(local, 1.0f / d);
    // The water surface here: the sea, or a river or pond above it.
    float surface = sea;
    if (d >= sea && pf->inlandWaterNear(dir, 0.0f)) {
        const float w = pf->waterElevation(dir);
        if (w != PlanetField::kNoWater) surface = std::max(surface, sea + w);
    }
    if (d >= surface || d <= pf->radius + pf->elevation(dir)) return false; // over the surface or under the bed
    if (s0world::Owns(*p) && !s0world::NoWindow(*p, local)) { // S0 only: generated water answers where no window stands
        s0world::Miss(s0world::GapAt(*p, local) == s0world::World::Gap::UnderBed ? s0world::Missing::Cave : s0world::Missing::Underwater);
        return false;
    }
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#869): body-local <-> world frames under spin ----
#include "unit_helpers.h"
#include <random>

namespace {
// A body at `pos` (no GL: chunks are never built), turned by `rot` degrees about X, Y, Z.
std::unique_ptr<Planetoid> MakeBody(DVec3 pos, Vector3 rot, float radius = 60000.0f) {
    auto b = std::make_unique<Planetoid>("unit", pos, rot, 1.0f, 42u, radius);
    b->rotation = rot;
    return b;
}
double Dist(const DVec3& a, const DVec3& b) { return (a - b).length(); }
}

// (#6647) Without S0, RiverCurrentBody falls back to RiverCurrent at feet + 0.9 m, exactly as the player asked
// before: on a generated river the two agree, and the current is not zero.
TEST(Frames, RiverCurrentBodyFallsBackToTheSampleOnGeneratedRivers) {
    auto b = MakeBody({ 0, 0, 0 }, { 0, 0, 0 }, 16000.0f);
    b->field = std::make_shared<PlanetField>(42u, 16000.0f, false);
    Planetoid* body = b.get();
    const auto* pf = dynamic_cast<const PlanetField*>(body->field.get());
    const RiverNetwork* net = pf ? pf->rivers() : nullptr;
    ASSERT_NE(net, nullptr);
    int found = 0;
    for (int lat = -80; lat <= 80 && found < 5; lat += 2)
        for (int lon = 0; lon < 360 && found < 5; lon += 2) {
            const float th = lat * 0.0174533f, ph = lon * 0.0174533f;
            const Vector3 dir{ std::cos(th) * std::cos(ph), std::sin(th), std::cos(th) * std::sin(ph) };
            const RiverNetwork::Hit h = net->nearest(dir, 60.0f);
            if (!h.found || h.dist >= h.halfWidth) continue; // on the river, not beside it
            const Vector3 local = Vector3Scale(dir, 16001.0f);
            const Vector3 render = body->toWorld(local);
            const Vector3 v = RiverCurrent(body, render);
            if (Vector3Length(v) <= 0.0f) continue;
            const Vector3 up = body->dirToWorld(dir);
            const Vector3 got = RiverCurrentBody(body, render, up, 1.7f);
            const Vector3 want = RiverCurrent(body, Vector3Add(render, Vector3Scale(up, 0.9f)));
            EXPECT_NEAR(got.x, want.x, 1e-5f) << "lat " << lat << " lon " << lon;
            EXPECT_NEAR(got.y, want.y, 1e-5f);
            EXPECT_NEAR(got.z, want.z, 1e-5f);
            if (++found >= 5) return;
        }
    EXPECT_GE(found, 1) << "no generated river point with current found";
}

// local -> world -> local is exact to micrometres 60 km from the centre, the body 100 km from the origin, at any angle.
TEST(Frames, LocalWorldRoundTripAt60km) {
    std::mt19937 rng(1);
    std::uniform_real_distribution<float> ang(0.0f, 360.0f);
    std::uniform_real_distribution<double> dir(-1.0, 1.0);
    for (int i = 0; i < 500; ++i) {
        auto b = MakeBody({ 100000.0, -20000.0, 5000.0 }, { ang(rng), ang(rng), ang(rng) });
        DVec3 l{ dir(rng), dir(rng), dir(rng) };
        l = l * (60000.0 / std::max(1e-9, l.length()));
        const DVec3 w = b->toWorldD(l);
        EXPECT_NEAR(Dist(w, b->worldPos), 60000.0, 1e-6) << "a rotation keeps distances";
        EXPECT_LT(Dist(b->toLocalD(w), l), 1e-6);
    }
}

// The double transform is the float model matrix's (raymath MatrixRotateXYZ), so chunks and physics agree.
TEST(Frames, DoubleTransformMatchesTheModelMatrix) {
    std::mt19937 rng(2);
    std::uniform_real_distribution<float> ang(0.0f, 360.0f), c(-200.0f, 200.0f);
    for (int i = 0; i < 200; ++i) {
        auto b = MakeBody({ 0.0, 0.0, 0.0 }, { ang(rng), ang(rng), ang(rng) }, 500.0f);
        const Vector3 l = { c(rng), c(rng), c(rng) };
        const Vector3 wf = b->toWorld(l);
        const DVec3 wd = b->toWorldD(DVec3(l));
        EXPECT_LT(Dist(DVec3(wf), wd), 2e-4) << "rotation " << b->rotation.x << " " << b->rotation.y << " " << b->rotation.z;
        const Vector3 dw = b->dirToWorld(Vector3Normalize(l));
        const Vector3 dq = Vector3RotateByQuaternion(Vector3Normalize(l), b->rotationQuat());
        EXPECT_LT(Vector3Distance(dw, dq), 1e-5f);
        EXPECT_LT(Vector3Distance(b->dirToLocal(dw), Vector3Normalize(l)), 1e-5f);
    }
}

// The float toLocal (render space -> body-local) is what collision samples the density through (#1072). A point near the
// render origin, 60 km out from a turning body's centre, maps to body-local within a body-local float's rounding of the
// double path, at every angle - the old float matrix inverse was off by mm to ~2 cm and differently from angle to angle.
TEST(Frames, FloatToLocalMatchesTheDoublePathAt60km) {
    auto b = MakeBody(DVec3(0.0, -60010.0, 0.0), { 0.0f, 0.0f, 0.0f });
    b->position = { 0.0f, -60010.0f, 0.0f }; // render origin at the world origin: the body's centre 60 km below it
    double worst = 0.0;
    for (int k = 0; k < 400; ++k) {
        b->rotation = { 0.0f, 200.0f + 0.003f * (float)k, 0.0f }; // a turning planet, ~1 m of surface travel a step
        const Vector3 c = { 0.37f, 1.20f, -0.81f };              // a capsule sphere near the player (render space)
        const DVec3 ref = b->toLocalD(DVec3(c.x, c.y, c.z));   // render origin = world origin here
        const Vector3 l = b->toLocal(c);
        worst = std::max(worst, (DVec3(l.x, l.y, l.z) - ref).length());
        EXPECT_LT(Vector3Distance(b->toWorld(l), c), 0.01f);   // and back
    }
    EXPECT_LT(worst, 0.004); // body-local float rounding at 60 km: 0.8 mm measured (the old float matrix: 8.6 mm)
}

// Plan 11 F3 (#1277): a point that stays put on a turning body (the player standing, the camera of a still player) reads
// back from the gameplay helpers as the same body-local point at every angle with RAYLIBGAME_FRAMES=1 (one rounding of
// the exact point; since #1072 the float path holds still too for a fixed render origin). Off: today's path bit for bit.
TEST(Frames, GameplayReadersHoldStillOnATurningBody) {
    const bool was = Frames_On();
    auto b = MakeBody(DVec3(0.0, -60010.0, 0.0), { 0.0f, 200.0f, 0.0f });
    const DVec3 L(310.25, 60004.75, -122.5);                 // a body-fixed point near the surface, 60 km out
    const DVec3 ro = b->toWorldD(L);                          // the render origin near it, as the camera keeps it
    b->position = (b->worldPos - ro).toFloat();
    double worstOn = 0.0, worstD = 0.0;
    int movedOn = 0;
    Vector3 firstOn{};
    for (int k = 0; k < 400; ++k) {
        b->rotation = { 0.0f, 200.0f + 0.003f * (float)k, 0.0f }; // ~1 m of surface travel a step
        const DVec3 w = b->toWorldD(L);
        Frames_SetOn(false);
        const Vector3 off = b->toLocalOf(w, ro);
        const Vector3 old = b->toLocal((w - ro).toFloat());
        EXPECT_EQ(memcmp(&off, &old, sizeof off), 0) << "switch off: today's float path, bit for bit";
        Frames_SetOn(true);
        const Vector3 on = b->toLocalOf(w, ro);
        worstOn = std::max(worstOn, (DVec3(on) - L).length());
        worstD = std::max(worstD, (b->toLocalRenderD((w - ro).toFloat(), ro) - L).length());
        if (k == 0) { firstOn = on; }
        if (memcmp(&on, &firstOn, sizeof on) != 0) ++movedOn;
    }
    Frames_SetOn(was);
    EXPECT_EQ(movedOn, 0) << "switch on: the still point reads back as the same float at every angle";
    EXPECT_LT(worstOn, 0.004);  // that float is one rounding of the exact point (at 60 km: <= 3.9 mm ulp)
    EXPECT_LT(worstD, 1e-4);    // the aim ray's double origin: the render-space float's rounding only (micrometres)
}

// A body-fixed point's velocity from the spin (surfaceVelocity) is the rate its world position changes: the player rides
// on it, and a wrong one slides everything standing on a turning planet (#749, #856).
namespace {
// The reference: the body-fixed point's world velocity by a central difference of the rotation in double (BodyRotationD's
// formula with double angles: the stored float angles step 1.5e-5 deg at 200 deg, too coarse to difference).
DVec3 SpinVelocityD(Vector3 rotDeg, Vector3 spinDeg, const DVec3& l) {
    auto world = [&](double t) {
        const double ax = -((double)rotDeg.x + spinDeg.x * t) * (PI / 180.0), ay = -((double)rotDeg.y + spinDeg.y * t) * (PI / 180.0),
                     az = -((double)rotDeg.z + spinDeg.z * t) * (PI / 180.0);
        const double cx = cos(ax), sx = sin(ax), cy = cos(ay), sy = sin(ay), cz = cos(az), sz = sin(az);
        const double r[3][3] = { { cz * cy, sz * cy, -sy }, { cz * sy * sx - sz * cx, sz * sy * sx + cz * cx, cy * sx }, { cz * sy * cx + sz * sx, sz * sy * cx - cz * sx, cy * cx } };
        return DVec3(r[0][0] * l.x + r[0][1] * l.y + r[0][2] * l.z, r[1][0] * l.x + r[1][1] * l.y + r[1][2] * l.z, r[2][0] * l.x + r[2][1] * l.y + r[2][2] * l.z);
    };
    const double h = 1e-3;
    return (world(h) - world(-h)) * (1.0 / (2.0 * h));
}
// Worst |surfaceVelocity - reference| / speed over `n` random orientations (0: the identity only).
double WorstSurfaceVelocityError(int n, Vector3 spin) {
    std::mt19937 rng(749);
    std::uniform_real_distribution<float> ang(0.0f, 360.0f);
    double worst = 0.0;
    for (int i = 0; i <= n; ++i) {
        const Vector3 rot = i == 0 ? Vector3{ 0, 0, 0 } : Vector3{ ang(rng), ang(rng), ang(rng) };
        auto b = MakeBody({ 0.0, 0.0, 0.0 }, rot);
        b->spin = spin;
        const DVec3 l{ 31000.0, 42000.0, -28000.0 }; // ~59 km out
        const DVec3 ref = SpinVelocityD(rot, spin, l);
        const Vector3 v = b->surfaceVelocity(b->toWorldD(l).toFloat()); // render origin = the world origin; the body sits there
        worst = std::max(worst, Dist(DVec3(v), ref) / std::max(1e-9, ref.length()));
    }
    return worst;
}
}

// A planet's spin (about its Y axis, as bodies.txt gives it) at any orientation.
TEST(Frames, SurfaceVelocityIsTheSpinOfABodyFixedPoint) {
    EXPECT_LT(WorstSurfaceVelocityError(500, { 0, 0.1f, 0 }), 0.002) << "worst relative error over 500 orientations";
}

// Disabled until #872: a spin about several Euler axes at once (ring rocks, asteroids) is off by up to 1.5%: the angular
// velocity comes from a float quaternion's acosf(w) near w = 1. Run with --gtest_also_run_disabled_tests.
TEST(Frames, DISABLED_SurfaceVelocityOfAMultiAxisSpin) {
    EXPECT_LT(WorstSurfaceVelocityError(500, { 0.02f, -0.1f, 0.05f }), 0.002) << "worst relative error over 500 orientations";
}

// A whole day of turning: the same local point comes back to the same place, and its local coordinates never drift.
TEST(Frames, ADayOfSpinKeepsLocalPointsFixed) {
    auto b = MakeBody({ 0.0, 0.0, 0.0 }, { 0, 0, 0 });
    const DVec3 l{ 1234.5, 59900.25, -321.125 };
    const DVec3 w0 = b->toWorldD(l);
    for (int deg = 0; deg <= 360; deg += 15) {
        b->rotation.y = (float)deg;
        EXPECT_LT(Dist(b->toLocalD(b->toWorldD(l)), l), 1e-6) << deg << " deg";
    }
    EXPECT_LT(Dist(b->toWorldD(l), w0), 0.1) << "360 deg is a full turn (raylib's float DEG2RAD: within 10 cm at 60 km)";
}

// Plan 11 F1 (#667): a point on a turning body moves evenly, step by step. Near 360 deg the float Euler angle steps by
// 3.05e-5 deg, so a surface point 60 km out jumped by up to ~3 cm between steps (frames/still: 13-31 mm). With the double
// pose (RAYLIBGAME_FRAMES=1) every 1/60 s step moves it the same arc, to well under a millimetre.
TEST(Frames, DoublePoseMovesASurfacePointEvenly) {
    auto stepSpread = [](bool doublePose) {
        Frames_SetOn(doublePose);
        auto b = MakeBody({ 0.0, 0.0, 0.0 }, { 0, 0, 0 });
        b->spin = { 0.0f, 0.1f, 0.0f }; // Terra's day: 360 deg an hour
        const DVec3 l{ 1234.5, 31000.0, 51300.0 }; // a surface point ~60 km out, off the axis
        double lo = 1e9, hi = 0.0;
        DVec3 last{};
        for (int k = 0; k <= 600; ++k) {
            const double a = 359.0 + 0.1 * k / 60.0; // 10 s of spin up to 360 deg, 1/60 s steps
            b->spinAngle[1] = a; b->spinAngleSet = true;
            b->rotation = { 0.0f, (float)a, 0.0f }; // advanceBodies stores the float from the double
            const DVec3 w = b->toWorldD(l);
            if (k > 0) { const double d = Dist(w, last); lo = std::min(lo, d); hi = std::max(hi, d); }
            last = w;
        }
        Frames_SetOn(false);
        return hi - lo;
    };
    const double floatSpread = stepSpread(false), doubleSpread = stepSpread(true);
    EXPECT_GT(floatSpread, 0.005) << "the float angle's steps: uneven by cm (the test still sees the old path)";
    EXPECT_LT(doubleSpread, 1e-4) << "the double pose: even steps";
}

// (#1843) Edits cleared from a region stay cleared after an incremental save and a load (its old region file went too).
TEST(RegionSaves, AClearedRegionStaysClearedAfterSaveAndLoad) {
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / "raylibgame_unit_1843";
    std::error_code ec;
    fs::remove_all(dir, ec);
    fs::create_directories(dir, ec);
    const std::string d = dir.string();
    const TerrainDeltas::Key key = TerrainDeltas::KeyOf(3, -2, 5);
    auto chunk = std::make_shared<DeltaChunk>();
    chunk->set(0, 120);
    TerrainDeltas edited;
    edited.chunks[key] = chunk;
    std::unordered_set<TerrainDeltas::Key> dirty;
    bool allDirty = true;
    std::string savedTo;
    EXPECT_EQ(SaveRegionsFor(edited, dirty, allDirty, savedTo, 0, d), 1) << "the first save writes the region";
    auto loaded = LoadRegionsFor(0, d, 1);
    ASSERT_TRUE(loaded && loaded->chunks.count(key)) << "and it loads back";
    // The region's chunks cleared (Region_Install of an empty region: marked dirty), then an incremental save.
    TerrainDeltas cleared;
    dirty.insert(TerrainDeltas::RegionOf(key));
    SaveRegionsFor(cleared, dirty, allDirty, savedTo, 0, d);
    loaded = LoadRegionsFor(0, d, 1);
    EXPECT_TRUE(!loaded || loaded->chunks.empty()) << "the cleared edits came back from the old region file";
    fs::remove_all(dir, ec);
}

// (#3699) The per-region terrain checksum survives a region save and reload: several edits
// in two regions hash to the same sorted table after LoadRegionsFor.
TEST(RegionSaves, TerrainRegionHashesSurvivesRegionSaveAndReload) {
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / "raylibgame_unit_3699";
    std::error_code ec;
    fs::remove_all(dir, ec);
    fs::create_directories(dir, ec);
    const std::string d = dir.string();
    auto first = std::make_shared<DeltaChunk>();
    first->set(0, 120); first->set(65, -40); first->set(1024, 7);
    auto second = std::make_shared<DeltaChunk>();
    second->set(3, -200); second->set(100, 33); second->setMat(0, 3);
    TerrainDeltas edited;
    edited.chunks[TerrainDeltas::KeyOf(0, 0, 0)] = first;
    edited.chunks[TerrainDeltas::KeyOf(17, 3, 0)] = second; // a different region than KeyOf(0,0,0)
    const auto before = TerrainRegionHashes(edited);
    ASSERT_EQ(before.size(), 2u) << "one hash per edited region";
    EXPECT_LT(before[0].first, before[1].first) << "sorted by region key";
    EXPECT_NE(before[0].second, 0ull);
    EXPECT_NE(before[1].second, 0ull);
    EXPECT_NE(before[0].second, before[1].second) << "different regions, different hashes";
    std::unordered_set<TerrainDeltas::Key> dirty;
    bool allDirty = true;
    std::string savedTo;
    EXPECT_EQ(SaveRegionsFor(edited, dirty, allDirty, savedTo, 0, d), 2) << "both regions written";
    const auto loaded = LoadRegionsFor(0, d, 0);
    ASSERT_TRUE(loaded);
    EXPECT_EQ(TerrainRegionHashes(*loaded), before) << "the per-region checksums survive the save and reload";
    auto changed = std::make_shared<DeltaChunk>(*first);
    changed->set(0, 121);
    TerrainDeltas tweaked;
    tweaked.chunks[TerrainDeltas::KeyOf(0, 0, 0)] = changed;
    tweaked.chunks[TerrainDeltas::KeyOf(17, 3, 0)] = second;
    EXPECT_NE(TerrainRegionHashes(tweaked)[0].second, before[0].second) << "one changed value changes the region hash";
    EXPECT_EQ(TerrainRegionHashes(tweaked)[1].second, before[1].second) << "the untouched region keeps its hash";
    EXPECT_TRUE(TerrainRegionHashes(TerrainDeltas{}).empty()) << "no edits, no hashes";
    fs::remove_all(dir, ec);
}

// (#2371) A new save of a world another save already baked: the first save's bake reaches the shared copy, the second
// (no cache of its own) gets it before its start, a later re-bake replaces it, and a load never writes it.
TEST(SharedBake, ANewSaveOfTheSameWorldGetsItsBake) {
    namespace fs = std::filesystem;
    std::error_code ec;
    const std::string dir = ::testing::TempDir() + "shared-bake-2371";
    fs::remove_all(dir, ec);
    fs::create_directories(dir, ec);
    auto write = [](const std::string& path, const char* text) { FILE* f = fopen(path.c_str(), "wb"); ASSERT_TRUE(f); fputs(text, f); fclose(f); };
    auto read = [](const std::string& path) { std::string s; if (FILE* f = fopen(path.c_str(), "rb")) { char buf[64]; size_t n; while ((n = fread(buf, 1, sizeof buf, f)) > 0) s.append(buf, n); fclose(f); } return s; };
    const std::string shared = JoinedErosionCachePath(dir + "/bakes", 7, "", { "Terra 60000" }, "");
    const std::string first = dir + "/world_34.sav.erosion", second = dir + "/world.sav.erosion";
    EXPECT_FALSE(SharedBake_Before(first, shared)) << "nothing shared yet";
    write(first, "the bake");                  // the first save bakes
    SharedBake_After(first, shared, true);
    EXPECT_EQ(read(shared), "the bake");
    EXPECT_TRUE(SharedBake_Before(second, shared)) << "a new save of the same world";
    EXPECT_EQ(read(second), "the bake") << "the second save starts from the first's bake (it baked again: #2371)";
    write(second, "a newer bake");             // a later version bakes again: the shared copy follows
    SharedBake_After(second, shared, true);
    EXPECT_EQ(read(shared), "a newer bake");
    write(first, "an old bake");
    SharedBake_After(first, shared, false);    // a load (no bake) never overwrites the shared copy
    EXPECT_EQ(read(shared), "a newer bake");
    EXPECT_FALSE(SharedBake_Before(first, shared)) << "a save's own cache is never replaced";
    EXPECT_EQ(read(first), "an old bake");
    write(second + ".rivers", "rivers 1");   // (#4894) the network follows the bake, both ways
    SharedBake_After(second, shared, true);
    EXPECT_EQ(read(shared + ".rivers"), "rivers 1");
    SharedBake_Before(dir + "/third.sav.erosion", shared);
    EXPECT_EQ(read(dir + "/third.sav.erosion.rivers"), "rivers 1") << "a new save gets the shared river network";
    EXPECT_FALSE(SharedBake_Before(dir + "/other.sav.erosion", "")) << "off (MP, scenarios)";
    int leftovers = 0;
    for (const auto& e : fs::recursive_directory_iterator(dir, ec)) leftovers += e.path().string().find(".copy") != std::string::npos;
    EXPECT_EQ(leftovers, 0) << "temp copies left behind";
    fs::remove_all(dir, ec);
}

// (#2261) A joined client's bake cache is the server's world's, whatever the player's name: one file per seed, world-gen
// settings and bodies; a per-name cache from before is adopted once and never overwrites the world's.
TEST(JoinCache, ErosionCacheIsKeyedByWorldNotName) {
    namespace fs = std::filesystem;
    std::error_code ec;
    const std::string dir = ::testing::TempDir() + "join-cache-2261";
    fs::remove_all(dir, ec);
    fs::create_directories(dir, ec);
    const std::vector<std::string> bodies = { "planet Terra 60000", "moon Luna 8000" };
    const std::string a = JoinedErosionCachePath(dir, 42, "ocean 0.4\n", bodies, dir + "/client_alice.sav.erosion");
    const std::string b = JoinedErosionCachePath(dir, 42, "ocean 0.4\n", bodies, dir + "/client_bob.sav.erosion");
    EXPECT_EQ(a, b) << "two names, one world: one cache";
    EXPECT_NE(a, JoinedErosionCachePath(dir, 43, "ocean 0.4\n", bodies, "")) << "another seed";
    EXPECT_NE(a, JoinedErosionCachePath(dir, 42, "ocean 0.5\n", bodies, "")) << "other settings";
    EXPECT_NE(a, JoinedErosionCachePath(dir, 42, "ocean 0.4\n", { "planet Terra 60000" }, "")) << "other bodies";
    EXPECT_FALSE(fs::exists(a, ec)) << "nothing to adopt: no file made";
    auto write = [](const std::string& path, const char* text) { FILE* f = fopen(path.c_str(), "wb"); ASSERT_TRUE(f); fputs(text, f); fclose(f); };
    auto read = [](const std::string& path) { std::string s; if (FILE* f = fopen(path.c_str(), "rb")) { char buf[64]; size_t n; while ((n = fread(buf, 1, sizeof buf, f)) > 0) s.append(buf, n); fclose(f); } return s; };
    write(dir + "/client_alice.sav.erosion", "alice's bake");
    EXPECT_EQ(JoinedErosionCachePath(dir, 42, "ocean 0.4\n", bodies, dir + "/client_alice.sav.erosion"), a);
    EXPECT_EQ(read(a), "alice's bake") << "the per-name cache is adopted";
    EXPECT_TRUE(fs::exists(dir + "/client_alice.sav.erosion", ec)) << "copied, not moved";
    write(dir + "/client_bob.sav.erosion", "bob's older bake");
    JoinedErosionCachePath(dir, 42, "ocean 0.4\n", bodies, dir + "/client_bob.sav.erosion");
    EXPECT_EQ(read(a), "alice's bake") << "an existing world cache is never overwritten by a per-name one";
    int leftovers = 0;
    for (const auto& e : fs::directory_iterator(dir, ec)) if (e.path().string().find(".copy") != std::string::npos) ++leftovers;
    EXPECT_EQ(leftovers, 0) << "no temp copies left behind";
    fs::remove_all(dir, ec);
}

// ---- Fuzz (#3526): a damaged region file is refused; it never crashes or asks for 64 MB at once ----
#include "fuzz_util.h"
// (#3532, fixed in #3573: a chunk header's byte count was trusted: one allocation of 2 GB at seed 35264 iter 8.)
TEST(FuzzSaves, RegionFiles_3532) {
    const std::string dir = UnitTest::ScratchDir();
    DeltaChunk a, b;
    a.set(5, 100); a.set(1000, -200); a.set(DeltaChunk::kN - 1, 7); a.setMat(7, 3);
    for (int i = 0; i < 300; ++i) b.set(i * 97 % DeltaChunk::kN, (int16_t)(i - 150));
    ASSERT_TRUE(WriteRegion(dir + "/seed.rgn", { { TerrainDeltas::KeyOf(1, 2, 3), &a }, { TerrainDeltas::KeyOf(-4, 5, 6), &b } }));
    std::string seedBytes;
    if (FILE* f = fopen((dir + "/seed.rgn").c_str(), "rb")) { char buf[4096]; size_t n; while ((n = fread(buf, 1, sizeof buf, f)) > 0) seedBytes.append(buf, n); fclose(f); }
    ASSERT_GT(seedBytes.size(), 60u);
    { TerrainDeltasBuilder ok(TerrainDeltas{}); ASSERT_TRUE(ReadRegion(dir + "/seed.rgn", ok)); EXPECT_EQ(ok.finish()->chunks.size(), 2u); }
    Fuzz::RunFile("ReadRegion", dir, 3000, 35264, (size_t)64 << 20,
        [&](std::mt19937& rng) {
            std::vector<uint8_t> v(seedBytes.begin(), seedBytes.end());
            v = Fuzz::MutateBytes(v, rng);
            if (rng() % 4 == 0 && v.size() >= 28) { const uint32_t big[] = { 0x7FFFFFFFu, 0x40000000u, 0x10000000u }; const uint32_t x = big[rng() % 3]; memcpy(&v[(rng() & 1) ? 20 : 24], &x, 4); } // the first chunk's sizes
            return std::string(v.begin(), v.end());
        },
        [&](const std::string& path) { TerrainDeltasBuilder bld(TerrainDeltas{}); ReadRegion(path, bld); bld.finish(); });
}

// (#3564) The incremental snapshot equals the from-scratch one after edits, and a snapshot a worker holds
// keeps its meaning after later edits and a second publish.
TEST(GrassSync, IncrementalEqualsFromScratchAndHeldStaysUnchanged) {
    auto b = MakeBody({ 0.0, 0.0, 0.0 }, { 0.0f, 0.0f, 0.0f });
    b->plots = std::make_unique<PlotSet>();
    auto pl = b->plots->createAt(1, Vector3{ 0.0f, 60000.0f, 0.0f });
    ASSERT_NE(pl, nullptr);
    ASSERT_GE(pl->place(Part{ PartType::Cube, Int3{ 0, 0, 0 }, 0, 0 }), 0);
    SyncGrassBlockers(*b);
    const auto snap0 = Grass_BlockersOf(static_cast<const DensityField*>(b->field.get())); // held across the edits
    const int glass = pl->place(Part{ PartType::Cube, Int3{ 1, 0, 0 }, 0, 3 }); // removed below
    ASSERT_GE(glass, 0);
    ASSERT_GE(pl->place(Part{ PartType::Cube, Int3{ 2, 0, 0 }, 0, 0 }), 0);
    ASSERT_TRUE(pl->remove(glass));
    SyncGrassBlockers(*b);
    EXPECT_TRUE(snap0->at(0).cells.count(Int3{ 0, 0, 0 })); // the held snapshot still says the cell is there
    EXPECT_TRUE(snap0->at(0).solid.count(Int3{ 0, 0, 0 }));
    const auto snap = Grass_BlockersOf(static_cast<const DensityField*>(b->field.get()));
    GrassBlockers want; GrassBlockPlot g; // the from-scratch walk
    for (const auto& kv : pl->cells) { g.cells.insert(kv.first);
        if (PartBlocksSky(pl->parts[kv.second.part])) { g.solid.insert(kv.first); if (kv.second.shape.full) g.full.insert(kv.first); } }
    want.push_back(std::move(g));
    ASSERT_EQ(snap->size(), want.size());
    for (int x = -1; x <= 3; ++x) { const Int3 c{ x, 0, 0 };
        EXPECT_EQ(snap->at(0).cells.count(c), want.at(0).cells.count(c));
        EXPECT_EQ(snap->at(0).solid.count(c), want.at(0).solid.count(c));
        EXPECT_EQ(snap->at(0).full.count(c), want.at(0).full.count(c)); }
}

// (#3564) 100 one-cell edits in one sync leave the delta under the 32-entry floor (base 100: 100 / 64 < 32),
// not all 100 (the old 4096 kept them); the folded base and the published set still hold every cell.
TEST(GrassSync, EditedPlotCompactsPastItsLimit) {
    auto b = MakeBody({ 0.0, 0.0, 0.0 }, { 0.0f, 0.0f, 0.0f });
    b->plots = std::make_unique<PlotSet>();
    auto pl = b->plots->createAt(1, Vector3{ 0.0f, 60000.0f, 0.0f });
    ASSERT_NE(pl, nullptr);
    for (int k = 0; k < 100; ++k) ASSERT_GE(pl->place(Part{ PartType::Cube, Int3{ k, 0, 0 }, 0, 0 }), 0);
    SyncGrassBlockers(*b);
    const auto& st = b->grassStates.at(1);
    EXPECT_LT((int)st.cells.delta.size(), 32);
    EXPECT_GT(st.cells.base->count(Int3{ 99, 0, 0 }), 0u);
    const auto snap = Grass_BlockersOf(static_cast<const DensityField*>(b->field.get()));
    ASSERT_NE(snap, nullptr);
    ASSERT_EQ(snap->size(), 1u);
    for (int k = 0; k <= 100; ++k) EXPECT_EQ(snap->at(0).cells.count(Int3{ k, 0, 0 }), k < 100);
}

// (#3564) A plot whose base outgrew kGrassIdleFoldMaxBase cells: the idle frame and the publish keep its small delta
// (compact() would copy the big base), and the published snapshot still counts the new cell.
TEST(GrassSync, LargePlotKeepsASmallDeltaOnIdle) {
    auto b = MakeBody({ 0.0, 0.0, 0.0 }, { 0.0f, 0.0f, 0.0f });
    b->plots = std::make_unique<PlotSet>();
    auto pl = b->plots->createAt(1, Vector3{ 0.0f, 60000.0f, 0.0f });
    ASSERT_NE(pl, nullptr);
    ASSERT_GE(pl->place(Part{ PartType::Cube, Int3{ 0, 0, 0 }, 0, 0 }), 0);
    SyncGrassBlockers(*b);
    const auto& st = b->grassStates.at(1);
    const int N = kGrassIdleFoldMaxBase + 64;
    for (int k = 1; k < N; ++k) ASSERT_GE(pl->place(Part{ PartType::Cube, Int3{ k % 256, 0, k / 256 }, 0, 0 }), 0); // k = 0 is the seed cell
    SyncGrassBlockers(*b);
    if ((int)st.cells.base->size() <= kGrassIdleFoldMaxBase && !st.cells.delta.empty())
        SyncGrassBlockers(*b); // the cubes landed in the delta: the in-apply fold at GrassCompactLimit rebuilds the big base
    ASSERT_TRUE(st.cells.base);
    EXPECT_GT((int)st.cells.base->size(), kGrassIdleFoldMaxBase);
    ASSERT_GE(pl->place(Part{ PartType::Cube, Int3{ N % 256, 0, N / 256 }, 0, 0 }), 0);
    SyncGrassBlockers(*b);
    SyncGrassBlockers(*b); // idle: the big base keeps its delta instead of being copied
    EXPECT_EQ((int)st.cells.delta.size(), 1);
    const auto snap = Grass_BlockersOf(static_cast<const DensityField*>(b->field.get()));
    ASSERT_NE(snap, nullptr);
    ASSERT_EQ(snap->size(), 1u);
    EXPECT_EQ(snap->at(0).cells.count(Int3{ N % 256, 0, N / 256 }), 1u);
}

// (#3564) A 5000-cell burst on one plot: the plot's delta is applied and folded at most once per sync, the
// published snapshot holds every cell, and the per-plot fold counter moves by exactly one for the sync.
TEST(GrassSync, BigBurstFoldsOncePerSync) {
    auto b = MakeBody({ 0.0, 0.0, 0.0 }, { 0.0f, 0.0f, 0.0f });
    b->plots = std::make_unique<PlotSet>();
    auto pl = b->plots->createAt(1, Vector3{ 0.0f, 60000.0f, 0.0f });
    ASSERT_NE(pl, nullptr);
    ASSERT_GE(pl->place(Part{ PartType::Cube, Int3{ 0, 0, 0 }, 0, 0 }), 0);
    SyncGrassBlockers(*b);
    const auto& st = b->grassStates.at(1);
    for (int k = 1; k <= 5000; ++k) ASSERT_GE(pl->place(Part{ PartType::Cube, Int3{ k % 256, 0, k / 256 }, 0, 0 }), 0);
    const int c0 = gGrassCompacts;
    SyncGrassBlockers(*b);
    EXPECT_EQ(gGrassCompacts - c0, 1);
    EXPECT_TRUE(st.cells.delta.empty());
    const auto snap = Grass_BlockersOf(static_cast<const DensityField*>(b->field.get()));
    ASSERT_NE(snap, nullptr);
    ASSERT_EQ(snap->size(), 1u);
    EXPECT_EQ(snap->at(0).cells.count(Int3{ 136, 0, 19 }), 1u);
}

// (#3564) A town of small plots: after the burst sync the idle syncs fold every leftover delta into its base, so
// no plot keeps a delta map (and its per-publish copy) alive between edits, and the published set still equals
// a from-scratch read of the plots (base + delta).
TEST(GrassSync, SmallPlotsCompactWhenIdleAndMatchFromScratch) {
    auto b = MakeBody({ 0.0, 0.0, 0.0 }, { 0.0f, 0.0f, 0.0f });
    b->plots = std::make_unique<PlotSet>();
    const int N = 8;
    for (int i = 0; i < N; ++i) {
        auto pl = b->plots->createAt((uint32_t)(i + 1), Vector3{ (float)(32 * i), 60000.0f, 0.0f });
        ASSERT_NE(pl, nullptr);
        for (int k = 0; k < 3; ++k) ASSERT_GE(pl->place(Part{ PartType::Cube, Int3{ k, 0, 0 }, 0, 0 }), 0);
    }
    SyncGrassBlockers(*b); // the burst: every plot's delta applied and published
    SyncGrassBlockers(*b); // idle: folds every leftover delta into its base
    SyncGrassBlockers(*b); // idle again: nothing pending, returns at once
    EXPECT_EQ(b->grassStates.size(), (size_t)N);
    for (const auto& kv : b->grassStates)
        EXPECT_TRUE(kv.second.cells.delta.empty() && kv.second.solid.delta.empty() && kv.second.full.delta.empty())
            << "plot " << kv.first << " kept a delta map";
    const auto snap = Grass_BlockersOf(static_cast<const DensityField*>(b->field.get()));
    ASSERT_NE(snap, nullptr);
    ASSERT_EQ(snap->size(), (size_t)N); // publish order follows the plots' order
    for (int i = 0; i < N; ++i)
        for (int k = 0; k <= 3; ++k) {
            const Int3 c{ k, 0, 0 };
            EXPECT_EQ(snap->at(i).cells.count(c), k < 3);
            EXPECT_EQ(snap->at(i).solid.count(c), k < 3);
            EXPECT_EQ(snap->at(i).full.count(c), k < 3);
        }
}

// (#6693) A base built this sync already holds the current cells: the sync must not re-apply them.
TEST(GrassSync, BaseBuildIsNotFollowedByReapply) {
    auto b = MakeBody({ 0.0, 0.0, 0.0 }, { 0.0f, 0.0f, 0.0f });
    b->plots = std::make_unique<PlotSet>();
    auto pl = b->plots->createAt(1, Vector3{ 0.0f, 60000.0f, 0.0f });
    ASSERT_NE(pl, nullptr);
    for (int k = 0; k < 50; ++k) ASSERT_GE(pl->place(Part{ PartType::Cube, Int3{ k, 0, 0 }, 0, 0 }), 0);
    GrassBlocker_Stats().grassBlockerCells = 0;
    SyncGrassBlockers(*b);
    EXPECT_EQ(GrassBlocker_Stats().grassBlockerCells, 0L);
    const auto& st = b->grassStates.at(1);
    EXPECT_TRUE(st.cells.delta.empty() && st.solid.delta.empty() && st.full.delta.empty());
    ASSERT_TRUE(st.cells.base);
    EXPECT_EQ((int)st.cells.base->size(), 50);
    const auto snap = Grass_BlockersOf(static_cast<const DensityField*>(b->field.get()));
    ASSERT_NE(snap, nullptr);
    ASSERT_EQ(snap->size(), 1u);
    for (int x = -1; x <= 50; ++x) {
        const Int3 c{ x, 0, 0 };
        EXPECT_EQ(snap->at(0).cells.count(c), x >= 0 && x < 50);
        EXPECT_EQ(snap->at(0).solid.count(c), x >= 0 && x < 50);
        EXPECT_EQ(snap->at(0).full.count(c), x >= 0 && x < 50);
    }
}

// (#6693) Base builds spread over syncs by the cell budget, nearest origin first.
TEST(GrassSync, BaseBuildsSpreadNearestFirst) {
    auto b = MakeBody({ 0.0, 0.0, 0.0 }, { 0.0f, 0.0f, 0.0f });
    b->plots = std::make_unique<PlotSet>();
    for (int id = 1; id <= 6; ++id) {
        auto pl = b->plots->createAt((uint32_t)id, Vector3{ 32.f * id, 60000.f, 0.f });
        ASSERT_NE(pl, nullptr);
        for (int k = 0; k < 2000; ++k) ASSERT_GE(pl->place(Part{ PartType::Cube, Int3{ k % 256, 0, k / 256 }, 0, 0 }), 0);
    }
    SyncGrassBlockers(*b);
    EXPECT_EQ(b->grassStates.size(), 2u);
    EXPECT_TRUE(b->grassStates.count(1) && b->grassStates.count(2));
    const auto snap1 = Grass_BlockersOf(static_cast<const DensityField*>(b->field.get()));
    ASSERT_NE(snap1, nullptr);
    EXPECT_EQ(snap1->size(), 2u);
    for (int i = 0; i < 4 && b->grassStates.size() < 6; ++i) SyncGrassBlockers(*b);
    EXPECT_EQ(b->grassStates.size(), 6u);
    const auto snap = Grass_BlockersOf(static_cast<const DensityField*>(b->field.get()));
    ASSERT_NE(snap, nullptr);
    EXPECT_EQ(snap->size(), 6u);
    for (int id = 1; id <= 6; ++id) {
        const auto& st = b->grassStates.at((uint32_t)id);
        ASSERT_TRUE(st.cells.base);
        EXPECT_EQ((int)st.cells.base->size(), 2000);
    }
}

// (#6693) When the last pending bases finish with no changed cells, the sync still publishes.
TEST(GrassSync, LastPendingBasesPublishWithoutChanges) {
    auto b = MakeBody({ 0.0, 0.0, 0.0 }, { 0.0f, 0.0f, 0.0f });
    b->plots = std::make_unique<PlotSet>();
    for (int id = 1; id <= 4; ++id) {
        auto pl = b->plots->createAt((uint32_t)id, Vector3{ 32.f * id, 60000.f, 0.f });
        ASSERT_NE(pl, nullptr);
        for (int k = 0; k < 2000; ++k) ASSERT_GE(pl->place(Part{ PartType::Cube, Int3{ k % 256, 0, k / 256 }, 0, 0 }), 0);
    }
    SyncGrassBlockers(*b);
    EXPECT_EQ(b->grassStates.size(), 2u);
    for (auto& pl : b->plots->plots) pl->changedCells.clear();
    SyncGrassBlockers(*b);
    EXPECT_EQ(b->grassStates.size(), 4u);
    const auto snap = Grass_BlockersOf(static_cast<const DensityField*>(b->field.get()));
    ASSERT_NE(snap, nullptr);
    EXPECT_EQ(snap->size(), 4u);
    for (const auto& g : *snap) EXPECT_EQ(g.cells.count(Int3{ 0, 0, 0 }), 1u);
}

// (#3532) A chunk header with byte counts larger than the file is refused.
TEST(RegionFile, AChunkHeaderLargerThanTheFileIsRefused) {
    EXPECT_TRUE(RegionSizesFit(18, 0, 18));
    EXPECT_TRUE(RegionSizesFit(10, 8, 18));
    EXPECT_FALSE(RegionSizesFit(19, 0, 18));
    EXPECT_FALSE(RegionSizesFit(10, 9, 18));
    EXPECT_FALSE(RegionSizesFit(0x7FFFFFFF, 0x7FFFFFFF, 1000));
    EXPECT_FALSE(RegionSizesFit(0, 0, 18));
    EXPECT_FALSE(RegionSizesFit(4, -1, 18));

    const std::string dir = UnitTest::ScratchDir();

    // A good file writes and reads back.
    DeltaChunk c;
    c.set(5, 100);
    ASSERT_TRUE(WriteRegion(dir + "/good.rgn", { { TerrainDeltas::KeyOf(1, 2, 3), &c } }));
    TerrainDeltasBuilder builderGood(TerrainDeltas{});
    EXPECT_TRUE(ReadRegion(dir + "/good.rgn", builderGood));

    // A bad file: header claims density bytes > 0x7FFFFFFF (truncated density section).
    {
        FILE* f = fopen((dir + "/bad.rgn").c_str(), "wb");
        ASSERT_TRUE(f);
        fwrite("RGN5", 1, 4, f);
        const int32_t one = 1;
        fwrite(&one, 4, 1, f);
        const int32_t hdr[] = { 0, 0, 0, 0x7FFFFFFF, 0 };
        fwrite(hdr, 4, 5, f);
        fclose(f);
    }
    TerrainDeltasBuilder builderBad(TerrainDeltas{});
    EXPECT_FALSE(ReadRegion(dir + "/bad.rgn", builderBad));

    // A bad file: header claims material bytes > 0x7FFFFFFF (truncated material section).
    {
        FILE* f = fopen((dir + "/bad.rgn").c_str(), "wb");
        ASSERT_TRUE(f);
        fwrite("RGN5", 1, 4, f);
        const int32_t one = 1;
        fwrite(&one, 4, 1, f);
        const int32_t hdr[] = { 0, 0, 0, 2, 0x7FFFFFFF };
        fwrite(hdr, 4, 5, f);
        const int16_t zeros[1] = { 0 };
        fwrite(zeros, 2, 1, f);
        fclose(f);
    }
    TerrainDeltasBuilder builderBad2(TerrainDeltas{});
    EXPECT_FALSE(ReadRegion(dir + "/bad.rgn", builderBad2));
}

// (#3552) A chunk header with coordinates past any body is refused, from a file and from the wire.
TEST(RegionFile, AChunkFarOutOfRangeIsRefused) {
    const std::string path = UnitTest::ScratchDir() + "/far.rgn";
    DeltaChunk c;
    c.set(5, 100);
    const int32_t bad[] = { 2147483647, -2147483647 - 1, (1 << 19) + 1, -(1 << 19) - 1 };
    for (int axis = 0; axis < 3; ++axis)
        for (const int32_t v : bad) {
            ASSERT_TRUE(WriteRegion(path, { { TerrainDeltas::KeyOf(1, 2, 3), &c } }));
            FILE* f = fopen(path.c_str(), "rb+");
            ASSERT_TRUE(f);
            fseek(f, 8 + 4 * axis, SEEK_SET); // past "RGN5" and the chunk count
            fwrite(&v, 4, 1, f);
            fclose(f);
            TerrainDeltasBuilder b(TerrainDeltas{});
            EXPECT_FALSE(ReadRegion(path, b)) << "axis " << axis << " value " << v;
            EXPECT_TRUE(b.state().chunks.empty()) << "axis " << axis << " value " << v;
        }
    // The limit itself still loads.
    ASSERT_TRUE(WriteRegion(path, { { TerrainDeltas::KeyOf(1 << 19, -(1 << 19), 0), &c } }));
    TerrainDeltasBuilder b(TerrainDeltas{});
    EXPECT_TRUE(ReadRegion(path, b));
    EXPECT_EQ(b.state().chunks.count(TerrainDeltas::KeyOf(1 << 19, -(1 << 19), 0)), 1u);

    const TerrainDeltas::Key farKey = TerrainDeltas::KeyOf((1 << 19) + 16, 0, 0);
    TerrainDeltas d;
    d.chunks[farKey] = std::make_shared<DeltaChunk>(c);
    const TerrainDeltas::Key region = TerrainDeltas::RegionOf(farKey);
    const std::vector<uint8_t> bytes = Region_Encode(d, region);
    auto body = MakeBody({ 0, 0, 0 }, { 0, 0, 0 });
    EXPECT_FALSE(Region_Install(*body, region, bytes.data(), bytes.size()));
    EXPECT_TRUE(body->edits->chunks.empty());
}

// (#3564) The grass-blocker counters: the getter exists and the reader's zeroing leaves them at zero.
TEST(GrassBlockers, StatsGetterExistsAndCountersResetToZero) {
    GrassBlockerStats& s = GrassBlocker_Stats();
    s.grassBlockerRebuilds = 0; s.grassBlockerCells = 0; s.grassBlockerRemeshes = 0; // the reader zeroes them
    EXPECT_EQ(0L, s.grassBlockerRebuilds);
    EXPECT_EQ(0L, s.grassBlockerCells);
    EXPECT_EQ(0L, s.grassBlockerRemeshes);
}

// (#4895) The edit remesh's cached unedited block: a hit builds the very same mesh as the uncached path, a new edit shows
// through it (the block holds no edits), a different field never hits, and the cache stays bounded.
namespace {
bool SameFloats(const std::vector<float>& a, const std::vector<float>& b) { return a.size() == b.size() && (a.empty() || !std::memcmp(a.data(), b.data(), a.size() * sizeof(float))); }
bool SameMesh(const ChunkMeshData& a, const ChunkMeshData& b) {
    return SameFloats(a.positions, b.positions) && SameFloats(a.normals, b.normals) && SameFloats(a.occlusion, b.occlusion) &&
           SameFloats(a.tangents, b.tangents) && a.indices == b.indices && a.colors == b.colors && a.matIds == b.matIds;
}
// Every edit-lattice sample of the node's box set to v.
std::shared_ptr<TerrainDeltas> FillDeltas(const NodeKey& key, int16_t v) {
    auto d = std::make_shared<TerrainDeltas>();
    std::map<TerrainDeltas::Key, std::shared_ptr<DeltaChunk>> mine;
    const Vector3 o = key.origin();
    const int ox = (int)lroundf(o.x / kVoxelSize), oy = (int)lroundf(o.y / kVoxelSize), oz = (int)lroundf(o.z / kVoxelSize);
    const int n = CHUNK_SIZE << key.level;
    auto fdiv = [](int a) { return a >= 0 ? a / kDeltaChunk : -((-a + kDeltaChunk - 1) / kDeltaChunk); };
    for (int z = -2; z < n + 3; ++z)
        for (int y = -2; y < n + 3; ++y)
            for (int x = -2; x < n + 3; ++x) {
                const int wx = ox + x, wy = oy + y, wz = oz + z, cx = fdiv(wx), cy = fdiv(wy), cz = fdiv(wz);
                auto& c = mine[TerrainDeltas::KeyOf(cx, cy, cz)];
                if (!c) c = std::make_shared<DeltaChunk>();
                c->set(((wz - cz * kDeltaChunk) * kDeltaChunk + (wy - cy * kDeltaChunk)) * kDeltaChunk + (wx - cx * kDeltaChunk), v);
            }
    for (auto& kv : mine) d->chunks[kv.first] = kv.second;
    return d;
}
}

TEST(BaseBlockCache, HitBuildsTheSameMeshAsTheUncachedPathAndAnEditShowsThrough) {
    const float R = 32000.0f;
    auto field = std::make_shared<PlanetField>(42u, R, false);
    const float size = kVoxelSize * (float)CHUNK_SIZE;
    NodeKey key{ 0, 0, 0, 0 };
    ChunkBlock b;
    PlanetField::BlockGrid grid;
    std::vector<float> base;
    ChunkMeshData plain;
    TerrainDeltas none;
    bool found = false;
    for (int y = (int)((R - 300.0f) / size); y <= (int)((R + 300.0f) / size) && !found; ++y) { // a node the surface crosses
        key = { 0, 0, y, 0 };
        b = ChunkBlockOf(key);
        grid = {};
        ASSERT_TRUE(field->prepareBlock(b.origin, b.stride, b.E, b.footprint, grid));
        base.assign((size_t)b.E * b.E * b.E, 0.0f);
        field->sampleBlock(b.origin, b.stride, b.E, b.footprint, grid, base.data());
        plain = ChunkMeshData{};
        plain.key = key;
        BuildChunkMeshFromBase(*field, none, plain, base.data(), 0.0f, &grid);
        found = !plain.indices.empty();
    }
    ASSERT_TRUE(found);

    BaseBlockCache cache;
    const std::shared_ptr<const DensityField> owner = field;
    EXPECT_FALSE(cache.find(owner, key).base) << "nothing cached yet";
    cache.put(owner, key, base.data(), base.size(), std::make_shared<const PlanetField::BlockGrid>(grid));
    const BaseBlockCache::Hit hit = cache.find(owner, key);
    ASSERT_TRUE(hit.base);
    EXPECT_EQ(1, cache.hits.load());
    EXPECT_EQ(1, cache.misses.load()) << "one miss (the first look), one hit";
    ASSERT_TRUE(SameFloats(*hit.base, base)) << "the cached block is bit-identical";

    for (int16_t v : { (int16_t)-30000, (int16_t)30000 }) { // an edit, then another: the base is unchanged, the mesh follows the deltas
        const auto deltas = FillDeltas(key, v);
        ChunkMeshData uncached, cached;
        uncached.key = cached.key = key;
        BuildChunkMeshFromBase(*field, *deltas, uncached, base.data(), 0.0f, &grid);
        BuildChunkMeshFromBase(*field, *deltas, cached, hit.base->data(), 0.0f, hit.grid.get(), hit.grid);
        EXPECT_TRUE(SameMesh(uncached, cached)) << "cached == uncached, bit for bit, after the edit " << v;
        EXPECT_FALSE(SameMesh(uncached, plain)) << "the edit changed the mesh (no stale unedited mesh)";
    }

    const std::shared_ptr<const DensityField> other = std::make_shared<PlanetField>(42u, R, false); // a new world's field
    EXPECT_FALSE(cache.find(other, key).base) << "a different field never hits";
    EXPECT_FALSE(cache.find(owner, NodeKey{ 0, 0, key.y + 1, 0 }).base) << "a different node never hits";
}

TEST(BaseBlockCache, StaysBoundedAndEvictsTheLeastRecentlyUsed) {
    BaseBlockCache cache;
    const std::shared_ptr<const DensityField> field = std::make_shared<PlanetField>(42u, 32000.0f, false);
    const float block[4] = { 1.0f, 2.0f, 3.0f, 4.0f };
    cache.put(field, NodeKey{ 0, 0, 0, 0 }, block, 4, nullptr);
    for (int i = 1; i < (int)BaseBlockCache::kMax; ++i) cache.put(field, NodeKey{ 0, i, 0, 0 }, block, 4, nullptr);
    EXPECT_EQ(BaseBlockCache::kMax, cache.size());
    ASSERT_TRUE(cache.find(field, NodeKey{ 0, 0, 0, 0 }).base) << "touched: now the most recent";
    cache.put(field, NodeKey{ 0, 1000, 0, 0 }, block, 4, nullptr);
    EXPECT_EQ(BaseBlockCache::kMax, cache.size()) << "bounded";
    EXPECT_FALSE(cache.find(field, NodeKey{ 0, 1, 0, 0 }).base) << "the least recently used went";
    EXPECT_TRUE(cache.find(field, NodeKey{ 0, 0, 0, 0 }).base);
    cache.clear();
    EXPECT_EQ(0u, cache.size());
}

static int kPopSeen = -1;
static const std::vector<Chunk*>* kPopHook(const std::vector<Chunk*>& prev, const RenderContext&) { kPopSeen = (int)prev.size(); return &prev; }
TEST(LodPopHook, DefaultOffAndSettable) {
    ASSERT_EQ(gScenarioDrawTerrain, nullptr); // off by default: drawing unchanged
    const std::vector<Chunk*> empty;
    RenderContext ctx{};
    gScenarioDrawTerrain = kPopHook;
    EXPECT_EQ(gScenarioDrawTerrain(empty, ctx), &empty);
    EXPECT_EQ(kPopSeen, 0);
    gScenarioDrawTerrain = nullptr;
}

TEST(World, LunaFieldCarriesItsWorldFileResources) { // (#1276) the production path: worlds/luna.txt -> field -> anorthite pockets
    const auto wp = WorldProfile_For("luna", BodyKind::Moon);
    ASSERT_TRUE(wp) << "resources/data/worlds/luna.txt unread from the repo root";
    PlanetField::tIgnoreBake = true;
    PlanetField f(7u, wp->radius, wp->airless); // built the way generateWorld builds a body's field
    f.setBodyResources(wp->resources);          // the copy generateWorld now does
    int anor = -1;
    for (int i = 0; i < PlanetField::OreKindCount(); ++i) if (std::string(PlanetField::OreKindName(i)) == "anorthite") anor = i;
    ASSERT_GE(anor, 0) << "ores.txt has no anorthite row";
    int hits = 0, wrong = 0;
    for (int i = 0; i < 10000; ++i) {
        const float y = 1.0f - 2.0f * (i + 0.5f) / 10000.0f, rr = sqrtf(std::max(0.0f, 1.0f - y * y)), a = 2.39996323f * i;
        const Vector3 dir = { rr * cosf(a), y, rr * sinf(a) };
        const int k = f.oreKind(Vector3Scale(dir, f.radius + f.elevation(dir) - 10.0f), 10.0f);
        if (k == anor) ++hits; else if (k >= 0) ++wrong;
    }
    EXPECT_GT(hits, 0) << "no anorthite pocket in 10000 samples 10 m under Luna's surface";
    EXPECT_EQ(wrong, 0) << "the moon placed an ore worlds/luna.txt does not list";
    PlanetField::tIgnoreBake = false;
}

// (#939) TreeUpdateDue: skips while still, runs on move, force or tenth frame.
TEST(TreesUpdateGate, SkipsWhileStillRunsOnMoveForceOrTenthFrame) {
    // First frame always runs.
    EXPECT_TRUE(TreeUpdateDue({1,2,3}, {1,2,3}, 0, false));

    // Frames 1..9 with camera still: skip.
    for (uint64_t f = 1; f <= 9; ++f)
        EXPECT_FALSE(TreeUpdateDue({1,2,3}, {1,2,3}, f, false));

    // Camera moved 0.5 m: runs.
    EXPECT_TRUE(TreeUpdateDue({1.5f, 2, 3}, {1, 2, 3}, 3, false));

    // Camera moved 0.1 m: skips.
    EXPECT_FALSE(TreeUpdateDue({1.1f, 2, 3}, {1, 2, 3}, 3, false));

    // Forced (edit/load): runs.
    EXPECT_TRUE(TreeUpdateDue({1,2,3}, {1,2,3}, 3, true));

    // Frame 10 safety net: runs even if still.
    EXPECT_TRUE(TreeUpdateDue({1,2,3}, {1,2,3}, 10, false));

    // The stateful gate over a still camera: runs on call 1, skips calls 2..10, runs on call 11 (every 10th frame).
    TreeGateState g;
    const Vector3 c{ 1, 2, 3 };
    EXPECT_TRUE(TreeGateStep(g, c, false));
    for (int i = 0; i < 9; ++i) EXPECT_FALSE(TreeGateStep(g, c, false)) << "call " << i + 2;
    EXPECT_TRUE(TreeGateStep(g, c, false));
    EXPECT_FALSE(TreeGateStep(g, c, false));
    EXPECT_TRUE(TreeGateStep(g, Vector3{ 5, 2, 3 }, false)); // a move runs at once
    EXPECT_FALSE(TreeGateStep(g, Vector3{ 5, 2, 3 }, false));
    EXPECT_TRUE(TreeGateStep(g, Vector3{ 5, 2, 3 }, true));  // a forced run
}

// (#1279 part 3) A captured rock on a circular orbit stays on it under fixed-step ballistic motion.
TEST(BeltCapture, CapturedRockMovesBallistically) {
    auto parent = MakeBody(DVec3(0, 0, 0), { 0, 0, 0 });
    parent->surfaceGravity = 9.8f; parent->gravityRadius = 60000.0f;
    auto rock = MakeBody(DVec3(200000.0, 0.0, 0.0), { 0, 0, 0 }, 100.0f);
    rock->orbitParent = parent.get(); rock->orbitParentId = parent->id; rock->orbitRadius = 200000.0;
    rock->linearVelocity = { 0.0f, 0.0f, (float)std::sqrt(CaptureMu(*parent) / 200000.0) }; // prograde circular
    rock->captured = true;
    for (int i = 0; i < 2000; ++i) CaptureStep(*rock, kCaptureStep); // 100 s: ~42 km along the orbit
    EXPECT_GT((rock->worldPos - DVec3(200000.0, 0.0, 0.0)).length(), 1000.0);       // it moved
    EXPECT_NEAR((rock->worldPos - parent->worldPos).length(), 200000.0, 200.0);     // stayed circular
}

// (#1279 part 3) Anchoring sets the circular orbit speed at the current radius, perpendicular to
// the radius vector; the anchored rock then holds that radius under CaptureStep.
TEST(BeltCapture, AnchoredRockHoldsCircularOrbit) {
    auto parent = MakeBody(DVec3(0, 0, 0), { 0, 0, 0 });
    parent->surfaceGravity = 9.8f; parent->gravityRadius = 60000.0f; // mu = 9.8 * 60000^2
    auto rock = MakeBody(DVec3(200000.0, 0.0, 0.0), { 0, 0, 0 }, 100.0f);
    rock->orbitParent = parent.get(); rock->orbitParentId = parent->id; rock->orbitRadius = 200000.0;
    rock->linearVelocity = { 0.0f, 0.0f, 100.0f }; // too slow for a circular orbit at 200 km
    rock->captured = false;
    EXPECT_FALSE(CaptureAnchor(*rock)); // not captured: refuses
    rock->captured = true;
    EXPECT_TRUE(CaptureAnchor(*rock));
    EXPECT_NEAR(Vector3Length(rock->linearVelocity), std::sqrt(CaptureMu(*parent) / 200000.0), 1e-3);
    EXPECT_FLOAT_EQ(rock->linearVelocity.x, 0.0f); // perpendicular to the +x radius, prograde +z
    EXPECT_FLOAT_EQ(rock->linearVelocity.y, 0.0f);
    for (int i = 0; i < 2000; ++i) CaptureStep(*rock, kCaptureStep);
    EXPECT_NEAR((rock->worldPos - parent->worldPos).length(), 200000.0, 200.0); // radius unchanged
}

// (#6244) A test that loads a world and never streams it in leaves the load open for the tests after it: close it.
void WorldLoadDoneForTest() { generationStart = -1.0; }

TEST(WorldIdleWait, ZeroWhenIdle) {
    const WorldIdleWait w = WorldIdleWaitInfo();
    EXPECT_EQ(w.generationActive, 0);
    EXPECT_EQ(w.foregroundBuilds, 0);
    EXPECT_FALSE(w.foregroundJobsBusy);
    EXPECT_EQ(w.foregroundResults, 0);
    EXPECT_EQ(w.foregroundPendingUploads, 0);
}

// (#5302, fault 1) A bridge node still building is spared by both free sweeps only because it is in
// the body's keep set: with the key in lodKeepSet the node survives a due sweep, without it the
// sweep frees (and cancels) it.
TEST(LodSweep, KeepSetSparesBuildingNode) {
    const NodeKey k{ 3, 1, 2, 3 };
    auto addUnready = [&](Planetoid& p) {
        p.nodes[k] = std::make_unique<Chunk>();
        p.nodes[k]->key = k; p.nodes[k]->ready = false; p.nodes[k]->lastWanted = 999.0;
    };
    { // unsliced sweep
        auto p = MakeBody({ 0, 0, 0 }, { 0, 0, 0 });
        p->lastFreeSweep = -1e9;
        addUnready(*p);
        LodSweep(*p, 1000.0);
        EXPECT_EQ(p->nodes.find(k), p->nodes.end()) << "no keep entry: the sweep frees the unready node";
        auto p2 = MakeBody({ 0, 0, 0 }, { 0, 0, 0 });
        p2->lastFreeSweep = -1e9;
        p2->lodKeepSet.reset(4); p2->lodKeepSet.insert(k);
        addUnready(*p2);
        LodSweep(*p2, 1000.0);
        EXPECT_NE(p2->nodes.find(k), p2->nodes.end()) << "keep entry: the sweep spares the building bridge";
    }
    { // sliced sweep: run frames until the walk and frees finish
        auto p = MakeBody({ 0, 0, 0 }, { 0, 0, 0 });
        p->lastFreeSweep = -1e9;
        addUnready(*p);
        LodSweepSliced(*p, 1000.0); for (int i = 0; i < 24 && p->lodSweepActive; ++i) LodSweepSliced(*p, 1000.0);
        EXPECT_EQ(p->nodes.find(k), p->nodes.end()) << "sliced, no keep entry: the node is freed";
        auto p2 = MakeBody({ 0, 0, 0 }, { 0, 0, 0 });
        p2->lastFreeSweep = -1e9;
        p2->lodKeepSet.reset(4); p2->lodKeepSet.insert(k);
        addUnready(*p2);
        LodSweepSliced(*p2, 1000.0); for (int i = 0; i < 24 && p2->lodSweepActive; ++i) LodSweepSliced(*p2, 1000.0);
        EXPECT_NE(p2->nodes.find(k), p2->nodes.end()) << "sliced, keep entry: the node survives";
        EXPECT_TRUE(p2->lodSweepPasses >= 1) << "the sliced pass completes";
    }
}

// (#5302, fault found in review of 287a568e9) Frame 2 of a split selection must not run the sliced
// sweep before LodPhase2: the sweep would read the previous selection's sets and free an unready node
// only the pending selection wants. Through UpdateLod, not LodSweepSliced alone: the order is the test.
TEST(LodSweep, PendingSelectionSparesUnreadyNode) {
    struct LodSplitOnGuard { LodSplitOnGuard() { gLodSplitTest = 1; } ~LodSplitOnGuard() { gLodSplitTest = -1; } }; // restores on every way out
    LodSplitOnGuard guard;
    auto p = MakeBody({ 0, 0, 0 }, { 0, 0, 0 });
    const NodeKey k{ 3, 1, 2, 3 };
    p->nodes[k] = std::make_unique<Chunk>();
    p->nodes[k]->key = k; p->nodes[k]->ready = false; p->nodes[k]->lastWanted = 999.0;
    p->drawList.push_back(p->nodes[k].get()); // not the one-frame case
    p->requestedVersion[k] = 7;
    p->lodPhase = 1; // frame 1 done, selection pending
    p->lodPendField = p->field.get(); // same field: not the one-frame case
    p->lodSweepActive = true; p->lodSweepBucket = 0; p->lodSweepBucketCount = p->nodes.bucket_count();
    p->lodSweepPending = { k }; p->lodSweepPendingPos = 0; // a cap-hit slice holding the node: the next frame resumes at it
    p->lastFreeSweep = -1e9;
    UpdateLod(*p, Vector3{ 0, 0, 0 });
    EXPECT_EQ(p->lodPhase, 2) << "frame 2 ran LodPhase2 (split path, not one-frame)";
    EXPECT_NE(p->nodes.find(k), p->nodes.end()) << "pending selection's unready node must survive frame 2";
    EXPECT_EQ(p->requestedVersion[k], 7u) << "its request must survive too";
}

TEST(LoadNear, NearReadyWithinCountsOnlyBoxCentresInRadius) {
    auto p = MakeBody({ 0, 0, 0 }, { 0, 0, 0 });
    const NodeKey nearKey{ 0, 0, 0, 0 };
    const NodeKey farKey{ 0, 10000, 0, 0 };
    p->nodes[nearKey] = std::make_unique<Chunk>();
    p->nodes[nearKey]->key = nearKey; p->nodes[nearKey]->ready = true;
    p->nodes[farKey] = std::make_unique<Chunk>();
    p->nodes[farKey]->key = farKey; p->nodes[farKey]->ready = false;
    const Vector3 camLocal = Vector3Add(nearKey.origin(), Vector3Scale(Vector3{ 1.0f, 1.0f, 1.0f }, nearKey.size() * 0.5f));
    int ready = -1, total = -1;
    EXPECT_TRUE(World_NearReadyWithin(*p, camLocal, 2000.0f, ready, total));
    EXPECT_EQ(ready, 1); EXPECT_EQ(total, 1);
    p->nodes[nearKey]->ready = false;
    EXPECT_FALSE(World_NearReadyWithin(*p, camLocal, 2000.0f, ready, total));
    EXPECT_EQ(ready, 0); EXPECT_EQ(total, 1);
    p->nodes.clear();
    EXPECT_FALSE(World_NearReadyWithin(*p, camLocal, 2000.0f, ready, total));
    EXPECT_EQ(ready, 0); EXPECT_EQ(total, 0);
}

TEST(LoadNear, PredicateNeedsFreshZeroUncoveredAndAllNearReady) {
    EXPECT_FALSE(LoadNearReady(1, 1, 0, false));
    EXPECT_FALSE(LoadNearReady(1, 1, 1, true));
    EXPECT_FALSE(LoadNearReady(0, 1, 0, true));
    EXPECT_FALSE(LoadNearReady(0, 0, 0, true));
    EXPECT_TRUE(LoadNearReady(3, 3, 0, true));
}
#endif
