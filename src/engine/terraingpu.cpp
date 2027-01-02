#include "terraingpu.h"
#include "gpumem.h"
#include "glcaps.h"
#include "gputimer.h"
#include "gpucompute.h"
#include "utils/logger.h"

#include "external/glad.h"
#include <rlgl.h>
#include <raylib.h>
#include <algorithm>
#include <cstdlib>
#include <cstddef>
#include <cstring>
#include <deque>
#include <map>
#include <atomic>
#include <cfloat>
#include <memory>
#include <mutex>

namespace {
    struct BlockGpu { float o[4], n[4], t1[4], t2[4], s[4]; int a[4], b[4], c[4]; }; // terrain_density.comp Block (c: #615 cave segments)
    // std430 block Blocks (resources/compute/terrain_density.comp): struct Block { vec4 o, n, t1, t2, s; ivec4 a, b, c; }, eight 16-byte rows.
    static_assert(sizeof(BlockGpu) == 128 && offsetof(BlockGpu, o) == 0 && offsetof(BlockGpu, n) == 16 && offsetof(BlockGpu, t1) == 32 && offsetof(BlockGpu, t2) == 48 && offsetof(BlockGpu, s) == 64 && offsetof(BlockGpu, a) == 80 && offsetof(BlockGpu, b) == 96 && offsetof(BlockGpu, c) == 112, "std430 Block: terrain_density.comp");

    constexpr int kMaxBlocks = 32;          // per batch
    constexpr double kEditFastMs = 8.0;     // (#6170) GPU ms an exempt player edit batch may take at the measured cost
    constexpr int kSlots = 2;               // batches in flight
    constexpr int kMaxBackgroundBlocks = 8; // per batch of background blocks while throttled (#296)
    constexpr int kMaxSkipped = 256;        // other bodies' blocks a batch looks past before it is sent as it is (#387)
    float gBackgroundFrom = 3.0e38f;
    bool gBackgroundThrottle = false;

    // Readback (#267): the samples are copied on the GPU into a persistently mapped buffer, and the workers read them
    // there; the main thread no longer copies a multi-MB batch out with glGetBufferSubData (~0.7 ms a frame while
    // streaming). A ring of them, each busy until the last worker drops its slice.
    struct Readback { GLuint buf = 0; float* ptr = nullptr; size_t cap = 0; std::atomic<bool> busy{ false }; };
    constexpr int kRing = 6;
    Readback ring[kRing];
    bool ringOk = false;

    // A free ring buffer of at least `bytes` (re-created bigger if needed), marked busy; -1 if none is free.
    int AcquireRing(size_t bytes) {
        for (int i = 0; i < kRing; ++i) {
            Readback& r = ring[i];
            if (r.busy.load()) continue;
            if (r.cap < bytes) {
                if (r.buf) glDeleteBuffers(1, &r.buf);
                size_t cap = 1u << 20;
                while (cap < bytes) cap <<= 1;
                glGenBuffers(1, &r.buf);
                glBindBuffer(GL_COPY_WRITE_BUFFER, r.buf);
                const GLbitfield flags = GL_MAP_READ_BIT | GL_MAP_PERSISTENT_BIT | GL_MAP_COHERENT_BIT;
                GpuMemTag gm48_("gpu readback"); // VRAM accounting (#302)
                glBufferStorage(GL_COPY_WRITE_BUFFER, (GLsizeiptr)cap, nullptr, flags | GL_CLIENT_STORAGE_BIT);
                r.ptr = (float*)glMapBufferRange(GL_COPY_WRITE_BUFFER, 0, (GLsizeiptr)cap, flags);
                glBindBuffer(GL_COPY_WRITE_BUFFER, 0);
                if (!r.ptr) { glDeleteBuffers(1, &r.buf); r.buf = 0; r.cap = 0; ringOk = false; LOG_WARN("TerrainGpu", "persistent map failed: readback by copy\n"); return -1; }
                r.cap = cap;
            }
            r.busy.store(true);
            return i;
        }
        return -1;
    }

    struct Slot {
        ComputeBuffer grid, islands, out, blocks, caves;
        int rb = -1;                        // the ring buffer this batch is copied into (-1: read back by copy)
        GLsync fence = nullptr;
        std::vector<GpuBlockJob> jobs;
        std::vector<size_t> outOffset;      // per job (samples)
        size_t outCount = 0;
        double t0 = 0.0;
        GLuint query[2] = { 0, 0 };         // (#1924) GPU timestamps before the uploads and after the readback copy
        bool timed = false;
        bool editBatch = false; // (#6170 edit-fast) this slot holds an edit batch: at most one in flight at a time
        std::vector<BlockGpu> pBlocks;      // (#4899) Dispatch's packing scratch: cleared and refilled per batch, capacity kept
        std::vector<float> pGrid, pIsl, pCav;
    };

    // (#5605) Superseded jobs are cheap to take out of the queue and dear to free (grid, island and cave vectors, two
    // closures: ~7 us each, 110k of them in one pump = an 800 ms frame). So the pump moves them aside (node handles, no
    // free) under the lock and frees a few a frame outside it.
    using JobQueue = std::map<std::pair<float, uint64_t>, GpuBlockJob>;
    using DeadJobs = std::vector<JobQueue::node_type>;
    constexpr int kStaleFreePerPump = 2048;   // freed a frame: far above the request rate, so the dead don't pile up
    constexpr int kStaleTakePerPump = 16384;  // moved aside by the batch walks a frame: a long stale front clears in a few frames
    constexpr int kSweepPerPump = 4096;       // entries the sweep looks at a frame (stale ones behind the live front)
    constexpr size_t kSweepAbove = 2048;      // shorter queues are left to the batch walk
    const std::pair<float, uint64_t> kSweepStart{ -FLT_MAX, 0 };

    bool Stale(const GpuBlockJob& j) { return j.wanted && !j.wanted(); }

    JobQueue::iterator Retire(JobQueue& q, JobQueue::iterator it, DeadJobs& dead) {
        const auto next = std::next(it);
        dead.push_back(q.extract(it));
        return next;
    }

    // Looks at up to `visits` entries from the saved key on (wrapping) and retires the stale ones; saves where it stopped.
    void SweepStale(JobQueue& q, std::pair<float, uint64_t>& from, int visits, DeadJobs& dead) {
        auto it = q.lower_bound(from);
        for (int n = std::min(visits, (int)q.size()); n > 0 && !q.empty(); --n) {
            if (it == q.end()) it = q.begin();
            it = Stale(it->second) ? Retire(q, it, dead) : std::next(it);
        }
        from = it == q.end() ? kSweepStart : it->first;
    }

    // (#6170) Blocks an exempt player edit batch may take at the measured per-block GPU cost: the kEditFastMs
    // allowance, clamped to 1..kMaxBlocks; untimed (msPerBlock <= 0) takes the full kMaxBlocks.
    int EditFastBlockCap(double msPerBlock) {
        if (msPerBlock <= 0.0) return kMaxBlocks;
        return std::clamp((int)(kEditFastMs / msPerBlock), 1, kMaxBlocks);
    }

    // (#6170) A batch of one player edit (edit-fast only) may skip the launch limit / frame budget, once per pump.
    bool PlayerEditBatchExempt(const std::vector<GpuBlockJob>& jobs, uint64_t alreadyLaunchedId, bool editFast) {
        if (!editFast || jobs.empty()) return false;
        const uint64_t id = jobs.front().editBatchId;
        if (id == 0 || alreadyLaunchedId != 0) return false; // once per pump, whatever the second batch's id
        for (const auto& j : jobs) if (!j.playerEdit || j.editBatchId != id) return false;
        return true;
    }

    // One batch off the queue into `jobs`: live blocks of one field, in priority order. `staleLeft`: stale entries the
    // walk may still retire this pump; at 0 it stops, and the next pump finds the front that much shorter.
    void TakeBatch(JobQueue& q, std::vector<GpuBlockJob>& jobs, int maxBlocks, bool hold, bool& backgroundSent, int& staleLeft, DeadJobs& dead, bool editsOnly = false, uint64_t playerBatchId = 0) {
        const PlanetField* f = nullptr;
        int background = 0, skipped = 0;
        for (auto it = q.begin(); it != q.end() && (int)jobs.size() < maxBlocks;) {
            GpuBlockJob& j = it->second;
            if (hold && j.priority >= 0.0f) break; // #387 back-pressure: only edits while the uploads catch up
            if (Stale(j)) {
                if (staleLeft <= 0) break;
                --staleLeft;
                it = Retire(q, it, dead);
                continue;
            }
            if (playerBatchId > 0 && !(j.playerEdit && j.editBatchId == playerBatchId)) { // (#6170) this batch takes only its player edit's jobs
                if (++skipped > kMaxSkipped) break;
                ++it;
                continue;
            }
            if (editsOnly && j.priority >= 0.0f) break;
            if (gBackgroundThrottle && j.priority >= gBackgroundFrom) { // the rest of the queue is background too
                if (backgroundSent || background >= kMaxBackgroundBlocks) break;
                ++background;
            }
            if (f && j.field != f) { // another body's block: the next batch takes it (#387: don't walk the whole queue)
                if (++skipped > kMaxSkipped) break;
                ++it;
                continue;
            }
            f = j.field;
            jobs.push_back(std::move(j));
            it = q.erase(it);
        }
        if (background > 0) backgroundSent = true;
    }

    void FreeDead(DeadJobs& dead, int most) {
        for (; most > 0 && !dead.empty(); --most) dead.pop_back();
    }

    struct State {
        bool tried = false, ok = false;
        ComputeProgram prog;
        Slot slots[kSlots];
        std::mutex m;
        // In priority order (lower first, FIFO among equals by submission number). A map, not a deque (#387): view blocks
        // inserted ahead of the preload ring's long background tail, and blocks taken out of the middle, moved every job
        // behind them (O(n) under the lock the main thread's pump waits on), which grew with the queue until 3 FPS.
        JobQueue queue;
        DeadJobs dead;                                        // (#5605) retired, not yet freed; main thread only
        std::pair<float, uint64_t> sweepFrom = kSweepStart;   // (#5605) where the next sweep starts
        uint64_t nextSeq = 0;
        const PlanetField* field = nullptr;   // whose uniforms are set
        // Fields checked against the CPU (their first batch). A set, not one pointer: with the planet and its moon both
        // streaming, batches alternate between them and a single pointer re-ran the CPU check (a whole block sampled on
        // the main thread) on every batch (#387).
        std::vector<const PlanetField*> verified;
        bool disabled = false;                 // a GPU / CPU mismatch turned the GPU path off
        long long blocks = 0, batches = 0;
        double latencyMs = 0.0;
        // (#1924) GPU cost per block: a running average for the frame budget (0 until a batch was timed), and totals.
        double msPerBlock = 0.0, timedMs = 0.0;
        long long timedBlocks = 0;
    } S;

    void Ensure(ComputeBuffer& b, size_t bytes) {
        if (b.id && b.bytes >= bytes) return;
        size_t cap = std::max<size_t>(b.bytes, 4096);
        while (cap < bytes) cap *= 2;
        GpuMemTag gm_("terrain gpu"); // VRAM accounting (#302, #1603: the density dispatch slots)
        b.create((unsigned)cap, nullptr, true);
    }

    bool Init() {
        if (S.tried) return S.ok;
        S.tried = true;
        const char* env = getenv("RAYLIBGAME_GPU_TERRAIN");
        if (env && env[0] == '0') { LOG_INFO("TerrainGpu", "off (RAYLIBGAME_GPU_TERRAIN=0)\n"); return false; }
        if (!Compute_Available() || !glad_glFenceSync || !S.prog.load("resources/compute/terrain_density.comp")) {
            LOG_WARN("TerrainGpu", "unavailable: density blocks on the CPU\n");
            return false;
        }
        S.ok = true;
        // RAYLIBGAME_GPU_READBACK_COPY=1: the old copy readback (A/B).
        const char* rbEnv = getenv("RAYLIBGAME_GPU_READBACK_COPY");
        ringOk = GL_Caps().bufferStorage && glad_glCopyBufferSubData && !(rbEnv && rbEnv[0] == '1');
        LOG_INFO("TerrainGpu", "readback: %s\n", ringOk ? "persistent mapped ring" : "copy");
        LOG_INFO("TerrainGpu", "density blocks on the GPU\n");
        return true;
    }

    void SetField(const PlanetField& pf) {
        S.prog.use();
        // Uploaded on every dispatch (22 vec4s): a cache keyed on the field pointer went stale when a reloaded
        // world's new field landed at the old one's address (PR #179 review).
        std::vector<float> params;
        pf.gpuNoiseParams(params);
        rlSetUniform(S.prog.uniform("noiseParams"), params.data(), RL_SHADER_UNIFORM_VEC4, (int)params.size() / 4);
        S.prog.setFloat("planetRadius", pf.radius);
        S.prog.setInt("planetMoon", pf.isMoon() ? 1 : 0);
        { const float gp[4] = { pf.gen.ocean, pf.gen.mountains, pf.gen.roughness, 1.0f / std::max(pf.gen.biomeSize, 0.1f) }; rlSetUniform(S.prog.uniform("genParams"), gp, RL_SHADER_UNIFORM_VEC4, 1); } // #504 (as land(), climateAt())
        S.prog.setFloat("mantleRadius", pf.mantleRadiusValue());
        S.prog.setFloat("outerR", pf.radius + pf.maxElevationValue());
        S.prog.setFloat("innerR", pf.radius + pf.minElevationValue());
        S.field = &pf;
    }

    void FinishOnCpu(Slot& sl); // defined below, with the fence helpers (#3040)

    // Uploads the slot's jobs (all of one field) and dispatches them; sets the fence.
    void Dispatch(Slot& sl, bool readback = false) { // readback: into the mapped ring when it can (the streaming pump)
        // (#1924) Streaming batches are timed for the frame budget: timestamps, not a GL_TIME_ELAPSED query (GpuTimer's
        // segments are those, and they don't nest).
        sl.timed = readback && glad_glQueryCounter && glad_glGetQueryObjectui64v;
        if (sl.timed) {
            if (!sl.query[0]) glGenQueries(2, sl.query);
            glQueryCounter(sl.query[0], GL_TIMESTAMP);
        }
        const PlanetField& pf = *sl.jobs.front().field;
        SetField(pf);
        std::vector<BlockGpu>& blocks = sl.pBlocks;
        std::vector<float>& grid = sl.pGrid; std::vector<float>& isl = sl.pIsl; std::vector<float>& cav = sl.pCav;
        blocks.clear(); grid.clear(); isl.clear(); cav.clear();
        { // (#4899) reserve once for the whole batch: no growth reallocations (and their copies) while packing
            size_t nn = 0, ni = 0, nc = 0;
            for (const GpuBlockJob& j : sl.jobs) { nn += j.grid.h.size(); ni += j.islands.size(); nc += j.caveSegs.size(); }
            blocks.reserve(sl.jobs.size()); grid.reserve(nn * 8); isl.reserve(std::max<size_t>(ni, 12)); cav.reserve(std::max<size_t>(nc, 24));
        }
        sl.outOffset.clear();
        size_t out = 0;
        int maxN = 0;
        for (const GpuBlockJob& j : sl.jobs) {
            const PlanetField::BlockGrid& g = j.grid;
            BlockGpu b{};
            b.o[0] = j.block.origin.x; b.o[1] = j.block.origin.y; b.o[2] = j.block.origin.z; b.o[3] = j.block.stride;
            b.n[0] = g.n.x; b.n[1] = g.n.y; b.n[2] = g.n.z; b.n[3] = j.block.footprint;
            b.t1[0] = g.t1.x; b.t1[1] = g.t1.y; b.t1[2] = g.t1.z; b.t1[3] = g.i0;
            b.t2[0] = g.t2.x; b.t2[1] = g.t2.y; b.t2[2] = g.t2.z; b.t2[3] = g.j0;
            b.s[0] = g.su; b.s[1] = g.sv;
            b.a[0] = j.block.E; b.a[1] = g.nu; b.a[2] = g.nv; b.a[3] = (int)(grid.size() / 8); // nodes (two vec4 each)
            b.b[0] = (int)(isl.size() / 12); b.b[1] = (int)(j.islands.size() / 12); b.b[2] = (int)out;
            b.c[0] = (int)(cav.size() / 24); b.c[1] = (int)(j.caveSegs.size() / 24); b.c[2] = PlanetField::CavesGraph() ? 1 : 0; { static const int walls = getenv("RAYLIBGAME_CAVE_WALLS") && getenv("RAYLIBGAME_CAVE_WALLS")[0] == '0' ? 0 : 1; b.c[3] = walls; } // (#1022) 1: the larger outcrops, 0: the v22 walls // (#615 step 2)
            blocks.push_back(b);
            for (size_t k = 0; k < g.h.size(); ++k) { // per node: elevation, 3D mask, f, - | -, -, -, - (the cliff lip went with the terraces, #543; the layout stays)
                const PlanetField::Column3D& c = g.cols[k];
                const float v[8] = { g.h[k], c.mask, c.f, c.wet, c.river, 0.0f, 0.0f, 0.0f }; // (#971) w: wet lowland; (#1438) second x: river channel
                grid.insert(grid.end(), v, v + 8);
            }
            isl.insert(isl.end(), j.islands.begin(), j.islands.end());
            cav.insert(cav.end(), j.caveSegs.begin(), j.caveSegs.end());
            sl.outOffset.push_back(out);
            const int n = j.block.E * j.block.E * j.block.E;
            out += (size_t)n;
            maxN = std::max(maxN, n);
        }
        if (isl.empty()) isl.assign(12, 0.0f);
        if (cav.empty()) cav.assign(24, 0.0f);
        sl.outCount = out;
        Ensure(sl.grid, grid.size() * 4);
        Ensure(sl.islands, isl.size() * 4);
        Ensure(sl.caves, cav.size() * 4);
        Ensure(sl.out, out * 4);
        Ensure(sl.blocks, blocks.size() * sizeof(BlockGpu));
        sl.grid.upload(grid.data(), (unsigned)(grid.size() * 4));
        sl.islands.upload(isl.data(), (unsigned)(isl.size() * 4));
        sl.caves.upload(cav.data(), (unsigned)(cav.size() * 4));
        sl.blocks.upload(blocks.data(), (unsigned)(blocks.size() * sizeof(BlockGpu)));
        sl.grid.bind(0); sl.islands.bind(1); sl.out.bind(2); sl.blocks.bind(3); sl.caves.bind(4);
        S.prog.use();
        rlComputeShaderDispatch((unsigned)((maxN + 63) / 64), (unsigned)blocks.size(), 1);
        glMemoryBarrier(GL_BUFFER_UPDATE_BARRIER_BIT);
        sl.rb = readback && ringOk ? AcquireRing(out * 4) : -1;
        if (sl.rb >= 0) { // the samples into the mapped ring buffer, on the GPU
            glBindBuffer(GL_COPY_READ_BUFFER, sl.out.id);
            glBindBuffer(GL_COPY_WRITE_BUFFER, ring[sl.rb].buf);
            glCopyBufferSubData(GL_COPY_READ_BUFFER, GL_COPY_WRITE_BUFFER, 0, 0, (GLsizeiptr)(out * 4));
            glBindBuffer(GL_COPY_READ_BUFFER, 0);
            glBindBuffer(GL_COPY_WRITE_BUFFER, 0);
            // (coherent mapping: the fence wait makes the copy visible; no client-mapped barrier needed)
        }
        if (sl.timed) glQueryCounter(sl.query[1], GL_TIMESTAMP);
        sl.fence = glFenceSync(GL_SYNC_GPU_COMMANDS_COMPLETE, 0);
        glFlush();
        if (!sl.fence) { FinishOnCpu(sl); return; } // (#3040) glFenceSync failed (OOM / context lost)
        sl.t0 = GetTime();
        ++S.batches;
        S.blocks += (long long)sl.jobs.size();
    }

    // glClientWaitSync result -> 1 done, 0 pending, -1 failed (GL_WAIT_FAILED); unknown = pending. (#3040)
    int FenceWaitState(GLenum r) {
        if (r == GL_ALREADY_SIGNALED || r == GL_CONDITION_SATISFIED) return 1;
        return r == GL_WAIT_FAILED ? -1 : 0;
    }
    // Slot fence wait: 1 done, 0 pending, -1 failed or no fence. (#3040)
    int WaitSync(Slot& sl, GLuint64 timeoutNs) {
        if (!sl.fence) return -1;
        return FenceWaitState(glClientWaitSync(sl.fence, timeoutNs ? GL_SYNC_FLUSH_COMMANDS_BIT : 0, timeoutNs));
    }
    // (#3040) A slot whose fence failed (glFenceSync returned 0, wait failed): release fence and readback ring,
    // finish the batch on the CPU (the density-mismatch fallback), turn the GPU path off; streaming continues.
    void FinishOnCpu(Slot& sl) {
        if (sl.fence) glDeleteSync(sl.fence);
        sl.fence = nullptr;
        LOG_WARN("TerrainGpu", "GPU density fence failed: density blocks back on the CPU\n");
        S.disabled = true;
        if (sl.rb >= 0) { ring[sl.rb].busy.store(false); sl.rb = -1; }
        for (GpuBlockJob& j : sl.jobs) {
            if (!j.done) continue; // a TerrainGpu_SampleBlock job: the caller samples on the CPU
            if (j.wanted && !j.wanted()) continue;
            const size_t n = (size_t)j.block.E * j.block.E * j.block.E;
            auto cpu = std::make_shared<std::vector<float>>(n);
            j.field->sampleBlock(j.block.origin, j.block.stride, j.block.E, j.block.footprint, j.grid, cpu->data());
            j.done(std::shared_ptr<const float>(cpu, cpu->data()), 0);
        }
        sl.jobs.clear();
        sl.outOffset.clear();
    }
}

bool TerrainGpu_Available() { return Init() && !S.disabled; }

void TerrainGpu_Submit(GpuBlockJob&& job) {
    std::lock_guard<std::mutex> lock(S.m);
    // In priority order (lower first, FIFO among equals): a dig's remesh (negative) goes ahead of the
    // background LOD builds instead of waiting behind them.
    const float priority = job.priority;
    S.queue.emplace(std::make_pair(priority, S.nextSeq++), std::move(job));
}

int TerrainGpu_Pending() {
    std::lock_guard<std::mutex> lock(S.m);
    int n = (int)S.queue.size();
    for (const Slot& sl : S.slots) n += (int)sl.jobs.size();
    return n;
}

void TerrainGpu_ClearQueued() {
    std::lock_guard<std::mutex> lock(S.m);
    S.queue.clear(); // their fields (the old world's, with its erosion bake) go with them
    S.dead.clear();
    S.sweepFrom = kSweepStart;
}

static std::atomic<bool> gHold{ false };
void TerrainGpu_SetHold(bool hold) { gHold.store(hold); }

void TerrainGpu_SetBackground(float from, bool throttle) { gBackgroundFrom = from; gBackgroundThrottle = throttle; }
// (#1122) At most this many new batches a frame (worldUpdate sets it from the frame time): fast flight high up asked for a
// batch in every free slot every frame, and the density compute plus its uploads ate the frame (66 FPS at 250 m/s).
static int gLaunchLimit = kSlots;
void TerrainGpu_SetLaunchLimit(int n) { gLaunchLimit = n; }
EditFastMode ParseEditFastEnv(const char* value) {
    if (!value) return EditFastMode::Unset;
    if (std::string(value) == "1") return EditFastMode::On;
    if (std::string(value) == "0") return EditFastMode::Off;
    return EditFastMode::Unset;
}
EditFastMode EditFastEnvMode() {
    static const EditFastMode mode = ParseEditFastEnv(getenv("RAYLIBGAME_EDIT_FAST"));
    return mode;
}
// (#6170 edit-fast) Edits get a full-size, launch-limit-free batch when one heads the queue.
static const bool editFast = EditFastEnvMode() == EditFastMode::On;
static float gFrameBudgetMs = 0.0f;
void TerrainGpu_SetFrameBudget(float ms) { gFrameBudgetMs = ms; }

void TerrainGpu_Pump() {
    if (!S.ok) return;
    // Finished batches: hand out their samples.
    for (Slot& sl : S.slots) {
        if (!sl.fence) continue;
        const int w = WaitSync(sl, 0);
        if (w == 0) continue;
        if (w < 0) { FinishOnCpu(sl); continue; } // (#3040) failed wait: recover, never wedge the slot
        glDeleteSync(sl.fence);
        sl.fence = nullptr;
        sl.editBatch = false;
        if (sl.timed && !sl.jobs.empty()) { // (#1924) the batch's GPU time (complete: its fence has signalled)
            GLint ready = 0;
            glGetQueryObjectiv(sl.query[1], GL_QUERY_RESULT_AVAILABLE, &ready);
            if (ready) {
                GLuint64 a = 0, b = 0;
                glGetQueryObjectui64v(sl.query[0], GL_QUERY_RESULT, &a);
                glGetQueryObjectui64v(sl.query[1], GL_QUERY_RESULT, &b);
                const double ms = b > a ? (double)(b - a) * 1e-6 : 0.0, per = ms / (double)sl.jobs.size();
                S.msPerBlock = S.msPerBlock > 0.0 ? 0.75 * S.msPerBlock + 0.25 * per : per;
                S.timedMs += ms;
                S.timedBlocks += (long long)sl.jobs.size();
            }
            sl.timed = false;
        }
        // A CPU buffer from a pool (a fresh multi-MB zero-filled vector per batch was allocated on the main thread);
        // it comes back when the last worker drops its slice.
        static std::mutex poolM;
        static std::vector<std::vector<float>*> pool;
        auto pooled = [&]() {
            std::vector<float>* buf = nullptr;
            { std::lock_guard<std::mutex> l(poolM); if (!pool.empty()) { buf = pool.back(); pool.pop_back(); } }
            if (!buf) buf = new std::vector<float>();
            if (buf->size() < sl.outCount) buf->resize(sl.outCount);
            std::shared_ptr<std::vector<float>> v(buf, [](std::vector<float>* p) { std::lock_guard<std::mutex> l(poolM); pool.push_back(p); });
            return v;
        };
        // #267: the batch was copied on the GPU into a mapped ring buffer: the workers read it there (released when
        // the last slice is done). Otherwise it is read back by copy.
        std::shared_ptr<const float> all;
        if (sl.rb >= 0) {
            Readback* r = &ring[sl.rb];
            all = std::shared_ptr<const float>(r->ptr, [r](const float*) { r->busy.store(false); });
            sl.rb = -1;
        } else {
            auto v = pooled();
            sl.out.download(v->data(), (unsigned)(sl.outCount * 4));
            all = std::shared_ptr<const float>(v, v->data());
        }
        S.latencyMs += (GetTime() - sl.t0) * 1000.0;
        // The first batch of each field is checked against the CPU once (one block, ~4 ms): the GPU path rests
        // on bit-exact results (collision reads the CPU field), which another driver might not give (FMA,
        // denormals, sqrt). On any difference the GPU path turns off and this batch is redone on the CPU.
        // RAYLIBGAME_GPU_VERIFY_ALL=1 (tests, #357): every block of every batch against the CPU, counting the blocks
        // that differ (printed at exit) instead of switching the GPU path off.
        static const bool verifyAll = getenv("RAYLIBGAME_GPU_VERIFY_ALL") && getenv("RAYLIBGAME_GPU_VERIFY_ALL")[0] == '1';
        if (verifyAll && !S.disabled) {
            static long long checked = 0, differ = 0;
            static bool reported = (atexit([] { printf("bench: terrain gpu verify: %lld blocks checked, %lld differ from the CPU\n", checked, differ); }), true);
            (void)reported;
            for (size_t k = 0; k < sl.jobs.size(); ++k) {
                const GpuBlockJob& j = sl.jobs[k];
                const size_t n = (size_t)j.block.E * j.block.E * j.block.E;
                std::vector<float> cpu(n);
                j.field->sampleBlock(j.block.origin, j.block.stride, j.block.E, j.block.footprint, j.grid, cpu.data());
                ++checked;
                if (memcmp(cpu.data(), all.get() + sl.outOffset[k], n * sizeof(float)) != 0) {
                    if (differ++ < 5) {
                        size_t bad = 0; float worst = 0.0f;
                        size_t at = 0;
                        for (size_t q = 0; q < n; ++q) { const float e = fabsf(cpu[q] - all.get()[sl.outOffset[k] + q]); if (e > 0.0f) ++bad; if (e > worst) { worst = e; at = q; } }
                        const int E = j.block.E;
                        printf("bench: terrain gpu verify: block at (%.1f, %.1f, %.1f) stride %.2f: %zu of %zu samples differ, worst %.3g (sample %d %d %d: cpu %.9g gpu %.9g)\n",
                               j.block.origin.x, j.block.origin.y, j.block.origin.z, j.block.stride, bad, n, worst,
                               (int)(at % E), (int)(at / E % E), (int)(at / E / E), cpu[at], all.get()[sl.outOffset[k] + at]);
                    }
                }
            }
        } else if (!sl.jobs.empty() && std::find(S.verified.begin(), S.verified.end(), sl.jobs.front().field) == S.verified.end()) {
            const GpuBlockJob& j = sl.jobs.front();
            const size_t n = (size_t)j.block.E * j.block.E * j.block.E;
            std::vector<float> cpu(n);
            j.field->sampleBlock(j.block.origin, j.block.stride, j.block.E, j.block.footprint, j.grid, cpu.data());
            if (memcmp(cpu.data(), all.get() + sl.outOffset[0], n * sizeof(float)) != 0) {
                LOG_WARN("TerrainGpu", "GPU density differs from the CPU on this driver: density blocks back on the CPU\n");
                S.disabled = true;
            } else {
                S.verified.push_back(j.field);
            }
        }
        if (S.disabled) { // redone on the CPU, into a writable buffer (the ring is mapped read-only)
            auto v = pooled();
            for (size_t k = 0; k < sl.jobs.size(); ++k) {
                GpuBlockJob& j = sl.jobs[k];
                if (j.wanted && !j.wanted()) continue;
                j.field->sampleBlock(j.block.origin, j.block.stride, j.block.E, j.block.footprint, j.grid, v->data() + sl.outOffset[k]);
            }
            all = std::shared_ptr<const float>(v, v->data());
        }
        for (size_t k = 0; k < sl.jobs.size(); ++k) {
            GpuBlockJob& j = sl.jobs[k];
            if (j.wanted && !j.wanted()) continue;
            j.done(all, sl.outOffset[k]); // the worker reads its slice: no per-block copy on the main thread
        }
        sl.jobs.clear();
    }
    // Free slots: the next batch (blocks of one field, still wanted). The queue is in priority order, so background
    // blocks (#296) only come after the rest; while throttled, one small batch of them a frame.
    bool backgroundSent = false;
    uint64_t playerLaunchedId = 0; // (#6170) the player edit batch already exempted this pump, if any
    int launched = 0; // (#1122) batches started this frame
    double budgetLeft = gFrameBudgetMs; // (#1924) GPU ms this frame's new batches may take
    int staleLeft = kStaleTakePerPump; // (#5605)
    { // (#5605) superseded blocks behind the live front are reclaimed too, a slice of a long queue a frame
        std::lock_guard<std::mutex> lock(S.m);
        if (S.queue.size() > kSweepAbove) SweepStale(S.queue, S.sweepFrom, kSweepPerPump, S.dead);
    }
    for (Slot& sl : S.slots) {
        if (sl.fence || !sl.jobs.empty()) continue;
        sl.editBatch = false;
        bool editBatch = false;
        uint64_t playerBatchId = 0;
        { // (#6170 edit-fast) peek: a player edit at the front earns the full-size batch below, but only if no slot already holds one
            std::lock_guard<std::mutex> lock(S.m);
            if (editFast && !S.queue.empty()) {
                const GpuBlockJob& front = S.queue.begin()->second;
                if ((!front.wanted || front.wanted()) && front.priority < 0.0f && front.playerEdit && front.editBatchId != 0) {
                    bool held = false;
                    for (const Slot& other : S.slots) if (other.editBatch) held = true;
                    if (!held) { editBatch = true; playerBatchId = front.editBatchId; }
                }
            }
        }
        if (!editBatch && launched >= gLaunchLimit) break;          // (#1122) the frame's share
        // (#1924) The blocks that fit the frame's GPU budget at the measured cost: at least one a frame (streaming never
        // stops), and no budget until a batch has been timed.
        int maxBlocks = kMaxBlocks;
        if (editBatch) {
            maxBlocks = EditFastBlockCap(S.msPerBlock);
        } else if (gFrameBudgetMs > 0.0f && S.msPerBlock > 0.0) {
            const int fit = (int)(budgetLeft / S.msPerBlock);
            if (fit < 1 && launched > 0) break;
            maxBlocks = std::clamp(fit, 1, kMaxBlocks);
        }
        {
            std::lock_guard<std::mutex> lock(S.m);
            TakeBatch(S.queue, sl.jobs, maxBlocks, gHold.load(), backgroundSent, staleLeft, S.dead, editBatch, playerBatchId);
        }
        if (sl.jobs.empty()) break;
        if (editBatch && PlayerEditBatchExempt(sl.jobs, playerLaunchedId, editFast)) { // (#6170) only the peeked batch is free: no launch limit / budget
            sl.editBatch = true;
            playerLaunchedId = sl.jobs.front().editBatchId;
        } else { ++launched; budgetLeft -= (double)sl.jobs.size() * S.msPerBlock; }
        if (S.disabled) {
            // Turned off after a mismatch: whatever was still queued is sampled on the CPU (once; new builds
            // no longer come here, TerrainGpu_Available is false).
            for (GpuBlockJob& j : sl.jobs) {
                if (j.wanted && !j.wanted()) continue;
                const size_t n = (size_t)j.block.E * j.block.E * j.block.E;
                auto cpu = std::make_shared<std::vector<float>>(n);
                j.field->sampleBlock(j.block.origin, j.block.stride, j.block.E, j.block.footprint, j.grid, cpu->data());
                j.done(std::shared_ptr<const float>(cpu, cpu->data()), 0);
            }
            sl.jobs.clear();
            continue;
        }
        Dispatch(sl, true);
    }
    FreeDead(S.dead, kStaleFreePerPump); // (#5605) outside the lock: submitting workers don't wait for the frees
}

bool TerrainGpu_SampleBlock(const PlanetField& pf, Vector3 o, float stride, int SS, float fp,
                            const PlanetField::BlockGrid& g, const std::vector<float>& islands, float* out, const std::vector<float>* caveSegs) {
    if (!Init()) return false;
    // Tests only, with nothing streaming: refuse (the caller samples on the CPU) rather than share slot 0 with
    // queued or in-flight chunk builds.
    {
        std::lock_guard<std::mutex> lock(S.m);
        if (!S.queue.empty()) return false;
    }
    for (const Slot& s : S.slots) if (s.fence || !s.jobs.empty()) return false;
    Slot& sl = S.slots[0];
    GpuBlockJob j;
    j.field = &pf;
    j.block.origin = o; j.block.stride = stride; j.block.E = SS; j.block.footprint = fp;
    j.grid = g;
    j.islands = islands;
    if (caveSegs) j.caveSegs = *caveSegs;
    sl.jobs.push_back(std::move(j));
    Dispatch(sl);
    if (!sl.fence) { sl.jobs.clear(); return false; } // (#3040) fence failed: refuse (the caller samples on the CPU)
    bool ok = false;
    for (int tries = 0; tries < 10 && !ok; ++tries) { // (#3040) at most 10 s: never hang the bench
        const int w = WaitSync(sl, 1000000000ull);
        if (w == 1) ok = true;
        else if (w < 0) break;
    }
    if (sl.fence) glDeleteSync(sl.fence);
    sl.fence = nullptr;
    if (!ok) { sl.jobs.clear(); return false; }
    sl.out.download(out, (unsigned)(SS * SS * SS * 4));
    sl.jobs.clear();
    return true;
}

TerrainGpuStats TerrainGpu_Stats() {
    TerrainGpuStats s;
    s.blocks = S.blocks; s.batches = S.batches;
    s.avgLatencyMs = S.batches ? S.latencyMs / (double)S.batches : 0.0;
    s.gpuMsPerBlock = S.timedBlocks ? S.timedMs / (double)S.timedBlocks : 0.0;
    s.budgetMs = gFrameBudgetMs;
    return s;
}

void TerrainGpu_Unload() {
    for (Slot& sl : S.slots) {
        if (sl.fence) glDeleteSync(sl.fence);
        sl.fence = nullptr;
        // A batch dropped in flight never reached a worker, so nothing else frees its readback buffer: each quit while
        // streaming lost one or two of the six (#556). The GPU runs in order, so its pending copy finishes before any reuse.
        if (sl.rb >= 0) ring[sl.rb].busy.store(false);
        sl.rb = -1;
        sl.jobs.clear();
        sl.outOffset.clear();
        sl.grid.destroy(); sl.islands.destroy(); sl.out.destroy(); sl.blocks.destroy(); sl.caves.destroy();
        if (sl.query[0]) glDeleteQueries(2, sl.query);
        sl.query[0] = sl.query[1] = 0;
        sl.timed = false;
    }
    S.prog.unload();
    std::lock_guard<std::mutex> lock(S.m);
    S.queue.clear();
    S.dead.clear();
    S.sweepFrom = kSweepStart;
    S.tried = S.ok = false;
    S.field = nullptr;
    S.verified.clear();
    S.disabled = false;
    // The old world's GPU memory freed now, not when the driver gets round to it (#902): unloadWorld deletes the terrain
    // arena (GBs after a long play) and these buffers, and the next world reserves its own arena a moment later - with
    // both resident a third load ran the machine out of memory. One wait behind the loading screen.
    if (glFinish) glFinish(); // (#6244) null without a window: a unit test loads a save
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
TEST(TerrainGpuFence, WaitStateMapsDriverResults) {
    EXPECT_EQ(FenceWaitState(GL_ALREADY_SIGNALED), 1);
    EXPECT_EQ(FenceWaitState(GL_CONDITION_SATISFIED), 1);
    EXPECT_EQ(FenceWaitState(GL_TIMEOUT_EXPIRED), 0);
    EXPECT_EQ(FenceWaitState(GL_WAIT_FAILED), -1);
    EXPECT_EQ(FenceWaitState(0), 0); // unknown: pending, not failed
}
TEST(TerrainGpuFence, WaitSyncWithoutFenceFails) {
    Slot sl; // fence == nullptr: no GL call
    EXPECT_EQ(WaitSync(sl, 0), -1);
    EXPECT_EQ(WaitSync(sl, 1000000000ull), -1);
}

namespace {
    void Push(JobQueue& q, float priority, uint64_t seq, bool live, const std::shared_ptr<int>& token) {
        GpuBlockJob j;
        j.priority = priority;
        j.wanted = [live, token] { return live; };
        q.emplace(std::make_pair(priority, seq), std::move(j));
    }
}
TEST(TerrainGpuQueue, ShortQueueTakesLiveBlocksInOrderAndRetiresStale) {
    JobQueue q; DeadJobs dead;
    auto token = std::make_shared<int>(0);
    for (int i = 0; i < 10; ++i) Push(q, (float)i, (uint64_t)i, i % 2 == 0, token);
    std::vector<GpuBlockJob> jobs;
    bool backgroundSent = false;
    int staleLeft = kStaleTakePerPump;
    TakeBatch(q, jobs, 3, false, backgroundSent, staleLeft, dead);
    ASSERT_EQ(jobs.size(), 3u);
    EXPECT_EQ(jobs[0].priority, 0.0f); EXPECT_EQ(jobs[1].priority, 2.0f); EXPECT_EQ(jobs[2].priority, 4.0f);
    EXPECT_EQ(dead.size(), 2u);
    EXPECT_EQ(q.size(), 5u);
    FreeDead(dead, kStaleFreePerPump);
    EXPECT_TRUE(dead.empty());
}
TEST(TerrainGpuQueue, EditFastBatchTakesOnlyEdits) {
    JobQueue q; DeadJobs dead;
    auto token = std::make_shared<int>(0);
    for (int i = 0; i < 3; ++i) Push(q, -1.0f, (uint64_t)i, true, token);
    Push(q, 0.0f, 3, true, token); Push(q, 1.0f, 4, true, token); Push(q, 2.0f, 5, true, token);
    std::vector<GpuBlockJob> jobs;
    bool backgroundSent = false;
    int staleLeft = kStaleTakePerPump;
    TakeBatch(q, jobs, 32, false, backgroundSent, staleLeft, dead, true);
    ASSERT_EQ(jobs.size(), 3u);
    for (const auto& j : jobs) EXPECT_LT(j.priority, 0.0f);
    EXPECT_EQ(q.size(), 3u);
}
TEST(TerrainGpuQueue, LongStaleFrontIsBoundedAndDoesNotStarveLiveBlocks) {
    JobQueue q; DeadJobs dead;
    auto token = std::make_shared<int>(0);
    const int stale = 100000, live = 40;
    uint64_t seq = 0;
    for (int i = 0; i < stale; ++i) Push(q, 1.0f, seq++, false, token);
    for (int i = 0; i < live; ++i) Push(q, 2.0f, seq++, true, token);
    auto from = kSweepStart;
    int pumps = 0, taken = 0;
    while (!q.empty() || !dead.empty()) {
        ASSERT_LT(++pumps, 100);
        int staleLeft = kStaleTakePerPump;
        bool backgroundSent = false;
        if (q.size() > kSweepAbove) SweepStale(q, from, kSweepPerPump, dead);
        std::vector<GpuBlockJob> jobs;
        TakeBatch(q, jobs, 32, false, backgroundSent, staleLeft, dead);
        taken += (int)jobs.size();
        if (pumps == stale / kStaleTakePerPump + 1) EXPECT_GT(taken, 0); // live work within a few frames
        const size_t before = dead.size();
        FreeDead(dead, kStaleFreePerPump);
        EXPECT_LE(before - dead.size(), (size_t)kStaleFreePerPump);
    }
    EXPECT_EQ(taken, live);             // none lost, none twice
    EXPECT_EQ(token.use_count(), 1);    // every retired job's closures freed
}
TEST(TerrainGpuQueue, SweepReclaimsStaleBehindTheLiveFrontAcrossCalls) {
    JobQueue q; DeadJobs dead;
    auto token = std::make_shared<int>(0);
    for (int i = 0; i < 100; ++i) Push(q, (float)i, (uint64_t)i, i < 50 || i % 2 == 0, token);
    auto from = kSweepStart;
    SweepStale(q, from, 60, dead);
    EXPECT_EQ(dead.size(), 5u);
    EXPECT_EQ(from.second, 60u);        // resumes, not from the front
    SweepStale(q, from, 40, dead);
    EXPECT_EQ(dead.size(), 25u);
    EXPECT_EQ(q.size(), 75u);
    EXPECT_EQ(from, kSweepStart);       // wraps
}
namespace {
    void PushJob(JobQueue& q, float priority, uint64_t seq, bool playerEdit, uint64_t batchId, const std::shared_ptr<int>& token) {
        GpuBlockJob j;
        j.priority = priority;
        j.playerEdit = playerEdit;
        j.editBatchId = batchId;
        j.wanted = [token] { return true; };
        q.emplace(std::make_pair(priority, seq), std::move(j));
    }
}
TEST(TerrainGpuLaunch, PlayerEditBatchExemptSkipsBudget) {
    GpuBlockJob a; a.playerEdit = true; a.editBatchId = 7;
    GpuBlockJob b; b.playerEdit = true; b.editBatchId = 7;
    GpuBlockJob ordinary; ordinary.playerEdit = false; ordinary.editBatchId = 0;
    EXPECT_TRUE(PlayerEditBatchExempt({ a, b }, 0, true));
    EXPECT_FALSE(PlayerEditBatchExempt({ ordinary }, 0, true));
    EXPECT_FALSE(PlayerEditBatchExempt({ a, ordinary }, 0, true));
    EXPECT_FALSE(PlayerEditBatchExempt({ a, b }, 0, false));
    EXPECT_FALSE(PlayerEditBatchExempt({}, 0, true));
}
TEST(TerrainGpuLaunch, SecondPlayerBatchInSamePumpNotExempt) {
    GpuBlockJob a; a.playerEdit = true; a.editBatchId = 7;
    GpuBlockJob b; b.playerEdit = true; b.editBatchId = 8;
    EXPECT_TRUE(PlayerEditBatchExempt({ a }, 0, true));
    EXPECT_FALSE(PlayerEditBatchExempt({ b }, 7, true));
}
TEST(TerrainGpuLaunch, OrdinaryBlocksStillLaunchAfterPlayerBatch) {
    JobQueue q; DeadJobs dead;
    auto token = std::make_shared<int>(0);
    PushJob(q, -1.0f, 0, true, 7, token);
    PushJob(q, -0.5f, 1, true, 7, token);
    PushJob(q, 0.0f, 2, false, 0, token);
    PushJob(q, 1.0f, 3, false, 0, token);
    std::vector<GpuBlockJob> jobs;
    bool backgroundSent = false;
    int staleLeft = kStaleTakePerPump;
    TakeBatch(q, jobs, 32, false, backgroundSent, staleLeft, dead, false, 7);
    ASSERT_EQ(jobs.size(), 2u);
    for (const auto& j : jobs) { EXPECT_TRUE(j.playerEdit); EXPECT_EQ(j.editBatchId, 7u); }
    EXPECT_TRUE(PlayerEditBatchExempt(jobs, 0, true)); // the peeked batch is exempt
    jobs.clear();
    staleLeft = kStaleTakePerPump;
    TakeBatch(q, jobs, 32, false, backgroundSent, staleLeft, dead);
    ASSERT_EQ(jobs.size(), 2u);
    for (const auto& j : jobs) EXPECT_FALSE(j.playerEdit);
    EXPECT_FALSE(PlayerEditBatchExempt(jobs, 7, true)); // ordinary batch: counted, not exempt
}
TEST(TerrainGpuLaunch, NonNegativePlayerBatchFrontStillTakenOrdinary) {
    JobQueue q; DeadJobs dead;
    auto token = std::make_shared<int>(0);
    PushJob(q, 0.0f, 0, false, 7, token); // RequestNode gates priority >= 0 out of playerEdit
    PushJob(q, 1.0f, 1, false, 0, token);
    std::vector<GpuBlockJob> jobs;
    bool backgroundSent = false;
    int staleLeft = kStaleTakePerPump;
    TakeBatch(q, jobs, 32, false, backgroundSent, staleLeft, dead);
    ASSERT_EQ(jobs.size(), 2u);
    EXPECT_EQ(jobs.front().priority, 0.0f);
    EXPECT_EQ(jobs.front().editBatchId, 7u);
    EXPECT_FALSE(PlayerEditBatchExempt(jobs, 0, true));
}
TEST(TerrainGpuEditFastEnv, ParseTriState) {
    EXPECT_EQ(ParseEditFastEnv(nullptr), EditFastMode::Unset);
    EXPECT_EQ(ParseEditFastEnv("1"), EditFastMode::On);
    EXPECT_EQ(ParseEditFastEnv("0"), EditFastMode::Off);
    EXPECT_EQ(ParseEditFastEnv("2"), EditFastMode::Unset);
    EXPECT_EQ(ParseEditFastEnv(""), EditFastMode::Unset);
}
TEST(TerrainGpuEditFastCap, UntimedGivesMax) {
    EXPECT_EQ(EditFastBlockCap(0.0), 32);
    EXPECT_EQ(EditFastBlockCap(-1.0), 32);
}
TEST(TerrainGpuEditFastCap, MeasuredCostFitsAllowance) {
    EXPECT_EQ(EditFastBlockCap(1.2), 6);
}
TEST(TerrainGpuEditFastCap, SlowCostClampsToOne) {
    EXPECT_EQ(EditFastBlockCap(16.0), 1);
}
TEST(TerrainGpuEditFastCap, FastCostClampsToMax) {
    EXPECT_EQ(EditFastBlockCap(0.1), 32);
}
TEST(TerrainGpuLaunch, OrdinaryPathTakesRestOfPlayerBatchNotReExempt) {
    JobQueue q; DeadJobs dead;
    auto token = std::make_shared<int>(0);
    for (uint64_t i = 0; i < 35; ++i) PushJob(q, -1.0f, i, true, 7, token);
    std::vector<GpuBlockJob> jobs;
    bool backgroundSent = false;
    int staleLeft = kStaleTakePerPump;
    TakeBatch(q, jobs, 32, false, backgroundSent, staleLeft, dead, false, 7);
    ASSERT_EQ(jobs.size(), 32u);
    jobs.clear();
    staleLeft = kStaleTakePerPump;
    TakeBatch(q, jobs, 32, false, backgroundSent, staleLeft, dead);
    ASSERT_EQ(jobs.size(), 3u);
    for (const auto& j : jobs) { EXPECT_TRUE(j.playerEdit); EXPECT_EQ(j.editBatchId, 7u); }
    EXPECT_FALSE(PlayerEditBatchExempt(jobs, 7, true));
}
#endif
