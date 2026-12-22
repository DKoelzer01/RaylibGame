#include "ipbf_gpu.h"

#include "envflag.h"
#include "gpucompute.h"
#include "gpumem.h"
#include "ipbf_solver.h"
#include "jobsystem.h"
#include "utils/logger.h"

#include "external/glad.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <thread>
#include <utility>
#ifdef __linux__
#include <dlfcn.h>
#endif

namespace Ipbf {

bool GpuWater_Enabled() { return EnvFlagOr("RAYLIBGAME_GPU_WATER", false); }

GpuWindow CapGpuWindow(float x, float y, float z) {
    auto cap = [](float v, float hi) { return v >= 2.f ? (int)std::ceil(std::min(v, hi)) : 2; };
    return { cap(x, kGpuMaxWindowXY), cap(y, kGpuMaxWindowXY), cap(z, kGpuMaxWindowZ) };
}

namespace {
// bindings of ipbf_gpu.comp
enum { kP, kV, kX0, kPn, kVn, kX0n, kY, kG, kXs, kCount, kStart, kBlockSum, kCellOf, kHf, kWall, kStat, kBuffers };
constexpr int kRing = 3;

// The GPU's clocks through NVML, loaded at run time (Linux only); why() says what is missing.
class Nvml {
public:
    struct Sample { unsigned core = 0, mem = 0; int pstate = -1; unsigned long long throttle = 0; };
    Nvml() {
#ifdef __linux__
        lib_ = dlopen("libnvidia-ml.so.1", RTLD_NOW);
        if (!lib_) { why_ = "libnvidia-ml.so.1 does not load"; return; }
        const auto init = (int (*)())dlsym(lib_, "nvmlInit_v2");
        const auto count = (int (*)(unsigned*))dlsym(lib_, "nvmlDeviceGetCount_v2");
        const auto handle = (int (*)(unsigned, void**))dlsym(lib_, "nvmlDeviceGetHandleByIndex_v2");
        const auto name = (int (*)(void*, char*, unsigned))dlsym(lib_, "nvmlDeviceGetName");
        clock_ = (int (*)(void*, int, unsigned*))dlsym(lib_, "nvmlDeviceGetClockInfo");
        pstate_ = (int (*)(void*, int*))dlsym(lib_, "nvmlDeviceGetPerformanceState");
        throttle_ = (int (*)(void*, unsigned long long*))dlsym(lib_, "nvmlDeviceGetCurrentClocksThrottleReasons");
        unsigned c = 0;
        if (!init || !count || !handle || !name || !clock_) why_ = "NVML symbols missing";
        else if (init() != 0) why_ = "nvmlInit failed";
        else if (count(&devices_) != 0 || handle(0, &dev_) != 0 || clock_(dev_, 0, &c) != 0) why_ = "NVML cannot read device 0's clock";
        else { name(dev_, name_, sizeof name_ - 1); ok_ = true; }
#else
        why_ = "not Linux";
#endif
    }
    bool ok() const { return ok_; }
    const char* why() const { return why_; }
    const char* name() const { return name_; }
    unsigned devices() const { return devices_; }
    Sample read() const {
        Sample s;
        if (!ok_) return s;
        clock_(dev_, 0, &s.core); // NVML_CLOCK_GRAPHICS
        clock_(dev_, 2, &s.mem);  // NVML_CLOCK_MEM
        if (pstate_) pstate_(dev_, &s.pstate);
        if (throttle_) throttle_(dev_, &s.throttle);
        return s;
    }
private:
    void* lib_ = nullptr;
    void* dev_ = nullptr;
    int (*clock_)(void*, int, unsigned*) = nullptr;
    int (*pstate_)(void*, int*) = nullptr;
    int (*throttle_)(void*, unsigned long long*) = nullptr;
    unsigned devices_ = 0;
    char name_[96] = {};
    bool ok_ = false;
    const char* why_ = "";
};

// (#5064, board 6734) The bench's measurement. The game's shape: frames at mid's rate, each with a fixed dummy
// dispatch (the render's load, so the card stays at full clock), a 25 ms tick in two frames of three. Three particle
// runs and three control runs (the same dispatches, barriers, timers, flush and readback; every invocation of the
// particle passes returns at once) interleaved, timed the same way. The stats step is outside the timed tick.
constexpr int kParts = kGpuPhases + 1; // the phases and "other" (the tick total minus them)
const char* const kPartNames[kParts] = { "grid", "density", "solve", "velocity", "xsph", "other" };
constexpr int kWarmup = 8;             // ticks left out: the first dispatches allocate
constexpr double kFrameMs = 1000.0 / 60.0, kLoadMs = 6.0, kSteadySeconds = 5.0, kSteadyTimeout = 30.0;

struct Tick {
    int run = 0, tick = 0, steps = 0;
    double total = 0, stats = 0, split[kParts] = {}; // GPU ms
    Nvml::Sample clk;
    int slowParts = 0, slowest = 0; // passes above this kind's normal, and the one furthest above it
    double excess = 0;              // ms the slowest one is above its median
};

struct Pacer { // sleeps to the next frame; a late frame starts the schedule again
    std::chrono::steady_clock::time_point next = std::chrono::steady_clock::now();
    void wait() {
        next += std::chrono::duration_cast<std::chrono::steady_clock::duration>(std::chrono::duration<double, std::milli>(kFrameMs));
        next = std::max(next, std::chrono::steady_clock::now());
        std::this_thread::sleep_until(next);
    }
};

double TimedLoad(GpuSolver& s, GLuint query, int groups) {
    glBeginQuery(GL_TIME_ELAPSED, query);
    s.Load(groups);
    glEndQuery(GL_TIME_ELAPSED);
    GLuint64 ns = 0;
    glGetQueryObjectui64v(query, GL_QUERY_RESULT, &ns);
    return (double)ns / 1e6;
}

// The dummy dispatch's size for about kLoadMs on this card, found under paced load and then fixed for every run.
int CalibrateLoad(GpuSolver& s) {
    GLuint query = 0;
    glGenQueries(1, &query);
    int groups = 64;
    double ms = 0;
    Pacer pace;
    for (int f = 0; f < 180; ++f) {
        ms = TimedLoad(s, query, groups);
        if (f < 150) groups = (int)std::clamp(groups * std::clamp(kLoadMs / std::max(ms, 1e-3), 0.8, 1.25), 8.0, 65535.0);
        pace.wait();
    }
    glDeleteQueries(1, &query);
    printf("bench: gpu water: load: %d groups of the dummy dispatch each frame at 60 fps, %.2f ms on this card (target %.0f)\n", groups, ms, kLoadMs);
    return groups;
}

// Load until the card has held P0 within 3% of the highest core clock seen for kSteadySeconds. false: timed out.
bool WaitSteadyClock(GpuSolver& s, const Nvml& nvml, int groups, int run) {
    if (!nvml.ok()) { printf("bench: gpu water: run %d: clock cannot be read (%s): counting starts without the check\n", run, nvml.why()); return false; }
    using Clock = std::chrono::steady_clock;
    const auto t0 = Clock::now();
    auto since = t0;
    unsigned full = 0;
    Pacer pace;
    for (;;) {
        s.Load(groups);
        glFlush();
        pace.wait();
        const Nvml::Sample c = nvml.read();
        const auto now = Clock::now();
        if (c.core > full + full / 33) since = now; // a new full clock: the 5 s start again
        full = std::max(full, c.core);
        if (c.pstate != 0 || c.core < full - full / 33) since = now;
        const double waited = std::chrono::duration<double>(now - t0).count();
        if (std::chrono::duration<double>(now - since).count() >= kSteadySeconds) {
            printf("bench: gpu water: run %d: clock steady at %u MHz P0 for %.0f s after %.1f s of load\n", run, c.core, kSteadySeconds, waited);
            return true;
        }
        if (waited > kSteadyTimeout) {
            printf("bench: gpu water: run %d: TIMEOUT: clock not steady at P0 for %.0f s within %.0f s (now %u MHz P%d, highest %u): counting anyway\n",
                   run, kSteadySeconds, kSteadyTimeout, c.core, c.pstate, full);
            return false;
        }
    }
}

// One run of ticks in paced frames. false: the stats readback failed.
bool RunTicks(GpuSolver& s, const Nvml& nvml, int groups, int run, int ticks, std::vector<Tick>& out,
              const std::function<void(int, const GpuStats&)>& after) {
    constexpr int kMarks = 32; // at most 2 steps x (start + 7 ends) per tick
    GLuint elapsed = 0, statsQuery = 0, stamp[kMarks] = {};
    glGenQueries(1, &elapsed);
    glGenQueries(1, &statsQuery);
    glGenQueries(kMarks, stamp);
    GpuPhase phase[kMarks];
    int marks = 0;
    s.mark = [&](GpuPhase ph) {
        if (marks >= kMarks) return;
        phase[marks] = ph;
        glQueryCounter(stamp[marks++], GL_TIMESTAMP);
    };
    bool ok = true;
    double acc = 0, frames = 0;
    Pacer pace;
    for (int t = 0; t < ticks && ok;) {
        frames += kFrameMs / 25.0;
        if (frames >= 1.0 - 1e-9) {
            frames -= 1.0;
            Tick r;
            r.run = run;
            r.tick = t;
            acc += 0.025 / kDt;
            r.steps = (int)(acc + 1e-6);
            acc -= r.steps;
            marks = 0;
            glBeginQuery(GL_TIME_ELAPSED, elapsed);
            for (int k = 0; k < r.steps; ++k) s.Step();
            glEndQuery(GL_TIME_ELAPSED);
            glBeginQuery(GL_TIME_ELAPSED, statsQuery);
            s.QueueStats();
            glEndQuery(GL_TIME_ELAPSED);
            GLuint64 ns = 0, prev = 0;
            glGetQueryObjectui64v(elapsed, GL_QUERY_RESULT, &ns); // one tick in flight: each is measured alone
            r.total = (double)ns / 1e6;
            r.clk = nvml.read();
            double inPhases = 0;
            for (int i = 0; i < marks; ++i) {
                GLuint64 at = 0;
                glGetQueryObjectui64v(stamp[i], GL_QUERY_RESULT, &at);
                if (phase[i] != kGpuStart) { r.split[phase[i]] += (double)(at - prev) / 1e6; inPhases += (double)(at - prev) / 1e6; }
                prev = at;
            }
            r.split[kGpuPhases] = r.total - inPhases;
            glGetQueryObjectui64v(statsQuery, GL_QUERY_RESULT, &ns);
            r.stats = (double)ns / 1e6;
            GpuStats st;
            ok = s.PollStats(st, true);
            if (ok) after(t, st);
            if (t >= kWarmup) out.push_back(r);
            ++t;
        }
        s.Load(groups); // after the tick, as the render follows the sim; long done before the next frame's tick
        glFlush();
        pace.wait();
    }
    s.mark = nullptr;
    glDeleteQueries(1, &elapsed);
    glDeleteQueries(1, &statsQuery);
    glDeleteQueries(kMarks, stamp);
    return ok;
}

double Median(std::vector<double> v) {
    if (v.empty()) return 0;
    std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
    return v[v.size() / 2];
}

// A pass is normal up to its median (same kind of run, same steps) plus the larger of half of it and 0.25 ms.
void Classify(std::vector<Tick>& ticks) {
    for (int steps = 1; steps <= 2; ++steps)
        for (int i = 0; i < kParts; ++i) {
            std::vector<double> v;
            for (const Tick& r : ticks) if (r.steps == steps) v.push_back(r.split[i]);
            const double med = Median(v);
            for (Tick& r : ticks) {
                if (r.steps != steps) continue;
                r.slowParts += r.split[i] > med + std::max(0.5 * med, 0.25);
                if (r.split[i] - med > r.excess) { r.excess = r.split[i] - med; r.slowest = i; }
            }
        }
}

void Summarise(const char* kind, const std::vector<Tick>& ticks, const Nvml& nvml) {
    std::vector<double> total, stats;
    double sum = 0, statsSum = 0;
    size_t over2 = 0, over3 = 0, single2 = 0, stalls = 0, statsOver2 = 0, notP0 = 0;
    unsigned lo = ~0u, hi = 0;
    for (const Tick& r : ticks) {
        total.push_back(r.total); stats.push_back(r.stats);
        sum += r.total; statsSum += r.stats;
        over2 += r.total > 2.0; over3 += r.total > 3.0;
        single2 += r.total > 2.0 && r.slowParts == 1;
        stalls += r.slowParts == 1;
        statsOver2 += r.stats > 2.0;
        notP0 += r.clk.pstate != 0;
        lo = std::min(lo, r.clk.core); hi = std::max(hi, r.clk.core);
    }
    std::sort(total.begin(), total.end());
    std::sort(stats.begin(), stats.end());
    printf("bench: gpu water: %s: %zu ticks, GPU ms per tick mean %.3f p50 %.3f p99 %.3f worst %.3f; over 2 ms %zu (single-pass %zu), over 3 ms %zu; single-pass stalls of any total %zu\n",
           kind, ticks.size(), sum / ticks.size(), total[total.size() / 2], total[total.size() * 99 / 100], total.back(), over2, single2, over3, stalls);
    printf("bench: gpu water: %s: stats step and readback copy (outside the tick, own line): mean %.3f p99 %.3f worst %.3f, over 2 ms %zu\n",
           kind, statsSum / stats.size(), stats[stats.size() * 99 / 100], stats.back(), statsOver2);
    if (nvml.ok()) printf("bench: gpu water: %s: core clock in the counted ticks %u..%u MHz, %zu ticks not in P0\n", kind, lo, hi, notP0);
}

void PrintSlow(const char* kind, const std::vector<Tick>& ticks) {
    int listed = 0, run = -1, more = 0;
    for (const Tick& r : ticks) {
        if (r.run != run) { run = r.run; listed = 0; }
        if (r.total <= 2.0) continue;
        if (++listed > 30) { ++more; continue; }
        printf("bench: gpu water: over 2 ms: %s run %d tick #%d, %d step(s): %.3f ms:", kind, r.run, r.tick, r.steps, r.total);
        for (int i = 0; i < kParts; ++i) printf(" %s %.3f", kPartNames[i], r.split[i]);
        printf("; %u MHz P%d 0x%llx; %d above normal, most %s +%.3f\n", r.clk.core, r.clk.pstate, r.clk.throttle, r.slowParts, kPartNames[r.slowest], r.excess);
    }
    if (more) printf("bench: gpu water: over 2 ms: %s: %d more not listed (30 per run)\n", kind, more);
}

// The rule fixed before the numbers (board 6734).
void Verdict(const std::vector<Tick>& part, const std::vector<Tick>& ctrl, bool steady) {
    double sum = 0, worst = 0, minEx = 1e30, maxEx = 0, ctrlMax = 0;
    size_t over2 = 0, multi = 0;
    for (const Tick& r : part) {
        sum += r.total;
        worst = std::max(worst, r.total);
        if (r.total <= 2.0) continue;
        ++over2;
        if (r.slowParts != 1) { ++multi; continue; }
        minEx = std::min(minEx, r.excess);
        maxEx = std::max(maxEx, r.excess);
    }
    const double mean = sum / part.size();
    size_t np = 0, nc = 0;
    for (const Tick& r : part) np += r.slowParts == 1 && r.excess >= minEx;
    for (const Tick& r : ctrl) {
        if (r.slowParts != 1) continue;
        nc += r.excess >= minEx;
        ctrlMax = std::max(ctrlMax, r.excess);
    }
    const double rp = (double)np / part.size(), rc = (double)nc / ctrl.size();
    const bool sameRate = nc > 0 && rp <= 2.0 * rc && rc <= 2.0 * rp, sameSize = maxEx <= 1.5 * ctrlMax;
    printf("bench: gpu water: rule: particle ticks over 2 ms %zu, of them %zu with not exactly one pass above normal\n", over2, multi);
    if (over2 > multi)
        printf("bench: gpu water: rule: single-pass stalls of at least +%.3f ms: particles %zu of %zu (%.3f%%), control %zu of %zu (%.3f%%), within 2x: %s; largest: particles +%.3f, control +%.3f, within 1.5x: %s\n",
               minEx, np, part.size(), 100 * rp, nc, ctrl.size(), 100 * rc, sameRate ? "yes" : "no", maxEx, ctrlMax, sameSize ? "yes" : "no");
    const char* v;
    if (!steady) v = "none (the clock was not steady or not readable before every run)";
    else if (mean <= 1.5 && worst <= 2.0) v = "pass";
    else if (mean <= 1.5 && multi == 0 && sameRate && sameSize) v = "passes except for machine stalls";
    else v = "fail";
    printf("bench: gpu water: time verdict (mean %.3f <= 1.5 ms, worst %.3f <= 2 ms): %s\n", mean, worst, v);
}
}

struct GpuSolver::Impl {
    ComputeProgram prog;
    ComputeBuffer buf[kBuffers];
    int n = 0, cells = 0;
    GpuWindow win;
    struct Slot { GLuint buf = 0; GLsync fence = nullptr; int n = 0; } ring[kRing];
    int head = 0, used = 0; // queued readbacks: [head, head + used)
    ~Impl() {
        for (Slot& s : ring) { if (s.fence) glDeleteSync(s.fence); if (s.buf) glDeleteBuffers(1, &s.buf); }
        for (ComputeBuffer& b : buf) b.destroy();
        prog.unload();
    }
    void Run(int pass, int items) {
        prog.setInt("uPass", pass);
        prog.dispatch((unsigned)(items + 63) / 64);
    }
    void Swap(int a, int b) {
        std::swap(buf[a], buf[b]);
        buf[a].bind(a);
        buf[b].bind(b);
    }
};

GpuSolver::GpuSolver() = default;
GpuSolver::~GpuSolver() = default;
int GpuSolver::count() const { return p_ ? p_->n : 0; }

bool GpuSolver::Init(GpuWindow win, const Heightfield& hf, const std::vector<Vec3>& pos) {
    p_.reset();
    if (!GpuWater_Enabled() || !Compute_Available()) return false;
    if (hf.nx < 2 || hf.ny < 2 || !(hf.cell > 0.f) || (size_t)hf.nx * hf.ny != hf.h.size() || pos.empty()) return false;
    for (float h : hf.h) if (!std::isfinite(h)) return false;
    win = CapGpuWindow((float)win.nx, (float)win.ny, (float)win.nz);
    auto s = std::make_unique<Impl>();
    if (!s->prog.load("resources/compute/ipbf_gpu.comp")) return false;
    s->win = win;
    s->n = (int)std::min(pos.size(), (size_t)kGpuMaxParticles);
    const int cx = win.nx * 2, cy = win.ny * 2, cz = win.nz * 2;
    s->cells = cx * cy * cz;

    // the constants the CPU solver derives from its kernels and wall model
    Solver ref(Domain{});
    float wall[257][2];
    for (int t = 0; t <= 256; ++t) wall[t][0] = ref.wallRhoAt(kRadius * t / 256.f, &wall[t][1]);
    const float rhoRest = ref.restDensity(), gradScale = kMass / rhoRest;
    double hRef = 0;
    for (int z = -2; z <= 2; ++z)
        for (int y = -2; y <= 2; ++y)
            for (int x = -2; x <= 2; ++x) {
                const Vec3 d{ x * kSpacing, y * kSpacing, z * kSpacing };
                const Vec3 g = KernelGradW(d, dot(d, d)) * gradScale;
                hRef += dot(g, g);
            }

    std::vector<float> p((size_t)s->n * 4), zero((size_t)s->n * 4, 0.f);
    for (int i = 0; i < s->n; ++i) {
        p[i * 4] = pos[i].x; p[i * 4 + 1] = pos[i].y; p[i * 4 + 2] = pos[i].z;
        p[i * 4 + 3] = 1.f; // seeded at rest: calm (SolverConfig::calmInit)
        zero[i * 4 + 3] = 1.f;
    }
    {
        GpuMemTag tag("gpu water");
        const unsigned vec4s = (unsigned)s->n * 16u;
        for (int i = kP; i <= kXs; ++i) s->buf[i].create(vec4s);
        s->buf[kCount].create((unsigned)s->cells * 4u);
        s->buf[kStart].create((unsigned)s->cells * 4u);
        s->buf[kBlockSum].create((unsigned)((s->cells + 255) / 256) * 4u);
        s->buf[kCellOf].create((unsigned)s->n * 4u);
        s->buf[kHf].create((unsigned)(hf.h.size() * sizeof(float)), hf.h.data(), false);
        s->buf[kWall].create(sizeof wall, wall, false);
        const uint32_t noStats[8] = {};
        s->buf[kStat].create(sizeof noStats, noStats);
        for (Impl::Slot& r : s->ring) {
            glGenBuffers(1, &r.buf);
            glBindBuffer(GL_COPY_WRITE_BUFFER, r.buf);
            glBufferData(GL_COPY_WRITE_BUFFER, 16, nullptr, GL_STREAM_READ);
        }
        glBindBuffer(GL_COPY_WRITE_BUFFER, 0);
    }
    s->buf[kP].upload(p.data(), (unsigned)s->n * 16u);
    s->buf[kV].upload(zero.data(), (unsigned)s->n * 16u);
    s->buf[kX0].upload(p.data(), (unsigned)s->n * 16u);

    const ComputeProgram& c = s->prog;
    c.use();
    c.setInt("uCount", s->n);
    const int cellsV[3] = { cx, cy, cz }, hfN[2] = { hf.nx, hf.ny };
    glUniform3iv(c.uniform("uCells"), 1, cellsV);
    glUniform2iv(c.uniform("uHfN"), 1, hfN);
    c.setVec3("uSize", (float)win.nx, (float)win.ny, (float)win.nz);
    c.setFloat("uHfCell", hf.cell);
    c.setFloat("uDt", kDt);
    c.setFloat("uRhoRest", rhoRest);
    c.setFloat("uHRef", (float)hRef);
    p_ = std::move(s);
    return true;
}

void GpuSolver::Step(bool stats) {
    if (!p_) return;
    Impl& s = *p_;
    s.prog.use();
    s.prog.setInt("uControl", control);
    for (int i = 0; i < kBuffers; ++i) s.buf[i].bind(i);
    const int blocks = (s.cells + 255) / 256;
    const auto done = [&](GpuPhase ph) { if (mark) mark(ph); };
    done(kGpuStart);
    s.Run(0, s.cells);
    s.Run(1, s.n);
    s.Run(2, blocks);
    s.Run(3, 1);
    s.Run(4, blocks);
    s.Run(5, s.n);
    s.Swap(kP, kPn);
    s.Swap(kV, kVn);
    s.Swap(kX0, kX0n);
    done(kGpuGrid); // clear, predict (with its terrain projection), prefix sum, sort
    constexpr int kIterations = 2;
    for (int it = 0; it < kIterations; ++it) {
        s.Run(6, s.n);
        done(kGpuDensity);
        s.prog.setInt("uLast", it == kIterations - 1);
        s.Run(7, s.n);
        s.Swap(kP, kPn);
        done(kGpuSolve);
    }
    s.Run(8, s.n);
    done(kGpuVelocity);
    s.Run(9, s.n);
    s.Swap(kV, kVn);
    done(kGpuXsph);
    glUseProgram(0);
    if (stats) QueueStats();
}

void GpuSolver::QueueStats() {
    if (!p_ || p_->used >= kRing) return; // a full ring: this step's stats are skipped, never waited for
    Impl& s = *p_;
    s.prog.use();
    s.prog.setInt("uControl", control);
    for (int i = 0; i < kBuffers; ++i) s.buf[i].bind(i);
    s.Run(10, s.n);
    Impl::Slot& r = s.ring[(s.head + s.used) % kRing];
    glBindBuffer(GL_COPY_READ_BUFFER, s.buf[kStat].id);
    glBindBuffer(GL_COPY_WRITE_BUFFER, r.buf);
    glCopyBufferSubData(GL_COPY_READ_BUFFER, GL_COPY_WRITE_BUFFER, 0, 0, 16);
    glBindBuffer(GL_COPY_READ_BUFFER, 0);
    glBindBuffer(GL_COPY_WRITE_BUFFER, 0);
    r.fence = glFenceSync(GL_SYNC_GPU_COMMANDS_COMPLETE, 0);
    r.n = s.n;
    if (r.fence) ++s.used;
    glFlush();
    glUseProgram(0);
}

bool GpuSolver::PollStats(GpuStats& out, bool wait) {
    if (!p_ || p_->used == 0) return false;
    Impl::Slot& r = p_->ring[p_->head];
    const GLenum w = glClientWaitSync(r.fence, wait ? GL_SYNC_FLUSH_COMMANDS_BIT : 0, wait ? 1000000000ull : 0);
    if (w != GL_ALREADY_SIGNALED && w != GL_CONDITION_SATISFIED) return false;
    uint32_t raw[4] = {};
    glBindBuffer(GL_COPY_READ_BUFFER, r.buf);
    glGetBufferSubData(GL_COPY_READ_BUFFER, 0, sizeof raw, raw);
    glBindBuffer(GL_COPY_READ_BUFFER, 0);
    glDeleteSync(r.fence);
    r.fence = nullptr;
    p_->head = (p_->head + 1) % kRing;
    --p_->used;
    float v2;
    memcpy(&v2, &raw[0], 4);
    out = { std::sqrt(v2), (float)raw[3] / 256.f / (float)r.n, raw[1], raw[2] };
    return true;
}

void GpuSolver::Load(int groups) {
    if (!p_) return;
    Impl& s = *p_;
    s.prog.use();
    for (int i = 0; i < kBuffers; ++i) s.buf[i].bind(i);
    s.prog.setInt("uPass", 11);
    s.prog.dispatch((unsigned)groups);
    glUseProgram(0);
}

std::vector<Vec3> GpuSolver::Download() const {
    std::vector<Vec3> out;
    if (!p_) return out;
    std::vector<float> p((size_t)p_->n * 4);
    p_->buf[kP].download(p.data(), (unsigned)p_->n * 16u);
    out.reserve(p_->n);
    for (int i = 0; i < p_->n; ++i) out.push_back({ p[i * 4], p[i * 4 + 1], p[i * 4 + 2] });
    return out;
}

int GpuWater_Bench(const std::function<float(float, float)>& ground, float seconds, bool cpuReference) {
    if (!GpuWater_Enabled()) { printf("bench: gpu water: off (set RAYLIBGAME_GPU_WATER=1) -> FAIL\n"); return 1; }
    if (!Compute_Available()) { printf("bench: gpu water: no compute shaders -> FAIL\n"); return 1; }
    // the flattest 20 x 20 m land patch within 200 m of the start (a pool can only rest where the walls or a basin hold it)
    constexpr int kW = 20;
    float bx = 0, by = 0, bestRange = 1e30f;
    for (float y = -200; y <= 200; y += 10)
        for (float x = -200; x <= 200; x += 10) {
            float lo = 1e30f, hi = -1e30f;
            for (int j = 0; j <= kW; j += 4)
                for (int i = 0; i <= kW; i += 4) { const float h = ground(x + i, y + j); lo = std::min(lo, h); hi = std::max(hi, h); }
            if (lo > 0.5f && hi - lo < bestRange) { bestRange = hi - lo; bx = x; by = y; }
        }
    if (bestRange > 1e29f) { printf("bench: gpu water: no land near the start -> FAIL\n"); return 1; }
    Heightfield hf;
    hf.nx = hf.ny = kW * 2 + 1;
    hf.cell = 0.5f;
    float lo = 1e30f, hi = -1e30f;
    for (int j = 0; j < hf.ny; ++j)
        for (int i = 0; i < hf.nx; ++i) {
            const float h = ground(bx + i * hf.cell, by + j * hf.cell);
            hf.h.push_back(h);
            lo = std::min(lo, h);
            hi = std::max(hi, h);
        }
    for (float& h : hf.h) h -= lo - 0.5f;
    // MakeBlob32k's block (10 x 10 x 5 m), 1 m above the highest ground under it
    float under = 0;
    for (float y = 5; y <= 15; y += 0.5f)
        for (float x = 5; x <= 15; x += 0.5f) under = std::max(under, hf.height(x, y));
    std::vector<Vec3> pos;
    pos.reserve(32000);
    for (int k = 0; k < 20; ++k)
        for (int j = 0; j < 40; ++j)
            for (int i = 0; i < 40; ++i)
                pos.push_back({ 5.f + (i + 0.5f) * kSpacing, 5.f + (j + 0.5f) * kSpacing, under + 1.f + (k + 0.5f) * kSpacing });
    const GpuWindow win = CapGpuWindow((float)kW, (float)kW, under + 8.f);
    const int ticks = std::max(80, (int)(std::min(seconds, 120.f) * 40.f));
    printf("bench: gpu water: %s, %s\n", (const char*)glGetString(GL_RENDERER), (const char*)glGetString(GL_VERSION));
    const Nvml nvml;
    if (nvml.ok()) printf("bench: gpu water: clocks from NVML device 0 of %u (%s), read right after each tick\n", nvml.devices(), nvml.name());
    std::vector<Tick> part, ctrl;
    bool steady = true, restOk = true;
    int groups = 0;
    for (int run = 0; run < 6; ++run) { // particles, control, particles, control, ...
        const bool control = run % 2 != 0;
        GpuSolver s;
        if (!s.Init(win, hf, pos)) { printf("bench: gpu water: init failed -> FAIL\n"); return 1; }
        s.control = control;
        if (run == 0) {
            printf("bench: gpu water: %d particles, window %dx%dx%d m at %.0f,%.0f from the start, ground range %.2f m, %d ticks of 25 ms per run (steps of 1/60 s: 1,2,1,2), runs 1,3,5 particles, 2,4,6 control\n",
                   s.count(), win.nx, win.ny, win.nz, bx, by, hi - lo, ticks);
            groups = CalibrateLoad(s);
        }
        steady = WaitSteadyClock(s, nvml, groups, run + 1) && steady;
        float restMax = 0;
        double settledSince = -1;
        uint32_t nans = 0;
        const auto after = [&](int t, const GpuStats& st) {
            nans = st.nanResets;
            if (t >= ticks - 40) restMax = std::max(restMax, st.vMax);
            if (st.vMax >= 0.05f) settledSince = -1;
            else if (settledSince < 0) settledSince = (t + 1) * 0.025;
        };
        if (!RunTicks(s, nvml, groups, run + 1, ticks, control ? ctrl : part, after)) { printf("bench: gpu water: stats readback failed -> FAIL\n"); return 1; }
        if (!control) {
            const ContactGapStats gap = ContactGap(s.Download(), MakeHeightfieldSdf(hf), 0.5f, 0.f, (float)kW, (float)win.nz, kSpacing);
            printf("bench: gpu water: run %d resting: max speed over the last 1 s %.4f m/s; under 5 cm/s from t = %.1f s; NaN resets %u; contact gap median %.3f m p95 %.3f m\n",
                   run + 1, restMax, settledSince, nans, gap.median, gap.p95);
            restOk = restOk && restMax < 0.05f;
        }
        fflush(stdout);
    }
    Classify(part);
    Classify(ctrl);
    PrintSlow("particles", part);
    PrintSlow("control", ctrl);
    Summarise("particles", part, nvml);
    Summarise("control", ctrl, nvml);
    if (cpuReference) { // the CPU solver on the same window, ground and block: is a restless pool the port's or the method's?
        Domain d;
        d.nx = win.nx; d.ny = win.ny; d.nz = win.nz;
        d.sdf = MakeHeightfieldSdf(hf);
        JobSystem jobs(6);
        Solver cpu(d);
        cpu.setJobs(&jobs);
        for (const Vec3& p : pos) cpu.add(p, { 0, 0, 0 });
        const int steps = (int)(ticks * 0.025f / kDt);
        for (int k = 0; k < steps; ++k) {
            cpu.step();
            if ((k + 1) % 300 != 0 && k + 1 != steps) continue;
            float v2 = 0, z = 0;
            int over = 0;
            for (const Vec3& v : cpu.velocities()) { v2 = std::max(v2, dot(v, v)); over += dot(v, v) >= 0.05f * 0.05f; }
            for (const Vec3& p : cpu.positions()) z += p.z;
            printf("bench: gpu water: CPU reference t %5.1f s: max %.3f m/s, %d over 5 cm/s, mean height %.3f m\n", (k + 1) * kDt,
                   std::sqrt(v2), over, z / cpu.count());
            fflush(stdout);
        }
    }
    printf("bench: gpu water: rest gate (< 5 cm/s, all three particle runs) %s\n", restOk ? "PASS" : "FAIL");
    Verdict(part, ctrl, steady);
    return 0; // the run measured: a failed gate is the line above, not an exit code (the GPU job runner reads 1 as a crash)
}

} // namespace Ipbf

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#include <cstdlib>

namespace {
using namespace Ipbf;
void SetSwitch(const char* v) {
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_GPU_WATER", v);
#else
    if (*v) setenv("RAYLIBGAME_GPU_WATER", v, 1);
    else unsetenv("RAYLIBGAME_GPU_WATER");
#endif
}

TEST(IpbfGpu, OffByDefaultAndTouchesNoGL) { // no GL context in unit tests: a GL call would crash
    SetSwitch("");
    EXPECT_FALSE(GpuWater_Enabled());
    Heightfield hf;
    hf.nx = hf.ny = 2;
    hf.h.assign(4, 0.f);
    GpuSolver s;
    EXPECT_FALSE(s.Init({ 4, 4, 4 }, hf, { { 1, 1, 1 } }));
    EXPECT_EQ(s.count(), 0);
    s.Step(true);
    GpuStats st;
    EXPECT_FALSE(s.PollStats(st));
    EXPECT_TRUE(s.Download().empty());
    SetSwitch("1");
    EXPECT_TRUE(GpuWater_Enabled());
    SetSwitch("");
}

TEST(IpbfGpu, WindowIsCapped) {
    const GpuWindow big = CapGpuWindow(1600.f, 1e30f, 500.f);
    EXPECT_EQ(big.nx, 48);
    EXPECT_EQ(big.ny, 48);
    EXPECT_EQ(big.nz, 24);
    const GpuWindow bad = CapGpuWindow(std::nanf(""), -5.f, 7.2f);
    EXPECT_EQ(bad.nx, 2);
    EXPECT_EQ(bad.ny, 2);
    EXPECT_EQ(bad.nz, 8);
}
} // namespace
#endif
