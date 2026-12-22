#include "ipbf_gpu.h"

#include "envflag.h"
#include "gpucompute.h"
#include "gpumem.h"
#include "ipbf_solver.h"
#include "jobsystem.h"
#include "utils/logger.h"

#include "external/glad.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <utility>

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
        const uint32_t noStats[4] = {};
        s->buf[kStat].create(16u, noStats);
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
    for (int i = 0; i < kBuffers; ++i) s.buf[i].bind(i);
    const int blocks = (s.cells + 255) / 256;
    s.Run(0, s.cells);
    s.Run(1, s.n);
    s.Run(2, blocks);
    s.Run(3, 1);
    s.Run(4, blocks);
    s.Run(5, s.n);
    s.Swap(kP, kPn);
    s.Swap(kV, kVn);
    s.Swap(kX0, kX0n);
    constexpr int kIterations = 2;
    for (int it = 0; it < kIterations; ++it) {
        s.Run(6, s.n);
        s.prog.setInt("uLast", it == kIterations - 1);
        s.Run(7, s.n);
        s.Swap(kP, kPn);
    }
    s.Run(8, s.n);
    s.Run(9, s.n);
    s.Swap(kV, kVn);
    if (stats && s.used < kRing) { // a full ring: this step's stats are skipped, never waited for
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
    }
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
    GpuSolver s;
    if (!s.Init(win, hf, pos)) { printf("bench: gpu water: init failed -> FAIL\n"); return 1; }

    const int ticks = std::max(80, (int)(std::min(seconds, 120.f) * 40.f));
    printf("bench: gpu water: %s, %s\n", (const char*)glGetString(GL_RENDERER), (const char*)glGetString(GL_VERSION));
    printf("bench: gpu water: %d particles, window %dx%dx%d m at %.0f,%.0f from the start, ground range %.2f m, %d ticks of 25 ms (steps of 1/60 s: 1,2,1,2)\n",
           s.count(), win.nx, win.ny, win.nz, bx, by, hi - lo, ticks);
    GLuint query = 0;
    glGenQueries(1, &query);
    constexpr int kWarmup = 8; // ticks left out: the first dispatches allocate
    std::vector<double> ms;
    std::vector<float> vmax;
    std::vector<std::pair<int, uint32_t>> ran; // per tick: steps, particles over 5 cm/s after it
    double acc = 0, warmupWorst = 0, settledSince = -1;
    GpuStats st;
    uint32_t nans = 0;
    for (int t = 0; t < ticks; ++t) {
        acc += 0.025 / kDt;
        const int steps = (int)(acc + 1e-6);
        acc -= steps;
        glBeginQuery(GL_TIME_ELAPSED, query);
        for (int k = 0; k < steps; ++k) s.Step(k == steps - 1);
        glEndQuery(GL_TIME_ELAPSED);
        GLuint64 ns = 0;
        glGetQueryObjectui64v(query, GL_QUERY_RESULT, &ns); // one tick in flight: each is measured alone
        const double m = (double)ns / 1e6;
        if (t < kWarmup) warmupWorst = std::max(warmupWorst, m);
        else ms.push_back(m);
        if (!s.PollStats(st, true)) { printf("bench: gpu water: stats readback failed -> FAIL\n"); glDeleteQueries(1, &query); return 1; }
        nans = st.nanResets;
        vmax.push_back(st.vMax);
        ran.push_back({ steps, st.over5cm });
        if (st.vMax >= 0.05f) settledSince = -1;
        else if (settledSince < 0) settledSince = (t + 1) * 0.025;
        if ((t + 1) % 200 == 0)
            printf("bench: gpu water: t %5.1f s: max %.3f m/s, %u over 5 cm/s, mean height %.3f m\n", (t + 1) * 0.025, st.vMax, st.over5cm, st.meanZ);
    }
    glDeleteQueries(1, &query);
    std::vector<double> sorted = ms;
    std::sort(sorted.begin(), sorted.end());
    double sum = 0;
    for (double m : ms) sum += m;
    const double mean = sum / ms.size(), worst = sorted.back();
    float restMax = 0;
    for (size_t i = vmax.size() - 40; i < vmax.size(); ++i) restMax = std::max(restMax, vmax[i]);
    const std::vector<Vec3> end = s.Download();
    const ContactGapStats gap = ContactGap(end, MakeHeightfieldSdf(hf), 0.5f, 0.f, (float)kW, (float)win.nz, kSpacing);
    printf("bench: gpu water: GPU ms per tick: mean %.3f, p50 %.3f, p99 %.3f, worst %.3f (warm-up worst %.3f, %zu ticks)\n",
           mean, sorted[sorted.size() / 2], sorted[sorted.size() * 99 / 100], worst, warmupWorst, ms.size());
    printf("bench: gpu water: resting: max speed over the last 1 s %.4f m/s; under 5 cm/s from t = %.1f s; NaN resets %u; contact gap median %.3f m p95 %.3f m\n",
           restMax, settledSince, nans, gap.median, gap.p95);
    size_t over2 = 0, over3 = 0;
    size_t first3 = 0, last3 = 0; // tick numbers from 0, warm-up included
    for (size_t i = 0; i < ms.size(); ++i) {
        over2 += ms[i] > 2.0;
        if (ms[i] <= 3.0) continue;
        if (!over3++) first3 = i + kWarmup;
        last3 = i + kWarmup;
    }
    const size_t w = (size_t)(std::max_element(ms.begin(), ms.end()) - ms.begin()) + kWarmup;
    printf("bench: gpu water: worst tick: #%zu (t %.3f s), ran %d step(s) of 1/60 s (grid sort, 2 solver iterations, velocity update) and one stats pass with its readback copy; %d particles, after it max %.3f m/s, %u over 5 cm/s\n",
           w, (w + 1) * 0.025, ran[w].first, s.count(), vmax[w], ran[w].second);
    size_t two = 0;
    for (size_t i = kWarmup; i < ran.size(); ++i) two += ms[i - kWarmup] > 3.0 && ran[i].first == 2;
    if (over3) printf("bench: gpu water: ticks over 3 ms: first #%zu, last #%zu, %zu of %zu ran 2 steps\n", first3, last3, two, over3);
    printf("bench: gpu water: ticks over 2 ms: %zu, over 3 ms: %zu (a shared card preempts: judge the worst on a quiet one)\n", over2, over3);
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
    const bool timeOk = mean <= 1.5 && worst <= 2.0, restOk = restMax < 0.05f;
    printf("bench: gpu water: time gate (mean <= 1.5 ms, worst <= 2 ms) %s%s; rest gate (< 5 cm/s) %s -> %s\n", timeOk ? "PASS" : "FAIL",
           worst > 3.0 ? " (above 3 ms: stop and report)" : "", restOk ? "PASS" : "FAIL", timeOk && restOk ? "PASS" : "FAIL");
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
