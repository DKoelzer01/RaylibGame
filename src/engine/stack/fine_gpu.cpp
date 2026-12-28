// (#2516, board 14080) TRIAL: the steps of the 10 m pass (fine_erosion.h) on the graphics card. The shaders are
// resources/compute/stack_fine_*.comp.
#ifdef STACKGPU // a program of its own (--target stackgpu); nothing of it is in the game
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <set>
#include <raylib.h>
#include "external/glad.h"
#include "../gpucompute.h"
#include "fine_erosion.h"
#include "stacks.h"
#include "tool.h"

namespace stack {
namespace {

// The buffers' numbers in the shaders.
enum Slot { kSettings = 0, kAt, kLinks, kZ, kUnitOf, kLo, kStand, kCreep, kHard, kFill, kFlow, kArea, kOwn, kGivers, kOrder, kLevels, kUnits, kPull, kLen, kWt, kRock, kBedHard, kBedSum, kCreepAt, kWrong, kUp, kTop, kDig, kRim, kNext, kSlots };
enum Pass { kHardness, kRoute, kSprings, kRain, kTotal, kMissing, kReady, kCut, kSpread, kCorner, kDigs, kSweep, kEmpty, kCutShift, kPasses };
const char* const kPassName[kPasses] = { "hardness", "route", "springs", "rain", "total", "missing", "ready", "cut", "spread", "corner", "dig", "sweep", "empty", "cutshift" };
int place = 0; // PROBE 4: 1 = glBufferStorage with no flags at all, written and read through small buffers of their own

struct Level { uint32_t x, y, z, count, base; };
struct UnitSums { uint32_t sum[2], gave[2]; int64_t start, before, weight, back; };
struct Card {
    static constexpr int kMost = 400; // levels a step; ways were 257 nodes at most (stage 0). More: the run is refused, not wrong
    ComputeProgram pass[kPasses]; GLuint buf[kSlots] = {}, fresh = 0; int64_t bytes = 0;
    double spent[kPasses] = {}; bool each = false; // each: every pass timed by itself, with a wait after it

    ~Card() { glDeleteBuffers(kSlots, buf); glDeleteBuffers(1, &fresh); for (ComputeProgram& p : pass) if (p.id) p.unload(); }
    bool shaders() { for (int k = 0; k < kPasses; ++k) if (!pass[k].load(std::string("resources/compute/stack_fine_") + kPassName[k] + ".comp")) { printf("GPUFINE: %s does not compile\n", kPassName[k]); return false; } return true; }
    void make(GLuint& id, size_t size, const void* data) {
        if (!id) glGenBuffers(1, &id);
        glBindBuffer(GL_SHADER_STORAGE_BUFFER, id); bytes += (int64_t)size;
        if (place) glBufferStorage(GL_SHADER_STORAGE_BUFFER, (GLsizeiptr)size, data, 0); else glBufferData(GL_SHADER_STORAGE_BUFFER, (GLsizeiptr)size, data, GL_DYNAMIC_COPY);
    }
    template <class T> void send(Slot s, const std::vector<T>& v) { make(buf[s], v.size() * sizeof(T), v.data()); }
    void put(Slot s, const void* data, size_t size) {
        if (!place) { glBindBuffer(GL_SHADER_STORAGE_BUFFER, buf[s]); glBufferSubData(GL_SHADER_STORAGE_BUFFER, 0, (GLsizeiptr)size, data); return; }
        GLuint q; glGenBuffers(1, &q); glBindBuffer(GL_COPY_READ_BUFFER, q); glBufferData(GL_COPY_READ_BUFFER, (GLsizeiptr)size, data, GL_STREAM_DRAW);
        glBindBuffer(GL_COPY_WRITE_BUFFER, buf[s]); glCopyBufferSubData(GL_COPY_READ_BUFFER, GL_COPY_WRITE_BUFFER, 0, 0, (GLsizeiptr)size); glDeleteBuffers(1, &q);
    }
    void fillWith(Slot s, int32_t v) { glBindBuffer(GL_SHADER_STORAGE_BUFFER, buf[s]); glClearBufferData(GL_SHADER_STORAGE_BUFFER, GL_R32I, GL_RED_INTEGER, GL_INT, &v); }
    template <class T> std::vector<T> read(Slot s, size_t n) { std::vector<T> v(n); glMemoryBarrier(GL_BUFFER_UPDATE_BARRIER_BIT);
        if (place) {
            const GLsizeiptr size = (GLsizeiptr)(n * sizeof(T)); GLuint q; glGenBuffers(1, &q); glBindBuffer(GL_COPY_WRITE_BUFFER, q); glBufferData(GL_COPY_WRITE_BUFFER, size, nullptr, GL_STREAM_READ);
            glBindBuffer(GL_COPY_READ_BUFFER, buf[s]); glCopyBufferSubData(GL_COPY_READ_BUFFER, GL_COPY_WRITE_BUFFER, 0, 0, size); glGetBufferSubData(GL_COPY_WRITE_BUFFER, 0, size, v.data()); glDeleteBuffers(1, &q); return v;
        }
        glBindBuffer(GL_SHADER_STORAGE_BUFFER, buf[s]); glGetBufferSubData(GL_SHADER_STORAGE_BUFFER, 0, (GLsizeiptr)(n * sizeof(T)), v.data()); return v; }
    static void wait() { glMemoryBarrier(GL_SHADER_STORAGE_BARRIER_BIT | GL_COMMAND_BARRIER_BIT); }
};

// PROBE (board 14122): what one pass's dispatches take: issue = until the last call returned, wall = until the card was done,
// card = the driver's own timer (GL_TIME_ELAPSED).
struct Meter {
    double issue = 0, wall = 0, card = 0; GLuint q = 0;
    template <class F> void take(F&& run) {
        if (!q) glGenQueries(1, &q);
        glFinish(); const double t0 = FineErosion::now(); glBeginQuery(GL_TIME_ELAPSED, q); run(); glEndQuery(GL_TIME_ELAPSED); issue += FineErosion::now() - t0;
        glFinish(); wall += FineErosion::now() - t0; GLuint64 ns = 0; glGetQueryObjectui64v(q, GL_QUERY_RESULT, &ns); card += ns / 1e9;
    }
};
// Time of each level against its nodes: a time stamp after each level.
struct Stamps {
    static constexpr int kBins = 7; const uint32_t top[kBins] = { 100, 1000, 4000, 16000, 64000, 256000, UINT32_MAX };
    std::vector<GLuint> q; double n[kBins] = {}, nodes[kBins] = {}, ns[kBins] = {}, S = 0, X = 0, Y = 0, XX = 0, XY = 0;
    void start() { if (q.empty()) { q.resize(402); glGenQueries(402, q.data()); } glFinish(); glQueryCounter(q[0], GL_TIMESTAMP); }
    void mark(int k) { glQueryCounter(q[(size_t)k + 1], GL_TIMESTAMP); }
    void take(const std::vector<uint32_t>& count) {
        glFinish(); GLuint64 was = 0, is = 0; glGetQueryObjectui64v(q[0], GL_QUERY_RESULT, &was);
        for (size_t k = 0; k < count.size(); ++k, was = is) {
            glGetQueryObjectui64v(q[k + 1], GL_QUERY_RESULT, &is); const double x = count[k], y = (double)(is - was);
            int b = 0; while (count[k] > top[b]) ++b;
            ++n[b]; nodes[b] += x; ns[b] += y; ++S; X += x; Y += y; XX += x * x; XY += x * y;
        }
    }
    void print(const char* what) const {
        const double per = (S * XY - X * Y) / std::max(1.0, S * XX - X * X); printf("GPUDIAG place %d: 3 %s by level, card s %.3f; straight line: %.1f us a level + %.2f ns a node\n", place, what, Y / 1e9, (Y - per * X) / S / 1e3, per);
        for (int b = 0; b < kBins; ++b) if (n[b] > 0) printf("GPUDIAG place %d: 3 %s, levels up to %u nodes: %.0f levels, mean %.0f nodes, %.1f us a level, %.2f ns a node\n", place, what, top[b], n[b], nodes[b] / n[b], ns[b] / n[b] / 1e3, ns[b] / std::max(1.0, nodes[b]));
    }
};

struct Steps { // one run of all steps
    const FineErosion& m; const FineTrace& t; Card& c; size_t window; std::vector<UnitSums> sums; GLuint groups = 0;

    void bind() { for (int s = 0; s < kSlots; ++s) glBindBufferBase(GL_SHADER_STORAGE_BUFFER, (GLuint)s, c.buf[s]); glBindBuffer(GL_DISPATCH_INDIRECT_BUFFER, c.buf[kLevels]); }
    void reset() {
        c.put(kZ, t.z0.data(), window * 4); c.put(kNext, t.z0.data(), window * 4); c.put(kUnits, sums.data(), sums.size() * sizeof(UnitSums));
        c.fillWith(kLo, 0); c.fillWith(kFlow, 0); c.fillWith(kDig, INT32_MAX); c.fillWith(kWrong, 0); bind(); Card::wait();
        const GLuint parts = (GLuint)((window + 127) / 128); glUseProgram(c.pass[kSpread].id); glUniform1ui(1, 1);
        for (GLuint k = 0; k < parts; k += 60000) { glUniform1i(0, (GLint)k); glDispatchCompute(std::min<GLuint>(60000, parts - k), 1, 1); }
        glUniform1ui(1, 0); Card::wait(); glFinish();
    }
    Meter *mRain = nullptr, *mCut = nullptr, *mEmpty = nullptr; Stamps *sRain = nullptr, *sCut = nullptr; Pass cut = kCut; double readBack = 0; // PROBE
    template <class F> static void meter(Meter* q, F&& run) { if (q) q->take(run); else run(); }
    template <class F> void go(Pass p, int step, F&& run) {
        const double t0 = c.each ? FineErosion::now() : 0;
        glUseProgram(c.pass[p].id); glUniform1i(0, step); run();
        if (c.each) { glFinish(); c.spent[p] += FineErosion::now() - t0; }
    }
    void all(Pass p, int step, GLuint n) { go(p, step, [&] { glDispatchCompute(n, 1, 1); Card::wait(); }); }
    // Route and rain. The levels' sizes are the card's to find out, and a dispatch that asks the card for its size is dear (55 us
    // against the few of a plain one): so a step's dispatches are as large as the last step's levels were and some more. Then
    // the true sizes are read; where a level was larger than its dispatch, the step's rain is done again the dear way.
    std::vector<Level> now; std::vector<GLuint> room; int last = 0, again = 0; uint32_t left = 0;
    void rain(int step) {
        for (int dear = room.empty(); dear < 2; ++dear) {
            glBindBuffer(GL_COPY_READ_BUFFER, c.fresh); glBindBuffer(GL_COPY_WRITE_BUFFER, c.buf[kLevels]);
            glCopyBufferSubData(GL_COPY_READ_BUFFER, GL_COPY_WRITE_BUFFER, 0, 0, (GLsizeiptr)((Card::kMost + 1) * sizeof(Level)));
            all(kRoute, step, groups); all(kSprings, step, groups);
            go(kRain, step, [&] {
                if (sRain && !dear) sRain->start();
                meter(dear ? nullptr : mRain, [&] { for (int l = 0; l < (dear ? Card::kMost : (int)room.size()); ++l) {
                    glUniform1ui(1, (GLuint)l);
                    if (dear) { glDispatchComputeIndirect((GLintptr)(l * sizeof(Level))); Card::wait(); } else { glDispatchCompute(room[(size_t)l], 1, 1); glMemoryBarrier(GL_SHADER_STORAGE_BARRIER_BIT); }
                    if (sRain && !dear) sRain->mark(l);
                } });
                const double t0 = FineErosion::now(); now = c.read<Level>(kLevels, Card::kMost + 1); readBack += FineErosion::now() - t0;
                if (sRain && !dear) { std::vector<uint32_t> count; for (size_t l = 0; l < room.size(); ++l) count.push_back(now[l].count); sRain->take(count); }
            });
            bool whole = true; if (!dear) for (size_t l = 0; l < now.size(); ++l) whole &= now[l].count <= (l < room.size() ? room[l] * 128 : 0);
            last = 0; for (int l = 0; l < Card::kMost; ++l) if (now[(size_t)l].count) last = l;
            if (whole) break;
            ++again; c.fillWith(kFlow, 0); Card::wait();
        }
        left += now[Card::kMost].count; // what the last level left over: must be 0
        room.clear(); for (int l = 0; l < std::min(last + 24, Card::kMost); ++l) room.push_back((now[(size_t)l].count * 5 / 4 + 2000) / 128 + 1);
    }
    template <class Look> double run(int perStep, Look&& look) {
        reset(); room.clear(); again = 0; const double t0 = FineErosion::now();
        for (int step = 0; step < m.s.steps; ++step) {
            rain(step);
            look(step, "rain");
            all(kHardness, step, groups); look(step, "hardness");
            all(kTotal, step, groups); all(kMissing, step, (GLuint)(sums.size() + 127) / 128); all(kReady, step, groups);
            auto levels = [&] { for (int l = last, k = 0; l >= 0; --l, ++k) { glUniform1ui(1, (GLuint)l); glDispatchCompute((now[(size_t)l].count + 127) / 128, 1, 1); glMemoryBarrier(GL_SHADER_STORAGE_BARRIER_BIT); if (sCut) sCut->mark(k); } };
            if (mEmpty) go(kEmpty, step, [&] { mEmpty->take(levels); });
            go(cut, step, [&] {
                if (sCut) sCut->start();
                meter(mCut, levels);
                if (sCut) { std::vector<uint32_t> count; for (int l = last; l >= 0; --l) count.push_back(now[(size_t)l].count); sCut->take(count); }
            });
            all(kSpread, step, groups); look(step, "cut");
            all(kCorner, step, groups); all(kDigs, step, groups); look(step, "corner");
            all(kHardness, step, groups);
            for (int k = 0; k < perStep; ++k) { all(kSweep, step, groups); std::swap(c.buf[kZ], c.buf[kNext]); glBindBufferBase(GL_SHADER_STORAGE_BUFFER, kZ, c.buf[kZ]); glBindBufferBase(GL_SHADER_STORAGE_BUFFER, kNext, c.buf[kNext]); }
            look(step, "sweeps");
        }
        glFinish(); return FineErosion::now() - t0;
    }
};

// PROBE 4: what the driver says of the buffers' places, each text once.
std::set<std::string> said; const char* sayWhen = "set-up";
void Say(GLenum, GLenum type, GLuint id, GLenum, GLsizei, const GLchar* text, const void*) {
    if (id == 131185 && !strstr(text, "HOST") && !strstr(text, "SYSTEM") && !strstr(text, "DMA")) return; // "in VIDEO memory": the good case
    if (said.size() < 150 && said.insert(text).second) printf("GPUDIAG place %d: 4 driver, %s, type %x id %u: %s\n", place, sayWhen, type, id, text);
}
void Room(const char* when) { // GL_NVX_gpu_memory_info, KB: free now, evictions, evicted
    GLint free = -1, times = -1, out = -1; glGetIntegerv(0x9049, &free); glGetIntegerv(0x904A, &times); glGetIntegerv(0x904B, &out); while (glGetError() != GL_NO_ERROR) {}
    printf("GPUDIAG place %d: 4 card memory, %s: free %d MB, evictions %d, evicted %d MB\n", place, when, free / 1024, times, out / 1024);
}

int lookAt = -1, timedRuns = 3; bool allSame = false; int fallen = 0;

bool OnCard(const FineErosion& m, const FineTrace& t, FineTrace& out) {
    const FineSettings& s = m.s; const size_t window = (size_t)m.W * m.D; const int perStep = std::max(1, s.sweeps / std::max(1, s.steps));
    if (t.odd || s.river || s.hold || s.plain || s.wall || s.flat || s.split != 2 || s.rule < 2 || !s.cornerPass || !SweepField::Fits(s.bend, m.creepOf(0, 0, perStep * s.steps))) { printf("GPUFINE: these settings or units (%d) are not the card's\n", t.odd.load()); return false; }
    Card c; double t0 = FineErosion::now(); if (!c.shaders()) return false;
    printf("GPUFINE: card %s, driver %s; shaders %.2f s\n", (const char*)glGetString(GL_RENDERER), (const char*)glGetString(GL_VERSION), FineErosion::now() - t0);
    struct { uint32_t n, units, window; int32_t W, steps, cut, corner, bend, span, ease, tall; } set{ (uint32_t)t.n, (uint32_t)m.units.size(), (uint32_t)window, m.W, s.steps, s.cut, s.corner, s.bend, s.span, s.cap ? std::max(1, s.ease) : 0, Sequences::TALL * 1000 };
    Steps run{ m, t, c, window, std::vector<UnitSums>(m.units.size(), UnitSums{}), (GLuint)((t.n + 127) / 128), {}, {} };
    for (size_t a = 0; a < t.n; ++a) { run.sums[(size_t)t.unit[a]].start += t.z0[(size_t)t.at[a]]; run.sums[(size_t)t.unit[a]].weight += t.up[a]; }
    while (glGetError() != GL_NO_ERROR) {}
    said.clear(); sayWhen = "set-up"; GLint flags = 0; glGetIntegerv(GL_CONTEXT_FLAGS, &flags); printf("GPUDIAG place %d: debug context: %d\n", place, (flags & GL_CONTEXT_FLAG_DEBUG_BIT) ? 1 : 0);
    glEnable(GL_DEBUG_OUTPUT); glEnable(GL_DEBUG_OUTPUT_SYNCHRONOUS); glDebugMessageCallback(Say, nullptr); glDebugMessageControl(GL_DONT_CARE, GL_DONT_CARE, GL_DONT_CARE, 0, nullptr, GL_TRUE); Room("before the buffers");
    glFinish(); t0 = FineErosion::now();
    c.make(c.buf[kSettings], sizeof set, &set);
    c.send(kAt, t.at); c.send(kLinks, t.links); c.send(kUnitOf, t.unit); c.send(kOwn, t.own); c.send(kUp, t.up); c.send(kRim, t.rim); c.send(kRock, t.rock); c.send(kLen, t.len); c.send(kWt, t.wt); c.send(kTop, t.top); c.send(kZ, t.z0); c.send(kNext, t.z0); c.send(kUnits, run.sums);
    glFinish(); const double sent = FineErosion::now() - t0; const int64_t up = c.bytes;
    t0 = FineErosion::now(); c.send(kFill, t.fill); glFinish(); const double levels = FineErosion::now() - t0;
    for (const Slot q : { kLo, kStand, kCreep, kOrder, kDig }) c.make(c.buf[q], window * 4, nullptr);
    c.make(c.buf[kHard], t.n * 4, nullptr); c.make(c.buf[kFlow], window * 16, nullptr); c.make(c.buf[kPull], window * 32, nullptr); for (const Slot q : { kArea, kGivers }) c.make(c.buf[q], 16, nullptr); c.make(c.buf[kWrong], 16, nullptr);
    const Sequences& b = Beds(); std::vector<int32_t> hard, sum, creepAt(1201);
    for (int q = 0; q < Sequences::STEPS; ++q) { hard.insert(hard.end(), b.hard[q], b.hard[q] + Sequences::TALL); sum.insert(sum.end(), b.sum[q], b.sum[q] + Sequences::TALL + 1); }
    for (int v = 0; v <= 1200; ++v) creepAt[(size_t)v] = (int32_t)m.creepOf(v, 0, perStep * s.steps);
    c.send(kBedHard, hard); c.send(kBedSum, sum); c.send(kCreepAt, creepAt);
    const std::vector<Level> fresh(Card::kMost + 1, Level{ 0, 1, 1, 0, 0 }); c.send(kLevels, fresh); c.make(c.fresh, fresh.size() * sizeof(Level), fresh.data());
    if (const GLenum e = glGetError()) { printf("GPUFINE: the driver refuses the buffers (%x, %.0f MB)\n", e, c.bytes / 1e6); return false; }

    bool same = true;
    auto differ = [&](const char* what, const std::vector<int32_t>& is, const std::vector<int32_t>& want, bool byNode, int32_t mask = -1) {
        size_t bad = 0, first = 0; for (size_t a = t.n; a-- > 0;) { const size_t g = (size_t)t.at[a]; if ((is[byNode ? a : g] ^ want[g]) & mask) { ++bad; first = a; } }
        printf("GPUFINE: %s: %zu of %zu nodes differ", what, bad, t.n); if (bad) { const size_t g = (size_t)t.at[first]; printf("; first: node %zu, card %d, CPU %d", first, is[byNode ? first : g], want[g]); same = false; } printf("\n");
    };
    auto look = [&](int step, const char* what) {
        if (step != t.look || lookAt < 0) return; const std::string w(what);
        auto ground = [&](const std::vector<int32_t>& z, const std::vector<int32_t>& lo) { differ((w + ", height").c_str(), c.read<int32_t>(kZ, window), z, false); differ((w + ", loose").c_str(), c.read<int32_t>(kLo, window), lo, false); };
        if (w == "rain") {
            const std::vector<uint32_t> f = c.read<uint32_t>(kFlow, window * 4); std::vector<int32_t> way(window); std::vector<int64_t> a(window);
            for (size_t g = 0; g < window; ++g) { way[g] = (int32_t)f[g * 4 + 3]; a[g] = (int64_t)(f[g * 4] | (uint64_t)f[g * 4 + 1] << 32); }
            differ("route", way, t.flow, false, 0x7ffff);
            size_t bad = 0; for (const int32_t g : t.at) bad += a[(size_t)g] != t.area[(size_t)g]; printf("GPUFINE: rain: %zu of %zu nodes differ\n", bad, t.n); same &= !bad;
        }
        else if (w == "hardness") differ("hardness", c.read<int32_t>(kHard, t.n), t.hard, true);
        else if (w == "cut") ground(t.cutZ, t.cutLo);
        else if (w == "corner") ground(t.digZ, t.digLo);
        else ground(t.sweepZ, t.sweepLo);
    };
    if (lookAt >= 0) { printf("GPUFINE: step %d, pass by pass\n", t.look); run.run(perStep, look); }
    auto none = [](int, const char*) {};
    printf("GPUDIAG place %d: buffers:", place); for (int q = 0; q < kSlots; ++q) printf(" %d=%u", q, c.buf[q]); printf(" (slot=name)\n");
    sayWhen = "first run"; run.run(perStep, none); // warm-up
    Room("after the first run"); glDisable(GL_DEBUG_OUTPUT_SYNCHRONOUS); glDisable(GL_DEBUG_OUTPUT);
    std::string times; double least = 1e9, sumT = 0; char line[64];
    for (int k = 0; k < timedRuns; ++k) { const double v = run.run(perStep, none); least = std::min(least, v); sumT += v; snprintf(line, sizeof line, " %.3f", v); times += line; }
    t0 = FineErosion::now(); out.z = c.read<int32_t>(kZ, window); out.lo = c.read<int32_t>(kLo, window); const double back = FineErosion::now() - t0;
    const std::vector<int32_t> wrong = c.read<int32_t>(kWrong, 4);
    printf("GPUFINE: %zu nodes, %zu units, %.0f MB on the card; the chain, s, each run:%s, mean %.3f; NOT in it: inputs up (%.0f MB) %.3f, the flood's levels from the CPU up %.3f, height and loose back %.3f\n", t.n, m.units.size(), c.bytes / 1e6, times.c_str(), sumT / std::max(1, timedRuns), up / 1e6, sent, levels, back);
    differ("after all steps, height", out.z, t.z, false); differ("after all steps, loose", out.lo, t.lo, false);
    printf("GPUFINE: out of the card's range: rock %d, rise %d, pull %d; nodes past level %d: %u; rains done again in a run: %d; levels of the last step: %d; driver error %x\n", wrong[0], wrong[1], wrong[2], Card::kMost, run.left, run.again, run.last + 1, glGetError());
    {
        Meter rain, cut, empty, shift; Stamps byRain, byCut; auto line = [&](const char* what, const Meter& q) { printf("GPUDIAG place %d: %s: calls %.3f s, wall %.3f s, card's own timer %.3f s\n", place, what, q.issue, q.wall, q.card); };
        run.readBack = 0; run.mRain = &rain; run.mCut = &cut; const double whole = run.run(perStep, none); run.mRain = run.mCut = nullptr;
        line("1 rain", rain); line("1 cut", cut); printf("GPUDIAG place %d: 1 reading the levels' sizes back %.3f s; this whole run %.3f s\n", place, run.readBack, whole);
        run.mEmpty = &empty; run.run(perStep, none); run.mEmpty = nullptr; line("2 the cut's dispatches with an empty shader", empty);
        run.sRain = &byRain; run.sCut = &byCut; run.run(perStep, none); run.sRain = run.sCut = nullptr; byRain.print("rain"); byCut.print("cut");
        run.cut = kCutShift; run.mCut = &shift; run.run(perStep, none); run.cut = kCut; run.mCut = nullptr; line("5 cut with a shift for the division (wrong bits)", shift);
        Room("after the measurements"); if (const GLenum e = glGetError()) printf("GPUDIAG place %d: driver error %x\n", place, e);
    }
    c.each = true; run.run(perStep, none);
    printf("GPUFINE: by pass, with a wait after each (s):"); for (int k = 0; k < kPasses; ++k) printf(" %s %.3f", kPassName[k], c.spent[k]); printf("\n");
    allSame = same;
    return !wrong[0] && !wrong[1] && !wrong[2] && !run.left; // else the CPU does the window
}

void Trial(FineErosion& m) {
    FineErosion plain = m, rest = m; const size_t window = (size_t)m.W * m.D;
    plain.run();
    const double* p = plain.cpu; const int T = m.threads;
    printf("GPUFINE: CPU, %d threads, thread s: inputs %.2f, flood %.2f, route and rain %.2f, hardness, cut and corner %.2f, hardness and sweeps %.2f; the chain (the last three) by threads %.3f s wall; units and closing %.3f s wall\n", T, p[0], p[1], p[2], p[3], p[4], (p[2] + p[3] + p[4]) / T, plain.wall);
    auto t = std::make_unique<FineTrace>(); t->look = std::max(0, lookAt); t->from.resize(m.units.size());
    for (size_t k = 0; k < m.units.size(); ++k) { t->from[k] = t->n; t->n += m.units[k].nodes; }
    for (auto* v : { &t->at, &t->unit, &t->up, &t->own, &t->rim }) v->assign(t->n, 0);
    for (auto* v : { &t->rock, &t->len, &t->wt }) v->assign(t->n * 8, 0);
    t->links.assign(t->n, 0); t->fill.assign(window * (size_t)m.s.steps, 0); t->top.assign(window, INT32_MAX); t->z0.assign(window, 0); t->area.assign(window, 0);
    for (auto* v : { &t->hard, &t->flow, &t->cutZ, &t->cutLo, &t->digZ, &t->digLo, &t->sweepZ, &t->sweepLo, &t->z, &t->lo }) v->assign(window, 0);
    for (size_t g = 0; g < window; ++g) if (m.type[g] == FineErosion::kOut) { t->z0[g] = m.level[g]; for (int k = 0; k < m.s.steps; ++k) t->fill[(size_t)k * window + g] = m.level[g]; } // an outlet's height and level never change
    m.trace = t.get(); m.run(); m.trace = nullptr;
    { FineTrace other; place = 1; OnCard(m, *t, other); place = 0; glFinish(); }
    FineTrace card;
    if (!OnCard(m, *t, card)) { ++fallen; allSame = false; return; } // m has the CPU's result
    rest.after = &card; rest.run(); rest.after = nullptr;
    auto hash = [&](const FineErosion& e, const std::vector<int32_t>& v) { return (unsigned long long)e.hashBox(e.bx, e.by, e.bw, e.bh, &v); };
    const bool good = rest.h == plain.h && rest.sed == plain.sed && rest.area == plain.area && m.h == plain.h;
    printf("GPUFINE: fine10 finished from the card's steps: height %016llx, loose %016llx, flow %016llx; the CPU's: %016llx, %016llx, %016llx: %s\n", hash(rest, rest.h), hash(rest, rest.sed), hash(rest, rest.area), hash(plain, plain.h), hash(plain, plain.sed), hash(plain, plain.area), good ? "THE SAME" : "DIFFERS");
    allSame &= good; m = rest;
}

} // namespace
} // namespace stack

// stackgpu <km> <world km> <seed> <CPU threads> <step to look at pass by pass, -1: none> <timed runs>. Runs fine10 on the CPU,
// then its steps on the card (the flood's levels come from the CPU run), then the rest on the CPU, and compares every whole
// number. Ends with 0 where all are the same.
int main(int argc, char** argv) {
    using namespace stack;
    int v[6] = { 20, 24, 42, 8, -1, 3 }; for (int k = 1; k < argc && k <= 6; ++k) v[k - 1] = atoi(argv[k]);
    lookAt = v[4]; timedRuns = v[5]; setvbuf(stdout, nullptr, _IOLBF, 0);
    SetConfigFlags(FLAG_WINDOW_HIDDEN); InitWindow(320, 180, "stackgpu");
    if (!Compute_Available()) { printf("GPUFINE: no compute shaders here\n"); return 1; }
    ToolOptions o; o.km = v[0]; o.worldKm = v[1]; o.seed = (uint64_t)v[2]; o.threads = v[3]; o.dir.clear(); o.set = { { "fine10.cornerpass", 1 } };
    std::vector<Layer> list = ToolList("thin"); Cures(list, o);
    FineElsewhere() = Trial; const Result r = Run(list, ToolConfig(o)); FineElsewhere() = nullptr;
    if (!r.ok) { printf("GPUFINE: %s\n", r.error.c_str()); return 1; }
    printf("GPUFINE: seed %d, %d km, world %d km, cornerpass 1: %s; windows given back to the CPU: %d\n", v[2], v[0], v[1], allSame ? "every whole number the same" : "NOT THE SAME", fallen);
    CloseWindow();
    return allSame ? 0 : 1;
}
#endif
