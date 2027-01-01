#include "terrainarena.h"
#include "gpumem.h"
#include "voxel.h"
#include "frustum.h"
#include "gpucompute.h"
#include "glcaps.h"
#include "profiler.h"
#include "utils/logger.h"
#include "startphases.h"

#include "external/glad.h"
#include <rlgl.h>
#include <raymath.h>
#include <atomic>
#include <utility>
#include <vector>

// Set once the arena is up: the mesh workers then pack the attributes themselves (TerrainArena_Pack), off the main thread (#302).
static std::atomic<bool> gPackOnWorkers{ false };
// #480: chunks by how many distinct materials they hold (1..16+), for sizing the palette.
static std::atomic<long long> gPaletteUse[17];
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cstddef>
#include <deque>
#include <map>

extern "C" void* glfwGetProcAddress(const char* name); // raylib links GLFW

namespace {
    constexpr int kRecordLocation = 9;     // per-draw attributes 9-13, after raylib's default attributes (0-8)
    constexpr int kRecordFloatTexels = 5;  // model rows 0-2, texturing origin, clip (float attributes 9-13)
    constexpr int kRecordTexels = 6;       // + the material palette (#480: 16 ids, a uvec4 at location 15; 14 is occlusion)
    constexpr int kPaletteLocation = 15;
    static_assert(kRecordTexels * 16 == 6 * sizeof(unsigned) * 4, "chunk_cull.comp block Recs: 6 uvec4 per draw (model rows 0-2, texturing origin, clip, palette)");
    constexpr int kPaletteSlots = 16;      // #480 (user 2026-11-15: 16, headroom for future biomes; seed 42 has at most 7 in a chunk)
    constexpr int kCodeLocation = 7;       // the vertex's material code (lighting.vs arenaCode; raylib's bone ids slot, unused here)

    // Positions in their own stream (the shadow passes read only them); everything else interleaved.
    // The packed vertex (#302, #480: 28 B with the position, was 64): an octahedral normal (2 x snorm16); the material code
    // (bits 0-11: the triangle's three palette slots, 12-13: which corner this is, 14: under ground (#4881); the chunk's palette, in its table entry,
    // names each slot's material: up to 16 of 256 per chunk); canopy, the climate (bit fields), ore kind and sky as unorm16;
    // ambient occlusion (#132) as unorm16.
    struct Attr { int16_t nrm[2]; uint16_t code, occ; uint16_t tan[4]; };
    static_assert(sizeof(Attr) == 16, "packed terrain attributes");
    // (The climate in tan[1] is bit fields: see TerrainArena_Upload.)
    constexpr size_t kPosBytes = 12;
    constexpr int kV0 = 4 << 20, kI0 = 24 << 20; // the arena's first size (and the least compaction shrinks it to, #1603)

    struct Command { GLuint count, instanceCount, firstIndex; GLint baseVertex; GLuint baseInstance; };
    // Mirrors resources/compute/chunk_cull.comp (std430 block Cmds) and chunk_compact.comp (blocks In, Out): struct Cmd { uint count; uint instances; uint firstIndex; int baseVertex; uint baseInstance; } and the GL indirect-draw command.
    static_assert(sizeof(Command) == 20 && offsetof(Command, count) == 0 && offsetof(Command, instanceCount) == 4 && offsetof(Command, firstIndex) == 8 && offsetof(Command, baseVertex) == 12 && offsetof(Command, baseInstance) == 16, "indirect command: chunk_cull.comp / chunk_compact.comp Cmd");
    struct TableEntry { float origin[3], size; float clip[4]; GLuint iCount, iFirst, vFirst, pad; GLuint palette[4]; }; // chunk_cull.comp Chunk
    // std430 block Table (chunk_cull.comp): struct Chunk { vec4 originSize; vec4 clip; uvec4 draw; uvec4 palette; }; draw = iCount, iFirst, vFirst, unused.
    static_assert(sizeof(TableEntry) == 64 && offsetof(TableEntry, origin) == 0 && offsetof(TableEntry, size) == 12 && offsetof(TableEntry, clip) == 16 && offsetof(TableEntry, iCount) == 32 && offsetof(TableEntry, iFirst) == 36 && offsetof(TableEntry, vFirst) == 40 && offsetof(TableEntry, pad) == 44 && offsetof(TableEntry, palette) == 48, "chunk table entry: chunk_cull.comp Chunk");

    // First-fit range allocator over [0, cap), free ranges coalesced.
    struct Ranges {
        int cap = 0, used = 0;
        std::map<int, int> free; // offset -> size
        int alloc(int n) {
            for (auto it = free.begin(); it != free.end(); ++it) {
                if (it->second < n) continue;
                const int off = it->first, rest = it->second - n;
                free.erase(it);
                if (rest > 0) free[off + n] = rest;
                used += n;
                return off;
            }
            return -1;
        }
        void release(int off, int n) {
            used -= n;
            auto next = free.lower_bound(off);
            if (next != free.end() && off + n == next->first) { n += next->second; next = free.erase(next); }
            if (next != free.begin()) {
                auto prev = std::prev(next);
                if (prev->first + prev->second == off) { prev->second += n; return; }
            }
            free[off] = n;
        }
        void grow(int newCap) { const int u = used; release(cap, newCap - cap); used = u; cap = newCap; }
    };

    // (#939) Coalesced cull-table upload: the byte range of the table written since the last flush.
    // TerrainArena_Flush uploads that range with ONE glBufferSubData instead of one per chunk.
    struct DirtyRange {
        long long lo = -1, hi = -1; // [lo, hi) in bytes; lo == -1: nothing dirty
        void Mark(long long a, long long b) { // mark bytes [a, b)
            if (a >= b) return;
            if (lo < 0 || a < lo) lo = a;
            if (hi < b) hi = b;
        }
        void Take(long long& outLo, long long& outHi) { outLo = lo; outHi = hi; lo = hi = -1; }
    };

    struct State {
        bool tried = false, ok = false;
        GLuint vao = 0, vaoDepth = 0, pos = 0, attr = 0, ibo = 0;
        GLuint table = 0, list = 0, records = 0, indirect = 0;
        // #286 indirect count (4.6 / ARB_indirect_parameters): the visible commands compacted in order, and their count.
        typedef void (GLAD_API_PTR* PfnDrawCount)(GLenum, GLenum, const void*, GLintptr, GLsizei, GLsizei);
        PfnDrawCount drawCount = nullptr;
        GLuint compacted = 0, counts = 0;
        ComputeProgram compact;
        GLint cpCount = -1, cpBase = -1;
        Ranges verts, idx;
        int tableCap = 0;
        std::vector<TableEntry> shadow; // CPU copy of S.table
        DirtyRange tableDirty;
        // (#1603) Each slot's ranges, as the arena placed them (compaction moves them; Free releases by these)
        struct SlotRec { int vFirst = -1, vCount = 0, iFirst = -1, iCount = 0; };
        std::vector<SlotRec> slotRec;
        double lowSince = -1.0; // usage under 40% since (compaction waits 5 s)
        std::vector<int> freeSlots;
        int slotCount = 0;
        // The per-pass command / record / list ring: each flush takes the next n entries (wrapping), so a
        // compute pass never rewrites entries a draw issued just before it may still read.
        int ringCap = 0, ringPos = 0;
        std::vector<GLuint> queued;
        ComputeProgram cull;
        struct CullLocs { GLint count, base, rot, scale, offset, texPeriod, useFrustum, planes, useColumn, colPoint, colDir, colRadius, overlap, hizOn, hizTex, hizSize, hizLevels, prevViewProj, prevRot, prevScale, prevOffset, hizCam, hizNear; } cl{}; // looked up once
        struct DrawLocs { GLuint shader; GLint arena, viewProj, model; };
        std::vector<DrawLocs> drawLocs; // per draw shader (hot reload makes new ids)
        int draws = 0, flushes = 0;
    } S;

    void BindRecords() {
        // Per-draw records as instanced attributes: each command's baseInstance picks its record.
        glBindBuffer(GL_ARRAY_BUFFER, S.records);
        for (int k = 0; k < kRecordFloatTexels; ++k) {
            glVertexAttribPointer(kRecordLocation + k, 4, GL_FLOAT, GL_FALSE, kRecordTexels * 16, (void*)(size_t)(k * 16));
            glEnableVertexAttribArray(kRecordLocation + k);
            glVertexAttribDivisor(kRecordLocation + k, 1);
        }
        glVertexAttribIPointer(kPaletteLocation, 4, GL_UNSIGNED_INT, kRecordTexels * 16, (void*)(size_t)(kRecordFloatTexels * 16));
        glEnableVertexAttribArray(kPaletteLocation);
        glVertexAttribDivisor(kPaletteLocation, 1);
    }

    void BindAttributes() {
        // Full VAO (lit pass).
        glBindVertexArray(S.vao);
        glBindBuffer(GL_ARRAY_BUFFER, S.pos);
        glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, (GLsizei)kPosBytes, nullptr);
        glBindBuffer(GL_ARRAY_BUFFER, S.attr);
        const GLsizei st = sizeof(Attr);
        glVertexAttribPointer(2, 2, GL_SHORT, GL_TRUE, st, (void*)offsetof(Attr, nrm));                 // octahedral (lighting.vs decodes)
        glVertexAttribPointer(4, 4, GL_UNSIGNED_SHORT, GL_TRUE, st, (void*)offsetof(Attr, tan));        // climate bit fields in y
        glVertexAttribIPointer(kCodeLocation, 1, GL_UNSIGNED_SHORT, st, (void*)offsetof(Attr, code));  // #480: the triangle's slots + corner
        glVertexAttribPointer(14, 1, GL_UNSIGNED_SHORT, GL_TRUE, st, (void*)offsetof(Attr, occ)); // #132 (after the records, 9-13)
        for (int a : { 0, 2, 4, kCodeLocation, 14 }) glEnableVertexAttribArray(a);
        BindRecords();
        glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, S.ibo);
        // Depth VAO: positions and records only.
        glBindVertexArray(S.vaoDepth);
        glBindBuffer(GL_ARRAY_BUFFER, S.pos);
        glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, (GLsizei)kPosBytes, nullptr);
        glEnableVertexAttribArray(0);
        BindRecords();
        glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, S.ibo);
        glBindVertexArray(0);
        glBindBuffer(GL_ARRAY_BUFFER, 0);
    }

    // A bigger buffer with the old contents copied over.
    GLuint Regrow(GLuint old, size_t oldBytes, size_t newBytes, GLenum usage = GL_STATIC_DRAW) {
        GLuint b = 0;
        glGenBuffers(1, &b);
        glBindBuffer(GL_COPY_WRITE_BUFFER, b);
        GpuMemTag gm130_("terrain arena"); // VRAM accounting (#302)
        while (glGetError() != GL_NO_ERROR) {} // (earlier errors are not this allocation's)
        glBufferData(GL_COPY_WRITE_BUFFER, (GLsizeiptr)newBytes, nullptr, usage);
        // Out of video memory (#902): said so, not a buffer with no storage that later draws and copies run into.
        // (#1560) Not fatal: the old buffer stays (0 back: the caller keeps its capacity). A playtest aborted here on a
        // reservation the arena never needed.
        if (glGetError() == GL_OUT_OF_MEMORY) {
            LOG_WARN("Arena", "out of video memory growing a terrain arena buffer to %.0f MB (from %.0f MB; %.0f MB of GPU memory tracked in use): kept the old one\n",
                     newBytes / 1048576.0, oldBytes / 1048576.0, GpuMem_Total() / 1048576.0);
            glBindBuffer(GL_COPY_WRITE_BUFFER, 0);
            glDeleteBuffers(1, &b);
            return 0;
        }
        if (old && oldBytes) {
            glBindBuffer(GL_COPY_READ_BUFFER, old);
            glCopyBufferSubData(GL_COPY_READ_BUFFER, GL_COPY_WRITE_BUFFER, 0, 0, (GLsizeiptr)oldBytes);
            glBindBuffer(GL_COPY_READ_BUFFER, 0);
        }
        glBindBuffer(GL_COPY_WRITE_BUFFER, 0);
        if (old) glDeleteBuffers(1, &old);
        return b;
    }

    void EnsureRing(int n) {
        if (n <= S.ringCap) return;
        int cap = std::max(S.ringCap, 8192);
        while (cap < n * 4) cap *= 2; // room for a frame's passes before wrapping
        // Contents need not survive (each flush writes what it draws).
        GLuint old[] = { S.list, S.indirect, S.records, S.compacted, S.counts };
        glDeleteBuffers(5, old);
        S.compacted = S.counts = 0;
        S.list = Regrow(0, 0, (size_t)cap * sizeof(GLuint), GL_DYNAMIC_DRAW);
        S.indirect = Regrow(0, 0, (size_t)cap * sizeof(Command), GL_DYNAMIC_COPY);
        S.records = Regrow(0, 0, (size_t)cap * kRecordTexels * 16, GL_DYNAMIC_COPY);
        if (S.drawCount) {
            S.compacted = Regrow(0, 0, (size_t)cap * sizeof(Command), GL_DYNAMIC_COPY);
            S.counts = Regrow(0, 0, (size_t)cap * sizeof(GLuint), GL_DYNAMIC_COPY); // one per flush, at its ring base
        }
        S.ringCap = cap;
        S.ringPos = 0;
        BindAttributes();
    }

    // (#2433) The "arena" start phase's detail: the sizes Init() reserves. Pure, so the unit test checks it.
    std::string ArenaReserveDetail(int verts, int indices) {
        return std::to_string(verts) + " vertices, " + std::to_string(indices) + " indices reserved";
    }

    bool Init() {
        if (S.tried) return S.ok;
        S.tried = true;
        const auto tArena0 = std::chrono::steady_clock::now(); // (#2433) times the arena reserve phase
        const char* env = getenv("RAYLIBGAME_ARENA");
        if (env && env[0] == '0') { LOG_INFO("Arena", "off (RAYLIBGAME_ARENA=0)\n"); return false; }
        if (rlGetVersion() != RL_OPENGL_43 || !glad_glMultiDrawElementsIndirect || !glad_glCopyBufferSubData || !Compute_Available()) {
            LOG_WARN("Arena", "multi-draw indirect / compute unavailable: per-chunk draws\n");
            return false;
        }
        if (!S.cull.load("resources/compute/chunk_cull.comp")) { LOG_WARN("Arena", "chunk_cull.comp failed: per-chunk draws\n"); return false; }
        {
            const GLuint p = S.cull.id;
            auto L = [p](const char* n) { return glGetUniformLocation(p, n); };
            S.cl = { L("count"), L("base"), L("rot"), L("scale"), L("offset"), L("texPeriod"), L("useFrustum"), L("planes"),
                     L("useColumn"), L("colPoint"), L("colDir"), L("colRadius"), L("overlap"),
                     L("hizOn"), L("hizTex"), L("hizSize"), L("hizLevels"), L("prevViewProj"), L("prevRot"), L("prevScale"), L("prevOffset"), L("hizCam"), L("hizNear") }; // (#134)
        }
        {   // #286: RAYLIBGAME_INDIRECT_COUNT=1 draws only the visible commands (compacted in order, indirect count draws).
            const char* ic = getenv("RAYLIBGAME_INDIRECT_COUNT");
            if (GL_Caps().indirectParameters && ic && ic[0] == '1') { // opt-in: measured no faster on an RTX 5070 (empty commands cost ~nothing there)
                S.drawCount = (State::PfnDrawCount)glfwGetProcAddress("glMultiDrawElementsIndirectCount");
                if (!S.drawCount) S.drawCount = (State::PfnDrawCount)glfwGetProcAddress("glMultiDrawElementsIndirectCountARB");
                if (S.drawCount && !S.compact.load("resources/compute/chunk_compact.comp")) S.drawCount = nullptr;
                if (S.drawCount) { S.cpCount = glGetUniformLocation(S.compact.id, "count"); S.cpBase = glGetUniformLocation(S.compact.id, "base"); }
            }
            LOG_INFO("Arena", "draws: %s\n", S.drawCount ? "indirect count (visible chunks compacted in order)" : "all listed commands (culled ones empty)");
        }
        const int v0 = kV0, i0 = kI0; // about a planet walk's working set (5.7 M vertices seen); grows as needed
        S.pos = Regrow(0, 0, (size_t)v0 * kPosBytes);
        S.attr = Regrow(0, 0, (size_t)v0 * sizeof(Attr));
        S.ibo = Regrow(0, 0, (size_t)i0 * sizeof(uint16_t));
        S.verts.grow(v0);
        S.idx.grow(i0);
        S.tableCap = 4096;
        S.table = Regrow(0, 0, (size_t)S.tableCap * sizeof(TableEntry));
        S.shadow.resize(S.tableCap);
        glGenVertexArrays(1, &S.vao);
        glGenVertexArrays(1, &S.vaoDepth);
        EnsureRing(1); // creates the ring buffers and binds the VAOs
        S.ok = true;
        gPackOnWorkers = true;
        LOG_INFO("Arena", "terrain mesh arena: %d vertices, %d indices, GPU chunk culling\n", v0, i0);
        StartPhases::Add("arena", std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tArena0).count(),
                         ArenaReserveDetail(v0, i0)); // (#2433) the start phase line covers the arena reserve
        return true;
    }

    // (#1560) false: out of video memory, the capacity unchanged (a buffer that did grow keeps its old contents and size in use).
    bool GrowVerts(int newCap) {
        const int oldCap = S.verts.cap;
        const GLuint pos = Regrow(S.pos, (size_t)oldCap * kPosBytes, (size_t)newCap * kPosBytes);
        if (!pos) return false;
        S.pos = pos;
        const GLuint attr = Regrow(S.attr, (size_t)oldCap * sizeof(Attr), (size_t)newCap * sizeof(Attr));
        if (!attr) { BindAttributes(); return false; }
        S.attr = attr;
        S.verts.grow(newCap);
        BindAttributes();
        LOG_INFO("Arena", "vertices grown to %d\n", newCap);
        return true;
    }
    bool GrowIndices(int newCap) {
        const int oldCap = S.idx.cap;
        const GLuint ibo = Regrow(S.ibo, (size_t)oldCap * sizeof(uint16_t), (size_t)newCap * sizeof(uint16_t));
        if (!ibo) return false;
        S.ibo = ibo;
        S.idx.grow(newCap);
        BindAttributes();
        LOG_INFO("Arena", "indices grown to %d\n", newCap);
        return true;
    }
    // Grows by half (not double: a doubled multi-hundred-MB buffer would be mostly empty) until n fits; -1 when it can't
    // (out of video memory: the mesh is dropped, #1560).
    int AllocVerts(int n) {
        int off = S.verts.alloc(n);
        while (off < 0) {
            if (!GrowVerts(std::max(S.verts.cap + S.verts.cap / 2, S.verts.cap + n))) return -1;
            off = S.verts.alloc(n);
        }
        return off;
    }
    int AllocIndices(int n) {
        int off = S.idx.alloc(n);
        while (off < 0) {
            if (!GrowIndices(std::max(S.idx.cap + S.idx.cap / 2, S.idx.cap + n))) return -1;
            off = S.idx.alloc(n);
        }
        return off;
    }
    int AllocSlot() {
        if (!S.freeSlots.empty()) { const int s = S.freeSlots.back(); S.freeSlots.pop_back(); return s; }
        if (S.slotCount >= S.tableCap) {
            const int newCap = S.tableCap * 2;
            S.table = Regrow(S.table, (size_t)S.tableCap * sizeof(TableEntry), (size_t)newCap * sizeof(TableEntry));
            S.tableCap = newCap;
            S.shadow.resize(newCap);
        }
        return S.slotCount++;
    }
    // (#939) Write the shadow, mark the dirty range; Flush uploads the range with ONE glBufferSubData
    // before the cull dispatch (in-use SSBO writes stall Mesa/UHD 630).
    void WriteTable(int slot, const void* data, size_t bytes, size_t offset = 0) {
        if (slot < 0 || slot >= (int)S.shadow.size()) return; // arena shut down (stale handle): nothing to write
        const long long base = (long long)slot * (long long)sizeof(TableEntry);
        memcpy((char*)&S.shadow[slot] + offset, data, bytes);
        S.tableDirty.Mark(base + (long long)offset, base + (long long)offset + (long long)bytes);
    }
    void FlushTableDirty() {
        long long lo = 0, hi = 0;
        S.tableDirty.Take(lo, hi);
        if (lo < 0) return;
        glBindBuffer(GL_COPY_WRITE_BUFFER, S.table);
        glBufferSubData(GL_COPY_WRITE_BUFFER, (GLintptr)lo, (GLsizeiptr)(hi - lo), (const char*)S.shadow.data() + lo);
        glBindBuffer(GL_COPY_WRITE_BUFFER, 0);
    }
}

bool TerrainArena_Available() { return Init(); }

// #286: chunk uploads through a persistently mapped staging ring (4.4 buffer storage): the data is copied into the
// ring and moved into the arena by the GPU (glCopyBufferSubData), so the driver never has to stall or shadow-copy a
// glBufferSubData into an arena buffer that queued draws still read. Each upload's range is fenced; space comes back
// as fences pass. A full ring falls back to glBufferSubData for that upload (never waits).
// RAYLIBGAME_UPLOAD_STAGING=0 turns it off (A/B).
namespace {
    struct Staging {
        bool tried = false, ok = false;
        GLuint buf = 0;
        unsigned char* ptr = nullptr;
        size_t cap = 0, head = 0;
        struct Span { size_t start, end; GLsync fence; };
        std::deque<Span> pending;
        long long staged = 0, direct = 0;
    } St;

    bool StagingInit() {
        if (St.tried) return St.ok;
        St.tried = true;
        const char* e = getenv("RAYLIBGAME_UPLOAD_STAGING");
        if ((e && e[0] == '0') || !GL_Caps().bufferStorage) { LOG_INFO("Arena", "uploads: glBufferSubData\n"); return false; }
        St.cap = 16u << 20;
        glGenBuffers(1, &St.buf);
        glBindBuffer(GL_COPY_READ_BUFFER, St.buf);
        const GLbitfield flags = GL_MAP_WRITE_BIT | GL_MAP_PERSISTENT_BIT | GL_MAP_COHERENT_BIT;
        GpuMemTag gm278_("upload ring"); // VRAM accounting (#302)
        glBufferStorage(GL_COPY_READ_BUFFER, (GLsizeiptr)St.cap, nullptr, flags);
        St.ptr = (unsigned char*)glMapBufferRange(GL_COPY_READ_BUFFER, 0, (GLsizeiptr)St.cap, flags);
        glBindBuffer(GL_COPY_READ_BUFFER, 0);
        if (!St.ptr) { glDeleteBuffers(1, &St.buf); St.buf = 0; LOG_WARN("Arena", "uploads: glBufferSubData (staging map failed)\n"); return false; }
        St.ok = true;
        LOG_INFO("Arena", "uploads: persistent mapped staging ring (%zu MB)\n", St.cap >> 20);
        return true;
    }

    // (#3040) A fenced staging span is retired when its copy is done, or when its fence failed or was never
    // created (GL_WAIT_FAILED / a lost context): retire it so a dead fence cannot wedge the staging ring.
    bool FenceRetired(GLsync fence, GLenum r) {
        if (!fence) return true;
        return r == GL_ALREADY_SIGNALED || r == GL_CONDITION_SATISFIED || r == GL_WAIT_FAILED;
    }

    // Room for `bytes` in the ring (16-byte aligned start), or SIZE_MAX if the GPU still reads what is there.
    size_t StagingAlloc(size_t bytes) {
        while (!St.pending.empty()) { // spans the GPU has finished copying, or whose fence failed (#3040)
            const GLsync f = St.pending.front().fence;
            const GLenum r = f ? glClientWaitSync(f, 0, 0) : GL_INVALID_OPERATION;
            if (!FenceRetired(f, r)) break;
            glDeleteSync(f); // no-op for a null fence
            St.pending.pop_front();
        }
        if (bytes > St.cap / 2) return SIZE_MAX;
        size_t start = (St.head + 15) & ~(size_t)15;
        if (start + bytes > St.cap) start = 0; // wrap
        const size_t end = start + bytes;
        for (const auto& s : St.pending) // overlaps a range still being copied
            if (start < s.end && s.start < end) return SIZE_MAX;
        St.head = end;
        return start;
    }
}

void TerrainArena_PaletteUse(long long out[17]) { for (int k = 0; k < 17; ++k) out[k] = gPaletteUse[k].load(); }
bool TerrainArena_PackOnWorkers() { return gPackOnWorkers.load(std::memory_order_relaxed); }

void TerrainArena_Pack(const ChunkMeshData& d, ArenaPacked& out) {
    out = ArenaPacked{};
    const int nv0 = (int)(d.positions.size() / 3), ni = (int)d.indices.size();
    if (nv0 == 0) return;
    // Each vertex's material: the mesher's id, or the strongest of the 8 legacy weights.
    const bool ids = d.matIds.size() >= (size_t)nv0;
    const bool uv = d.texcoords.size() >= (size_t)nv0 * 2, uv2 = d.texcoords2.size() >= (size_t)nv0 * 2, tan = d.tangents.size() >= (size_t)nv0 * 4;
    const bool col = d.colors.size() >= (size_t)nv0 * 4;
    auto materialOf = [&](int i) -> int {
        if (ids) return d.matIds[i];
        float w[8] = { col ? d.colors[i * 4] / 255.0f : 0.0f, col ? d.colors[i * 4 + 1] / 255.0f : 0.0f, col ? d.colors[i * 4 + 2] / 255.0f : 0.0f,
                       col ? d.colors[i * 4 + 3] / 255.0f : 0.0f, uv ? d.texcoords[i * 2] : 0.0f, uv ? d.texcoords[i * 2 + 1] : 0.0f,
                       uv2 ? d.texcoords2[i * 2] : 0.0f, uv2 ? d.texcoords2[i * 2 + 1] : 0.0f };
        int best = 0;
        for (int k = 1; k < 8; ++k) if (w[k] > w[best]) best = k;
        return best;
    };
    // Material -> palette slot, in order of first use (#480: 16 of 256 per chunk; past 16, the first slot).
    int slotOf[256];
    std::fill(std::begin(slotOf), std::end(slotOf), -1);
    int used = 0, distinct = 0;
    std::vector<unsigned char> slot((size_t)nv0);
    for (int i = 0; i < nv0; ++i) {
        const int id = materialOf(i);
        if (slotOf[id] < 0) {
            ++distinct;
            if (used < kPaletteSlots) { slotOf[id] = used; out.palette[used++] = (unsigned char)id; }
        }
        slot[i] = (unsigned char)std::max(slotOf[id], 0);
    }
    gPaletteUse[std::min(distinct, 16)]++;
    // A triangle whose corners are of different materials gets its own three vertices, each with the triangle's
    // three slots and which corner it is: lighting.vs turns the corner into barycentrics and lighting.fs blends the
    // three materials (3 interpolants instead of a weight per slot: 16 cost +32% near pass). The rest share vertices.
    int mixed = 0;
    for (int t = 0; t + 2 < ni; t += 3) {
        const int a = d.indices[t], b = d.indices[t + 1], c = d.indices[t + 2];
        if (slot[a] != slot[b] || slot[a] != slot[c]) ++mixed;
    }
    const bool split = mixed > 0 && nv0 + 3 * mixed <= 65535; // 16-bit indices: past that, borders go hard-edged
    const int nv = split ? nv0 + 3 * mixed : nv0;
    out.attr.assign((size_t)nv * sizeof(Attr), 0);
    Attr* v = reinterpret_cast<Attr*>(out.attr.data());
    // Inline rounding (+0.5 and truncate): lroundf is a library call on mingw, and this loop packs every terrain vertex.
    auto un16 = [](float x) { return (uint16_t)(int)(std::clamp(x, 0.0f, 1.0f) * 65535.0f + 0.5f); };
    auto sn16 = [](float x) { const float s = std::clamp(x, -1.0f, 1.0f) * 32767.0f; return (int16_t)(int)(s + (s >= 0.0f ? 0.5f : -0.5f)); };
    auto fill = [&](Attr& o, int i) {
        // Octahedral normal: project onto the octahedron, fold the lower half over.
        float nx = d.normals[i * 3], ny = d.normals[i * 3 + 1], nz = d.normals[i * 3 + 2];
        const float l1 = fabsf(nx) + fabsf(ny) + fabsf(nz);
        if (l1 > 1e-12f) { nx /= l1; ny /= l1; nz /= l1; } else { nx = 0.0f; ny = 1.0f; nz = 0.0f; }
        float ox = nx, oy = nz; // the encoding's plane is x/z, folded over y (the octant of -y)
        if (ny < 0.0f) { ox = (1.0f - fabsf(nz)) * (nx >= 0.0f ? 1.0f : -1.0f); oy = (1.0f - fabsf(nx)) * (nz >= 0.0f ? 1.0f : -1.0f); }
        o.nrm[0] = sn16(ox); o.nrm[1] = sn16(oy);
        const int s = slot[i];
        o.code = (uint16_t)(s | s << 4 | s << 8); // a shared vertex: its own slot at every corner
        if (tan) {
            // The climate (2 + temperature step 0-62 + moisture < 1; under 1.5: none) as bit fields, so it comes back exact:
            // (step + 1) * 1024 + moisture * 1023, 0 = none (lighting.vs rebuilds 2 + step + moisture).
            // (#2032) The code's biome variant id (64 x id on the step) has no room there: it rides in the canopy's top 6
            // bits instead (canopy cover keeps 10 bits: id * 1024 + canopy * 1023); lighting.vs puts it back in the code.
            const float c = d.tangents[i * 4 + 1];
            uint16_t packed = 0;
            int variant = 0;
            if (c >= 1.5f) {
                const int n = (int)floorf(c) - 2;
                variant = std::clamp(n / 64, 0, 63);
                const int step = std::clamp(n - 64 * (n / 64), 0, 62);
                packed = (uint16_t)((step + 1) * 1024 + std::clamp((int)((c - floorf(c)) * 1023.0f + 0.5f), 0, 1023));
            }
            const int canopy = std::clamp((int)(d.tangents[i * 4] * 1023.0f + 0.5f), 0, 1023);
            o.tan[0] = (uint16_t)(variant * 1024 + canopy); o.tan[1] = packed;
            o.tan[2] = un16(d.tangents[i * 4 + 2]); o.tan[3] = un16(d.tangents[i * 4 + 3]);
        } else { o.tan[0] = o.tan[1] = o.tan[2] = 0; o.tan[3] = 65535; }
        float occ = d.occlusion.size() >= (size_t)nv0 ? d.occlusion[i] : 0.0f;
        if (occ >= 2.0f) { occ -= 2.0f; o.code |= 0x4000; } // (#4881) under ground (voxel.cpp): bit 14
        o.occ = un16(occ);
    };
    for (int i = 0; i < nv0; ++i) fill(v[i], i);
    if (split) {
        out.positions.resize((size_t)nv * 3);
        memcpy(out.positions.data(), d.positions.data(), (size_t)nv0 * 3 * sizeof(float));
        out.indices = d.indices;
        int next = nv0;
        for (int t = 0; t + 2 < ni; t += 3) {
            const int c[3] = { d.indices[t], d.indices[t + 1], d.indices[t + 2] };
            if (slot[c[0]] == slot[c[1]] && slot[c[0]] == slot[c[2]]) continue;
            const uint16_t tri = (uint16_t)(slot[c[0]] | slot[c[1]] << 4 | slot[c[2]] << 8);
            for (int k = 0; k < 3; ++k) {
                fill(v[next], c[k]);
                v[next].code = (uint16_t)(tri | k << 12 | (v[next].code & 0x4000));
                memcpy(&out.positions[(size_t)next * 3], &d.positions[(size_t)c[k] * 3], 3 * sizeof(float));
                out.indices[t + k] = (unsigned short)next;
                ++next;
            }
        }
    }
    out.valid = true;
}

ArenaAlloc TerrainArena_Upload(const ChunkMeshData& d) {
    ArenaAlloc a;
    if (!Init() || d.positions.empty() || d.indices.empty()) return a;
    // Packed on the worker (#302) unless it was built before the arena came up.
    ArenaPacked local;
    const ArenaPacked* pk = &d.arena;
    if (!d.arena.valid) { TerrainArena_Pack(d, local); pk = &local; }
    const float* posData = pk->positions.empty() ? d.positions.data() : pk->positions.data();
    const unsigned short* idxData = pk->indices.empty() ? d.indices.data() : pk->indices.data();
    const int nv = (int)(pk->attr.size() / sizeof(Attr)), ni = (int)d.indices.size();
    const unsigned char* v = pk->attr.data();
    // (#1560) A single chunk mesh is tens of thousands of vertices; one past 4 M is a broken count: refused, and said so.
    if (nv > (4 << 20) || ni > (24 << 20)) {
        LOG_WARN("Arena", "refused a chunk mesh of %d vertices, %d indices: a broken count\n", nv, ni);
        return a;
    }
    a.vFirst = AllocVerts(nv);
    a.vCount = nv;
    a.iFirst = AllocIndices(ni);
    a.iCount = ni;
    if (a.vFirst < 0 || a.iFirst < 0) { // (#1560) out of video memory: dropped, not fatal
        static int warned = 0;
        if (warned++ < 5) LOG_WARN("Arena", "no room for a chunk mesh (%d vertices) and the arena can't grow: dropped\n", nv);
        TerrainArena_Free(a);
        return a;
    }
    a.slot = AllocSlot();
    if ((int)S.slotRec.size() <= a.slot) S.slotRec.resize((size_t)a.slot + 1);
    S.slotRec[a.slot] = { a.vFirst, a.vCount, a.iFirst, a.iCount }; // (#1603)
    const size_t posBytes = (size_t)nv * kPosBytes, attrBytes = (size_t)nv * sizeof(Attr), idxBytes = (size_t)ni * sizeof(uint16_t);
    const size_t at = StagingInit() ? StagingAlloc(posBytes + attrBytes + idxBytes + 32) : SIZE_MAX;
    if (at != SIZE_MAX) {
        // Into the staging ring, then copied into the arena on the GPU (#286).
        const size_t oPos = at, oAttr = (oPos + posBytes + 15) & ~(size_t)15, oIdx = (oAttr + attrBytes + 15) & ~(size_t)15;
        memcpy(St.ptr + oPos, posData, posBytes);
        memcpy(St.ptr + oAttr, v, attrBytes);
        memcpy(St.ptr + oIdx, idxData, idxBytes);
        glBindBuffer(GL_COPY_READ_BUFFER, St.buf);
        glBindBuffer(GL_COPY_WRITE_BUFFER, S.pos);
        glCopyBufferSubData(GL_COPY_READ_BUFFER, GL_COPY_WRITE_BUFFER, (GLintptr)oPos, (GLintptr)a.vFirst * kPosBytes, (GLsizeiptr)posBytes);
        glBindBuffer(GL_COPY_WRITE_BUFFER, S.attr);
        glCopyBufferSubData(GL_COPY_READ_BUFFER, GL_COPY_WRITE_BUFFER, (GLintptr)oAttr, (GLintptr)a.vFirst * sizeof(Attr), (GLsizeiptr)attrBytes);
        glBindBuffer(GL_COPY_WRITE_BUFFER, S.ibo);
        glCopyBufferSubData(GL_COPY_READ_BUFFER, GL_COPY_WRITE_BUFFER, (GLintptr)oIdx, (GLintptr)a.iFirst * sizeof(uint16_t), (GLsizeiptr)idxBytes);
        glBindBuffer(GL_COPY_WRITE_BUFFER, 0);
        glBindBuffer(GL_COPY_READ_BUFFER, 0);
        const GLsync f = glFenceSync(GL_SYNC_GPU_COMMANDS_COMPLETE, 0);
        if (!f) LOG_WARN("Arena", "glFenceSync failed: the staging span retires on its first check (#3040)\n");
        St.pending.push_back({ at, oIdx + idxBytes, f });
        ++St.staged;
    } else {
        glBindBuffer(GL_ARRAY_BUFFER, S.pos);
        glBufferSubData(GL_ARRAY_BUFFER, (GLintptr)a.vFirst * kPosBytes, (GLsizeiptr)posBytes, posData);
        glBindBuffer(GL_ARRAY_BUFFER, S.attr);
        glBufferSubData(GL_ARRAY_BUFFER, (GLintptr)a.vFirst * sizeof(Attr), (GLsizeiptr)attrBytes, v);
        glBindBuffer(GL_ARRAY_BUFFER, 0);
        // The element buffer binding is VAO state: upload through COPY_WRITE so no VAO is disturbed.
        glBindBuffer(GL_COPY_WRITE_BUFFER, S.ibo);
        glBufferSubData(GL_COPY_WRITE_BUFFER, (GLintptr)a.iFirst * sizeof(uint16_t), (GLsizeiptr)idxBytes, idxData);
        glBindBuffer(GL_COPY_WRITE_BUFFER, 0);
        ++St.direct;
    }
    const Vector3 o = d.key.origin();
    TableEntry e{};
    e.origin[0] = o.x; e.origin[1] = o.y; e.origin[2] = o.z; e.size = d.key.size();
    e.clip[0] = e.clip[1] = e.clip[2] = 1e30f;
    e.iCount = (GLuint)ni; e.iFirst = (GLuint)a.iFirst; e.vFirst = (GLuint)a.vFirst;
    memcpy(e.palette, pk->palette, kPaletteSlots); // #480: the chunk's materials (chunk_cull.comp copies them into its records)
    WriteTable(a.slot, &e, sizeof(e));
    return a;
}

void TerrainArena_Free(ArenaAlloc& a) {
    if (S.ok) {
        if (a.slot >= 0 && a.slot < (int)S.slotRec.size() && S.slotRec[a.slot].vFirst >= 0) {
            // (#1603) by the arena's own record: a compaction may have moved the ranges since this copy was made
            State::SlotRec& r = S.slotRec[a.slot];
            S.verts.release(r.vFirst, r.vCount);
            S.idx.release(r.iFirst, r.iCount);
            r = State::SlotRec{};
        } else {
            if (a.vFirst >= 0) S.verts.release(a.vFirst, a.vCount);
            if (a.iFirst >= 0) S.idx.release(a.iFirst, a.iCount);
        }
        if (a.slot >= 0) S.freeSlots.push_back(a.slot);
    }
    a = ArenaAlloc{};
}

// (#4852) Fade-path table writes: one count per chunk write, reported once per TerrainArena_Flush.
static long long gFadeTableWrites = 0; // main thread only (Queue/Flush are main-thread)
static void NoteFadeTableWrite() { ++gFadeTableWrites; }
static void ReportFadeTableWrites() {
    if (gFadeTableWrites) { Profiler_Counter("arena fade table writes", (double)gFadeTableWrites); gFadeTableWrites = 0; }
}

void TerrainArena_Queue(int slot, Vector3 clip, float fade) {
    if (slot < 0) return;
    if (slot < (int)S.shadow.size()) { // (else: arena shut down, a stale handle)
        const float* was = S.shadow[slot].clip;
        if (clip.x != was[0] || clip.y != was[1] || clip.z != was[2] || fade != was[3]) {
            if (fade != was[3]) NoteFadeTableWrite();
            const float c[4] = { clip.x, clip.y, clip.z, fade };
            WriteTable(slot, c, sizeof(c), offsetof(TableEntry, clip));
        }
    }
    S.queued.push_back((GLuint)slot);
}

int TerrainArena_Flush(unsigned int shaderId, bool positionsOnly, const ArenaBody& body, const ArenaCull& cull) {
    ReportFadeTableWrites(); // (#4852) writes since the last flush; 0 reports nothing
    { PROFILE_SCOPE("arena fade table writes"); FlushTableDirty(); } // (#939) #4852 zone now times it
    const int n = (int)S.queued.size();
    if (n == 0) return 0;
    EnsureRing(n);
    if (S.ringPos + n > S.ringCap) S.ringPos = 0;
    const int base = S.ringPos;
    S.ringPos += n;

    // Cull + build the commands and records on the GPU.
    glBindBuffer(GL_COPY_WRITE_BUFFER, S.list);
    glBufferSubData(GL_COPY_WRITE_BUFFER, (GLintptr)(base * sizeof(GLuint)), (GLsizeiptr)(n * sizeof(GLuint)), S.queued.data());
    glBindBuffer(GL_COPY_WRITE_BUFFER, 0);
    S.cull.use();
    glBindBufferBase(GL_SHADER_STORAGE_BUFFER, 0, S.table);
    glBindBufferBase(GL_SHADER_STORAGE_BUFFER, 1, S.list); // whole buffer: a range bind needs GL_SHADER_STORAGE_BUFFER_OFFSET_ALIGNMENT-aligned offsets (it failed, and the pass culled a stale list)
    glBindBufferBase(GL_SHADER_STORAGE_BUFFER, 2, S.indirect);
    glBindBufferBase(GL_SHADER_STORAGE_BUFFER, 3, S.records);
    glUniform1ui(S.cl.count, (GLuint)n);
    glUniform1ui(S.cl.base, (GLuint)base);
    glUniformMatrix3dv(S.cl.rot, 1, GL_TRUE, body.rot);
    glUniform1d(S.cl.scale, body.scale);
    glUniform3d(S.cl.offset, body.offset[0], body.offset[1], body.offset[2]);
    glUniform1d(S.cl.texPeriod, body.texPeriod);
    extern bool frustumCullingEnabled;
    const bool useFrustum = cull.frustum && frustumCullingEnabled;
    glUniform1i(S.cl.useFrustum, useFrustum ? 1 : 0);
    if (useFrustum) glUniform4fv(S.cl.planes, 6, (const float*)cull.frustum->planes);
    glUniform1i(S.cl.useColumn, cull.colRadius > 0.0f ? 1 : 0);
    glUniform3f(S.cl.colPoint, cull.colPoint.x, cull.colPoint.y, cull.colPoint.z);
    glUniform3f(S.cl.colDir, cull.colDir.x, cull.colDir.y, cull.colDir.z);
    glUniform1f(S.cl.colRadius, cull.colRadius);
    glUniform1f(S.cl.overlap, (CHUNK_SIZE + 1.0f) / CHUNK_SIZE);
    const bool hiz = cull.hizTex != 0 && useFrustum; // #134
    glUniform1i(S.cl.hizOn, hiz ? 1 : 0);
    if (hiz) {
        constexpr int kHizUnit = 7;
        glActiveTexture(GL_TEXTURE0 + kHizUnit);
        glBindTexture(GL_TEXTURE_2D, cull.hizTex);
        glActiveTexture(GL_TEXTURE0);
        glUniform1i(S.cl.hizTex, kHizUnit);
        glUniform2f(S.cl.hizSize, (float)cull.hizW, (float)cull.hizH);
        glUniform1i(S.cl.hizLevels, cull.hizLevels);
        glUniformMatrix4fv(S.cl.prevViewProj, 1, GL_FALSE, MatrixToFloat(cull.hizViewProj));
        glUniformMatrix3dv(S.cl.prevRot, 1, GL_TRUE, cull.hizBody.rot);
        glUniform1d(S.cl.prevScale, cull.hizBody.scale);
        glUniform3d(S.cl.prevOffset, cull.hizBody.offset[0], cull.hizBody.offset[1], cull.hizBody.offset[2]);
        glUniform3f(S.cl.hizCam, cull.hizCam.x, cull.hizCam.y, cull.hizCam.z); // (#910)
        glUniform1f(S.cl.hizNear, cull.hizNear);
    }
    glDispatchCompute((GLuint)((n + 63) / 64), 1, 1);
    if (hiz) { glActiveTexture(GL_TEXTURE0 + 7); glBindTexture(GL_TEXTURE_2D, 0); glActiveTexture(GL_TEXTURE0); }
    if (S.drawCount) {
        // #286: the visible commands compacted in order, and their count (chunk_compact.comp).
        glMemoryBarrier(GL_SHADER_STORAGE_BARRIER_BIT);
        S.compact.use();
        glBindBufferBase(GL_SHADER_STORAGE_BUFFER, 0, S.indirect);
        glBindBufferBase(GL_SHADER_STORAGE_BUFFER, 1, S.compacted);
        glBindBufferBase(GL_SHADER_STORAGE_BUFFER, 2, S.counts);
        glUniform1ui(S.cpCount, (GLuint)n);
        glUniform1ui(S.cpBase, (GLuint)base);
        glDispatchCompute(1, 1, 1);
    }
    glMemoryBarrier(GL_COMMAND_BARRIER_BIT | GL_VERTEX_ATTRIB_ARRAY_BARRIER_BIT);

    // Draw.
    const Matrix viewProj = MatrixMultiply(rlGetMatrixModelview(), rlGetMatrixProjection());
    const State::DrawLocs* dl = nullptr;
    for (const auto& d : S.drawLocs) if (d.shader == shaderId) dl = &d;
    if (!dl) {
        S.drawLocs.push_back({ shaderId, glGetUniformLocation(shaderId, "arenaDraw"), glGetUniformLocation(shaderId, "matViewProj"), glGetUniformLocation(shaderId, "matModel") });
        dl = &S.drawLocs.back();
    }
    const GLint locArena = dl->arena, locVP = dl->viewProj, locModel = dl->model;
    glUseProgram(shaderId);
    if (locArena >= 0) glUniform1i(locArena, 1);
    if (locVP >= 0) rlSetUniformMatrix(locVP, viewProj);
    if (locModel >= 0) rlSetUniformMatrix(locModel, body.rs); // fragment normals: body rotation
    glBindVertexArray(positionsOnly ? S.vaoDepth : S.vao);
    if (S.drawCount) {
        constexpr GLenum kParameterBuffer = 0x80EE; // GL_PARAMETER_BUFFER
        glBindBuffer(GL_DRAW_INDIRECT_BUFFER, S.compacted);
        glBindBuffer(kParameterBuffer, S.counts);
        S.drawCount(GL_TRIANGLES, GL_UNSIGNED_SHORT, (const void*)(size_t)(base * sizeof(Command)), (GLintptr)(base * sizeof(GLuint)), n, 0);
        glBindBuffer(kParameterBuffer, 0);
    } else {
        glBindBuffer(GL_DRAW_INDIRECT_BUFFER, S.indirect);
        glMultiDrawElementsIndirect(GL_TRIANGLES, GL_UNSIGNED_SHORT, (const void*)(size_t)(base * sizeof(Command)), n, 0);
    }
    glBindVertexArray(0);
    if (locArena >= 0) glUniform1i(locArena, 0); // other meshes drawn with this shader use their own uniforms
    glBindBuffer(GL_DRAW_INDIRECT_BUFFER, 0);
    S.draws += n;
    S.flushes++;
    S.queued.clear();
    return n;
}

// Grow ahead of need (#295): a regrow copies the whole buffers (over a GB with the preload ring), a long hitch mid-walk.
// (#1603) Give memory back: new buffers of newV vertices / newI indices, every slot's ranges copied in packed (in slot
// order) and its table entry's offsets rewritten. Index data are relative to the slot's first vertex (the command's
// baseVertex), so they copy as they are. Uploads before it were copied in the same GL stream, so they arrive first.
static bool CompactArena(int newV, int newI) {
    int needV = 0, needI = 0;
    for (const State::SlotRec& r : S.slotRec) if (r.vFirst >= 0) { needV += r.vCount; needI += r.iCount; }
    newV = std::max(newV, needV); newI = std::max(newI, needI);
    const GLuint pos = Regrow(0, 0, (size_t)newV * kPosBytes), attr = pos ? Regrow(0, 0, (size_t)newV * sizeof(Attr)) : 0,
                 ibo = attr ? Regrow(0, 0, (size_t)newI * sizeof(uint16_t)) : 0;
    if (!pos || !attr || !ibo) { // out of video memory: keep what there is
        GLuint made[3] = { pos, attr, ibo };
        for (GLuint b : made) if (b) glDeleteBuffers(1, &b);
        return false;
    }
    auto copy = [](GLuint from, GLuint to, size_t src, size_t dst, size_t bytes) {
        if (!bytes) return;
        glBindBuffer(GL_COPY_READ_BUFFER, from); glBindBuffer(GL_COPY_WRITE_BUFFER, to);
        glCopyBufferSubData(GL_COPY_READ_BUFFER, GL_COPY_WRITE_BUFFER, (GLintptr)src, (GLintptr)dst, (GLsizeiptr)bytes);
    };
    int v = 0, i = 0;
    for (int s = 0; s < (int)S.slotRec.size(); ++s) {
        State::SlotRec& r = S.slotRec[s];
        if (r.vFirst < 0) continue;
        copy(S.pos, pos, (size_t)r.vFirst * kPosBytes, (size_t)v * kPosBytes, (size_t)r.vCount * kPosBytes);
        copy(S.attr, attr, (size_t)r.vFirst * sizeof(Attr), (size_t)v * sizeof(Attr), (size_t)r.vCount * sizeof(Attr));
        copy(S.ibo, ibo, (size_t)r.iFirst * sizeof(uint16_t), (size_t)i * sizeof(uint16_t), (size_t)r.iCount * sizeof(uint16_t));
        r.vFirst = v; r.iFirst = i;
        v += r.vCount; i += r.iCount;
        const GLuint offs[2] = { (GLuint)r.iFirst, (GLuint)r.vFirst }; // TableEntry: iCount, iFirst, vFirst
        WriteTable(s, offs, sizeof(offs), offsetof(TableEntry, iFirst));
    }
    glBindBuffer(GL_COPY_READ_BUFFER, 0); glBindBuffer(GL_COPY_WRITE_BUFFER, 0);
    const int oldV = S.verts.cap, oldI = S.idx.cap;
    GLuint old[3] = { S.pos, S.attr, S.ibo };
    glDeleteBuffers(3, old);
    S.pos = pos; S.attr = attr; S.ibo = ibo;
    S.verts = Ranges{}; S.verts.cap = newV; S.verts.used = v; if (newV > v) S.verts.free[v] = newV - v;
    S.idx = Ranges{}; S.idx.cap = newI; S.idx.used = i; if (newI > i) S.idx.free[i] = newI - i;
    BindAttributes();
    LOG_INFO("Arena", "compacted: %.1f -> %.1f M vertices, %.1f -> %.1f M indices (%.1f / %.1f M in use)\n", oldV / 1e6, newV / 1e6, oldI / 1e6, newI / 1e6, v / 1e6, i / 1e6);
    return true;
}

void TerrainArena_MaybeShrink() {
    if (!S.ok) return;
    const bool lowV = S.verts.cap > 2 * kV0 && S.verts.used < S.verts.cap * 2 / 5;
    const bool lowI = S.idx.cap > 2 * kI0 && S.idx.used < S.idx.cap * 2 / 5;
    if (!lowV && !lowI) { S.lowSince = -1.0; return; }
    const double now = GetTime();
    if (S.lowSince < 0.0) { S.lowSince = now; return; }
    if (now - S.lowSince < 5.0) return; // under 40% for 5 s: not a dip while the view turns
    S.lowSince = -1.0;
    const int newV = lowV ? std::max(kV0, S.verts.used + S.verts.used / 2) : S.verts.cap;
    const int newI = lowI ? std::max(kI0, S.idx.used + S.idx.used / 2) : S.idx.cap;
    CompactArena(newV, newI);
}

void TerrainArena_Reserve(int vertices, int indices) {
    if (!Init()) return;
    if (S.verts.cap < vertices) GrowVerts(vertices);
    if (S.idx.cap < indices) GrowIndices(indices);
}

ArenaStats TerrainArena_Stats() {
    ArenaStats s;
    s.vertices = S.verts.used; s.vertexCapacity = S.verts.cap;
    s.indices = S.idx.used; s.indexCapacity = S.idx.cap;
    s.draws = S.draws; s.flushes = S.flushes;
    s.staged = St.staged; s.direct = St.direct;
    return s;
}

void TerrainArena_Unload() {
    if (St.ok) {
        for (auto& s : St.pending) glDeleteSync(s.fence);
        glDeleteBuffers(1, &St.buf); // unmaps it
    }
    St = Staging{};
    if (!S.ok) { S = State{}; return; }
    GLuint bufs[] = { S.pos, S.attr, S.ibo, S.table, S.list, S.records, S.indirect, S.compacted, S.counts };
    glDeleteBuffers(9, bufs);
    GLuint vaos[] = { S.vao, S.vaoDepth };
    glDeleteVertexArrays(2, vaos);
    S.cull.unload();
    S.compact.unload();
    S = State{};
}

// (#1603 tests) Compact now to 1.5x the use, whatever the usage; true if it did. The visual/arena-compact scenario
// checks the picture is the same after.
bool TerrainArena_CompactForTest() {
    if (!S.ok) return false;
    return CompactArena(std::max(kV0, S.verts.used + S.verts.used / 2), std::max(kI0, S.idx.used + S.idx.used / 2));
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
// (#3040) The staging fence state machine, headless: no GL calls.
TEST(ArenaStagingFence, DeadFenceRetiresSpan) {
    EXPECT_TRUE(FenceRetired(nullptr, GL_INVALID_OPERATION));
    EXPECT_TRUE(FenceRetired((GLsync)1, GL_WAIT_FAILED));
    EXPECT_TRUE(FenceRetired((GLsync)1, GL_ALREADY_SIGNALED));
    EXPECT_TRUE(FenceRetired((GLsync)1, GL_CONDITION_SATISFIED));
    EXPECT_FALSE(FenceRetired((GLsync)1, GL_TIMEOUT_EXPIRED));
}

// (#5241) CPU mirror of lighting.vs's hash3/pvnoise (same constants and cell wrap), so the wrap rule can
// be checked headless: a body-local point sampled through two neighbouring chunks' wrapped origins must
// give the same fragMacro, also across the 7000 m seam and at negative origins.
namespace {
uint32_t MacroHashCell(int x, int y, int z) {
    const uint32_t h0 = (uint32_t)x * 73856093u ^ (uint32_t)y * 19349663u ^ (uint32_t)z * 83492791u;
    const uint32_t h1 = (h0 ^ (h0 >> 13u)) * 1274126177u;
    return (h1 ^ (h1 >> 16u)) >> 8u;
}
double MacroHash3(double x, double y, double z) {
    auto cell = [](double p) { return (int)std::floor(std::fmod(p + 0.5, 289.0)); }; // GLSL: mod(p + 0.5, 289)
    return MacroHashCell(cell(x), cell(y), cell(z)) / 16777216.0;
}
double MacroPvNoise(double x, double y, double z, double cells) {
    const double ix = std::floor(x), iy = std::floor(y), iz = std::floor(z);
    double fx = x - ix, fy = y - iy, fz = z - iz;
    fx = fx * fx * (3.0 - 2.0 * fx); fy = fy * fy * (3.0 - 2.0 * fy); fz = fz * fz * (3.0 - 2.0 * fz);
    auto posMod = [&](double v) { const double r = std::fmod(v, cells); return r < 0.0 ? r + cells : r; }; // GLSL mod: always in [0, cells)
    auto h = [&](double cx, double cy, double cz) { return MacroHash3(posMod(cx), posMod(cy), posMod(cz)); };
    const double x00 = h(ix, iy, iz) + (h(ix + 1, iy, iz) - h(ix, iy, iz)) * fx;
    const double x10 = h(ix, iy + 1, iz) + (h(ix + 1, iy + 1, iz) - h(ix, iy + 1, iz)) * fx;
    const double x01 = h(ix, iy, iz + 1) + (h(ix + 1, iy, iz + 1) - h(ix, iy, iz + 1)) * fx;
    const double x11 = h(ix, iy + 1, iz + 1) + (h(ix + 1, iy + 1, iz + 1) - h(ix, iy + 1, iz + 1)) * fx;
    return (x00 + (x10 - x00) * fy) + ((x01 + (x11 - x01) * fy) - (x00 + (x10 - x00) * fy)) * fz;
}
double MacroAt(double x, double y, double z) {
    return MacroPvNoise(x / 70.0, y / 70.0, z / 70.0, 100.0) * 0.6 + MacroPvNoise(x / 250.0, y / 250.0, z / 250.0, 28.0) * 0.4;
}
// fragMacro for a body-local point sampled through a chunk with the given origin.
double MacroThroughChunk(double bx, double by, double bz, double ox, double oy, double oz, double period) {
    return MacroAt(bx - ox + WrapTexOrigin(ox, period), by - oy + WrapTexOrigin(oy, period), bz - oz + WrapTexOrigin(oz, period));
}
} // namespace

TEST(TexOriginWrap, LongPeriodOnlyWhenRepeatDividesIt) {
    EXPECT_DOUBLE_EQ(TexOriginPeriod(0.05), 7000.0);
    EXPECT_DOUBLE_EQ(TexOriginPeriod(0.5), 7000.0);
    EXPECT_DOUBLE_EQ(TexOriginPeriod(0.005), 7000.0);
    EXPECT_NEAR(TexOriginPeriod(0.1234), 1.0 / 0.1234, 1e-9); // 7000 * 0.1234 is not whole: old short wrap
    EXPECT_DOUBLE_EQ(WrapTexOrigin(-1.0, 7000.0), 6999.0);
    EXPECT_DOUBLE_EQ(WrapTexOrigin(7000.0, 7000.0), 0.0);
}

TEST(TexOriginWrap, MacroContinuousAcrossChunkBorders) {
    const double period = TexOriginPeriod(0.05);
    uint64_t s = 0x5241u;
    auto next = [&]() { s = s * 6364136223846793005ull + 1442695040888963407ull; return (double)(s >> 11) / 9007199254740992.0; };
    for (int i = 0; i < 1000; ++i) {
        // Chunk origins straddling the 7000 m seam and negative space; a border point in body-local coords.
        const double ox = -15000.0 + next() * 30000.0;
        const double oy = -15000.0 + next() * 30000.0;
        const double oz = -15000.0 + next() * 30000.0;
        const double step = 64.0; // chunk size along x
        const double bx = ox + next() * step; // on the shared border plane x = ox + step
        const double by = oy + next() * 64.0, bz = oz + next() * 64.0;
        const double a = MacroThroughChunk(bx, by, bz, ox, oy, oz, period);
        const double b = MacroThroughChunk(bx, by, bz, ox + step, oy, oz, period);
        EXPECT_LT(std::fabs(a - b), 1e-9) << "border " << i << " ox=" << ox;
    }
}

// (#5241) Along one 400 m line, 1 m steps, sampled through 64 m chunks: the short 20 m wrap jumps at
// chunk borders, the long wrap does not (smooth noise slope only).
TEST(TexOriginWrap, ShortWrapJumpsLongWrapDoesNot) {
    auto maxJump = [](double period) {
        double prev = 0.0, worst = 0.0;
        for (int x = 0; x <= 400; ++x) {
            const double ox = std::floor(x / 64.0) * 64.0;
            const double v = MacroThroughChunk(x, 123.4, -56.7, ox, 0.0, 0.0, period);
            if (x > 0) worst = std::max(worst, std::fabs(v - prev));
            prev = v;
        }
        return worst;
    };
    const double shortJump = maxJump(20.0), longJump = maxJump(TexOriginPeriod(0.05));
    printf("5241 line: max 1 m jump short wrap %.4f, long wrap %.4f\n", shortJump, longJump);
    EXPECT_GT(shortJump, 0.05) << "short wrap must jump at a chunk border";
    EXPECT_LT(longJump, 0.02) << "long wrap stays smooth (noise slope only)";
}

// (#5718) tpFar's factor covers a whole number of repeats over the wrap period, so the coarse layer
// does not step at chunk borders or the 7000 m seam; the short period keeps today's 0.21.
TEST(TexOriginWrap, FarTexFactorWholeRepeatsOverPeriod) {
    for (double ts : { 0.05, 0.5, 0.005 }) {
        const double period = TexOriginPeriod(ts);
        const double repeats = FarTexFactor(ts) * ts * period;
        EXPECT_NEAR(repeats, std::round(repeats), 1e-9) << "texScale " << ts;
    }
    EXPECT_DOUBLE_EQ(FarTexFactor(0.05), 74.0 / 350.0);
    EXPECT_DOUBLE_EQ(FarTexFactor(0.1234), 0.21); // short period: today's look
}

// (#2433) The arena reserve phase's detail text.
TEST(ArenaReserveDetail, NamesTheReservedSizes) {
    EXPECT_EQ(ArenaReserveDetail(5000000, 15000000), "5000000 vertices, 15000000 indices reserved");
    EXPECT_EQ(ArenaReserveDetail(0, 0), "0 vertices, 0 indices reserved");
}

TEST(ArenaFadeWrites, FadeWritesCountedOncePerFlush) {
    Profiler_Enable(true);
    Profiler_Reset();
    Prof::Frame(); // first Frame starts the frame clock; the second records one frame
    NoteFadeTableWrite(); NoteFadeTableWrite(); NoteFadeTableWrite();
    ReportFadeTableWrites(); // reports 3 and resets
    ReportFadeTableWrites(); // nothing left: no second report, mean stays 3
    Prof::Frame();
    const std::string j = Profiler_SummaryJson();
    Profiler_Enable(false);
    Profiler_Reset();
    EXPECT_NE(j.find("\"name\": \"arena fade table writes\", \"mean\": 3, \"max\": 3, \"last\": 3"), std::string::npos) << j;
}

// (#939) Writes merge into one range covering every written entry; Take clears it.
TEST(ArenaTableDirty, TakenRangeCoversEveryWrittenEntry) {
    DirtyRange d;
    constexpr long long E = (long long)sizeof(TableEntry); // 64 bytes per slot
    std::vector<std::pair<long long, long long>> written;
    auto mark = [&](int slot, size_t off, size_t bytes) {
        d.Mark(slot * E + (long long)off, slot * E + (long long)off + (long long)bytes);
        written.push_back({ slot * E + (long long)off, slot * E + (long long)off + (long long)bytes });
    };
    mark(5, offsetof(TableEntry, clip), 4 * sizeof(float));         // Queue's fade write
    mark(2, 0, sizeof(TableEntry));                                  // Upload's whole-entry write
    mark(400, offsetof(TableEntry, iFirst), 2 * sizeof(GLuint));     // Compact's rewrite
    long long lo, hi;
    d.Take(lo, hi);
    for (const auto& w : written) { EXPECT_LE(lo, w.first); EXPECT_GE(hi, w.second); }
    EXPECT_EQ(lo, 2 * E);
    EXPECT_EQ(hi, 400 * E + (long long)offsetof(TableEntry, iFirst) + 2 * (long long)sizeof(GLuint));
    d.Take(lo, hi); // cleared: a second take is empty
    EXPECT_EQ(lo, -1);
    EXPECT_EQ(hi, -1);
}

TEST(ArenaTableShadow, WriteTableMarksCoalescedRange) {
    S.shadow.assign(8, TableEntry{});
    S.tableDirty = DirtyRange{};
    const float c[4] = { 1.0f, 2.0f, 3.0f, 0.5f };
    WriteTable(5, c, sizeof(c), offsetof(TableEntry, clip));
    TableEntry e{}; e.iCount = 7;
    WriteTable(2, &e, sizeof(e));
    long long lo, hi;
    S.tableDirty.Take(lo, hi);
    EXPECT_EQ(lo, 128); // slot 2 * 64
    EXPECT_EQ(hi, 352); // slot 5 * 64 + offsetof(clip) 16 + 16 bytes
    EXPECT_FLOAT_EQ(S.shadow[5].clip[3], 0.5f);
    EXPECT_EQ(S.shadow[2].iCount, 7u);
    S.shadow.clear();
    S.tableDirty = DirtyRange{};
}

// (#4869) Queue by slot: the table is written only when clip or fade changed; slots are listed in call order.
TEST(ArenaQueue, SlotQueueWritesOnlyChangesAndKeepsOrder) {
    S.shadow.assign(8, TableEntry{});
    S.tableDirty = DirtyRange{};
    S.queued.clear();
    long long lo, hi;
    TerrainArena_Queue(3, { 1.0f, 2.0f, 3.0f }, 0.5f);
    S.tableDirty.Take(lo, hi);
    EXPECT_EQ(lo, 3 * (long long)sizeof(TableEntry) + (long long)offsetof(TableEntry, clip));
    EXPECT_FLOAT_EQ(S.shadow[3].clip[0], 1.0f);
    EXPECT_FLOAT_EQ(S.shadow[3].clip[3], 0.5f);
    TerrainArena_Queue(1, { 0.0f, 0.0f, 0.0f }); // equal to the entry: no write
    TerrainArena_Queue(3, { 1.0f, 2.0f, 3.0f }, 0.5f);
    TerrainArena_Queue(-1, { 9.0f, 9.0f, 9.0f }); // no slot: not listed
    S.tableDirty.Take(lo, hi);
    EXPECT_EQ(lo, -1);
    EXPECT_EQ(S.queued, (std::vector<GLuint>{ 3, 1, 3 }));
    S.queued.clear();
    S.shadow.clear();
    gFadeTableWrites = 0;
}
#endif
