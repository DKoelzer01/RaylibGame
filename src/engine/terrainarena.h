#ifndef TERRAINARENA_H
#define TERRAINARENA_H

// Terrain mesh arena (Plan 6 steps 1-2, #144 / #145): every chunk's terrain mesh lives in shared buffers
// (ranges allocated per chunk, freed on rebuild), and a body's chunks draw with ONE
// glMultiDrawElementsIndirect per pass.
//
// Positions sit in their own buffer (the shadow passes read only them), the other attributes interleaved.
// Each chunk also has a slot in a GPU-resident chunk table (origin, size, overlap clip, its index range).
// Per pass the CPU only lists the slots of the LOD-selected chunks; a compute pass (chunk_cull.comp) places
// them (double precision), culls them against the view frustum or the shadow light's column and writes the
// indirect commands (culled: instanceCount 0, so the near-first order holds) and per-draw records (model rows,
// texturing origin, clip). The records are instanced attributes (locations 9-13) picked by each command's
// baseInstance; lighting.vs / depth.vs take this path when the uniform `arenaDraw` is 1, and the fragment
// shader's matModel is the body's rotation (shared by its chunks).
//
// The game requires GL 4.3 (#185). TerrainArena_Available() is false only with RAYLIBGAME_ARENA=0 or if the cull shader
// fails to compile (e.g. no fp64): then chunks keep their own raylib meshes and per-chunk draws.

#include <raylib.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

struct ChunkMeshData;
struct ArenaPacked;
struct Frustum;

struct ArenaAlloc {
    int vFirst = -1, vCount = 0;   // vertices
    int iFirst = -1, iCount = 0;   // indices (16-bit, relative to vFirst: the command's baseVertex)
    int slot = -1;                 // chunk table entry
    bool valid() const { return slot >= 0 && iCount > 0; }
};

// (#5241) The chunk origin fed to lighting.vs is wrapped to a LONG period, not the texture repeat, so
// fragMacro (70/250 m features) does not jump at chunk borders; lighting.vs folds it back to the short
// repeat for fragTexPos. 7000 m is a multiple of 20 m (texture repeat at texScale 0.05), 70 m and 250 m,
// so the periodic macro noise repeats exactly at the wrap. A texScale whose repeat does not divide 7000
// keeps the old short wrap (today's behaviour for that body).
inline constexpr double kTexOriginLongPeriod = 7000.0;
inline double TexOriginPeriod(double texScale) {
    const double period = 1.0 / std::max(texScale, 1e-6);
    const double repeats = kTexOriginLongPeriod * std::max(texScale, 1e-6);
    return std::fabs(repeats - std::round(repeats)) < 1e-3 ? kTexOriginLongPeriod : period;
}
inline double WrapTexOrigin(double v, double period) {
    const double r = std::fmod(v, period);
    return r < 0.0 ? r + period : r;
}
// (#5718) The coarse texture layer (lighting.fs tpFar) samples at texFarFactor * the unfolded position, so over
// the long wrap it must cover a whole number of repeats, or the layer steps at the wrap seam (and, folded to
// the 20 m repeat, at every chunk border). On the short period today's 0.21 stands.
inline double FarTexFactor(double texScale) {
    const double period = TexOriginPeriod(texScale);
    if (period >= kTexOriginLongPeriod) {
        const double repeats = period * std::max(texScale, 1e-6);
        return std::round(0.21 * repeats) / repeats;
    }
    return 0.21;
}

// How a body places its chunks (ChunkPlacer): model = [rot * scale | offset + rot * origin * scale].
struct ArenaBody {
    double rot[9] = { 1, 0, 0, 0, 1, 0, 0, 0, 1 };  // row-major
    double scale = 1.0;
    double offset[3] = { 0, 0, 0 };                 // body position - render origin
    Matrix rs{};                                    // rot * scale as a raylib matrix (the fragment shader's matModel)
    double texPeriod = 20.0;                        // chunk-origin wrap (m): long period (#5241), else the texture repeat
};
// What a pass culls against: the view frustum (render space; null = none) and, for shadow passes, the light
// box's column in body-local space (radius <= 0: none).
struct ArenaCull {
    const Frustum* frustum = nullptr;
    Vector3 colPoint{}, colDir{};
    float colRadius = -1.0f;
    // Hi-Z occlusion (#134, main pass only): last frame's min-depth pyramid with the view-projection and the body placement
    // that frame drew with (chunks are tested where they stood then, so the planet's spin doesn't skew it). hizTex 0: off.
    unsigned hizTex = 0;
    int hizW = 0, hizH = 0, hizLevels = 0;
    Matrix hizViewProj{};
    ArenaBody hizBody{};
    Vector3 hizCam{};         // (#910) body-local camera: nodes within hizNear of it are never Hi-Z culled
    float hizNear = 0.0f;
};

bool TerrainArena_Available();
ArenaAlloc TerrainArena_Upload(const ChunkMeshData& data);  // main thread; fills the table entry from data.key
// #302: the packed vertex attributes (positions stay apart). Any thread; mesh workers call it once the arena is up
// (TerrainArena_PackOnWorkers) and leave the result in ChunkMeshData::arena for the upload.
void TerrainArena_Pack(const ChunkMeshData& data, ArenaPacked& out);
bool TerrainArena_PackOnWorkers();
void TerrainArena_Free(ArenaAlloc& a);

// Drawing: queue the LOD-selected chunks of one body (with their current chunk-local clip), then flush with
// the pass's shader already bound (ChunkBatch did that: textures, palette, occluder).
// fade (#243): the LOD cross-fade, 0 none; (0, 1) fading in (the share of pixels shown); (-1, 0) fading out (the share
// of pixels already given to its replacement). The terrain shader dithers with it (lighting.fs).
// By slot (the caller checked valid()), so a pass over a body's flat records never touches the chunk (#4869). clip (chunk-local)
// and fade (#243, clip.w) are written to the table only when they differ from what it holds.
void TerrainArena_Queue(int slot, Vector3 clip, float fade = 0.0f);
// Culls and draws what was queued (one compute dispatch + one MDI), then clears the queue. Returns the
// number queued (drawn or culled).
int TerrainArena_Flush(unsigned int shaderId, bool positionsOnly, const ArenaBody& body, const ArenaCull& cull);

struct ArenaStats { int vertices = 0, vertexCapacity = 0, indices = 0, indexCapacity = 0, draws = 0, flushes = 0; long long staged = 0, direct = 0; }; // uploads through the staging ring / glBufferSubData (#286)
ArenaStats TerrainArena_Stats();
void TerrainArena_PaletteUse(long long out[17]); // #480: packed chunks by distinct materials (index 1-16)
void TerrainArena_Reserve(int vertices, int indices); // capacity at least this (one regrow each), e.g. behind a loading screen
void TerrainArena_MaybeShrink(); // (#1603) once a frame: under 40% used for 5 s, compact to 1.5x the use (never under the first size)
bool TerrainArena_CompactForTest(); // (#1603 tests) compact now (1.5x the use)
void TerrainArena_Unload();

#endif
