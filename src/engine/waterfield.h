#ifndef WATERFIELD_H
#define WATERFIELD_H

// One voxel water field (#360, Plan 8 item 3).
//
// Water anywhere = generated water (the sea, rivers, lakes and ponds: open cells under their basin's level,
// PlanetField::waterSourceAt, computed on demand and never stored) overridden by the simulation's regions
// (fluid.h): a published brick of 16^3 one-metre cells is the truth for its cells - water, no water (a drained
// pond) or solid - and everything outside the bricks is generated.
//
// The simulation publishes an immutable Snapshot every tick it changes something; chunk builds (worker
// threads), queries and the water-only chunk rebuilds read it without locks. The chunk mesher draws every
// fluid surface from it at every level of detail (MeshChunkWater, voxel.cpp): there are no per-brick meshes.

#include <raylib.h>
#include <array>
#include <cstdint>
#include <memory>
#include <unordered_map>
#include <vector>

namespace WaterField {

constexpr int kBrick = 16, kBrick3 = kBrick * kBrick * kBrick;
static_assert(kBrick == 16, "ChunkSampler::brickAt / cellAt index with >> 4 and & 15");
// Cell flags (fluid.cpp): solid; a source (infinite generated water, held at its level); inside generated
// infinite water; open only because of an edit; a sink (a source that also takes water in and drops what is
// over its level: the downstream end of a released river reach, #361); the fluid kind in bits 5-7.
constexpr uint8_t kSolid = 1, kSource = 2, kStatic = 4, kDug = 8, kSink = 16;
constexpr int kKindShift = 5;
constexpr uint8_t kKindMask = 0xE0;
inline int CellKind(uint8_t fl) { return fl >> kKindShift; }
inline int CellIdx(int x, int y, int z) { return x + y * kBrick + z * kBrick * kBrick; }
inline int64_t BrickKey(int i, int j, int k) { return ((int64_t)(i + 1024) << 22) | ((int64_t)(j + 1024) << 11) | (int64_t)(k + 1024); }
struct Brick;
using SiteMap = std::unordered_map<int64_t, std::shared_ptr<const Brick>>;
inline int FloorDiv(int a, int b) { return a >= 0 ? a / b : -((-a + b - 1) / b); }

struct Brick {
    std::array<uint8_t, kBrick3> fill{}, flags{}; // fill: the simulated water (queries, buckets, pumps: volume is exact)
    std::array<uint8_t, kBrick3> drawn{};         // the drawn water: easing toward fill (#366), read only by the chunk mesher
    std::array<uint8_t, kBrick3> shut{}; // the share of an open cell that is ground, at its bottom (#454): holds 255 - shut, water stands at shut + fill
    uint32_t hand[8] = {}; // (#3453) a bit a column (x + 16 y): the height surface draws it (a simple column in a brick with a tile); the mesher flags its top surface
    uint8_t kinds = 0; // bit k: some cell holds fluid of kind k
    bool moving = false; // its water is moving (awake, or for a hold after): its drawn current is forced, not only estimated (#649, #677)
    std::vector<int16_t> flow; // the drawn current (#677, #695): per column (x + 16 y) the solver's flow at its surface along the site's east, north (cm/s); empty: none
};

// The simulation's cell edge (m, Plan 10 W4c #642): every cell <-> metre conversion goes through it. RAYLIBGAME_FLUID_CELL
// overrides it (A/B). A cell holds 255 fill units: CellSize()^3 m^3.
float CellSize();
// The thinnest water drawn as a film (fill units, ~0.5 cm; #3420): a ground-resting cell holding at least this is drawn, whether its brick is
// awake or asleep; thinner is not. fluid.cpp redraws a cell that crosses it.
int FilmMinFill();
inline float CellVolume() { const float c = CellSize(); return c * c * c; }

// A simulated region: a tangent frame (east, north, up: unit axes) of CellSize() cells anchored at `origin`.
struct Site {
    uint64_t body = 0;
    Vector3 origin{}, e{}, n{}, u{};
    Vector3 lo{ 1e30f, 1e30f, 1e30f }, hi{ -1e30f, -1e30f, -1e30f }; // body-local bounds of its bricks
    // (#472) Shared by pointer; only the publisher writes it.
    std::shared_ptr<const SiteMap> bricks = std::make_shared<const SiteMap>();

    // Site coordinates of a body-local point, in cells (continuous).
    void frame(Vector3 local, float& fx, float& fy, float& fz) const {
        const Vector3 d = { local.x - origin.x, local.y - origin.y, local.z - origin.z };
        const float inv = 1.0f / CellSize();
        fx = (d.x * e.x + d.y * e.y + d.z * e.z) * inv;
        fy = (d.x * n.x + d.y * n.y + d.z * n.z) * inv;
        fz = (d.x * u.x + d.y * u.y + d.z * u.z) * inv;
    }
    const Brick* brick(int bi, int bj, int bk) const {
        auto it = bricks->find(BrickKey(bi, bj, bk));
        return it == bricks->end() ? nullptr : it->second.get();
    }
    // A cell by site coordinates: false if no brick holds it.
    bool cell(int ci, int cj, int ck, uint8_t& fill, uint8_t& flags) const {
        const int bi = FloorDiv(ci, kBrick), bj = FloorDiv(cj, kBrick), bk = FloorDiv(ck, kBrick);
        const Brick* b = brick(bi, bj, bk);
        if (!b) return false;
        const int i = CellIdx(ci - bi * kBrick, cj - bj * kBrick, ck - bk * kBrick);
        fill = b->fill[i]; flags = b->flags[i];
        return true;
    }
    // The same with the cell's ground share (#454).
    bool cell(int ci, int cj, int ck, uint8_t& fill, uint8_t& flags, uint8_t& shut) const {
        const int bi = FloorDiv(ci, kBrick), bj = FloorDiv(cj, kBrick), bk = FloorDiv(ck, kBrick);
        const Brick* b = brick(bi, bj, bk);
        if (!b) return false;
        const int i = CellIdx(ci - bi * kBrick, cj - bj * kBrick, ck - bk * kBrick);
        fill = b->fill[i]; flags = b->flags[i]; shut = b->shut[i];
        return true;
    }
    // Body-local corners of a brick (its bounds), for dirty regions and the site's bounds.
    void brickBounds(int bi, int bj, int bk, Vector3& blo, Vector3& bhi) const;
    void cellBounds(int i0, int j0, int k0, int i1, int j1, int k1, Vector3& blo, Vector3& bhi) const; // cells [i0, i1) x ...
};

struct Snapshot {
    uint64_t seq = 0;
    std::vector<Site> sites;
};
using SnapshotPtr = std::shared_ptr<const Snapshot>;

// The latest published snapshot (never null; empty before the first publish).
SnapshotPtr Current();
// The simulation publishes a new snapshot with the body-local boxes whose water changed (the chunks there redraw).
struct Dirty { uint64_t body; Vector3 lo, hi; int mag = 255; }; // mag: the largest fill change in it (255: new, solidity, kind)
void Publish(SnapshotPtr snap, std::vector<Dirty>&& dirty);
void Clear();                         // a new world / a load
void TakeDirty(std::vector<Dirty>& out); // main thread: boxes since the last call

// A point's state in the published field: -1 not in a simulated cell (ask the generated water), else the
// fill (0-255) of fluid kind `kind` (other kinds and solid count as 0). `frac`: the point's height in its cell.
int CellFill(const Snapshot& s, uint64_t body, Vector3 local, int kind, float* frac = nullptr, uint8_t* flagsOut = nullptr);

// Chunk meshing: the fluid surface of the published cells around one chunk as a density (ISO-based, the same
// gradient as the generated water so both meet as one surface).
class ChunkSampler {
public:
    // probeOnly: just whether any() (no dense caches, stops at the first site; for the main thread).
    ChunkSampler(const Snapshot* snap, uint64_t body, Vector3 lo, Vector3 hi, bool probeOnly = false);
    bool any() const { return !sites.empty(); }  // some published brick reaches the box
    uint8_t kinds() const { return kindMask; }    // fluid kinds present (bit k)
    // Water density (ISO + gradient * (surface - height)) of kind `kind` at a body-local point; false where no
    // published cell covers it (the generated water decides there).
    bool density(Vector3 p, int kind, float& wd);
    bool covered(Vector3 p) const;
    bool moving(Vector3 p) const;                 // a covered point's water is moving (its brick is awake, #649)
    // (#3453) The height surface draws the column under a point at the water's surface (Brick::hand; the brick holding the point
    // or the one under it, a surface can lie on a border).
    bool handedOver(Vector3 p) const;
    // Metres of fluid in the column under a covered point (up to 8), for the shader's depth tint.
    float depthBelow(Vector3 p, int kind);
    // The surface's downhill direction (body-local, along the surface, unit) and slope (rise over run) at a point, from the
    // column surfaces either side (#677: simulated water gets a current to draw); false where no column covers it.
    bool slope(Vector3 p, int kind, Vector3& downhill, float& grade);
    // The debug view (#695): the solver's own flow at a point (the cell there or the one under it, the faster), direction
    // (body-local, unit) and speed (m/s); false where no published flow covers it.
    bool simFlow(Vector3 p, Vector3& dir, float& speed) const;
    // The middle (body-local) of the published cell holding a point, if that cell is open and holds fluid of `kind` (#1773: the
    // mesher draws water near placed blocks only where such middles are).
    bool wetCellMiddle(Vector3 p, int kind, Vector3& mid) const;
    // (#3420) The film's real depth (m of water over the ground) at a point, blended over the four nearest columns as density() does:
    // a drawn film column (a ground-resting cell of FilmMinFill()..63 units with nothing wet above it) counts its water, a dry or
    // undrawn-thin one counts 0. False where nothing of it is a film, where any of the four holds other water (deep water, a layer on
    // water: not a film, #2760) or lies in no published brick, or where the column is generated water; `depth` is then untouched. The
    // mesher drapes the film's vertices on the terrain with it (voxel.cpp).
    bool filmDepth(Vector3 p, int kind, float& depth) const;
private:
    std::vector<const Site*> sites;
    uint8_t kindMask = 0;
    std::unordered_map<int64_t, float> memo; // (site, cell, kind) -> surface height
    // Per site, over the chunk's box in site cells (+2 margin): water surfaces (NaN: not yet asked) and which bricks are
    // published (#423: the blended density asks four columns a sample; hashing every one doubled a water rebuild).
    struct Dense { int c0[3] = {}, n[3] = {}, b0[3] = {}, bn[3] = {}; std::vector<float> surf; std::vector<const Brick*> brick; };
    std::vector<Dense> dense;
    bool blend = true; // blend columns (#423): only in fine chunks (samples finer than a cell); coarse ones gain nothing (#381)
    const Brick* brickPtr(int si, int bi, int bj, int bk) const; // by brick coordinates, through the dense cache
    bool brickAt(int si, int ci, int cj, int ck) const { return brickPtr(si, ci >> 4, cj >> 4, ck >> 4) != nullptr; }
    // A column of a brick holding only generated infinite water as generated (#1091): every wet cell is a kStatic source
    // (held at the generated level), none is dug; a dry undug one too in a brick that holds such water (#1590). The mesher draws it as the generated water (its
    // smooth shore band), not with the simulation's film and sheet rules. Memoised per (site, column, brick layer).
    bool generatedColumn(int si, int ci, int cj, int ck) const;
    mutable std::unordered_map<int64_t, bool> genMemo;
    bool holdsGenerated(int si, int bi, int bj, int bk) const; // some cell holds water at the generated level (kStatic)
    mutable std::unordered_map<int64_t, bool> heldMemo;
    bool cellAt(int si, int ci, int cj, int ck, uint8_t& fill, uint8_t& flags) const; // Site::cell through the cache
    bool cellAt(int si, int ci, int cj, int ck, uint8_t& fill, uint8_t& flags, uint8_t& shut) const; // with the ground share (#454)
    float surface(int si, int ci, int cj, int ck, int kind);
    float openSurface(int si, int ci, int cj, int ck, int kind, int depth);
    bool FilmOnGround(int si, int ci, int cj, int ck, int sh, int kind) const; // (#2760) a wet cell resting on ground, not on water
};

} // namespace WaterField

#endif
