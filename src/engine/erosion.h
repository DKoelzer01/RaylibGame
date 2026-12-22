#ifndef EROSION_H
#define EROSION_H

// Erosion bake (Plan 7, #351): stream-power erosion with uplift over the whole planet, run once per world at creation
// and stored beside the save.
//
// Step 1 (#355), the planet at ~200 m on a cube-sphere grid: the input height (the noise land) is the uplift map; the
// land rises where it is high, rivers carve it until uplift and erosion balance, and the result is rescaled to the
// input's height range. Per step: implicit stream power (Braun & Willett 2013, n = 1), receivers first; a talus limit
// (slopes steeper than the rock holds slump). Every `floodEvery` steps: a priority flood from the sea (filled heights,
// receivers, an order) and the drainage area. Rock: hard regions hold steeper faces; strata regions alternate hard
// caprock and soft layers (mesas, plateaus, cliff bands).
//
// Step 2 (#356), each cube face again at 4x the resolution (~50 m), from the coarse result, with a margin past the
// face edges so rivers cross them; sampling blends the faces over the margins. land() reads the height: the fine grid
// for fine footprints, the coarse one for coarse footprints (no aliasing far away).
//
// Deterministic: the same input gives the same grids, hashed (the multiplayer world fingerprint, #316).

#include <raylib.h>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <string>
#include <vector>
#include "strata.h"

using StrataFn = std::function<StrataColumn(Vector3, float)>; // #587: the rock column at a direction and its input height (m; #1990: the biome bake multipliers read it)

// Bump with any change to the bake's code (Simulate, SetRock, the refinement, the pond extraction): a cache from
// another version or other parameters is baked again rather than loaded (#355 review).
constexpr uint32_t kErosionBakeVersion = 40; // 40: the cliff-band field on the flow grid, stored as a section after ERO9 (#2527); 39: the pond biome share is applied inside the bake, before the hash (#2526); 38: the B faces' filled levels flood the stored surface h0, not the corner-worn h (#3850); 37: the swamps' low floor is in the bake's input ground (#2524); 36: the climate shapes the strata (caprock where dry, karst where humid; #1990 step 4) and skewed, lenticular beds with fault throw (#2064); 35: + the cut grid (ERO9) and the bake fields for the biome (#1989); 34: the biome shapes the bake (biomes.txt `bake`: erodibility, talus, creep, glacial per variant, #1990); 33: terrain v2 option B by default: 100 m coarse cells, 50 m routing, coarse dt 4, B on every face (#1988, #1957; user 2026-11-27); 32: creep spares only hollows 0.4 m+ deep, shallow pits drain (#2018); 31: 30 with the deterministic libm of 28-29 (#1905, #1967); 30: creep never fills the fine pass's hollows (ponds, #1965); 28-29: deterministic libm (#1967); 27: hillslope diffusion, random receivers (#1884); 26: varied talus limits, lateral erosion on the fine grid (#633); 25: final drainage, diagonal channel corners worn, channels in the bake (#547); 22: graded canyon floors (#544), divides past 400 m of cut; 19: formations kept inside the elevation bound; 18: // 18: glacial 2.0 (#548); 17: // 16: volcanoes (#593); 15: karst (#592); // 13: fold outcrops raised in the bake input; 12: folded strata (#591); 11: narrower fault steps; 10: fault scarps in the bake input (#590); 9: canyons in the bake input (#544); 8: rock strata (#587); 7: the noise seed offsets changed (#532); 6: wind (aeolian) erosion, #370
struct ErosionParams {
    float cell = 100.0f;      // m (#1988: 200 -> 100, option B), coarse cell at a face centre (gnomonic cells shrink toward the face edges)
    int steps = 400;
    int floodEvery = 10;      // steps between drainage recomputes
    float k = 0.01f;          // stream-power coefficient (per step, area in m^2, m = 0.5)
    float m = 0.5f;
    float uplift = 2.0f;      // m per step at the highest input (6 with start 0.1 flattened narrow coastal ranges)
    float talusSoft = 0.7f;   // max slope (rise / run) in soft rock (~35 deg)
    float talusHard = 1.7f;   // in hard rock (~60 deg): rock faces
    int refine = 2;           // (#1988: 4 -> 2: the 50 m routing grid) fine cells per coarse cell (0: no refinement)
    int refineSteps = 100;
    int margin = 64;          // fine cells past each face edge
    float glacial = 2.0f;     // (#548: 1.5 -> 2, slightly stronger carving) glacial erosion rate (x the fluvial rate at 1 km^2 of drainage); 0: none (#358)
    float glacialLine = 900.0f; // m: the ice-age snowline at the equator (falls to sea level by latitude ~0.8)
    float wind = 1.0f;        // aeolian erosion strength on dry land (#370; 0: none, e.g. airless bodies). Scales the
                              // per-step deflation on windward faces and the sand carried downwind.
    uint64_t landKey = 0;     // the input land's generation parameters (WorldGenParams::key, #504; 0: the defaults)
    uint64_t biomeKey = 0;    // #1990: a hash of biomes.txt's bake multipliers (0: the uncoupled bake, RAYLIBGAME_BAKE_BIOME=0)
    float start = 1.0f;       // the land starts at this fraction of the input: 1 carves into the input relief (0.1 grew
                              // it from low land: heights then follow river length, so narrow coastal ranges came out low)
    float hillslope = 15.0f;  // #1884: hillslope diffusion (soil creep), m^2 per step: softens crests and the shoulders of
                              // V-notches (user 2026-11-26: 15, not 40, to keep the gullies and sharper crests; 0: off)
    bool randomReceivers = true; // #1884: each flood gives a cell a receiver among its lower neighbours, odds by slope,
                              // instead of the steepest one: channels stop following the 8 grid directions (false: steepest)
    int bFace = 6;            // #1988 terrain v2 option B on this cube face (0-5), every face (6, the default) or none (-1: A). A B face skips the 50 m refinement; its fine
                              // grid is the coarse surface resampled, and its detail comes at chunk time (-1: none)
    float coarseDt = 4.0f;    // #1957: the coarse pass runs steps / coarseDt steps, each coarseDt times larger (implicit stream power:
                              // stable; dt 4: 21 s -> 6 s at the same landforms; user 2026-11-27). 1: the 400 small steps
};
uint64_t ErosionParamsKey(const ErosionParams& p); // FNV-1a over every field and kErosionBakeVersion
bool BakeRiversOld(); // #547 A/B: RAYLIBGAME_RIVERS_OLD=1 = the 200 m river network and its carving (no final drainage in the bake)
float NoiseSeedSpanUnits(); // voxel.cpp (#532): the noise seed offset span, in the cache key when not the default

// #2527: river gorge walls climb bed by bed where the bake's cliff-band field marks the ground. Off unless
// RAYLIBGAME_GORGE_WALLS=1; off is the smooth valley profile everywhere, as before (runtime only: no bake or cache change;
// a variable so a scenario can A/B it).
inline bool gGorgeWalls = getenv("RAYLIBGAME_GORGE_WALLS") && getenv("RAYLIBGAME_GORGE_WALLS")[0] == '1';

inline bool gGorgePool = true; // SCRATCH: the gorge scenario counts the pool walls alone
// #2527: the pool walls raise the ground by no more than the fall's drop. RAYLIBGAME_GORGE_CAP=0: up to the uncut ground.
inline bool gGorgeCap = !(getenv("RAYLIBGAME_GORGE_CAP") && getenv("RAYLIBGAME_GORGE_CAP")[0] == '0');
inline bool gGorgeTrace = false; // SCRATCH: carve() prints its terms

class PlanetErosion {
public:
    // Ponds (#360): the small closed depressions the 50 m refinement left (at most 12 cells): centre, a radius, the
    // spill level (m above sea level) and depth. Water levels come from these; PlanetField places its ponds here.
    struct Pond { Vector3 dir; float r, level, depth; };
    // height(dir, footprint): the input height (m above sea level), thread-safe. `threads` for sampling and faces.
    // strata (#587): the rock column per cell (layer hardness and erodibility); empty: the old hardness noise and bands.
    // pondKeep (#2526): the biome pond share (#1990's rule) applied to the ponds inside the bake, before the hash; empty: every pond kept.
    void build(const std::function<float(Vector3, float)>& height, float planetRadius, unsigned int seed, const ErosionParams& p, int threads, const StrataFn& strata = StrataFn(), const std::function<bool(const Pond&)>& pondKeep = std::function<bool(const Pond&)>());
    // The baked height (m above sea level) at dir for a sample footprint (m): fine grid under 2 fine cells, else coarse.
    float heightAt(Vector3 dir, float footprint) const;
    // The height and its uphill gradient (m per m, in the tangent plane at dir): central differences one cell apart, so
    // the gradient is continuous (the gullies' direction must not jump at cell borders).
    struct Slope { float h; Vector3 grad; };
    Slope slopeAt(Vector3 dir, float footprint) const;
    bool ready() const { return n > 0; }
    bool save(const std::string& path) const;          // ERO6: the params key, deltas, split bytes, deflated in 16 pieces; the ponds; the hash; written to path.tmp, then renamed
    bool load(const std::string& path, float planetRadius, unsigned int seed, uint64_t paramsKey); // false: missing, other seed, radius, parameters or code version
    static bool PeekHash(const std::string& path, uint64_t& hash); // (#998) a cache file's hash from its header, without loading it
    static bool PeekKey(const std::string& path, uint64_t& key, unsigned& seed); // (#4787) the header's bake key and seed, without loading it
    uint64_t hash() const { return hashValue; }
    float buildSeconds = 0.0f, coarseSeconds = 0.0f, refineSeconds = 0.0f, maxCut = 0.0f, maxRaise = 0.0f;
    std::string profile;      // #605: seconds per pass of the last build()
    float heightScale = 1.0f; // #587: the bake's result = its simulation heights x this (strata are laid in simulation heights)
    int cells() const { return 6 * n * n; }
    int bFace = -1;           // #1988: the option B face (ErosionParams::bFace; set by build and after a load)
    float bWeight(Vector3 dir) const; // 1 on the B face (TerrainBDetail at chunk time), 0 off it, blended across its edge
    // #1988 (option B): a river node's direction moved along a smooth noise field (the meander; dir unchanged off B), and
    // the m to lower the ground at dist m from a river whose water is at level (its valley; 0 off B and past the rim).
    Vector3 meanderShift(Vector3 dir, float area) const;
    struct ValleyNoise { float w, d, p; }; // the valley's width, depth cap and cross-profile along it, each -1..1
    ValleyNoise valleyNoise(Vector3 dir) const;
    // #2524: a valley's cross-section: its rim's distance from the river's centreline (m), the most it cuts (m), the flat
    // floor's share of the rim distance and the wall's exponent (1.0: a V .. 2.2: a U). From a river's half width and the
    // noise at a place. A river network stores one per node (RiverNetwork::Piece), so a valley is a record of its river;
    // valleyCut with a half width takes the shape at dir itself (the rule before, and the river cache key's fingerprint).
    struct ValleyShape { float rim, depth, floorShare, wallExp; };
    static ValleyShape valleyShape(float halfWidth, const ValleyNoise& vn);
    // #2527: what the gorge walls need at dir, fetched once per sample: weight 0..1 (0: the smooth profile), joint = m the
    // wall foot steps out here (joint blocks), warp = m the beds are shifted here (the strata's own two warp noises).
    struct GorgeSample { float weight = 0.0f, joint = 0.0f, warp = 0.0f; };
    GorgeSample gorgeSample(Vector3 dir) const;
    void gorgeRock(Vector3 dir, float& joint, float& warp) const; // the joint offset and bed warp alone (the pool walls)
    unsigned int bakeSeed() const { return seed; }
    // valleyCut blended by g.weight into the gorge wall: the same floor out to max(the floor share, wet + 3 m), then beds.
    float gorgeValleyCut(Vector3 dir, float h, float dist, float level, float wet, const ValleyShape& s, const GorgeSample& g) const;
    // How high a gorge wall stands `run` m out from its foot at `base` m (at most `cap` over it): near-vertical beds (~7 m,
    // uneven) with a ledge at the top of each. warp: the beds' shift (m). Continuous in run, base and warp.
    static float GorgeRise(float run, float base, float cap, float warp, unsigned int seed);
    float valleyCut(Vector3 dir, float h, float dist, float level, const ValleyShape& s) const;
    float valleyCut(Vector3 dir, float h, float dist, float level, float halfWidth) const;
    // #2524: the share (0..1) of the slope-drawn detail (gullies, B detail, cliff faces) the ground keeps at dist m from a
    // river's centreline: none on its valley floor and out to wet m (where its water ends), all of it from the valley's rim.
    static float valleyDetail(float dist, float wet, const ValleyShape& s);
    int fineCells() const { return 6 * fe * fe; }
    float fineCell() const { return fe > 0 ? fineMetres : 0.0f; }
    const std::vector<Pond>& ponds() const { return pondList; }

    // Drainage on the final terrain (#547, bake-native rivers): after the faces, one priority flood over every face's own
    // 50 m cells (a single grid across the face edges) gives each cell its receiver (steepest descent on the filled
    // surface), drainage area and filled height. Channels are worn into the stored heights right there (a light incision
    // growing with the drainage), so the terrain and the rivers agree by construction. Cells: g = (face * nf + j) * nf + i.
    static constexpr float kFlowArea0 = 1.0e5f; // m^2: area class 1 starts here; each class doubles
    bool hasFlow() const { return !flow.empty(); }
    int flowCells() const { return 6 * nf * nf; }
    int flowCellOf(Vector3 dir) const;
    Vector3 flowDir(int g) const;
    void flowNeighbours(int g, int out[8]) const;     // -1 where none (8 directions: E W N S NE SE NW SW in i, j)
    float flowHeight(int g) const;                    // the stored (incised) height, m
    int flowReceiver(int g) const;                    // the cell it drains to, or -1 (the sea, an outlet)
    float flowArea(int g) const;                      // m^2 drained through it (its class's middle), 0 under kFlowArea0
    float drainageAt(Vector3 dir) const;              // log10 of flowArea, bilinear over the flow cells (4.7 off the network)
    static float IncisionDepth(float area);           // m the bake wore a channel cell down by
    // Filled cells (lakes and ponds of the flood): cell -> the water level there (m).
    const std::vector<std::pair<int, float>>& filledCells() const { return filled; }
    // #2527: per flow cell, the cropping bed's index and the band's strength (0..255); zero where the grid is
    // empty, the cell is a channel or filled, or the bed is soft. Nearest cell.
    struct CliffBand { uint16_t bed; uint8_t strength; };
    CliffBand bandAt(Vector3 dir) const;
    // #3678: the field for geometry, continuous (the four cells around, over cube edges too): the strength of `bed`
    // (0..1; a cell cropping another bed counts as zero), and whether any of the four carries a band at all.
    bool hasCliffField() const { return !cliff.empty(); }
    float bandStrength(Vector3 dir, int bed) const;
    bool bandNear(Vector3 dir) const;
    float bandAny(Vector3 dir) const; // the strength of any bed (0..1), continuous as bandStrength

    // #1989: what the bake says about a place, for the biome choice (the bake shapes the biome; interface agreed with
    // Lighting on the issue). Each one continuous (smoothstep-bilinear over its grid), deterministic, from the cache:
    //   drainage  log10 of the flow area (m^2), 50 m cells; 4.7 off the network (drainageAt)
    //   wetness   0..1: 1 in a filled cell (lake, pond), 0 from 150 m beyond its shore, 50 m cells
    //   slope     degrees of the coarse surface, 100 m cells (central differences one cell apart)
    //   erosion   m the bake removed from the input there (+; deposited -), 100 m cells
    struct BakeFields { float drainage = 4.7f, wetness = 0.0f, slope = 0.0f, erosion = 0.0f; };
    BakeFields fieldsAt(Vector3 dir) const;

private:
    std::vector<uint8_t> flow;                       // per cell: receiver direction (low 4 bits, 15: none) | area class << 4
    std::vector<std::pair<int, float>> filled;       // sorted by cell
    std::vector<int16_t> cut;                        // #1989: per coarse cell, input - baked height, 0.1 m (ERO9)
    std::vector<uint8_t> wet;                        // #1989: per flow cell, 255 filled .. 0 at 3 cells out (derived: computeWet)
    void computeWet();
    std::vector<CliffBand> cliff; // #2527 (ERO10): per flow cell (derived: computeCliffBands)
    void computeCliffBands(const StrataFn& strata, int threads);
    struct BandTaps { int g[4]; float w[4]; };
    BandTaps bandTaps(Vector3 dir) const;
    float flowBilinear(Vector3 dir, float (PlanetErosion::*cell)(int) const) const; // drainageAt's sampling, any per-cell value
    float wetOf(int g) const { return wet[g] / 255.0f; }
    float drainOf(int g) const;
    void routeFinal(int threads);                    // the drainage and incision above (build's last pass)
public:
    float routeSeconds = 0.0f;

private:
    int n = 0;                     // coarse cells per face side
    float R = 0.0f;
    unsigned int seed = 0;
    std::vector<int16_t> coarse;   // baked height, 0.1 m, 6 n^2
    int nf = 0, fm = 0, fe = 0;    // fine cells per face side, margin, extended side (nf + 2 fm)
    float fineMetres = 0.0f;
    std::vector<int16_t> fine;     // baked height, 0.1 m, 6 fe^2 (each face with its margin)
    std::vector<Pond> pondList;
    uint64_t hashValue = 0;
    uint64_t paramsKey = 0;  // ErosionParamsKey of the build (saved with the cache)
    void computeHash();
    float coarseAt(Vector3 dir) const;
    float fineAt(Vector3 dir) const;
};

// Gullies (Plan 7 step 3, #357): an erosion-filter noise. Each octave (900, 420, 190, 85, 38, 17 m) is a sum of cosine stripes
// running down the slope, one kernel per corner of a 3D lattice (no cube-face seams), so the ribs and gullies follow
// the baked drainage; each octave's slope bends the next one's direction (small gullies branch into larger ones).
// Strength follows the slope (flat ground stays flat); octaves finer than the sample footprint fade out.
// p = surface point (m), dir = its unit direction, grad = slopeAt's gradient. Returns a height offset (m).
// firstOctave: skip the longer octaves (option B starts at 190 m: the coarse bake carries the 420/900 m relief, and those
// ribs stood as spires on small islands and lake shores, #1988).
float ErosionGullies(Vector3 p, Vector3 dir, Vector3 grad, float footprint, unsigned int seed, float strength, int firstOctave = 0);
// Terrain v2 option B (#1988): the detail the 50 m refinement gave, made at chunk time on the B face. The gullies above,
// stronger (no eroded 50 m relief under them), plus derivative fBm (octaves damped where the earlier ones are steep:
// rounded swells with smooth hollows, not uniform bumps) on gentle ground. Both fade out over large drainage, so valley
// floors and the routed rivers stay smooth. drainage = log10 of the flow area (m^2) at dir, 4.7 off the network (drainageAt).
float TerrainBDetail(Vector3 p, Vector3 dir, Vector3 grad, float footprint, unsigned int seed, float h, float drainage);
float ErosionBakeProgress(); // 0..1 while a bake runs (the loading screen, #362)
bool ErosionBaking();        // a bake is running (not a cache read: #505)
int ErosionBakeCount();      // bakes run so far (tests: a load must read the cache, #505)
void PlanetErosion_RequestAbort(); // #2279: ask a running bake to stop (any thread): PlanetErosion::build returns early, not ready(), and save() writes nothing
bool PlanetErosion_Aborted();      // #2279: an abort was requested and not yet reset
void PlanetErosion_ResetAbort();   // #2279: clear the request before the next bake (build does not clear it, so a request made just before a bake starts is kept)
// Bytes deflated in pieces on threads (the bake file's format, #362/#1989; the stored river network uses it too, #2523).
// ReadPieces fails on a damaged or short stream, or one whose pieces don't add up to total.
void WritePieces(FILE* f, const std::vector<unsigned char>& raw);
bool ReadPieces(FILE* f, std::vector<unsigned char>& out, size_t total);
const char* ErosionCacheRejectReason(); // why this thread's last PlanetErosion::load failed ("" it didn't; #2300)

#endif
