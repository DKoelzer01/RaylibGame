#ifndef S0SOURCE_H
#define S0SOURCE_H

// (#4176 S0 slice 10, #5655) The planet as an S0 window's ground: s0sites::ColumnSource on s0terrain::SampleGround.
// Natural ground with the player's edits; never the test spot's cut basin (Make refuses while RAYLIBGAME_WATER_S0 cuts
// it). Columns are cached by 64 m chunk, and chunk() runs on any thread: the field is immutable and thread-safe
// (DensityField), the edits are an immutable snapshot.
// The river facts (flow, width, depth, slope) are the NATURAL channel's (the river network's, not the carved ground or a
// dam's live flow), and so is the discharge they give (s0sites::RiverMm3s): a dig does not raise it.

#include "s0sites.h"
#include "s0terrain.h"

#include <map>
#include <mutex>

class PlanetField;
class TerrainDeltas;

namespace s0source {

// The flat grid of 1 m columns round an anchor (the tangent plane there), column (nx / 2, ny / 2) at the anchor, i east,
// j north, with one floor (m above sea level) and layer count for all of it.
struct Region {
    s0terrain::Frame frame{};
    int nx = 1024, ny = 1024; // multiples of 16
    float floorM = 0.0f;
    int layers = 64;
    float reliefM = 0.0f;     // the sampled ground's highest minus lowest
    bool clipped = false;     // the relief did not fit in the layers: columns far above the anchor are solid to the top
                              // (Stats::clippedColumns), columns far below it keep their true bed under the floor
    s0sites::Config config() const; // the Site's: the region's size and layers, the window as s0sites' default
};

// (#6427) 1 m layers: the floor 24 m under the lowest ground and relief + 48 layers, so valley floors beside mountains are in
constexpr int kMaxLayers = 1984;
static_assert(kMaxLayers * int64_t{ 1000000 } <= swe::kBlockedBedUm, "floor to top stays under the blocked-bed mark");

// A region round dir: the floor and layers from the generated ground every 32 m across it.
Region FitRegion(const PlanetField& field, Vector3 dir, int nx, int ny);

// The body-local unit direction of the middle of region column (i, j).
Vector3 ColumnDir(const Region& r, int i, int j, float radius);
// The region column under dir. False: outside the region.
bool ColumnOf(const Region& r, Vector3 dir, float radius, int& i, int& j);

// The source rule (s0sites::RiverMm3s) on the natural river's width and carved depth at dir, m^3/s; 0 where there is no river.
double NaturalDischargeM3s(const PlanetField& field, Vector3 dir);

struct Stats {
    int built = 0, hits = 0;          // chunks sampled / given from the cache
    double buildMs = 0.0, maxMs = 0.0; // wall time sampling, sum and worst chunk (not sim state)
    int poolColumns = 0;              // plunge-pool columns the fall record filled (the sampler left them dry)
    int clippedColumns = 0;           // columns whose bed was held to the region's top
};

class Source : public s0sites::ColumnSource {
public:
    void chunk(int cx, int cy, s0sites::Column* out) const override; // any thread
    // Also every rock run above the first one, in the columns the player's edits reach (#5863); any thread.
    void chunkRock(int cx, int cy, s0sites::Column* out, std::vector<s0sites::ExtraRock>& more) const override;
    // A newer snapshot of the player's edits: the cached chunks its changed delta chunks reach are sampled again. Columns
    // a window already carries keep their old ground until they leave it (s0sites has no columns-changed call yet).
    void setDeltas(std::shared_ptr<const TerrainDeltas> deltas);
    const Region& region() const { return reg; }
    Stats stats() const;

private:
    friend std::shared_ptr<Source> Make(std::shared_ptr<const PlanetField>, std::shared_ptr<const TerrainDeltas>,
                                        const Region&, std::string*);
    Source(std::shared_ptr<const PlanetField> f, std::shared_ptr<const TerrainDeltas> d, const Region& r);
    struct Cols {
        std::vector<s0sites::Column> col;
        std::vector<s0sites::ExtraRock> more;
    };
    struct Cached { std::shared_ptr<const Cols> cols; uint64_t used = 0; };
    std::shared_ptr<const Cols> sample(int cx, int cy, const TerrainDeltas* d, int& pool, int& clipped) const;

    const std::shared_ptr<const PlanetField> field;
    std::shared_ptr<const TerrainDeltas> deltas; // under mx
    const Region reg;
    const std::vector<Vector3> heads; // (#6008) RiverNetwork::headDirs
    mutable std::mutex mx;
    mutable std::map<std::pair<int, int>, Cached> cache;
    mutable uint64_t clock = 0, epoch = 0; // epoch: setDeltas calls, so a chunk sampled from older edits is not kept
    mutable Stats st;
};

// (#6244) A stamp of what a region's columns are generated from, without the player's edits: the bake (its hash covers its
// parameters and kErosionBakeVersion), the river network, the region's floor and layers, kGroundVersion, and its middle chunk
// sampled now (a code change that moves it). A change of the code that none of them shows needs kGroundVersion bumped: the
// generator's is caught by S0World.TheGeneratedGroundIsAsPinned, what a window derives from it (the bed's snapping, the
// generated water, kCellUm) by S0Sites.GroundDerivationGolden.
// 2: (#6286) the sea on meshed ground. 3: (#6263) each point reads its own rock column. 4: (#5854) a dug point of solid
// ground keeps its own density. 5: (#6353) a dug column's bed is on the mesh's surface. 6: (#6370) the bed re-searched
// in 0.25 m steps, and no alcove fill on the mesh's surface.
constexpr uint32_t kGroundVersion = 6;
uint64_t Stamp(std::shared_ptr<const PlanetField> field, const Region& region);

// Null (with why) on a moon or the sandbox plane, without a river network, or while the test spot's basin cuts the
// ground (s0terrain::Enabled()). deltas may be null.
std::shared_ptr<Source> Make(std::shared_ptr<const PlanetField> field, std::shared_ptr<const TerrainDeltas> deltas,
                             const Region& region, std::string* why);

} // namespace s0source

#endif
