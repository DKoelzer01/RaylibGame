#ifndef TERRAINGPU_H
#define TERRAINGPU_H

// Planet density blocks on the GPU (Plan 6 step 4, #147): the CPU prepares a block's gnomonic height grid
// (PlanetField::prepareBlock: rivers, lakes and ponds stay on the CPU) and the islands near it; the GPU
// computes every sample (resources/compute/terrain_density.comp), bit-identical to PlanetField::sampleBlock,
// so CPU queries (collision, digging, fluids) still match the drawn surface exactly.
//
// Chunk builds use it asynchronously: a worker prepares the grid and submits; the main thread's pump batches
// the queued blocks into one dispatch and, once its fence has passed (never stalling), hands each block's
// samples to `done` (which queues the build's second half on the workers). Off with RAYLIBGAME_GPU_TERRAIN=0.

#include "voxel.h"
#include <functional>
#include <memory>
#include <vector>

struct GpuBlockJob {
    std::shared_ptr<const DensityField> keep;       // keeps the field alive while queued
    const PlanetField* field = nullptr;
    ChunkBlock block;
    PlanetField::BlockGrid grid;
    std::vector<float> islands;                     // PlanetField::blockIslands
    std::vector<float> caveSegs;                    // PlanetField::blockCaveSegs (#615 step 2)
    std::function<bool()> wanted;                   // false: dropped (superseded)
    float priority = 0.0f;                          // the build job's (lower first: edits are negative)
    bool playerEdit = false;                        // (#6170) from a player edit batch: may skip the launch limit / frame budget
    uint64_t editBatchId = 0;                       // (#6170) the edit batch this job belongs to (0: none)
    // Main thread: the batch's samples (shared by its blocks) and this block's first one (E^3 floats).
    std::function<void(std::shared_ptr<const float>, size_t)> done; // samples (a batch, offset in floats): mapped readback memory or a CPU buffer
};

bool TerrainGpu_Available();
void TerrainGpu_Submit(GpuBlockJob&& job);          // any thread
void TerrainGpu_Pump();                             // main thread, once a frame
int TerrainGpu_Pending();                           // queued + in flight
void TerrainGpu_SetHold(bool hold);                 // #387: true = no new batches but edits (the upload backlog is long)
void TerrainGpu_ClearQueued();                      // drop the queued blocks (a world unloads: #387); batches in flight finish
// Blocks at or above backgroundFrom (the preload ring, #296) are batched gently while throttled: at most one batch of
// a few blocks a frame, after everything else, so background builds never crowd the frame.
void TerrainGpu_SetBackground(float backgroundFrom, bool throttle);
void TerrainGpu_SetLaunchLimit(int batches); // (#1122) new GPU density batches this frame at most
// (#1924) GPU milliseconds of new density batches a frame (<= 0: no limit). Each streaming batch is timed on the GPU
// (timestamp queries) and a frame's batches take only the blocks that fit the budget at the measured cost per block, so
// a slow GPU spreads streaming over more frames instead of one frame computing a full batch.
void TerrainGpu_SetFrameBudget(float ms);
// Synchronous (tests): dispatch, wait, read back. False if unavailable.
bool TerrainGpu_SampleBlock(const PlanetField& pf, Vector3 origin, float stride, int S, float footprint,
                            const PlanetField::BlockGrid& grid, const std::vector<float>& islands, float* out,
                            const std::vector<float>* caveSegs = nullptr); // (#615) the block's cave segments (blockCaveSegs)
struct TerrainGpuStats { long long blocks = 0, batches = 0; double avgLatencyMs = 0.0; double gpuMsPerBlock = 0.0; float budgetMs = 0.0f; }; // gpuMsPerBlock: over the timed batches (0: none timed)
TerrainGpuStats TerrainGpu_Stats();
void TerrainGpu_Unload();
// (#6170) RAYLIBGAME_EDIT_FAST, read once: "1" enables edit-fast, "0" disables it but still measures, anything
// else (unset, other values) is Unset (no enable, no measuring).
enum class EditFastMode { Unset, Off, On };
EditFastMode ParseEditFastEnv(const char* value); // new: pure parse, nullptr -> Unset
EditFastMode EditFastEnvMode();                   // new: cached getenv("RAYLIBGAME_EDIT_FAST")

#endif
