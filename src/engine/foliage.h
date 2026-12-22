#ifndef FOLIAGE_H
#define FOLIAGE_H

#include <vector>
#include <memory>
#include <unordered_map>
#include <unordered_set>
#include "dvec3.h"
#include "voxel.h"
#include <raylib.h>

class DensityField;
struct ChunkMeshData;

// Foliage (design doc section 11). Step 1: grass tufts.
//
// Placement is a pure function of the chunk's mesh: after a finest-level chunk is meshed (on the
// worker), tufts are scattered over its triangles from a hash of (node, triangle, k) and kept only
// where grass is the dominant material, the ground is open to the sky, the slope is gentle and the
// point is above sea level. Same seed, same grass; nothing is stored. Digging re-meshes the chunk,
// and the new (dug) surface is dirt, so the grass there is gone.
//
// Each tuft instance is 8 floats: position (chunk-local, mesh frame), scale (m) + 10 * variant, body-local up
// (xyz) and a hash in [0, 1) for rotation, lean and colour variation.
constexpr int kGrassFloats = 8;
constexpr int kGrassPackedBytes = 16; // (#1603) the GPU form: half-float position + scale, byte up + hash, byte climate (foliage.cpp)
constexpr float kGrassPerSquareMetre = 7.0f;
constexpr int kGrassVariants = 3;            // sparse tuft, clump, dense clump (foliage.cpp)
inline float kGrassDrawDistance = 100.0f;    // fully faded out by here (m); --grass-dist
extern bool foliageEnabled;  // draw grass, trees, bushes and stones; off only by the bench's --no-foliage
extern bool grassEnabled;    // (#5170) the grass tufts alone: the player's Foliage option and the minimum preset

void ScatterGrass(const DensityField& field, ChunkMeshData& out); // worker thread

// (#3564) One blocker set with an incremental base: base is shared and never mutated (published snapshots keep
// reading it), delta holds the edits since the base (1 = present, 0 = removed), nAdded counts live inserts.
// count/empty/insert keep their std::unordered_set meaning: empty() never returns true while count() is true
// somewhere; it may return false while the set is logically empty, which the readers gate on.
struct GrassCellSet {
    std::shared_ptr<const std::unordered_set<Int3>> base;
    std::unordered_map<Int3, char> delta;
    int nAdded = 0;
    bool count(const Int3& c) const {
        const auto it = delta.find(c);
        if (it != delta.end()) return it->second != 0;
        return base && base->count(c) != 0;
    }
    bool empty() const { return nAdded == 0 && (!base || base->empty()); }
    void insert(const Int3& c) { delta[c] = 1; ++nAdded; }
    void set(const Int3& c, bool present) {
        const auto it = delta.find(c);
        const bool was = it != delta.end() ? it->second != 0 : (base && base->count(c) != 0);
        delta[c] = present ? 1 : 0;
        if (present && !was) ++nAdded;
        if (!present && was) --nAdded;
    }
    void compact() { // fold the delta into a fresh base object; the old base stays untouched
        if (delta.empty()) return;
        auto b = std::make_shared<std::unordered_set<Int3>>(base ? *base : std::unordered_set<Int3>());
        for (const auto& kv : delta) { if (kv.second) b->insert(kv.first); else b->erase(kv.first); }
        base = b; delta.clear(); nAdded = 0;
    }
};

// #830: no grass in the cells of placed parts (a bed, a floor, a machine). A body's snapshot of its plots (frame and occupied
// cells, plot space), swapped whole on the main thread when parts change and read by ScatterGrass on the workers.
struct GrassBlockPlot { DVec3 origin{}; Vector3 east{}, up{}, north{}; float radius = 0.0f; GrassCellSet cells;
                        GrassCellSet solid;  // (#908) solid: building blocks (not glass, not small parts): they shade the ground under them
                        GrassCellSet full; }; // (#1773) the solid cells a block fills whole: the water mesh stays out of them
using GrassBlockers = std::vector<GrassBlockPlot>;
void Grass_SetBlockers(const DensityField* field, std::shared_ptr<const GrassBlockers> blockers);
std::shared_ptr<const GrassBlockers> Grass_BlockersOf(const DensityField* field); // (#908) the chunk builder's sky probe reads it too

// GPU side, per chunk: VAOs pairing the shared tuft meshes with this chunk's instance buffer.
struct FoliageGpu {
    unsigned int vao[kGrassVariants] = {}, vbo = 0;  // a VAO per variant over one instance buffer
    int count[kGrassVariants] = {};
};
void Foliage_Upload(FoliageGpu& g, const std::vector<float>& instances); // main thread
void Foliage_Release(FoliageGpu& g);
// Draws one chunk's tufts; the grass shader must be bound and its view-projection set.
void Foliage_Draw(const FoliageGpu& g, Shader shader, int modelLoc, const Matrix& model);

#endif
