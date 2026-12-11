#pragma once
// (#microcell) A 16x16x16 micro cell: one bit per voxel, one layer per material, bits exclusive across layers.
// Pure data and integer math (deterministic, no GL); the derived box cache is filled later by the chunk builder.
#include <cstdint>
#include <utility>
#include <vector>

constexpr int kMicroBits = 16;     constexpr int kMicroLayersMax = 8;
struct MicroBox { uint8_t lo[3] = {0,0,0}, hi[3] = {0,0,0}; uint8_t material = 0; }; // bits [lo,hi), axes x,y,z
struct MicroLayer { uint8_t material = 0; uint16_t rows[16][16] = {}; }; // rows[y][z], bit x
struct MicroChange { bool ok = true; int added = 0; int skipped = 0;
    std::vector<std::pair<uint8_t,int>> removed; }; // removed: material -> bits taken from it, ascending, no zeros
struct MicroCell {
    std::vector<MicroLayer> layers;        // creation order; bits exclusive across layers; a layer exists only while it has bits
    mutable std::vector<MicroBox> boxes;   mutable bool boxesValid = false; // derived cache (later chunk); every mutation sets boxesValid=false
    bool get(int x,int y,int z) const;       // any layer; outside 0..15 false
    int materialAt(int x,int y,int z) const; // -1 if empty
    int bitCount() const;  int bitCount(uint8_t material) const;  bool empty() const; // empty = no layers
    const std::vector<MicroBox>& getBoxes() const; // rebuilds the derived box cache when boxesValid is false; boxes exactly cover the layer bits, no overlap
    MicroChange setBox(int x0,int y0,int z0,int x1,int y1,int z1, uint8_t material, const uint16_t (*blocked)[16] = nullptr);
    MicroChange clearBox(int x0,int y0,int z0,int x1,int y1,int z1, int onlyMaterial = -1);
};
