#ifndef BAKEDPREVIEW_H
#define BAKEDPREVIEW_H

// (#2516) The preview world (--baked-preview <file>): a test planet whose ground comes only from a file of the offline
// terrain stack (bakedpreview_format.h). Here: reading it and sampling it. The file's stack metres are laid round a fixed
// spawn direction as arc distances; height is over the planet's radius (sea level). Nothing here makes terrain up: heights
// pass through the baked samples (Catmull-Rom), cavities and the passage are the file's records.
#include <raylib.h>
#include <atomic>
#include <cstdint>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>
#include "bakedpreview_format.h"

extern std::string gBakedPreviewPath; // empty: no preview world (set before world generation)
extern std::string gBakedPreviewAt;   // the file's place a new game starts at (--preview-at)
extern bool gBakedPreviewNoTrees;     // --preview-no-trees: bushes and stones stay, trees are left out

// Rock detail up to 0.5 m on marked rock faces (stack/rock_detail.h), worked out per chunk block. Default OFF; on by
// RAYLIBGAME_ROCK_DETAIL=1. Chunk blocks (the mesh) and solid() (collision, digging) give the same bits at a footprint
// of 1 m and finer; from 2 m both are the plain ground, except where an edit lies (density() and the chunk lattice read the
// detail there at every footprint). Sky-light probes read the plain ground where no edit lies.
#define RAYLIBGAME_ROCK_DETAIL_HOOK 1
extern bool gBakedPreviewRockDetail;
extern int gBakedPreviewRockBroken; // permille; the file stores no fault fields yet, so 0 except in measurements

class BakedPreview {
public:
    static std::shared_ptr<const BakedPreview> Load(const std::string& path, std::string& error);
    ~BakedPreview(); // logs the counts

    static Vector3 SpawnAxis(); // the direction the file's origin lies on
    void toStack(Vector3 dir, float radius, double& x, double& y) const;
    Vector3 toDir(double x, double y, float radius) const;

    float ground(Vector3 dir, float radius) const;          // m over sea level
    // m inside the ground (< 0: air), with cavities and the passage. The rock detail is in it by the footprint (full to
    // 1 m, none from 2 m, which is the default).
    float solid(Vector3 p, float radius, float footprint = 2.0f) const;
    // solid() for a whole S^3 block (x fastest, origin + i * stride), the same bits; above radius + top + 4 the value is
    // radius + top - d, as the field's. Returns the samples the detail was worked out for.
    int solidBlock(Vector3 origin, float stride, int S, float footprint, float radius, float top, float* out) const;
    bool water(Vector3 dir, float radius, float& level) const; // standing inland water here
    bool waterNear(Vector3 dir, float radius, float extent) const;
    int rock(Vector3 dir, float radius, float z) const;     // game RockType at height z
    bool rockNear(Vector3 p, float radius) const;          // the rock detail marks the ground at, above or below p
    bool nearEntrance(Vector3 dir, float radius) const;     // within 40 m of the passage's first 24 m
    const bakedfile::Point* point(const char* name) const;
    const bakedfile::Header& header() const { return head; }
    const std::vector<bakedfile::Segment>& passage() const { return segments; }
    float lowest() const { return minH; }
    float highest() const { return maxH; }

    // Calls of the game's own terrain generators made on the preview's field: has to stay 0.
    void generated() const { ++generatorCalls; }
    uint64_t generatorCallCount() const { return generatorCalls.load(); }

private:
    struct Grid {
        bakedfile::Grid g{};
        std::vector<int32_t> h, water, bed;
        std::vector<uint8_t> seq;
        std::vector<int8_t> massive;
    };
    float heightAt(double x, double y) const;
    float cut(double x, double y, float z, float v) const; // the cavities and the passage's bricks, into v
    bool rockMarked(const Grid& g, int i, int j) const;    // a dry, steep node on hard rock
    int rockWeight(const Grid& g, int i, int j) const;     // 1: the node and its 8 neighbours are marked
    struct DetailSample;                                   // what the rock detail needs of a point
    // The rock detail at (x, y, z), one emit() per grid with a share in it (none: no detail). A finer grid fades in over its
    // outer 25 nodes, as in heightAt: weight, type and bed meet the coarser grid's without a step, the offsets add up.
    // v: m inside the plain ground; lod: 0..1000; node(grid, i, j): rockWeight.
    template <class Node, class Emit> void detailSamples(double x, double y, float z, float v, int lod, Node&& node, Emit&& emit) const;
    static float edgeShare(const bakedfile::Grid& g, double x, double y); // 0 on and outside the border, 1 from 25 nodes in
    void bricksAt(double x, double y, double z, float& air, float& solid) const; // m, > 0 inside
    float heightIn(const Grid& g, double x, double y) const;
    const Grid& finest(double x, double y) const;

    bakedfile::Header head;
    std::vector<uint8_t> beds;
    std::vector<Grid> grids; // coarsest first
    std::vector<int32_t> gapLo, gapHi; // the last grid's columns
    std::vector<bakedfile::Segment> segments;
    std::vector<bakedfile::Point> points;
    std::vector<bakedfile::Brick> bricks;
    std::unordered_map<uint64_t, uint32_t> brickAt;
    double tube[4] = { 0, 0, -1, -1 }; // the bricks' box in x, y
    float minH = 0, maxH = 0;
    mutable std::atomic<uint64_t> generatorCalls{ 0 };
};

#endif // BAKEDPREVIEW_H
