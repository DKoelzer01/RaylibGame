#ifndef DEVRIVER_H
#define DEVRIVER_H

// Offline prototype of the one-terrain model's steps 0-1 (notes/terrain/2026-12-22-steps-0-1-design.md): a replacement
// river network for one patched basin, read from a text file. A DEV SWITCH, off by default: without
// RAYLIBGAME_RIVER_DEVPATCH=<file> nothing here is loaded and the ground, water and falls are unchanged. No save or
// protocol change. The file (one record a line, '#' comments; lat = asin(y), lon = atan2(z, x) in degrees; levels m over
// the sea):
//   drop <piece ids...>              the network's links this patch replaces (bake-native piece = node index)
//   link latA lonA levelA halfA depthA latB lonB levelB halfB depthB     a new link, A upstream
//   fall <top> <foot> vertical|undercut|slide <slopeDeg>                 a fall; the records below belong to it
//   lip <lat> <lon> <crest>          lip polyline, left to right looking downstream; crest: bed there against the top
//                                    water level (negative: under water, positive: rock standing out of it)
//   tier <dropShare> <run>           after this share of the drop a ledge of run m
//   pool <down> <side> <halfDown> <halfSide> <depth>   plunge pool outline (ellipse; m from the lip chord's middle)
//   boulder <down> <side> <radius> <height>            a rounded rock, height over the ground it lies on
//   rock <lat> <lon> <radius> <height>   a boulder in a cascade, outside any fall
//   coast <top> <gamma>              on the grid's cells, land under <top> m: h -> top (h/top)^gamma (never under the sea)
//   valleycut off                    no runtime valley cut on the ground grid's cells (variant b)
//   grid <lat0> <lon0> <cell> <nx> <ny>   then ny rows (south to north) of nx height changes in m, 'x' = untouched
//   view <name> <eyeLat> <eyeLon> <eyeAlt> <atLat> <atLon> <atAlt>       a fixed camera (devriver/views)

// Step 1 look prototype (RAYLIBGAME_STEP1_LOOK=1, off by default, and only with a patch loaded): ledges that widen and
// pinch out along the lip, an irregular pool outline, and falls drawn as strands that clear the ground, with foam where
// each lands and a water apron up to the lip (instead of the one sheet).

#include "dvec3.h"
#include <functional>
#include <memory>
#include <raylib.h>
#include <string>
#include <unordered_map>
#include <cstdint>
#include <vector>

class DevRiver {
public:
    struct Link { Vector3 a, b; float la, lb, wa, wb, da, db; }; // a, b: unit directions
    enum class Face { Vertical, Undercut, Slide };
    struct LipPoint { Vector3 dir; float crest, u, s; };        // u across, s down (m, the fall's frame)
    struct Tier { float share, run; };
    struct Boulder { float down, side, radius, height; };
    struct Fall {
        float top = 0.0f, foot = 0.0f, slopeDeg = 70.0f;
        Face face = Face::Vertical;
        std::vector<LipPoint> lip;
        std::vector<Tier> tiers;
        std::vector<Boulder> boulders;
        float poolDown = 0.0f, poolSide = 0.0f, poolA = 0.0f, poolB = 0.0f, poolDepth = 0.0f;
        Vector3 centre{}, right{}, down{}; // unit: the lip chord's middle, across it and downstream
        float uMin = 0.0f, uMax = 0.0f, faceLen = 0.0f, bedDepth = 0.8f;
    };
    struct Rock { Vector3 dir; float radius, height; };
    struct View { std::string name; float eyeLat, eyeLon, eyeAlt, atLat, atLon, atAlt; };
    // A falling sheet's triangle corner (body-local m): across (0..1), metres fallen, the share fallen, opacity.
    // kind: what the shader draws (255 the plain sheet, 191 a strand, 128 the apron, 0 foam); n: lit normal (zero: the sheet's).
    struct SheetVertex { DVec3 pos; float across, fallen, share, alpha; unsigned char kind = 255; Vector3 n{}; };
    struct Sheet { DVec3 centre; Vector3 down; float size; std::vector<SheetVertex> verts; };

    std::vector<int> drop;
    std::vector<Link> links;
    std::vector<Fall> falls;
    std::vector<View> views;
    mutable std::vector<Sheet> sheets;
    bool look = false; // RAYLIBGAME_STEP1_LOOK
    bool valleyCutOff = false;

    // Null (and a message on stderr) when the file can't be read or a line is wrong.
    static std::unique_ptr<DevRiver> Load(const std::string& path, float radius);

    // Variant b's ground written back: h changed by the grid (never from land to under the sea); cutOff: 0..1, how far the
    // runtime valley cut is switched off here.
    void ground(Vector3 dir, float& h, float& cutOff) const;
    // The falls and boulders on the ground h (after the rivers' shaping); natural: the ground before it.
    float shape(Vector3 dir, float h, float natural) const;
    // The look's strands, built on the drawn ground (ground(dir): m over the radius) at the first draw; else a no-op.
    void buildLook(const std::function<float(Vector3)>& ground) const;
    // The water level inside a fall's channel or pool; false elsewhere (the links give it).
    bool water(Vector3 dir, float& level) const;

private:
    float R = 1.0f;
    float lat0 = 0.0f, lon0 = 0.0f, gridCell = 50.0f;
    int nx = 0, ny = 0;
    std::vector<float> delta, mask;
    float coastTop = 0.0f, coastGamma = 1.0f;
    std::vector<Rock> rocks;
    std::unordered_map<uint64_t, std::vector<int>> rockCells; // 32 m cells of space -> the rocks reaching them
    uint64_t RockCell(float x, float y, float z) const;
    bool finish();
    float PoolR2(const Fall& f, float d, float u) const;
    void buildSheets();
    mutable bool lookBuilt = false;
};

#endif
