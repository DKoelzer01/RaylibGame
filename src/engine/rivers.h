#ifndef RIVERS_H
#define RIVERS_H

// River drainage network (plan 2, milestone 14). Built once per planet from a coarse height grid
// (~420 m cells on a cube-sphere): a priority flood from the sea gives every cell a downstream
// neighbour (depressions fill up to their spill level: lakes), flow accumulates downstream, and cells
// draining more than a threshold area carry a river. Water levels are a running minimum going
// downstream (never rising), widths and depths grow with the flow, every river ends in the sea (lakes
// on the way). Each river link is a curve (Catmull-Rom through the cell centres plus a meander)
// split into short pieces kept in a per-cell index, so terrain queries are cheap.

#include <functional>
#include <unordered_map>
#include <map>
#include <cstring>
#include <vector>
#include <atomic>
#include <memory>
#include <mutex>
#include <string>
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <raylib.h>
#include "erosion.h"

class PlanetErosion;
class DevRiver;

// (#5817) Coarse terrain meshes: a channel narrower than the mesh's cells lets the ground through its water. With
// RAYLIBGAME_RIVER_COARSE=1 (default off), at sample footprints over 1 m the ground is lowered under the water level:
// flat at RiverCoarseDrop under it (more on a steep link: a lattice point upstream stands on a higher level) out to
// RiverCoarseReach past the channel's edge (at most 4.2 m), then up the 0.6 bank, so it stays under the level for up to
// drop / 0.6 (at most 8 m) more. Nothing at fp <= 1, so near ground is unchanged; full to fp 8, gone from fp 16 (no water is
// added past fp 8: a trench there would stay dry). The drop at fp 2 is at most 2 m, the depth of the stride 1 chunks' LOD
// skirt. Drawn ground only (which samples take water doesn't change): nothing is baked, stored or sent at join.
inline float RiverCoarseFp(float fp) { // the footprint the rule sees: 0 with the switch off
    static const bool on = getenv("RAYLIBGAME_RIVER_COARSE") && getenv("RAYLIBGAME_RIVER_COARSE")[0] == '1';
    return on ? fp : 0.0f;
}
inline bool RiverCoarseApplies(float fp) { return fp > 1.0f && fp < 16.0f; }
inline float RiverCoarseFade(float fp) { return std::clamp((16.0f - fp) / 8.0f, 0.0f, 1.0f); }
inline float RiverCoarseReach(float fp) { return 0.6f * std::clamp(fp - 1.0f, 0.0f, 7.0f) * RiverCoarseFade(fp); }
inline float RiverCoarseDrop(float fp, float slope) {
    const float over = std::clamp(fp - 1.0f, 0.0f, 7.0f);
    const float steep = std::min({ 4.2f, 1.8f * over, 2.5f * std::max(slope, 0.0f) * over });
    return (0.6f * std::min(1.0f, over / 3.0f) + steep) * RiverCoarseFade(fp);
}

// (#3678, one-terrain model step 1 groundwork) RAYLIBGAME_RIVER_REACHES=1: the new river rock and fall rule. Off by
// default. On: the long profile cuts soft rock up to kRiverReachRockCut m and the network has its own cache key. Nothing
// builds from the new rock or the fall rule yet, and the erosion bake never reads either. The switch is not sent at join:
// host and clients must be set alike until it is (with a kNetProtocol bump).
bool RiverReachesOn();
// The most the long profile (#2525) lowers a node, on the softest rock. 6 m was a first guess: levels only go down and the
// valleys follow them, so it is how deep a soft reach may trench.
constexpr float kRiverRockCut = 6.0f, kRiverReachRockCut = 20.0f; // m, switch off / on
inline float RiverRockCut() { return RiverReachesOn() ? kRiverReachRockCut : kRiverRockCut; }

// One node of a river for RiverReachFalls. Levels in m.
struct ReachNode {
    int down = -1;                        // the node it drains to (-1: a mouth)
    float level = 0.0f, floorLevel = 0.0f; // the water before grading; never graded under floorLevel
    float depth = 0.0f, length = 50.0f;   // the water's depth and the link's length
    float power = 1.0f;                   // the grading step's discharge term (sqrt of discharge)
    float area = 0.0f;                    // drainage, m^2
    bool fixed = false;                   // a lake or filled basin: keeps its level
};
struct ReachFall { int node = 0; float drop = 0.0f, extra = 0.0f; }; // the fall is on the link below `node`
// The step 1 fall rule, a pure function (design 2026-12-22): the long profile is solved twice, on the column's rock and on
// uniform rock, lowering a node by at most `limit` m. A fall is a drop over 5 m in 50 m, at least half of it extra
// against uniform rock, draining 4 km^2 or more, with rock >= 0.5 over rock softer by 0.3 in ONE column (the node's), one
// per 200 m. hardness(node, h): the rock of the node's column at height h. So a canyon or province edge, where only the
// column changes, is no fall. Faults and granite fracture zones are not causes here yet.
std::vector<ReachFall> RiverReachFalls(const std::vector<ReachNode>& nodes, const std::function<float(int, float)>& hardness, float limit = kRiverReachRockCut);

extern bool gOpenWaterReverseForTest; // tests only (#6398): settleOpenWater takes the bodies in reverse order
extern int gRiverThreadsForTest; // tests only: the network build's thread count, past the core cap (0: off)

// (#6398) A still pond the terrain would keep, as the open-water pass sees it (PlanetField::Pond plus its bake index).
struct OpenPond {
    int bake = -1;
    Vector3 dir{};
    float r = 0.0f, level = 0.0f, depth = 0.0f, reach = 0.0f;
    float shore[16]{};
};
// (#6398) One lake or pond the open-water pass changed: from its generated level to `to` (dropped: no water left).
struct OpenChange { Vector3 dir{}; float from = 0.0f, to = 0.0f; bool pond = false, dropped = false; };

class RiverNetwork {
public:
    // The network's grid and rivers. With the erosion bake (Plan 7 step 5, #359): the bake's 200 m cells, rivers from
    // ~2 km^2 of drainage (upland streams), little meander (the baked valleys already wind), and fineHeight: each
    // link's level is also held under the fine ground sampled along its curve (no bank fill holds it up any more).
    struct BedRock { float erodibility = 1.0f, hardness = 0.0f; }; // (#2525) the stream-power multiplier (soft ~1.5, granite 0.15); 0 soft .. 1 hardest
    struct Params {
        float cell = 420.0f;            // m, target cell size
        float riverArea = 7.06e6f;      // m^2 drained before a river starts
        float meander = 0.18f;          // sideways swing, fraction of a link's length (at most 70 m)
        std::function<float(Vector3)> fineHeight; // optional: the full ground height (m), sampled along the links
        std::function<float(Vector3)> bankHeight; // optional (bake-native, #640): the ground beside a river (m), levels are held under it
        float maxReach = 300.0f;        // m: the valley carving's reach from a centreline (the index covers it)
        std::function<Vector3(Vector3, float)> meanderShift; // #1988: a node's direction and drainage (m^2) -> its moved direction (empty: none)
        float lakeDepth = 6.0f;         // m: a filled depression deeper than this holds water (a lake, or with the bake a pond)
        std::function<float(Vector3)> runoff; // optional (#637): water per km^2 drained at a place, x the default (moisture x the water cycle)
        float valleyFill = 1.0f;        // (#637) 0..1: how much of its worn valley floor a river fills (0: the discharge width alone; the water cycle sets it)
        // optional (bake-native, #903): how far the runtime moves the bake's ground at a place of bake height h (m: biomes'
        // regional reshaping after the bake, e.g. swamps pulled down to a floor 2-5 m over the sea). Levels move with it.
        std::function<float(Vector3 dir, float h)> regionalShift;
        // optional (bake-native, #6436): the ground's curve over a bake height. Every level the bake gives (lakes, spills,
        // rivers) goes through it, as the ground does.
        std::function<float(float h)> groundHeight;
        // optional (bake-native, #2525): the rock a river's bed lies on at dir and height h (m). With it the levels get a
        // long profile by rock (soft reaches grade down toward the level below them, resistant beds hold theirs) and a
        // step from a resistant bed onto a softer one is a waterfall. RAYLIBGAME_RIVER_PROFILE=0: not used (A/B).
        std::function<BedRock(Vector3 dir, float h)> bedRock;
        float rockCut = kRiverRockCut;  // m: the most that profile lowers a node
        // optional (bake-native, #6398): the game's ground (m) at dir for this network as it stands, with `pond`'s shore
        // shaping (null: no pond). With it, a lake or pond with no river outlet whose water gets out over a rim under its
        // level is lowered to that rim, or dropped when nothing is left.
        std::function<float(const RiverNetwork& net, Vector3 dir, const OpenPond* pond)> openGround;
        // optional (with openGround): the bake ponds the terrain may keep (index and centre, by index), one of them as the
        // terrain keeps it beside this network (its level under pondCap; false: none), and the shore radius (m) toward dir.
        std::function<std::vector<std::pair<int, Vector3>>()> openPondSites;
        std::function<bool(const RiverNetwork& net, int index, OpenPond& out)> openPond;
        std::function<float(const OpenPond& pond, Vector3 dir)> openPondShore;
    };
    // height(dir): smooth land height (m above sea level) for a unit direction.
    RiverNetwork(float radius, unsigned int seed, const std::function<float(Vector3)>& height, const Params& params);
    RiverNetwork(float radius, unsigned int seed, const std::function<float(Vector3)>& height);
    // Bake-native rivers (#547, #607-#609): the rivers ARE the bake's final drainage (PlanetErosion::hasFlow) - every
    // 50 m cell draining params.riverArea or more is a node, linked to the cell it drains to; the water level is the
    // bake's filled surface (a lake's level in its basins, else the worn channel's ground plus most of its incision), so
    // it never rises downstream and meets the river it joins at that river's level. No stepped levels, no valley carve.
    RiverNetwork(const PlanetErosion& bake, float radius, const Params& params);
    bool bakeNative() const { return bake != nullptr; }
    // (#2523, surface model step 1) A bake-native network stored beside its bake: save() writes everything the queries read,
    // Load() gives it back for the same key, or null (no file, another key or code build, a damaged file). The caller's key
    // holds the inputs the build sampled (the bake's hash, a fingerprint of the ground); the file also carries rivers.cpp's
    // build stamp, so a rebuilt rivers.cpp builds the network again once instead of loading an old one.
    bool save(const std::string& path, uint64_t key) const;
    static std::unique_ptr<RiverNetwork> Load(const std::string& path, uint64_t key, const PlanetErosion& bake);
    uint64_t contentHash() const; // FNV-1a over what save() writes (a loaded network equals the one built)
    // Dev prototype (devriver.h, off by default): the patch's links take the dropped pieces' place in every query; the
    // dropped ones leave the index and lose their falls. Once, before the network is shared; never stored.
    void devReplace(const DevRiver& patch);
    // Bake-native: the ground under the channels - h lowered to each piece's bed within its half width and to a 0.6 bank
    // slope just beyond (the lowest of all pieces near, so overlapping ends never leave a ridge, #608). Lakes carve nothing.
    float carve(Vector3 dir, float h, float fp) const; // fp: the sample footprint (#5817)
    // #2524 (the freeboard rule): the ground h (after carve) raised to a low bank where it lies under a river's level just
    // past the water's edge: the water ended in the air there (277 of 4,940 river sides near seed 42's start). Only gaps of
    // up to 5 m in the ground before the carve (uncarved) are closed. Nothing is raised inside any link's water or plunge
    // pool, in lakes, or past a link's lower end.
    float freeboard(Vector3 dir, float h, float uncarved, float fp) const;
    // #1988: fn for each river piece indexed near dir within reach m (lake pieces skipped): the distance from its line, its
    // water level and half width there, wet (how far from the line its water reaches along the point's line out: the half
    // width, or a plunge pool's rim) and its valley's shape there (#2524: the stored one, between its two nodes).
    struct Near { float dist, level, halfWidth, wet; PlanetErosion::ValleyShape shape; };
    // rockSlope (#641, optional): the wall slope (m rise per m out) the rock at a height (m) holds at dir - the gorge walls
    // round and below each fall climb the beds there (cliffs in hard rock, laid-back banks in soft); none: a fixed 1 m/m.
    // It also reports span: how many metres up from h the same rock goes on (the walls climb a bed per step, not a metre).
    using RockSlope = std::function<float(float h, float& span)>;
    void forEachPieceNear(Vector3 dir, float reach, const std::function<void(const Near&)>& fn, const RockSlope* rockSlope = nullptr) const;
    // Tests (#2524): the same pieces with their index and the point's fraction along each (0: behind its start, 1: past its
    // end), and the link a piece drains into (-1: the sea, or a legacy network).
    void forEachPieceNearId(Vector3 dir, float reach, const std::function<void(int piece, float dist, float level, float t)>& fn) const;
    int downstreamPiece(int piece) const;
    // Bake-native: the river head (a source) nearest to dir with water over minLevel, and its downstream direction (#625 looks).
    bool nearestHead(Vector3 dir, float minLevel, Vector3& head, Vector3& down) const;
    // (#6008) Where the streams start (body-local unit directions): the upstream end of every link nothing drains into,
    // those in a lake left out.
    std::vector<Vector3> headDirs() const;

    // The river closest to a point (body-local unit direction), within `reach` metres of its centreline.
    struct Hit {
        bool found = false;
        float dist = 1e30f;          // m from the centreline
        float level = 0.0f;          // water surface (m above sea level)
        float halfWidth = 0.0f, depth = 0.0f;
        Vector3 down{};              // unit tangent (body-local) pointing downstream (#361)
        float slope = 0.0f;          // the reach's fall per metre (its link, ~200 m: flow speed for the bed, #595)
        int piece = -1;              // the link it lies on (river flow state, #656)
    };
    Hit nearest(Vector3 dir, float reach) const;
    // Lakes: a whole filled basin of the flood (every cell of it, not only the deep ones) whose level
    // is held below the ground sampled all round it, so the shore is wherever the terrain rises past
    // the level and never a cell's straight edge. The water region is the basin's cells plus
    // kLakeMargin around them. Here: the lake's level and how far outside its cells (0 inside, m);
    // reported out to 2 * kLakeMargin (the bank fades out there), so water only where outside < kLakeMargin.
    bool lakeAt(Vector3 dir, float& level, float& outside) const;
    bool lakeAt(Vector3 dir, float& level, float& outside, int& id) const; // also the lake's id (lakeInfo)
    // Each lake's extent (#360: the small ones are finite, drained by digs): the centre, a radius covering its cells,
    // its level, depth (level - lowest cell) and size in cells.
    struct LakeInfo { Vector3 dir{ 0, 1, 0 }; float r = 0.0f, level = 0.0f, depth = 0.0f; int cells = 0; };
    const LakeInfo& lakeInfo(int id) const { return lakes[id]; }
    int lakeCount() const { return (int)lakes.size(); }
    // diag #6398 (measurement only)
    const std::unordered_map<int, int>& lakeCellMap() const { return fineLake; }
    uint64_t diagLinkHash() const {
        uint64_t x = 1469598103934665603ull;
        for (const Piece& pc : pieces) for (float v : { pc.a.x, pc.a.y, pc.a.z, pc.b.x, pc.b.y, pc.b.z, pc.la, pc.lb, pc.wa, pc.wb, pc.fallT }) { uint32_t u; memcpy(&u, &v, 4); x = (x ^ u) * 1099511628211ull; }
        return x;
    }
    std::vector<char> diagLakeOutlets() const {
        std::vector<char> out(lakes.size(), 0);
        for (size_t k = 0; k < nodeCell.size(); ++k) {
            const auto a = fineLake.find(nodeCell[k]);
            if (a == fineLake.end()) continue;
            const int p = nodeParent[k];
            const auto b = p >= 0 ? fineLake.find(nodeCell[p]) : fineLake.end();
            if (b == fineLake.end() || b->second != a->second) out[a->second] = 1;
        }
        return out;
    }
    struct LakeDeps { int inside = 0, inflows = 0, upstream = 0, held = 0, inflowFalls = 0, upFalls = 0; std::vector<int> changedCells; };
    std::vector<LakeDeps> diagLakeDeps() const {
        std::vector<LakeDeps> out(lakes.size());
        for (int g : nodeCell) if (const auto a = fineLake.find(g); a != fineLake.end()) ++out[a->second].inside;
        return out;
    }
    // (#6398) The open-water pass's cap on bake pond `index`'s level (false: none). kPondGone: no pond there.
    static constexpr float kPondGone = -1e30f;
    bool pondCap(int index, float& cap) const {
        const auto it = pondCaps.find(index);
        if (it == pondCaps.end()) return false;
        cap = it->second;
        return true;
    }
    const std::vector<OpenChange>& openChanges() const { return changes; } // this build's (not stored: empty when loaded)
    float cellSize() const { return cell; }
    bool lakeAt(Vector3 dir, float& level) const { float o; return lakeAt(dir, level, o) && o < kLakeMargin; } // lake water here
    bool lakeNear(Vector3 dir, float extent) const;  // cheap: a lake's water region within `extent` m may be here
    bool riverNear(Vector3 dir, float extent) const; // cheap: a river within `extent` m may be here
    bool waterNear(Vector3 dir, float extent) const { return lakeNear(dir, extent) || riverNear(dir, extent); }
    static constexpr float kLakeMargin = 60.0f;

    // Tests and stats.
    struct Stats { int cells = 0, landCells = 0, riverCells = 0, lakeCells = 0, mouths = 0, riverCellsAbove700 = 0, heads = 0, headFalls = 0; float cellSize = 0.0f, longestKm = 0.0f, highestSource = 0.0f; int valleyLipsMoved = 0, nodesLowered = 0; }; // heads: river sources; headFalls: those with a waterfall in their first 3 links (#625); valleyLipsMoved: falls' lips moved up to a bigger river's valley side (#631)
    Stats stats() const { return st; }
    // Every river link: the level never rises and the width never shrinks going downstream; returns
    // the number of links checked and the worst rise (m) / shrink (m) seen.
    int checkDownstream(float& worstRise, float& worstShrink) const;
    // Points along the longest river from its source to the sea (body-local unit directions), every
    // `step` metres, with the level the network gives there.
    void longestPath(float step, std::vector<Vector3>& dirs, std::vector<float>& levels) const;
    // Every river's centreline every `step` metres: the direction, the water level there (waterfalls step, #540) and the depth.
    void forEachCentrePoint(float step, const std::function<void(Vector3 dir, float level, float depth)>& fn) const;
    // Every link (tests, #638): its ends (body-local m), levels, full widths and depths at each end, and whether it lies in a lake.
    struct Link { Vector3 a, b; float la, lb, wa, wb, da, db; bool inLake; };
    void forEachLink(const std::function<void(const Link&)>& fn) const;
    // The waterfalls (#540): where each is (its lip), how far it drops (m), the downstream tangent, the river's half width.
    // poolRadius/poolDepth (#641): the plunge pool at the fall's foot (m; 0: none), a bowl centred 0.6 x poolRadius past the
    // lip; the river's water reaches its edge.
    struct Fall { Vector3 lip{}, down{}; float drop = 0.0f, top = 0.0f, halfWidth = 0.0f, t = 0.0f, linkLen = 0.0f, poolRadius = 0.0f, poolDepth = 0.0f, depth = 0.0f; }; // t: the lip's fraction along its link of linkLen m; depth: the water's at the lip (m)
    std::vector<Fall> waterfalls() const;
    // (#2528 part 1) Waterfalls near a point: fn once per fall whose lip lies within `reach` body-local
    // metres of `dir` (the per-cell index of forEachPieceNearId), with waterfalls()'s Fall values.
    void forEachFallNear(Vector3 dir, float reach, const std::function<void(const Fall&)>& fn) const;
    static constexpr float kMaxReach = 300.0f; // valley carving reaches at most this far from a centreline
    float reach() const { return reachM; }    // this network's reach (Params::maxReach)

    // River flow (#656, user: 'if a player fully dams up a river and diverts it elsewhere ... I want this to be possible'):
    // each link carries a share of its natural discharge (1: as generated). Less flow lowers and narrows its water (level
    // - depth x (1 - f^0.4), width x sqrt(f)); none leaves a dry bed (the channel stays: the terrain carve is unchanged).
    // The shares are int32 Q10 internally (1024 = 1 share, 0..1536); the public API stays float and converts at the boundary (#4178).
    // A released reach's measured outflow sets the link at its downstream edge (setReachFlow); stepFlow carries changes
    // down the network at ~5 m/s, mixing at confluences by discharge; lakes keep their level (their whole basin feeds them).
    // Bake-native networks only. Lock-free for readers (nearest() reads a relaxed atomic per piece).
    float flowOf(int piece) const;
    void setReachFlow(int piece, float share) const; // share of the natural discharge leaving a released reach here
    void clearReachFlow(int piece) const;
    // The first link below `piece` (downstream) that starts more than `dist` m from `centre` (body-local m): a released
    // reach drives the flow from there, so the links under the reach keep their natural water (its sink classifies on them).
    int pieceBeyond(int piece, Vector3 centre, float dist) const;
    // While one lives on this thread, nearest() reports the natural river (ground materials: a dried bed keeps its stones).
    struct NaturalScope { NaturalScope(); ~NaturalScope(); bool prev; };
    // Advances the flow by dt seconds; appends the pieces whose water changed visibly since they were last reported.
    bool stepFlow(float dt, std::vector<int>& changed) const;
    struct PieceBounds { Vector3 mid; float radius; };
    PieceBounds pieceBounds(int piece) const;    // body-local centre and a radius covering its water (refreshes)
    // Save / load: the pieces off their natural flow and the reach overrides.
    void flowState(std::vector<std::pair<int, float>>& cur, std::vector<std::pair<int, float>>& set) const;
    void setFlowState(const std::vector<std::pair<int, float>>& cur, const std::vector<std::pair<int, float>>& set) const;

private:
    RiverNetwork() = default; // Load()
    void serialise(std::vector<unsigned char>& out) const;
    bool deserialise(const unsigned char* p, size_t size);
    void initFlow(); // every piece at its natural flow (#656)
    float R = 1.0f, cell = 420.0f, reachM = kMaxReach;
    int n = 1; // cells per face edge
    std::vector<float> h, F, L, hw, dep;
    std::vector<int> parent, mainChild;
    std::vector<float> acc;
    std::vector<unsigned char> river, lake;
    std::vector<float> lakeLevel;          // per lake cell: its basin's water level (m)
    std::vector<unsigned char> lakeSteps;  // cells to the nearest lake cell (capped at 255)
    std::vector<int> lakeIdOf;             // per cell: its lake's id, or -1
    std::vector<LakeInfo> lakes;
    static constexpr int kBackFalls = 3; // falls up its main stream a link's valley keeps a gorge head under (#631)
    // #641: a fall's site, made with the network (bake-native): the floor beside the river below the lip on each bank (0: right
    // of the flow, 1: left), every kSiteStep m from the lip; past the last knot the last value holds.
    static constexpr int kSiteKnots = 24;
    static constexpr float kSiteStep = 5.0f; // m
    // The plunge pool: centre (body-local m, on the lower water), radius and depth under the water (m); radius 0: none.
    struct FallSite { float floorW[2][kSiteKnots]; Vector3 poolC{}; float poolR = 0.0f, poolD = 0.0f; };
    // The pool of piece i holding p (body-local m) past its lip: its site, else nullptr; dc = the distance from its centre.
    const FallSite* poolAt(int i, Vector3 p, float& dc) const;
    std::vector<FallSite> sites;
    void buildSites();
    // ca/cb (#2524): the valley's shape at the piece's two nodes (stored; PlanetErosion::valleyShape from the node's half width
    // and the valley noise there).
    struct Piece { Vector3 a, b; float la, lb, wa, wb, da, db; PlanetErosion::ValleyShape ca{}, cb{}; Vector3 mid{}; float halfLen = 0.0f; float fallT = -1.0f; float reachSlope = 0.0f, backSlope = 0.0f; bool inLake = false; int site = -1; float backTop = -1e30f, backDist = 0.0f; Vector3 backLip{}, backDir{}; int backFalls[kBackFalls] = { -1, -1, -1 }; }; // backFalls: the pieces holding the nearest falls up its main stream, nearest first (#631) // backTop/backDist/backLip/backDir (#631): the water over the nearest fall up its main stream, how far along the river that lip is, the lip and the fall's direction // positions in metres (body-local); mid/halfLen: a bounding sphere for nearest(); fallT >= 0: a waterfall at that fraction (la before it, lb after, #540)
    std::vector<Piece> pieces;
    std::vector<std::vector<int>> index; // cell -> pieces within reach
    Stats st;

    int cellOf(Vector3 dir) const;
    Vector3 centre(int c) const;
    void neighbours(int c, int out[8]) const;
    float distToCell(Vector3 dir, int c) const; // m from a direction to cell c's square (0 inside)
    // Bake-native (#547)
    const PlanetErosion* bake = nullptr;
    std::unordered_map<int, int> fineLake;  // bake cell -> lake id
    std::vector<int> nodeCell, nodeParent, nodePiece; // per node: its bake cell, the node it drains to (-1: the sea), its piece
    std::vector<float> nodeDisc; // per node: the discharge's half width (m), before the valley fill (#637); never shrinks downstream
    // River flow (#656): per node its discharge (as an area at the default runoff), the order sources first, and the state
    // (#4178: the shares are int32 Q10 - 1024 = 1 share - so the sim is deterministic integer math).
    std::vector<float> nodeQ, nodeChildQ; // discharge (as a drainage area), and its tributaries' together
    std::vector<int> nodeTopo;
    std::unique_ptr<std::atomic<int32_t>[]> flowCur; // per piece, Q10: 1024 = 1 share (#4178)
    mutable std::vector<int32_t> flowSet, flowSent; // Q10; flowSet < 0: no override
    mutable std::vector<int32_t> flowDen; // per piece max(1024, round(2*halfLen*1024)): stepFlow ease denominator (#4178)
    mutable std::atomic<bool> flowAny{ false };         // some piece is off its natural flow (readers skip the lookup otherwise)
    mutable std::mutex flowMx;                     // writers (stepFlow, setReachFlow, setFlowState)
    bool fineLakeAt(Vector3 dir, float& level, float& outside, int& id) const;
    void settleOpenWater(const Params& params, float lakeDepth, const std::vector<int>& endLakes); // #6398
    std::map<int, float> pondCaps; // #6398: bake pond index -> its level's cap (ordered: serialised)
    std::vector<OpenChange> changes;
    // #2524: each piece's backSlope, the rise per metre of its valley floor behind its start (over the links feeding it).
    // Derived from the stored levels after a build and after a load (not stored: the host and a client compute the same).
    void initBackSlopes();
    // The water level a piece's valley floors at for a point p (body-local m), with its distance and segment parameter (#631).
    // valley: for the valley cut (a gorge head behind a lip upstream), not the channel.
    float valleyLevel(const Piece& pc, Vector3 p, float& d, float& t, bool valley = false, const RockSlope* rockSlope = nullptr) const;
};

#endif
