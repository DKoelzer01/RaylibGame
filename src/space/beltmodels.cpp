#include "beltmodels.h"
#include "beltsim.h"
#include "conduit.h"
#include "factory.h"
#include "instancebatch.h"
#include "itemicons.h"
#include "netclient.h"
#include "plots.h"
#include "scene.h"
#include "translucent.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <cmath>
#include <ostream>
#include <string>
#include <unordered_map>
#include <vector>

namespace {

// Plot coordinates: x east, y up, z north, in metres from the plot origin (Plot::cellModel); conduit slots are 1/8 cell.
// A belt run's points are its centreline on a floor layer: the belt is kBeltWidth slots across, centred on it.
constexpr float kSlot = kCellSize / 8.0f;          // m
constexpr float kHalfW = kBeltWidth * 0.5f;        // slots
constexpr float kTop = 0.85f;                      // the belt surface over its floor layer (slots): just under 1/8 cell
constexpr float kRailW = 0.3f, kRailH = 1.1f;      // the side rails (slots): a lip the items sit between
constexpr float kChevronEvery = 4.0f;              // slots: a chevron every half cell
constexpr float kItemSize = 0.09f;                 // m: items ride 1/4 cell (0.125 m) apart at the closest
constexpr float kDrawRange = 96.0f, kItemRange = 48.0f, kIconRange = 20.0f; // m from the camera
const Color kSlab{ 44, 44, 48, 255 }, kRail{ 118, 122, 128, 255 }, kChevron{ 214, 176, 48, 255 };
const Color kTube{ 78, 112, 108, 255 }; // (#1695) distinct from the belt colours

BeltDrawStats stats;

struct Decal { Vector3 c; std::string id; float light; };
struct PlotDecals { Matrix model; std::vector<Decal> decals; };
std::vector<PlotDecals> decalPlots; // this frame's, for Belts_DrawIcons

struct PlotState { uint64_t version = ~0ull; float buried = 0.0f; };
std::unordered_map<uint64_t, PlotState> plotState;

int Get(CInt3 p, int axis) { return axis == 0 ? p.x : axis == 1 ? p.y : p.z; }
void Set(CInt3& p, int axis, int v) { (axis == 0 ? p.x : axis == 1 ? p.y : p.z) = v; }
float& At(Vector3& v, int axis) { return axis == 0 ? v.x : axis == 1 ? v.y : v.z; }

int gItemColourCalls = 0; // test counter: entries into ItemColour

// The icon's mean colour (its opaque pixels), from a copy of the atlas read back once.
Color ItemColour(const std::string& id) {
    ++gItemColourCalls;
    static std::unordered_map<std::string, Color> cache;
    static Image atlas{};
    static unsigned atlasId = 0;
    const Texture2D tex = ItemIcons_Texture();
    if (tex.id != atlasId) { // first use, or the atlas was rebuilt
        if (atlas.data) UnloadImage(atlas);
        atlas = tex.id ? LoadImageFromTexture(tex) : Image{};
        atlasId = tex.id;
        cache.clear();
    }
    if (auto it = cache.find(id); it != cache.end()) return it->second;
    Color c{ 150, 150, 150, 255 };
    if (atlas.data && ItemIcons_Has(id)) {
        const Rectangle r = ItemIcons_Source(id);
        double sr = 0, sg = 0, sb = 0; int n = 0;
        for (int y = (int)r.y; y < (int)(r.y + r.height) && y < atlas.height; ++y)
            for (int x = (int)r.x; x < (int)(r.x + r.width) && x < atlas.width; ++x) {
                const Color p = GetImageColor(atlas, x, y);
                if (p.a < 128) continue;
                sr += p.r; sg += p.g; sb += p.b; ++n;
            }
        if (n > 0) c = { (unsigned char)(sr / n), (unsigned char)(sg / n), (unsigned char)(sb / n), 255 };
    }
    cache[id] = c;
    return c;
}

// One ItemColour call per type per frame: the frame's cache, filled on first use of a type.
Color CachedItemColour(std::unordered_map<std::string, Color>& frameCache, const std::string& id) {
    if (auto it = frameCache.find(id); it != frameCache.end()) return it->second;
    Color c = ItemColour(id);
    frameCache[id] = c;
    return c;
}

// The point s slots along the run's centreline (clamped to its ends), in plot metres on its floor layer.
Vector3 PointAt(const ConduitRun& run, float s) {
    for (size_t i = 0; i + 1 < run.points.size(); ++i) {
        const CInt3 a = run.points[i], b = run.points[i + 1];
        const int axis = a.x != b.x ? 0 : a.z != b.z ? 2 : 1;
        const float len = (float)std::abs(Get(b, axis) - Get(a, axis));
        if (s <= len || i + 2 == run.points.size()) {
            Vector3 v{ (float)a.x, (float)a.y, (float)a.z };
            At(v, axis) += (Get(b, axis) > Get(a, axis) ? 1.0f : -1.0f) * std::clamp(s, 0.0f, len);
            return Vector3Scale(v, kSlot);
        }
        s -= len;
    }
    return run.points.empty() ? Vector3{} : Vector3Scale({ (float)run.points[0].x, (float)run.points[0].y, (float)run.points[0].z }, kSlot);
}

// A box in slot units (lo/hi corners) as one instance.
void SlotBox(Vector3 lo, Vector3 hi, Color c) {
    IB_Cube(Vector3Scale(Vector3Add(lo, hi), 0.5f * kSlot), Vector3Scale(Vector3Subtract(hi, lo), kSlot), c);
}

struct TubeBox { CInt3 lo, hi; }; // (#1695) one tube segment: the box [lo, hi) in slots

struct TubeFrameBox { Vector3 lo, hi; }; // (#5387) one opaque frame bar/ring strip in slots (floats)

std::vector<TubeBox> TubeBoxes(const ConduitRun& run);
std::vector<TubeFrameBox> TubeFrameBoxes(const ConduitRun& run);

// One run: per segment the slab and its two rails, then the chevrons (scrolling `phase` slots along the flow). An inner
// corner point gets the slab's square; the outer rail runs on around it, the inner one stops short.
void DrawRun(const ConduitRun& run, float phase, Vector3 camPlot) {
    const size_t n = run.points.size();
    float segStart = 0.0f;
    for (size_t i = 0; i + 1 < n; ++i) {
        const CInt3 a = run.points[i], b = run.points[i + 1];
        const int axis = a.x != b.x ? 0 : a.z != b.z ? 2 : 1, across = axis == 0 ? 2 : 0;
        const int dir = Get(b, axis) > Get(a, axis) ? 1 : -1;
        const float len = (float)std::abs(Get(b, axis) - Get(a, axis));
        const float c = (float)Get(a, across), y0 = (float)a.y;
        const float lo = (float)std::min(Get(a, axis), Get(b, axis)), hi = (float)std::max(Get(a, axis), Get(b, axis));
        Vector3 mid{ (float)a.x, (float)a.y, (float)a.z };
        At(mid, axis) = 0.5f * (lo + hi);
        if (Vector3Distance(Vector3Scale(mid, kSlot), camPlot) > kDrawRange + len * 0.5f * kSlot) { segStart += len; continue; }
        if (axis == 1) { // (#3997) a lift: the horizontal slab and rails stood up as a column, kBeltWidth x kBeltWidth in x and z (Conduit_Slots' y rule); no chevrons - the items riding up read the motion
            const float ylo = (float)std::min(a.y, b.y), yhi = (float)std::max(a.y, b.y);
            const float cx = (float)a.x, cz = (float)a.z;
            SlotBox({ cx - kHalfW, ylo, cz - kHalfW }, { cx + kHalfW, yhi, cz + kHalfW }, kSlab);
            for (int side = -1; side <= 1; side += 2) {
                const float r0 = side < 0 ? cx - kHalfW : cx + kHalfW - kRailW;
                SlotBox({ r0, ylo, cz - kHalfW }, { r0 + kRailW, yhi, cz + kHalfW }, kRail);
            }
            stats.segments++;
            stats.lifts++;
            segStart += len;
            continue;
        }
        // The ends at an inner corner: the other segment's direction away from the corner, across this one (+1 / -1), else 0.
        auto turn = [&](size_t corner, size_t other) {
            if (corner == 0 || corner + 1 == n) return 0;
            const int d = Get(run.points[other], across) - Get(run.points[corner], across);
            return d > 0 ? 1 : d < 0 ? -1 : 0;
        };
        const int turnLo = dir > 0 ? turn(i, i - 1) : turn(i + 1, i + 2), turnHi = dir > 0 ? turn(i + 1, i + 2) : turn(i, i - 1);
        auto box = [&](float l, float h, float c0, float c1, float y1, Color col) {
            Vector3 vlo{}, vhi{};
            At(vlo, axis) = l; At(vhi, axis) = h; At(vlo, across) = c0; At(vhi, across) = c1; vlo.y = y0; vhi.y = y0 + y1;
            SlotBox(vlo, vhi, col);
        };
        box(lo - (turnLo ? kHalfW : 0.0f), hi + (turnHi ? kHalfW : 0.0f), c - kHalfW, c + kHalfW, kTop, kSlab);
        for (int side = -1; side <= 1; side += 2) {
            auto ext = [&](int t) { return t == 0 ? 0.0f : t == side ? -kHalfW : kHalfW; }; // inner: short; outer: around
            const float r0 = side < 0 ? c - kHalfW : c + kHalfW - kRailW;
            box(lo - ext(turnLo), hi + ext(turnHi), r0, r0 + kRailW, kRailH, kRail);
        }
        stats.segments++;
        // Chevrons: at run distances phase + k * kChevronEvery, clear of the segment's ends.
        const float yaw = axis == 0 ? (dir > 0 ? 0.0f : 180.0f) : (dir > 0 ? -90.0f : 90.0f); // local +x along the flow
        const float first = std::ceil((segStart + 1.5f - phase) / kChevronEvery) * kChevronEvery + phase;
        for (float s = first; s <= segStart + len - 1.5f; s += kChevronEvery) {
            Vector3 p{ (float)a.x, y0 + kTop + 0.03f, (float)a.z };
            At(p, axis) += dir * (s - segStart);
            rlPushMatrix();
            rlTranslatef(p.x * kSlot, p.y * kSlot, p.z * kSlot);
            rlRotatef(yaw, 0, 1, 0);
            for (int side = -1; side <= 1; side += 2) { // a ">" of two bars pointing along +x
                rlPushMatrix();
                rlTranslatef(-0.25f * kSlot, 0, side * 0.5f * kSlot);
                rlRotatef(side * 45.0f, 0, 1, 0);
                IB_Cube({ 0, 0, 0 }, { 1.5f * kSlot, 0.06f * kSlot, 0.32f * kSlot }, kChevron);
                rlPopMatrix();
            }
            rlPopMatrix();
            stats.chevrons++;
        }
        segStart += len;
    }
}

// One box per consecutive point pair of a run (#1695): the pair's axis runs [lo, hi), the other two axes are
// centred (size / 2 either side of the centreline, as Conduit_Slots' block); at an inner point each segment also runs
// on over that point's block, so a turn has no notch; fewer than two points: no boxes.
std::vector<TubeBox> TubeBoxes(const ConduitRun& run) {
    std::vector<TubeBox> boxes;
    for (size_t i = 0; i + 1 < run.points.size(); ++i) {
        const CInt3 a = run.points[i], b = run.points[i + 1];
        int axis = -1, diffs = 0;
        for (int k = 0; k < 3; ++k) if (Get(a, k) != Get(b, k)) { axis = k; ++diffs; }
        if (diffs != 1) continue;
        CInt3 lo = a, hi = a;
        if (axis == 0) { lo.x = std::min(a.x, b.x); hi.x = std::max(a.x, b.x); }
        else if (axis == 1) { lo.y = std::min(a.y, b.y); hi.y = std::max(a.y, b.y); }
        else { lo.z = std::min(a.z, b.z); hi.z = std::max(a.z, b.z); }
        for (int k = 0; k < 3; ++k) if (k != axis) {
            if (k == 0) { lo.x = a.x - run.size / 2; hi.x = lo.x + run.size; }
            else if (k == 1) { lo.y = a.y - run.size / 2; hi.y = lo.y + run.size; }
            else { lo.z = a.z - run.size / 2; hi.z = lo.z + run.size; }
        }
        for (const size_t k : { i, i + 1 }) {
            if (k == 0 || k + 1 == run.points.size()) continue;
            const int from = Get(run.points[k], axis) - run.size / 2;
            Set(lo, axis, std::min(Get(lo, axis), from));
            Set(hi, axis, std::max(Get(hi, axis), from + run.size));
        }
        boxes.push_back({ lo, hi });
    }
    return boxes;
}

// (#5387) Opaque frame geometry for a tube: 4 corner bars per segment and 4 perimeter strips per point, t thick
// (1/10 of the tube width), so the translucent faces read as a framed conduit. Bars run the segment's full
// [lo, hi] (joint extension included); rings never cover the cross-section centre.
std::vector<TubeFrameBox> TubeFrameBoxes(const ConduitRun& run) {
    const float t = run.size * 0.1f; // slots: bar/ring thickness, 1/10 of the tube width
    if (run.points.size() < 2 || t <= 0.0f) return {};
    struct Seg { int axis; Vector3 lo, hi; };
    std::vector<Seg> segs;
    for (size_t i = 0; i + 1 < run.points.size(); ++i) { // same recompute as TubeBoxes, in floats
        const CInt3 a = run.points[i], b = run.points[i + 1];
        int axis = -1, diffs = 0;
        for (int k = 0; k < 3; ++k) if (Get(a, k) != Get(b, k)) { axis = k; ++diffs; }
        if (diffs != 1) continue;
        CInt3 lo = a, hi = a;
        if (axis == 0) { lo.x = std::min(a.x, b.x); hi.x = std::max(a.x, b.x); }
        else if (axis == 1) { lo.y = std::min(a.y, b.y); hi.y = std::max(a.y, b.y); }
        else { lo.z = std::min(a.z, b.z); hi.z = std::max(a.z, b.z); }
        for (int k = 0; k < 3; ++k) if (k != axis) {
            if (k == 0) { lo.x = a.x - run.size / 2; hi.x = lo.x + run.size; }
            else if (k == 1) { lo.y = a.y - run.size / 2; hi.y = lo.y + run.size; }
            else { lo.z = a.z - run.size / 2; hi.z = lo.z + run.size; }
        }
        for (const size_t k : { i, i + 1 }) {
            if (k == 0 || k + 1 == run.points.size()) continue;
            const int from = Get(run.points[k], axis) - run.size / 2;
            Set(lo, axis, std::min(Get(lo, axis), from));
            Set(hi, axis, std::max(Get(hi, axis), from + run.size));
        }
        segs.push_back({ axis, { (float)lo.x, (float)lo.y, (float)lo.z }, { (float)hi.x, (float)hi.y, (float)hi.z } });
    }
    if (segs.empty()) return {};
    std::vector<TubeFrameBox> boxes;
    auto get = [](const Vector3& v, int axis) { return axis == 0 ? v.x : axis == 1 ? v.y : v.z; }; // At() is non-const
    auto crossAxes = [](int axis, int& u, int& v) { // the two axes other than `axis`, in axis order
        int n = 0;
        for (int k = 0; k < 3; ++k) if (k != axis) { if (n == 0) u = k; else v = k; ++n; }
    };
    auto strip = [&](const Seg& seg, float alo, float ahi, float ulo, float uhi, float vlo, float vhi) {
        int u, v; crossAxes(seg.axis, u, v);
        Vector3 lo{}, hi{};
        At(lo, seg.axis) = alo; At(hi, seg.axis) = ahi;
        At(lo, u) = ulo; At(hi, u) = uhi;
        At(lo, v) = vlo; At(hi, v) = vhi;
        boxes.push_back({ lo, hi });
    };
    for (const Seg& seg : segs) { // 4 corner bars, spanning the segment's full [lo, hi] along its axis
        int u, v; crossAxes(seg.axis, u, v);
        const float alo = get(seg.lo, seg.axis), ahi = get(seg.hi, seg.axis);
        for (int su = 0; su < 2; ++su) for (int sv = 0; sv < 2; ++sv) {
            const float ulo = su ? get(seg.hi, u) - t : get(seg.lo, u), uhi = su ? get(seg.hi, u) : get(seg.lo, u) + t;
            const float vlo = sv ? get(seg.hi, v) - t : get(seg.lo, v), vhi = sv ? get(seg.hi, v) : get(seg.lo, v) + t;
            strip(seg, alo, ahi, ulo, uhi, vlo, vhi);
        }
    }
    for (size_t pi = 0; pi < run.points.size(); ++pi) { // 4 perimeter strips at every run point
        const Seg& seg = pi == 0 ? segs.front() : pi + 1 == run.points.size() ? segs.back() : segs[pi - 1];
        int u, v; crossAxes(seg.axis, u, v);
        float alo, ahi;
        if (pi == 0) { alo = get(seg.lo, seg.axis); ahi = alo + t; }
        else if (pi + 1 == run.points.size()) { ahi = get(seg.hi, seg.axis); alo = ahi - t; }
        else { const float c = (float)Get(run.points[pi], seg.axis); alo = c - t / 2.0f; ahi = c + t / 2.0f; }
        const float ulo = get(seg.lo, u), uhi = get(seg.hi, u), vlo = get(seg.lo, v), vhi = get(seg.hi, v);
        // Interior only: the strip on the face toward a turning next segment would lie inside its
        // duct (cross-section in the other two axes) and cross the opening, so skip exactly that one.
        int nextAxis = -1, dir = 0;
        if (pi > 0 && pi + 1 < run.points.size()) {
            nextAxis = segs[pi].axis;
            const int delta = Get(run.points[pi + 1], nextAxis) - Get(run.points[pi], nextAxis);
            dir = delta > 0 ? 1 : delta < 0 ? -1 : 0;
        }
        if (!(nextAxis == u && dir < 0)) strip(seg, alo, ahi, ulo, ulo + t, vlo, vhi); // u-end strips, full width in v
        if (!(nextAxis == u && dir > 0)) strip(seg, alo, ahi, uhi - t, uhi, vlo, vhi);
        if (uhi - ulo > 2.0f * t) { // middle strips at the v ends, between the u strips; skip if no room
            if (!(nextAxis == v && dir < 0)) strip(seg, alo, ahi, ulo + t, uhi - t, vlo, vlo + t);
            if (!(nextAxis == v && dir > 0)) strip(seg, alo, ahi, ulo + t, uhi - t, vhi - t, vhi);
        }
    }
    return boxes;
}

struct TubeTranslucent { std::vector<std::pair<Vector3, Vector3>> boxes; float nearestSq = 0.0f; };

// (#5387) Which flush pass rasterizes one kFaces face of the slot box [lo, hi), for camPlot in plot-frame
// world units (slots * kSlot, as DrawTubeRun compares it). kFaces order: 0 z-lo, 1 z-hi, 2 y-lo, 3 x-hi,
// 4 y-hi, 5 x-lo. The windings point inward locally, but the plot frame is left-handed (plots.cpp:1474-1475)
// so winding mirrors in render space: the first pass (cull FRONT, frontPass false) draws the faces the
// camera is on the inward side of, the front pass (cull BACK) the faces it is on the outward side of.
bool TubeFaceInPass(int face, Vector3 lo, Vector3 hi, Vector3 camPlot, bool frontPass) {
    static constexpr int kAxis[6] = { 2, 2, 1, 0, 1, 0 };
    static constexpr bool kHi[6] = { false, true, false, true, true, false };
    const int axis = kAxis[face];
    const float plane = (kHi[face] ? (axis == 0 ? hi.x : axis == 1 ? hi.y : hi.z)
                                   : (axis == 0 ? lo.x : axis == 1 ? lo.y : lo.z)) * kSlot;
    const float cam = axis == 0 ? camPlot.x : axis == 1 ? camPlot.y : camPlot.z;
    const bool outward = kHi[face] ? cam > plane : cam < plane;
    return outward == frontPass;
}

void FlushTubeTranslucent(Matrix model, Vector3 camPlot, TubeTranslucent pending) {
    if (pending.boxes.empty()) return;
    constexpr unsigned char kTubeAlpha = 90; // 8-bit alpha: near tube faces are see-through
    const Color tube = Color{ (unsigned char)(kTube.r * kTubeAlpha / 255), (unsigned char)(kTube.g * kTubeAlpha / 255),
                              (unsigned char)(kTube.b * kTubeAlpha / 255), kTubeAlpha }; // premultiplied, for the flush's blend
    Translucent_Submit(pending.nearestSq, [model, camPlot, boxes = std::move(pending.boxes), tube] {
        rlPushMatrix();
        rlMultMatrixf(MatrixToFloat(model));
        static constexpr int kFaces[6][4] = { { 0, 1, 2, 3 }, { 4, 7, 6, 5 }, { 0, 4, 5, 1 },
                                               { 1, 5, 6, 2 }, { 2, 6, 7, 3 }, { 3, 7, 4, 0 } };
        for (const auto& [lo, hi] : boxes) {
            const Vector3 v[8] = { { lo.x * kSlot, lo.y * kSlot, lo.z * kSlot }, { hi.x * kSlot, lo.y * kSlot, lo.z * kSlot },
                                   { hi.x * kSlot, hi.y * kSlot, lo.z * kSlot }, { lo.x * kSlot, hi.y * kSlot, lo.z * kSlot },
                                   { lo.x * kSlot, lo.y * kSlot, hi.z * kSlot }, { hi.x * kSlot, lo.y * kSlot, hi.z * kSlot },
                                   { hi.x * kSlot, hi.y * kSlot, hi.z * kSlot }, { lo.x * kSlot, hi.y * kSlot, hi.z * kSlot } };
            for (int fi = 0; fi < 6; ++fi) {
                if (!TubeFaceInPass(fi, lo, hi, camPlot, Translucent_FrontPass())) continue;
                const auto& f = kFaces[fi];
                DrawTriangle3D(v[f[0]], v[f[1]], v[f[2]], tube);
                DrawTriangle3D(v[f[0]], v[f[2]], v[f[3]], tube);
            }
        }
        rlPopMatrix();
    });
}

// A tube run (#1695): its size-square segments as boxes, each skipped when its centre is out of draw range. Near
// boxes are collected in pending for the plot's single translucent submit, so the items inside stay visible; far
// ones, or a disabled queue, stay opaque.
constexpr float kShellInset = 0.02f; // slots: translucent shell inset off the frame bars' planes (#5387)

// Inset a TubeBox's two cross-section faces by kShellInset; inset an axis face only when its flag is set
// (run ends and turning joints), so it clears the frame bar / end-ring planes there, while collinear
// joints stay flush so consecutive segments still meet with no gap.
std::pair<Vector3, Vector3> InsetShellBox(const TubeBox& t, int axis, bool insetLo, bool insetHi) {
    Vector3 lo{ (float)t.lo.x, (float)t.lo.y, (float)t.lo.z };
    Vector3 hi{ (float)t.hi.x, (float)t.hi.y, (float)t.hi.z };
    for (int k = 0; k < 3; ++k) if (k != axis) { At(lo, k) += kShellInset; At(hi, k) -= kShellInset; }
    if (insetLo) At(lo, axis) += kShellInset;
    if (insetHi) At(hi, axis) -= kShellInset;
    return { lo, hi };
}

struct TubeGeomCache { std::vector<CInt3> points; int size = 0; std::vector<TubeBox> boxes; std::vector<TubeFrameBox> frames; std::vector<std::pair<Vector3, Vector3>> shell; };

void DrawTubeRun(const ConduitRun& run, Matrix model, Vector3 camPlot, Vector3 camera, TubeTranslucent& pending) {
    static std::unordered_map<const ConduitRun*, TubeGeomCache> cache; // main thread only; validated by points+size
    TubeGeomCache& cached = cache[&run];
    if (cached.points != run.points || cached.size != run.size) {
        cached.points = run.points; cached.size = run.size;
        cached.boxes = TubeBoxes(run); cached.frames = TubeFrameBoxes(run);
        cached.shell.clear(); // parallel to cached.boxes: same segment walk, same diffs != 1 skip
        size_t bi = 0;
        for (size_t i = 0; i + 1 < run.points.size() && bi < cached.boxes.size(); ++i) {
            const CInt3 a = run.points[i], b = run.points[i + 1];
            int axis = -1, diffs = 0;
            for (int k = 0; k < 3; ++k) if (Get(a, k) != Get(b, k)) { axis = k; ++diffs; }
            if (diffs != 1) continue;
            auto endInset = [&](size_t idx) { // inset at a run end or a turning joint; flush at a collinear joint
                if (idx == 0 || idx + 1 == run.points.size()) return true;
                const size_t ni = idx == i ? i - 1 : i + 1; // neighbouring segment index
                int naxis = -1, ndiffs = 0;
                for (int k = 0; k < 3; ++k) if (Get(run.points[ni], k) != Get(run.points[ni + 1], k)) { naxis = k; ++ndiffs; }
                return ndiffs != 1 || naxis != axis;
            };
            const bool loIsA = Get(a, axis) < Get(b, axis); // lo end is at point i iff a is the lower end
            cached.shell.push_back(InsetShellBox(cached.boxes[bi++], axis,
                endInset(loIsA ? i : i + 1), endInset(loIsA ? i + 1 : i)));
        }
    }
    for (size_t bi = 0; bi < cached.boxes.size(); ++bi) {
        const TubeBox& t = cached.boxes[bi];
        const Vector3 lo{ (float)t.lo.x, (float)t.lo.y, (float)t.lo.z };
        const Vector3 hi{ (float)t.hi.x, (float)t.hi.y, (float)t.hi.z };
        const Vector3 centre = Vector3Scale(Vector3Add(lo, hi), 0.5f * kSlot);
        const float dist = Vector3Distance(centre, camPlot);
        if (dist > kDrawRange) continue;
        if (dist <= kItemRange && Translucent_Enabled()) {
            const float distanceSq = Vector3DistanceSqr(Vector3Transform(centre, model), camera);
            if (pending.boxes.empty() || distanceSq < pending.nearestSq) pending.nearestSq = distanceSq;
            pending.boxes.push_back(bi < cached.shell.size() ? cached.shell[bi] : std::make_pair(lo, hi)); // inset shell; face mask reads these
        } else {
            SlotBox(lo, hi, kTube);
        }
        stats.segments++;
    }
    // (#5387) Opaque frame (alpha 255, kTube): lit/shadowed like other conduits, instead of translucent edges.
    for (const TubeFrameBox& f : cached.frames) {
        if (Vector3Distance(Vector3Scale(Vector3Add(f.lo, f.hi), 0.5f * kSlot), camPlot) > kDrawRange) continue;
        SlotBox(f.lo, f.hi, kTube);
    }
}

} // namespace

const BeltDrawStats& Belts_LastStats() { return stats; }

void Belts_Draw3D(Scene& world) {
    stats = BeltDrawStats{};
    decalPlots.clear();
    std::unordered_map<std::string, Color> frameColours; // (#5387) ItemColour once per type per frame
    const Vector3 sun = Vector3Normalize(world.sunDirection);
    const double clock = Factory::TickClock();
    static Factory::BeltPlotView view;
    rlDrawRenderBatchActive();
    for (const auto& obj : world.objects) {
        Planetoid* body = dynamic_cast<Planetoid*>(obj.get());
        if (!body || !body->isActive || !body->plots) continue;
        const Vector3 camBody = body->toLocal(world.camera.position);
        for (auto& plot : body->plots->plots) {
            if (plot->belts.empty()) continue;
            if (Vector3Distance(plot->toBody({ 0, 0, 0 }), camBody) > 500.0f) continue;
            const Vector3 camPlot = plot->toPlot(camBody);
            PlotState& st = plotState[(body->id * 1315423911ull) ^ plot->id];
            if (st.version != (uint64_t)plot->version) { // sky exposure 1 m over the plot's floor, as the machines (#284)
                st.version = (uint64_t)plot->version;
                st.buried = 0.0f;
                if (body->field) {
                    const Vector3 at = plot->toBody({ 0.0f, 1.0f, 0.0f });
                    const float len = Vector3Length(at);
                    float sky = 1.0f;
                    if (len > 1.0f) body->field->materialSky(at, 1.0f, 1.0f, Vector3Scale(at, 1.0f / len), sky);
                    st.buried = 1.0f - sky;
                }
            }
            const Matrix model = plot->cellModel(*body, world.renderOrigin); // plot coordinates in double (#271)
            const float light = 0.45f + 0.55f * std::clamp(Vector3DotProduct(sun, body->dirToWorld(plot->up)) * 2.0f + 0.5f, 0.0f, 1.0f);
            rlPushMatrix();
            rlMultMatrixf(MatrixToFloat(model));
            IB_SetBuried(st.buried);
            TubeTranslucent tubePending;
            for (const ConduitRun& run : plot->belts) {
                if (run.kind == ConduitKind::Tube) { DrawTubeRun(run, model, camPlot, world.camera.position, tubePending); stats.runs++; continue; } // (#1695)
                const ConduitMaterial* mat = Conduit_Materials().find(run.material);
                // The factory's clock (pauses with the game): 1/64 cell a tick -> slots, wrapped in double before the float
                const float phase = (float)std::fmod(clock * (mat ? mat->speed : 0) / kBeltSub, (double)kChevronEvery);
                DrawRun(run, phase, camPlot);
                stats.runs++;
            }
            FlushTubeTranslucent(model, camPlot, std::move(tubePending));
            // The items, from the factory's last published tick, carried on by the sim time since (up to two ticks, while the
            // factory thread is one behind), held back behind the item ahead and at the end as the sim moves them.
            // (#3814) A joined client runs no factory: its replica of the host's belts and tubes, carried on to its next step.
            const BeltReplica* rep = gNetRole == NetRole::Client && gNetClient ? gNetClient->belts.find({ body->netId, plot->id }) : nullptr;
            if (rep) Factory::ReplicaItems(*rep, gNetClient->belts, view);
            if (rep || (gNetRole != NetRole::Client && Factory::BeltItems(body->id, plot->id, view))) {
                const float frac = rep ? rep->fraction() : (float)std::clamp(clock - (double)view.tick, 0.0, 2.0);
                PlotDecals pd; pd.model = model;
                for (const Factory::BeltLineView& line : view.lines) {
                    const ConduitRun* run = nullptr;
                    for (const ConduitRun& r : plot->belts) if (r.id == line.run) { run = &r; break; }
                    if (!run || run->points.size() < 2) continue;
                    float ahead = (float)line.length + kBeltGap;
                    for (size_t k = 0; k < line.pos.size() && k < line.items.size(); ++k) {
                        const float p = (float)line.pos[k];
                        const float d = std::max(p, std::min(p + (line.asleep ? 0.0f : line.speed * frac), std::min((float)line.length, ahead - kBeltGap)));
                        ahead = d;
                        Vector3 c = PointAt(*run, d / kBeltSub);
                        if (Vector3Distance(c, camPlot) > kItemRange) continue;
                        if (run->kind != ConduitKind::Tube) c.y += (kTop * kSlot) + kItemSize * 0.5f; // tubes ride on the path itself: PointAt already returns the centreline
                        const std::string* name = nullptr;
                        for (const auto& nm : view.names) if (nm.first == line.items[k]) { name = &nm.second; break; }
                        IB_Cube(c, { kItemSize, kItemSize, kItemSize }, name ? CachedItemColour(frameColours, *name) : Color{ 150, 150, 150, 255 });
                        stats.items++;
                        if (name && Vector3Distance(c, camPlot) < kIconRange) pd.decals.push_back({ c, *name, light });
                    }
                }
                if (!pd.decals.empty()) decalPlots.push_back(std::move(pd));
            }
            IB_SetBuried(0.0f);
            rlPopMatrix();
        }
    }
}

void Belts_DrawIcons(Scene&) {
    if (decalPlots.empty()) return;
    const Texture2D tex = ItemIcons_Texture();
    if (!tex.id) return;
    rlDrawRenderBatchActive();
    rlDisableBackfaceCulling(); // the plot frame is left-handed
    const float h = kItemSize * 0.45f, up = kItemSize * 0.5f + 0.002f;
    for (const PlotDecals& pd : decalPlots) {
        rlPushMatrix();
        rlMultMatrixf(MatrixToFloat(pd.model));
        rlSetTexture(tex.id);
        rlBegin(RL_QUADS);
        for (const Decal& d : pd.decals) {
            float uv0[2], uv1[2];
            ItemIcons_UV(d.id, uv0, uv1);
            const unsigned char l = (unsigned char)std::clamp(d.light * 255.0f, 0.0f, 255.0f);
            rlColor4ub(l, l, l, 255);
            rlNormal3f(0, 1, 0);
            const float y = d.c.y + up;
            rlTexCoord2f(uv0[0], uv0[1]); rlVertex3f(d.c.x - h, y, d.c.z - h);
            rlTexCoord2f(uv0[0], uv1[1]); rlVertex3f(d.c.x - h, y, d.c.z + h);
            rlTexCoord2f(uv1[0], uv1[1]); rlVertex3f(d.c.x + h, y, d.c.z + h);
            rlTexCoord2f(uv1[0], uv0[1]); rlVertex3f(d.c.x + h, y, d.c.z - h);
            stats.icons++;
        }
        rlEnd();
        rlSetTexture(0);
        rlPopMatrix();
    }
    rlDrawRenderBatchActive();
    rlEnableBackfaceCulling();
    decalPlots.clear();
}

// raylib's Color has no equality; the frame-cache test compares colours by channel.
// Global scope (not the anonymous namespace above): ADL for a global type would not find it there.
bool operator==(Color a, Color b) { return a.r == b.r && a.g == b.g && a.b == b.b && a.a == b.a; }
std::ostream& operator<<(std::ostream& os, Color c) { return os << "Color{" << (int)c.r << ", " << (int)c.g << ", " << (int)c.b << ", " << (int)c.a << "}"; }

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(BeltModels, TubeBoxesAreTheSizeSquareRoundEachSegment) {
    ConduitRun run;
    run.kind = ConduitKind::Tube;
    run.size = 2; // slots
    run.points = { { 6, 0, 4 }, { 40, 0, 4 } };
    std::vector<TubeBox> boxes = TubeBoxes(run);
    ASSERT_EQ(boxes.size(), 1u);
    EXPECT_EQ(boxes[0].lo.x, 6);  EXPECT_EQ(boxes[0].hi.x, 40);
    EXPECT_EQ(boxes[0].lo.y, -1); EXPECT_EQ(boxes[0].hi.y, 1);
    EXPECT_EQ(boxes[0].lo.z, 3);  EXPECT_EQ(boxes[0].hi.z, 5);
    run.points = { { 0, 8, 0 }, { 8, 8, 0 }, { 8, 8, 16 } }; // a corner
    boxes = TubeBoxes(run);
    ASSERT_EQ(boxes.size(), 2u);
    EXPECT_EQ(boxes[0].lo.x, 0);  EXPECT_EQ(boxes[0].hi.x, 9) << "on over the corner block";
    EXPECT_EQ(boxes[1].lo.z, -1); EXPECT_EQ(boxes[1].hi.z, 16);
    run.points = { { 6, 0, 20 }, { 40, 0, 20 }, { 40, 0, 36 } };
    boxes = TubeBoxes(run);
    for (const CInt3& s : Conduit_Slots(run)) { // every occupied slot of the turn is drawn
        if (s.x < 39 || s.z > 20) continue;
        EXPECT_TRUE(std::any_of(boxes.begin(), boxes.end(), [&](const TubeBox& t) {
            return s.x >= t.lo.x && s.x < t.hi.x && s.y >= t.lo.y && s.y < t.hi.y && s.z >= t.lo.z && s.z < t.hi.z;
        })) << s.x << "," << s.y << "," << s.z;
    }
}

TEST(BeltModels, TubeFrameBoxesBarsRingsAndNoOpeningCrossing) {
    ConduitRun run;
    run.kind = ConduitKind::Tube;
    run.size = 2; // slots: t = 0.2
    run.points = { { 6, 0, 4 }, { 40, 0, 4 } };
    std::vector<TubeFrameBox> boxes = TubeFrameBoxes(run);
    ASSERT_EQ(boxes.size(), 12u); // 4 bars + 2 rings x 4
    auto contains = [](const TubeFrameBox& b, float x, float y, float z) {
        return x >= b.lo.x && x <= b.hi.x && y >= b.lo.y && y <= b.hi.y && z >= b.lo.z && z <= b.hi.z;
    };
    int bars = 0, startRings = 0, endRings = 0;
    for (const TubeFrameBox& b : boxes) {
        if (b.lo.x <= 6.0f + 1e-4f && b.hi.x >= 40.0f - 1e-4f) {
            ++bars;
            EXPECT_TRUE((std::abs(b.lo.y + 1.0f) < 1e-4f && std::abs(b.hi.y + 0.8f) < 1e-4f) ||
                        (std::abs(b.lo.y - 0.8f) < 1e-4f && std::abs(b.hi.y - 1.0f) < 1e-4f));
            EXPECT_TRUE((std::abs(b.lo.z - 3.0f) < 1e-4f && std::abs(b.hi.z - 3.2f) < 1e-4f) ||
                        (std::abs(b.lo.z - 4.8f) < 1e-4f && std::abs(b.hi.z - 5.0f) < 1e-4f));
        } else if (std::abs(b.lo.x - 6.0f) < 1e-4f && std::abs(b.hi.x - 6.2f) < 1e-4f) {
            ++startRings;
        } else if (std::abs(b.lo.x - 39.8f) < 1e-4f && std::abs(b.hi.x - 40.0f) < 1e-4f) {
            ++endRings;
        }
    }
    EXPECT_EQ(bars, 4);
    EXPECT_EQ(startRings, 4);
    EXPECT_EQ(endRings, 4);
    for (const TubeFrameBox& b : boxes) {
        EXPECT_FALSE(contains(b, 23.0f, 0.0f, 4.0f)) << "centre covered";
        EXPECT_FALSE(contains(b, 6.1f, 0.0f, 4.0f)) << "start-ring centre covered";
    }
    run.points = { { 0, 8, 0 }, { 8, 8, 0 }, { 8, 8, 16 } }; // a corner
    boxes = TubeFrameBoxes(run);
    ASSERT_EQ(boxes.size(), 19u); // 8 bars + 3 rings x 4 - 1 skipped exit strip
    bool firstBarOverCorner = false, secondBarUnderCorner = false;
    for (const TubeFrameBox& b : boxes) {
        if (b.lo.z <= 0.0f + 1e-4f && b.hi.z >= 0.0f - 1e-4f && b.hi.x >= 9.0f) firstBarOverCorner = true; // x-axis bar
        if (b.lo.x <= 8.0f + 1e-4f && b.hi.x >= 8.0f - 1e-4f && b.lo.z <= -1.0f) secondBarUnderCorner = true; // z-axis bar
        EXPECT_FALSE(contains(b, 8.0f, 8.0f, 8.0f)) << "second-segment centre covered";
        EXPECT_FALSE(contains(b, 8.0f, 8.0f, 0.0f)) << "corner centre covered";
    }
    EXPECT_TRUE(firstBarOverCorner);
    EXPECT_TRUE(secondBarUnderCorner);
}

TEST(BeltModels, TubeFrameBoxesCornerRingDoesNotCrossOpening) {
    ConduitRun run;
    run.kind = ConduitKind::Tube;
    run.size = 2; // slots: t = 0.2
    auto contains = [](const TubeFrameBox& b, float x, float y, float z) {
        return x >= b.lo.x && x <= b.hi.x && y >= b.lo.y && y <= b.hi.y && z >= b.lo.z && z <= b.hi.z;
    };
    auto anyContains = [&](const std::vector<TubeFrameBox>& boxes, float x, float y, float z) {
        return std::any_of(boxes.begin(), boxes.end(), [&](const TubeFrameBox& b) { return contains(b, x, y, z); });
    };
    run.points = { { 0, 8, 0 }, { 8, 8, 0 }, { 8, 8, 16 } }; // corner
    std::vector<TubeFrameBox> boxes = TubeFrameBoxes(run);
    EXPECT_FALSE(anyContains(boxes, 8.0f, 8.0f, 0.9f)); // exit strip skipped
    EXPECT_TRUE(anyContains(boxes, 8.0f, 8.0f, -0.9f)); // entry strip kept
    ASSERT_EQ(boxes.size(), 19u);
    EXPECT_TRUE(std::any_of(boxes.begin(), boxes.end(), [](const TubeFrameBox& b) { return b.hi.x >= 9.0f; }));
    run.points = { { 0, 0, 0 }, { 8, 0, 0 }, { 8, 8, 0 } }; // lift up
    boxes = TubeFrameBoxes(run);
    EXPECT_FALSE(anyContains(boxes, 8.0f, 0.9f, 0.0f));
    EXPECT_TRUE(anyContains(boxes, 8.0f, -0.9f, 0.0f));
    run.points = { { 0, 8, 0 }, { 8, 8, 0 }, { 8, 0, 0 } }; // lift down
    boxes = TubeFrameBoxes(run);
    EXPECT_FALSE(anyContains(boxes, 8.0f, 7.1f, 0.0f));
    EXPECT_TRUE(anyContains(boxes, 8.0f, 8.9f, 0.0f));
}
TEST(BeltModels, TubeGeometryCachedUntilRunChanges) {
    ConduitRun run;
    run.kind = ConduitKind::Tube;
    run.size = 2;
    run.points = { { 0, 0, 0 }, { 8, 0, 0 }, { 8, 0, 8 }, { 16, 0, 8 } }; // 3 segments
    TubeTranslucent pending;
    DrawTubeRun(run, MatrixIdentity(), { 0, 0, 0 }, { 0, 0, 0 }, pending);
    EXPECT_EQ(pending.boxes.size(), 3u);
    const Vector3 firstLo = pending.boxes.front().first;
    DrawTubeRun(run, MatrixIdentity(), { 0, 0, 0 }, { 0, 0, 0 }, pending); // cached: same 3 boxes again
    EXPECT_EQ(pending.boxes.size(), 6u);
    EXPECT_EQ(pending.boxes[3].first.x, firstLo.x); // second call reuses the first call's boxes, in order
    run.points = { { 0, 0, 16 }, { 8, 0, 16 }, { 8, 0, 24 }, { 16, 0, 24 } }; // moved: recomputed
    DrawTubeRun(run, MatrixIdentity(), { 0, 0, 0 }, { 0, 0, 0 }, pending);
    EXPECT_EQ(pending.boxes.size(), 9u);
    EXPECT_NEAR(pending.boxes.back().first.z, 23.02f, 1e-5f); // last segment centred at z=24, size 2, shell inset 0.02: 24 - 2/2 + 0.02
}
TEST(BeltModels, TubeShellInsetOffFrameBarPlanes) {
    struct Case { std::vector<CInt3> points; std::vector<int> axes; };
    const std::vector<Case> cases = {
        { { { 0, 0, 0 }, { 8, 0, 0 } }, { 0 } },                       // straight run
        { { { 0, 0, 0 }, { 8, 0, 0 }, { 8, 8, 0 } }, { 0, 1 } },       // corner into a lift
        { { { 0, 0, 0 }, { 8, 0, 0 }, { 16, 0, 0 } }, { 0, 0 } },      // collinear joint
        { { { 0, 0, 0 }, { 8, 0, 0 }, { 8, 0, 8 } }, { 0, 2 } },       // L
    };
    for (const Case& c : cases) {
        ConduitRun run; run.kind = ConduitKind::Tube; run.size = 2; run.points = c.points;
        TubeTranslucent pending;
        DrawTubeRun(run, MatrixIdentity(), { 0, 0, 0 }, { 0, 0, 0 }, pending);
        const std::vector<TubeBox> boxes = TubeBoxes(run);
        const std::vector<TubeFrameBox> frames = TubeFrameBoxes(run);
        ASSERT_EQ(pending.boxes.size(), boxes.size());
        auto coord = [](const Vector3& v, int k) { return k == 0 ? v.x : k == 1 ? v.y : v.z; };
        auto endInset = [&](size_t bi, size_t idx, int axis) { // run end or turning joint
            if (idx == 0 || idx + 1 == c.points.size()) return true;
            const size_t ni = idx == bi ? bi - 1 : bi + 1;
            int naxis = -1, ndiffs = 0;
            for (int k = 0; k < 3; ++k) if (Get(c.points[ni], k) != Get(c.points[ni + 1], k)) { naxis = k; ++ndiffs; }
            return ndiffs != 1 || naxis != axis;
        };
        for (size_t bi = 0; bi < boxes.size(); ++bi) {
            const int axis = c.axes[bi];
            const Vector3 blo{ (float)boxes[bi].lo.x, (float)boxes[bi].lo.y, (float)boxes[bi].lo.z };
            const Vector3 bhi{ (float)boxes[bi].hi.x, (float)boxes[bi].hi.y, (float)boxes[bi].hi.z };
            const auto& [slo, shi] = pending.boxes[bi];
            const bool loIsA = Get(c.points[bi], axis) < Get(c.points[bi + 1], axis);
            const size_t loIdx = loIsA ? bi : bi + 1, hiIdx = loIsA ? bi + 1 : bi;
            const bool insetLo = endInset(bi, loIdx, axis), insetHi = endInset(bi, hiIdx, axis);
            EXPECT_NEAR(coord(slo, axis), coord(blo, axis) + (insetLo ? 0.02f : 0.0f), 1e-5f) << "axis lo inset iff run-end/turning";
            EXPECT_NEAR(coord(shi, axis), coord(bhi, axis) - (insetHi ? 0.02f : 0.0f), 1e-5f) << "axis hi inset iff run-end/turning";
            for (int k = 0; k < 3; ++k) if (k != axis) {
                EXPECT_NEAR(coord(slo, k), coord(blo, k) + 0.02f, 1e-5f) << "cross lo inset";
                EXPECT_NEAR(coord(shi, k), coord(bhi, k) - 0.02f, 1e-5f) << "cross hi inset";
            }
            for (int k = 0; k < 3; ++k) for (int side = 0; side < 2; ++side) { // all 6 shell faces
                const float plane = side == 0 ? coord(slo, k) : coord(shi, k);
                const bool collinearFlush = k == axis && ((side == 0 && !insetLo) || (side == 1 && !insetHi));
                if (collinearFlush) continue; // deliberately flush at a collinear joint
                for (const TubeFrameBox& f : frames) {
                    bool overlaps = true; // frame interval overlaps the shell box in the other two axes
                    for (int o = 0; o < 3; ++o) if (o != k)
                        overlaps &= std::min(coord(shi, o), coord(f.hi, o)) - std::max(coord(slo, o), coord(f.lo, o)) > 1e-6f;
                    if (overlaps)
                        EXPECT_GT(std::fabs(plane - coord(side == 0 ? f.lo : f.hi, k)), 1e-4f)
                            << "shell face in frame plane";
                }
            }
        }
    }
}
TEST(BeltModels, OneTranslucentSubmitPerPlot) {
    ConduitRun run;
    run.kind = ConduitKind::Tube;
    run.size = 2;
    run.points = { { 0, 0, 0 }, { 8, 0, 0 }, { 8, 0, 8 }, { 16, 0, 8 } }; // 3 segments
    const int before = Translucent_Pending();
    TubeTranslucent pending;
    DrawTubeRun(run, MatrixIdentity(), { 0, 0, 0 }, { 0, 0, 0 }, pending);
    run.points = { { 0, 0, 16 }, { 8, 0, 16 }, { 8, 0, 24 }, { 16, 0, 24 } }; // second run
    DrawTubeRun(run, MatrixIdentity(), { 0, 0, 0 }, { 0, 0, 0 }, pending);
    FlushTubeTranslucent(MatrixIdentity(), { 0, 0, 0 }, std::move(pending));
    EXPECT_EQ(Translucent_Pending(), before + 1);
    TubeTranslucent pending2;
    DrawTubeRun(run, MatrixIdentity(), { 0, 0, 0 }, { 0, 0, 0 }, pending2);
    FlushTubeTranslucent(MatrixIdentity(), { 0, 0, 0 }, std::move(pending2));
    EXPECT_EQ(Translucent_Pending(), before + 2);
}
TEST(BeltModels, TubeFacePassMask) {
    const Vector3 lo{ 0, 0, 0 }, hi{ 2, 2, 2 }; // slots; planes at 0 and 2*kSlot
    // Derive each face's plane from kFaces and the corner list (FlushTubeTranslucent's tables): the
    // coordinate all four vertices share. A camera just outside that plane must be in the front pass,
    // just inside in the first pass. This catches a face tied to the wrong axis or hi/lo side.
    static constexpr int kFaces[6][4] = { { 0, 1, 2, 3 }, { 4, 7, 6, 5 }, { 0, 4, 5, 1 },
                                           { 1, 5, 6, 2 }, { 2, 6, 7, 3 }, { 3, 7, 4, 0 } };
    const Vector3 v[8] = { { lo.x * kSlot, lo.y * kSlot, lo.z * kSlot }, { hi.x * kSlot, lo.y * kSlot, lo.z * kSlot },
                           { hi.x * kSlot, hi.y * kSlot, lo.z * kSlot }, { lo.x * kSlot, hi.y * kSlot, lo.z * kSlot },
                           { lo.x * kSlot, lo.y * kSlot, hi.z * kSlot }, { hi.x * kSlot, lo.y * kSlot, hi.z * kSlot },
                           { hi.x * kSlot, hi.y * kSlot, hi.z * kSlot }, { lo.x * kSlot, hi.y * kSlot, hi.z * kSlot } };
    auto coord = [](const Vector3& p, int axis) { return axis == 0 ? p.x : axis == 1 ? p.y : p.z; };
    for (int f = 0; f < 6; ++f) {
        int axis = -1;
        float shared = 0.0f;
        for (int a = 0; a < 3 && axis < 0; ++a) {
            if (coord(v[kFaces[f][0]], a) == coord(v[kFaces[f][1]], a) &&
                coord(v[kFaces[f][1]], a) == coord(v[kFaces[f][2]], a) &&
                coord(v[kFaces[f][2]], a) == coord(v[kFaces[f][3]], a)) {
                axis = a; shared = coord(v[kFaces[f][0]], a);
            }
        }
        EXPECT_GE(axis, 0) << "face " << f << " shares no coordinate";
        if (axis < 0) continue;
        const bool isHi = shared == coord(hi, axis) * kSlot;
        const float plane = shared;
        auto camAt = [&](float c) {
            Vector3 cam{ kSlot, kSlot, kSlot };
            if (axis == 0) cam.x = c; else if (axis == 1) cam.y = c; else cam.z = c;
            return cam;
        };
        EXPECT_TRUE(TubeFaceInPass(f, lo, hi, camAt(plane + (isHi ? kSlot : -kSlot)), true)) << "face " << f;
        EXPECT_FALSE(TubeFaceInPass(f, lo, hi, camAt(plane + (isHi ? kSlot : -kSlot)), false)) << "face " << f;
        EXPECT_FALSE(TubeFaceInPass(f, lo, hi, camAt(plane + (isHi ? -kSlot : kSlot)), true)) << "face " << f;
        EXPECT_TRUE(TubeFaceInPass(f, lo, hi, camAt(plane + (isHi ? -kSlot : kSlot)), false)) << "face " << f;
    }
}

TEST(BeltModels, FrameItemColourCachesPerType) {
    std::unordered_map<std::string, Color> frameCache;
    gItemColourCalls = 0;
    const Color first = CachedItemColour(frameCache, "iron");
    EXPECT_EQ(CachedItemColour(frameCache, "iron"), first);
    EXPECT_EQ(CachedItemColour(frameCache, "iron"), first);
    EXPECT_EQ(gItemColourCalls, 1) << "three uses of one type: one ItemColour call";
    CachedItemColour(frameCache, "copper");
    EXPECT_EQ(gItemColourCalls, 2) << "a second type: one more call";
    EXPECT_EQ(CachedItemColour(frameCache, "copper"), CachedItemColour(frameCache, "copper"));
    EXPECT_EQ(gItemColourCalls, 2) << "repeat use of the second type: no call";
}
#endif
