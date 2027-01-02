// v2 roof builder (#3244 E9): roof parts (role Roof) on each volume.
// Deterministic: integer maths only, no rand().
#include "structplan.h"
#include "voxel.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <set>
#include <string>
#include <vector>

namespace {
using Key = std::array<int, 4>;
using Seen = std::set<Key>;

uint8_t RoofMaterial(const BuildingStyle& st, bool wall) {
    return (uint8_t)std::max(0, BuildMaterialForItem(wall ? st.palette.wall.c_str() : st.palette.roof.c_str()));
}

uint8_t SlopeOrientFacing(int dx, int dz) {
    for (int o = 0; o < 24; ++o) {
        const int* m = Orientation(o);
        if (m[2] == dx && m[5] == 0 && m[8] == dz && m[1] == 0 && m[4] == 1 && m[7] == 0) return (uint8_t)o;
    }
    return 0;
}

// The origin that puts part t (orientation o) with its footprint's min corner at boxMin.
Int3 PlaceInBox(PartType t, uint8_t o, Int3 boxMin) {
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(Part{ t, { 0, 0, 0 }, o, 0 }, fp);
    int minX = fp[0].first.x, minY = fp[0].first.y, minZ = fp[0].first.z;
    for (const auto& c : fp) {
        minX = std::min(minX, c.first.x);
        minY = std::min(minY, c.first.y);
        minZ = std::min(minZ, c.first.z);
    }
    return { boxMin.x - minX, boxMin.y - minY, boxMin.z - minZ };
}

bool AddPart(SpBuilt& out, Seen& seen, PartType t, Int3 origin, uint8_t o, uint8_t mat) {
    if (!seen.insert(Key{ (int)t, origin.x, origin.y, origin.z }).second) return false;
    out.parts.push_back(Part{ t, origin, o, mat });
    out.roles.push_back(SpRole::Roof);
    return true;
}

// A volume seen in roof axes: a runs along the ridge (the longer side), c across it (the span, rising from the eaves).
struct RoofAxes {
    bool alongX = true; // a = world x, c = world z; else a = world z, c = world x
    int a0 = 0, aLen = 0, c0 = 0, s = 0; // cells: a in [a0, a0+aLen), c in [c0, c0+u*s); s = span in bu
    explicit RoofAxes(const SpRect& V, int u) {
        alongX = V.w >= V.h;
        a0 = u * (alongX ? V.x : V.y);
        aLen = u * (alongX ? V.w : V.h);
        c0 = u * (alongX ? V.y : V.x);
        s = alongX ? V.h : V.w;
    }
    Int3 World(int a, int y, int c) const { return alongX ? Int3{ a, y, c } : Int3{ c, y, a }; }
};

// A Slope2 whose 2x2x2 box starts at boxMin (world cells), facing (dx, dz) in the world (its low side).
void AddSlopeFacing(SpBuilt& out, Seen& seen, Int3 boxMin, int dx, int dz, uint8_t mat, int u) {
    const uint8_t o = SlopeOrientFacing(dx, dz);
    if (u == 1) {
        AddPart(out, seen, PartType::Slope, PlaceInBox(PartType::Slope, o, boxMin), o, mat);
        return;
    }
    const Int3 origin = PlaceInBox(PartType::Slope2, o, boxMin);
    if (AddPart(out, seen, PartType::Slope2, origin, o, mat)) return;
    // A turned Slope2's origin lies in the next box, so it can meet the origin of a neighbouring volume's Slope2: the
    // same wedge then goes in as single cells (Cube for the whole cells, Slope for the cut ones: the same planes).
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(Part{ PartType::Slope2, origin, o, mat }, fp);
    for (const auto& cell : fp) {
        if (!cell.second.full && AddPart(out, seen, PartType::Slope, PlaceInBox(PartType::Slope, o, cell.first), o, mat)) continue;
        AddPart(out, seen, PartType::Cube, cell.first, 0, mat);
    }
}

// A Slope2 whose 2x2x2 box starts at (a, y, c) in roof axes, facing dc (-1 or +1) across the span (its low side).
void AddSlope(SpBuilt& out, Seen& seen, const RoofAxes& R, int a, int y, int c, int dc, uint8_t mat, int u) {
    AddSlopeFacing(out, seen, R.World(a, y, c), R.alongX ? 0 : dc, R.alongX ? dc : 0, mat, u);
}

// A SlopeLow (2 x 2 x 4 cells) whose box starts at (a, y, c) in roof axes, low side facing dc (-1 or +1) across the
// span. A duplicate origin is simply skipped.
void AddSlopeLow(SpBuilt& out, Seen& seen, const RoofAxes& R, int a, int y, int c, int dc, uint8_t mat, int u) {
    const int dx = R.alongX ? 0 : dc, dz = R.alongX ? dc : 0;
    const uint8_t o = SlopeOrientFacing(dx, dz);
    const PartType t = (u == 1) ? PartType::Slope : PartType::SlopeLow;
    AddPart(out, seen, t, PlaceInBox(t, o, R.World(a, y, c)), o, mat);
}

// Does the style's low pitch fit this volume's span? At least st.roofLow bu (0 = never) and 4 or more (a span of 4q + k gets a k-column flat deck).
bool RoofIsLow(const BuildingStyle& st, const SpRect& V) {
    const int s = std::min(V.w, V.h);
    return st.roofLow > 0 && s >= std::max(4, st.roofLow);
}

// Low-pitch gable: rows of SlopeLow (run 4 cells) rise from both eaves over the full length; the gable ends close the
// free cells under the slopes with wall-material Blocks, as the gable does.
void GableLow(SpBuilt& out, Seen& seen, const SpRect& V, int b, uint8_t roofM, uint8_t wallM, int trimM, int u) {
    const RoofAxes R(V, u);
    const int q = R.s / 4;
    const int cFar = R.c0 + u * R.s;
    for (int a = R.a0; a < R.a0 + R.aLen; a += u) {
        for (int r = 0; r < q; ++r) {
            AddSlopeLow(out, seen, R, a, b + u * r, R.c0 + 2 * u * r, -1, roofM, u);
            AddSlopeLow(out, seen, R, a, b + u * r, cFar - 2 * u * r - 2 * u, 1, roofM, u);
        }
        // A span of 4q + k bu keeps a flat ridge deck of k Slab2 columns between the two slope stacks (manual edit, #3244: more low roofs).
        for (int c = R.c0 + 2 * u * q; c < cFar - 2 * u * q; c += u) AddPart(out, seen, (u == 1) ? PartType::Slab : PartType::Slab2, R.World(a, b + u * q, c), 0, roofM);
    }
    for (int a : { R.a0, R.a0 + R.aLen - u }) {
        for (int j = 0; j < R.s; ++j) {
            const int n = std::min(j / 2, (R.s - 1 - j) / 2);
            for (int k = 0; k < n; ++k) {
                const bool frame = trimM >= 0 && (k == n - 1 || j == (R.s - 1) / 2 || j == R.s / 2); // (#3244 P4, manual edit: same oak frame as Gable)
                AddPart(out, seen, (u == 1) ? PartType::Cube : PartType::Block, R.World(a, b + u * k, R.c0 + u * j), 0, frame ? (uint8_t)trimM : wallM);
            }
        }
        if (R.aLen == u) break; // one column: both ends are the same
    }
}

// A Slope2 facing (dx, dz) whose 2x2x2 box starts at world cell (x, y, z): the hip rings place slopes this way.
void AddSlopeXZ(SpBuilt& out, Seen& seen, int x, int y, int z, int dx, int dz, uint8_t mat, int u) {
    AddSlopeFacing(out, seen, Int3{ x, y, z }, dx, dz, mat, u);
}

// Flat roof: a Slab2 over every column at y = b, plus a parapet ring -- one Block (wall material) over every perimeter
// column at y = b + 1. AddPart skips a column a neighbouring volume already holds.
void Flat(SpBuilt& out, Seen& seen, const SpRect& V, int b, uint8_t roofM, uint8_t wallM, int u, bool crenel = false) {
    for (int i = 0; i < V.w; ++i)
        for (int j = 0; j < V.h; ++j) {
            const Int3 at{ u * V.x + u * i, b, u * V.y + u * j };
            AddPart(out, seen, (u == 1) ? PartType::Slab : PartType::Slab2, at, 0, roofM);
            const bool perimeter = (i == 0 || i == V.w - 1 || j == 0 || j == V.h - 1);
            if (perimeter && (!crenel || (i + j) % 2 == 0)) AddPart(out, seen, (u == 1) ? PartType::Cube : PartType::Block, Int3{ at.x, b + 1, at.z }, 0, wallM);
        }
}

// Sawtooth roof: teeth along the ridge axis a. Across the span c in steps of 2 bu (2 * u cells): a Slope2 at (a, b, c)
// facing dc = -1, then a Block of glass at (a, b, c + u) -- the vertical glass face, no Pane2. An odd span's leftover
// 1-bu strip at the end of the span gets a Slab2 at y = b.
void Sawtooth(SpBuilt& out, Seen& seen, const SpRect& V, int b, uint8_t roofM, uint8_t glassM, int u) {
    const RoofAxes R(V, u);
    const int cEnd = R.c0 + u * R.s;
    for (int a = R.a0; a < R.a0 + R.aLen; a += u) {
        for (int c = R.c0; c + 2 * u <= cEnd; c += 2 * u) {
            AddSlope(out, seen, R, a, b, c, -1, roofM, u);
            AddPart(out, seen, (u == 1) ? PartType::Cube : PartType::Block, R.World(a, b, c + u), 0, glassM);
        }
        if (R.s % 2 == 1) AddPart(out, seen, (u == 1) ? PartType::Slab : PartType::Slab2, R.World(a, b, cEnd - u), 0, roofM);
    }
}

// Slope rows rise from both eaves to the ridge over the full length; an odd span gets a Slab2 ridge row. Each gable
// end (the first and last 2-cell column along a) is a Block triangle under the slopes, in the wall material.
// maxRows caps the slope rows (1 << 20 = uncapped): past them a flat Slab2 deck takes over, as the shed does.
// trimM (-1 = no frame) swaps the gable-infill material of the oak frame: the top Block of each column next to the
// slope and the middle column(s) as a king post.
void Gable(SpBuilt& out, Seen& seen, const SpRect& V, int b, uint8_t roofM, uint8_t wallM, int maxRows, int trimM, int u) {
    const RoofAxes R(V, u);
    const int rows = std::min(R.s / 2, maxRows);
    const int cFar = R.c0 + u * R.s;
    for (int a = R.a0; a < R.a0 + R.aLen; a += u) {
        for (int r = 0; r < rows; ++r) {
            AddSlope(out, seen, R, a, b + u * r, R.c0 + u * r, -1, roofM, u);
            AddSlope(out, seen, R, a, b + u * r, cFar - u * r - u, 1, roofM, u);
        }
        if (rows == R.s / 2 && R.s % 2 == 1) AddPart(out, seen, (u == 1) ? PartType::Slab : PartType::Slab2, R.World(a, b + u * rows, R.c0 + u * rows), 0, roofM);
        if (rows < R.s / 2)
            for (int c = R.c0 + u * rows; c < cFar - u * rows; c += u) AddPart(out, seen, (u == 1) ? PartType::Slab : PartType::Slab2, R.World(a, b + u * rows - 1, c), 0, roofM);
    }
    // Under the slope at bu row r (from the near eave) the cells y in [b, b + u * r) are free: r Blocks; the middle row of
    // an odd span has rows Blocks under its ridge slab. Under the deck the slope tops out at b + u * rows - u, so
    // rows - 1 Blocks reach up to it.
    for (int a : { R.a0, R.a0 + R.aLen - u }) {
        for (int r = 0; r < R.s; ++r) {
            int n = std::min(r, R.s - 1 - r);
            if (rows < R.s / 2) n = std::min(n, rows - 1);
            for (int k = 0; k < n; ++k) {
                const bool frame = trimM >= 0 && (k == n - 1 || r == (R.s - 1) / 2 || r == R.s / 2);
                AddPart(out, seen, (u == 1) ? PartType::Cube : PartType::Block, R.World(a, b + u * k, R.c0 + u * r), 0, frame ? (uint8_t)trimM : wallM);
            }
        }
        if (R.aLen == u) break; // one column: both ends are the same
    }
}

// One slope plane rising from the c0 eave, at most 12 cells; past that a Slab2 deck at the top. Both ends and the high
// side are closed with wall-material Blocks, as the gable ends are: without them you see into the building under the roof.
void Shed(SpBuilt& out, Seen& seen, const SpRect& V, int b, uint8_t roofM, uint8_t wallM, int u) {
    const RoofAxes R(V, u);
    const int rows = std::min(R.s, 6);
    for (int a = R.a0; a < R.a0 + R.aLen; a += u) {
        for (int r = 0; r < rows; ++r) AddSlope(out, seen, R, a, b + u * r, R.c0 + u * r, -1, roofM, u);
        for (int r = rows; r < R.s; ++r) AddPart(out, seen, (u == 1) ? PartType::Slab : PartType::Slab2, R.World(a, b + u * rows - 1, R.c0 + u * r), 0, roofM);
    }
    // Under the slope at row r (from the c0 eave) the cells y in [b, b + u * r) are free: r Blocks. Under the deck the slope
    // tops out at b + u * rows - u, so rows - 1 Blocks reach up to it.
    const PartType wallT = (u == 1) ? PartType::Cube : PartType::Block; // 1-cell cubes at u = 1
    for (int a : { R.a0, R.a0 + R.aLen - u }) {
        for (int r = 0; r < rows; ++r)
            for (int k = 0; k < r; ++k) AddPart(out, seen, wallT, R.World(a, b + u * k, R.c0 + u * r), 0, wallM);
        for (int r = rows; r < R.s; ++r)
            for (int k = 0; k < rows - 1; ++k) AddPart(out, seen, wallT, R.World(a, b + u * k, R.c0 + u * r), 0, wallM);
        if (R.aLen == u) break; // one column: both ends are the same
    }
    // The high side (the last span column): the top slope's cut cell leaves the cells y in [b, b + 2*(rows - 1)) open, so
    // the whole length gets a wall there. With a deck the deck's far edge column takes the same wall.
    for (int a = R.a0; a < R.a0 + R.aLen; a += u)
        for (int k = 0; k < rows - 1; ++k) AddPart(out, seen, wallT, R.World(a, b + u * k, R.c0 + u * (rows - 1)), 0, wallM);
    if (R.s > rows)
        for (int a = R.a0; a < R.a0 + R.aLen; a += u)
            for (int k = 0; k < rows - 1; ++k) AddPart(out, seen, wallT, R.World(a, b + u * k, R.c0 + u * (R.s - 1)), 0, wallM);
}

// Hip (and cone): stepped rings. Ring k covers the 2x2 columns i in [k, V.w-1-k], j in [k, V.h-1-k] at y = b + u * k;
// every perimeter column gets a Slope2 facing outward. A corner column takes the facing of the row that runs along
// the longer side (that row runs the full width; the other row skips the corners). A ring 1 column wide in one
// dimension is a ridge row of Slab2. Rings climb while both dimensions stay >= 1 column. Each ring k >= 1 gets a
// hidden tie Block at (i0, b + u * k - u, j0) to connect it face-to-face to ring k-1 (the slope parts touch only along edges).
void Hip(SpBuilt& out, Seen& seen, const SpRect& V, int b, uint8_t roofM, int u) {
    for (int k = 0; V.w - 2 * k >= 1 && V.h - 2 * k >= 1; ++k) {
        const int i0 = k, i1 = V.w - 1 - k, j0 = k, j1 = V.h - 1 - k;
        const int y = b + u * k;
        const auto xOf = [&](int i) { return u * V.x + u * i; };
        const auto zOf = [&](int j) { return u * V.y + u * j; };
        if (k >= 1) AddPart(out, seen, (u == 1) ? PartType::Cube : PartType::Block, Int3{ xOf(i0), b + u * k - u, zOf(j0) }, 0, roofM); // ties ring k to ring k-1 face to face (hidden under the slope)
        if (i1 == i0 || j1 == j0) { // Ridge row: one column wide.
            for (int i = i0; i <= i1; ++i)
                for (int j = j0; j <= j1; ++j) AddPart(out, seen, (u == 1) ? PartType::Slab : PartType::Slab2, Int3{ xOf(i), y, zOf(j) }, 0, roofM);
            continue;
        }
        const bool nsLong = (i1 - i0) >= (j1 - j0); // Corners go with the longer side's row.
        for (int i = (nsLong ? i0 : i0 + 1); i <= (nsLong ? i1 : i1 - 1); ++i) {
            AddSlopeXZ(out, seen, xOf(i), y, zOf(j0), 0, -1, roofM, u);
            AddSlopeXZ(out, seen, xOf(i), y, zOf(j1), 0, 1, roofM, u);
        }
        for (int j = (nsLong ? j0 + 1 : j0); j <= (nsLong ? j1 - 1 : j1); ++j) {
            AddSlopeXZ(out, seen, xOf(i0), y, zOf(j), -1, 0, roofM, u);
            AddSlopeXZ(out, seen, xOf(i1), y, zOf(j), 1, 0, roofM, u);
        }
    }
}

// 1 + the highest footprint cell of the Wall-role parts inside V's cells; -1 if there are none.
int WallTopBase(const SpBuilt& out, const SpRect& V, int u) {
    int top = -1;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (size_t i = 0; i < out.parts.size() && i < out.roles.size(); ++i) {
        if (out.roles[i] != SpRole::Wall) continue;
        fp.clear();
        Plot::Footprint(out.parts[i], fp);
        for (const auto& c : fp)
            if (c.first.x >= u * V.x && c.first.x < u * (V.x + V.w) && c.first.z >= u * V.y && c.first.z < u * (V.y + V.h))
                top = std::max(top, c.first.y);
    }
    return top < 0 ? -1 : top + 1;
}

// One planned roof piece: kind, footprint in bu, and dy cells above the volume's roof base.
struct RoofPiece { std::string kind; SpRect r; int dy = 0; }; // dy: cells above the volume's roof base

// Does the style's roof list hold kind?
[[maybe_unused]] bool StyleHasRoof(const BuildingStyle& st, const std::string& kind) {
    for (const auto& rw : st.roofs) if (rw.first == kind) return true;
    return false;
}

// The widest span in bu one roof of kind covers: st.roofSpan when the style lists the kind, else the default.
[[maybe_unused]] int RoofSpanCap(const BuildingStyle& st, const std::string& kind) {
    for (const auto& rs : st.roofSpan) if (rs.first == kind) return (int)rs.second;
    if (kind == "gable") return 8;
    if (kind == "hip") return 10;
    if (kind == "cone") return 6;
    if (kind == "shed") return 3;
    if (kind == "dome") return 10;
    if (kind == "pyramid") return 12;
    return 1000;
}

// The roof pieces one volume gets: aliases and the style's caps and ridges pick the kinds, splitting a too-wide
// gable or hip into strips of the long side. Pure: no output, integer maths only.
[[maybe_unused]] std::vector<RoofPiece> RoofPlan(std::string kind, const SpRect& V, const BuildingStyle& st, const std::string& volKind) {
    const int s = std::min(V.w, V.h);
    // Aliases: the style's vocabulary maps onto the builder's kinds.
    if (kind == "dome") kind = "cone";
    else if (kind == "pyramid") kind = "hip";
    else if (kind == "barrel") kind = "gable_deck";
    else if (kind == "none") kind = "flat";
    if (kind != "gable" && kind != "shed" && kind != "hip" && kind != "cone" && kind != "flat" && kind != "sawtooth" && kind != "gable_deck" && kind != "flat_crenel") kind = "gable";
    // A tower wears a cone (or a flat when the style has neither).
    if (volKind == "tower") {
        kind = StyleHasRoof(st, "cone") || StyleHasRoof(st, "dome") ? "cone" : "flat_crenel";
        return { { kind, V, 0 } };
    }
    if (s < 2) return { { "flat", V, 0 } };
    if (kind == "flat" || kind == "sawtooth" || kind == "flat_crenel") return { { kind, V, 0 } };
    if (kind == "gable_deck") return { { kind, V, 0 } }; // no cap, no split: the deck handles any span
    if (kind == "cone") {
        if (s > RoofSpanCap(st, "cone")) kind = "hip";
        else return { { "cone", V, 0 } };
    }
    if (kind == "shed" && s > RoofSpanCap(st, "shed")) {
        if (StyleHasRoof(st, "sawtooth")) return { { "sawtooth", V, 0 } };
        if (StyleHasRoof(st, "gable")) kind = "gable";
        else return { { "flat", V, 0 } };
    }
    if (kind == "gable" || kind == "hip") {
        const int cap = RoofSpanCap(st, kind);
        if (s <= cap) return { { kind, V, 0 } };
        const int n = (s + cap - 1) / cap; // strips needed at the cap
        if (n <= st.roofRidges) {
            // Split the short side into n strips, each the full long side: the first s % n strips take one cell more.
            const int alongX = V.w <= V.h; // the short side is w: strips run along x when w <= h
            const int base = s / n, extra = s % n;
            std::vector<RoofPiece> pieces;
            int at = 0;
            for (int i = 0; i < n; ++i) {
                const int w = base + (i < extra ? 1 : 0);
                pieces.push_back({ kind, alongX ? SpRect{ V.x + at, V.y, w, V.h } : SpRect{ V.x, V.y + at, V.w, w }, 0 });
                at += w;
            }
            return pieces;
        }
    }
    // Too wide to split: the style's wide roof.
    if (st.roofWide == "sawtooth") return { { "sawtooth", V, 0 } };
    if (st.roofWide == "dome_on_flat") {
        const int q = std::min(RoofSpanCap(st, "dome"), s - 2);
        if (q >= 2) return { { "flat", V, 0 }, { "cone", SpRect{ V.x + (V.w - q) / 2, V.y + (V.h - q) / 2, q, q }, 1 } };
        return { { "flat", V, 0 } };
    }
    return { { "flat", V, 0 } };
}
} // namespace

 // (#3727) Wall dormer: replace the two lowest near-slope rows in a seeded 2-bu bay with a front wall (one glass
 // window), cheeks and a mini-gable. Only for regular gables with overhang, span 4 bu (a wider one would leave the attic
 // open behind the mini-gable) and length >= 4 bu, and only where the bay faces no other part of the building.
void Dormer(SpBuilt& out, Seen& seen, const SpMass& m, const SpRect& V, int b, uint8_t roofM, uint8_t wallM, uint8_t glassM, const BuildingStyle& st, unsigned seed, int u) {
    if (st.overhang < 1.f) {
        return;
    }
    const RoofAxes R(V, u);
    const int nBu = R.aLen / u;
    if (R.s != 4 || nBu < 4) {
        return;
    }
    const int aStart = R.a0 + u * (1 + (int)(seed % (unsigned)(nBu - 3)));
    // The two bu columns just outside the bay, in plan: a volume there would stand in front of the window.
    const int outBu = R.c0 / u - 1;
    const SpRect front = R.alongX ? SpRect{ aStart / u, outBu, 2, 1 } : SpRect{ outBu, aStart / u, 1, 2 };
    for (size_t v = 0; v < m.volumes.size(); ++v) {
        const SpRect& o = m.volumes[v];
        if (m.kinds[v] == "porch" || m.kinds[v] == "gantry") {
            continue; // no roof of their own
        }
        if (front.x < o.x + o.w && o.x < front.x + front.w && front.y < o.y + o.h && o.y < front.y + front.h) {
            return;
        }
    }
    // Drop the main-slope parts whose footprint touches the dormer zone (bay x [aStart, aStart+2u), c [c0, c0+2u), y [b, b+2u)).
    std::vector<Part> keepP;
    std::vector<SpRole> keepR;
    for (size_t i = 0; i < out.parts.size(); ++i) {
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(out.parts[i], fp);
        bool hit = false;
        for (const auto& c : fp) {
            const int ca = R.alongX ? c.first.x : c.first.z; // ridge-axis cell (world x or z)
            const int cc = R.alongX ? c.first.z : c.first.x; // span-axis cell (the other world axis)
            if (ca >= aStart && ca < aStart + 2 * u && cc >= R.c0 && cc < R.c0 + 2 * u && c.first.y >= b && c.first.y < b + 2 * u) {
                hit = true;
                break;
            }
        }
        if (!hit) {
            keepP.push_back(out.parts[i]);
            keepR.push_back(out.roles[i]);
        }
    }
    out.parts = keepP;
    out.roles = keepR;
    seen.clear();
    for (const Part& part : out.parts) {
        seen.insert({ (int)part.type, part.origin.x, part.origin.y, part.origin.z });
    }
    const PartType wallT = (u == 1) ? PartType::Cube : PartType::Block;
    // Front wall and cheeks are one bu tall (y in [b, b+u)): the mini-gable slopes sit at y = b + u above them.
    for (int a = aStart; a < aStart + 2 * u; a += u) {
        AddPart(out, seen, wallT, R.World(a, b, R.c0), 0, (a == aStart) ? glassM : wallM);
    }
    for (int a : { aStart, aStart + 2 * u - u }) {
        AddPart(out, seen, wallT, R.World(a, b, R.c0 + u), 0, wallM);
    }
    for (int a = aStart; a < aStart + 2 * u; a += u) {
        AddSlope(out, seen, R, a, b + u, R.c0, -1, roofM, u);
        AddSlope(out, seen, R, a, b + u, R.c0 + u, 1, roofM, u);
    }
}

void StructPlan_BuildRoofV2(const StructPlan& p, const SpMass& m, const BuildingStyle& st, unsigned seed, SpBuilt& out) {
    (void)seed;
    const int u = SpUnit(p);
    const uint8_t roofM = RoofMaterial(st, false);
    const uint8_t wallM = RoofMaterial(st, true);
    const uint8_t glassM = (uint8_t)std::max(0, BuildMaterialForItem(st.palette.glass.c_str()));
    const int trimM = st.framePosts > 0 ? std::max(0, BuildMaterialForItem(st.palette.trim.c_str())) : -1; // (#3244 P4) gable-end oak frame
    // Roof bases from the walls, before any roof part is added.
    std::vector<int> base(m.volumes.size(), 0);
    for (size_t v = 0; v < m.volumes.size(); ++v) {
        const int wb = WallTopBase(out, m.volumes[v], u);
        base[v] = wb >= 0 ? wb : m.storeys[v] * st.storeyCells;
    }
    Seen seen;
    for (const Part& part : out.parts) seen.insert({ (int)part.type, part.origin.x, part.origin.y, part.origin.z });
    for (size_t v = 0; v < m.volumes.size(); ++v) {
        if (m.kinds[v] == "porch" || m.kinds[v] == "gantry") continue; // a gantry is an open runway module with no roof
        const SpRect V = m.volumes[v];
        // (#3244 R2) The span caps per roof kind (style data) decide the pieces: split ridges, sawtooth, flat or a dome on flat.
        for (const RoofPiece& pc : RoofPlan(p.roofV2, V, st, m.kinds[v])) {
            const int b = base[v] + pc.dy;
            if (pc.kind == "shed") Shed(out, seen, pc.r, b, roofM, wallM, u);
            else if (pc.kind == "flat") Flat(out, seen, pc.r, b, roofM, wallM, u);
            else if (pc.kind == "sawtooth") Sawtooth(out, seen, pc.r, b, roofM, glassM, u);
            else if (pc.kind == "hip" || pc.kind == "cone") Hip(out, seen, pc.r, b, roofM, u);
            else if (pc.kind == "gable_deck") Gable(out, seen, pc.r, b, roofM, wallM, 1, trimM, u);
            else if (pc.kind == "flat_crenel") Flat(out, seen, pc.r, b, roofM, wallM, u, true);
            else if (u != 1 && RoofIsLow(st, pc.r)) GableLow(out, seen, pc.r, b, roofM, wallM, trimM, u); // SlopeLow has no 1-cell form; at u = 1 a low roof falls through to the regular Gable
            else { // gable (+ #3727 dormer)
                Gable(out, seen, pc.r, b, roofM, wallM, 1 << 20, trimM, u);
                Dormer(out, seen, m, pc.r, b, roofM, wallM, glassM, st, seed, u);
            }
        }
    }
}

// (#3244 D1) Eaves (role Roof) hanging outside the pitched roofs, at y = b - 1 (the cell under the roof base), on the
// free cells beside the footprint. (#3731) st.overhang is the depth in cells: a 1-cell Slope against the wall, then a flat
// Slab lip per further cell (the flare row), upside-down one cell lower so its top is flush with the slope's outer edge.
// Nothing when st.overhang < 1.
void StructPlan_EavesV2(const StructPlan& p, const SpMass& m, const BuildingStyle& st, SpBuilt& out) {
    if (st.overhang < 1.f) return;
    const int u = SpUnit(p);
    const uint8_t roofM = RoofMaterial(st, false);
    // Roof bases from the walls, before any eave part is added (as BuildRoofV2 does).
    std::vector<int> base(m.volumes.size(), 0);
    for (size_t v = 0; v < m.volumes.size(); ++v) {
        if (m.kinds[v] == "porch" || m.kinds[v] == "gantry") continue; // a gantry is an open runway module with no roof
        const int wb = WallTopBase(out, m.volumes[v], u);
        base[v] = wb >= 0 ? wb : m.storeys[v] * st.storeyCells;
    }
    // Occupancy: every cell of every existing part, so an eave never lands on a built cell.
    std::set<std::array<int, 3>> occupied;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (const Part& part : out.parts) {
        fp.clear();
        Plot::Footprint(part, fp);
        for (const auto& c : fp) occupied.insert({ c.first.x, c.first.y, c.first.z });
    }
    // One eave strip from world (x, y, z) outward along (dx, dz): it stops at the first cell inside a volume rect or taken,
    // so no lip is left floating.
    const int depth = (int)st.overhang;
    const uint8_t lipO = SpOrientXY(Int3{ 1, 0, 0 }, Int3{ 0, -1, 0 }); // upside-down: the upper half of its cell
    auto addEave = [&](int x, int y, int z, int dx, int dz) {
        for (int d = 0; d < depth; ++d, x += dx, z += dz) {
            for (const SpRect& V : m.volumes)
                if (x >= u * V.x && x < u * (V.x + V.w) && z >= u * V.y && z < u * (V.y + V.h)) return;
            const PartType t = d == 0 ? PartType::Slope : PartType::Slab;
            const uint8_t o = d == 0 ? SlopeOrientFacing(dx, dz) : lipO;
            const int cy = d == 0 ? y : y - 1;
            if (o == 255 || !occupied.insert({ x, cy, z }).second) return;
            out.parts.push_back(Part{ t, PlaceInBox(t, o, Int3{ x, cy, z }), o, roofM });
            out.roles.push_back(SpRole::Roof);
        }
    };
    for (size_t v = 0; v < m.volumes.size(); ++v) {
        if (m.kinds[v] == "porch" || m.kinds[v] == "gantry") continue; // a gantry is an open runway module with no roof
        const SpRect V = m.volumes[v];
        for (const RoofPiece& pc : RoofPlan(p.roofV2, V, st, m.kinds[v])) {
            const int b = base[v] + pc.dy;
            const RoofAxes R(pc.r, u);
            if (pc.kind == "gable" || pc.kind == "gable_deck") {
                if (pc.kind == "gable" && RoofIsLow(st, pc.r)) continue;
                // The two eave rows: the near cell before the span and the far cell past it, facing across it.
                for (int a = R.a0; a < R.a0 + R.aLen; ++a) {
                    const Int3 near = R.World(a, b - 1, R.c0 - 1);
                    const Int3 far = R.World(a, b - 1, R.c0 + u * R.s);
                    addEave(near.x, near.y, near.z, R.alongX ? 0 : -1, R.alongX ? -1 : 0);
                    addEave(far.x, far.y, far.z, R.alongX ? 0 : 1, R.alongX ? 1 : 0);
                }
            } else if (pc.kind == "shed") {
                // Only the near eave: the far side rises to the ridge.
                for (int a = R.a0; a < R.a0 + R.aLen; ++a) {
                    const Int3 at = R.World(a, b - 1, R.c0 - 1);
                    addEave(at.x, b - 1, at.z, R.alongX ? 0 : -1, R.alongX ? -1 : 0);
                }
            } else if (pc.kind == "hip") {
                // The four sides, corner cells left out.
                for (int i = u * pc.r.x; i < u * (pc.r.x + pc.r.w); ++i) {
                    addEave(i, b - 1, u * pc.r.y - 1, 0, -1);
                    addEave(i, b - 1, u * (pc.r.y + pc.r.h), 0, 1);
                }
                for (int j = u * pc.r.y; j < u * (pc.r.y + pc.r.h); ++j) {
                    addEave(u * pc.r.x - 1, b - 1, j, -1, 0);
                    addEave(u * (pc.r.x + pc.r.w), b - 1, j, 1, 0);
                }
            }
            // cone, flat, flat_crenel, sawtooth: no eaves.
        }
    }
}

// (#3244 P6) Verges: each slope row of a pitched gable carried one cell past both gable ends (a = a0 - 1, a0 + aLen),
// as the eaves carry the roof past the long walls: per row and side, the end cell column of a Slope2 box just past the
// end, full cells as Cube and cut cells as Slope (the same planes). Low gables, decks and hips get none. A cell inside
// any volume rect (a neighbouring wing) or already taken is skipped. Nothing when st.overhang < 1.
void StructPlan_VergesV2(const StructPlan& p, const SpMass& m, const BuildingStyle& st, SpBuilt& out) {
    if (st.overhang < 1.f) return;
    const int u = SpUnit(p);
    const uint8_t roofM = RoofMaterial(st, false);
    // Roof bases from the walls, before any verge part is added (as BuildRoofV2 does).
    std::vector<int> base(m.volumes.size(), 0);
    for (size_t v = 0; v < m.volumes.size(); ++v) {
        if (m.kinds[v] == "porch" || m.kinds[v] == "gantry") continue; // a gantry is an open runway module with no roof
        const int wb = WallTopBase(out, m.volumes[v], u);
        base[v] = wb >= 0 ? wb : m.storeys[v] * st.storeyCells;
    }
    // Occupancy: every cell of every existing part, so a verge never lands on a built cell.
    std::set<std::array<int, 3>> occupied;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (const Part& part : out.parts) {
        fp.clear();
        Plot::Footprint(part, fp);
        for (const auto& c : fp) occupied.insert({ c.first.x, c.first.y, c.first.z });
    }
    for (size_t v = 0; v < m.volumes.size(); ++v) {
        if (m.kinds[v] == "porch" || m.kinds[v] == "gantry") continue; // a gantry is an open runway module with no roof
        const SpRect V = m.volumes[v];
        for (const RoofPiece& pc : RoofPlan(p.roofV2, V, st, m.kinds[v])) {
            if (pc.kind != "gable" || RoofIsLow(st, pc.r)) continue; // a low gable, a deck or a hip gets no verge
            const int b = base[v] + pc.dy;
            const RoofAxes R(pc.r, u);
            const int rows = R.s / 2;
            const int cFar = R.c0 + u * R.s;
            for (int end = 0; end < 2; ++end) {
                // The box one cell past the end (full cells only) and the cell column kept from it.
                const int aBox = end == 0 ? R.a0 - u : R.a0 + R.aLen;
                const int aKeep = end == 0 ? R.a0 - 1 : R.a0 + R.aLen;
                for (int r = 0; r < rows; ++r) {
                    for (int side = 0; side < 2; ++side) {
                        const int c = side == 0 ? R.c0 + u * r : cFar - u * r - u;
                        const int dc = side == 0 ? -1 : 1;
                        const uint8_t o = SlopeOrientFacing(R.alongX ? 0 : dc, R.alongX ? dc : 0);
                        const Int3 box = PlaceInBox(PartType::Slope2, o, R.World(aBox, b + u * r, c));
                        fp.clear();
                        Plot::Footprint(Part{ PartType::Slope2, box, o, roofM }, fp);
                        for (const auto& cell : fp) {
                            if ((R.alongX ? cell.first.x : cell.first.z) != aKeep) continue; // (the a coordinate)
                            // Inside a volume rect (a neighbouring wing) or already built: no verge cell there (world x, z).
                            const int x = cell.first.x, z = cell.first.z;
                            bool inside = false;
                            for (const SpRect& W : m.volumes)
                                if (x >= u * W.x && x < u * (W.x + W.w) && z >= u * W.y && z < u * (W.y + W.h)) inside = true;
                            if (inside) continue;
                            if (!occupied.insert({ cell.first.x, cell.first.y, cell.first.z }).second) continue;
                            if (cell.second.full) {
                                out.parts.push_back(Part{ PartType::Cube, cell.first, 0, roofM });
                            } else {
                                out.parts.push_back(Part{ PartType::Slope, PlaceInBox(PartType::Slope, o, cell.first), o, roofM });
                            }
                            out.roles.push_back(SpRole::Roof);
                        }
                    }
                }
            }
        }
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
void CheckRoof(const SpBuilt& out, int b, int W, int H) {
    ASSERT_EQ(out.roles.size(), out.parts.size());
    std::set<std::pair<int, int>> covered;
    for (size_t i = 0; i < out.parts.size(); ++i) {
        if (out.roles[i] != SpRole::Roof) continue;
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(out.parts[i], fp);
        for (const auto& c : fp) {
            EXPECT_GE(c.first.y, b);
            EXPECT_GE(c.first.x, 0);
            EXPECT_LT(c.first.x, W);
            EXPECT_GE(c.first.z, 0);
            EXPECT_LT(c.first.z, H);
            covered.insert({ c.first.x, c.first.z });
        }
        EXPECT_LE(out.parts[i].origin.y - b, 12);
    }
    for (int x = 0; x < W; ++x)
        for (int z = 0; z < H; ++z) EXPECT_EQ(covered.count({ x, z }), 1u);
    std::vector<std::array<int, 5>> keys;
    for (const Part& part : out.parts) keys.push_back({ (int)part.type, part.origin.x, part.origin.y, part.origin.z, part.orient });
    std::sort(keys.begin(), keys.end());
    for (size_t i = 1; i < keys.size(); ++i) EXPECT_TRUE(keys[i - 1] != keys[i]);
}

// No two roof parts hold the same cell (the gable-end Blocks stay under the slopes).
void CheckNoSharedCells(const SpBuilt& out) {
    std::set<std::array<int, 3>> cells;
    for (size_t i = 0; i < out.parts.size(); ++i) {
        if (out.roles[i] != SpRole::Roof) continue;
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(out.parts[i], fp);
        for (const auto& c : fp) EXPECT_TRUE(cells.insert({ c.first.x, c.first.y, c.first.z }).second) << c.first.x << "," << c.first.y << "," << c.first.z;
    }
}

// Every part is reachable from the parts standing on the base (a cell at y == b) by face-adjacency (6 neighbours),
// so the six-face support flood in the validator sees no floating parts.
void ExpectConnected(const SpBuilt& out, int b) {
    // Collect every part's cells.
    std::vector<std::vector<Int3>> partCells(out.parts.size());
    for (size_t i = 0; i < out.parts.size(); ++i) {
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(out.parts[i], fp);
        for (const auto& c : fp) partCells[i].push_back(c.first);
    }
    // Seed: parts with a cell at y == b.
    std::set<size_t> reached;
    std::vector<size_t> queue;
    for (size_t i = 0; i < out.parts.size(); ++i) {
        for (const Int3& cell : partCells[i]) {
            if (cell.y == b) {
                reached.insert(i);
                queue.push_back(i);
                break;
            }
        }
    }
    // Spread: a part is reached when one of its cells is face-adjacent to a cell of a reached part.
    const int dx6[] = { 1, -1, 0, 0, 0, 0 };
    const int dy6[] = { 0, 0, 1, -1, 0, 0 };
    const int dz6[] = { 0, 0, 0, 0, 1, -1 };
    while (!queue.empty()) {
        size_t current = queue.back();
        queue.pop_back();
        for (const Int3& cell : partCells[current]) {
            for (size_t next = 0; next < out.parts.size(); ++next) {
                if (reached.count(next)) continue;
                for (const Int3& otherCell : partCells[next]) {
                    bool adjacent = false;
                    for (int d = 0; d < 6; ++d) {
                        if (otherCell.x == cell.x + dx6[d] && otherCell.y == cell.y + dy6[d] && otherCell.z == cell.z + dz6[d]) {
                            adjacent = true;
                            break;
                        }
                    }
                    if (adjacent) {
                        reached.insert(next);
                        queue.push_back(next);
                        break;
                    }
                }
            }
        }
    }
    EXPECT_EQ(reached.size(), out.parts.size());
    for (size_t i = 0; i < out.parts.size(); ++i) {
        if (!reached.count(i)) {
            EXPECT_TRUE(false) << "Part " << i << " type " << (int)out.parts[i].type << " at (" << out.parts[i].origin.x << ","
                               << out.parts[i].origin.y << "," << out.parts[i].origin.z << ") is floating";
        }
    }
}

const BuildingStyle* CottageStyle() {
    const StructKind* k = StructKind_Get("cottage");
    if (k == nullptr) return nullptr;
    for (const std::string& culture : k->cultures)
        if (const BuildingStyle* st = StructStyle_Get(culture)) return st;
    return nullptr;
}
} // namespace

TEST(StructRoof, SlopeOrientFacing) {
    for (std::array<int, 2> d : { std::array<int, 2>{1, 0}, std::array<int, 2>{-1, 0}, std::array<int, 2>{0, 1}, std::array<int, 2>{0, -1} }) {
        const int dx = d[0], dz = d[1];
        const int o = SlopeOrientFacing(dx, dz);
        ASSERT_GE(o, 0);
        ASSERT_LT(o, 24);
        const int* m = Orientation(o);
        ASSERT_EQ(m[1], 0);
        ASSERT_EQ(m[4], 1);
        ASSERT_EQ(m[7], 0);
        ASSERT_EQ(m[2], dx);
        ASSERT_EQ(m[5], 0);
        ASSERT_EQ(m[8], dz);
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(Part{ PartType::Slope2, { 0, 0, 0 }, (uint8_t)o, 0 }, fp);
        ASSERT_EQ(fp.size(), 6);
        int full = 0, SFx = 0, SFz = 0, SAx = 0, SAz = 0;
        for (const auto& c : fp) {
            SAx += c.first.x;
            SAz += c.first.z;
            if (c.second.full) {
                ++full;
                SFx += c.first.x;
                SFz += c.first.z;
            }
        }
        ASSERT_EQ(full, 2);
        ASSERT_LT(dx * (3 * SFx - SAx) + dz * (3 * SFz - SAz), 0);
    }
}

TEST(StructRoof, GableCoversTop) {
    const StructKind* k = StructKind_Get("cottage");
    ASSERT_TRUE(k != nullptr);
    const BuildingStyle* st = nullptr;
    for (const std::string& culture : k->cultures) {
        st = StructStyle_Get(culture);
        if (st != nullptr) break;
    }
    ASSERT_TRUE(st != nullptr);
    StructPlan p;
    p.building = "cottage";
    p.culture = st->culture;
    p.storeys = 1;
    p.roofV2 = "gable";
    SpMass m;
    m.volumes.push_back(SpRect{ 0, 0, 8, 6 });
    m.w = 8;
    m.h = 6;
    m.storeys.push_back(1);
    m.kinds = { "main" };
    SpBuilt out;
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    CheckRoof(out, st->storeyCells, 16, 12);
}

// (#3563) grid=2 today: the pitched roofs take u = SpUnit(p) and must build exactly what they built before.
TEST(StructRoof, GridTwoPitchedUnchanged) {
    const StructKind* k = StructKind_Get("cottage");
    ASSERT_TRUE(k != nullptr);
    const BuildingStyle* st = nullptr;
    for (const std::string& culture : k->cultures) {
        st = StructStyle_Get(culture);
        if (st != nullptr) break;
    }
    ASSERT_TRUE(st != nullptr);
    StructPlan p;
    p.building = "cottage";
    p.culture = st->culture;
    p.roofV2 = "gable";
    p.storeys = 1;
    SpMass m;
    m.volumes.push_back(SpRect{ 0, 0, 8, 6 });
    m.w = 8;
    m.h = 6;
    m.storeys.push_back(1);
    m.kinds = { "main" };
    SpBuilt out;
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    ASSERT_GT(out.parts.size(), 0u);
    std::vector<SpRole> roofRoles(out.roles.begin(), out.roles.end());
    size_t slopeLow = 0;
    for (size_t i = 0; i < out.parts.size(); ++i)
        if (roofRoles[i] == SpRole::Roof && out.parts[i].type == PartType::SlopeLow) ++slopeLow;
    // The first culture's roof_low 5 makes the 6 bu span a low gable: SlopeLow rows, no Slope2.
    EXPECT_GT(slopeLow, 0u);
    CheckRoof(out, st->storeyCells, 16, 12);
    SpBuilt again;
    StructPlan_BuildRoofV2(p, m, *st, 0, again);
    ASSERT_EQ(again.parts.size(), out.parts.size());
    ASSERT_EQ(again.roles.size(), out.roles.size());
    for (size_t i = 0; i < out.parts.size(); ++i) {
        EXPECT_EQ((int)again.parts[i].type, (int)out.parts[i].type);
        EXPECT_EQ((int)again.roles[i], (int)out.roles[i]);
        EXPECT_EQ(again.parts[i].origin.x, out.parts[i].origin.x);
        EXPECT_EQ(again.parts[i].origin.y, out.parts[i].origin.y);
        EXPECT_EQ(again.parts[i].origin.z, out.parts[i].origin.z);
        EXPECT_EQ((int)again.parts[i].orient, (int)out.parts[i].orient);
        EXPECT_EQ((int)again.parts[i].material, (int)out.parts[i].material);
    }
}

TEST(StructRoof, WallDormerOnLongGable) {
    const BuildingStyle* st = StructStyle_Get("medieval");
    ASSERT_TRUE(st != nullptr);
    StructPlan p; p.building = "cottage"; p.culture = st->culture; p.storeys = 1; p.roofV2 = "gable";
    SpMass m; m.volumes.push_back(SpRect{ 0, 0, 10, 4 }); m.w = 10; m.h = 4; m.storeys.push_back(1); m.kinds = { "main" };
    SpBuilt out; StructPlan_BuildRoofV2(p, m, *st, 7, out);
    const int b = st->storeyCells;
    const int glass = BuildMaterialForItem(st->palette.glass.c_str());
    int windows = 0;
    for (const Part& part : out.parts) if (part.type == PartType::Block && (int)part.material == glass && part.origin.y == b) ++windows;
    EXPECT_GE(windows, 1);
    CheckNoSharedCells(out);
    CheckRoof(out, b, SpUnit(p) * 10, SpUnit(p) * 4);
    SpBuilt again; StructPlan_BuildRoofV2(p, m, *st, 7, again);
    ASSERT_EQ(again.parts.size(), out.parts.size());
    for (size_t i = 0; i < out.parts.size(); ++i) {
        EXPECT_EQ((int)again.parts[i].type, (int)out.parts[i].type);
        EXPECT_EQ(again.parts[i].origin.x, out.parts[i].origin.x);
        EXPECT_EQ(again.parts[i].origin.y, out.parts[i].origin.y);
        EXPECT_EQ(again.parts[i].origin.z, out.parts[i].origin.z);
        EXPECT_EQ((int)again.parts[i].orient, (int)out.parts[i].orient);
        EXPECT_EQ((int)again.parts[i].material, (int)out.parts[i].material);
    }
    // A wing on the main volume's near side: no dormer facing into it, the wing's own free side keeps one.
    SpMass two = m; two.volumes = { SpRect{ 0, 4, 10, 4 }, SpRect{ 0, 0, 10, 4 } }; two.h = 8; two.storeys = { 1, 1 }; two.kinds = { "main", "wing" };
    SpBuilt pair; StructPlan_BuildRoofV2(p, two, *st, 7, pair);
    int inner = 0, outer = 0;
    for (const Part& part : pair.parts) {
        if (part.type != PartType::Block || (int)part.material != glass) continue;
        if (part.origin.z == 0) ++outer; else ++inner;
    }
    EXPECT_EQ(inner, 0);
    EXPECT_GE(outer, 1);
    p.roofV2 = "flat"; SpBuilt flatOut; StructPlan_BuildRoofV2(p, m, *st, 7, flatOut);
    for (const Part& part : flatOut.parts) EXPECT_FALSE(part.type == PartType::Block && (int)part.material == glass);
}

// (#3244 P4) The half-timbered gable ends: with frame posts the infill frame (top Blocks + king post) takes the trim
// material, the rest stays wall; without them (steampunk) every gable Block keeps one material.
TEST(StructRoof, GableInfillFramed) {
    const BuildingStyle* st = StructStyle_Get("medieval");
    ASSERT_TRUE(st != nullptr);
    ASSERT_GT(st->framePosts, 0);
    StructPlan p;
    p.building = "cottage";
    p.culture = st->culture;
    p.storeys = 1;
    p.roofV2 = "gable";
    SpMass m;
    m.volumes.push_back(SpRect{ 0, 0, 8, 8 });
    m.w = 8;
    m.h = 8;
    m.storeys.push_back(1);
    m.kinds = { "main" };
    SpBuilt out;
    BuildingStyle steep = *st; // (manual edit) a steep gable: the low pitch's two-Block ends are all frame
    steep.roofLow = 0;
    StructPlan_BuildRoofV2(p, m, steep, 0, out);
    const int trim = BuildMaterialForItem(st->palette.trim.c_str());
    std::vector<uint8_t> mats;
    for (size_t i = 0; i < out.parts.size(); ++i)
        if (out.roles[i] == SpRole::Roof && out.parts[i].type == PartType::Block) mats.push_back(out.parts[i].material);
    EXPECT_FALSE(mats.empty());
    EXPECT_TRUE(std::find(mats.begin(), mats.end(), (uint8_t)trim) != mats.end());
    EXPECT_TRUE(std::any_of(mats.begin(), mats.end(), [trim](uint8_t x) { return x != (uint8_t)trim; }));

    st = StructStyle_Get("steampunk");
    ASSERT_TRUE(st != nullptr);
    ASSERT_EQ(st->framePosts, 0);
    p.culture = st->culture;
    out = SpBuilt();
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    mats.clear();
    for (size_t i = 0; i < out.parts.size(); ++i)
        if (out.roles[i] == SpRole::Roof && out.parts[i].type == PartType::Block) mats.push_back(out.parts[i].material);
    EXPECT_FALSE(mats.empty());
    for (uint8_t x : mats) EXPECT_EQ(x, mats.front());
}

// (#3244 R4) The low pitch: a span of at least roofLow bu, a multiple of 4, gets SlopeLow gables instead of Slope2.
TEST(StructRoof, GableLowCovers) {
    const BuildingStyle* st = StructStyle_Get("steampunk");
    ASSERT_TRUE(st != nullptr);
    StructPlan p;
    p.building = "cottage";
    p.culture = st->culture;
    p.storeys = 1;
    p.roofV2 = "gable";
    SpMass m;
    m.volumes.push_back(SpRect{ 0, 0, 12, 4 });
    m.w = 12;
    m.h = 4;
    m.storeys.push_back(1);
    m.kinds = { "main" };
    SpBuilt out;
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    CheckRoof(out, st->storeyCells, SpUnit(p) * 12, SpUnit(p) * 4);
    CheckNoSharedCells(out);
    size_t low = 0, slope2 = 0;
    for (const Part& part : out.parts) {
        if (part.type == PartType::SlopeLow) ++low;
        else if (part.type == PartType::Slope2) ++slope2;
    }
    EXPECT_EQ(low, 24);
    EXPECT_EQ(slope2, 0);

    st = StructStyle_Get("medieval");
    ASSERT_TRUE(st != nullptr);
    p.culture = st->culture;
    m.volumes.clear();
    m.volumes.push_back(SpRect{ 0, 0, 8, 8 });
    m.w = 8;
    m.h = 8;
    out = SpBuilt();
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    CheckRoof(out, st->storeyCells, SpUnit(p) * 8, SpUnit(p) * 8);
    CheckNoSharedCells(out);
    low = slope2 = 0;
    for (const Part& part : out.parts) {
        if (part.type == PartType::SlopeLow) ++low;
        else if (part.type == PartType::Slope2) ++slope2;
    }
    EXPECT_EQ(low, 32);
    EXPECT_EQ(slope2, 0);

    m.volumes.clear();
    m.volumes.push_back(SpRect{ 0, 0, 8, 6 }); // span 6 = 4 + 2: one wedge row a side plus a flat ridge deck
    m.w = 8;
    m.h = 6;
    out = SpBuilt();
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    CheckRoof(out, st->storeyCells, SpUnit(p) * 8, SpUnit(p) * 6);
    CheckNoSharedCells(out);
    low = 0;
    for (const Part& part : out.parts) if (part.type == PartType::SlopeLow) ++low;
    EXPECT_EQ(low, 16);

    m.volumes.clear();
    m.volumes.push_back(SpRect{ 0, 0, 8, 5 }); // span 5 = 4 + 1: one deck column
    m.w = 8;
    m.h = 5;
    out = SpBuilt();
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    CheckRoof(out, st->storeyCells, SpUnit(p) * 8, SpUnit(p) * 5);
    CheckNoSharedCells(out);
    low = 0;
    for (const Part& part : out.parts) if (part.type == PartType::SlopeLow) ++low;
    EXPECT_EQ(low, 16);

    m.volumes.clear();
    m.volumes.push_back(SpRect{ 0, 0, 8, 4 }); // under medieval's roof_low 5: the regular gable
    m.w = 8;
    m.h = 4;
    out = SpBuilt();
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    CheckRoof(out, st->storeyCells, SpUnit(p) * 8, SpUnit(p) * 4);
    CheckNoSharedCells(out);
    low = slope2 = 0;
    for (const Part& part : out.parts) {
        if (part.type == PartType::SlopeLow) ++low;
        else if (part.type == PartType::Slope2) ++slope2;
    }
    EXPECT_EQ(low, 0);
    EXPECT_GT(slope2, 0u);
}

TEST(StructRoof, ShedCoversTop) {
    const StructKind* k = StructKind_Get("cottage");
    ASSERT_TRUE(k != nullptr);
    const BuildingStyle* st = nullptr;
    for (const std::string& culture : k->cultures) {
        st = StructStyle_Get(culture);
        if (st != nullptr) break;
    }
    ASSERT_TRUE(st != nullptr);
    StructPlan p;
    p.building = "cottage";
    p.culture = st->culture;
    p.storeys = 1;
    p.roofV2 = "shed";
    SpMass m;
    m.volumes.push_back(SpRect{ 0, 0, 8, 6 });
    m.w = 8;
    m.h = 6;
    m.storeys.push_back(1);
    m.kinds = { "main" };
    SpBuilt out;
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    CheckRoof(out, st->storeyCells, 16, 12);
}

// The shed closes the gap under its high side: every cell column of the far 2-cell span column, up to the top slope, is
// held by a Roof-role part (the end walls and the high-side wall), so nothing shows into the building from outside.
TEST(StructRoof, ShedClosedUnderHighSide) {
    const StructKind* k = StructKind_Get("cottage");
    ASSERT_TRUE(k != nullptr);
    const BuildingStyle* st = nullptr;
    for (const std::string& culture : k->cultures) {
        st = StructStyle_Get(culture);
        if (st != nullptr) break;
    }
    ASSERT_TRUE(st != nullptr);
    StructPlan p;
    p.building = "cottage";
    p.culture = st->culture;
    p.storeys = 1;
    p.roofV2 = "shed";
    SpMass m;
    m.volumes.push_back(SpRect{ 0, 0, 8, 2 }); // (#3244 R2) span 2: within every culture's shed cap; a wider shed becomes sawtooth or gable
    m.w = 8;
    m.h = 2;
    m.storeys.push_back(1);
    m.kinds = { "main" };
    SpBuilt out;
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    CheckRoof(out, st->storeyCells, 16, 4);
    CheckNoSharedCells(out);
    // Roof axes as the builder sees them: a along the longer side, c across it.
    const SpRect& V = m.volumes[0];
    const bool alongX = V.w >= V.h;
    const int a0 = 2 * (alongX ? V.x : V.y);
    const int aLen = 2 * (alongX ? V.w : V.h);
    const int c0 = 2 * (alongX ? V.y : V.x);
    const int s = alongX ? V.h : V.w;
    const int b = st->storeyCells;
    std::set<std::array<int, 3>> held;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (size_t i = 0; i < out.parts.size(); ++i) {
        if (out.roles[i] != SpRole::Roof) continue;
        fp.clear();
        Plot::Footprint(out.parts[i], fp);
        for (const auto& c : fp) held.insert({ c.first.x, c.first.y, c.first.z });
    }
    for (int a = a0; a < a0 + aLen; a += 2)
        for (int c = c0 + 2 * (s - 1); c < c0 + 2 * s; ++c)
            for (int y = b; y < b + 2 * (s - 1); ++y) EXPECT_EQ(held.count({ a, y, c }), 1u) << a << "," << y << "," << c;
}

// Flat covers the top with Slab2 plus a parapet ring of Blocks one cell up; sawtooth tiles the span with Slope2 teeth
// and glass Blocks. Both cover every column with no shared cell; flat's parapet has one Block per perimeter column.
TEST(StructRoof, FlatAndSawtoothCover) {
    const BuildingStyle* st = CottageStyle();
    ASSERT_TRUE(st != nullptr);
    for (const char* kind : { "flat", "sawtooth" }) {
        StructPlan p;
        p.building = "cottage";
        p.culture = st->culture;
        p.storeys = 1;
        p.roofV2 = kind;
        SpMass m;
        m.volumes.push_back(SpRect{ 0, 0, 8, 6 });
        m.w = 8;
        m.h = 6;
        m.storeys.push_back(1);
        m.kinds = { "main" };
        SpBuilt out;
        StructPlan_BuildRoofV2(p, m, *st, 0, out);
        SCOPED_TRACE(std::string(kind));
        CheckRoof(out, st->storeyCells, 16, 12);
        CheckNoSharedCells(out);
        if (std::string(kind) == "flat") {
            int blocks = 0;
            for (size_t i = 0; i < out.parts.size(); ++i)
                if (out.roles[i] == SpRole::Roof && out.parts[i].type == PartType::Block) ++blocks;
            EXPECT_GE(blocks, 2 * (8 + 6) - 4); // the parapet ring: 24 perimeter columns of the 8x6 bu volume
        }
    }
}

// Hip: stepped rings of outward-facing Slope2 cover every column of an 8x6 bu volume, each ring 2 cells above the
// last; no two roof parts share a cell.
TEST(StructRoof, HipCoversTop) {
    const BuildingStyle* st = CottageStyle();
    ASSERT_TRUE(st != nullptr);
    StructPlan p;
    p.building = "cottage";
    p.culture = st->culture;
    p.storeys = 1;
    p.roofV2 = "hip";
    SpMass m;
    m.volumes.push_back(SpRect{ 0, 0, 8, 6 });
    m.w = 8;
    m.h = 6;
    m.storeys.push_back(1);
    m.kinds = { "main" };
    SpBuilt out;
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    CheckRoof(out, st->storeyCells, 16, 12);
    CheckNoSharedCells(out);
}

// Hip rings are connected: every part is reachable from ring 0 by face-adjacency (6 neighbours), so the six-face support
// flood in the validator sees no floating parts.
TEST(StructRoof, HipRingsConnected) {
    const BuildingStyle* st = CottageStyle();
    ASSERT_TRUE(st != nullptr);
    StructPlan p;
    p.building = "cottage";
    p.culture = st->culture;
    p.storeys = 1;
    p.roofV2 = "hip";
    SpMass m;
    m.volumes.push_back(SpRect{ 0, 0, 8, 6 });
    m.w = 8;
    m.h = 6;
    m.storeys.push_back(1);
    m.kinds = { "main" };
    SpBuilt out;
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    const int b = st->storeyCells;
    ExpectConnected(out, b);
    // Also check a second volume: a square (cone-like rings up to a ridge).
    SpMass m2;
    m2.volumes.push_back(SpRect{ 0, 0, 6, 6 });
    m2.w = 6;
    m2.h = 6;
    m2.storeys.push_back(1);
    m2.kinds = { "main" };
    SpBuilt out2;
    StructPlan_BuildRoofV2(p, m2, *st, 0, out2);
    ExpectConnected(out2, b);
}

// Span rule: a gable over a volume wider and deeper than 12 bu becomes flat, so no roof part starts more than 2
// cells above the base (flat's parapet ring sits at b + 1).
TEST(StructRoof, SpanRuleCapsHeight) {
    const BuildingStyle* st = CottageStyle();
    ASSERT_TRUE(st != nullptr);
    StructPlan p;
    p.building = "cottage";
    p.culture = st->culture;
    p.storeys = 1;
    p.roofV2 = "gable";
    SpMass m;
    m.volumes.push_back(SpRect{ 0, 0, 16, 14 });
    m.w = 16;
    m.h = 14;
    m.storeys.push_back(1);
    m.kinds = { "main" };
    SpBuilt out;
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    for (size_t i = 0; i < out.parts.size(); ++i)
        if (out.roles[i] == SpRole::Roof) { EXPECT_LE(out.parts[i].origin.y, st->storeyCells + 6); } // (#3244 R2) two 7 bu strips: 3 slope rows, not flat
}

// Deeper than wide (the ridge runs along z), odd spans (a Slab2 ridge row): every kind still covers the top, and no
// two roof parts share a cell.
TEST(StructRoof, OddSpanAlongZ) {
    const BuildingStyle* st = CottageStyle();
    ASSERT_TRUE(st != nullptr);
    for (const char* kind : { "gable", "shed", "hip", "flat", "sawtooth", "cone" })
        for (std::array<int, 2> wh : { std::array<int, 2>{ 5, 9 }, std::array<int, 2>{ 7, 4 }, std::array<int, 2>{ 2, 3 }, std::array<int, 2>{ 3, 3 } }) {
            StructPlan p;
            p.building = "cottage";
            p.culture = st->culture;
            p.storeys = 1;
            p.roofV2 = kind;
            SpMass m;
            m.volumes.push_back(SpRect{ 0, 0, wh[0], wh[1] });
            m.w = wh[0];
            m.h = wh[1];
            m.storeys.push_back(1);
            m.kinds = { "main" };
            SpBuilt out;
            StructPlan_BuildRoofV2(p, m, *st, 0, out);
            SCOPED_TRACE(std::string(kind) + " " + std::to_string(wh[0]) + "x" + std::to_string(wh[1]));
            CheckRoof(out, st->storeyCells, SpUnit(p) * wh[0], SpUnit(p) * wh[1]);
            CheckNoSharedCells(out);
        }
}

// Two volumes side by side (an L or a wing): a turned Slope2's origin lies in the next box, so the two roofs can meet at
// one origin; both tops stay covered, with no type+origin twice and no shared cell.
TEST(StructRoof, AdjacentVolumes) {
    const BuildingStyle* st = CottageStyle();
    ASSERT_TRUE(st != nullptr);
    const std::array<SpRect, 2> pairs[] = {
        { SpRect{ 0, 0, 4, 4 }, SpRect{ 4, 0, 4, 6 } }, { SpRect{ 0, 0, 6, 4 }, SpRect{ 0, 4, 4, 5 } },
        { SpRect{ 0, 2, 4, 4 }, SpRect{ 4, 0, 3, 8 } }, { SpRect{ 0, 0, 5, 3 }, SpRect{ 5, 0, 6, 3 } },
        { SpRect{ 0, 0, 3, 6 }, SpRect{ 3, 1, 6, 4 } }, { SpRect{ 2, 0, 4, 4 }, SpRect{ 0, 4, 8, 4 } },
    };
    for (const char* kind : { "gable", "shed" })
        for (const auto& pr : pairs) {
            StructPlan p;
            p.building = "cottage";
            p.culture = st->culture;
            p.storeys = 1;
            p.roofV2 = kind;
            SpMass m;
            m.volumes.push_back(pr[0]);
            m.volumes.push_back(pr[1]);
            m.w = std::max(pr[0].x + pr[0].w, pr[1].x + pr[1].w);
            m.h = std::max(pr[0].y + pr[0].h, pr[1].y + pr[1].h);
            m.storeys.push_back(1);
            m.storeys.push_back(1);
            m.kinds = { "main", "wing" };
            SpBuilt out;
            StructPlan_BuildRoofV2(p, m, *st, 0, out);
            SCOPED_TRACE(std::string(kind) + " pair at " + std::to_string(pr[1].x) + "," + std::to_string(pr[1].y));
            CheckNoSharedCells(out);
            std::set<std::pair<int, int>> covered;
            std::vector<std::pair<Int3, CellShape>> fp;
            for (const Part& part : out.parts) {
                fp.clear();
                Plot::Footprint(part, fp);
                for (const auto& c : fp) covered.insert({ c.first.x, c.first.z });
            }
            for (const SpRect& V : pr)
                for (int x = 2 * V.x; x < 2 * (V.x + V.w); ++x)
                    for (int z = 2 * V.y; z < 2 * (V.y + V.h); ++z) EXPECT_EQ(covered.count({ x, z }), 1u) << x << "," << z;
            std::set<Key> keys;
            for (const Part& part : out.parts) EXPECT_TRUE(keys.insert(Key{ (int)part.type, part.origin.x, part.origin.y, part.origin.z }).second);
        }
}

// Through the shell: every roof part on a volume sits above that volume's walls, and each volume's top is covered.
TEST(StructRoof, RoofAboveWalls) {
    for (const char* kindName : { "cottage", "hall", "workshop" }) {
        const StructKind* k = StructKind_Get(kindName);
        ASSERT_TRUE(k != nullptr) << kindName;
        for (const std::string& culture : k->cultures) {
            const BuildingStyle* st = StructStyle_Get(culture);
            if (st == nullptr) continue;
            for (int storeys = k->storeysMin; storeys <= k->storeysMax; ++storeys)
                for (unsigned seed = 0; seed < 20; ++seed) {
                    SiteBrief brief;
                    brief.building = kindName; brief.culture = culture; brief.size = "tiny"; brief.storeys = storeys;
                    StructPlan p; std::string err;
                    ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) << err;
                    const int u = SpUnit(p);
                    const SpMass m = StructPlan_Mass(p, seed);
                    const SpLayout L = StructPlan_LayoutV2(p, m, seed);
                    std::vector<SpDoor> doors; std::vector<SpIssue> issues;
                    StructPlan_DoorsV2(p, m, L, doors, issues);
                    SpBuilt out;
                    ASSERT_TRUE(StructPlan_BuildShellV2(p, m, L, doors, out));
                    ASSERT_EQ(out.roles.size(), out.parts.size());
                    for (size_t v = 0; v < m.volumes.size(); ++v) {
                        if (m.kinds[v] == "porch" || m.kinds[v] == "gantry") continue;
                        const SpRect& V = m.volumes[v];
                        auto inV = [&](const Int3& c) { return c.x >= u * V.x && c.x < u * (V.x + V.w) && c.z >= u * V.y && c.z < u * (V.y + V.h); };
                        int wallTop = -1;
                        std::set<std::pair<int, int>> covered;
                        std::vector<std::pair<Int3, CellShape>> fp;
                        for (size_t j = 0; j < out.parts.size(); ++j) {
                            fp.clear();
                            Plot::Footprint(out.parts[j], fp);
                            for (const auto& c : fp) {
                                if (!inV(c.first)) continue;
                                if (out.roles[j] == SpRole::Wall) wallTop = std::max(wallTop, c.first.y);
                            }
                        }
                        for (size_t j = 0; j < out.parts.size(); ++j) {
                            if (out.roles[j] != SpRole::Roof) continue;
                            fp.clear();
                            Plot::Footprint(out.parts[j], fp);
                            for (const auto& c : fp) {
                                if (!inV(c.first)) continue;
                                EXPECT_GT(c.first.y, wallTop) << kindName << " " << culture << " seed " << seed << " vol " << v;
                                covered.insert({ c.first.x, c.first.z });
                            }
                        }
                        EXPECT_EQ((int)covered.size(), u * u * V.w * V.h) << kindName << " " << culture << " seed " << seed << " vol " << v;
                    }
                }
        }
    }
}

// RoofPlan's pieces per style and volume: aliases, caps, ridge splits and the wide roofs.
TEST(StructRoof, RoofPlanPieces) {
    const BuildingStyle* medieval = StructStyle_Get("medieval");
    const BuildingStyle* steampunk = StructStyle_Get("steampunk");
    const BuildingStyle* colony = StructStyle_Get("colony");
    const BuildingStyle* native = StructStyle_Get("native");
    ASSERT_TRUE(medieval != nullptr); ASSERT_TRUE(steampunk != nullptr);
    ASSERT_TRUE(colony != nullptr); ASSERT_TRUE(native != nullptr);

    // Medieval gable on a 16x14 volume: span 14 > cap 8, 2 ridges allowed -> two 16x7 strips along x.
    {
        const std::vector<RoofPiece> p = RoofPlan("gable", SpRect{ 0, 0, 16, 14 }, *medieval, "main");
        ASSERT_EQ(p.size(), 2u);
        EXPECT_EQ(p[0].kind, "gable"); EXPECT_EQ(p[1].kind, "gable");
        EXPECT_EQ(p[0].r.x, 0); EXPECT_EQ(p[0].r.y, 0); EXPECT_EQ(p[0].r.w, 16); EXPECT_EQ(p[0].r.h, 7); EXPECT_EQ(p[0].dy, 0);
        EXPECT_EQ(p[1].r.x, 0); EXPECT_EQ(p[1].r.y, 7); EXPECT_EQ(p[1].r.w, 16); EXPECT_EQ(p[1].r.h, 7); EXPECT_EQ(p[1].dy, 0);
    }
    // Within the cap: one piece.
    {
        const std::vector<RoofPiece> p = RoofPlan("gable", SpRect{ 0, 0, 10, 8 }, *medieval, "main");
        ASSERT_EQ(p.size(), 1u);
        EXPECT_EQ(p[0].kind, "gable");
    }
    // Hip cap 10: span 12 -> 2 hips of 6x12 (strips split the short side w).
    {
        const std::vector<RoofPiece> p = RoofPlan("hip", SpRect{ 0, 0, 20, 12 }, *medieval, "main");
        ASSERT_EQ(p.size(), 2u);
        EXPECT_EQ(p[0].kind, "hip"); EXPECT_EQ(p[0].r.w, 20); EXPECT_EQ(p[0].r.h, 6);
        EXPECT_EQ(p[1].kind, "hip"); EXPECT_EQ(p[1].r.w, 20); EXPECT_EQ(p[1].r.h, 6);
    }
    // Steampunk gable cap 8: span 12 -> 2 pieces 6x12 (strips split the short side w).
    {
        const std::vector<RoofPiece> p = RoofPlan("gable", SpRect{ 0, 0, 18, 12 }, *steampunk, "main");
        ASSERT_EQ(p.size(), 2u);
        EXPECT_EQ(p[0].r.w, 18); EXPECT_EQ(p[0].r.h, 6);
        EXPECT_EQ(p[1].r.w, 18); EXPECT_EQ(p[1].r.h, 6);
    }
    // Span 20 needs 3 ridges, steampunk allows 2 -> its wide roof is sawtooth.
    {
        const std::vector<RoofPiece> p = RoofPlan("gable", SpRect{ 0, 0, 20, 20 }, *steampunk, "main");
        ASSERT_EQ(p.size(), 1u);
        EXPECT_EQ(p[0].kind, "sawtooth");
    }
    // Shed cap 3: span 8 -> the style's sawtooth.
    {
        const std::vector<RoofPiece> p = RoofPlan("shed", SpRect{ 0, 0, 10, 8 }, *steampunk, "main");
        ASSERT_EQ(p.size(), 1u);
        EXPECT_EQ(p[0].kind, "sawtooth");
    }
    // Native dome_on_flat: flat plus a cone of q = min(10, 12) = 10 centred, one cell up.
    {
        const std::vector<RoofPiece> p = RoofPlan("dome", SpRect{ 0, 0, 14, 14 }, *native, "main");
        ASSERT_EQ(p.size(), 2u);
        EXPECT_EQ(p[0].kind, "flat"); EXPECT_EQ(p[0].r.x, 0); EXPECT_EQ(p[0].r.y, 0); EXPECT_EQ(p[0].r.w, 14); EXPECT_EQ(p[0].r.h, 14); EXPECT_EQ(p[0].dy, 0);
        EXPECT_EQ(p[1].kind, "cone"); EXPECT_EQ(p[1].r.x, 2); EXPECT_EQ(p[1].r.y, 2); EXPECT_EQ(p[1].r.w, 10); EXPECT_EQ(p[1].r.h, 10); EXPECT_EQ(p[1].dy, 1);
    }
    // Native none -> flat.
    {
        const std::vector<RoofPiece> p = RoofPlan("none", SpRect{ 0, 0, 8, 8 }, *native, "main");
        ASSERT_EQ(p.size(), 1u);
        EXPECT_EQ(p[0].kind, "flat");
    }
    // Colony barrel -> gable deck.
    {
        const std::vector<RoofPiece> p = RoofPlan("barrel", SpRect{ 0, 0, 12, 8 }, *colony, "main");
        ASSERT_EQ(p.size(), 1u);
        EXPECT_EQ(p[0].kind, "gable_deck");
    }
    // Medieval tower: the style has cone -> one cone on the whole volume.
    {
        const std::vector<RoofPiece> p = RoofPlan("gable", SpRect{ 0, 0, 5, 5 }, *medieval, "tower");
        ASSERT_EQ(p.size(), 1u);
        EXPECT_EQ(p[0].kind, "cone");
    }
    // Native tower: the style holds dome (aliased to cone) -> one cone on the whole volume.
    {
        const std::vector<RoofPiece> p = RoofPlan("gable", SpRect{ 0, 0, 5, 5 }, *native, "tower");
        ASSERT_EQ(p.size(), 1u);
        EXPECT_EQ(p[0].kind, "cone");
    }
    // Colony tower: no cone or dome -> flat with crenellations.
    {
        const std::vector<RoofPiece> p = RoofPlan("gable", SpRect{ 0, 0, 5, 5 }, *colony, "tower");
        ASSERT_EQ(p.size(), 1u);
        EXPECT_EQ(p[0].kind, "flat_crenel");
    }
}

// (#3244 E1) Gable deck (barrel roof) and flat crenellations (tower roof).
TEST(StructRoof, GableDeckAndCrenel) {
    const BuildingStyle* st = StructStyle_Get("colony");
    ASSERT_TRUE(st != nullptr);
    StructPlan p;
    p.building = "cottage";
    p.culture = st->culture;
    p.storeys = 1;
    p.roofV2 = "barrel";
    SpMass m;
    m.volumes.push_back(SpRect{ 0, 0, 12, 8 });
    m.w = 12;
    m.h = 8;
    m.storeys.push_back(1);
    m.kinds = { "main" };
    SpBuilt out;
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    CheckRoof(out, st->storeyCells, SpUnit(p) * 12, SpUnit(p) * 8);
    CheckNoSharedCells(out);
    int roofTop = 0;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (size_t i = 0; i < out.parts.size(); ++i) {
        if (out.roles[i] != SpRole::Roof) continue;
        fp.clear();
        Plot::Footprint(out.parts[i], fp);
        for (const auto& c : fp) roofTop = std::max(roofTop, c.first.y + 1);
    }
    EXPECT_LE(roofTop - st->storeyCells, 2);

    // Colony tower: a crenellated flat roof -- one parapet cube per even perimeter column (Cube at u = 1).
    p.roofV2 = "flat";
    m.volumes.clear();
    m.volumes.push_back(SpRect{ 0, 0, 5, 5 });
    m.w = 5;
    m.h = 5;
    m.kinds = { "tower" };
    out = SpBuilt();
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    int crenels = 0;
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j)
            if ((i == 0 || i == 4 || j == 0 || j == 4) && (i + j) % 2 == 0) ++crenels;
    const PartType parapet = (SpUnit(p) == 1) ? PartType::Cube : PartType::Block; // (u = 1: 1-cell cubes, else 2-cell blocks)
    int blocks = 0;
    for (const Part& part : out.parts) if (part.type == parapet) ++blocks;
    EXPECT_EQ(blocks, crenels);
    CheckRoof(out, st->storeyCells, SpUnit(p) * 5, SpUnit(p) * 5);
}

// (#3244 R2) No v2 building's roof rises more than 7 m (GUESS) above its tallest wall: the span caps keep a wide
// building from carrying a massive sloped roof (a 16 bu gable used to rise 8 m).
TEST(StructRoof, RoofRiseCapped) {
    for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
        const StructKind* k = StructKind_Get(kindName);
        ASSERT_TRUE(k != nullptr) << kindName;
        for (const std::string& culture : k->cultures) {
            if (StructStyle_Get(culture) == nullptr) continue;
            for (const char* size : { "tiny", "small" }) {
                for (unsigned seed = 0; seed < 20; ++seed) {
                    SiteBrief brief;
                    brief.building = kindName;
                    brief.culture = culture;
                    brief.size = size;
                    brief.storeys = k->storeysMin;
                    SpBuilt out;
                    std::vector<SpIssue> iss;
                    if (!StructPlan_BuildV2(brief, seed, out, iss)) continue;
                    int wallTop = 0, roofTop = 0;
                    std::vector<std::pair<Int3, CellShape>> fp;
                    for (size_t i = 0; i < out.parts.size(); ++i) {
                        fp.clear();
                        Plot::Footprint(out.parts[i], fp);
                        for (const auto& c : fp) {
                            if (out.roles[i] == SpRole::Wall) wallTop = std::max(wallTop, c.first.y + 1);
                            if (out.roles[i] == SpRole::Roof) roofTop = std::max(roofTop, c.first.y + 1);
                        }
                    }
                    EXPECT_LE(roofTop - wallTop, 14) << kindName << " " << culture << " " << size << " seed " << seed;
                }
            }
        }
    }
}

// Wide volumes still get connected roofs: every roof kind's rings and strips reach every other part.
TEST(StructRoof, WideRoofsConnected) {
    for (const auto& c : { std::tuple<const char*, const char*, int, int>{ "medieval", "gable", 16, 14 },
                           { "medieval", "hip", 20, 12 },
                           { "native", "dome", 14, 14 },
                           { "colony", "barrel", 12, 8 } }) {
        const BuildingStyle* st = StructStyle_Get(std::get<0>(c));
        ASSERT_TRUE(st != nullptr) << std::get<0>(c);
        SCOPED_TRACE(std::get<0>(c));
        StructPlan p;
        p.building = "cottage";
        p.culture = st->culture;
        p.storeys = 1;
        p.roofV2 = std::get<1>(c);
        SpMass m;
        m.volumes.push_back(SpRect{ 0, 0, std::get<2>(c), std::get<3>(c) });
        m.w = std::get<2>(c);
        m.h = std::get<3>(c);
        m.storeys.push_back(1);
        m.kinds = { "main" };
        SpBuilt out;
        StructPlan_BuildRoofV2(p, m, *st, 0, out);
        ExpectConnected(out, st->storeyCells);
    }
}

// The rise of every roof kind stays within the span caps: the highest Roof cell minus the base is at most the bound
// of the planned pieces (slope kinds rise cap/2 rows plus the eave and ridge rows, the flat kinds stay 4 cells).
TEST(StructRoof, RoofKindsRiseCapped) {
    for (const char* culture : { "medieval", "steampunk", "colony", "native" }) {
        const BuildingStyle* st = StructStyle_Get(culture);
        ASSERT_TRUE(st != nullptr) << culture;
        for (const auto& rw : st->roofs) {
            for (int w = 4; w <= 20; w += 2) {
                for (int h = 4; h <= 20; h += 2) {
                    SCOPED_TRACE(culture);
                    SCOPED_TRACE(rw.first);
                    SCOPED_TRACE(std::to_string(w));
                    SCOPED_TRACE(std::to_string(h));
                    StructPlan p;
                    p.building = "cottage";
                    p.culture = st->culture;
                    p.storeys = 1;
                    p.roofV2 = rw.first;
                    SpMass m;
                    m.volumes.push_back(SpRect{ 0, 0, w, h });
                    m.w = w;
                    m.h = h;
                    m.storeys.push_back(1);
                    m.kinds = { "main" };
                    SpBuilt out;
                    StructPlan_BuildRoofV2(p, m, *st, 0, out);
                    CheckRoof(out, st->storeyCells, SpUnit(p) * w, SpUnit(p) * h);
                    CheckNoSharedCells(out);
                    int roofTop = 0;
                    std::vector<std::pair<Int3, CellShape>> fp;
                    for (size_t i = 0; i < out.parts.size(); ++i) {
                        if (out.roles[i] != SpRole::Roof) continue;
                        fp.clear();
                        Plot::Footprint(out.parts[i], fp);
                        for (const auto& c : fp) roofTop = std::max(roofTop, c.first.y + 1);
                    }
                    int bound = 0;
                    for (const RoofPiece& pc : RoofPlan(rw.first, SpRect{ 0, 0, w, h }, *st, "main")) {
                        int b = 0;
                        if (pc.kind == "gable" || pc.kind == "hip" || pc.kind == "cone" || pc.kind == "shed")
                            b = pc.dy + 2 * (std::max(RoofSpanCap(*st, pc.kind), pc.kind == "cone" ? RoofSpanCap(*st, "dome") : 0) / 2) + 3; // a cone piece may be a dome (its own cap)
                        else
                            b = pc.dy + 4;
                        bound = std::max(bound, b);
                    }
                    EXPECT_LE(roofTop - st->storeyCells, bound);
                }
            }
        }
    }
}

// (#3244 D1) The eaves: one Slope per eave cell outside the footprint, at the cell under the roof base, role Roof.
TEST(StructRoof, EavesOverhang) {
    const BuildingStyle* st = StructStyle_Get("medieval");
    ASSERT_TRUE(st != nullptr);
    StructPlan p;
    p.building = "cottage";
    p.culture = st->culture;
    p.storeys = 1;
    p.roofV2 = "gable";
    SpMass m;
    m.volumes.push_back(SpRect{ 0, 0, 8, 4 });
    m.w = 8;
    m.h = 4;
    m.storeys.push_back(1);
    m.kinds = { "main" };
    SpBuilt out;
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    StructPlan_EavesV2(p, m, *st, out);
    // 2 sides x 16 cells: one Slope eave per cell along the 8 bu of both eaves.
    size_t eaves = 0;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (size_t i = 0; i < out.parts.size(); ++i) {
        if (out.parts[i].type != PartType::Slope || out.parts[i].origin.y != st->storeyCells - 1) continue; // the roof's own cut cells sit higher
        ++eaves;
        EXPECT_EQ(out.roles[i], SpRole::Roof);
        fp.clear();
        Plot::Footprint(out.parts[i], fp);
        ASSERT_EQ(fp.size(), 1);
        EXPECT_EQ(fp[0].first.y, st->storeyCells - 1); // the cell under the roof base
        EXPECT_GE(fp[0].first.x, 0);
        EXPECT_LT(fp[0].first.x, 16);
        EXPECT_TRUE(fp[0].first.z < 0 || fp[0].first.z >= 8) << fp[0].first.x << "," << fp[0].first.z; // outside the volume
    }
    EXPECT_EQ(eaves, 32);

    // (#3731) medieval eaves are 1 m deep: past each Slope, one flat Slab lip two cells out from the wall.
    size_t lips = 0;
    for (size_t i = 0; i < out.parts.size(); ++i) {
        if (out.parts[i].type != PartType::Slab) continue;
        ++lips;
        EXPECT_EQ(out.roles[i], SpRole::Roof);
        fp.clear();
        Plot::Footprint(out.parts[i], fp);
        ASSERT_EQ(fp.size(), 1);
        EXPECT_EQ(fp[0].first.y, st->storeyCells - 2); // its top meets the slope's outer edge
        EXPECT_TRUE(fp[0].first.z == -2 || fp[0].first.z == 9) << fp[0].first.z; // the cell, not the rotated origin
    }
    EXPECT_EQ(lips, 32);

    // The depth is the style's data: overhang 1 gives the single Slope row and no lip.
    BuildingStyle shallow = *st;
    shallow.overhang = 1.f;
    SpBuilt one;
    StructPlan_BuildRoofV2(p, m, shallow, 0, one);
    const size_t roofParts = one.parts.size();
    StructPlan_EavesV2(p, m, shallow, one);
    EXPECT_EQ(one.parts.size(), roofParts + 32);

    // Colony (overhang 0): no eave parts at all.
    st = StructStyle_Get("colony");
    ASSERT_TRUE(st != nullptr);
    p.culture = st->culture;
    out = SpBuilt();
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    size_t before = 0;
    for (const Part& part : out.parts)
        if (part.type == PartType::Slope) ++before;
    StructPlan_EavesV2(p, m, *st, out);
    size_t after = 0;
    for (const Part& part : out.parts)
        if (part.type == PartType::Slope) ++after;
    EXPECT_EQ(after, before);
}

// (#3731) A strip whose first cell is taken or inside a wing gets neither Slope nor lip.
TEST(StructRoof, EavesStopAtBlockedCell) {
    const BuildingStyle* st = StructStyle_Get("medieval");
    ASSERT_TRUE(st != nullptr);
    StructPlan p;
    p.building = "cottage";
    p.culture = st->culture;
    p.storeys = 1;
    p.roofV2 = "gable";
    SpMass m;
    m.volumes = { SpRect{ 0, 0, 8, 4 }, SpRect{ 0, -1, 2, 1 } }; // a wing over x 0..3 of the near eave; a gantry has no eaves
    m.w = 8;
    m.h = 4;
    m.storeys = { 1, 1 };
    m.kinds = { "main", "gantry" };
    SpBuilt out;
    out.parts.push_back(Part{ PartType::Cube, { 8, st->storeyCells - 1, -1 }, 0, 0 }); // a taken first cell
    out.roles.push_back(SpRole::Trim);
    StructPlan_EavesV2(p, m, *st, out);
    size_t slopes = 0, lips = 0;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (size_t i = 1; i < out.parts.size(); ++i) {
        fp.clear();
        Plot::Footprint(out.parts[i], fp);
        ASSERT_EQ(fp.size(), 1);
        const Int3 at = fp[0].first;
        if (out.parts[i].type == PartType::Slope) ++slopes;
        if (out.parts[i].type == PartType::Slab) ++lips;
        const bool nearSide = out.parts[i].type == PartType::Slab ? at.z == -2 : at.z < 0;
        if (nearSide) EXPECT_TRUE(at.x >= 4 && at.x != 8) << at.x << "," << at.z;
    }
    EXPECT_EQ(slopes, 27);
    EXPECT_EQ(lips, 27);
}

// (#3244 P6) The verges: one cell past each gable end, per slope row and side, role Roof.
TEST(StructRoof, GableVerges) {
    const BuildingStyle* st = StructStyle_Get("medieval");
    ASSERT_TRUE(st != nullptr);
    StructPlan p;
    p.building = "cottage";
    p.culture = st->culture;
    p.storeys = 1;
    p.roofV2 = "gable";
    SpMass m;
    m.volumes.push_back(SpRect{ 0, 0, 8, 4 });
    m.w = 8;
    m.h = 4;
    m.storeys.push_back(1);
    m.kinds = { "main" };
    SpBuilt out;
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    StructPlan_EavesV2(p, m, *st, out);
    const size_t n0 = out.parts.size();
    StructPlan_VergesV2(p, m, *st, out);
    // Every footprint cell of the built parts, so a verge cell's neighbour (the roof's own slope) can be checked.
    std::set<std::array<int, 3>> cells;
    for (const Part& part : out.parts) {
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(part, fp);
        for (const auto& c : fp) cells.insert({ c.first.x, c.first.y, c.first.z });
    }
    // 2 ends x 2 sides x 2 rows x 3 cells: the end column of the Slope2 box just past the end.
    EXPECT_EQ(out.parts.size(), n0 + 24);
    for (size_t i = n0; i < out.parts.size(); ++i) {
        EXPECT_EQ(out.roles[i], SpRole::Roof);
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(out.parts[i], fp);
        ASSERT_EQ(fp.size(), 1);
        const Int3 at = fp[0].first;
        ASSERT_TRUE(at.x == -1 || at.x == 16) << at.x << "," << at.y << "," << at.z;
        const Int3 in{ at.x == -1 ? 0 : 15, at.y, at.z }; // the roof's end cell of the same row
        EXPECT_TRUE(cells.count({ in.x, in.y, in.z }) > 0) << in.x << "," << in.y << "," << in.z;
    }

    // A wing next to the far end: no verge cell inside it, the near end still gets its verge.
    m.volumes.clear();
    m.volumes.push_back(SpRect{ 0, 0, 8, 4 });
    m.volumes.push_back(SpRect{ 8, 0, 4, 4 });
    m.kinds = { "main", "wing" };
    m.storeys.clear();
    m.storeys.push_back(1);
    m.storeys.push_back(1);
    m.w = 12;
    out = SpBuilt();
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    StructPlan_EavesV2(p, m, *st, out);
    const size_t n1 = out.parts.size();
    StructPlan_VergesV2(p, m, *st, out);
    size_t nearEnd = 0;
    for (size_t i = n1; i < out.parts.size(); ++i) {
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(out.parts[i], fp);
        ASSERT_EQ(fp.size(), 1);
        EXPECT_FALSE(fp[0].first.x >= 16 && fp[0].first.x < 24) << fp[0].first.x << "," << fp[0].first.z; // inside the wing
        if (fp[0].first.x == -1) ++nearEnd;
    }
    EXPECT_EQ(nearEnd, 12);

    // Colony (overhang 0): no verge parts at all.
    st = StructStyle_Get("colony");
    ASSERT_TRUE(st != nullptr);
    p.culture = st->culture;
    out = SpBuilt();
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    const size_t n2 = out.parts.size();
    StructPlan_VergesV2(p, m, *st, out);
    EXPECT_EQ(out.parts.size(), n2);
}

// (#3244 P6) The same verges with the ridge along z: a volume taller than wide (RoofAxes alongX = V.w >= V.h) runs its
// ridge along z, so a = world z and the verges land one cell past each z end.
TEST(StructRoof, GableVergesRidgeAlongZ) {
    const BuildingStyle* st = StructStyle_Get("medieval");
    ASSERT_TRUE(st != nullptr);
    StructPlan p;
    p.building = "cottage";
    p.culture = st->culture;
    p.storeys = 1;
    p.roofV2 = "gable";
    SpMass m;
    m.volumes.push_back(SpRect{ 0, 0, 4, 8 });
    m.w = 4;
    m.h = 8;
    m.storeys.push_back(1);
    m.kinds = { "main" };
    SpBuilt out;
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    StructPlan_EavesV2(p, m, *st, out);
    const size_t n0 = out.parts.size();
    StructPlan_VergesV2(p, m, *st, out);
    // 2 ends x 2 sides x 2 rows x 3 cells: the end column of the Slope2 box just past the end, now in world z.
    EXPECT_EQ(out.parts.size(), n0 + 24);
    for (size_t i = n0; i < out.parts.size(); ++i) {
        EXPECT_EQ(out.roles[i], SpRole::Roof);
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(out.parts[i], fp);
        ASSERT_EQ(fp.size(), 1);
        const Int3 at = fp[0].first;
        ASSERT_TRUE(at.z == -1 || at.z == 16) << at.x << "," << at.y << "," << at.z;
        EXPECT_GE(at.x, 0);
        EXPECT_LT(at.x, 8);
    }

    // A wing past the far z end: the main volume's near end keeps its verge, and the far end's cells fall inside the
    // wing's own gable, which carries verges of its own (StructPlan_VergesV2 skips only porch and gantry) at z 18..21.
    m.volumes.clear();
    m.volumes.push_back(SpRect{ 0, 0, 4, 8 });
    m.volumes.push_back(SpRect{ 0, 8, 4, 4 });
    m.kinds = { "main", "wing" };
    m.storeys.clear();
    m.storeys.push_back(1);
    m.storeys.push_back(1);
    m.h = 12;
    out = SpBuilt();
    StructPlan_BuildRoofV2(p, m, *st, 0, out);
    StructPlan_EavesV2(p, m, *st, out);
    const size_t n1 = out.parts.size();
    StructPlan_VergesV2(p, m, *st, out);
    size_t nearEnd = 0;
    for (size_t i = n1; i < out.parts.size(); ++i) {
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(out.parts[i], fp);
        ASSERT_EQ(fp.size(), 1);
        if (fp[0].first.z == -1) ++nearEnd;
    }
    EXPECT_EQ(nearEnd, 12);
}

// (#3563 R1) grid=2 today: the flat and hip roofs take u = SpUnit(p) and must build exactly what they built before.
TEST(StructRoof, GridTwoFlatHipUnchanged) {
    const BuildingStyle* st = CottageStyle();
    ASSERT_TRUE(st != nullptr);
    StructPlan p;
    p.building = "cottage";
    p.culture = st->culture;
    p.storeys = 1;
    SpMass m;
    m.volumes.push_back(SpRect{ 0, 0, 8, 6 });
    m.w = 8;
    m.h = 6;
    m.storeys.push_back(1);
    m.kinds = { "main" };
    for (const char* kind : { "flat", "hip" }) {
        p.roofV2 = kind;
        SCOPED_TRACE(std::string(kind));
        SpBuilt out;
        StructPlan_BuildRoofV2(p, m, *st, 0, out);
        ASSERT_GT(out.parts.size(), 0u);
        SpBuilt again;
        StructPlan_BuildRoofV2(p, m, *st, 0, again);
        ASSERT_EQ(again.parts.size(), out.parts.size());
        for (size_t i = 0; i < out.parts.size(); ++i) {
            EXPECT_EQ((int)again.parts[i].type, (int)out.parts[i].type);
            EXPECT_EQ(again.parts[i].origin.x, out.parts[i].origin.x);
            EXPECT_EQ(again.parts[i].origin.y, out.parts[i].origin.y);
            EXPECT_EQ(again.parts[i].origin.z, out.parts[i].origin.z);
            EXPECT_EQ((int)again.parts[i].orient, (int)out.parts[i].orient);
            EXPECT_EQ((int)again.parts[i].material, (int)out.parts[i].material);
        }
        int slabs = 0, blocks = 0, slopes = 0;
        for (size_t i = 0; i < out.parts.size(); ++i) {
            if (out.parts[i].type == PartType::Slab2) ++slabs;
            if (out.parts[i].type == PartType::Block) ++blocks;
            if (out.parts[i].type == PartType::Slope2) ++slopes;
            // A bu column of u cells starts on a multiple of u: the slab and parapet origins keep that alignment.
            if (out.parts[i].type == PartType::Slab2 || out.parts[i].type == PartType::Block) {
                EXPECT_EQ(out.parts[i].origin.x % 2, 0);
                EXPECT_EQ(out.parts[i].origin.z % 2, 0);
            }
        }
        if (std::string(kind) == "flat") {
            EXPECT_GE(slabs, 1);
            EXPECT_GE(blocks, 1);
        } else {
            EXPECT_GE(slopes, 1);
        }
    }
}

// (#3563 R1) One cell per bu (u = 1): GableLow's deck and Sawtooth's strip sit where the bu factors now put them.
TEST(StructRoof, GridOneLowSawtoothCells) {
    SpBuilt o2;
    Seen s2;
    GableLow(o2, s2, SpRect{ 0, 0, 8, 6 }, 0, 0, 0, -1, 1);
    ASSERT_GT(o2.parts.size(), 0u);
    for (const Part& part : o2.parts) {
        if (part.type == PartType::Slab) EXPECT_LT(part.origin.z, 6);
        EXPECT_NE(part.type, PartType::SlopeLow);
    }
    int decks = 0;
    for (const Part& part : o2.parts)
        if (part.type == PartType::Slab && part.origin.y == 1 && part.origin.z == 2) ++decks;
    EXPECT_GT(decks, 0);
    CheckNoSharedCells(o2);

    SpBuilt o3;
    Seen s3;
    Sawtooth(o3, s3, SpRect{ 0, 0, 8, 7 }, 0, 0, 0, 1);
    ASSERT_GT(o3.parts.size(), 0u);
    for (const Part& part : o3.parts) {
        if (part.type == PartType::Slab) EXPECT_LT(part.origin.z, 7);
        EXPECT_NE(part.type, PartType::Slope2);
        EXPECT_NE(part.type, PartType::Slab2);
    }
    int strips = 0;
    for (const Part& part : o3.parts)
        if (part.type == PartType::Slab && part.origin.z == 6) ++strips;
    EXPECT_GT(strips, 0);
    CheckNoSharedCells(o3);
}

// (#3563 R1 follow-up) One cell per bu (u = 1): Gable's and Shed's bu-to-cell factors land on grid cells, so the
// origins stay inside the volume (a span of s bu is s cells at u = 1, not 2 * s). At u = 1 the 1-cell parts never share
// a cell, so CheckNoSharedCells holds; CheckRoof still cannot (the gable-end cubes share columns with the slopes).
TEST(StructRoof, GridOneGableShedCells) {
    SpBuilt o1;
    Seen s1;
    Gable(o1, s1, SpRect{ 0, 0, 8, 6 }, 0, 0, 0, 1 << 20, -1, 1);
    ASSERT_GT(o1.parts.size(), 0u);
    bool top = false;
    for (const Part& part : o1.parts) {
        EXPECT_LT(part.origin.z, 6);
        if (part.origin.z == 5) top = true;
    }
    EXPECT_TRUE(top);
    CheckNoSharedCells(o1);

    SpBuilt o4;
    Seen s4;
    Shed(o4, s4, SpRect{ 0, 0, 14, 13 }, 0, 0, 0, 1);
    ASSERT_GT(o4.parts.size(), 0u);
    int decks = 0;
    for (const Part& part : o4.parts) {
        EXPECT_LT(part.origin.z, 13);
        // The deck past the 6 slope rows sits at b + u * rows - 1 = 5, on the far end column of the span.
        if (part.type == PartType::Slab && part.origin.y == 5 && part.origin.z == 6) ++decks;
    }
    EXPECT_GT(decks, 0);
    CheckNoSharedCells(o4);
}

// (#3563 R1 follow-up) One cell per bu (u = 1): the flat deck, the parapet ring and the hip rings are all 1-cell
// parts, so no two roof parts hold the same cell (CheckNoSharedCells) and no 2x2 type survives.
TEST(StructRoof, GridOneFlatHipCells) {
    const SpRect V{ 0, 0, 8, 6 };
    Seen s1;
    SpBuilt o1;
    Flat(o1, s1, V, 0, 0, 0, 1);
    ASSERT_GT(o1.parts.size(), 0u);
    CheckNoSharedCells(o1);
    int slabs = 0, cubes = 0;
    for (const Part& part : o1.parts) {
        if (part.type == PartType::Slab) ++slabs;
        if (part.type == PartType::Cube) ++cubes;
        EXPECT_NE(part.type, PartType::Slab2);
        EXPECT_NE(part.type, PartType::Block);
    }
    EXPECT_EQ(slabs, V.w * V.h);
    EXPECT_GT(cubes, 0);

    Seen s2;
    SpBuilt o2;
    Flat(o2, s2, V, 0, 0, 0, 1, true); // crenel: every other perimeter column keeps its parapet cube
    CheckNoSharedCells(o2);
    slabs = 0;
    cubes = 0;
    for (const Part& part : o2.parts) {
        if (part.type == PartType::Slab) ++slabs;
        if (part.type == PartType::Cube) ++cubes;
        EXPECT_NE(part.type, PartType::Slab2);
        EXPECT_NE(part.type, PartType::Block);
    }
    EXPECT_EQ(slabs, V.w * V.h);
    EXPECT_GT(cubes, 0);

    Seen s3;
    SpBuilt o3;
    Hip(o3, s3, V, 0, 0, 1);
    CheckNoSharedCells(o3);
    int slopes = 0;
    for (const Part& part : o3.parts) {
        if (part.type == PartType::Slope) ++slopes;
        EXPECT_NE(part.type, PartType::Slope2);
        EXPECT_NE(part.type, PartType::Slab2);
        EXPECT_NE(part.type, PartType::Block);
    }
    EXPECT_GT(slopes, 0);

    Seen s4;
    SpBuilt o4;
    const SpRect V4{ 0, 0, 1, 8 };
    Hip(o4, s4, V4, 0, 0, 1); // one column wide: every ring is a ridge row of slabs
    CheckNoSharedCells(o4);
    slabs = 0;
    for (const Part& part : o4.parts) {
        if (part.type == PartType::Slab) ++slabs;
        EXPECT_NE(part.type, PartType::Block);
        EXPECT_NE(part.type, PartType::Slab2);
    }
    EXPECT_EQ(slabs, V4.h);
}

// (#3563 R1 follow-up) One cell per bu (u = 1): Gable with maxRows = 1 (the barrel path) keeps a flat deck and no
// multi-cell parts: every part is a 1-cell Slope, Slab or Cube and no two parts share a cell.
TEST(StructRoof, GridOneBarrelDeckCells) {
    SpBuilt o5;
    Seen s5;
    Gable(o5, s5, SpRect{ 0, 0, 12, 8 }, 0, 0, 0, 1, -1, 1);
    ASSERT_GT(o5.parts.size(), 0u);
    CheckRoof(o5, 0, 12, 8);
    CheckNoSharedCells(o5);
    for (const Part& part : o5.parts) {
        EXPECT_NE(part.type, PartType::Slope2);
        EXPECT_NE(part.type, PartType::Slab2);
        EXPECT_NE(part.type, PartType::Block);
    }
}
#endif
