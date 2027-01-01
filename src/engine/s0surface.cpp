#include "s0surface.h"

#include "envflag.h"
#include "fallstrands.h"
#include "fallfoam.h"
#include "jobsystem.h"
#include "object.h"
#include "s0spot.h"
#include "s0terrain.h"
#include "s0world.h"
#include "simclock.h"
#include "terraindeltas.h"
#include "voxel.h"
#include "world.h"

#include "external/glad.h"
#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <tuple>

namespace s0surface {
namespace {

bool Wet(const s0snap::Column& c) { return c.depthM >= kMinDepthM && std::isfinite(c.surfM); }

// The corners of a column: 0 (i, j), 1 (i + 1, j), 2 (i, j + 1), 3 (i + 1, j + 1).
constexpr int kCx[4] = { 0, 1, 0, 1 }, kCy[4] = { 0, 0, 1, 1 };

// (#5854) Drawing a column that placed parts cut (s0snap::CutColumn): its water is in the open piece (DrawnRow), not the
// whole square. A piece that touches the column's side goes on this far past it (columns), for the front's lead.
constexpr float kPastSide = 0.5f;

Vertex Lerp(const Vertex& a, const Vertex& b, float t) {
    Vertex v = a;
    for (auto f : { &Vertex::x, &Vertex::y, &Vertex::z, &Vertex::nx, &Vertex::ny, &Vertex::nz, &Vertex::depth, &Vertex::velX,
                    &Vertex::velY, &Vertex::velZ })
        v.*f = a.*f + t * (b.*f - a.*f);
    return v;
}

// Runs of set bits of `bits` as [from, to) in columns, those at a side going past it.
template <class F> void Runs(uint16_t bits, F&& fn) {
    for (int a = 0; a < 16;) {
        if (!(bits >> a & 1)) { ++a; continue; }
        int to = a;
        while (to < 16 && (bits >> to & 1)) ++to;
        fn(a == 0 ? -kPastSide : a / 16.0f, to == 16 ? 1.0f + kPastSide : to / 16.0f);
        a = to;
    }
}

// The samples of row b drawn with water, bit x: the open ones, and a shut one with three open round it, so the water
// reaches into a wall's face. Not the query's one sample every way (CutColumn::wet): where two parts touch at a corner that
// put a speck of water on the dry side.
uint16_t DrawnRow(const s0snap::CutColumn& cut, int b) {
    uint16_t out = cut.open[(size_t)b];
    for (int a = 0; a < 16; ++a) {
        int n = 0;
        for (int y = b - 1; y <= b + 1; ++y)
            for (int x = a - 1; x <= a + 1; ++x) n += cut.open[(size_t)std::clamp(y, 0, 15)] >> std::clamp(x, 0, 15) & 1;
        if (n >= 3) out |= (uint16_t)(1u << a);
    }
    return out;
}

// verts[from ..], triangles over column (i, j), cut down to where `cut` has its water (seen from above).
void ClipTop(std::vector<Vertex>& verts, size_t from, const s0snap::CutColumn& cut, int i, int j, float cellM) {
    const std::vector<Vertex> tris(verts.begin() + (std::ptrdiff_t)from, verts.end());
    verts.resize(from);
    // A triangle cut by four lines has at most 7 corners; no allocation, this runs for every band of every cut column.
    struct Poly { std::array<Vertex, 8> v; size_t n = 0; };
    const auto keep = [](const Poly& in, Poly& out, float Vertex::* axis, float at, float side) { // side * (axis - at) >= 0
        out.n = 0;
        for (size_t n = 0; n < in.n; ++n) {
            const Vertex &a = in.v[n], &b = in.v[(n + 1) % in.n];
            const float da = side * (a.*axis - at), db = side * (b.*axis - at);
            if (da >= 0) out.v[out.n++] = a;
            if ((da > 0 && db < 0) || (da < 0 && db > 0)) out.v[out.n++] = Lerp(a, b, da / (da - db));
        }
    };
    for (int b = 0; b < 16;) { // bands of rows with the same samples
        const uint16_t row = DrawnRow(cut, b);
        int to = b + 1;
        while (to < 16 && DrawnRow(cut, to) == row) ++to;
        const float y0 = (j + (b == 0 ? -kPastSide : b / 16.0f)) * cellM, y1 = (j + (to == 16 ? 1.0f + kPastSide : to / 16.0f)) * cellM;
        Runs(row, [&](float u0, float u1) {
            const float x0 = (i + u0) * cellM, x1 = (i + u1) * cellM;
            for (size_t t = 0; t + 2 < tris.size(); t += 3) {
                const Vertex* c = &tris[t];
                const auto [lx, hx] = std::minmax({ c[0].x, c[1].x, c[2].x });
                const auto [ly, hy] = std::minmax({ c[0].y, c[1].y, c[2].y });
                if (hx <= x0 || lx >= x1 || hy <= y0 || ly >= y1) continue; // outside this run
                Poly a, poly; // the cut polygon ends in a
                a.v = { c[0], c[1], c[2] };
                a.n = 3;
                keep(a, poly, &Vertex::x, x0, 1);
                keep(poly, a, &Vertex::x, x1, -1);
                keep(a, poly, &Vertex::y, y0, 1);
                keep(poly, a, &Vertex::y, y1, -1);
                for (size_t n = 2; n < a.n; ++n) {
                    const Vertex &p = a.v[0], &q = a.v[n - 1], &r = a.v[n];
                    if (std::fabs((q.x - p.x) * (r.y - p.y) - (r.x - p.x) * (q.y - p.y)) < 1e-7f * cellM * cellM) continue;
                    verts.insert(verts.end(), { p, q, r });
                }
            }
        });
        b = to;
    }
}

// The samples of `cut` along side f (s0snap::Face), bit y (west, east) or x.
uint16_t SideBits(const s0snap::CutColumn& cut, int f) {
    if (f == s0snap::kSouth) return DrawnRow(cut, 0);
    if (f == s0snap::kNorth) return DrawnRow(cut, 15);
    uint16_t bits = 0;
    for (int b = 0; b < 16; ++b)
        if (DrawnRow(cut, b) >> (f == s0snap::kWest ? 0 : 15) & 1) bits |= (uint16_t)(1u << b);
    return bits;
}

// (#6427) What a cellar column's own water lies on: the roof's drawn top
float RoofM(const s0snap::CellarColumn& c, const s0snap::Column& over) {
    return std::isfinite(c.roofM) ? c.roofM : over.bedM;
}

// (#6427) The cellars' water, a second layer of `m`: built as a sheet of its own, in which a cellar column is its floor
// and water, and every other column is dry on its drawn ground (the rock round a cellar, whose ground hides the edge of
// the water, as a bank's). Its tiles join m's by region tile.
void AddCellars(Mesh& m, const s0snap::Snapshot& s, const std::vector<std::pair<size_t, float>>& floors,
                const std::vector<uint8_t>* only, int originX, int originY) {
    if (std::none_of(s.cellar.begin(), s.cellar.end(), [](const s0snap::CellarColumn& c) { return c.depthM >= kMinDepthM; }))
        return;
    s0snap::Snapshot low;
    low.nx = s.nx;
    low.ny = s.ny;
    low.nz = s.nz;
    low.cellM = s.cellM;
    low.col.assign(s.col.size(), s0snap::Column{});
    std::vector<int64_t> ground(s.col.size());
    for (size_t q = 0; q < ground.size(); ++q) {
        low.col[q].bedM = m.ground[q];
        ground[q] = std::llround((double)m.ground[q] * 1e6);
    }
    for (const s0snap::CellarColumn& c : s.cellar) {
        const size_t q = (size_t)c.j * s.nx + c.i;
        s0snap::Column& col = low.col[q];
        col.bedM = c.bedM;
        col.surfM = c.surfM;
        col.depthM = c.depthM;
        col.velX = c.velX;
        col.velY = c.velY;
        ground[q] = std::llround((double)c.bedM * 1e6);
    }
    for (const auto& [q, drawn] : floors) ground[q] = std::llround((double)drawn * 1e6); // as drawn, not as solved
    Mesh sheet = Build(low, ground, only, nullptr, originX, originY);
    for (Vertex& v : sheet.verts) v.under = 1;
    for (const s0snap::CellarColumn& c : s.cellar) {
        const size_t q = (size_t)c.j * s.nx + c.i;
        if (sheet.drawn[q]) m.drawn[q] |= 2;
    }
    std::map<std::pair<int, int>, const Mesh::Tile*> add;
    for (const Mesh::Tile& t : sheet.tiles) add[{ t.tx, t.ty }] = &t;
    std::vector<Vertex> verts;
    verts.reserve(m.verts.size() + sheet.verts.size());
    const auto append = [&verts](const std::vector<Vertex>& from, int first, int count) {
        verts.insert(verts.end(), from.begin() + first, from.begin() + first + count);
    };
    for (Mesh::Tile& t : m.tiles) {
        const int first = (int)verts.size();
        const auto it = add.find({ t.tx, t.ty });
        const Mesh::Tile* more = it == add.end() ? nullptr : it->second;
        append(m.verts, t.first, t.top);
        if (more) append(sheet.verts, more->first, more->top);
        const int top = (int)verts.size() - first;
        append(m.verts, t.first + t.top, t.walls * 6);
        if (more) {
            append(sheet.verts, more->first + more->top, more->walls * 6);
            t.walls += more->walls;
            t.clipped = true; // two layers: not one quad (MergeFlat)
            add.erase(it);
        }
        t.first = first;
        t.top = top;
    }
    for (const auto& [key, from] : add) {
        Mesh::Tile t = *from;
        t.first = (int)verts.size();
        append(sheet.verts, from->first, from->top + from->walls * 6);
        m.tiles.push_back(t);
    }
    m.walls += sheet.walls;
    m.verts = std::move(verts);
}

} // namespace

Mesh Build(const s0snap::Snapshot& s, const std::vector<int64_t>& groundUm, const std::vector<uint8_t>* only,
           const std::vector<fallstrands::Sheet>* sheets, int originX, int originY) {
    const int nx = s.nx, ny = s.ny;
    const int ci = gDumpShaftI, cj = gDumpShaftJ;
    bool dump = gDumpShaftGrab && ci >= 0 && cj >= 0 && ci < nx && cj < ny;
    const auto inFoot = [&](int i, int j) { return std::abs(i - ci) <= 2 && std::abs(j - cj) <= 2; }; // the 3x3 m shaft plus one column of margin; 1 m columns
    Mesh out;
    out.drawn.assign((size_t)nx * ny, 0);
    out.ground.resize((size_t)nx * ny);
    const auto inside = [&](int i, int j) { return i >= 0 && j >= 0 && i < nx && j < ny; };

    // Each column's water as drawn: on the drawn ground, which is up to cell / 8 off the solver's bed (swe::SnapBedUm).
    std::vector<float> surf((size_t)nx * ny);
    for (size_t q = 0; q < surf.size(); ++q) {
        const s0snap::Column& c = s.col[q];
        out.ground[q] = groundUm.empty() ? c.bedM : (float)groundUm[q] * 1e-6f;
    }
    // (#6427) Over a cellar the drawn ground given (if any) is the cellar's floor: what the column's own water lies on is the roof.
    // Else it is lifted down through the roof into the cellar (DrawnLift). Put back below: Floor reads it
    std::vector<std::pair<size_t, float>> underRoof;
    for (const s0snap::CellarColumn& c : s.cellar) {
        const size_t q = (size_t)c.j * nx + c.i;
        underRoof.push_back({ q, out.ground[q] });
        out.ground[q] = RoofM(c, s.col[q]);
    }
    for (size_t q = 0; q < surf.size(); ++q) {
        const s0snap::Column& c = s.col[q];
        surf[q] = c.surfM + fallstrands::DrawnLift(out.ground[q], c.bedM, c.depthM);
    }

    // Water on a cliff's face: ground over it on one side, a drop on the other. The drawn ground slopes through such a
    // column, so a level quad would stick out of the cliff, and its water is a step of the fall's sheet.
    const auto step = [&](int i, int j) {
        const s0snap::Column& c = s.at(i, j);
        const auto from = [&](int di, int dj) {
            if (!inside(i + di, j + dj) || !inside(i - di, j - dj)) return false;
            const s0snap::Column& up = s.at(i + di, j + dj);
            const s0snap::Column& down = s.at(i - di, j - dj);
            return up.bedM - c.surfM > fallstrands::kDropStepM &&
                   c.bedM - (down.depthM > 0 ? down.surfM : down.bedM) > fallstrands::kDropStepM;
        };
        return from(1, 0) || from(-1, 0) || from(0, 1) || from(0, -1);
    };
    std::vector<uint8_t> film((size_t)nx * ny, 0); // 1 where step
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            if (Wet(s.at(i, j))) film[(size_t)j * nx + i] = step(i, j);

    // (#6025) Which columns are one water for drawing. Never across a listed drop; else by the ground: about level, or both
    // waters well over the step. Walls stay at falls, ledges and rock steps.
    const std::set<uint32_t> slopes = fallstrands::Slopes(s); // (#6074) drops drawn as a slope
    const auto slope = [&](const s0snap::Drop& d) { return slopes.count(fallstrands::LipKey(d.i, d.j, d.face)) > 0; };
    std::vector<uint8_t> lips((size_t)nx * ny, 0); // bit per face (s0snap::Face) with a drop
    for (const s0snap::Drop& d : s.drop)
        if (d.q > 0 && d.lipDepthM > 0 && !slope(d)) lips[(size_t)d.j * nx + d.i] |= (uint8_t)(1 << d.face);
    const auto levelGround = [&](size_t a, size_t b) { return std::fabs(out.ground[a] - out.ground[b]) <= kGroundJoinM; };
    const auto lipBetween = [&](size_t a, size_t b) { // false for diagonal columns
        if (!lips[a] && !lips[b]) return false;
        const int ai = (int)(a % nx), aj = (int)(a / nx), bi = (int)(b % nx), bj = (int)(b / nx);
        if (std::abs(ai - bi) + std::abs(aj - bj) != 1) return false;
        const int f = bi < ai ? s0snap::kWest : bi > ai ? s0snap::kEast : bj < aj ? s0snap::kSouth : s0snap::kNorth;
        const int back = bi < ai ? s0snap::kEast : bi > ai ? s0snap::kWest : bj < aj ? s0snap::kNorth : s0snap::kSouth;
        return (lips[a] & (1 << f)) != 0 || (lips[b] & (1 << back)) != 0;
    };
    const auto joined = [&](size_t a, size_t b) {
        if (lipBetween(a, b)) return false;
        // Diagonal columns are one water through the column between them, or directly only if the two waters are level:
        // else water would climb a diagonal wall.
        if (a % nx != b % nx && a / nx != b / nx)
            return Wet(s.col[a]) && Wet(s.col[b]) && levelGround(a, b) && std::fabs(surf[a] - surf[b]) <= kJoinM;
        if (levelGround(a, b)) return true;
        if (!Wet(s.col[a]) || !Wet(s.col[b])) return false;
        // (#6074) The side of a trench cut into a pond is a slope, not a wall, also where no drop is listed.
        const size_t hi = s.col[a].surfM < s.col[b].surfM ? b : a, lo = a + b - hi;
        if (fallstrands::SlopeStep(s, (int)(hi % nx), (int)(hi / nx), (int)(lo % nx), (int)(lo / nx))) return true;
        return std::fabs(surf[a] - surf[b]) <= kJoinM ||
               std::min(surf[a], surf[b]) - std::max(out.ground[a], out.ground[b]) >= kJoinM;
    };

    // (#6025) How far a front has come into its column, so the drawn edge moves through the column and not a column at a
    // time: the column's depth over the depth the higher water behind would give it, going to full from kFrontThinM to
    // kFrontFullM, so a front hides only thin water and is not drawn metres behind where it is. Level water is full. `part` is the
    // share of a column in the drawn water (0 dry), `pull` how many columns each side of it is drawn back (s0snap::Face).
    constexpr int di[4] = { -1, 1, 0, 0 }, dj[4] = { 0, 0, -1, 1 };
    const auto next = [&](size_t q, int f, size_t& o) { // the neighbour over face f, if the water can run between them
        const int i = (int)(q % nx) + di[f], j = (int)(q / nx) + dj[f];
        if (!inside(i, j)) return false;
        o = (size_t)j * nx + i;
        return levelGround(q, o) && !lipBetween(q, o) && !film[o];
    };
    const auto fillOf = [&](size_t q, float top) { // of wet column q under water at top behind it
        if (!(top > surf[q])) return 1.0f;
        const float ratio = std::clamp((surf[q] - out.ground[q]) / (top - out.ground[q]), 0.0f, 1.0f);
        // Up to kFrontThinM the ratio alone, so a column just wet starts at nothing; full from kFrontFullM on.
        const float deep = std::clamp((s.col[q].depthM - kFrontThinM) / (kFrontFullM - kFrontThinM), 0.0f, 1.0f);
        return ratio + (1.0f - ratio) * deep;
    };
    // o's surface less the ground's rise to it, so water of one depth down a slope is full, not a front.
    const auto onSlope = [&](size_t q, size_t o) { return surf[o] - std::max(0.0f, out.ground[o] - out.ground[q]); };
    std::vector<float> fill((size_t)nx * ny, 1.0f), part((size_t)nx * ny, 0.0f);
    std::vector<std::array<float, 4>> pull((size_t)nx * ny, std::array<float, 4>{});
    std::vector<uint8_t> stop((size_t)nx * ny, 0); // bit per face: dry over it and no lead past the shared edge
    for (size_t q = 0; q < fill.size(); ++q) {
        if (!Wet(s.col[q]) || film[q]) continue;
        float top = surf[q];
        size_t o;
        for (int f = 0; f < 4; ++f)
            if (next(q, f, o) && Wet(s.col[o])) top = std::max(top, onSlope(q, o));
        fill[q] = fillOf(q, top);
    }
    const auto movingAt = [](float mps) { // 0 still, 1 running
        return std::clamp((mps - kFrontStillMps) / (kFrontMovingMps - kFrontStillMps), 0.0f, 1.0f);
    };
    std::vector<float> onward((size_t)nx * ny, 0.0f); // 1 where a column runs on into open ground
    for (size_t q = 0; q < part.size(); ++q) {
        if (!Wet(s.col[q]) || film[q]) continue;
        float cover = 1;
        const s0snap::Column& c = s.col[q];
        const float toward[4] = { -c.velX, c.velX, -c.velY, c.velY };
        for (int f = 0; f < 4; ++f) {
            size_t ahead, behind;
            const int ai = (int)(q % nx) + di[f], aj = (int)(q / nx) + dj[f];
            const bool dry = inside(ai, aj) && !Wet(s.at(ai, aj));
            // A wall, a block, a ledge, a film, a listed drop or ground over the water ahead: the lead stops at the shared
            // edge, wet or dry beyond it, for the rows beside too.
            const bool runs = next(q, f, ahead);
            if (inside(ai, aj) && (!runs || (dry && (out.ground[ahead] > surf[q] || s.cutAt(ai, aj))))) stop[q] |= (uint8_t)(1 << f);
            if (!runs) continue;
            if (dry && s.cutAt(ai, aj)) continue; // parts stand there: not open ground
            // Open ahead: dry ground, or less so water there that has itself only begun, so nothing jumps as it gets wet.
            float open = 0;
            if (!Wet(s.col[ahead])) open = !only || (*only)[ahead] ? 1.0f : 0.0f;
            else if (surf[ahead] < surf[q]) open = 1.0f - fill[ahead];
            float back = 0;
            if (next(q, f ^ 1, behind) && Wet(s.col[behind]) && surf[behind] > surf[q]) {
                back = (1.0f - fillOf(q, onSlope(q, behind))) * open;
                cover = std::min(cover, 1.0f - back);
                back *= 2.0f - fill[behind]; // and what the column behind has not yet covered
            }
            // Water running that way is drawn kFrontLeadM ahead of that, so the error is about half a column either way and
            // not a whole column behind. Still water gets none: a shore stays where it is.
            const float moving = movingAt(toward[f]);
            back -= moving * std::max(0.0f, back - 1.0f); // running, never more than a column behind, so never past half
            const float lead = stop[q] & (1 << f) ? 0.0f : kFrontLeadM / s.cellM * open * moving;
            pull[q][f] = back - lead; // negative: ahead of the shared edge
            if (!(stop[q] & (1 << f))) onward[q] = std::max(onward[q], open * moving);
        }
        part[q] = std::max(cover, 1e-3f);
    }

    // Each drawn column's level. Water: its surface, smoothed over the columns it is one water with ([1 2 1] / 4 along x,
    // then along y), so a front slopes over a few columns. A lip's own column keeps its surface, where its sheet starts.
    std::vector<float> level((size_t)nx * ny, 0.0f), pass;
    for (size_t q = 0; q < level.size(); ++q) level[q] = Wet(s.col[q]) ? surf[q] : out.ground[q];
    for (const int step2 : { 1, nx }) {
        pass = level;
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const size_t q = (size_t)j * nx + i;
                if (!(part[q] > 0) || lips[q]) continue;
                const int at = step2 == 1 ? i : j, size = step2 == 1 ? nx : ny;
                for (const int side : { -1, 1 }) {
                    if (at + side < 0 || at + side >= size) continue;
                    const size_t o = q + (std::ptrdiff_t)side * step2;
                    if (part[o] > 0 && joined(q, o)) level[q] += 0.25f * part[q] * part[o] * (pass[o] - pass[q]);
                }
            }
    }
    for (size_t q = 0; q < level.size(); ++q) {
        if (!(part[q] > 0)) { if (Wet(s.col[q])) level[q] = surf[q]; continue; }
        level[q] = std::max(level[q], std::min(surf[q], out.ground[q] + kMinDepthM));
        // Raised only by deeper water round it: a film down a slope is not lifted off the ground by the film above it.
        float more = 0;
        for (int b = -1; b <= 1; ++b)
            for (int a = -1; a <= 1; ++a) {
                const int i = (int)(q % nx) + a, j = (int)(q / nx) + b;
                if (!inside(i, j)) continue;
                const size_t o = (size_t)j * nx + i;
                if (part[o] > 0) more = std::max(more, s.col[o].depthM - s.col[q].depthM);
            }
        level[q] = std::min(level[q], surf[q] + more);
        out.drawn[q] = 1;
    }

    // Whether the drawn ground of a dry column hides a quad at z out to its edges, but for those the water itself is at.
    const auto hidden = [&](int i, int j, float z) {
        constexpr int di[4] = { -1, 1, 0, 0 }, dj[4] = { 0, 0, -1, 1 };
        for (int f = 0; f < 4; ++f) {
            if (!inside(i + di[f], j + dj[f])) continue;
            const size_t o = (size_t)(j + dj[f]) * nx + i + di[f];
            if (Wet(s.col[o]) && std::fabs(level[o] - z) <= kJoinM) continue;
            if (0.5f * (out.ground[(size_t)j * nx + i] + out.ground[o]) < z - kJoinM) return false;
        }
        return true;
    };

    // A dry bank whose ground is over the water beside it takes that water's level: the highest its ground hides, never a
    // mean of two waters a step apart, which would float between them.
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const s0snap::Column& c = s.at(i, j);
            const size_t q = (size_t)j * nx + i;
            // (#5854) A column with water too thin to draw is a bank too: skipped, it was a square hole in the waterline.
            if (Wet(c) || part[q] > 0) continue;
            float beside[8];
            int n = 0;
            for (int dj = -1; dj <= 1; ++dj)
                for (int di = -1; di <= 1; ++di) {
                    if (!inside(i + di, j + dj)) continue;
                    const size_t o = (size_t)(j + dj) * nx + i + di;
                    if (Wet(s.col[o]) && !film[o] && level[o] <= out.ground[q]) beside[n++] = level[o];
                }
            std::sort(beside, beside + n, std::greater<float>());
            for (int a = 0, b = 0; a < n; a = b) {
                float sum = 0;
                for (; b < n && beside[a] - beside[b] <= kJoinM; ++b) sum += beside[b];
                level[q] = sum / (b - a);
                if (hidden(i, j, level[q])) { out.drawn[q] = 1; break; }
            }
        }

    // Where each corner point is drawn, in columns off its place: back with the front sides that meet there. One place
    // whichever column asks, so the outline stays closed. A lip's points stay, for its sheet.
    std::vector<Vector2> shift((size_t)(nx + 1) * (ny + 1), Vector2{ 0, 0 });
    // For a led point: how far the ground goes down to where it is drawn (under 0), and the ground's height there.
    std::vector<float> fall((size_t)(nx + 1) * (ny + 1), 0.0f), under((size_t)(nx + 1) * (ny + 1), 0.0f);
    for (int cy = 0; cy <= ny; ++cy)
        for (int cx = 0; cx <= nx; ++cx) {
            float sum[4] = {}, weight[4] = {};
            bool lip = false;
            uint8_t stopped = 0;
            for (int m = 0; m < 4; ++m) {
                const int a = cx - kCx[m], b = cy - kCy[m];
                if (!inside(a, b)) continue;
                const size_t o = (size_t)b * nx + a;
                lip = lip || lips[o];
                if (!(part[o] > 0)) continue;
                stopped |= stop[o];
                // the point is on this column's east side or its west side, and on its north side or its south side
                // Weighted by depth, from almost nothing at kMinDepthM, so the point does not jump as a column turns wet.
                const float w = std::clamp((s.col[o].depthM - kMinDepthM) / kSinkM, 1e-4f, 1.0f);
                for (const int f : { (int)(kCx[m] ? s0snap::kEast : s0snap::kWest), (int)(kCy[m] ? s0snap::kNorth : s0snap::kSouth) }) {
                    sum[f] += w * pull[o][f];
                    weight[f] += w;
                }
            }
            if (lip) continue;
            const auto mean = [&](int f) {
                const float v = weight[f] > 0 ? sum[f] / weight[f] : 0.0f;
                return stopped & (1 << f) ? std::max(v, 0.0f) : v; // nor by the lead of the water beside it
            };
            const float west = mean(s0snap::kWest), east = mean(s0snap::kEast), south = mean(s0snap::kSouth), north = mean(s0snap::kNorth);
            Vector2 d = { west - east, south - north };
            const float leadX = d.x > 0 ? -east : -west, leadY = d.y > 0 ? -north : -south; // over 0: led that way
            if (!(leadX > 0) && !(leadY > 0)) { shift[(size_t)cy * (nx + 1) + cx] = d; continue; }
            // A diagonal drop, ledge or wall: the point is not led into it. What both directions have of the lead is taken off,
            // so it goes along the edge at most and nothing jumps.
            for (int m = 0; m < 4; ++m) {
                const int a = cx - kCx[m], b = cy - kCy[m], oa = cx - kCx[3 - m], ob = cy - kCy[3 - m];
                if (!inside(a, b) || !inside(oa, ob)) continue;
                const size_t q = (size_t)b * nx + a, o = (size_t)ob * nx + oa; // diagonal to each other
                if (!(part[q] > 0)) continue;
                if (levelGround(q, o) && !film[o] && (Wet(s.col[o]) || out.ground[o] <= surf[q])) continue;
                const float tx = oa == cx ? d.x : -d.x, ty = ob == cy ? d.y : -d.y; // toward o
                const float both = std::min({ tx, ty, std::max(leadX, leadY) });
                if (!(both > 0)) continue;
                d.x -= std::copysign(both, d.x);
                d.y -= std::copysign(both, d.y);
            }
            shift[(size_t)cy * (nx + 1) + cx] = d;
            // The ground's slope at the point, from the pairs of columns across it that are open ground or water.
            float ground = 0;
            int grounds = 0;
            const auto slope = [&](int ax, int ay, int bx, int by, float& sum2, int& n) {
                if (!inside(ax, ay) || !inside(bx, by)) return;
                const size_t a = (size_t)ay * nx + ax, b = (size_t)by * nx + bx;
                if (!levelGround(a, b) || film[a] || film[b] || (!(part[a] > 0) && !(part[b] > 0))) return;
                sum2 += out.ground[b] - out.ground[a];
                ++n;
                ground += out.ground[a] + out.ground[b];
                grounds += 2;
            };
            float gx = 0, gy = 0;
            int ngx = 0, ngy = 0;
            for (int r = 0; r < 2; ++r) {
                slope(cx - 1, cy - r, cx, cy - r, gx, ngx);
                slope(cx - r, cy - 1, cx - r, cy, gy, ngy);
            }
            const float down = std::min(0.0f, (ngx ? d.x * gx / ngx : 0.0f) + (ngy ? d.y * gy / ngy : 0.0f));
            fall[(size_t)cy * (nx + 1) + cx] = down;
            if (grounds) under[(size_t)cy * (nx + 1) + cx] = ground / grounds + down;
        }

    // (#6024) The wet columns round bank column (i, j), a bit per column of its 3 x 3, that are one water with a column at
    // the bank's level.
    const auto ownWater = [&](int i, int j) {
        const float z = level[(size_t)j * nx + i];
        const auto wet = [&](int n) { // column n of the 3 x 3, or -1
            const int a = i + n % 3 - 1, b = j + n / 3 - 1;
            return inside(a, b) && part[(size_t)b * nx + a] > 0 ? (std::ptrdiff_t)b * nx + a : -1;
        };
        unsigned own = 0;
        for (int n = 0; n < 9; ++n)
            if (wet(n) >= 0 && std::fabs(level[wet(n)] - z) <= kJoinM) own |= 1u << n;
        for (unsigned was = 0; was != own;) {
            was = own;
            for (int n = 0; n < 9; ++n)
                for (int o = 0; o < 9; ++o)
                    if ((own & (1u << n)) && !(own & (1u << o)) && wet(o) >= 0 && std::abs(n % 3 - o % 3) <= 1 &&
                        std::abs(n / 3 - o / 3) <= 1 && joined(wet(n), wet(o)))
                        own |= 1u << o;
        }
        return own;
    };

    // Corner k of column (i, j). The columns round a corner point that are one water share its height, whichever of them
    // asks, so there is no crack. A bank takes the water there that is nearest its level; (#6024) where none is near, as
    // beside a wave's step, its own water there all the same, so no panel stands between the water and its bank.
    // sunk: set where the sheet goes down under the ground there (the water's outline on open ground).
    const auto cornerOf = [&](int i, int j, int k, uint8_t& sunk) {
        const int cx = i + kCx[k], cy = j + kCy[k];
        size_t col[4] = {};
        bool in[4] = {};
        int label[4] = { -1, -1, -1, -1 };
        for (int m = 0; m < 4; ++m) {
            const int a = cx - kCx[m], b = cy - kCy[m];
            if (!inside(a, b)) continue;
            in[m] = true;
            col[m] = (size_t)b * nx + a;
            if (part[col[m]] > 0) label[m] = m;
        }
        for (int m = 0; m < 4; ++m)
            for (int o = m + 1; o < 4; ++o) {
                if (label[m] < 0 || label[o] < 0 || label[m] == label[o] || !joined(col[m], col[o])) continue;
                const int from = label[o];
                for (int& l : label)
                    if (l == from) l = label[m];
            }
        const auto water = [&](int l, Vertex v, uint8_t& flag) {
            float sum = 0, z = 0, ground = 0, depth = 0, wet = 0;
            for (int m = 0; m < 4; ++m) {
                if (label[m] != l) continue;
                const size_t o = col[m];
                const s0snap::Column& c = s.col[o];
                const float w = part[o];
                sum += w;
                z += w * level[o];
                ground += w * out.ground[o];
                depth += w * std::max(0.0f, Wet(c) ? c.depthM + level[o] - surf[o] : level[o] - out.ground[o]);
                if (!Wet(c)) continue;
                v.velX += c.velX;
                v.velY += c.velY;
                ++wet;
            }
            v.z = z / sum;
            v.depth = depth / sum;
            if (wet > 0) { v.velX /= wet; v.velY /= wet; }
            ground /= sum;
            // The water's outline on open ground: where a dry column about level and under the water has no full share, the
            // corner goes down under the drawn ground, so the terrain cuts the edge. It goes all the way down where at most
            // half the columns here have water (a straight edge), less at an inner stair corner, which stays up.
            float fill = 0, at = 0;
            bool open = false;
            int n = 0;
            bool lip = false;
            for (int m = 0; m < 4; ++m) {
                if (!in[m]) continue;
                const size_t o = col[m];
                const bool mine = label[m] == l;
                bool run = !Wet(s.col[o]) && !film[o] && (!only || (*only)[o]) && !s.cutAt((int)(o % nx), (int)(o / nx)) &&
                           std::fabs(out.ground[o] - ground) <= kGroundJoinM && out.ground[o] < v.z && s.col[o].bedM <= v.z;
                for (int w = 0; run && w < 4; ++w)
                    if (label[w] == l && lipBetween(o, col[w])) run = false;
                if (!mine && !run) continue;
                lip = lip || (mine && lips[o]); // a lip's water meets its sheet: it stays up
                if (mine) fill += part[o];
                open = open || run || (mine && part[o] < 0.999f);
                at += out.ground[o];
                ++n;
            }
            if (lip || !open) return v;
            const float up = std::clamp(2.0f * fill / n - 1.0f, 0.0f, 1.0f);
            if (!(up < 1)) return v;
            const float under = at / n - kSinkM;
            v.z = std::min(v.z, under + up * (v.z - under));
            v.depth *= up;
            flag = 1;
            return v;
        };
        const size_t q = (size_t)j * nx + i;
        Vertex v;
        v.x = (cx + shift[(size_t)cy * (nx + 1) + cx].x) * s.cellM;
        v.y = (cy + shift[(size_t)cy * (nx + 1) + cx].y) * s.cellM;
        v.z = level[q];
        // A led point goes down with the ground, and on a slope no higher than kFloatM over it: an inner stair corner, which
        // stays up over its own columns, would float where it is drawn. Comes in with the fall, so nothing jumps.
        const size_t at = (size_t)cy * (nx + 1) + cx;
        const auto follow = [&](Vertex& w) {
            if (!(fall[at] < 0)) return;
            w.z += fall[at];
            w.z -= std::min(1.0f, -fall[at] / kFloatM) * std::max(0.0f, w.z - under[at] - 0.5f * kFloatM);
        };
        if (part[q] > 0) {
            Vertex w = water(label[k], v, sunk);
            follow(w);
            return w;
        }
        uint8_t bank = 0; // a bank's own square is never a fan
        Vertex best = v;
        float gap = kJoinM;
        bool near = false;
        for (int m = 0; m < 4; ++m) {
            if (label[m] != m) continue; // each water once
            Vertex w = water(m, v, bank);
            if (std::fabs(w.z - level[q]) <= gap) { gap = std::fabs(w.z - level[q]); follow(w); best = w; near = true; }
        }
        if (near) return best;
        const unsigned own = ownWater(i, j);
        gap = 1e9f;
        for (int m = 0; m < 4; ++m) {
            if (label[m] != m) continue;
            bool mine = false;
            for (int o = 0; o < 4; ++o)
                if (label[o] == m) {
                    const int a = (int)(col[o] % nx) - i + 1, b = (int)(col[o] / nx) - j + 1;
                    mine = mine || (own & (1u << (b * 3 + a))) != 0;
                }
            if (!mine) continue;
            Vertex w = water(m, v, bank);
            // Never up over the bank's ground (water on a dry wall's face), nor to a height the ground beside it does not hide
            // (water skin past a ledge).
            if (w.z > out.ground[q] || std::fabs(w.z - level[q]) > gap || !hidden(i, j, w.z)) continue;
            gap = std::fabs(w.z - level[q]);
            follow(w);
            best = w;
        }
        return best;
    };

    std::vector<Vertex> corner((size_t)nx * ny * 4); // column * 4 + corner
    std::vector<uint8_t> soft((size_t)nx * ny, 0); // 1: a water column with a corner under the ground
    std::vector<uint8_t> cornerSunk((size_t)nx * ny * 4, 0); // (#6471) sunk per corner, for the shaft-values dump only
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const size_t q = (size_t)j * nx + i;
            if (!out.drawn[q]) continue;
            uint8_t sunk = 0;
            for (int k = 0; k < 4; ++k) {
                corner[q * 4 + k] = cornerOf(i, j, k, sunk);
                if (dump) cornerSunk[q * 4 + k] = sunk;
            }
            soft[q] = sunk && part[q] > 0;
        }
    if (dump) {
        // (#6471) Print-only: footprint columns only, before the bend block moves any corner.
        const char* const side[4] = { "SW", "SE", "NW", "NE" };
        std::printf("shaft dump grab origin=%d %d centre=%d %d nx=%d ny=%d cellM=%.3f\n", originX, originY, ci, cj, nx, ny, (double)s.cellM);
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                if (!inFoot(i, j)) continue;
                const size_t q = (size_t)j * nx + i;
                const s0snap::Column& c = s.col[q];
                std::printf("shaft dump column %d %d ground=%.3f bedM=%.3f surfM=%.3f depthM=%.3f drawn=%d wet=%d walled=%d part=%.3f level=%.3f groundUm=%lld soft=%d\n",
                            i, j, (double)out.ground[q], (double)c.bedM, (double)c.surfM, (double)c.depthM,
                            (int)out.drawn[q], (int)Wet(c), (int)lips[q], (double)part[q], (double)level[q],
                            groundUm.empty() ? (long long)-1 : (long long)groundUm[q], (int)soft[q]);
                if (!out.drawn[q]) continue;
                float lo = corner[q * 4].z;
                for (int k = 1; k < 4; ++k) lo = std::min(lo, corner[q * 4 + k].z);
                for (int k = 0; k < 4; ++k) {
                    std::printf("  corner %d (%d, %d) x=%.3f y=%.3f z=%.3f sunk=%d %s%s%s\n", k, i + kCx[k], j + kCy[k],
                                (double)corner[q * 4 + k].x, (double)corner[q * 4 + k].y, (double)corner[q * 4 + k].z,
                                (int)cornerSunk[q * 4 + k], side[k],
                                kCy[k] == 1 ? " LEFT-WALL" : "", std::fabs(corner[q * 4 + k].z - lo) <= 0.001f ? " LOWER" : "");
                }
            }
    }

    std::vector<Vertex> cornerBeforeBend; // print-only (#6471): snapshot when dump, so the bend's effect is visible
    if (dump) cornerBeforeBend = corner;
    // (#6014) The water bends down to each lip: the corners up to kBendM upstream of it, by corner point, so that columns
    // sharing one keep it shared. Water at another level there (the pool below) stays.
    {
        struct Bend { float drop = 0, level = 0; int n = 0; };
        std::vector<Bend> bend((size_t)(nx + 1) * (ny + 1));
        for (const s0snap::Drop& d : s.drop) {
            if (!(d.q > 0 && d.lipDepthM > 0) || slope(d)) continue;
            const bool alongY = d.face == s0snap::kWest || d.face == s0snap::kEast;
            const int sign = d.face == s0snap::kEast || d.face == s0snap::kNorth ? 1 : -1;
            const int face = (alongY ? d.i : d.j) + (sign > 0 ? 1 : 0);
            for (int n = 0; n * s.cellM < fallstrands::kBendM; ++n) {
                const int across = face - sign * n;
                if (across < 0 || across > (alongY ? nx : ny)) break;
                for (int e = 0; e < 2; ++e) {
                    const int cx = alongY ? across : d.i + e, cy = alongY ? d.j + e : across;
                    Bend& b = bend[(size_t)cy * (nx + 1) + cx];
                    b.drop += fallstrands::LipBend(n * s.cellM, d.lipDepthM, s.cellM);
                    b.level += level[(size_t)d.j * nx + d.i];
                    ++b.n;
                }
            }
        }
        for (size_t q = 0; q < out.drawn.size(); ++q) {
            if (!out.drawn[q]) continue;
            for (int k = 0; k < 4; ++k) {
                const Bend& b = bend[(q / nx + kCy[k]) * (nx + 1) + q % nx + kCx[k]];
                Vertex& v = corner[q * 4 + k];
                if (b.n && std::fabs(v.z - b.level / b.n) <= kJoinM) v.z -= b.drop / b.n;
            }
        }
    }
    if (dump) {
        // Print-only: footprint columns only, the bend's effect on each corner.
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                if (!inFoot(i, j)) continue;
                const size_t q = (size_t)j * nx + i;
                if (!out.drawn[q] || !(part[q] > 0) || !Wet(s.col[q])) continue;
                bool any = false;
                for (int k = 0; k < 4; ++k)
                    if (cornerBeforeBend[q * 4 + k].z != corner[q * 4 + k].z) any = true;
                if (!any) continue;
                for (int k = 0; k < 4; ++k)
                    std::printf("shaft dump bend %d %d corner %d before=%.3f after=%.3f delta=%.3f\n", i, j, k,
                                (double)cornerBeforeBend[q * 4 + k].z, (double)corner[q * 4 + k].z,
                                (double)(corner[q * 4 + k].z - cornerBeforeBend[q * 4 + k].z));
            }
    }

    // Normals: the mean of the quads that meet at a corner at the same height.
    std::vector<Vector3> quad((size_t)nx * ny, Vector3{ 0, 0, 1 });
    for (size_t q = 0; q < quad.size(); ++q) {
        if (!out.drawn[q]) continue;
        const Vertex* c = &corner[q * 4];
        const float dx = (c[1].z + c[3].z - c[0].z - c[2].z) / (2 * s.cellM);
        const float dy = (c[2].z + c[3].z - c[0].z - c[1].z) / (2 * s.cellM);
        quad[q] = Vector3Normalize({ -dx, -dy, 1.0f });
    }
    // (#6024) A bank's square tipped from one water level to another, under the ground: it does not shade the water.
    const auto tipped = [&](size_t o) {
        if (part[o] > 0) return false;
        const Vertex* c = &corner[o * 4];
        const auto [lo, hi] = std::minmax({ c[0].z, c[1].z, c[2].z, c[3].z });
        return hi - lo > kJoinM;
    };
    const auto vertex = [&](size_t q, int k) { // corner k of column q, with its normal
        Vertex v = corner[q * 4 + k];
        const int cx = (int)(q % nx) + kCx[k], cy = (int)(q / nx) + kCy[k];
        Vector3 n{};
        for (int m = 0; m < 4; ++m) {
            const int a = cx - kCx[m], b = cy - kCy[m];
            if (!inside(a, b)) continue;
            const size_t o = (size_t)b * nx + a;
            if (out.drawn[o] && (o == q || !tipped(o)) && std::fabs(corner[o * 4 + m].z - v.z) < 1e-3f) n = Vector3Add(n, quad[o]);
        }
        n = Vector3Normalize(n);
        v.nx = n.x; v.ny = n.y; v.nz = n.z;
        return v;
    };

    const auto mid = [](Vertex a, const Vertex& b) {
        for (auto f : { &Vertex::x, &Vertex::y, &Vertex::z, &Vertex::nx, &Vertex::ny, &Vertex::nz, &Vertex::depth, &Vertex::velX,
                        &Vertex::velY, &Vertex::velZ })
            a.*f = 0.5f * (a.*f + b.*f);
        return a;
    };
    // The middle of a soft column (always a wet one): its own water, in the middle of its corners; running, at the column's
    // middle, as corners drawn off their places would move a thin front's 2 cm line with them (#6025). Only water running
    // on into open ground: else the outline folds back where it runs away from its front or along it.
    const auto centre = [&](size_t q) {
        const s0snap::Column& c = s.col[q];
        Vertex v;
        for (int k = 0; k < 4; ++k) {
            v.x += 0.25f * corner[q * 4 + k].x;
            v.y += 0.25f * corner[q * 4 + k].y;
        }
        const float running = onward[q] * onward[q]; // squared: at part speed its corners are only part of the way too
        v.x += running * (((float)(q % nx) + 0.5f) * s.cellM - v.x);
        v.y += running * (((float)(q / nx) + 0.5f) * s.cellM - v.y);
        v.nx = quad[q].x; v.ny = quad[q].y; v.nz = quad[q].z;
        v.z = level[q];
        v.depth = std::max(0.0f, c.depthM + level[q] - surf[q]);
        v.velX = c.velX;
        v.velY = c.velY;
        return v;
    };

    std::vector<uint32_t> dumpDropped((size_t)nx * ny, 0); // print-only (#6471): dropped triangles per column
    // A drawn column's square. A soft one is eight triangles round its middle, so the terrain cuts the water's edge inside
    // the column, farther out the more water it has, and a narrow water keeps a middle above the ground.
    const auto addTop = [&](int i, int j) {
        constexpr int ring[4] = { 0, 1, 3, 2 };
        constexpr int di[4] = { 0, 1, 0, -1 }, dj[4] = { -1, 0, 1, 0 }; // beyond side r: ring[r] to ring[r + 1]
        const size_t q = (size_t)j * nx + i;
        Vertex p[8]; // corner, side's middle, ...
        for (int r = 0; r < 4; ++r) p[2 * r] = vertex(q, ring[r]);
        // (#6340) A triangle under the ground at all three corners is not drawn. A corner's ground is the mean of the columns
        // round it, at most the column's own: a narrow water between high banks still shows in its middle.
        float ground[8];
        for (int r = 0; r < 4; ++r) {
            const int cx = i + kCx[ring[r]], cy = j + kCy[ring[r]];
            float sum = 0;
            int n = 0;
            for (int m = 0; m < 4; ++m) {
                const int a = cx - kCx[m], b = cy - kCy[m];
                if (!inside(a, b)) continue;
                sum += out.ground[(size_t)b * nx + a];
                ++n;
            }
            ground[2 * r] = sum / n;
        }
        for (int r = 0; r < 4; ++r) ground[2 * r + 1] = 0.5f * (ground[2 * r] + ground[(2 * r + 2) % 8]);
        for (float& g : ground) g = std::min(g, out.ground[q]);
        const auto triangle = [&](const Vertex& a, float ga, const Vertex& b, float gb, const Vertex& d, float gd) {
            if (a.z < ga && b.z < gb && d.z < gd) { if (dump) ++dumpDropped[q]; return; }
            for (const Vertex* v : { &a, &b, &d }) out.verts.push_back(*v);
        };
        if (!soft[q]) {
            triangle(p[0], ground[0], p[2], ground[2], p[4], ground[4]);
            triangle(p[0], ground[0], p[4], ground[4], p[6], ground[6]);
            return;
        }
        const Vertex c = centre(q);
        for (int r = 0; r < 4; ++r) {
            const Vertex &a = p[2 * r], &b = p[(2 * r + 2) % 8];
            Vertex& side = p[2 * r + 1];
            side = mid(a, b);
            if (!inside(i + di[r], j + dj[r])) continue;
            const size_t o = (size_t)(j + dj[r]) * nx + i + di[r];
            // Two soft columns of one water, sharing both corners: the side between them is their water, not its corners'.
            if (!soft[o] || !joined(q, o)) continue;
            const auto shared = [&](const Vertex& v) {
                for (int k = 0; k < 4; ++k) {
                    const Vertex& w = corner[o * 4 + k];
                    if (w.x == v.x && w.y == v.y) return std::fabs(w.z - v.z) < 1e-3f;
                }
                return false;
            };
            if (!shared(a) || !shared(b)) continue;
            const Vertex m = mid(c, centre(o));
            const float full = std::min(part[q], part[o]); // little while one has only begun: no ridge as it gets wet
            side.z += full * (m.z - side.z);
            side.depth += full * (m.depth - side.depth);
        }
        for (int t = 0; t < 8; ++t)
            triangle(c, out.ground[q], p[t], ground[t], p[(t + 1) % 8], ground[(t + 1) % 8]);
    };

    // (#6014) The water hanging from the lips: per top lip column, its strip of each sheet from the lip to the foot, with
    // the river's depth and speed at the lip, then running down the sheet ever faster.
    std::set<uint32_t> hung;
    std::vector<std::pair<size_t, std::pair<const fallstrands::Sheet*, int>>> aprons; // column, its sheet and face
    if (sheets)
        for (const fallstrands::Sheet& sh : *sheets) {
            hung.insert(sh.lips.begin(), sh.lips.end());
            if (sh.covered) continue; // (#6033) nor a wall there: the long sheet hangs from the same lip
            for (int k = 0; k < sh.faces; ++k)
                aprons.push_back({ (size_t)sh.lipColumn[k].second * nx + sh.lipColumn[k].first, { &sh, k } });
        }
    const auto addApron = [&](const fallstrands::Sheet& sh, int k) {
        const int w = sh.faces + 1;
        const auto at = [&](int r, int e) {
            const size_t q = (size_t)r * w + e;
            Vertex v;
            v.x = sh.v[q].x; v.y = sh.v[q].y; v.z = sh.v[q].z;
            v.nx = sh.n[q].x; v.ny = sh.n[q].y; v.nz = sh.n[q].z;
            v.depth = sh.depth[e];
            v.velX = sh.velX[e];
            v.velY = sh.velY[e];
            // (#6014) in from the sheet's sides, from nothing at the lip (the river's corners)
            const float t = std::clamp(sh.fallen[q] / fallstrands::kSideCutFromM, 0.0f, 1.0f);
            const float in = std::min(fallstrands::SideCutM(sh.widthM) * t * t * (3 - 2 * t), 0.45f * sh.widthM);
            const bool acrossY = sh.face == s0snap::kWest || sh.face == s0snap::kEast;
            const fallstrands::Vertex &first = sh.v[(size_t)r * w], &last = sh.v[(size_t)r * w + sh.faces];
            float& along = acrossY ? v.y : v.x;
            along = std::clamp(along, (acrossY ? first.y : first.x) + in, (acrossY ? last.y : last.x) - in);
            // (#6033) trial: the run past the lip comes to nothing at the sides, where the streams are too thin to hide it:
            // it stood out into the air as a tongue and a flat triangle, and cast a contact shadow on the rock
            if (fallstrands::TrialSheet(sh)) {
                const float keep = std::min(1.0f, std::min(e, sh.faces - e) / fallstrands::kTrialApronEndColumns);
                const fallstrands::Vertex& lip = sh.v[(size_t)w + e];
                v.x = lip.x + keep * (v.x - lip.x);
                v.y = lip.y + keep * (v.y - lip.y);
                v.z = lip.z + keep * (v.z - lip.z);
            }
            if (r == 1) return v; // as the surface's corners there
            const fallstrands::Vertex &a = sh.v[q - w], &b = sh.v[q];
            const float len = std::sqrt((b.x - a.x) * (b.x - a.x) + (b.y - a.y) * (b.y - a.y) + (b.z - a.z) * (b.z - a.z));
            if (!(len > 0)) return v;
            const float speed = std::sqrt(v.velX * v.velX + v.velY * v.velY + 2 * 9.81f * sh.fallen[q]);
            v.velX = speed * (b.x - a.x) / len;
            v.velY = speed * (b.y - a.y) / len;
            v.velZ = speed * (b.z - a.z) / len;
            return v;
        };
        const auto quad = [&](const Vertex& a, const Vertex& b, const Vertex& c, const Vertex& d) {
            for (const Vertex& v : { a, b, c, a, c, d }) out.verts.push_back(v);
        };
        const bool alongY = sh.face == s0snap::kWest || sh.face == s0snap::kEast;
        const int sign = sh.face == s0snap::kEast || sh.face == s0snap::kNorth ? 1 : -1;
        const int ci = sh.lipColumn[k].first, cj = sh.lipColumn[k].second;
        // A sheet's edge between two lips a column apart lies between their faces: the water starts on this column's own.
        const float face = ((alongY ? ci : cj) + (sign > 0 ? 1 : 0)) * s.cellM;
        const Vertex lip[2] = { at(1, k), at(1, k + 1) };
        Vertex own[2] = { lip[0], lip[1] };
        bool gap = false;
        for (Vertex& v : own) {
            float& flow = alongY ? v.x : v.y;
            if (!(sign * (flow - face) > 1e-3f)) continue;
            flow = face;
            v.nx = v.ny = 0;
            v.nz = 1;
            gap = true;
        }
        if (gap) quad(own[0], own[1], lip[1], lip[0]);
        // Where the path runs level over a drawn column (from an upper landing to a lower lip), that water is drawn already.
        const auto onWater = [&](const Vertex& v) {
            const float flow = (alongY ? v.x : v.y) / s.cellM;
            for (int c = (int)std::ceil(flow) - 1; c <= (int)std::floor(flow); ++c) { // both sides of a column's edge
                const int i = alongY ? c : ci, j = alongY ? cj : c;
                if (inside(i, j) && out.drawn[(size_t)j * nx + i] && std::fabs(v.z - level[(size_t)j * nx + i]) <= kJoinM)
                    return true;
            }
            return false;
        };
        const auto flat = [](const Vertex& a, const Vertex& b) { return std::fabs(b.z - a.z) < std::hypot(b.x - a.x, b.y - a.y); };
        for (int r = 1; r < fallstrands::kRows; ++r) {
            if (fallstrands::TrialSheet(sh) && sh.fallen[(size_t)r * w + k] >= fallstrands::kTrialApronM) continue; // (#6033)
            const Vertex a = at(r, k), b = at(r, k + 1), c = at(r + 1, k + 1), d = at(r + 1, k);
            if (flat(a, d) && flat(b, c) && onWater(a) && onWater(b) && onWater(c) && onWater(d)) continue;
            quad(a, b, c, d);
        }
    };

    // Walls: neighbours average different columns round a shared corner, so their edges can part there, not only at a step.
    std::set<std::tuple<int, int, int>> falls;
    for (const s0snap::Drop& d : s.drop)
        if (d.q > 0 && d.lipDepthM > 0 && !slope(d)) falls.insert({ d.i, d.j, d.face });
    // Per face (s0snap::Face): the neighbour's step, this column's two corners with its outside on their right, and the
    // neighbour's corners at the same two places.
    constexpr struct { int di, dj, a, b, na, nb; } kFaces[4] = { { -1, 0, 2, 0, 3, 1 }, { 1, 0, 1, 3, 0, 2 },
                                                                { 0, -1, 0, 1, 2, 3 }, { 0, 1, 3, 2, 1, 0 } };
    const auto addWalls = [&](int i, int j) {
        const size_t q = (size_t)j * nx + i;
        int n = 0;
        for (int f = 0; f < 4; ++f) {
            const auto& face = kFaces[f];
            if (!inside(i + face.di, j + face.dj)) continue;
            const size_t o = (size_t)(j + face.dj) * nx + i + face.di;
            const bool fall = falls.count({ i, j, f }) > 0 || (film[o] && out.ground[o] < level[q]);
            if (!out.drawn[o] && !fall) continue;
            // (#6074) A dry column whose ground stands over this water: the bank meets it, and nothing falls into it.
            if (!fall && !Wet(s.col[o]) && out.ground[o] >= level[q]) continue;
            if (hung.count(fallstrands::LipKey(i, j, f))) continue; // (#6014) its water hangs down the sheet instead
            const Vertex top[2] = { corner[q * 4 + face.a], corner[q * 4 + face.b] };
            float low[2] = { out.ground[q], out.ground[q] };
            if (out.drawn[o]) { low[0] = corner[o * 4 + face.na].z; low[1] = corner[o * 4 + face.nb].z; }
            if (fall) for (float& z : low) z = std::max(z, out.ground[q]);
            if (top[0].z - low[0] < 1e-3f && top[1].z - low[1] < 1e-3f) continue; // the other side draws it, or none
            Vertex v[4] = { top[0], top[1], top[0], top[1] };
            for (int k = 0; k < 2; ++k) v[2 + k].z = std::min(top[k].z, low[k]);
            for (Vertex& w : v) { w.nx = (float)face.di; w.ny = (float)face.dj; w.nz = 0; }
            const auto quad = [&](const Vertex (&w)[4]) {
                for (int k : { 2, 3, 1, 2, 1, 0 }) out.verts.push_back(w[k]);
                ++n;
            };
            // Over a cut column's side, or a side shared with one: only where both have water there.
            uint16_t open = 0xffff;
            if (const s0snap::CutColumn* c = s.cutAt(i, j); c && !(level[q] > c->topM)) open = SideBits(*c, f);
            if (const s0snap::CutColumn* c = s.cutAt(i + face.di, j + face.dj); c && !(level[q] > c->topM)) open &= SideBits(*c, f ^ 1);
            if (open == 0xffff) { quad(v); continue; }
            const bool alongY = face.di != 0;
            const float u0 = alongY ? top[0].y : top[0].x, u1 = alongY ? top[1].y : top[1].x;
            if (u0 == u1) continue;
            Runs(open, [&](float a, float b) {
                const float from = ((alongY ? j : i) + a) * s.cellM, to = ((alongY ? j : i) + b) * s.cellM;
                float t0 = std::clamp((from - u0) / (u1 - u0), 0.0f, 1.0f), t1 = std::clamp((to - u0) / (u1 - u0), 0.0f, 1.0f);
                if (t0 > t1) std::swap(t0, t1);
                if (!(t1 > t0)) return;
                const Vertex w[4] = { Lerp(v[0], v[1], t0), Lerp(v[0], v[1], t1), Lerp(v[2], v[3], t0), Lerp(v[2], v[3], t1) };
                quad(w);
            });
        }
        return n;
    };

    const auto tileOf = [](int c) { return c >= 0 ? c / kTile : -((-c + kTile - 1) / kTile); };
    for (int tj = tileOf(originY) * kTile - originY; tj < ny; tj += kTile)
        for (int ti = tileOf(originX) * kTile - originX; ti < nx; ti += kTile) {
            Mesh::Tile t;
            t.tx = tileOf(originX + ti);
            t.ty = tileOf(originY + tj);
            t.first = (int)out.verts.size();
            const auto each = [&](const auto& add) {
                for (int j = std::max(0, tj); j < std::min(ny, tj + kTile); ++j)
                    for (int i = std::max(0, ti); i < std::min(nx, ti + kTile); ++i) add(i, j, (size_t)j * nx + i);
            };
            int columns = 0; // with a top
            each([&](int i, int j, size_t q) {
                if (only && !(*only)[q]) return;
                const size_t before = out.verts.size();
                if (out.drawn[q]) {
                    addTop(i, j);
                    if (const s0snap::CutColumn* c = s.cutAt(i, j); c && !(level[q] > c->topM)) {
                        ClipTop(out.verts, before, *c, i, j, s.cellM);
                        t.clipped = true;
                    }
                }
                for (const auto& [column, strip] : aprons)
                    if (column == q) addApron(*strip.first, strip.second);
                if (out.verts.size() == before) return;
                ++columns;
                t.x += (i + 0.5f) * s.cellM;
                t.y += (j + 0.5f) * s.cellM;
                t.z += out.drawn[q] ? level[q] : out.verts.back().z;
            });
            if (!columns) continue;
            t.top = (int)out.verts.size() - t.first;
            each([&](int i, int j, size_t q) { if (out.drawn[q] && (!only || (*only)[q])) t.walls += addWalls(i, j); });
            t.x /= columns; t.y /= columns; t.z /= columns;
            out.walls += t.walls;
            out.tiles.push_back(t);
        }
    if (dump) {
        // Print-only: dropped triangles, footprint columns only.
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                if (!inFoot(i, j)) continue;
                const size_t q = (size_t)j * nx + i;
                if (!out.drawn[q] || !(part[q] > 0) || !Wet(s.col[q]) || !(dumpDropped[q] > 0)) continue;
                std::printf("shaft dump dropped %d %d %u\n", i, j, (unsigned)dumpDropped[q]);
            }
        std::printf("shaft dump tris\n");
        for (size_t v = 0; v + 2 < out.verts.size(); v += 3) {
            const Vertex& a = out.verts[v];
            const Vertex& b = out.verts[v + 1];
            const Vertex& c = out.verts[v + 2];
            const float cx = (a.x + b.x + c.x) / 3.0f, cy = (a.y + b.y + c.y) / 3.0f;
            if (cx < (ci - 3) * s.cellM || cx >= (ci + 4) * s.cellM) continue;
            if (cy < (cj - 3) * s.cellM || cy >= (cj + 4) * s.cellM) continue;
            std::printf("shaft dump tri %.3f %.3f %.3f | %.3f %.3f %.3f | %.3f %.3f %.3f\n",
                        (double)a.x, (double)a.y, (double)a.z, (double)b.x, (double)b.y, (double)b.z,
                        (double)c.x, (double)c.y, (double)c.z);
        }
    }
    AddCellars(out, s, groundUm.empty() ? std::vector<std::pair<size_t, float>>{} : underRoof, only, originX, originY);
    for (const auto& [q, drawn] : underRoof) out.ground[q] = drawn;
    if (dump) gDumpShaftGrab = false;
    return out;
}

int MergeFlat(Mesh& m, const s0snap::Snapshot& s) {
    constexpr int kSide = kTile + 1;
    struct Flat {
        std::array<int, kSide * kSide> at; // the vertex at each corner point of the tile, -1: none
        int x0 = 0, y0 = 0;                // the tile's corner, box columns
        float z = 0;
    };
    const float cell = s.cellM;
    std::map<std::pair<int, int>, Flat> flat; // by region tile
    for (const Mesh::Tile& t : m.tiles) {
        if (t.walls || t.clipped || t.top != kTile * kTile * 6) continue; // all columns, all plain squares
        Flat f;
        f.at.fill(-1);
        const Vertex& a = m.verts[t.first];
        f.z = a.z;
        float x0 = 1e9f, y0 = 1e9f;
        for (int k = t.first; k < t.first + t.top; ++k) { x0 = std::min(x0, m.verts[k].x); y0 = std::min(y0, m.verts[k].y); }
        f.x0 = (int)std::lround(x0 / cell);
        f.y0 = (int)std::lround(y0 / cell);
        bool ok = true;
        for (int k = t.first; ok && k < t.first + t.top; ++k) {
            const Vertex& v = m.verts[k];
            const float u = v.x / cell - f.x0, w = v.y / cell - f.y0;
            const int i = (int)std::lround(u), j = (int)std::lround(w);
            ok = i >= 0 && j >= 0 && i < kSide && j < kSide && std::fabs(u - i) < 1e-4f && std::fabs(w - j) < 1e-4f &&
                 std::fabs(v.z - f.z) < 1e-3f && v.nz > 0.9999f && std::fabs(v.depth - a.depth) <= kFlatDepthM &&
                 (std::min(v.depth, a.depth) >= kShownFullM || std::fabs(v.depth - a.depth) < 1e-3f) && // (#6340) its fade
                 std::hypot(v.velX, v.velY) <= kStillMps && v.velZ == 0;
            if (ok) f.at[(size_t)j * kSide + i] = k;
        }
        for (int e = 0; ok && e < kSide; ++e) // its outline is whole
            ok = f.at[e] >= 0 && f.at[(size_t)kTile * kSide + e] >= 0 && f.at[(size_t)e * kSide] >= 0 && f.at[(size_t)e * kSide + kTile] >= 0;
        if (ok) flat.emplace(std::pair{ t.tx, t.ty }, f);
    }
    if (flat.empty()) return 0;

    std::vector<Vertex> verts;
    verts.reserve(m.verts.size());
    for (Mesh::Tile& t : m.tiles) {
        const int first = (int)verts.size();
        const auto found = flat.find({ t.tx, t.ty });
        if (found == flat.end()) {
            verts.insert(verts.end(), m.verts.begin() + t.first, m.verts.begin() + t.first + t.top + t.walls * 6);
            t.first = first;
            continue;
        }
        const Flat& f = found->second;
        const auto corner = [&](int i, int j) { return m.verts[f.at[(size_t)j * kSide + i]]; };
        // The outline, counter-clockwise: each side's ends, and its column corners too unless the tile beyond is one quad.
        constexpr int sx[4] = { 0, 1, 0, -1 }, sy[4] = { -1, 0, 1, 0 };
        std::vector<Vertex> ring;
        bool quad = true;
        for (int side = 0; side < 4; ++side) {
            const auto o = flat.find({ t.tx + sx[side], t.ty + sy[side] });
            const bool whole = o != flat.end() && std::fabs(o->second.z - f.z) < 1e-3f;
            quad = quad && whole;
            for (int e = 0; e < kTile; e += whole ? kTile : 1)
                ring.push_back(side == 0 ? corner(e, 0) : side == 1 ? corner(kTile, e)
                               : side == 2 ? corner(kTile - e, kTile) : corner(0, kTile - e));
        }
        if (quad) {
            for (const int k : { 0, 1, 2, 0, 2, 3 }) verts.push_back(ring[k]);
        } else {
            Vertex c = ring[0];
            c.x = (f.x0 + 0.5f * kTile) * cell;
            c.y = (f.y0 + 0.5f * kTile) * cell;
            for (size_t k = 0; k < ring.size(); ++k)
                for (const Vertex& v : { c, ring[k], ring[(k + 1) % ring.size()] }) verts.push_back(v);
        }
        t.first = first;
        t.top = (int)verts.size() - first;
    }
    m.verts = std::move(verts);
    return (int)flat.size();
}

Mesh Build(const Source& src, const std::vector<fallstrands::Sheet>* sheets) {
    static const std::vector<int64_t> none;
    return Build(*src.snap, src.groundUm ? *src.groundUm : none, src.loaded, sheets);
}

std::vector<uint8_t> Covered(const std::vector<uint8_t>* loaded, int nx, int ny) {
    std::vector<uint8_t> out((size_t)nx * ny, 0);
    for (int j = 1; j < ny - 1; ++j)
        for (int i = 1; i < nx - 1; ++i) {
            const size_t q = (size_t)j * nx + i;
            out[q] = !loaded || (*loaded)[q];
        }
    return out;
}

Source SpotSource() {
    static const s0spot::Spot* last = nullptr;
    static uint64_t generation = 0;
    const s0spot::Spot* spot = s0spot::Active();
    if (spot != last) { last = spot; ++generation; }
    Source src;
    if (!spot) return src;
    const s0spot::Inputs& in = spot->inputs();
    src.snap = &spot->snapshot();
    src.groundUm = &in.groundUm;
    src.radius = in.radius;
    src.floorRadius = in.floorRadius;
    src.east = in.east; src.north = in.north; src.up = in.up;
    src.originX = -0.5 * src.snap->nx * src.snap->cellM;
    src.originY = -0.5 * src.snap->ny * src.snap->cellM;
    src.tick = src.snap->tick;
    src.generation = generation;
    return src;
}

fallstrands::GroundAt DrawnGround(const Source& frame, std::shared_ptr<const PlanetField> field,
                                  std::shared_ptr<const TerrainDeltas> edits) {
    return [frame, field, edits](float x, float y, float zLo, float zHi) {
        const Vector3 dir = Vector3Normalize(Local(frame, x, y, 0.0f).toFloat());
        const float elev = field->elevation(dir, 0.0f);
        const auto solid = [&](float z) {
            const float d = frame.floorRadius + z;
            const Vector3 p = Vector3Scale(dir, d);
            const float base = field->densityInColumn(p, d, elev, 0.0f, nullptr);
            return (edits ? base + edits->sample(p) : base) >= ISO_LEVEL;
        };
        float hi = zHi, lo = zHi;
        if (solid(hi)) return zHi;
        while (lo > zLo) {
            lo = std::max(zLo, hi - fallstrands::kProfileStepM);
            if (solid(lo)) break;
            if (lo <= zLo) return zLo;
            hi = lo;
        }
        for (int k = 0; k < 5; ++k) { const float m = 0.5f * (lo + hi); (solid(m) ? lo : hi) = m; }
        return lo;
    };
}

void RoofTops(s0snap::Snapshot& s, const fallstrands::GroundAt& ground) {
    for (s0snap::CellarColumn& c : s.cellar) {
        const float bed = s.col[(size_t)c.j * s.nx + c.i].bedM;
        const float lo = std::max(bed - 1.5f, c.bedM + 0.25f), hi = bed + 1.5f; // over the cellar's floor
        const float top = ground((c.i + 0.5f) * s.cellM, (c.j + 0.5f) * s.cellM, lo, hi);
        c.roofM = top > lo && top < hi ? top : NAN;
    }
}

void FillWindow(const s0world::View& v, s0snap::Snapshot& out) {
    const s0snap::Snapshot& s = *v.now;
    out.tick = s.tick;
    out.nx = s.nx;
    out.ny = s.ny;
    out.nz = s.nz;
    out.cellM = s.cellM;
    out.col = s.col;
    out.cut = s.cut;
    out.cellar = s.cellar;
    out.drop = s.drop;
    const bool ground = v.groundUm && v.groundUm->size() == out.col.size();
    for (size_t q = 0; q < out.col.size(); ++q) {
        s0snap::Column& c = out.col[q];
        c.box = -1; // the pass reads no cells, and they are not copied
        if (v.loaded && !(*v.loaded)[q]) { // walled: the snapshot's bed is the top of the layers
            c = s0snap::Column{};
            c.bedM = ground ? (float)(*v.groundUm)[q] * 1e-6f : 0.0f;
            continue;
        }
        const float deep = v.counted ? (float)(*v.counted)[q] * 1e-6f : 0.0f;
        if (deep <= 0) continue;
        const float under = v.under ? std::max(deep, (float)(*v.under)[q] * 1e-6f) : deep;
        if (c.depthM <= 0) c.surfM = c.bedM - under + deep; // a part-filled pit: from its true bed up
        c.depthM = std::max(c.depthM, 0.0f) + deep;
        c.bedM = c.surfM - c.depthM;
    }
}

DVec3 Local(const Source& src, float bx, float by, float bz) {
    const double x = ((double)bx + src.originX) / src.radius;
    const double y = ((double)by + src.originY) / src.radius;
    const double dx = src.up.x + src.east.x * x + src.north.x * y;
    const double dy = src.up.y + src.east.y * x + src.north.y * y;
    const double dz = src.up.z + src.east.z * x + src.north.z * y;
    const double k = ((double)src.floorRadius + bz) / std::sqrt(dx * dx + dy * dy + dz * dz);
    return DVec3(dx, dy, dz) * k;
}

std::vector<float> Floor(const s0snap::Snapshot& s, const Mesh& m, const std::vector<uint8_t>* loaded) {
    std::vector<float> floor((size_t)kMaxColumns * kMaxColumns, 1e9f);
    for (int j = 0; j < std::min(s.ny, kMaxColumns); ++j)
        for (int i = 0; i < std::min(s.nx, kMaxColumns); ++i) {
            const size_t q = (size_t)j * s.nx + i;
            if (!loaded || (*loaded)[q]) floor[(size_t)j * kMaxColumns + i] = m.ground[q] - 0.5f;
        }
    return floor;
}

std::vector<float> EdgeSpeeds(const s0snap::Snapshot& s, const std::vector<uint8_t>* loaded) {
    // over the columns kIn0 to kIn1 in from the edge (past the slowed ones), and kAlong to each side along it
    constexpr int kIn0 = 8, kIn1 = 20, kAlong = 2;
    // past the sampled texels the weight stays 1 for kPlateau columns and is 0 kFeather further on
    constexpr int kPlateau = 24, kFeather = 48;
    std::vector<float> out((size_t)kMaxColumns * 8, 0.0f);
    for (int side = 0; side < 4; ++side) {
        const int n = std::min(side < 2 ? s.ny : s.nx, kMaxColumns), depth = side < 2 ? s.nx : s.ny;
        for (int p = 0; p < n; ++p) {
            float sum = 0;
            int count = 0;
            for (int a = std::max(0, p - kAlong); a <= std::min(n - 1, p + kAlong); ++a)
                for (int in = kIn0; in <= std::min(kIn1, depth - 1); ++in) {
                    const int far = depth - 1 - in;
                    const int i = side == 0 ? in : side == 1 ? far : a, j = side == 2 ? in : side == 3 ? far : a;
                    const size_t q = (size_t)j * s.nx + i;
                    const s0snap::Column& c = s.col[q];
                    if (!(c.depthM > 0.05f) || (loaded && !(*loaded)[q])) continue;
                    sum += std::sqrt(c.velX * c.velX + c.velY * c.velY);
                    ++count;
                }
            if (count) {
                out[(size_t)side * kMaxColumns + p] = sum / (float)count;
                out[(size_t)(side + 4) * kMaxColumns + p] = 1.0f;
            }
        }
        // the gaps: the speed runs from one sampled texel to the next, the weight falls with the distance to the nearest
        float* speed = out.data() + (size_t)side * kMaxColumns;
        float* weight = speed + (size_t)4 * kMaxColumns;
        std::vector<int> at;
        for (int p = 0; p < n; ++p)
            if (weight[p] == 1.0f) at.push_back(p);
        if (at.empty()) continue;
        for (size_t next = 0, p = 0; p < (size_t)n; ++p) {
            while (next < at.size() && at[next] < (int)p) ++next;
            const int hi = next < at.size() ? at[next] : at.back(), lo = next > 0 ? at[next - 1] : hi;
            if (hi == (int)p) continue;
            const float t = hi > lo ? std::clamp((float)((int)p - lo) / (float)(hi - lo), 0.0f, 1.0f) : 0.0f;
            speed[p] = speed[lo] + (speed[hi] - speed[lo]) * t;
            const int dist = std::min(std::abs((int)p - lo), std::abs(hi - (int)p));
            const float f = std::clamp((float)(dist - kPlateau) / (float)kFeather, 0.0f, 1.0f);
            weight[p] = 1.0f - f * f * (3.0f - 2.0f * f);
        }
    }
    return out;
}

// ---- GL ----
namespace {

::Mesh gMesh{};                      // buffers of gRoom vertices, of which vertexCount are drawn
int gRoom = 0;
std::vector<Mesh::Tile> gTiles;
std::vector<Vector3> gMiddle;        // of each tile, from the anchor, body-local
unsigned int gFloor = 0;             // the texture Floor fills
constexpr int kFloorUnit = 19;       // past the height surface's tiles and the light grid (18)
unsigned int gEdge = 0;              // (#6196) the texture EdgeSpeeds fills
constexpr int kEdgeUnit = 20;
void SetEdge(unsigned int& tex, const std::vector<float>& edge) {
    if (!tex) tex = rlLoadTexture(edge.data(), kMaxColumns, 8, RL_PIXELFORMAT_UNCOMPRESSED_R32, 1);
    else rlUpdateTexture(tex, 0, 0, kMaxColumns, 8, RL_PIXELFORMAT_UNCOMPRESSED_R32, edge.data());
}
// (#6036) where falls land, a texture per column for water.fs
constexpr int kFoamUnit = 21, kFallUnit = 22;
unsigned int gFallTex = 0;
fallfoam::Field gFoam;
unsigned int gFoamTex = 0;
Source gFoamAt; // the frame of the field's last update

void UpdateFoam(const Source& src) {
    if (gWaterFoam != 2) return; // no CPU pass and no upload when foam is off
    rlActiveTextureSlot(kFoamUnit); // uploads below must bind on the foam unit, not kEdgeUnit
    if (!src.snap) return;
    const bool changed = gFoam.Update(src);
    gFoamAt = src;
    if (!gFoamTex) {
        gFoamTex = rlLoadTexture(gFoam.bytes(), fallfoam::kSide, fallfoam::kSide, RL_PIXELFORMAT_UNCOMPRESSED_GRAYSCALE, 1);
        rlTextureParameters(gFoamTex, RL_TEXTURE_MIN_FILTER, RL_TEXTURE_FILTER_LINEAR);
        rlTextureParameters(gFoamTex, RL_TEXTURE_MAG_FILTER, RL_TEXTURE_FILTER_LINEAR);
        gFallTex = rlLoadTexture(gFoam.fallBytes(), fallfoam::kSide, fallfoam::kSide, RL_PIXELFORMAT_UNCOMPRESSED_R8G8B8, 1);
        rlTextureParameters(gFallTex, RL_TEXTURE_MIN_FILTER, RL_TEXTURE_FILTER_LINEAR);
        rlTextureParameters(gFallTex, RL_TEXTURE_MAG_FILTER, RL_TEXTURE_FILTER_LINEAR);
    } else if (changed) {
        rlUpdateTexture(gFallTex, 0, 0, fallfoam::kSide, fallfoam::kSide, RL_PIXELFORMAT_UNCOMPRESSED_R8G8B8, gFoam.fallBytes());
        rlUpdateTexture(gFoamTex, 0, 0, fallfoam::kSide, fallfoam::kSide, RL_PIXELFORMAT_UNCOMPRESSED_GRAYSCALE, gFoam.bytes());
    }
}
uint64_t gGeneration = 0; // of the source whose tick gMesh holds
int64_t gTick = -1;
bool gGround = false;     // whether that source had the drawn ground (it can arrive without a tick)
WindowStats gStats;
bool gWindowDrawn = false; // in this frame
bool gWindowWorked = false; // this frame's copy or upload is done

DVec3 Anchor(const Source& src) { return DVec3(src.up.x, src.up.y, src.up.z) * (double)src.floorRadius; }

// The mesh as water.vs reads it, from the anchor, body-local.
struct Buffers {
    std::vector<float> pos, normal, uv;
    std::vector<unsigned char> color;
};

Buffers Pack(const Source& src, const Mesh& m) {
    const DVec3 anchor = Anchor(src);
    Buffers b;
    for (const Vertex& v : m.verts) {
        const Vector3 p = (Local(src, v.x, v.y, v.z) - anchor).toFloat();
        const Vector3 n = Vector3Add(Vector3Add(Vector3Scale(src.east, v.nx), Vector3Scale(src.north, v.ny)), Vector3Scale(src.up, v.nz));
        const Vector3 flow = Vector3Add(Vector3Add(Vector3Scale(src.east, v.velX), Vector3Scale(src.north, v.velY)),
                                        Vector3Scale(src.up, v.velZ));
        const float speed = Vector3Length(flow);
        const Vector3 dir = speed > 0.01f ? Vector3Scale(flow, 1.0f / speed) : Vector3{ 0, 0, 0 };
        b.pos.insert(b.pos.end(), { p.x, p.y, p.z });
        b.normal.insert(b.normal.end(), { n.x, n.y, n.z });
        // water.vs: the depth, and kind 0 (water) with S0's flag (#6340); 16 more: under a roof (#6427, fragShut)
        b.uv.insert(b.uv.end(), { v.depth, v.under > 0 ? 16.5f : 0.5f });
        for (float c : { dir.x, dir.y, dir.z }) b.color.push_back((unsigned char)std::lround((c * 0.5f + 0.5f) * 255.0f));
        b.color.push_back((unsigned char)std::lround(std::min(1.0f, speed > 0.01f ? speed / 4.0f : 0.0f) * 255.0f));
    }
    return b;
}

// ---- (#5985) the window: built on a worker, uploaded by tile ----

using TileKey = std::pair<int, int>; // Mesh::Tile's tx, ty

// The window's published snapshot, copied on the main thread (its buffers are the step runner's and are written again).
struct Input {
    s0snap::Snapshot raw; // no boxes
    std::vector<uint8_t> loaded;
    std::vector<int64_t> counted, under, ground;
    Source frame; // snap, groundUm and loaded unset
    int originX = 0, originY = 0;
    fallstrands::Landed landed; // the falls of the last build, in this box's columns
    std::shared_ptr<const PlanetField> field; // the drawn ground the sheets follow (DrawnGround), and Ease's gen; null: none
    std::shared_ptr<const TerrainDeltas> edits;
    float ease = 1.0f;          // (#5854) Ease's t
    std::shared_ptr<const std::vector<float>> gen; // and its gen; null: the job reads it from field
};

struct TileData {
    TileKey key;
    uint64_t hash = 0;
    int top = 0, walls = 0;
    float x = 0, y = 0, z = 0; // Mesh::Tile's middle
    Buffers buf;
};

struct Built {
    s0snap::Snapshot box; // the size only, for the leave-out
    Source frame;
    std::vector<TileData> tiles; // by key
    std::vector<float> floor, edge;
    std::vector<fallstrands::Sheet> sheets;
    fallstrands::Landed landed;
    size_t columns = 0;
    int merged = 0;
    double ms = 0;
    float ease = 1.0f;
    std::shared_ptr<const std::vector<float>> gen;
};

Input Copy(const s0world::View& v) {
    const s0snap::Snapshot& s = *v.now;
    Input in;
    in.raw.tick = s.tick;
    in.raw.nx = s.nx;
    in.raw.ny = s.ny;
    in.raw.nz = s.nz;
    in.raw.cellM = s.cellM;
    in.raw.col = s.col;
    in.raw.cut = s.cut;
    in.raw.cellar = s.cellar;
    in.raw.drop = s.drop;
    if (v.loaded) in.loaded = *v.loaded;
    if (v.counted) in.counted = *v.counted;
    if (v.under) in.under = *v.under;
    if (v.groundUm && v.groundUm->size() == s.col.size()) in.ground = *v.groundUm;
    in.originX = v.originX;
    in.originY = v.originY;
    Source& f = in.frame;
    f.radius = v.anchor.radius;
    f.floorRadius = v.floorRadius;
    f.east = v.anchor.east; f.north = v.anchor.north; f.up = v.anchor.up;
    f.originX = ((double)v.originX - 0.5 * v.regionNx) * s.cellM;
    f.originY = ((double)v.originY - 0.5 * v.regionNy) * s.cellM;
    f.tick = s.tick;
    f.generation = v.generation | (1ull << 63);
    return in;
}

// What a tile shows, its place in the region's columns: the same for a tile a window move left as it was. Rounded, so
// that the solver's jitter is no change.
uint64_t Hash(const Mesh& m, const Mesh::Tile& t, double ox, double oy) {
    uint64_t h = 1469598103934665603ull;
    const auto add = [&h](double v) { h = (h ^ (uint64_t)std::llround(v)) * 1099511628211ull; };
    add(t.top);
    add(t.walls);
    for (int k = t.first; k < t.first + t.top + t.walls * 6; ++k) {
        const Vertex& v = m.verts[k];
        add((v.x + ox) * 256); add((v.y + oy) * 256); add(v.z * 500.0);
        add(v.nx * 64.0); add(v.ny * 64.0); add(v.nz * 64.0);
        add(v.depth * 50.0); add(v.velX * 10.0); add(v.velY * 10.0); add(v.velZ * 10.0);
        add(v.under);
    }
    return h;
}

// (#6491) The positions to Hash's own steps: a tile whose hash is unchanged keeps the mesh on the GPU, and its edge must stay
// bit for bit the one of a neighbour that is uploaded anew, or single pixels show through along it.
void Snap(Mesh& m, double ox, double oy) {
    for (Vertex& v : m.verts) {
        v.x = (float)(std::llround((v.x + ox) * 256) / 256.0 - ox);
        v.y = (float)(std::llround((v.y + oy) * 256) / 256.0 - oy);
        v.z = (float)(std::llround(v.z * 500.0) / 500.0);
    }
}

// The generated water's surface over the window's floor, m, per column; NaN: none.
std::vector<float> Generated(const PlanetField& f, const Source& at, int nx, int ny, float cellM) {
    std::vector<float> out((size_t)nx * ny, NAN);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const float x = ((float)at.originX + (i + 0.5f) * cellM) / at.radius, y = ((float)at.originY + (j + 0.5f) * cellM) / at.radius;
            const Vector3 d = Vector3Normalize(Vector3Add(at.up, Vector3Add(Vector3Scale(at.east, x), Vector3Scale(at.north, y))));
            float level = f.seaLevelRadius();
            if (f.inlandWaterNear(d, 0.0f)) {
                const float w = f.waterElevation(d);
                if (w != PlanetField::kNoWater) level = std::max(level, f.seaLevelRadius() + w);
            }
            if (f.seaLevelRadius() > 0.0f && level > f.radius + f.elevation(d)) out[(size_t)j * nx + i] = level - at.floorRadius;
        }
    return out;
}

// The worker's part: pure, reads `in` only.
Built Prepare(const Input& in) {
    const auto start = std::chrono::steady_clock::now();
    s0world::View v;
    v.now = &in.raw;
    v.loaded = in.loaded.empty() ? nullptr : &in.loaded;
    v.counted = in.counted.empty() ? nullptr : &in.counted;
    v.under = in.under.empty() ? nullptr : &in.under;
    v.groundUm = in.ground.empty() ? nullptr : &in.ground;
    s0snap::Snapshot filled;
    FillWindow(v, filled);
    std::shared_ptr<const std::vector<float>> gen = in.gen;
    if (in.ease < 1.0f) {
        if (!gen && in.field) gen = std::make_shared<const std::vector<float>>(Generated(*in.field, in.frame, filled.nx, filled.ny, filled.cellM));
        if (gen) Ease(filled, *gen, in.ease);
    }
    const std::vector<uint8_t> covered = Covered(v.loaded, filled.nx, filled.ny);
    Built out;
    out.landed = in.landed;
    out.ease = in.ease;
    out.gen = std::move(gen);
    // the outer ring keeps the old water, and so the old fall: its lip faces get no sheet
    fallstrands::GroundAt ground;
    if (in.field) ground = DrawnGround(in.frame, in.field, in.edits);
    if (ground) RoofTops(filled, ground);
    std::vector<int64_t> onRoof = in.ground; // (#6427) as Build: over a cellar the column's water lies on the roof
    if (!onRoof.empty())
        for (const s0snap::CellarColumn& c : filled.cellar) {
            const size_t q = (size_t)c.j * filled.nx + c.i;
            onRoof[q] = std::llround((double)RoofM(c, filled.col[q]) * 1e6);
        }
    out.sheets = fallstrands::Build(filled, onRoof, out.landed, &covered, ground ? &ground : nullptr);
    Mesh m = Build(filled, in.ground, &covered, &out.sheets, in.originX, in.originY);
    out.merged = MergeFlat(m, filled);
    const double ox = (double)in.originX * filled.cellM, oy = (double)in.originY * filled.cellM;
    Snap(m, ox, oy);
    out.box.nx = filled.nx;
    out.box.ny = filled.ny;
    out.box.nz = filled.nz;
    out.box.cellM = filled.cellM;
    out.frame = in.frame;
    out.floor = Floor(filled, m, &covered);
    out.edge = EdgeSpeeds(filled, &covered);
    for (size_t q = 0; q < m.drawn.size(); ++q) out.columns += m.drawn[q] && covered[q];
    for (const Mesh::Tile& t : m.tiles) {
        TileData d;
        d.key = { t.tx, t.ty };
        d.hash = Hash(m, t, ox, oy);
        d.top = t.top;
        d.walls = t.walls;
        d.x = t.x; d.y = t.y; d.z = t.z;
        Mesh one;
        one.verts.assign(m.verts.begin() + t.first, m.verts.begin() + t.first + t.top + t.walls * 6);
        d.buf = Pack(in.frame, one);
        out.tiles.push_back(std::move(d));
    }
    std::sort(out.tiles.begin(), out.tiles.end(), [](const TileData& a, const TileData& b) { return a.key < b.key; });
    out.ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    return out;
}

// The tiles of `next` to upload: those whose key is new or whose content is not the one on screen.
std::vector<size_t> Changed(const std::map<TileKey, uint64_t>& shown, const std::vector<TileData>& next) {
    std::vector<size_t> out;
    for (size_t k = 0; k < next.size(); ++k) {
        const auto was = shown.find(next[k].key);
        if (was == shown.end() || was->second != next[k].hash) out.push_back(k);
    }
    return out;
}

// One frame's share of bytes[from ..]: the end of the run that fits in cap, at least one.
size_t Within(const std::vector<size_t>& bytes, size_t from, size_t cap) {
    size_t sum = 0, to = from;
    for (; to < bytes.size() && (to == from || sum + bytes[to] <= cap); ++to) sum += bytes[to];
    return to;
}

size_t Bytes(const Buffers& b) { return (b.pos.size() + b.normal.size() + b.uv.size()) * sizeof(float) + b.color.size(); }

struct Gpu { ::Mesh mesh{}; int room = 0; };
struct Tile { TileKey key; uint64_t hash = 0; Gpu gpu; int top = 0, walls = 0; Vector3 middle{}; };
struct Job { Input in; Built out; std::atomic<bool> done{ false }; };

struct Screen {
    std::shared_ptr<Job> job;        // building, or built and being uploaded
    std::vector<size_t> todo, bytes; // its changed tiles, and their size
    std::vector<Gpu> staged;         // of todo[0 .. staged.size())
    bool planned = false;            // todo is the job's
    double sent = 0;                 // bytes of it so far
    // on screen
    bool has = false;
    std::vector<Tile> tiles; // by key
    s0snap::Snapshot box;
    Source src;              // snap: &box
    uint64_t body = 0;
    std::vector<float> floor;
    unsigned int floorTex = 0;
    std::vector<float> edge; // (#6196)
    unsigned int edgeTex = 0;
    std::vector<Gpu> pool;   // buffers not in use, for the next tiles
    // the last snapshot copied
    uint64_t generation = 0;
    int64_t tick = -1;
    bool ground = false;
    // (#5854) the ease of a window that came from nowhere: from SimTime() easeFrom, set when its first mesh is on screen
    bool easing = false;
    double easeFrom = -1;
    int easeX = 0, easeY = 0; // the window of the last snapshot copied, region columns
    std::shared_ptr<const std::vector<float>> easeGen; // of that window
    // falls: the held ones, in the columns of the box at region (landedX, landedY); the sheets on screen
    fallstrands::Landed landed;
    int landedX = 0, landedY = 0;
    std::vector<fallstrands::Sheet> sheets;
} gScreen;

void Release(Gpu& g) { if (g.mesh.vaoId) gScreen.pool.push_back(g); g = Gpu{}; }

// The window is gone or another's: nothing of it is shown; its buffers are kept for the next.
void Forget() {
    for (Tile& t : gScreen.tiles) Release(t.gpu);
    for (Gpu& g : gScreen.staged) Release(g);
    gScreen.tiles.clear();
    gScreen.staged.clear();
    gScreen.job.reset(); // a running job keeps its own
    gScreen.planned = gScreen.has = false;
    gScreen.landed.clear();
    gScreen.sheets.clear();
    gScreen.generation = 0;
    gScreen.tick = -1;
    gScreen.easing = false;
    gScreen.easeGen.reset();
}

Gpu Send(Buffers& b) {
    const int n = (int)(b.pos.size() / 3);
    Gpu g;
    for (size_t k = gScreen.pool.size(); k-- > 0;)
        if (gScreen.pool[k].room >= n) {
            g = gScreen.pool[k];
            gScreen.pool.erase(gScreen.pool.begin() + (std::ptrdiff_t)k);
            break;
        }
    if (g.mesh.vaoId) {
        // raylib's buffer order: 0 positions, 1 texture coordinates, 2 normals, 3 colours
        UpdateMeshBuffer(g.mesh, 0, b.pos.data(), (int)(b.pos.size() * sizeof(float)), 0);
        UpdateMeshBuffer(g.mesh, 1, b.uv.data(), (int)(b.uv.size() * sizeof(float)), 0);
        UpdateMeshBuffer(g.mesh, 2, b.normal.data(), (int)(b.normal.size() * sizeof(float)), 0);
        UpdateMeshBuffer(g.mesh, 3, b.color.data(), (int)b.color.size(), 0);
        return g;
    }
    g.room = std::max(kTile * kTile * 6, (n * 5 / 4 + 2) / 3 * 3); // a plain full tile fits any
    b.pos.resize((size_t)g.room * 3);
    b.normal.resize((size_t)g.room * 3);
    b.uv.resize((size_t)g.room * 2);
    b.color.resize((size_t)g.room * 4);
    g.mesh.vertexCount = g.room;
    g.mesh.triangleCount = g.room / 3;
    g.mesh.vertices = b.pos.data();
    g.mesh.normals = b.normal.data();
    g.mesh.texcoords = b.uv.data();
    g.mesh.colors = b.color.data();
    UploadMesh(&g.mesh, true);
    g.mesh.vertices = g.mesh.normals = g.mesh.texcoords = nullptr; // the vectors' memory: UnloadMesh must not free it
    g.mesh.colors = nullptr;
    return g;
}

// The built mesh goes on screen: every changed tile is up.
void Commit() {
    Built& b = gScreen.job->out;
    std::vector<Tile> next;
    next.reserve(b.tiles.size());
    const DVec3 anchor = Anchor(b.frame);
    size_t up = 0, was = 0;
    gStats.vertices = 0;
    for (size_t k = 0; k < b.tiles.size(); ++k) {
        const TileData& d = b.tiles[k];
        while (was < gScreen.tiles.size() && gScreen.tiles[was].key < d.key) Release(gScreen.tiles[was++].gpu); // left the window
        Tile* old = was < gScreen.tiles.size() && gScreen.tiles[was].key == d.key ? &gScreen.tiles[was++] : nullptr;
        Tile t{ d.key, d.hash, {}, d.top, d.walls, (Local(b.frame, d.x, d.y, d.z) - anchor).toFloat() };
        if (up < gScreen.todo.size() && gScreen.todo[up] == k) {
            t.gpu = gScreen.staged[up++];
            if (old) Release(old->gpu);
        } else if (old) {
            t.gpu = old->gpu; // as it was; its hash stays the uploaded one's, which is this one
        }
        gStats.vertices += (size_t)(d.top + d.walls * 6);
        next.push_back(t);
    }
    while (was < gScreen.tiles.size()) Release(gScreen.tiles[was++].gpu);
    gScreen.tiles = std::move(next);
    gScreen.staged.clear();
    if (b.floor != gScreen.floor) {
        if (!gScreen.floorTex) gScreen.floorTex = rlLoadTexture(b.floor.data(), kMaxColumns, kMaxColumns, RL_PIXELFORMAT_UNCOMPRESSED_R32, 1);
        else rlUpdateTexture(gScreen.floorTex, 0, 0, kMaxColumns, kMaxColumns, RL_PIXELFORMAT_UNCOMPRESSED_R32, b.floor.data());
        gScreen.floor = std::move(b.floor);
        gScreen.sent += 4.0 * kMaxColumns * kMaxColumns;
    }
    if (b.edge != gScreen.edge) {
        SetEdge(gScreen.edgeTex, b.edge);
        gScreen.edge = std::move(b.edge);
    }
    gScreen.sheets = std::move(b.sheets);
    gScreen.box = b.box;
    gScreen.src = b.frame;
    gScreen.src.snap = &gScreen.box;
    gScreen.has = true;
    ++gStats.uploads;
    gStats.lastMB = gScreen.sent / 1e6;
    gStats.totalMB += gStats.lastMB;
    gStats.columns = b.columns;
    gStats.changed = (long)gScreen.todo.size();
    gStats.kept = (long)(b.tiles.size() - gScreen.todo.size());
    gStats.merged = b.merged;
    gStats.generation = b.frame.generation;
    gStats.ease = b.ease;
    if (gScreen.easing) {
        gScreen.easeGen = std::move(b.gen);
        if (gScreen.easeFrom < 0) gScreen.easeFrom = SimTime();
    }
}

// Once a frame: the next changed tiles of a built mesh; then, with no build under way, a new snapshot to the worker, in
// the frame of a Commit too (two frames a rebuild would halve the surface's updates at a low frame rate).
void WorkWindow(const s0world::View& v, const Planetoid& planet) {
    const uint64_t body = (uint64_t)planet.id;
    const std::shared_ptr<const PlanetField> field = std::dynamic_pointer_cast<const PlanetField>(planet.field);
    if (gScreen.body != body || (gScreen.has && (v.floorRadius != gScreen.src.floorRadius || Vector3DistanceSqr(v.anchor.up, gScreen.src.up) > 0)))
        Forget(); // another region's
    gScreen.body = body;
    const double start = GetTime();
    double frameBytes = 0;
    bool worked = false;
    if (gScreen.job && !gScreen.job->done.load(std::memory_order_acquire) && gScreen.job.use_count() == 1) {
        gScreen.job.reset(); // the queue was cleared: again
        gScreen.tick = -1;
    }
    if (gScreen.job && gScreen.job->done.load(std::memory_order_acquire)) {
        Built& b = gScreen.job->out;
        if (!gScreen.planned) {
            std::map<TileKey, uint64_t> shown;
            for (const Tile& t : gScreen.tiles) shown.emplace(t.key, t.hash);
            gScreen.todo = Changed(shown, b.tiles);
            gScreen.bytes.clear();
            for (const size_t k : gScreen.todo) gScreen.bytes.push_back(Bytes(b.tiles[k].buf));
            gScreen.planned = true;
            gScreen.sent = 0;
            gScreen.landed = std::move(b.landed); // one job at a time: still in its box's columns
            gStats.buildMs = b.ms;
            gStats.maxBuildMs = std::max(gStats.maxBuildMs, b.ms);
        }
        const size_t end = Within(gScreen.bytes, gScreen.staged.size(), kUploadBytes);
        while (gScreen.staged.size() < end) {
            const size_t n = gScreen.staged.size();
            gScreen.staged.push_back(Send(b.tiles[gScreen.todo[n]].buf));
            frameBytes += (double)gScreen.bytes[n];
            worked = true;
            if ((GetTime() - start) * 1e3 >= kUploadMs) break;
        }
        gScreen.sent += frameBytes;
        if (gScreen.staged.size() == gScreen.todo.size()) {
            const double before = gScreen.sent;
            Commit();
            frameBytes += gScreen.sent - before; // the floor texture
            gScreen.job.reset();
            gScreen.planned = false;
            worked = true;
        }
    }
    if (!gScreen.job) {
        const bool ground = v.groundUm && v.groundUm->size() == v.now->col.size();
        const bool fits = v.now->nx <= kMaxColumns && v.now->ny <= kMaxColumns;
        if (fits && (v.generation != gScreen.generation || v.now->tick != gScreen.tick || ground != gScreen.ground)) {
            gScreen.generation = v.generation;
            gScreen.tick = v.now->tick;
            gScreen.ground = ground;
            const double copyFrom = GetTime();
            gScreen.job = std::make_shared<Job>();
            gScreen.job->in = Copy(v);
            gScreen.job->in.field = field;
            gScreen.job->in.edits = planet.edits;
            // (#5854) no window before it, or one this one has no column of: ease in
            const bool fresh = !gScreen.has || std::abs(v.originX - gScreen.easeX) >= v.now->nx || std::abs(v.originY - gScreen.easeY) >= v.now->ny;
            if (fresh) {
                gScreen.easing = true;
                gScreen.easeFrom = -1;
                gScreen.easeGen.reset();
            } else if (v.originX != gScreen.easeX || v.originY != gScreen.easeY) {
                gScreen.easeGen.reset(); // moved while easing: read again
            }
            gScreen.easeX = v.originX;
            gScreen.easeY = v.originY;
            gScreen.easing = gScreen.easing && !v.edited; // a real change is drawn at once
            if (gScreen.easing) {
                const float t = gScreen.easeFrom < 0 ? 0.0f : std::min(1.0f, (float)((SimTime() - gScreen.easeFrom) / kEaseS));
                gScreen.job->in.ease = t;
                gScreen.job->in.gen = gScreen.easeGen;
                gScreen.easing = t < 1.0f;
            }
            fallstrands::Move(gScreen.landed, v.originX - gScreen.landedX, v.originY - gScreen.landedY, v.now->cellM, v.now->nx,
                              v.now->ny, v.now->tick);
            gScreen.landedX = v.originX;
            gScreen.landedY = v.originY;
            gScreen.job->in.landed = gScreen.landed;
            WorldJobs().submit(-1.0f, [job = gScreen.job] {
                job->out = Prepare(job->in);
                job->done.store(true, std::memory_order_release);
            }, true, JobTag::WaterRebuild);
            ++gStats.submits;
            gStats.submitMs = (GetTime() - copyFrom) * 1e3;
            gStats.totalSubmitMs += gStats.submitMs;
            gStats.maxSubmitMs = std::max(gStats.maxSubmitMs, gStats.submitMs);
            worked = true;
        }
    }
    if (!worked) return;
    gStats.lastMs = (GetTime() - start) * 1e3;
    gStats.totalMs += gStats.lastMs;
    gStats.maxMs = std::max(gStats.maxMs, gStats.lastMs);
    gStats.maxFrameMB = std::max(gStats.maxFrameMB, frameBytes / 1e6);
    ++gStats.workFrames;
}

// The spot's mesh, whole, on the main thread.
void Upload(const Source& src, const fallstrands::GroundAt& ground) {
    const s0snap::Snapshot& s = *src.snap;
    // (#6014) The falls' sheets as space/waterfalls.cpp builds them, with their hold over short gaps.
    static fallstrands::Landed landed;
    static uint64_t landedOf = 0;
    if (landedOf != src.generation) landed.clear();
    landedOf = src.generation;
    static const std::vector<int64_t> none;
    const std::vector<fallstrands::Sheet> sheets = fallstrands::Build(s, src.groundUm ? *src.groundUm : none, landed,
                                                                         nullptr, &ground);
    const Mesh m = Build(src, &sheets);
    gTiles = m.tiles;
    gMesh.vertexCount = (int)m.verts.size();
    gMesh.triangleCount = gMesh.vertexCount / 3;
    gMiddle.clear();
    // before the empty mesh's return: a window pumped dry still leaves the old water out
    const std::vector<float> floor = Floor(s, m, src.loaded);
    if (!gFloor) gFloor = rlLoadTexture(floor.data(), kMaxColumns, kMaxColumns, RL_PIXELFORMAT_UNCOMPRESSED_R32, 1);
    else rlUpdateTexture(gFloor, 0, 0, kMaxColumns, kMaxColumns, RL_PIXELFORMAT_UNCOMPRESSED_R32, floor.data());
    SetEdge(gEdge, EdgeSpeeds(s, src.loaded));
    if (m.verts.empty()) return;
    const DVec3 anchor = Anchor(src);
    for (const Mesh::Tile& t : gTiles) gMiddle.push_back((Local(src, t.x, t.y, t.z) - anchor).toFloat());
    auto [pos, normal, uv, color] = Pack(src, m);
    if (gMesh.vertexCount > gRoom) { // new buffers only when it outgrows them, with room to spare
        if (gMesh.vaoId) UnloadMesh(gMesh);
        gMesh = ::Mesh{};
        gRoom = ((int)m.verts.size() * 3 / 2 + 2) / 3 * 3;
        pos.resize((size_t)gRoom * 3);
        normal.resize((size_t)gRoom * 3);
        uv.resize((size_t)gRoom * 2);
        color.resize((size_t)gRoom * 4);
        gMesh.vertexCount = gRoom;
        gMesh.vertices = pos.data();
        gMesh.normals = normal.data();
        gMesh.texcoords = uv.data();
        gMesh.colors = color.data();
        UploadMesh(&gMesh, true);
        gMesh.vertices = gMesh.normals = gMesh.texcoords = nullptr; // the vectors' memory: UnloadMesh must not free it
        gMesh.colors = nullptr;
        gMesh.vertexCount = (int)m.verts.size();
        gMesh.triangleCount = gMesh.vertexCount / 3;
        return;
    }
    // raylib's buffer order: 0 positions, 1 texture coordinates, 2 normals, 3 colours
    UpdateMeshBuffer(gMesh, 0, pos.data(), (int)(pos.size() * sizeof(float)), 0);
    UpdateMeshBuffer(gMesh, 1, uv.data(), (int)(uv.size() * sizeof(float)), 0);
    UpdateMeshBuffer(gMesh, 2, normal.data(), (int)(normal.size() * sizeof(float)), 0);
    UpdateMeshBuffer(gMesh, 3, color.data(), (int)color.size(), 0);
}

} // namespace

void Ease(s0snap::Snapshot& s, const std::vector<float>& gen, float t) {
    for (size_t q = 0; q < s.col.size() && q < gen.size(); ++q) {
        s0snap::Column& c = s.col[q];
        const bool made = std::isfinite(gen[q]) && gen[q] > c.bedM;
        if (!(c.depthM > 0) && !made) continue;
        const float to = c.depthM > 0 ? c.surfM : c.bedM, from = made ? gen[q] : c.bedM;
        const float surf = from + (to - from) * t, depth = surf - c.bedM;
        c.depthM = std::max(0.0f, depth);
        c.surfM = depth > 0 ? surf : NAN;
    }
}

const WindowStats& Window() { return gStats; }

Falls WindowFalls() {
    Falls f;
    if (!gScreen.has) return f;
    f.src = gScreen.src;
    f.sheets = &gScreen.sheets;
    f.serial = (uint64_t)gStats.uploads;
    f.body = gScreen.body;
    return f;
}

void EndFrame() {
    // nothing draws: s0world is left alone, unless a window is still up from a world that drew it
    if (!s0world::DrawOn() && !gScreen.has && !gScreen.job) return;
    s0world::SetShown(gWindowDrawn);
    gStats.frames += gWindowDrawn;
    gWindowDrawn = gWindowWorked = false;
    if (!s0world::Active() && (gScreen.has || gScreen.job)) Forget();
}

Pass::Pass(const Planetoid& b, const RenderContext& c) : body(b), ctx(c) {
    if (!s0world::DrawOn() || !ctx.waterMaterial) return;
    src = SpotSource();
    const PlanetField* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!src.snap || !pf || pf->terrainSeed() != s0terrain::kFieldSeed) { // no spot here: the walking window
        s0world::Cover cover;
        const s0world::World* w = s0world::Active();
        if (!w || !w->Covering(body, cover)) return;
        isWindow = true;
    }
    bool fits = false;
    if (isWindow) {
        const s0world::World* w = s0world::Active();
        const s0world::View v = w->view();
        if (v.now && !gWindowWorked) {
            WorkWindow(v, body);
            gWindowWorked = true;
        }
        // the mesh on screen, with its own frame: it stays while the next one is built and uploaded
        fits = gScreen.has && gScreen.body == (uint64_t)body.id;
        if (fits) src = gScreen.src;
    } else {
        fits = src.snap && src.snap->nx <= kMaxColumns && src.snap->ny <= kMaxColumns;
        if (fits && (src.generation != gGeneration || src.tick != gTick || (src.groundUm != nullptr) != gGround)) {
            gGeneration = src.generation;
            gTick = src.tick;
            gGround = src.groundUm != nullptr;
            Upload(src, DrawnGround(src, std::dynamic_pointer_cast<const PlanetField>(body.field), body.edits));
        }
    }
    // A window with nothing wet in it is drawn too: S0 answers "dry" there, so the old water stays left out.
    const bool shown = fits && (isWindow || gMesh.vertexCount > 0);
    if (isWindow) { // before the old water's leave-out asks (world.cpp): on only while the window is on screen
        s0world::SetShown(shown);
        gWindowDrawn |= shown;
        gStats.missed += !shown;
    }
    if (!shown) return;
    active = true;
    model = body.localModel(Anchor(src), ctx.renderOrigin);
    for (size_t t = 0; t < (isWindow ? gScreen.tiles.size() : gTiles.size()); ++t)
        order.push_back({ Vector3DistanceSqr(Vector3Transform(isWindow ? gScreen.tiles[t].middle : gMiddle[t], model), ctx.cameraPos), (int)t });
    std::sort(order.begin(), order.end());
    rlActiveTextureSlot(kFloorUnit);
    rlEnableTexture(isWindow ? gScreen.floorTex : gFloor);
    rlActiveTextureSlot(kEdgeUnit);
    rlEnableTexture(isWindow ? gScreen.edgeTex : gEdge);
    if (isWindow) {
        const s0world::View v = s0world::Active()->view();
        if (v.now) {
            Source at = src;
            at.snap = v.now; at.originX = ((double)v.originX - 0.5 * v.regionNx) * v.now->cellM; at.originY = ((double)v.originY - 0.5 * v.regionNy) * v.now->cellM; at.tick = v.now->tick; at.generation = v.generation;
            UpdateFoam(at);
        }
    } else UpdateFoam(src);
    rlActiveTextureSlot(kFoamUnit);
    rlEnableTexture(gFoamTex);
    rlActiveTextureSlot(kFallUnit);
    rlEnableTexture(gFallTex);
    rlActiveTextureSlot(0);
    hide(ctx, 1);
}

Pass::~Pass() {
    if (!active) return;
    hide(ctx, 0);
    rlActiveTextureSlot(kFloorUnit);
    rlDisableTexture();
    rlActiveTextureSlot(kEdgeUnit);
    rlDisableTexture();
    rlActiveTextureSlot(0);
    rlDisableShader(); // SetShaderValue leaves a program bound
}

void Pass::hide(const RenderContext& c, int on) const {
    Shader* programs[2] = { &c.waterMaterial->shader, c.waterSurfaceShader };
    for (Shader* sh : programs) {
        if (!sh || !sh->id) continue;
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0Hide"), &on, SHADER_UNIFORM_INT);
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0Blend"), &on, SHADER_UNIFORM_INT);
        if (!on) continue;
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0Edge"), &kEdgeUnit, SHADER_UNIFORM_INT);
        const s0snap::Snapshot& s = *src.snap;
        const Vector3 anchor = (body.toWorldD(Anchor(src)) - c.renderOrigin).toFloat();
        // Render space to body metres: the axes over the body's scale.
        const Vector3 axis[3] = { Vector3Scale(body.dirToWorld(src.east), 1.0f / body.scale),
                                  Vector3Scale(body.dirToWorld(src.north), 1.0f / body.scale),
                                  Vector3Scale(body.dirToWorld(src.up), 1.0f / body.scale) };
        const float origin[2] = { (float)(src.originX / s.cellM), (float)(src.originY / s.cellM) };
        const float frame[4] = { src.radius / s.cellM, src.floorRadius, (float)s.nx, (float)s.ny };
        const float top = (float)s.nz;
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0Anchor"), &anchor, SHADER_UNIFORM_VEC3);
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0East"), &axis[0], SHADER_UNIFORM_VEC3);
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0North"), &axis[1], SHADER_UNIFORM_VEC3);
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0Up"), &axis[2], SHADER_UNIFORM_VEC3);
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0Frame"), frame, SHADER_UNIFORM_VEC4);
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0Top"), &top, SHADER_UNIFORM_FLOAT);
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0Origin"), origin, SHADER_UNIFORM_VEC2);
        SetShaderValue(*sh, GetShaderLocation(*sh, "s0Floor"), &kFloorUnit, SHADER_UNIFORM_INT);
    }
}

void Pass::draw(const RenderContext& c, ChunkBatch& batch, float d2) {
    if (next >= order.size() || order[next].first > d2) return;
    if (isWindow && gNoWindowTilesForTest) { next = order.size(); return; }
    batch.rebind();
    const DVec3 anchor = Anchor(src);
    const double period = 1.0 / std::max(c.texScale, 1e-6f);
    const auto wrap = [period](double v) { return (float)(fmod(fmod(v, period) + period, period)); };
    const Vector3 tex = { wrap(anchor.x), wrap(anchor.y), wrap(anchor.z) };
    const float noClip[3] = { 1e9f, 1e9f, 1e9f };
    const int own = 0, all = 0, on = 1;
    // the walls are counter-clockwise in the box's frame, which can be left-handed
    const bool rightHanded = Vector3DotProduct(Vector3CrossProduct(src.east, src.north), src.up) > 0;
    const int loc = GetShaderLocation(c.waterMaterial->shader, "s0Hide");
    batch.setUniform(loc, &own, SHADER_UNIFORM_INT); // its own surface is not the old water
    const float cellM = src.snap->cellM;
    const float shift[2] = { (float)((src.originX - gFoamAt.originX) / cellM), (float)((src.originY - gFoamAt.originY) / cellM) };
    batch.setUniform(GetShaderLocation(c.waterMaterial->shader, "s0Foam"), &kFoamUnit, SHADER_UNIFORM_INT);
    batch.setUniform(GetShaderLocation(c.waterMaterial->shader, "s0Fall"), &kFallUnit, SHADER_UNIFORM_INT);
    batch.setUniform(GetShaderLocation(c.waterMaterial->shader, "s0FoamShift"), shift, SHADER_UNIFORM_VEC2);
    batch.setUniform(c.waterHandLoc, &all, SHADER_UNIFORM_INT);
    batch.setUniform(c.waterTexOriginLoc, &tex, SHADER_UNIFORM_VEC3);
    batch.setUniform(c.waterClipLoc, noClip, SHADER_UNIFORM_VEC3);
    // (#6033) The water stencil (scene.cpp) keeps the first water drawn on a pixel. Over a step that can be the pool below,
    // emitted before the lip's water in the same tile or an earlier one: the lip was then missing from above, a panel with
    // ruled edges onto the pool. One height surface needs no claim among its own tiles: depth decides. Trial only for now.
    const bool byDepth = fallstrands::TrialOn() && glad_glStencilFunc;
    if (byDepth) glad_glStencilFunc(GL_ALWAYS, 0, 0xFF); // still counted, so that other water stays off it
    for (; next < order.size() && order[next].first <= d2; ++next) {
        const size_t k = (size_t)order[next].second;
        const ::Mesh& mesh = isWindow ? gScreen.tiles[k].gpu.mesh : gMesh;
        const int first = isWindow ? 0 : gTiles[k].first;
        const int top = isWindow ? gScreen.tiles[k].top : gTiles[k].top, sides = isWindow ? gScreen.tiles[k].walls : gTiles[k].walls;
        // The walls that face the camera are in front of the tile's surface they overlap; those that face away are behind
        // it (the far side of the water one looks into), and are seen only from under water.
        const auto walls = [&](bool facing) {
            if (!sides) return;
            rlEnableBackfaceCulling();
            rlSetCullFace(facing == rightHanded ? RL_CULL_FACE_BACK : RL_CULL_FACE_FRONT);
            batch.drawPart(mesh, model, first + top, sides * 6);
            rlSetCullFace(RL_CULL_FACE_BACK);
            rlDisableBackfaceCulling(); // as the water pass has it
        };
        walls(true);
        batch.drawPart(mesh, model, first, top);
        if (isWindow) ++gStats.tiles;
        walls(false);
        if (c.drawCalls) *c.drawCalls += sides ? 3 : 1;
    }
    if (byDepth) glad_glStencilFunc(GL_EQUAL, 0, 0xFF); // as BeginWaterStencil has it
    batch.setUniform(loc, &on, SHADER_UNIFORM_INT);
}

} // namespace s0surface

#ifdef RAYLIBGAME_UNIT_TESTS
#include "swe.h"
#include <gtest/gtest.h>
#include <array>
#include <chrono>
#include <cstring>
#include <map>

namespace {

// A flat box: bed 1 m everywhere, dry.
s0snap::Snapshot Flat(int n) {
    s0snap::Snapshot s;
    s.nx = s.ny = n;
    s.nz = 8;
    s.col.assign((size_t)n * n, s0snap::Column{});
    for (s0snap::Column& c : s.col) c.bedM = 1;
    return s;
}

void Fill(s0snap::Snapshot& s, int i, int j, float bed, float depth) {
    s0snap::Column& c = s.col[(size_t)j * s.nx + i];
    c.bedM = bed;
    c.depthM = depth;
    c.surfM = bed + depth;
}

void Dry(s0snap::Snapshot& s, int i, int j, float bed) {
    s.col[(size_t)j * s.nx + i] = s0snap::Column{};
    s.col[(size_t)j * s.nx + i].bedM = bed;
}

// The test spot's fall, heights as measured there at tick 1200: the river at x >= 5, one column half way down the cliff, the
// pool at x < 4. Rows 2..5 are wet, the others are the banks.
s0snap::Snapshot Cliff() {
    s0snap::Snapshot s = Flat(8);
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 8; ++i) {
            const bool wet = j >= 2 && j <= 5;
            Fill(s, i, j, i >= 5 ? 21.46f : i == 4 ? 17.27f : 11.0f, i >= 5 ? 0.16f : i == 4 ? 0.14f : 1.73f);
            if (!wet) Dry(s, i, j, i >= 5 ? 21.70f : i == 4 ? 17.50f : 13.0f);
        }
    return s;
}

} // namespace

TEST(S0Surface, WetColumnsAndTheirBanksOnly) {
    s0snap::Snapshot s = Flat(8);
    for (s0snap::Column& c : s.col) c.bedM = 3; // ground over the water round the pool
    Fill(s, 3, 3, 1, 1);
    Fill(s, 6, 6, 1, 0.003f); // under the threshold
    for (int j = 2; j <= 4; ++j)
        for (int i = 2; i <= 4; ++i)
            if (i != 3 || j != 3) Dry(s, i, j, 2); // banks level with the water: (#6340) under it they are not drawn
    const s0surface::Mesh m = s0surface::Build(s, {});
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 8; ++i) EXPECT_EQ(m.drawn[j * 8 + i] != 0, i >= 2 && i <= 4 && j >= 2 && j <= 4) << i << "," << j;
    ASSERT_EQ(m.verts.size(), 9u * 6);
    for (const s0surface::Vertex& v : m.verts) {
        EXPECT_FLOAT_EQ(v.z, 2.0f); // level over the bank too
        EXPECT_FLOAT_EQ(v.nz, 1.0f);
    }
}

TEST(S0Surface, ShaftCornersStayAtWaterLevel) {
    // (#6471) A 3 x 3 wet block in a dry ring of high columns, ground as Site::groundUm reports it for a 1.5 m box carve:
    // the ring's solver bed stays 3 m, but the dug spans' top is the carve floor, 1 m, below the 2 m water. A wall
    // column is not open ground, so every wet column's four corners stay at the water level.
    s0snap::Snapshot s = Flat(5);
    for (int j = 0; j < 5; ++j)
        for (int i = 0; i < 5; ++i) Dry(s, i, j, 3.0f);
    for (int j = 1; j <= 3; ++j)
        for (int i = 1; i <= 3; ++i) Fill(s, i, j, 1.0f, 1.0f);
    const std::vector<int64_t> ground(25, 1000000);
    const s0surface::Mesh m = s0surface::Build(s, ground);
    for (int j = 0; j < 5; ++j)
        for (int i = 0; i < 5; ++i)
            EXPECT_EQ(m.drawn[j * 5 + i] != 0, i >= 1 && i <= 3 && j >= 1 && j <= 3) << i << "," << j;
    int corners = 0;
    for (const s0surface::Vertex& v : m.verts) {
        if (v.x < 0.99f || v.x > 4.01f || v.y < 0.99f || v.y > 4.01f) continue;
        ++corners;
        EXPECT_NEAR(v.z, 2.0f, 0.01f) << "corner at " << v.x << "," << v.y;
    }
    EXPECT_GT(corners, 0);
}

TEST(S0Surface, ShaftValuesDumpDoesNotChangeTheMesh) {
    // (#6471) The shaft-values dump is print-only: building with it set must not change the mesh.
    s0snap::Snapshot s = Flat(5);
    for (int j = 0; j < 5; ++j)
        for (int i = 0; i < 5; ++i) Dry(s, i, j, 3.0f);
    for (int j = 1; j <= 3; ++j)
        for (int i = 1; i <= 3; ++i) Fill(s, i, j, 1.0f, 1.0f);
    const std::vector<int64_t> ground(25, 1000000);
    s0surface::gDumpShaftValues = false;
    const s0surface::Mesh off = s0surface::Build(s, ground);
    s0surface::gDumpShaftValues = true;
    const s0surface::Mesh on = s0surface::Build(s, ground);
    s0surface::gDumpShaftValues = false;
    ASSERT_EQ(on.verts.size(), off.verts.size());
    for (size_t v = 0; v < off.verts.size(); ++v) {
        EXPECT_FLOAT_EQ(on.verts[v].x, off.verts[v].x);
        EXPECT_FLOAT_EQ(on.verts[v].y, off.verts[v].y);
        EXPECT_FLOAT_EQ(on.verts[v].z, off.verts[v].z);
    }
}

// (#6471) The dump's wall test fires when the dry ring's drawn ground stands over the wet level, and printing is bounded: building the same shaft twice with the dump on gives the same mesh as with it off.
TEST(S0Surface, ShaftValuesDumpBoundDoesNotChangeTheMesh) {
    s0snap::Snapshot s = Flat(5);
    for (int j = 0; j < 5; ++j)
        for (int i = 0; i < 5; ++i) Dry(s, i, j, 5.0f);
    for (int j = 1; j <= 3; ++j)
        for (int i = 1; i <= 3; ++i) Fill(s, i, j, 1.0f, 1.0f);
    std::vector<int64_t> ground(25, 5000000);
    for (int j = 1; j <= 3; ++j)
        for (int i = 1; i <= 3; ++i) ground[(size_t)j * 5 + i] = 1000000;
    s0surface::gDumpShaftValues = false;
    const s0surface::Mesh off = s0surface::Build(s, ground);
    s0surface::gDumpShaftValues = true;
    const s0surface::Mesh on1 = s0surface::Build(s, ground);
    const s0surface::Mesh on2 = s0surface::Build(s, ground);
    s0surface::gDumpShaftValues = false;
    ASSERT_EQ(on1.verts.size(), off.verts.size());
    ASSERT_EQ(on2.verts.size(), off.verts.size());
    for (size_t v = 0; v < off.verts.size(); ++v) {
        EXPECT_FLOAT_EQ(on1.verts[v].x, off.verts[v].x);
        EXPECT_FLOAT_EQ(on1.verts[v].y, off.verts[v].y);
        EXPECT_FLOAT_EQ(on1.verts[v].z, off.verts[v].z);
        EXPECT_FLOAT_EQ(on2.verts[v].x, off.verts[v].x);
        EXPECT_FLOAT_EQ(on2.verts[v].y, off.verts[v].y);
        EXPECT_FLOAT_EQ(on2.verts[v].z, off.verts[v].z);
    }
}

TEST(S0Surface, ShaftValuesDumpWidenedDoesNotChangeTheMesh) {
    s0snap::Snapshot s = Flat(5);
    for (int j = 0; j < 5; ++j)
        for (int i = 0; i < 5; ++i) Dry(s, i, j, 5.0f);
    for (int j = 1; j <= 3; ++j)
        for (int i = 1; i <= 3; ++i) Fill(s, i, j, 1.0f, 1.0f);
    std::vector<int64_t> ground(25, 5000000);
    for (int j = 1; j <= 3; ++j)
        for (int i = 1; i <= 3; ++i) ground[(size_t)j * 5 + i] = 1000000;
    s.drop.push_back({1, 1, s0snap::kEast, 0, 1.0f, 1.0f, 1.0f, 0.0f, 1.0f, 0.0f, 2, 1, 1.0f, 0.0f});
    s0surface::gDumpShaftValues = false;
    const s0surface::Mesh off = s0surface::Build(s, ground);
    s0surface::gDumpShaftValues = true;
    const s0surface::Mesh on = s0surface::Build(s, ground);
    s0surface::gDumpShaftValues = false;
    ASSERT_EQ(on.verts.size(), off.verts.size());
    for (size_t v = 0; v < off.verts.size(); ++v) {
        EXPECT_FLOAT_EQ(on.verts[v].x, off.verts[v].x);
        EXPECT_FLOAT_EQ(on.verts[v].y, off.verts[v].y);
        EXPECT_FLOAT_EQ(on.verts[v].z, off.verts[v].z);
    }
}

TEST(S0Surface, ShaftGrabDumpDoesNotChangeTheMesh) {
    s0snap::Snapshot s = Flat(5);
    for (int j = 0; j < 5; ++j)
        for (int i = 0; i < 5; ++i) Dry(s, i, j, 3.0f);
    for (int j = 1; j <= 3; ++j)
        for (int i = 1; i <= 3; ++i) Fill(s, i, j, 1.0f, 1.0f);
    const std::vector<int64_t> ground(25, 1000000);
    s0surface::gDumpShaftGrab = true;
    s0surface::gDumpShaftI = 2;
    s0surface::gDumpShaftJ = 2;
    const s0surface::Mesh on = s0surface::Build(s, ground);
    EXPECT_EQ(s0surface::gDumpShaftGrab, false);
    s0surface::gDumpShaftGrab = false;
    const s0surface::Mesh off = s0surface::Build(s, ground);
    ASSERT_EQ(on.verts.size(), off.verts.size());
    for (size_t v = 0; v < off.verts.size(); ++v) {
        EXPECT_FLOAT_EQ(on.verts[v].x, off.verts[v].x);
        EXPECT_FLOAT_EQ(on.verts[v].y, off.verts[v].y);
        EXPECT_FLOAT_EQ(on.verts[v].z, off.verts[v].z);
    }
}

// (#6427) a cellar under an 8 x 8 roof at 4 m, its floor at 1 m, under columns 2..5 both ways
void Cellar(s0snap::Snapshot& s, float depth) {
    for (int j = 2; j < 6; ++j)
        for (int i = 2; i < 6; ++i)
            s.cellar.push_back({ (uint16_t)i, (uint16_t)j, 1.0f, depth > 0 ? 1.0f + depth : NAN, depth });
}

// the vertices of m's tops within 1 cm of height z, over the cellar's columns
int At(const s0surface::Mesh& m, float z) {
    int n = 0;
    for (const s0surface::Mesh::Tile& t : m.tiles)
        for (int k = t.first; k < t.first + t.top; ++k) {
            const s0surface::Vertex& v = m.verts[(size_t)k];
            n += std::fabs(v.z - z) < 0.01f && v.x >= 2 && v.x <= 6 && v.y >= 2 && v.y <= 6;
        }
    return n;
}

TEST(S0Surface, CellarWaterDrawnUnderRoofWater) {
    s0snap::Snapshot s = Flat(8);
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 8; ++i) Fill(s, i, j, 4.0f, 0.5f);
    const s0surface::Mesh roof = s0surface::Build(s, {});
    Cellar(s, 1.0f);
    const s0surface::Mesh m = s0surface::Build(s, {});
    EXPECT_GT(At(m, 2.0f), 0) << "the cellar's surface";
    EXPECT_EQ(At(m, 4.5f), At(roof, 4.5f)) << "the roof's water as without it";
    EXPECT_EQ(At(roof, 2.0f), 0);
    EXPECT_EQ(m.drawn[3 * 8 + 3], 3);
    EXPECT_EQ(m.drawn[0], 1);
}

TEST(S0Surface, CellarWaterDrawnOnDryRoof) {
    s0snap::Snapshot s = Flat(8);
    for (s0snap::Column& c : s.col) c.bedM = 4;
    Cellar(s, 1.0f);
    const s0surface::Mesh m = s0surface::Build(s, {});
    EXPECT_GE(At(m, 2.0f), 16 * 6);
    for (const s0surface::Vertex& v : m.verts) EXPECT_LE(v.z, 2.01f) << "nothing up in the roof";
    EXPECT_EQ(m.drawn[3 * 8 + 3], 2);
    EXPECT_EQ(m.drawn[0], 0);
}

// (#6427) the drawn ground given over a cellar is its floor: a film on the roof stays on the roof
TEST(S0Surface, RoofWaterOverACellarStaysOnTheRoof) {
    s0snap::Snapshot s = Flat(8);
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 8; ++i) Fill(s, i, j, 4.0f, 0.2f);
    Cellar(s, 0.0f);
    std::vector<int64_t> ground(64, 4000000);
    for (const s0snap::CellarColumn& c : s.cellar) ground[(size_t)c.j * 8 + c.i] = 1000000;
    const s0surface::Mesh m = s0surface::Build(s, ground);
    EXPECT_FALSE(m.verts.empty());
    for (const s0surface::Vertex& v : m.verts) EXPECT_GE(v.z, 3.8f);
    EXPECT_FLOAT_EQ(m.ground[3 * 8 + 3], 1.0f) << "the floor under the old water is the drawn one still";
}

// (#6427) the roof's drawn top is 8.4 where the solver's bed is the whole layer 8, and the cellar's floor is drawn at 1.3
TEST(S0Surface, WaterOverACellarIsDrawnOnTheRoofsDrawnTop) {
    s0snap::Snapshot s = Flat(8);
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 8; ++i) Fill(s, i, j, 8.0f, 0.1f);
    Cellar(s, 0.1f);
    std::vector<int64_t> ground(64, 8400000);
    for (const s0snap::CellarColumn& c : s.cellar) ground[(size_t)c.j * 8 + c.i] = 1300000;
    s0surface::RoofTops(s, [](float, float, float lo, float hi) { return std::clamp(8.4f, lo, hi); });
    for (const s0snap::CellarColumn& c : s.cellar) ASSERT_FLOAT_EQ(c.roofM, 8.4f);
    const s0surface::Mesh m = s0surface::Build(s, ground);
    EXPECT_GT(At(m, 8.5f), 0) << "10 cm on the roof's top";
    EXPECT_EQ(At(m, 8.1f), 0);
    EXPECT_GT(At(m, 1.4f), 0) << "10 cm on the drawn floor";
    for (const s0surface::Vertex& v : m.verts) {
        EXPECT_GT(v.z, 1.2f);
        EXPECT_EQ(v.under, v.z < 4.0f ? 1.0f : 0.0f) << v.z;
    }
}

// (#6427) no drawn top within reach of the bed: the bed stands
TEST(S0Surface, RoofTopsLeavesTheBedWhereNoneIsFound) {
    s0snap::Snapshot s = Flat(8);
    for (s0snap::Column& c : s.col) c.bedM = 8;
    Cellar(s, 0.0f);
    s0surface::RoofTops(s, [](float, float, float, float hi) { return hi; }); // solid all the way up
    for (const s0snap::CellarColumn& c : s.cellar) EXPECT_TRUE(std::isnan(c.roofM));
    s0surface::RoofTops(s, [](float, float, float lo, float) { return lo; }); // none
    for (const s0snap::CellarColumn& c : s.cellar) EXPECT_TRUE(std::isnan(c.roofM));
}

TEST(S0Surface, NoCellarSurfaceWhenDry) {
    s0snap::Snapshot s = Flat(8);
    Cellar(s, 0.0f);
    const s0surface::Mesh m = s0surface::Build(s, {});
    EXPECT_TRUE(m.verts.empty());
    EXPECT_TRUE(m.tiles.empty());
}

// (#6340) Banks whose ground stands over the water at every corner of a triangle: not drawn. Level with the water: drawn.
TEST(S0Surface, ATopUnderTheGroundAtAllThreeCornersIsNotDrawn) {
    s0snap::Snapshot s = Flat(8);
    for (s0snap::Column& c : s.col) c.bedM = 3;
    Fill(s, 3, 3, 1, 1);
    const s0surface::Mesh high = s0surface::Build(s, {});
    EXPECT_EQ(high.verts.size(), 6u); // the pool's square alone
    for (const s0surface::Vertex& v : high.verts) EXPECT_TRUE(v.x >= 3 && v.x <= 4 && v.y >= 3 && v.y <= 4) << v.x << "," << v.y;
    for (s0snap::Column& c : s.col)
        if (c.depthM <= 0) c.bedM = 2;
    EXPECT_EQ(s0surface::Build(s, {}).verts.size(), 9u * 6);
}

// (#3446) A film from about half a centimetre is drawn.
TEST(S0Surface, AFilmOfSixMillimetresIsDrawn) {
    s0snap::Snapshot s = Flat(8);
    Fill(s, 3, 3, 1, 0.006f);
    const s0surface::Mesh m = s0surface::Build(s, {});
    ASSERT_NE(m.drawn[3 * 8 + 3], 0);
    ASSERT_FALSE(m.verts.empty());
}

// (#5854) Parts cut a column and its water is on their west side: nothing of it, top or wall, is drawn east of them (a
// diagonal wall showed wedges of water on its dry side). The piece they leave is drawn.
TEST(S0Surface, ACutColumnsWaterEndsAtItsParts) {
    s0snap::Snapshot s = Flat(8);
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i <= 3; ++i) Fill(s, i, j, 1, 0.5f);
    for (int j = 0; j < 8; ++j) {
        s0snap::CutColumn c;
        c.i = 3;
        c.j = (uint16_t)j;
        c.topM = 3;
        c.open.fill(0x00ff);
        s.cut.push_back(c);
    }
    const s0surface::Mesh m = s0surface::Build(s, {});
    float east = 0;
    for (const s0surface::Vertex& v : m.verts) east = std::max(east, v.x);
    EXPECT_NEAR(east, 3.0f + 9.0f / 16.0f, 1e-4f); // the open half and the sample next to it
    for (s0snap::CutColumn& c : s.cut) c.topM = 1.2f; // the water stands over the parts: the column is whole
    float over = 0;
    for (const s0surface::Vertex& v : s0surface::Build(s, {}).verts) over = std::max(over, v.x);
    EXPECT_GE(over, 4.0f - 1e-4f);
}

// (#5854) A shore column with a millimetre of water is a bank like a dry one, not a square hole.
TEST(S0Surface, AColumnTooThinToDrawIsStillABank) {
    s0snap::Snapshot s = Flat(8);
    for (s0snap::Column& c : s.col) c.bedM = 3;
    Fill(s, 3, 3, 1, 1);
    Fill(s, 4, 3, 3, 0.001f);
    EXPECT_NE(s0surface::Build(s, {}).drawn[3 * 8 + 4], 0);
}

TEST(S0Surface, NoBankOverLowerGroundAndNothingInADryBox) {
    s0snap::Snapshot s = Flat(8);
    EXPECT_TRUE(s0surface::Build(s, {}).verts.empty());
    Fill(s, 3, 3, 3, 1); // its neighbours' beds (1 m) are far under it: no bank, and no front onto them
    EXPECT_EQ(s0surface::Build(s, {}).verts.size(), 6u);
}

TEST(S0Surface, NeighboursShareCornersAndADropKeepsEachLevel) {
    s0snap::Snapshot s = Flat(8);
    for (s0snap::Column& c : s.col) c.bedM = 0.45f; // under both waters, not level with them: no bank, no open edge
    Fill(s, 2, 2, 1, 0.1f);
    Fill(s, 3, 2, 1, 0.2f);
    s0surface::Mesh m = s0surface::Build(s, {});
    ASSERT_EQ(m.walls, 0);
    for (const s0surface::Vertex& v : m.verts)
        if (v.x == 3) EXPECT_NEAR(v.z, 1.15f, 1e-5f);
    Fill(s, 3, 2, 4, 0.2f); // a rock step
    m = s0surface::Build(s, {});
    EXPECT_GT(m.walls, 0);
    for (const s0surface::Vertex& v : m.verts) EXPECT_TRUE(std::fabs(v.z - 1.1f) < 1e-5f || std::fabs(v.z - 4.2f) < 1e-5f) << v.z;
}

// (#5854) Two parts touching at a corner: the water on one side draws nothing past the corner.
TEST(S0Surface, ACutColumnsWaterStopsAtACorner) {
    s0snap::Snapshot s = Flat(8);
    Fill(s, 3, 3, 1, 0.5f);
    s0snap::CutColumn c;
    c.i = c.j = 3;
    c.topM = 3;
    for (int b = 0; b < 8; ++b) c.open[(size_t)b] = 0x00ff; // the south-west quarter
    s.cut.push_back(c);
    const s0surface::Mesh m = s0surface::Build(s, {});
    ASSERT_FALSE(m.verts.empty());
    for (size_t n = 0; n + 2 < m.verts.size(); n += 3) {
        const float x = (m.verts[n].x + m.verts[n + 1].x + m.verts[n + 2].x) / 3, y = (m.verts[n].y + m.verts[n + 1].y + m.verts[n + 2].y) / 3;
        EXPECT_FALSE(x > 3.5f && y > 3.5f) << x << "," << y; // the north-east quarter is dry
    }
}

// A wall closes a step on each of the four sides, facing out over the lower water; where a drop falls, only the lip's water.
TEST(S0Surface, AWallClosesAStepAndTheFrontOfALip) {
    const int di[4] = { -1, 1, 0, 0 }, dj[4] = { 0, 0, -1, 1 }; // s0snap::Face
    for (int f = 0; f < 4; ++f) {
        s0snap::Snapshot s = Flat(8);
        for (s0snap::Column& c : s.col) c.bedM = 0.45f; // under both waters, not level with them: no bank, no open edge
        Fill(s, 3, 3, 4, 1.0f);
        Fill(s, 3 + di[f], 3 + dj[f], 1, 1.0f);
        const auto wall = [&](float bottom, float top = 5.0f) {
            const s0surface::Mesh m = s0surface::Build(s, {});
            ASSERT_EQ(m.walls, 1) << f;
            ASSERT_EQ(m.verts.size(), 18u) << f;
            ASSERT_EQ(m.tiles.size(), 1u);
            EXPECT_EQ(m.tiles[0].top, 2 * 6);
            const s0surface::Vertex* w = &m.verts[12];
            float lo = 1e9f, hi = -1e9f;
            for (int k = 0; k < 6; ++k) { lo = std::min(lo, w[k].z); hi = std::max(hi, w[k].z); }
            EXPECT_FLOAT_EQ(lo, bottom) << f;
            EXPECT_FLOAT_EQ(hi, top) << f;
            const Vector3 a = { w[1].x - w[0].x, w[1].y - w[0].y, w[1].z - w[0].z }, b = { w[2].x - w[0].x, w[2].y - w[0].y, w[2].z - w[0].z };
            const Vector3 n = Vector3Normalize(Vector3CrossProduct(a, b));
            EXPECT_NEAR(n.x, di[f], 1e-5f) << f; // counter-clockwise seen from the lower side
            EXPECT_NEAR(n.y, dj[f], 1e-5f) << f;
        };
        wall(2.0f); // the lower water
        s0snap::Drop d;
        d.i = d.j = 3;
        d.face = (uint8_t)f;
        d.q = 1;
        d.lipDepthM = 1;
        s.drop.push_back(d);
        wall(4.0f, 5.0f - fallstrands::kBendMaxM); // the lip's bed, under the water bent down to it
        s.col[(size_t)(3 + dj[f]) * 8 + 3 + di[f]] = s0snap::Column{}; // a dry foot: the lip's front is still closed
        const s0surface::Mesh m = s0surface::Build(s, {});
        EXPECT_EQ(m.walls, 1) << f;
    }
}

// No lid half way down the fall and no walls from it to the pool: that water is the sheet's. The old water stays out there.
TEST(S0Surface, NothingLevelOnACliffsFace) {
    const s0snap::Snapshot s = Cliff();
    const s0surface::Mesh m = s0surface::Build(s, {});
    ASSERT_FALSE(m.verts.empty());
    for (const s0surface::Vertex& v : m.verts) EXPECT_TRUE(v.z < 12.8f || v.z > 21.4f) << v.x << "," << v.y << "," << v.z;
    const std::vector<float> floor = s0surface::Floor(s, m);
    for (int j = 2; j <= 5; ++j) {
        EXPECT_EQ(m.drawn[(size_t)j * 8 + 4], 0);
        EXPECT_FLOAT_EQ(floor[(size_t)j * s0surface::kMaxColumns + 4], 16.77f);
        int front = 0; // the lip's water is closed towards the cliff though no drop is listed
        for (const s0surface::Mesh::Tile& t : m.tiles)
            for (int k = t.first + t.top; k < t.first + t.top + t.walls * 6; k += 6)
                front += m.verts[k].nx == -1 && m.verts[k].x == 5 && std::min(m.verts[k].y, m.verts[k + 1].y) == j;
        EXPECT_EQ(front, 1) << j;
    }
}

// A dry bank beside two waters a step apart takes the level of one, not a height between them, and none where the drawn
// ground falls away from under it (the bank at the lip's corner).
TEST(S0Surface, ABankNeverFloatsBetweenTwoWaters) {
    s0snap::Snapshot s = Cliff();
    s0surface::Mesh m = s0surface::Build(s, {});
    EXPECT_EQ(m.drawn[1 * 8 + 4], 1); // on the cliff: at the pool's level
    EXPECT_EQ(m.drawn[1 * 8 + 5], 0);
    EXPECT_EQ(m.drawn[1 * 8 + 6], 1);
    s = Flat(8); // a ridge at x = 4 between a pool at 4 m and one at 2 m
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 8; ++i) {
            if (i == 4) s.col[(size_t)j * 8 + i].bedM = 5;
            else Fill(s, i, j, i < 4 ? 3.5f : 1.0f, i < 4 ? 0.5f : 1.0f);
        }
    m = s0surface::Build(s, {});
    EXPECT_EQ(m.drawn[3 * 8 + 4], 1);
    for (const s0surface::Vertex& v : m.verts) EXPECT_TRUE(std::fabs(v.z - 2) < 1e-4f || std::fabs(v.z - 4) < 1e-4f) << v.z;
}

// Cracks between the tops of a mesh: two sides that no other top triangle shares, lying over each other in plan at
// different heights, with no wall at both ends of the first. A side with nothing over or under it is the water's outline, and
// the box's own sides (n columns a side) have nothing beyond them.
static int Cracks(const s0surface::Mesh& m, int n) {
    using P = std::array<long, 3>;
    const auto at = [](const s0surface::Vertex& v) { return P{ std::lround(v.x * 1e3), std::lround(v.y * 1e3), std::lround(v.z * 1e3) }; };
    std::map<std::pair<P, P>, int> sides;
    std::set<P> walls;
    for (const s0surface::Mesh::Tile& t : m.tiles) {
        for (int k = t.first; k < t.first + t.top; k += 3)
            for (int e = 0; e < 3; ++e) {
                const P a = at(m.verts[k + e]), b = at(m.verts[k + (e + 1) % 3]);
                if (a != b) ++sides[a < b ? std::pair{ a, b } : std::pair{ b, a }];
            }
        for (int k = t.first + t.top; k < t.first + t.top + t.walls * 6; ++k) walls.insert(at(m.verts[k]));
    }
    std::vector<std::pair<P, P>> open;
    for (const auto& [side, count] : sides)
        if (count % 2) open.push_back(side);
    int cracks = 0;
    for (const auto& [a, b] : open) {
        const double x = 0.5 * (a[0] + b[0]), y = 0.5 * (a[1] + b[1]), z = 0.5 * (a[2] + b[2]); // mm
        const auto boxSide = [&](int c) { return a[c] == b[c] && (a[c] == 0 || a[c] == n * 1000); };
        if (boxSide(0) || boxSide(1) || (walls.count(a) && walls.count(b))) continue;
        for (const auto& [c, d] : open) {
            if (c == a && d == b) continue;
            const double ux = d[0] - c[0], uy = d[1] - c[1], len2 = ux * ux + uy * uy;
            if (!(len2 > 0)) continue;
            const double along = ((x - c[0]) * ux + (y - c[1]) * uy) / len2;
            if (along < 0 || along > 1 || std::fabs((x - c[0]) * uy - (y - c[1]) * ux) > 1.5 * std::sqrt(len2)) continue;
            const double there = c[2] + along * (d[2] - c[2]);
            if (std::fabs(there - z) <= 3) continue;
            ADD_FAILURE() << "side " << a[0] << "," << a[1] << "," << a[2] << " - " << b[0] << "," << b[1] << "," << b[2]
                          << " is " << there - z << " mm off the one over it";
            ++cracks;
            break;
        }
        if (cracks > 5) break;
    }
    return cracks;
}

// Wet and dry columns of uneven depths on one level bed: soft, plain and dry ones side by side, and no crack between them.
TEST(S0Surface, NoOpenSlitBetweenColumns) {
    constexpr int kN = 12; // two tiles a side, so their seams are in it
    uint32_t r = 1;
    for (int box = 0; box < 8; ++box) {
        s0snap::Snapshot s = Flat(kN);
        for (int j = 0; j < kN; ++j)
            for (int i = 0; i < kN; ++i) {
                r = r * 1664525u + 1013904223u;
                if ((r >> 8) % 4) Fill(s, i, j, 1, 0.05f + (r >> 24) / 200.0f);
            }
        const s0surface::Mesh m = s0surface::Build(s, {});
        ASSERT_EQ(m.tiles.size(), 4u);
        EXPECT_EQ(Cracks(m, kN), 0) << box;
    }
}

// Whether the water shows at (x, y) over level ground: a top triangle there is above it.
static bool Shows(const s0surface::Mesh& m, float x, float y, float ground = 1.0f) {
    for (const s0surface::Mesh::Tile& t : m.tiles)
        for (int k = t.first; k < t.first + t.top; k += 3) {
            const s0surface::Vertex &a = m.verts[k], &b = m.verts[k + 1], &c = m.verts[k + 2];
            const float area = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
            const float u = ((x - a.x) * (c.y - a.y) - (y - a.y) * (c.x - a.x)) / area;
            const float v = ((b.x - a.x) * (y - a.y) - (b.y - a.y) * (x - a.x)) / area;
            if (u >= -1e-5f && v >= -1e-5f && u + v <= 1 + 1e-5f && a.z + u * (b.z - a.z) + v * (c.z - a.z) > ground) return true;
        }
    return false;
}

// Thin water in columns i < 6 on flat dry ground: a straight edge inside column 5, farther out the fuller the column.
TEST(S0Surface, TheEdgeMovesInsideAColumnWithItsFill) {
    for (const float depth : { 0.05f, 0.2f }) {
        s0snap::Snapshot s = Flat(12);
        for (int j = 0; j < 12; ++j)
            for (int i = 0; i < 6; ++i) Fill(s, i, j, 1, depth);
        const s0surface::Mesh m = s0surface::Build(s, {});
        const float edge = 5.5f + 0.5f * depth / (depth + s0surface::kSinkM);
        for (float y = 2.03f; y < 10; y += 0.17f) {
            EXPECT_TRUE(Shows(m, edge - 0.02f, y)) << depth << " " << y;
            EXPECT_FALSE(Shows(m, edge + 0.02f, y)) << depth << " " << y;
        }
        int below = 0;
        for (const s0surface::Vertex& v : m.verts) {
            EXPECT_LE(v.x, 6.0f);
            if (v.z >= 1 || v.y == 0 || v.y == 12) continue; // the box's sides have no column beyond
            EXPECT_EQ(v.x, 6.0f);
            EXPECT_NEAR(v.z, 1 - s0surface::kSinkM, 1e-5f);
            EXPECT_EQ(v.depth, 0.0f);
            ++below;
        }
        EXPECT_GT(below, 0);
    }
}

// Columns wet at i <= j, thin: no tooth at an outer stair corner, water at the inner ones.
TEST(S0Surface, AStaircaseOfThinWaterHasNoTeeth) {
    s0snap::Snapshot s = Flat(12);
    for (int j = 0; j < 12; ++j)
        for (int i = 0; i <= j; ++i) Fill(s, i, j, 1, 0.2f);
    const s0surface::Mesh m = s0surface::Build(s, {});
    EXPECT_EQ(m.walls, 0);
    for (int j = 2; j < 9; ++j) {
        EXPECT_FALSE(Shows(m, j + 0.95f, j + 0.05f)) << j; // the column's outer corner
        EXPECT_TRUE(Shows(m, j + 0.02f, j + 0.01f)) << j;  // beside the inner one
    }
}

// A lone thin column, and a one column wide stream, still show round their middles.
TEST(S0Surface, NarrowThinWaterStillShows) {
    s0snap::Snapshot s = Flat(8);
    Fill(s, 3, 3, 1, 0.2f);
    s0surface::Mesh m = s0surface::Build(s, {});
    EXPECT_EQ(m.verts.size(), 24u);
    EXPECT_TRUE(Shows(m, 3.7f, 3.5f));
    EXPECT_FALSE(Shows(m, 3.85f, 3.5f));
    EXPECT_FALSE(Shows(m, 3.1f, 3.1f));
    for (int i = 1; i < 7; ++i) Fill(s, i, 3, 1, 0.2f);
    m = s0surface::Build(s, {});
    for (float x = 1.5f; x <= 6.5f; x += 0.25f) EXPECT_TRUE(Shows(m, x, 3.5f)) << x;
    EXPECT_FALSE(Shows(m, 4.0f, 3.95f));
}

// Dry ground a ledge lower or a rock step higher: the sheet neither goes down past it nor under it.
TEST(S0Surface, NoSheetPastALedgeOrARockStep) {
    for (const float bed : { 0.4f, 1.8f }) {
        s0snap::Snapshot s = Flat(12);
        for (s0snap::Column& c : s.col) c.bedM = bed;
        for (int j = 0; j < 12; ++j)
            for (int i = 0; i < 6; ++i) Fill(s, i, j, 1, 0.2f);
        const s0surface::Mesh m = s0surface::Build(s, {});
        ASSERT_FALSE(m.verts.empty());
        for (const s0surface::Vertex& v : m.verts) {
            EXPECT_NEAR(v.z, 1.2f, 1e-5f) << bed << " " << v.x;
            if (bed < 1) EXPECT_LE(v.x, 6.0f);
        }
    }
}

// Thin water lies on the drawn ground; deep water keeps the solver's level, so a lake over an uneven bed is flat.
TEST(S0Surface, ThinWaterFollowsTheDrawnGroundAndALakeIsFlat) {
    s0snap::Snapshot s = Flat(8);
    std::vector<int64_t> ground(64, 1100000); // drawn 0.1 m over the solver's bed
    Fill(s, 1, 1, 1, 0.2f);
    for (int j = 3; j < 8; ++j)
        for (int i = 3; i < 8; ++i) Fill(s, i, j, 1, 2.0f);
    const s0surface::Mesh m = s0surface::Build(s, ground);
    ASSERT_FALSE(m.verts.empty());
    int thin = 0;
    for (const s0surface::Vertex& v : m.verts)
        if (v.x == 1.5f && v.y == 1.5f) { EXPECT_NEAR(v.z, 1.3f, 1e-5f); ++thin; }
    EXPECT_GT(thin, 0);
    int middle = 0;
    for (const s0surface::Vertex& v : m.verts)
        if (v.x >= 5 && v.x <= 6 && v.y >= 5 && v.y <= 6) { EXPECT_NEAR(v.z, 3.0f, 1e-5f); ++middle; }
    EXPECT_GT(middle, 0);
}

// (#6025) A 12 x 12 box, level bed at 1 m, 2 m of water in columns i < 6 and depth m in the others.
static s0snap::Snapshot FrontBox(float depth) {
    s0snap::Snapshot s = Flat(12);
    for (int j = 0; j < 12; ++j)
        for (int i = 0; i < 12; ++i)
            if (i < 6) Fill(s, i, j, 1, 2.0f);
            else if (depth > 0) Fill(s, i, j, 1, depth);
    return s;
}

// The height of the vertices at x in the rows round y = 6: one height, or the test fails.
static float HeightAt(const s0surface::Mesh& m, float x) {
    float lo = 1e9f, hi = -1e9f;
    for (const s0surface::Vertex& v : m.verts)
        if (v.x == x && v.y >= 4 && v.y <= 8) { lo = std::min(lo, v.z); hi = std::max(hi, v.z); }
    EXPECT_NEAR(lo, hi, 1e-4f) << x;
    return lo;
}

// Over level ground a step is one slope, no wall, and no more than 5/16 of the step off the solved water at a column's middle.
TEST(S0Surface, AMovingStepOverLevelGroundIsASlope) {
    const s0surface::Mesh m = s0surface::Build(FrontBox(0.2f), {});
    EXPECT_EQ(m.walls, 0);
    EXPECT_NEAR(HeightAt(m, 4), 3.0f, 1e-4f);
    EXPECT_NEAR(HeightAt(m, 5), 2.775f, 1e-4f);
    EXPECT_NEAR(HeightAt(m, 6), 2.1f, 1e-4f);
    EXPECT_NEAR(HeightAt(m, 7), 1.425f, 1e-4f);
    EXPECT_NEAR(HeightAt(m, 8), 1.2f, 1e-4f);
    float most = 0;
    for (int i = 1; i < 11; ++i)
        most = std::max(most, std::fabs(0.5f * (HeightAt(m, (float)i) + HeightAt(m, (float)i + 1)) - (i < 6 ? 3.0f : 1.2f)));
    EXPECT_GT(most, 0.5f);
    EXPECT_LE(most, 5.0f / 16 * 1.8f + 1e-4f);
}

TEST(S0Surface, ADryBedFrontEndsUnderTheGround) {
    const s0surface::Mesh m = s0surface::Build(FrontBox(0), {});
    EXPECT_EQ(m.walls, 0);
    EXPECT_NEAR(HeightAt(m, 5), 3.0f, 1e-4f);
    EXPECT_NEAR(HeightAt(m, 6), 1.0f - s0surface::kSinkM, 1e-4f); // under the ground: the terrain cuts the edge
    EXPECT_EQ(m.drawn[5 * 12 + 6], 0);
    for (const s0surface::Vertex& v : m.verts) {
        EXPECT_LE(v.x, 6.0f);
        if (v.x == 6) EXPECT_NEAR(v.depth, 0.0f, 1e-4f);
    }
}

// 1 m of water in columns i < 6, then h6 m in column 6 and h7 m in column 7 (0: dry), level bed at 1 m.
static s0surface::Mesh Front(float h6, float h7) {
    s0snap::Snapshot s = Flat(12);
    for (int j = 0; j < 12; ++j) {
        for (int i = 0; i < 6; ++i) Fill(s, i, j, 1, 1.0f);
        if (h6 > 0) Fill(s, 6, j, 1, h6);
        if (h7 > 0) Fill(s, 7, j, 1, h7);
    }
    return s0surface::Build(s, {});
}

// Where the sheet ends, in the rows round y = 6.
static float Edge(const s0surface::Mesh& m) {
    float x = 0;
    for (const s0surface::Vertex& v : m.verts)
        if (v.y >= 4 && v.y <= 8) x = std::max(x, v.x);
    return x;
}

// The largest (dir 1) or smallest (dir -1) x where the water on the line y is 2 cm deep. -+1e9: none.
static float Line2cm(const s0surface::Mesh& m, float y, int dir) {
    float best = -1e9f;
    for (const s0surface::Mesh::Tile& t : m.tiles)
        for (int k = t.first; k < t.first + t.top; k += 3) {
            float x[3], d[3];
            int n = 0;
            for (int e = 0; e < 3; ++e) {
                const s0surface::Vertex &a = m.verts[k + e], &b = m.verts[k + (e + 1) % 3];
                if ((a.y - y) * (b.y - y) > 0 || a.y == b.y) continue;
                const float f = (y - a.y) / (b.y - a.y);
                x[n] = (float)dir * (a.x + f * (b.x - a.x));
                d[n++] = a.depth + f * (b.depth - a.depth);
            }
            for (int u = 0; u < n; ++u)
                for (int w = 0; w < n; ++w) {
                    if (d[u] >= s0surface::kMinDepthM) best = std::max(best, x[u]);
                    else if (d[w] >= s0surface::kMinDepthM)
                        best = std::max(best, x[u] + (x[w] - x[u]) * (s0surface::kMinDepthM - d[u]) / (d[w] - d[u]));
                }
        }
    return (float)dir * best;
}

// Water at i <= 4 and i + j * slant running east at v m/s: `behind` m deep, then two front columns.
static s0snap::Snapshot Running(int n, float first, float behind, int slant, float v = 1.0f) {
    s0snap::Snapshot s = Flat(n);
    for (int j = 0; j < n; ++j) {
        const int front = 9 - slant * j;
        for (int i = 0; i <= front; ++i) {
            Fill(s, i, j, 1, i == front ? first : i == front - 1 ? 0.5f * (first + behind) : behind);
            s.col[(size_t)j * n + i].velX = v;
        }
    }
    return s;
}

// The drawn 2 cm line is within half a column of the far edge of the last wet column, straight and diagonal fronts, where
// the water behind is as deep as the front's or deeper by little.
TEST(S0Surface, ARunningFrontIsDrawnWithinHalfAColumnEitherWay) {
    for (const int slant : { 0, 1 })
        for (const float behind : { 0.1f, 0.4f, 1.5f })
            for (const float first : { 0.021f, 0.03f, 0.05f, 0.1f, 0.2f, 0.4f }) {
                const s0surface::Mesh m = s0surface::Build(Running(14, first, behind, slant), {});
                for (int j = 3; j <= 7; ++j) {
                    const float off = Line2cm(m, j + 0.5f, 1) - (float)(10 - slant * j);
                    EXPECT_LE(off, 0.5f + 1e-3f) << slant << " first " << first << " behind " << behind << " row " << j;
                    EXPECT_GE(off, -0.5f - 1e-3f) << slant << " first " << first << " behind " << behind << " row " << j;
                }
            }
}

// A shore at rest is drawn as with no velocity field at all, the lead comes in gradually with speed, and a wall, a block or
// a listed drop gets none.
TEST(S0Surface, OnlyRunningWaterOnOpenGroundLeads) {
    const auto build = [](s0snap::Snapshot s) { return s0surface::Build(s, {}); };
    const s0surface::Mesh still = build(Running(14, 0.3f, 0.3f, 0, 0));
    const s0surface::Mesh slow = build(Running(14, 0.3f, 0.3f, 0, s0surface::kFrontStillMps));
    ASSERT_EQ(still.verts.size(), slow.verts.size());
    for (size_t k = 0; k < still.verts.size(); ++k) {
        EXPECT_EQ(still.verts[k].x, slow.verts[k].x);
        EXPECT_EQ(still.verts[k].z, slow.verts[k].z);
        EXPECT_LE(still.verts[k].x, 10.0f);
    }
    float last = Line2cm(still, 6.5f, 1);
    for (int k = 1; k <= 60; ++k) {
        const float x = Line2cm(build(Running(14, 0.3f, 0.3f, 0, 0.01f * k)), 6.5f, 1);
        EXPECT_GE(x, last - 1e-4f) << k;
        EXPECT_LE(x - last, 0.05f) << k;
        last = x;
    }
    EXPECT_GT(last, 10.2f);
    // Ground over the water but about level with its bed (0.3 m up, water 0.1 m), and a ledge with no listed drop.
    for (const float bed : { 1.3f, 0.3f }) {
        s0snap::Snapshot s = Running(14, 0.1f, 0.1f, 0);
        for (int j = 0; j < 14; ++j) Dry(s, 10, j, bed);
        for (const s0surface::Vertex& v : build(s).verts)
            if (v.depth > 1e-4f) EXPECT_LE(v.x, 10.0f + 1e-4f) << bed << " " << v.y;
    }
    for (const int what : { 0, 1, 2 }) { // a wall, a single block, a listed drop
        s0snap::Snapshot s = Running(14, 0.3f, 0.3f, 0);
        for (int j = 0; j < 14; ++j) {
            if (what == 0 || (what == 1 && j == 6)) Dry(s, 10, j, 2.0f);
            if (what == 2) {
                s0snap::Drop d{};
                d.i = 9;
                d.j = j;
                d.face = s0snap::kEast;
                d.q = 1;
                d.lipDepthM = 0.3f;
                s.drop.push_back(d);
            }
        }
        const s0surface::Mesh m = build(s);
        for (const s0surface::Vertex& v : m.verts)
            if (v.depth > 1e-4f && (what != 1 || (v.y >= 6 && v.y <= 7))) EXPECT_LE(v.x, 10.0f + 1e-4f) << what << " " << v.y;
    }
}

// Water running north-east at a corner, its east and north neighbours open and the diagonal one a pit, a low ledge or a
// block; and a drop in one row only, where the row beside shares its corners: nothing is drawn over it.
TEST(S0Surface, NoLeadOverADiagonalOrFromTheRowBeside) {
    const auto corner = [](float bed) {
        s0snap::Snapshot s = Flat(12);
        for (int j = 0; j <= 5; ++j)
            for (int i = 0; i <= 5; ++i) {
                Fill(s, i, j, 1, 0.3f);
                s.col[(size_t)j * 12 + i].velX = s.col[(size_t)j * 12 + i].velY = 1;
            }
        Dry(s, 6, 6, bed);
        return s0surface::Build(s, {});
    };
    const auto inside = [](const s0surface::Mesh& m) { // vertices over the column diagonal to the corner
        int n = 0;
        for (const s0surface::Vertex& v : m.verts) n += v.x > 6.001f && v.y > 6.001f && v.x < 6.9f && v.y < 6.9f;
        return n;
    };
    EXPECT_GT(inside(corner(1.0f)), 0); // open ground: the corner is led there
    for (const float bed : { 0.3f, 1.4f, 3.0f }) EXPECT_EQ(inside(corner(bed)), 0) << bed;
    for (const float below : { 0.0f, 0.1f }) { // a ledge in row 6 alone, dry and with water under it
        s0snap::Snapshot s = Running(14, 0.3f, 0.3f, 0);
        Dry(s, 10, 6, 0.3f);
        if (below > 0) Fill(s, 10, 6, 0.3f, below);
        const s0surface::Mesh m = s0surface::Build(s, {});
        for (const s0surface::Vertex& v : m.verts)
            if (v.z > 1.001f && (v.y == 6 || v.y == 7)) EXPECT_LE(v.x, 10.0f + 1e-4f) << below << " " << v.y;
        EXPECT_GT(Line2cm(m, 3.5f, 1), 10.2f);
    }
}

// Down a slope of up to 15 degrees a led edge goes down with the ground.
TEST(S0Surface, ALedEdgeDoesNotFloatDownASlope) {
    for (const int slant : { 0, 1 })
        for (const float degrees : { 5.0f, 10.0f, 15.0f })
            for (const float depth : { 0.03f, 0.1f, 0.3f, 1.0f }) {
                constexpr int n = 14;
                const float per = std::tan(degrees * 3.14159265f / 180);
                const auto groundAt = [&](float x) { return 10.0f - per * (x - 0.5f); };
                s0snap::Snapshot s = Flat(n);
                for (int j = 0; j < n; ++j)
                    for (int i = 0; i < n; ++i) {
                        if (i <= 9 - slant * j) {
                            Fill(s, i, j, groundAt(i + 0.5f), depth);
                            s.col[(size_t)j * n + i].velX = 1;
                        } else Dry(s, i, j, groundAt(i + 0.5f));
                    }
                float most = -1e9f, far = 0;
                for (const s0surface::Vertex& v : s0surface::Build(s, {}).verts) {
                    if (v.y < 3 || v.y > 8) continue;
                    const float front = 10.0f - (float)slant * std::floor(v.y - 1e-3f); // on a row's edge: the longer row
                    if (v.x <= front + 1e-3f) continue;
                    far = std::max(far, v.x - front);
                    most = std::max(most, v.z - groundAt(v.x));
                }
                EXPECT_GT(far, 0.2f) << slant << " " << degrees << " " << depth;
                EXPECT_LE(most, 0.02f) << slant << " " << degrees << " " << depth;
            }
}

// A thin front column running back, along its front or on: no triangle's middle past the outline its corners make.
TEST(S0Surface, AThinFrontRunningBackOrAcrossHasNoScallop) {
    for (const float first : { 0.02f, 0.03f, 0.05f })
        for (const float speed : { 0.15f, 0.3f, 1.0f })
            for (const int way : { 0, 1, 2 }) { // back, across, on
                s0snap::Snapshot s = Running(14, first, 0.3f, 0, 0);
                for (s0snap::Column& c : s.col)
                    if (c.depthM > 0) (way == 1 ? c.velY : c.velX) = way == 0 ? -speed : speed;
                const s0surface::Mesh m = s0surface::Build(s, {});
                float edge = 0; // the corners of row 6
                for (const s0surface::Vertex& v : m.verts)
                    if (v.y == 6 || v.y == 7) edge = std::max(edge, v.x);
                for (const s0surface::Vertex& v : m.verts)
                    if (v.y > 6 && v.y < 7) EXPECT_LE(v.x, edge + 0.01f) << first << " " << speed << " " << way;
            }
}

// A dam break on a level dry bed, tick by tick from the solver: where the drawn 2 cm line is against the far edge of the
// solver's last wet column, and how far it moves in one tick.
// (#6024) The height of the mesh's tops at (x, y), -999 where there is none.
float TopAt(const s0surface::Mesh& m, float x, float y) {
    float z = -999;
    for (const s0surface::Mesh::Tile& t : m.tiles)
        for (int k = t.first; k < t.first + t.top; k += 3) {
            const s0surface::Vertex &a = m.verts[k], &b = m.verts[k + 1], &c = m.verts[k + 2];
            const float area = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
            if (std::fabs(area) < 1e-6f) continue;
            const float wb = ((x - a.x) * (c.y - a.y) - (y - a.y) * (c.x - a.x)) / area;
            const float wc = ((b.x - a.x) * (y - a.y) - (b.y - a.y) * (x - a.x)) / area;
            if (wb >= -1e-4f && wc >= -1e-4f && wb + wc <= 1.0001f) z = std::max(z, a.z + wb * (b.z - a.z) + wc * (c.z - a.z));
        }
    return z;
}

// (#6024) Water 1.6 m higher at x >= 3 than at x < 3, along row y = 2 on a bed of 8.5; dry ground beside it.
s0snap::Snapshot Step(float bankM) {
    s0snap::Snapshot s = Flat(8);
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 8; ++i) {
            if (j == 2) Fill(s, i, j, 8.5f, i >= 3 ? 4.3f : 1.3f);
            else Dry(s, i, j, 13);
        }
    Dry(s, 3, 3, bankM);
    return s;
}

// (#6024) Bank (3, 3) stands at 10.55, its water to the south-west. Its south-east corner touches only the higher water,
// (12.05 + 12.8) / 2 = 12.425, which is its own too. A ledge at 10 east of the bank hides no more than
// (13 + 10) / 2 + kJoinM = 12, so the corner stays at the bank's level.
TEST(S0Surface, ABankCornerIsNotRaisedPastALedge) {
    s0snap::Snapshot s = Step(13);
    Dry(s, 4, 3, 10);
    EXPECT_NEAR(TopAt(s0surface::Build(s, {}), 3.999f, 3.001f), 10.55f, 0.01f);
}

// (#6024) The same corner on a bank of 12 with ground of 13 east of it: the ground beside hides 12.425, the bank's own
// ground is under it.
TEST(S0Surface, ABankCornerIsNotRaisedOverItsGround) {
    EXPECT_NEAR(TopAt(s0surface::Build(Step(12), {}), 3.999f, 3.001f), 10.55f, 0.01f);
}

// (#6024) Water running along x has a normal with no north or south part, also on its north edge beside a bank square
// tipped from 11 down to 10.
TEST(S0Surface, ATippedBankSquareDoesNotShadeTheWater) {
    s0snap::Snapshot s = Flat(8);
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 8; ++i) {
            if (j == 2) Fill(s, i, j, 9, i <= 3 ? 2.4f : 0.8f);
            else Dry(s, i, j, 13);
        }
    const s0surface::Mesh m = s0surface::Build(s, {});
    int seen = 0;
    float tilt = 0;
    for (const s0surface::Mesh::Tile& t : m.tiles)
        for (int k = t.first; k < t.first + t.top; k += 3) {
            if (m.verts[k].y + m.verts[k + 1].y + m.verts[k + 2].y > 9) continue; // the water's triangles only
            for (int e = 0; e < 3; ++e) {
                const s0surface::Vertex& v = m.verts[k + e];
                if (std::fabs(v.x - 5) > 1e-3f || std::fabs(v.y - 3) > 1e-3f) continue;
                EXPECT_NEAR(v.z, 10.0f, 0.01f);
                tilt = std::max(tilt, std::fabs(v.ny));
                ++seen;
            }
        }
    EXPECT_GT(seen, 0);
    EXPECT_LT(tilt, 0.05f);
}

// (#6024) A wave of 2 m running along a filled trench, as solved: between the water and its own bank columns there is no
// vertical face in any tick, no vertex stands higher than the smoothed level of the columns round it, and its front moves a
// part of a column.
TEST(S0Surface, AWaveInATrenchHasNoPanelsBesideItsBanks) {
    constexpr int n = 40, i0 = 6, i1 = 8; // the trench: columns i0..i1, floor 9, banks 13
    swe::Config cfg;
    cfg.nx = cfg.ny = n;
    swe::Grid g(cfg);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            const bool trench = i >= i0 && i <= i1;
            g.setBedUm(i, j, trench ? 9000000 : 13000000);
            if (trench) g.setDepthUm(i, j, j < 8 ? 3400000 : 1400000);
        }
    float last = 0, jump = 0, far = 0, first = 0, over[2] = {};
    int walls = 0, ticks = 0;
    for (int t = 0; t < 400; ++t) {
        g.step(25000);
        s0snap::Snapshot s = Flat(n);
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) {
                const bool trench = i >= i0 && i <= i1;
                if (!trench) { Dry(s, i, j, 13); continue; }
                Fill(s, i, j, 9, (float)g.depthUm(i, j) * 1e-6f);
            }
        const s0surface::Mesh m = s0surface::Build(s, {});
        walls += m.walls;
        // A column's level as drawn: its surface smoothed [1 2 1] / 4 along the trench (every row of it is wet).
        const auto smoothed = [&](int i, int j) {
            float z = s.at(i, j).surfM;
            for (const int o : { j - 1, j + 1 })
                if (o >= 0 && o < n) z += 0.25f * (s.at(i, o).surfM - s.at(i, j).surfM);
            return z;
        };
        for (const s0surface::Vertex& v : m.verts)
            for (int r = 0; r < 2; ++r) { // the trench's columns whose centre is within r + 0.5 of the vertex
                float local = 0;
                for (int j = std::max(0, (int)std::ceil(v.y - r - 1.001f)); j < n && j + 0.5f <= v.y + r + 0.501f; ++j)
                    for (int i = std::max(i0, (int)std::ceil(v.x - r - 1.001f)); i <= i1 && i + 0.5f <= v.x + r + 0.501f; ++i)
                        local = std::max(local, smoothed(i, j));
                if (local > 0) over[r] = std::max(over[r], v.z - local);
            }
        float x = 0; // the front: the farthest place along the middle still over half the bore (about 11.2 behind it, 10.4 ahead)
        for (float y = 2; y < n - 2; y += 0.05f)
            if (TopAt(m, i0 + 1.5f, y) >= 10.8f) x = y;
        if (x > 26) break; // short of the far end, where it turns back
        if (t > 40) {
            jump = std::max(jump, std::fabs(x - last));
            if (!ticks) first = x;
            far = x;
            ++ticks;
        }
        last = x;
    }
    printf("trench wave: %d faces, over the local level %.3f / %.3f m, largest move of the front in a tick %.2f m, %.3f m a tick over %d ticks\n",
           walls, over[0], over[1], jump, (far - first) / std::max(1, ticks), ticks);
    EXPECT_GT(ticks, 60);
    EXPECT_EQ(walls, 0);
    EXPECT_LE(over[1], 1e-3f);
    EXPECT_LE(jump, 0.5f);
}

// (#6024) A dry wall between two pools is not their water: its square keeps its height and does not go up to the higher one.
TEST(S0Surface, ADryWallBetweenTwoPoolsKeepsItsHeight) {
    s0snap::Snapshot s = Flat(8);
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 8; ++i) {
            if (i == 4) Dry(s, i, j, 13);
            else Fill(s, i, j, 9, i < 4 ? 3.4f : 1.0f);
        }
    const s0surface::Mesh m = s0surface::Build(s, {});
    EXPECT_EQ(m.walls, 0);
    for (const s0surface::Vertex& v : m.verts) EXPECT_TRUE(std::fabs(v.z - 10.0f) < 1e-3f || std::fabs(v.z - 12.4f) < 1e-3f) << v.x << "," << v.z;
    for (float y = 1.5f; y < 7; ++y) {
        EXPECT_NEAR(TopAt(m, 3.9f, y), 12.4f, 1e-3f);
        EXPECT_EQ(TopAt(m, 4.5f, y), -999.0f); // (#6340) the wall's square stays at 10, under its ground: not drawn
    }
}

TEST(S0Surface, ADamBreaksFrontTickByTick) {
    for (const int slant : { 0, 1 })
        for (const int h0um : { 100000, 500000, 2000000 }) {
            constexpr int n = 48;
            swe::Config cfg;
            cfg.nx = cfg.ny = n;
            swe::Grid g(cfg);
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i) {
                    g.setBedUm(i, j, 1000000);
                    if (i + slant * j < (slant ? 30 : 12)) g.setDepthUm(i, j, h0um);
                }
            const int j = 20;
            float last = 0, lo = 0, hi = 0, jump = 0, back = 0, firstX = 0, lastX = 0;
            int ticks = 0, at = 0;
            for (int t = 0; t < 600; ++t) {
                g.step(25000);
                s0snap::Snapshot s = Flat(n);
                for (int b = 0; b < n; ++b)
                    for (int a = 0; a < n; ++a) {
                        if (g.depthUm(a, b) <= 0) continue;
                        Fill(s, a, b, 1, (float)g.depthUm(a, b) * 1e-6f);
                        s.col[(size_t)b * n + a].velX = (float)g.velXMmS(a, b) * 1e-3f;
                        s.col[(size_t)b * n + a].velY = (float)g.velYMmS(a, b) * 1e-3f;
                    }
                int far = 0;
                while (far < n && s.at(far, j).depthM >= s0surface::kMinDepthM) ++far;
                if (far >= n - 4) break;
                const float x = Line2cm(s0surface::Build(s, {}), j + 0.5f, 1), off = x - (float)far;
                if (t > 8) { // once the break has a front
                    lo = std::min(lo, off);
                    hi = std::max(hi, off);
                    jump = std::max(jump, std::fabs(x - last));
                    back = std::max(back, last - x);
                    if (!ticks) { firstX = (float)far; at = t; }
                    lastX = (float)far;
                    ticks = t - at + 1;
                }
                last = x;
            }
            printf("dam break slant %d h0 %.1f m: off %.2f .. %.2f m, largest move in a tick %.2f m, back %.3f m, the solved "
                   "front %.3f m a tick over %d ticks\n", slant, h0um * 1e-6, lo, hi, jump, back, (lastX - firstX) / std::max(1, ticks), ticks);
            EXPECT_LE(back, 0.1f); // an advancing front never steps back: a lead that flickers would
            EXPECT_GE(lo, -0.5f - 1e-3f);
            EXPECT_LE(hi, 0.5f + 1e-3f);
            EXPECT_LE(jump, 1.0f); // under a column: the solver's own front moves a column at a time
        }
}

// The edge is as far into the front column as that column is full, and goes on without a jump as columns turn wet.
TEST(S0Surface, TheEdgeMovesThroughTheFrontColumnWithItsDepth) {
    EXPECT_NEAR(Edge(Front(0, 0)), 6.0f, 1e-4f);
    EXPECT_NEAR(Edge(Front(0.05f, 0)), 6.05f, 1e-4f);
    EXPECT_NEAR(Edge(Front(0.15f, 0)), 6.575f, 1e-4f);
    EXPECT_NEAR(Edge(Front(0.25f, 0)), 7.0f, 1e-4f);
    for (const float held : { 1.0f, 0.2f }) { // column 6 full, or not yet, when column 7 gets wet
        float last = 6;
        int steps = 0;
        const auto step = [&](float h6, float h7) {
            const float x = Edge(Front(h6, h7));
            EXPECT_GE(x, last - 1e-4f) << held << " " << h6 << " " << h7;
            EXPECT_LE(x - last, 0.125f) << held << " " << h6 << " " << h7;
            last = x;
            ++steps;
        };
        for (int k = 1; k * 0.01f < held - 1e-3f; ++k) step(k * 0.01f, 0);
        step(held, 0);
        for (int k = 1; k * 0.01f < held - 1e-3f; ++k) step(held, k * 0.01f);
        step(held, held);
        EXPECT_NEAR(last, 8.0f, 1e-4f) << held;
        EXPECT_GE(steps, 30);
    }
}

// A front of real water is drawn where it is, however deep the water behind: here 0.25 m behind 3 m ends at its far side.
TEST(S0Surface, ADeepRiversFrontIsNotDrawnBehindItsWater) {
    s0snap::Snapshot s = Flat(12);
    for (int j = 0; j < 12; ++j) {
        for (int i = 0; i < 6; ++i) Fill(s, i, j, 1, 3.0f);
        Fill(s, 6, j, 1, 1.0f);
        Fill(s, 7, j, 1, 0.25f);
    }
    EXPECT_NEAR(Edge(s0surface::Build(s, {})), 8.0f, 1e-4f);
}

// Every wet column is drawn, so a small dug stream shows: one column wide, a few cm deep, in a dry bed.
TEST(S0Surface, AThinStreamOneColumnWideIsDrawn) {
    s0snap::Snapshot s = Flat(12);
    for (int i = 0; i < 12; ++i) Fill(s, i, 5, 1, 0.03f);
    const s0surface::Mesh m = s0surface::Build(s, {});
    for (int i = 0; i < 12; ++i) EXPECT_EQ(m.drawn[5 * 12 + i], 1) << i;
}

// Nor does the height jump when the next column turns wet.
TEST(S0Surface, AFrontColumnTurningWetDoesNotJump) {
    const s0surface::Mesh a = s0surface::Build(FrontBox(0), {});
    s0snap::Snapshot s = FrontBox(0);
    for (int j = 0; j < 12; ++j) Fill(s, 6, j, 1, 0.021f);
    const s0surface::Mesh b = s0surface::Build(s, {});
    for (float x = 4; x <= 5; ++x) EXPECT_NEAR(HeightAt(a, x), HeightAt(b, x), 0.03f) << x;
    for (const s0surface::Vertex& v : b.verts)
        if (v.x == 6 && v.y >= 4 && v.y <= 8) EXPECT_NEAR(HeightAt(a, 6), v.z, 0.05f);
}

// Deep water wet at i <= j on a dry bed: the front's outer stair corners are under the ground, the inner ones show.
TEST(S0Surface, ADeepDiagonalFrontHasNoTeeth) {
    s0snap::Snapshot s = Flat(12);
    for (int j = 0; j < 12; ++j)
        for (int i = 0; i <= j; ++i) Fill(s, i, j, 1, 2.0f);
    const s0surface::Mesh m = s0surface::Build(s, {});
    EXPECT_EQ(m.walls, 0);
    for (int j = 3; j < 8; ++j) {
        EXPECT_FALSE(Shows(m, j + 0.97f, j + 0.03f)) << j; // the column's outer corner
        EXPECT_TRUE(Shows(m, j + 0.02f, j + 0.03f)) << j;  // beside the inner one
    }
}

// Deep water, level dry ground ahead of it and a 0.6 m ledge past that: nothing is drawn out over the ledge.
TEST(S0Surface, ADeepFrontDoesNotHangOverALedge) {
    s0snap::Snapshot s = FrontBox(0);
    for (int j = 0; j < 12; ++j)
        for (int i = 7; i < 12; ++i) Dry(s, i, j, 0.4f);
    const s0surface::Mesh m = s0surface::Build(s, {});
    for (const s0surface::Vertex& v : m.verts) {
        EXPECT_LE(v.x, 6.0f);
        if (v.x == 6) EXPECT_LT(v.z, 1.0f);
    }
}

// Two waters touching at a corner between two rocks: the lower one does not climb to the higher.
TEST(S0Surface, NoJoinThroughADiagonalWall) {
    s0snap::Snapshot s = Flat(8);
    for (s0snap::Column& c : s.col) c.bedM = 8;
    Fill(s, 3, 3, 1, 2.0f);
    Fill(s, 4, 4, 1, 0.2f);
    const s0surface::Mesh m = s0surface::Build(s, {});
    int low = 0;
    for (const s0surface::Mesh::Tile& t : m.tiles)
        for (int k = t.first; k < t.first + t.top; k += 3) {
            bool own = true; // a triangle of column (4, 4), not of a bank
            for (int e = 0; e < 3; ++e) {
                const s0surface::Vertex& v = m.verts[k + e];
                own = own && v.x >= 4 && v.x <= 5 && v.y >= 4 && v.y <= 5;
            }
            if (!own) continue;
            for (int e = 0; e < 3; ++e) EXPECT_LE(m.verts[k + e].z, 1.2f + 1e-4f);
            ++low;
        }
    EXPECT_GT(low, 0);
}

// A film down a slope stays on it: not higher than the middle of the waters on either side, over the ground at each column's
// middle, and not drawn up the slope as a front.
TEST(S0Surface, AFilmDownASlopeIsNotLifted) {
    s0snap::Snapshot s = Flat(8);
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 8; ++i) Fill(s, i, j, 3.0f - 0.3f * i, 0.05f);
    const s0surface::Mesh m = s0surface::Build(s, {});
    for (const s0surface::Vertex& v : m.verts) {
        if (v.x >= 1 && v.x <= 7) EXPECT_LE(v.z, 3.05f - 0.3f * (v.x - 0.5f) + 1e-4f) << v.x;
        EXPECT_EQ(v.x, std::round(2 * v.x) / 2) << v.x;
    }
    for (int i = 1; i < 7; ++i) EXPECT_TRUE(Shows(m, i + 0.5f, 4.3f, 3.0f - 0.3f * i)) << i;
}

// A column beside the front turning wet does not move the corner it shares with the front's next row.
TEST(S0Surface, AFrontRowsSharedCornerDoesNotJump) {
    const auto corner = [](float beside) { // column 6: a front at 0.05 m in rows j < 6, `beside` m in the others
        s0snap::Snapshot s = Flat(12);
        for (int j = 0; j < 12; ++j) {
            for (int i = 0; i < 6; ++i) Fill(s, i, j, 1, 1.0f);
            const float h = j < 6 ? 0.05f : beside;
            if (h > 0) Fill(s, 6, j, 1, h);
        }
        float x = 0, off = 1e9f; // of the drawn edge's point nearest (6.25, 6), the corner while `beside` is dry
        for (const s0surface::Vertex& v : s0surface::Build(s, {}).verts)
            if (std::hypot(v.x - 6.05f, v.y - 6) < off) { off = std::hypot(v.x - 6.05f, v.y - 6); x = v.x; }
        return x;
    };
    EXPECT_NEAR(corner(0), 6.05f, 1e-4f);
    EXPECT_NEAR(corner(0.021f), corner(0), 0.02f);
}

TEST(S0Surface, MeetsAFallsSheetAtItsLip) {
    const s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    std::vector<int64_t> ground(s.col.size());
    for (size_t q = 0; q < ground.size(); ++q) ground[q] = std::llround((double)s.col[q].bedM * 1e6) + 125000;
    fallstrands::Landed landed;
    const auto sheets = fallstrands::Build(s, ground, landed);
    const s0surface::Mesh m = s0surface::Build(s, ground);
    ASSERT_FALSE(sheets.empty());
    for (const fallstrands::Sheet& sh : sheets)
        for (int k = 0; k <= sh.faces; ++k) { // its row 1 is on the lip: the surface's corner there is as high
            const fallstrands::Vertex& lip = sh.v[(size_t)sh.faces + 1 + k];
            float best = 1e9f;
            for (const s0surface::Vertex& v : m.verts)
                if (std::fabs(v.x - lip.x) < 1e-3f && std::fabs(v.y - lip.y) < 1e-3f) best = std::min(best, std::fabs(v.z - lip.z));
            EXPECT_LT(best, 0.05f) << k;
        }
}

TEST(S0Surface, TheWaterBendsDownToALipAndThePoolStaysFlat) {
    const s0snap::Snapshot s = s0snap::BuildMockSnapshot(); // lip face x = 80, river 19.2 m, 0.2 m deep, pool 12.8 m
    const s0surface::Mesh m = s0surface::Build(s, {});
    int lip = 0, back = 0, pool = 0;
    for (const s0surface::Mesh::Tile& t : m.tiles)
        for (int k = t.first; k < t.first + t.top; ++k) {
            const s0surface::Vertex& v = m.verts[k];
            if (v.y < 60 || v.y > 69) continue;
            if (v.x == 80 && v.z > 15) { EXPECT_NEAR(v.z, 19.1f, 1e-4f); ++lip; }
            if (v.x == 81) { EXPECT_NEAR(v.z, 19.175f, 1e-4f); ++back; }
            if (v.x == 82) EXPECT_NEAR(v.z, 19.2f, 1e-4f);
            if (v.x == 80 && v.z < 15) { EXPECT_NEAR(v.z, 12.8f, 1e-4f); ++pool; }
        }
    EXPECT_GT(lip, 0);
    EXPECT_GT(back, 0);
    EXPECT_GT(pool, 0);
}

TEST(S0Surface, AHangingSheetHasNoFrontWallAndTheRiverGoesOnDownIt) {
    const s0snap::Snapshot s = s0snap::BuildMockSnapshot(); // 13 wet lip faces
    fallstrands::Landed landed;
    const auto sheets = fallstrands::Build(s, {}, landed);
    ASSERT_EQ(sheets.size(), 1u);
    const s0surface::Mesh was = s0surface::Build(s, {}), m = s0surface::Build(s, {}, nullptr, &sheets);
    EXPECT_EQ(m.walls, was.walls - 13);
    EXPECT_EQ(m.verts.size(), was.verts.size() + 13 * (size_t)(fallstrands::kRows - 1) * 6 - 13 * 6);
    float lowest = 1e9f;
    for (const s0surface::Mesh::Tile& t : m.tiles)
        for (int k = t.first; k < t.first + t.top; ++k)
            if (m.verts[k].velZ < -1.0f) lowest = std::min(lowest, m.verts[k].z);
    EXPECT_NEAR(lowest, sheets[0].foot.z, 1e-4f);
    for (const s0surface::Mesh::Tile& t : m.tiles)
        for (int k = t.first + t.top; k < t.first + t.top + t.walls * 6; ++k)
            EXPECT_FALSE(m.verts[k].nx == -1 && m.verts[k].x == 80 && m.verts[k].y > 58.5f && m.verts[k].y < 70.5f && m.verts[k].z > 15) << k;
}

// How many top triangles lie over (x, y), whichever way round, with every corner above minZ.
int Over(const s0surface::Mesh& m, float x, float y, float minZ) {
    int over = 0;
    for (const s0surface::Mesh::Tile& t : m.tiles)
        for (int k = t.first; k < t.first + t.top; k += 3) {
            int left = 0, right = 0;
            for (int e = 0; e < 3; ++e) {
                const s0surface::Vertex &a = m.verts[k + e], &b = m.verts[k + (e + 1) % 3];
                const float side = (b.x - a.x) * (y - a.y) - (b.y - a.y) * (x - a.x);
                left += side > 1e-5f;
                right += side < -1e-5f;
            }
            const bool above = m.verts[k].z > minZ && m.verts[k + 1].z > minZ && m.verts[k + 2].z > minZ;
            over += above && (left == 3 || right == 3);
        }
    return over;
}

// Westward flow over a lip at lipI[j] in row j, from a river 10 m up to a pool 2 m deep; with a step 6 m up at x = 8, 9
// if step.
s0snap::Snapshot WestFalls(const std::array<int, 3>& lipI, bool step) {
    s0snap::Snapshot s = Flat(16);
    const auto drop = [&](int i, int j) {
        s0snap::Drop d;
        d.i = (uint16_t)i; d.j = (uint16_t)j; d.li = (uint16_t)(i - 1); d.lj = (uint16_t)j;
        d.face = s0snap::kWest;
        d.lipBedM = s.at(i, j).bedM;
        d.lipDepthM = s.at(i, j).depthM;
        d.q = 0.2f;
        d.lipSpeed = 0.5f;
        d.landM = s.at(i - 1, j).surfM;
        s.drop.push_back(d);
    };
    for (int j = 0; j < 3; ++j) {
        for (int i = 0; i < 16; ++i) {
            if (i >= lipI[j]) Fill(s, i, j, 10, 0.5f);
            else if (step && i >= 8) Fill(s, i, j, 6, 0.3f);
            else Fill(s, i, j, 0, 2);
        }
        drop(lipI[j], j);
        if (step) drop(8, j);
    }
    return s;
}

// Lips a column apart share a sheet edge half way between their faces: the water still reaches it from each column's face.
TEST(S0Surface, ASteppedLipLeavesNoBareRock) {
    const s0snap::Snapshot s = WestFalls({ 10, 11, 11 }, false);
    fallstrands::Landed landed;
    const auto sheets = fallstrands::Build(s, {}, landed);
    ASSERT_EQ(sheets.size(), 1u);
    const s0surface::Mesh m = s0surface::Build(s, {}, nullptr, &sheets);
    for (float y = 0.075f; y < 3; y += 0.19f) // off the quads' diagonals
        for (float x = y < 1 ? 10.07f : 10.62f; x < 12; x += 0.11f) // not the pool under the lip
            EXPECT_GT(Over(m, x, y, 4), 0) << x << "," << y;
}

// Between two steps the river's own surface is the water: the sheet's path there adds none.
TEST(S0Surface, NoSecondWaterOnAStepBetweenTwoFalls) {
    const s0snap::Snapshot s = WestFalls({ 10, 10, 10 }, true);
    fallstrands::Landed landed;
    const auto sheets = fallstrands::Build(s, {}, landed);
    ASSERT_EQ(sheets.size(), 1u);
    const s0surface::Mesh m = s0surface::Build(s, {}, nullptr, &sheets);
    EXPECT_EQ(Over(m, 8.75f, 1.55f, 4), 1);
    EXPECT_EQ(Over(m, 8.9f, 1.55f, 4), 1);
}

// (#6074) A trench (columns 6 to 9) cut into a pond's bank, filling: the water on the bank falls a short way into it from
// both sides, and north of the pond the bank is dry. No standing panes: no wall and no sheet at the corners of the mouth.
TEST(S0Surface, ATrenchMouthFallsSmoothlyWithoutPanes) {
    s0snap::Snapshot s = Flat(16);
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 16; ++i) {
            if (i >= 6 && i <= 9) Fill(s, i, j, 9, 1.5f);
            else if (j < 8) Fill(s, i, j, 12.4f, 0.25f);
            else Dry(s, i, j, 13);
        }
    for (int j = 0; j < 8; ++j)
        for (const int i : { 5, 10 }) {
            s0snap::Drop d;
            d.i = (uint16_t)i; d.j = (uint16_t)j; d.li = (uint16_t)(i == 5 ? 6 : 9); d.lj = (uint16_t)j;
            d.face = i == 5 ? s0snap::kEast : s0snap::kWest;
            d.lipBedM = 12.4f;
            d.lipDepthM = 0.25f;
            d.q = 0.3f;
            d.lipSpeed = 1.2f;
            d.landM = 10.5f;
            s.drop.push_back(d);
        }
    fallstrands::Landed landed;
    const auto sheets = fallstrands::Build(s, {}, landed);
    EXPECT_TRUE(sheets.empty());
    const s0surface::Mesh m = s0surface::Build(s, {}, nullptr, &sheets);
    EXPECT_EQ(m.walls, 0);
    // The bank's water goes on down into the trench: just inside it the drawn water stands well over the trench's (10.5).
    // Built without the sheets, so that no water hanging from one is counted.
    const s0surface::Mesh bare = s0surface::Build(s, {}, nullptr, nullptr);
    float z = 0;
    for (const s0surface::Mesh::Tile& tile : bare.tiles)
        for (int k = tile.first; k < tile.first + tile.top; k += 3) {
            const s0surface::Vertex &a = bare.verts[k], &b = bare.verts[k + 1], &c = bare.verts[k + 2];
            const float area = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
            if (std::fabs(area) < 1e-6f) continue;
            const float wb = ((6.1f - a.x) * (c.y - a.y) - (4.4f - a.y) * (c.x - a.x)) / area;
            const float wc = ((b.x - a.x) * (4.4f - a.y) - (b.y - a.y) * (6.1f - a.x)) / area;
            if (wb >= 0 && wc >= 0 && wb + wc <= 1) z = std::max(z, a.z + wb * (b.z - a.z) + wc * (c.z - a.z));
        }
    EXPECT_GT(z, 11.0f);
}

namespace {

// (#6074) One step east: water 0.3 m deep on columns 0 to 5, a pool poolM deep from column 6 on, its surface fallM under
// the upper one. bankAt >= 0: the upper water stands again from that column on, as the other bank of a trench.
s0snap::Snapshot Step(float fallM, float poolM, int bankAt = -1) {
    s0snap::Snapshot s = Flat(16);
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 16; ++i) {
            if (i < 6 || (bankAt >= 0 && i >= bankAt)) Fill(s, i, j, 12, 0.3f);
            else Fill(s, i, j, 12.3f - fallM - poolM, poolM);
        }
    for (int j = 0; j < 16; ++j) {
        s0snap::Drop d;
        d.i = 5; d.j = (uint16_t)j; d.li = 6; d.lj = (uint16_t)j;
        d.face = s0snap::kEast;
        d.lipBedM = 12;
        d.lipDepthM = 0.3f;
        d.q = 0.4f;
        d.lipSpeed = 1.3f;
        d.landM = 12.3f - fallM;
        s.drop.push_back(d);
    }
    return s;
}

// The sheets, and the walls the surface has at the step without them.
std::pair<int, int> SheetsAndWalls(const s0snap::Snapshot& s) {
    fallstrands::Landed landed;
    const int sheets = (int)fallstrands::Build(s, {}, landed).size();
    return { sheets, s0surface::Build(s, {}, nullptr, nullptr).walls };
}

void ExpectFall(const s0snap::Snapshot& s) {
    EXPECT_TRUE(fallstrands::Slopes(s).empty());
    const auto [sheets, walls] = SheetsAndWalls(s);
    EXPECT_GT(sheets, 0);
    EXPECT_GT(walls, 0);
}

} // namespace

TEST(S0Surface, ATwoMetreFallIntoADeepPoolKeepsItsSheetAndWalls) { ExpectFall(Step(2.0f, 2.3f)); }

// Each limit of the slope, from both sides, with water across the pool.
TEST(S0Surface, AStepPastALimitKeepsItsSheetAndWalls) {
    const auto [sheets, walls] = SheetsAndWalls(Step(2.7f, 0.55f, 10));
    EXPECT_EQ(sheets, 0);
    EXPECT_EQ(walls, 0);
    ExpectFall(Step(2.9f, 0.55f, 10)); // too high
    ExpectFall(Step(2.7f, 0.45f, 10)); // too little water below
    ExpectFall(Step(2.0f, 2.3f, 6 + 1 + fallstrands::kSlotColumns)); // the far bank too far off
}

// A short first step onto a wet ledge, with a second step under it, is one fall: sheet and surface keep both, also with
// water standing over the ledge further on.
TEST(S0Surface, ACascadeIsNoSlope) {
    s0snap::Snapshot s = Flat(16);
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 16; ++i) {
            if (i < 6 || i >= 8) Fill(s, i, j, 12.4f, 0.25f);
            else if (i == 6) Fill(s, i, j, 10, 0.6f);
            else Fill(s, i, j, 7.5f, 1.5f);
        }
    for (int j = 0; j < 16; ++j)
        for (const int i : { 5, 6 }) {
            s0snap::Drop d;
            d.i = (uint16_t)i; d.j = (uint16_t)j; d.li = (uint16_t)(i + 1); d.lj = (uint16_t)j;
            d.face = s0snap::kEast;
            d.lipBedM = i == 5 ? 12.4f : 10.0f;
            d.lipDepthM = i == 5 ? 0.25f : 0.6f;
            d.q = 0.3f;
            d.lipSpeed = 1.2f;
            d.landM = i == 5 ? 10.6f : 9.0f;
            s.drop.push_back(d);
        }
    ASSERT_TRUE(fallstrands::SlopeStep(s, 5, 4, 6, 4)); // the first step alone would be a slope
    EXPECT_TRUE(fallstrands::Slopes(s).empty());
    fallstrands::Landed landed;
    EXPECT_FALSE(fallstrands::Build(s, {}, landed).empty());
}

// The old water is left out over the whole box, dry columns too, and nowhere past it. In a cave under the ground it stays, also
// under the high side of a drop: the floor is each column's own.
TEST(S0Surface, NoOldWaterOverTheBoxButUnderItsGround) {
    s0snap::Snapshot s = Flat(16);
    Fill(s, 1, 1, 6, 1);
    Fill(s, 2, 1, 2, 1);
    const std::vector<float> floor = s0surface::Floor(s, s0surface::Build(s, {}));
    ASSERT_EQ(floor.size(), (size_t)s0surface::kMaxColumns * s0surface::kMaxColumns);
    EXPECT_FLOAT_EQ(floor[s0surface::kMaxColumns + 1], 5.5f);
    EXPECT_FLOAT_EQ(floor[s0surface::kMaxColumns + 2], 1.5f);
    int hidden = 0;
    for (float z : floor) hidden += z < 1e8f;
    EXPECT_EQ(hidden, 16 * 16);
    EXPECT_FLOAT_EQ(floor[9 * s0surface::kMaxColumns + 9], 0.5f); // dry
}

// (#5985) A Source filled by hand: the same mesh as from the snapshot and ground, and the box where its origin says.
TEST(S0Surface, AHandFilledSourceBuildsTheSameMesh) {
    const s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    std::vector<int64_t> ground(s.col.size());
    for (size_t q = 0; q < ground.size(); ++q) ground[q] = std::llround((double)s.col[q].bedM * 1e6) + 125000;
    s0surface::Source src;
    src.snap = &s;
    src.groundUm = &ground;
    const auto same = [](const s0surface::Mesh& a, const s0surface::Mesh& b) {
        ASSERT_FALSE(a.verts.empty());
        ASSERT_EQ(a.verts.size(), b.verts.size());
        EXPECT_EQ(std::memcmp(a.verts.data(), b.verts.data(), a.verts.size() * sizeof(s0surface::Vertex)), 0);
        EXPECT_EQ(a.drawn, b.drawn);
        EXPECT_EQ(a.ground, b.ground);
        EXPECT_EQ(a.walls, b.walls);
    };
    same(s0surface::Build(src), s0surface::Build(s, ground));
    src.groundUm = nullptr;
    same(s0surface::Build(src), s0surface::Build(s, {}));

    src.radius = 60000;
    src.floorRadius = 60600;
    src.east = { 1, 0, 0 }; src.north = { 0, 0, -1 }; src.up = { 0, 1, 0 };
    src.originX = -64;
    src.originY = -64;
    const DVec3 middle = s0surface::Local(src, 64, 64, 10);
    EXPECT_NEAR(middle.x, 0, 1e-6);
    EXPECT_NEAR(middle.y, 60610, 1e-6);
    EXPECT_NEAR(middle.z, 0, 1e-6);
    src.originX = 100; // a box off to the east of up's direction
    src.originY = 0;
    const DVec3 off = s0surface::Local(src, 0, 0, 0);
    EXPECT_NEAR(off.x / off.y * src.radius, 100, 1e-6);
    EXPECT_NEAR(off.z, 0, 1e-6);
}

// The spot's fill: its published snapshot, box centred on up; another spot is another generation.
TEST(S0Surface, TheSpotFillsASource) {
    s0spot::Reset();
    EXPECT_EQ(s0surface::SpotSource().snap, nullptr);
    s0spot::Inputs in; // 16 x 16 x 8, flat dry ground 5 m over the floor
    in.radius = 60000;
    in.floorRadius = 60600;
    in.east = { 1, 0, 0 }; in.north = { 0, 0, -1 }; in.up = { 0, 1, 0 };
    in.rock = swe::Terrain3(16, 16, 8);
    in.bedUm.assign(16 * 16, 5000000);
    in.lakeUm.assign(16 * 16, 0);
    in.sourceMm3s.assign(16 * 16, 0);
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 16; ++i)
            for (int k = 0; k < 5; ++k) in.rock.set(i, j, k, true);
    s0spot::Install(std::make_unique<s0spot::Spot>(in), 1);
    const s0surface::Source a = s0surface::SpotSource();
    ASSERT_EQ(a.snap, &s0spot::Active()->snapshot());
    EXPECT_EQ(a.groundUm, &s0spot::Active()->inputs().groundUm);
    EXPECT_EQ(a.originX, -8);
    EXPECT_EQ(a.originY, -8);
    EXPECT_EQ(a.floorRadius, 60600);
    EXPECT_EQ(a.tick, a.snap->tick);
    EXPECT_EQ(s0surface::SpotSource().generation, a.generation);
    s0spot::Reset();
    EXPECT_EQ(s0surface::SpotSource().snap, nullptr);
    s0spot::Install(std::make_unique<s0spot::Spot>(in), 1);
    EXPECT_NE(s0surface::SpotSource().generation, a.generation);
    s0spot::Reset();
}

// (#5985) water.fs s0Covered's arithmetic on a point Local placed: its column and its height, also well off the middle.
TEST(S0Surface, TheLeaveOutFindsAColumnOfAnOffsetBox) {
    s0surface::Source src;
    src.radius = 60000;
    src.floorRadius = 60600;
    src.east = { 1, 0, 0 }; src.north = { 0, 0, -1 }; src.up = { 0, 1, 0 };
    src.originX = 900;
    src.originY = -700;
    const DVec3 d = s0surface::Local(src, 200.5f, 30.5f, 12) - DVec3(0, src.floorRadius, 0);
    const double qx = d.x, qy = -d.z, a = src.floorRadius + d.y;
    EXPECT_NEAR(qx / a * src.radius - src.originX, 200.5, 1e-3);
    EXPECT_NEAR(qy / a * src.radius - src.originY, 30.5, 1e-3);
    EXPECT_LT(d.y, 12 - 8); // the plane's height alone is far off here
    EXPECT_NEAR(d.y + (qx * qx + qy * qy) / (std::sqrt(qx * qx + qy * qy + a * a) + a), 12, 1e-3);
}

// The walking window's size: the floor's last column is the box's.
TEST(S0Surface, AWindowSizedBoxFitsTheFloor) {
    static_assert(s0surface::kMaxColumns >= 256);
    const s0snap::Snapshot s = Flat(256);
    const std::vector<float> floor = s0surface::Floor(s, s0surface::Build(s, {}));
    ASSERT_EQ(floor.size(), (size_t)s0surface::kMaxColumns * s0surface::kMaxColumns);
    EXPECT_FLOAT_EQ(floor[(size_t)255 * s0surface::kMaxColumns + 255], 0.5f);
}

// (#5985) What one upload of a 256 x 256 window costs the main thread. Prints, checks no time: an -O1 build's times are
// not the game's.
TEST(S0Surface, MeasureAWindowSizedUpload) {
    s0snap::Snapshot lake = Flat(256), river = Flat(256);
    for (int j = 0; j < 256; ++j)
        for (int i = 0; i < 256; ++i) {
            Fill(lake, i, j, 1, 2);
            // a meandering river 12 to 20 columns wide, sloping east, between banks that rise from its edges
            const float mid = 128 + 40 * std::sin(i * 0.05f), half = 8 + 2 * std::sin(i * 0.11f);
            const float off = std::fabs(j + 0.5f - mid), level = 8 - i * 0.02f;
            if (off < half) Fill(river, i, j, level - 0.3f - 1.5f * (1 - off / half), 0.3f + 1.5f * (1 - off / half));
            else Dry(river, i, j, level + 0.1f + 0.25f * (off - half));
        }
    for (const auto& [name, snap] : { std::pair{ "all wet", &lake }, std::pair{ "river", &river } }) {
        s0surface::Source src;
        src.snap = snap;
        src.radius = 60000;
        src.floorRadius = 60600;
        src.east = { 1, 0, 0 }; src.north = { 0, 0, -1 }; src.up = { 0, 1, 0 };
        const auto ms = [](auto from, auto to) { return std::chrono::duration<double, std::milli>(to - from).count(); };
        const auto t0 = std::chrono::steady_clock::now();
        const s0surface::Mesh m = s0surface::Build(src);
        const auto t1 = std::chrono::steady_clock::now();
        const std::vector<float> floor = s0surface::Floor(*snap, m);
        const auto t2 = std::chrono::steady_clock::now();
        const s0surface::Buffers b = s0surface::Pack(src, m);
        const auto t3 = std::chrono::steady_clock::now();
        const size_t mesh = (b.pos.size() + b.normal.size() + b.uv.size()) * sizeof(float) + b.color.size();
        printf("s0surface 256 %s: %zu vertices, %zu tiles, mesh %.2f MB + floor %.2f MB; build %.1f ms, floor %.1f ms, pack %.1f ms\n",
               name, m.verts.size(), m.tiles.size(), mesh / 1e6, floor.size() * sizeof(float) / 1e6, ms(t0, t1), ms(t1, t2), ms(t2, t3));
        EXPECT_EQ(mesh, m.verts.size() * 36);
        // what the window's path does: the copy is the main thread's, the rest the worker's
        s0world::View v;
        v.now = snap;
        v.anchor = { src.up, src.east, src.north, src.radius };
        v.floorRadius = src.floorRadius;
        v.regionNx = v.regionNy = 1024;
        const auto t4 = std::chrono::steady_clock::now();
        const s0surface::Input in = s0surface::Copy(v);
        const auto t5 = std::chrono::steady_clock::now();
        const s0surface::Built built = s0surface::Prepare(in);
        size_t bytes = 0;
        for (const s0surface::TileData& d : built.tiles) bytes += s0surface::Bytes(d.buf);
        printf("s0surface 256 %s tiles: copy %.2f ms; worker %.1f ms, %zu tiles, %d one quad, %.2f MB all new\n",
               name, ms(t4, t5), built.ms, built.tiles.size(), built.merged, bytes / 1e6);
    }
}

// (#5985) The walking window as the pass draws it: a walled column is dry on its ground and keeps the old water, and the
// water counted under the window's floor keeps the column's surface and deepens it to the true bed.
TEST(S0Surface, TheWindowsWalledAndCountedColumns) {
    s0snap::Snapshot now = Flat(4);
    Fill(now, 1, 1, 20, 3);                        // 5 m more under the window's floor
    Dry(now, 2, 1, 64);                            // walled: the solver's bed is the top of the layers
    std::vector<uint8_t> loaded(16, 1);
    std::vector<int64_t> counted(16, 0), ground(16, 1000000);
    loaded[6] = 0;
    counted[5] = 5000000;
    ground[5] = 15000000;
    s0world::View v;
    v.now = &now;
    v.loaded = &loaded;
    v.counted = &counted;
    v.groundUm = &ground;
    s0snap::Snapshot out;
    s0surface::FillWindow(v, out);
    EXPECT_FLOAT_EQ(out.col[5].surfM, 23);
    EXPECT_FLOAT_EQ(out.col[5].depthM, 8);
    EXPECT_FLOAT_EQ(out.col[5].bedM, 15);
    EXPECT_FLOAT_EQ(out.col[6].bedM, 1);
    EXPECT_EQ(out.col[6].depthM, 0);
    const std::vector<float> floor = s0surface::Floor(out, s0surface::Build(out, ground), &loaded);
    EXPECT_FLOAT_EQ(floor[s0surface::kMaxColumns + 1], 14.5f);
    EXPECT_EQ(floor[s0surface::kMaxColumns + 2], 1e9f); // S0 draws nothing there
}

// (#6193) A part-filled pit under the window's floor stands at its true bed + the counted water, not at the floor.
TEST(S0Surface, APartFilledPitDrawsFromItsTrueBed) {
    s0snap::Snapshot now = Flat(4);
    Dry(now, 1, 1, 0);
    std::vector<int64_t> counted(16, 0), under(16, 0);
    counted[5] = 1000000;
    under[5] = 10000000;
    s0world::View v;
    v.now = &now;
    v.counted = &counted;
    v.under = &under;
    s0snap::Snapshot out;
    s0surface::FillWindow(v, out);
    EXPECT_FLOAT_EQ(out.col[5].surfM, -9);
    EXPECT_FLOAT_EQ(out.col[5].depthM, 1);
    EXPECT_FLOAT_EQ(out.col[5].bedM, -10);
}

// (#5985) The window's outer ring is not in s0world::Cover: no surface there, and the old water stays.
TEST(S0Surface, TheWindowsOuterRingKeepsTheOldWater) {
    s0snap::Snapshot s = Flat(8);
    for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 8; ++i) Fill(s, i, j, 1, 2);
    const std::vector<uint8_t> covered = s0surface::Covered(nullptr, 8, 8);
    s0surface::Source src;
    src.snap = &s;
    src.loaded = &covered;
    const s0surface::Mesh m = s0surface::Build(src);
    ASSERT_EQ(m.verts.size(), 36u * 6); // no cut corners towards the ring's water
    for (const s0surface::Vertex& v : m.verts) EXPECT_TRUE(v.x >= 1 && v.x <= 7 && v.y >= 1 && v.y <= 7) << v.x << "," << v.y;
    const std::vector<float> floor = s0surface::Floor(s, m, src.loaded);
    EXPECT_EQ(floor[0], 1e9f);
    EXPECT_EQ(floor[(size_t)3 * s0surface::kMaxColumns + 7], 1e9f);
    EXPECT_FLOAT_EQ(floor[(size_t)3 * s0surface::kMaxColumns + 6], 0.5f);
}

// A window over a made-up region: what column (x, y) of the region holds, whatever the window's origin.
static s0surface::Input WindowAt(int originX, int originY, int n, float (*depthAt)(int, int)) {
    s0snap::Snapshot s = Flat(n);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            const float d = depthAt(originX + i, originY + j);
            if (d > 0) Fill(s, i, j, 1, d);
        }
    s0world::View v;
    v.now = &s;
    v.originX = originX;
    v.originY = originY;
    v.regionNx = v.regionNy = 1024;
    v.anchor = { { 0, 1, 0 }, { 1, 0, 0 }, { 0, 0, -1 }, 60000 };
    v.floorRadius = 60600;
    return s0surface::Copy(v);
}

static std::map<s0surface::TileKey, uint64_t> Hashes(const s0surface::Built& b) {
    std::map<s0surface::TileKey, uint64_t> out;
    for (const s0surface::TileData& t : b.tiles) out.emplace(t.key, t.hash);
    return out;
}

static float Lake(int, int) { return 2.0f; }
static float Raised(int x, int y) { return x == 528 + 7 && y == 528 + 3 ? 2.3f : 2.0f; } // beside a tile's east side
static float Stripes(int x, int y) { return 1.0f + 0.1f * (float)((x / 3 + y / 5) % 4); }

// Only the tiles whose own columns or corners a change reaches: the neighbour across a tile's side is one.
TEST(S0Surface, OnlyChangedTilesAreUploadedNeighboursIncluded) {
    const s0surface::Built a = s0surface::Prepare(WindowAt(512, 512, 64, Stripes));
    EXPECT_TRUE(s0surface::Changed(Hashes(a), s0surface::Prepare(WindowAt(512, 512, 64, Stripes)).tiles).empty());
    const s0surface::Built flat = s0surface::Prepare(WindowAt(512, 512, 64, Lake));
    const s0surface::Built one = s0surface::Prepare(WindowAt(512, 512, 64, Raised));
    std::set<s0surface::TileKey> changed;
    for (const size_t k : s0surface::Changed(Hashes(flat), one.tiles)) changed.insert(one.tiles[k].key);
    EXPECT_TRUE(changed.count({ 66, 66 }));  // the column's own
    EXPECT_TRUE(changed.count({ 67, 66 }));  // the one beside it
    EXPECT_FALSE(changed.count({ 64, 64 })); // far off
    EXPECT_LT(changed.size(), flat.tiles.size() / 2);
}

// A window move: the tiles well inside both windows are the same, though their columns sit elsewhere in the box.
TEST(S0Surface, AWindowMoveKeepsItsTiles) {
    const s0surface::Built a = s0surface::Prepare(WindowAt(512, 512, 64, Stripes));
    const s0surface::Built b = s0surface::Prepare(WindowAt(523, 517, 64, Stripes)); // not by whole tiles
    const std::map<s0surface::TileKey, uint64_t> was = Hashes(a);
    const std::vector<size_t> changed = s0surface::Changed(was, b.tiles);
    const std::set<size_t> up(changed.begin(), changed.end());
    int inside = 0;
    for (size_t k = 0; k < b.tiles.size(); ++k) {
        const auto [x, y] = b.tiles[k].key;
        if (x < 67 || x > 70 || y < 66 || y > 70) continue;
        EXPECT_FALSE(up.count(k)) << x << "," << y;
        ++inside;
    }
    EXPECT_EQ(inside, 20);
}

// A 64 x 64 window at region (originX, 512) over a 4 m step, its lip the west face of region column 542, rows 528 to 530.
static s0surface::Input StepAt(int originX, bool running) {
    s0surface::Input in = WindowAt(originX, 512, 64, Lake);
    for (int j = 0; j < 64; ++j)
        for (int i = 0; i < 64; ++i) {
            const bool upper = i + originX >= 542;
            Fill(in.raw, i, j, upper ? 5.0f : 1.0f, upper ? 0.5f : running ? 1.0f : 0.0f);
        }
    for (int y = 528; y < 531; ++y) {
        s0snap::Drop d;
        d.i = (uint16_t)(542 - originX); d.j = (uint16_t)(y - 512); d.face = s0snap::kWest;
        d.li = (uint16_t)(d.i - 1); d.lj = d.j;
        d.q = 0.5f; d.lipBedM = 5.0f; d.lipDepthM = 0.5f; d.lipSpeed = 1.0f; d.landM = running ? 2.0f : 1.0f;
        in.raw.drop.push_back(d);
    }
    return in;
}

TEST(S0Surface, AWindowFallHasItsSheetAndKeepsItOverAMove) {
    const s0surface::Built a = s0surface::Prepare(StepAt(512, true));
    ASSERT_EQ(a.sheets.size(), 1u);
    EXPECT_EQ(a.sheets[0].faces, 3);
    ASSERT_EQ(a.landed.size(), 3u);
    // the window moves 5 columns east and the water under the fall is gone for a moment: the held sheet, 5 columns back
    s0surface::Input moved = StepAt(517, false);
    moved.landed = a.landed;
    fallstrands::Move(moved.landed, 5, 0, moved.raw.cellM, moved.raw.nx, moved.raw.ny, moved.raw.tick);
    const s0surface::Built b = s0surface::Prepare(moved);
    ASSERT_EQ(b.sheets.size(), 1u);
    EXPECT_NEAR(b.sheets[0].foot.x, a.sheets[0].foot.x - 5.0f, 1e-3f);
    EXPECT_NEAR(b.sheets[0].foot.z, a.sheets[0].foot.z, 1e-3f);
    EXPECT_TRUE(s0surface::Prepare(StepAt(517, false)).sheets.empty()); // without the held one: not landed, no sheet
    // on the outer ring, which is the old water's: no sheet
    EXPECT_TRUE(s0surface::Prepare(StepAt(479, true)).sheets.empty());
}

// A fall across the window's edge loses only the faces the window does not cover: the outer ring's and unloaded ones.
TEST(S0Surface, AWindowFallAcrossTheEdgeKeepsItsCoveredFaces) {
    s0surface::Input in = StepAt(512, true);
    s0snap::Drop d = in.raw.drop.front();
    in.raw.drop.clear();
    for (int j = 0; j < 64; ++j) { // a lip the whole way across, over both edges
        d.j = d.lj = (uint16_t)j;
        in.raw.drop.push_back(d);
    }
    const s0surface::Built a = s0surface::Prepare(in);
    ASSERT_EQ(a.sheets.size(), 1u);
    EXPECT_EQ(a.sheets[0].faces, 62);
    EXPECT_EQ(a.sheets[0].lipColumn.front().second, 1);
    EXPECT_EQ(a.sheets[0].lipColumn.back().second, 62);
    in.loaded.assign((size_t)64 * 64, 1);
    in.loaded[(size_t)20 * 64 + d.i] = 0; // one unloaded lip column in the middle
    const s0surface::Built b = s0surface::Prepare(in);
    ASSERT_EQ(b.sheets.size(), 2u);
    EXPECT_EQ(b.sheets[0].faces, 19); // rows 1 to 19
    EXPECT_EQ(b.sheets[1].faces, 42); // rows 21 to 62
}

TEST(S0Surface, TheByteCapCarriesOver) {
    const std::vector<size_t> bytes = { 6, 5, 4, 12, 1, 1 };
    std::vector<size_t> ends;
    for (size_t from = 0; from < bytes.size(); from = ends.back()) ends.push_back(s0surface::Within(bytes, from, 10));
    EXPECT_EQ(ends, (std::vector<size_t>{ 1, 3, 4, 6 })); // a tile over the cap goes alone
    EXPECT_EQ(s0surface::Within({}, 0, 10), 0u);
}

// A still lake with a current in one corner and dry ground on one side: merged tiles, and every side of a merged tile's
// outline is either shared by the triangle beyond or lies against a tile that is not merged at the same column corners.
TEST(S0Surface, MergedFlatTilesLeaveNoCrack) {
    s0snap::Snapshot s = Flat(40);
    for (int j = 0; j < 40; ++j)
        for (int i = 0; i < 40; ++i)
            if (i < 36) Fill(s, i, j, 1, 2);
    s.col[(size_t)12 * 40 + 12].velX = 1;
    const s0surface::Mesh was = s0surface::Build(s, {});
    s0surface::Mesh m = was;
    const int merged = s0surface::MergeFlat(m, s);
    EXPECT_GT(merged, 8);
    EXPECT_LT(merged, (int)m.tiles.size());
    EXPECT_LT(m.verts.size(), was.verts.size() / 2);
    EXPECT_EQ(Cracks(m, 40), 0);
    for (float y = 0.3f; y < 40; y += 0.71f) // no hole
        for (float x = 0.3f; x < 35; x += 0.67f) EXPECT_TRUE(Shows(m, x, y)) << x << "," << y;
    // no point of the mesh lies inside a side of a merged tile (a T-junction)
    std::set<std::pair<long, long>> points;
    for (const s0surface::Vertex& v : m.verts) points.insert({ std::lround(v.x * 1000), std::lround(v.y * 1000) });
    ASSERT_EQ(m.tiles.size(), was.tiles.size());
    for (size_t n = 0; n < m.tiles.size(); ++n) {
        const s0surface::Mesh::Tile& t = m.tiles[n];
        if (t.top == was.tiles[n].top) continue; // not merged: its soft columns' middles are as before
        for (int k = t.first; k < t.first + t.top; k += 3)
            for (int e = 0; e < 3; ++e) {
                const s0surface::Vertex &a = m.verts[k + e], &b = m.verts[k + (e + 1) % 3];
                if (a.x != b.x && a.y != b.y) continue;
                const long ax = std::lround(a.x * 1000), ay = std::lround(a.y * 1000);
                const long bx = std::lround(b.x * 1000), by = std::lround(b.y * 1000);
                for (const auto& [px, py] : points) {
                    const bool within = ax == bx ? px == ax && py > std::min(ay, by) && py < std::max(ay, by)
                                                 : py == ay && px > std::min(ax, bx) && px < std::max(ax, bx);
                    EXPECT_FALSE(within) << ax << "," << ay << " - " << bx << "," << by << " has " << px << "," << py;
                }
            }
    }
}

// (#6491) A tile that is not uploaded again beside one that is: their shared edge is still the same points.
TEST(S0Surface, AKeptTileMeetsAnUploadedOneExactly) {
    s0snap::Snapshot s = Flat(16);
    for (int j = 0; j < 16; ++j)
        for (int i = 0; i < 16; ++i) Fill(s, i, j, 1, 2);
    s0surface::Mesh was = s0surface::Build(s, {});
    ASSERT_EQ(was.tiles.size(), 4u);
    s0surface::Mesh now = was;
    for (s0surface::Vertex& v : now.verts) v.z += 0.0004f;      // the solver's jitter, under Hash's step
    for (int k = now.tiles[1].first; k < now.tiles[1].first + now.tiles[1].top; ++k)
        if (now.verts[k].x > 12 && now.verts[k].y < 4) now.verts[k].z += 0.01f; // one tile changes, away from its west side
    s0surface::Snap(was, 0, 0);
    s0surface::Snap(now, 0, 0);
    EXPECT_EQ(s0surface::Hash(was, was.tiles[0], 0, 0), s0surface::Hash(now, now.tiles[0], 0, 0));
    EXPECT_NE(s0surface::Hash(was, was.tiles[1], 0, 0), s0surface::Hash(now, now.tiles[1], 0, 0));
    const auto edge = [](const s0surface::Mesh& m, int tile) { // the points at x = 8
        std::set<std::pair<float, float>> out;
        const s0surface::Mesh::Tile& t = m.tiles[tile];
        for (int k = t.first; k < t.first + t.top; ++k)
            if (m.verts[k].x == 8.0f) out.insert({ m.verts[k].y, m.verts[k].z });
        return out;
    };
    EXPECT_EQ(edge(was, 0).size(), 9u);
    EXPECT_EQ(edge(was, 0), edge(now, 1));
}

TEST(S0Surface, MergeFlatDepthFadeLimit) {
    { // control: even and deep, one tile merges
        s0snap::Snapshot s = Flat(8);
        for (int j = 0; j < 8; ++j)
            for (int i = 0; i < 8; ++i) Fill(s, i, j, 1, 2);
        s0surface::Mesh m = s0surface::Build(s, {});
        ASSERT_EQ(m.tiles.size(), 1u);
        ASSERT_EQ(m.tiles[0].top, 384); // 8 x 8 columns, six vertices each
        EXPECT_EQ(s0surface::MergeFlat(m, s), 1);
    }
    { // below the 10 mm fade, depths differing by 4 mm do not merge, at a level surface
        s0snap::Snapshot s = Flat(8);
        for (int j = 0; j < 8; ++j)
            for (int i = 0; i < 8; ++i) Fill(s, i, j, i < 4 ? 2.995f : 2.991f, i < 4 ? 0.005f : 0.009f);
        s0surface::Mesh m = s0surface::Build(s, {});
        ASSERT_EQ(m.tiles.size(), 1u);
        ASSERT_EQ(m.tiles[0].top, 384);
        EXPECT_EQ(s0surface::MergeFlat(m, s), 0);
    }
}

// Every vertex is in exactly one tile, and each tile holds its own columns only.
TEST(S0Surface, TilesShareOutTheVertices) {
    const s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    const s0surface::Mesh m = s0surface::Build(s, {});
    ASSERT_GT(m.tiles.size(), 1u);
    int at = 0;
    for (const s0surface::Mesh::Tile& t : m.tiles) {
        EXPECT_EQ(t.first, at);
        at += t.top + t.walls * 6;
        const float x0 = std::floor(t.x / 8) * 8, y0 = std::floor(t.y / 8) * 8;
        for (int k = t.first; k < at; ++k) {
            EXPECT_TRUE(m.verts[k].x >= x0 && m.verts[k].x <= x0 + 8 && m.verts[k].y >= y0 && m.verts[k].y <= y0 + 8);
        }
    }
    EXPECT_EQ((size_t)at, m.verts.size());
}

// The next build is submitted in the frame its predecessor goes on screen; one at a time; none for unchanged water. The
// screen is seeded with what the build will give, so that Commit has nothing to send (no GL here).
TEST(S0Surface, TheNextBuildIsSubmittedInTheFrameOfTheCommit) {
    using s0surface::gScreen;
    using s0surface::gStats;
    constexpr int kN = 64;
    s0snap::Snapshot s = Flat(kN);
    for (int j = 0; j < kN; ++j)
        for (int i = 0; i < kN; ++i) Fill(s, i, j, 1, Stripes(i, j));
    s0world::View v;
    v.now = &s;
    v.originX = v.originY = 512;
    v.regionNx = v.regionNy = 1024;
    v.anchor = { { 0, 1, 0 }, { 1, 0, 0 }, { 0, 0, -1 }, 60000 };
    v.floorRadius = 60600;
    const Planetoid planet{ "s0submit", DVec3{ 0, 0, 0 }, std::make_shared<EmptyField>(1.0f), 1.0f };
    const s0surface::Built want = s0surface::Prepare(s0surface::Copy(v));
    ASSERT_FALSE(want.tiles.empty());
    const auto clear = [] {
        s0surface::Forget();
        gScreen.floor.clear();
        gScreen.edge.clear();
        gScreen.body = 0;
        gStats = {};
    };
    clear();
    gScreen.body = (uint64_t)planet.id;
    gScreen.floor = want.floor;
    gScreen.edge = want.edge;
    for (const s0surface::TileData& d : want.tiles) gScreen.tiles.push_back({ d.key, d.hash, {}, d.top, d.walls, {} });
    WorldJobs_ReopenForTests();
    const auto frame = [&] { s0surface::WorkWindow(v, planet); };
    const auto built = [&] {
        const auto until = std::chrono::steady_clock::now() + std::chrono::seconds(30);
        while (gScreen.job && !gScreen.job->done.load() && std::chrono::steady_clock::now() < until) std::this_thread::yield();
        return gScreen.job && gScreen.job->done.load();
    };

    frame();
    EXPECT_EQ(gStats.submits, 1);
    ASSERT_TRUE(built());
    {
        const auto held = gScreen.job; // as the worker's: not a cleared queue
        held->done = false;
        s.tick = 1; // new water, but a build is under way
        frame();
        EXPECT_EQ(gStats.submits, 1);
        EXPECT_EQ(gScreen.job, held);
        held->done = true;
    }
    frame(); // on screen, and the next one off in the same frame
    EXPECT_EQ(gStats.uploads, 1);
    EXPECT_EQ(gStats.submits, 2);
    EXPECT_EQ(gStats.changed, 0);
    ASSERT_TRUE(built());
    EXPECT_EQ(gScreen.job->in.raw.tick, 1);
    EXPECT_EQ(Hashes(gScreen.job->out), Hashes(want)); // the same water: the same mesh
    frame(); // no new water since it was copied
    EXPECT_EQ(gStats.uploads, 2);
    EXPECT_EQ(gStats.submits, 2);
    EXPECT_FALSE(gScreen.job);
    frame();
    EXPECT_EQ(gStats.submits, 2);
    EXPECT_FALSE(gScreen.job);
    clear();
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(S0Ease, FromTheGeneratedWaterToS0sWithNoStepAtEitherEnd) {
    s0snap::Snapshot s;
    s.nx = 4;
    s.ny = 1;
    s.col.resize(4);
    for (s0snap::Column& c : s.col) c.bedM = 10.0f;
    const auto wet = [&](int i, float surf) { s.col[i].surfM = surf, s.col[i].depthM = surf - 10.0f; };
    wet(0, 11.4f); // both: 11 to 11.4
    wet(1, 10.2f); // S0's alone: from its bed
    const std::vector<float> gen = { 11.0f, NAN, 11.0f, NAN }; // column 2: the generated world's alone
    for (const float t : { 0.0f, 0.5f, 1.0f }) {
        s0snap::Snapshot e = s;
        s0surface::Ease(e, gen, t);
        EXPECT_NEAR(e.col[0].depthM, 1.0f + 0.4f * t, 1e-4f);
        EXPECT_NEAR(e.col[1].depthM, 0.2f * t, 1e-4f);
        EXPECT_NEAR(e.col[2].depthM, 1.0f - t, 1e-4f);
        EXPECT_EQ(std::isnan(e.col[2].surfM), t == 1.0f);
        EXPECT_TRUE(std::isnan(e.col[3].surfM));
    }
}
#endif
