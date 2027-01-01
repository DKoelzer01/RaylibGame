#include "plotsection.h"
#include <raymath.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <map>

const Vector3 kFaceN[6] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };
const Int3 kFaceD[6] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };

void Clip(std::vector<Vector3>& poly, Vector3 n, float d) {
    if (poly.empty()) return;
    std::vector<Vector3> out;
    for (size_t i = 0; i < poly.size(); ++i) {
        const Vector3 a = poly[i], b = poly[(i + 1) % poly.size()];
        const float da = Vector3DotProduct(n, a) - d, db = Vector3DotProduct(n, b) - d;
        if (da <= 0.0f) out.push_back(a);
        if ((da < 0.0f && db > 0.0f) || (da > 0.0f && db < 0.0f)) out.push_back(Vector3Lerp(a, b, da / (da - db)));
    }
    poly.swap(out);
}

std::vector<Vector3> CubeFace(int f) {
    // Corners of face f of the unit cube, counter-clockwise seen from outside.
    switch (f) {
        case 0: return { { 0, 0, 0 }, { 0, 0, 1 }, { 0, 1, 1 }, { 0, 1, 0 } };
        case 1: return { { 1, 0, 0 }, { 1, 1, 0 }, { 1, 1, 1 }, { 1, 0, 1 } };
        case 2: return { { 0, 0, 0 }, { 1, 0, 0 }, { 1, 0, 1 }, { 0, 0, 1 } };
        case 3: return { { 0, 1, 0 }, { 0, 1, 1 }, { 1, 1, 1 }, { 1, 1, 0 } };
        case 4: return { { 0, 0, 0 }, { 0, 1, 0 }, { 1, 1, 0 }, { 1, 0, 0 } };
        default: return { { 0, 0, 1 }, { 1, 0, 1 }, { 1, 1, 1 }, { 0, 1, 1 } };
    }
}

float PolyArea(const std::vector<Vector3>& p) {
    Vector3 s = { 0, 0, 0 };
    for (size_t i = 0; i < p.size(); ++i) s = Vector3Add(s, Vector3CrossProduct(p[i], p[(i + 1) % p.size()]));
    return 0.5f * Vector3Length(s);
}

void EmitPoly(const std::vector<Vector3>& poly, Vector3 n, Vector3 base, Color col,
              std::vector<float>& pos, std::vector<float>& nrm, std::vector<unsigned char>& colr) {
    if (poly.size() < 3) return;
    // Order the fan so its winding faces n in render space. The plot frame (east, up, north =
    // up x east) is left-handed, which mirrors winding, so the fan winds clockwise about n here.
    Vector3 cr = Vector3CrossProduct(Vector3Subtract(poly[1], poly[0]), Vector3Subtract(poly[2], poly[0]));
    const bool flip = Vector3DotProduct(cr, n) > 0.0f;
    for (size_t i = 1; i + 1 < poly.size(); ++i) {
        const Vector3 tri[3] = { poly[0], flip ? poly[i + 1] : poly[i], flip ? poly[i] : poly[i + 1] };
        for (const Vector3& v : tri) {
            const Vector3 p = Vector3Scale(Vector3Add(base, v), kCellSize);
            pos.insert(pos.end(), { p.x, p.y, p.z });
            nrm.insert(nrm.end(), { n.x, n.y, n.z });
            colr.insert(colr.end(), { col.r, col.g, col.b, col.a });
        }
    }
}

void Section_Mesh(const SectionInput& in, SectionMeshOut& out) {
    out.pos.clear(); out.nrm.clear(); out.sky.clear(); out.col.clear(); out.glassRanges.clear(); out.skyCellReads = 0;
    constexpr int kSide = kSectionGridSide; // 80: probes reach 16 cells past the section on every side
    if (in.grid.size() != (size_t)kSide * kSide * kSide || in.cellSky.size() != in.ownCells.size()) return;
    const Int3 lo = { in.key.x * 16, in.key.y * 16, in.key.z * 16 };
    const Int3 gridLo = { lo.x - 32, lo.y - 32, lo.z - 32 };
    auto inGrid = [&](Int3 c) {
        return c.x >= gridLo.x && c.x < gridLo.x + kSide && c.y >= gridLo.y && c.y < gridLo.y + kSide && c.z >= gridLo.z && c.z < gridLo.z + kSide;
    };
    auto gridIndex = [&](Int3 c) { return ((c.z - gridLo.z) * kSide + (c.y - gridLo.y)) * kSide + (c.x - gridLo.x); };
    std::vector<uint8_t> known((size_t)kSide * kSide * kSide, 0); // 0 unread, 1 open, 2 shaded
    auto blocks = [&](Int3 c) {
        if (!inGrid(c)) return false;
        const size_t idx = gridIndex(c);
        if (!known[idx]) { ++out.skyCellReads; known[idx] = (in.grid[idx].flags & kCellBlocksSky) ? 2 : 1; }
        return known[idx] == 2;
    };
    auto isGlass = [&](Int3 c) {
        if (!inGrid(c)) return false;
        const uint8_t fl = in.grid[gridIndex(c)].flags;
        return (fl & kCellOccupied) && (fl & kCellGlass);
    };
    std::map<std::array<int, 6>, float> vertexSky;
    std::map<std::array<int, 6>, float> faceSkyCache; // one probe per cell+normal: middles in a cell share its sky
    std::vector<float>& pos = out.pos; std::vector<float>& nrm = out.nrm; std::vector<float>& sky = out.sky; std::vector<unsigned char>& col = out.col;
    struct SkyRay { Vector3 d; float w; };
    static const std::vector<SkyRay> kSkyRays = [] {
        std::vector<SkyRay> r{ { { 0, 1, 0 }, 1.0f } };
        const float elev[3] = { 50.0f, 20.0f, -20.0f }, bright[3] = { 1.0f, 0.8f, 0.35f };
        for (int e = 0; e < 3; ++e)
            for (int a = 0; a < 12; ++a) {
                const float el = elev[e] * DEG2RAD, az = (a + 0.5f * e) * (2.0f * PI / 12.0f);
                r.push_back({ { cosf(el) * cosf(az), sinf(el), cosf(el) * sinf(az) }, bright[e] });
            }
        return r;
    }();
    for (size_t ci = 0; ci < in.ownCells.size(); ++ci) {
        const Int3 c = in.ownCells[ci];
        const float cellSky = in.cellSky[ci];
        if (!inGrid(c)) continue;
        const SectionCell& cell = in.grid[gridIndex(c)];
        if (!(cell.flags & kCellMeshed)) continue;
        const CellShape& shape = cell.shape;
        const Color color = cell.color;
        const Vector3 base = { (float)(c.x - lo.x), (float)(c.y - lo.y), (float)(c.z - lo.z) };
        const bool glassCell = in.splitGlass && isGlass(c);
        const FreeXform* turn = (cell.flags & kCellFreeMoved) ? &cell.xform : nullptr;
        const Vector3 cellLo = { (float)c.x, (float)c.y, (float)c.z };
        const size_t firstVertex = pos.size() / 3;
        size_t emitted = pos.size() / 3;
        auto faceSky = [&](Vector3 centre, Vector3 n) {
            if (!in.skyProbes) return cellSky;
            // Middles of the same cell share one probe: quantize by the cell containing the origin.
            const std::array<int, 6> fkey = { (int)floorf(centre.x * 0.5f), (int)floorf(centre.y * 0.5f), (int)floorf(centre.z * 0.5f),
                                              (int)lroundf(n.x * 64.0f), (int)lroundf(n.y * 64.0f), (int)lroundf(n.z * 64.0f) };
            auto fit = faceSkyCache.find(fkey);
            if (fit != faceSkyCache.end()) return fit->second;
            const float result = [&]() {
            static const float dist[10] = { 1.0f, 1.5f, 2.0f, 3.0f, 4.0f, 5.0f, 6.5f, 8.0f, 11.0f, 16.0f };
            const Vector3 o = Vector3Add(centre, Vector3Scale(n, 0.6f));
            float open = 0.0f, total = 0.0f;
            for (const SkyRay& ray : kSkyRays) {
                const float w = Vector3DotProduct(ray.d, n) * ray.w;
                if (w <= 0.02f) continue;
                total += w;
                bool blocked = false;
                for (float s : dist) {
                    const Vector3 q = Vector3Add(o, Vector3Scale(ray.d, s));
                    const Int3 qc = { (int)floorf(q.x), (int)floorf(q.y), (int)floorf(q.z) };
                    if (blocks(qc)) { blocked = true; break; }
                }
                if (!blocked) open += w;
            }
            return std::min(cellSky, total > 0.0f ? open / total : 1.0f);
            }();
            faceSkyCache[fkey] = result;
            return result;
        };
        auto sunPack = [&](Vector3 faceMid, Vector3 n) {
            const Vector3 q = Vector3Add(faceMid, Vector3Scale(n, 0.5f));
            Int3 from{ (int)floorf(q.x), (int)floorf(q.y), (int)floorf(q.z) };
            if (from == c) ++from.y;
            return 1.0f - cellSky + SunShutPack(in.sunShut, [&](Int3 b) { return blocks(b); }, from, cellSky);
        };
        auto pushSky = [&](float fs) {
            for (size_t v = emitted; v < pos.size() / 3; ++v) { sky.push_back(1.0f - fs); sky.push_back(1.0f - cellSky); }
            emitted = pos.size() / 3;
        };
        auto probeAt = [&](Vector3 p, Vector3 n) {
            const std::array<int, 6> key = { (int)lroundf(p.x * 8.0f), (int)lroundf(p.y * 8.0f), (int)lroundf(p.z * 8.0f),
                                             (int)lroundf(n.x * 64.0f), (int)lroundf(n.y * 64.0f), (int)lroundf(n.z * 64.0f) };
            auto it = vertexSky.find(key);
            return it != vertexSky.end() ? it->second : (vertexSky[key] = faceSky(p, n));
        };
        auto solidCell = [&](Vector3 q) { return blocks({ (int)floorf(q.x), (int)floorf(q.y), (int)floorf(q.z) }); };
        auto cornerAo = [&](Vector3 vp, Vector3 faceMid, Vector3 n) {
            if (!in.partAo || fabsf(fabsf(n.x) + fabsf(n.y) + fabsf(n.z) - 1.0f) > 1e-3f) return 1.0f;
            const Vector3 t1 = fabsf(n.x) > 0.5f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
            const Vector3 t2 = Vector3CrossProduct(n, t1);
            const Vector3 dv = Vector3Subtract(vp, faceMid);
            const float s1 = Vector3DotProduct(dv, t1) >= 0.0f ? 1.0f : -1.0f, s2 = Vector3DotProduct(dv, t2) >= 0.0f ? 1.0f : -1.0f;
            const Vector3 front = Vector3Add(faceMid, Vector3Scale(n, 0.5f));
            const bool a = solidCell(Vector3Add(front, Vector3Scale(t1, s1))), b = solidCell(Vector3Add(front, Vector3Scale(t2, s2)));
            const bool cc = solidCell(Vector3Add(front, Vector3Add(Vector3Scale(t1, s1), Vector3Scale(t2, s2))));
            static const float kLevel[4] = { 0.45f, 0.62f, 0.8f, 1.0f };
            return std::clamp(1.0f - in.aoStrength * (1.0f - kLevel[a && b ? 0 : 3 - (int)a - (int)b - (int)cc]), 0.0f, 1.0f);
        };
        auto pushSkyVerts = [&](Vector3 faceMid, Vector3 n) {
            const bool axis = !turn && fabsf(fabsf(n.x) + fabsf(n.y) + fabsf(n.z) - 1.0f) < 1e-3f;
            const Vector3 t1 = fabsf(n.x) > 0.5f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
            const Vector3 t2 = Vector3CrossProduct(n, t1);
            const float sunY = sunPack(faceMid, n);
            for (size_t v = emitted; v < pos.size() / 3; ++v) {
                const Vector3 vp = { lo.x + pos[3 * v] / kCellSize, lo.y + pos[3 * v + 1] / kCellSize, lo.z + pos[3 * v + 2] / kCellSize };
                float fs = 0.0f; int k = 0;
                if (axis) {
                    const Vector3 g = { roundf(vp.x), roundf(vp.y), roundf(vp.z) };
                    for (int a = -1; a <= 1; a += 2)
                        for (int b = -1; b <= 1; b += 2) {
                            const Vector3 m = Vector3Add(g, Vector3Add(Vector3Scale(t1, 0.5f * a), Vector3Scale(t2, 0.5f * b)));
                            if (solidCell(Vector3Add(m, Vector3Scale(n, 0.5f)))) continue;
                            fs += probeAt(m, n); ++k;
                        }
                }
                fs = k > 0 ? fs / k : probeAt(faceMid, n);
                if (!turn) fs *= cornerAo(vp, faceMid, n);
                sky.push_back(1.0f - fs); sky.push_back(sunY);
            }
            emitted = pos.size() / 3;
        };
        auto polyCentre = [](const std::vector<Vector3>& poly) { Vector3 m{}; for (const Vector3& v : poly) m = Vector3Add(m, v); return Vector3Scale(m, 1.0f / (float)poly.size()); };
        for (int f = 0; f < 6; ++f) {
            const int clips = (shape.unioned && shape.planes >= 2) ? shape.planes : 1;
            for (int cl = 0; cl < clips; ++cl) {
                std::vector<Vector3> poly = CubeFace(f);
                if (clips == 1) for (int i = 0; i < shape.planes; ++i) Clip(poly, shape.n[i], shape.d[i]);
                else Clip(poly, shape.n[cl], shape.d[cl]);
                if (poly.size() < 3) continue;
                if (!turn && PolyArea(poly) > 0.999f) {
                    const Int3 nc = { c.x + kFaceD[f].x, c.y + kFaceD[f].y, c.z + kFaceD[f].z };
                    if (inGrid(nc)) {
                        const SectionCell& ncell = in.grid[gridIndex(nc)];
                        if ((ncell.flags & kCellOccupied) && ncell.shape.full && !(ncell.flags & kCellFreeMoved) &&
                            (glassCell || !in.splitGlass || !isGlass(nc))) continue;
                    }
                }
                const float shade = f == 3 ? 1.0f : f == 2 ? 0.7f : 0.85f + 0.05f * (f & 1);
                Color fc = { (unsigned char)(color.r * shade), (unsigned char)(color.g * shade), (unsigned char)(color.b * shade), color.a };
                const Vector3 fn = turn ? FreeDir(*turn, kFaceN[f]) : kFaceN[f];
                if (turn) for (Vector3& v : poly) v = FreePoint(*turn, Int3{ 0, 0, 0 }, v);
                const Vector3 faceMid = Vector3Add(cellLo, polyCentre(poly));
                if (!turn && in.partAo && poly.size() == 4) {
                    float ao[4];
                    for (int k = 0; k < 4; ++k) ao[k] = cornerAo(Vector3Add(cellLo, poly[k]), faceMid, kFaceN[f]);
                    if (ao[1] + ao[3] > ao[0] + ao[2]) std::rotate(poly.begin(), poly.begin() + 1, poly.end());
                }
                EmitPoly(poly, fn, base, fc, pos, nrm, col);
                pushSkyVerts(faceMid, fn);
            }
        }
        for (int i = 0; i < shape.planes; ++i) {
            const Vector3 n = Vector3Normalize(shape.n[i]);
            const float d = shape.d[i] / Vector3Length(shape.n[i]);
            const Vector3 t = Vector3Normalize(Vector3CrossProduct(n, fabsf(n.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
            const Vector3 b = Vector3CrossProduct(n, t);
            const Vector3 o = Vector3Scale(n, d);
            std::vector<Vector3> poly = { Vector3Add(o, Vector3Add(Vector3Scale(t, -3), Vector3Scale(b, -3))), Vector3Add(o, Vector3Add(Vector3Scale(t, 3), Vector3Scale(b, -3))),
                                          Vector3Add(o, Vector3Add(Vector3Scale(t, 3), Vector3Scale(b, 3))), Vector3Add(o, Vector3Add(Vector3Scale(t, -3), Vector3Scale(b, 3))) };
            for (int f = 0; f < 6; ++f) Clip(poly, kFaceN[f], f & 1 ? 1.0f : 0.0f);
            for (int j = 0; j < shape.planes; ++j) if (j != i) {
                if (shape.unioned) Clip(poly, Vector3Scale(shape.n[j], -1.0f), -shape.d[j]);
                else Clip(poly, shape.n[j], shape.d[j]);
            }
            EmitPoly(poly, n, base, color, pos, nrm, col);
            if (!poly.empty()) pushSkyVerts(Vector3Add(cellLo, polyCentre(poly)), n); else pushSky(cellSky);
        }
        pushSky(cellSky);
        if (glassCell && pos.size() / 3 > firstVertex) out.glassRanges.push_back({ firstVertex, pos.size() / 3 });
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(PlotSectionMesh, CubeFaceAndClip) {
    EXPECT_EQ(CubeFace(0).size(), 4);
    EXPECT_FLOAT_EQ(PolyArea(CubeFace(0)), 1.0f);
    std::vector<Vector3> poly = CubeFace(0);
    Clip(poly, { 0, 1, 0 }, 0.5f);
    EXPECT_EQ(poly.size(), 4);
}

TEST(PlotSectionMesh, SunShutPackFlags) {
    auto never = [](Int3) { return false; };
    EXPECT_FLOAT_EQ(SunShutPack(false, never, Int3{ 0, 0, 0 }, 0.1f), 0.0f);
    EXPECT_FLOAT_EQ(SunShutPack(true, never, Int3{ 0, 0, 0 }, 0.1f), 2.0f);
    EXPECT_FLOAT_EQ(SunShutPack(true, never, Int3{ 0, 0, 0 }, 1.0f), 0.0f);
    auto atDy3 = [](Int3 c) { return c.y == 3; };
    EXPECT_FLOAT_EQ(SunShutPack(true, atDy3, Int3{ 0, 0, 0 }, 1.0f), 2.0f);
}
TEST(PlotSectionMesh, EmptySection) {
    SectionInput in; in.key = { 0, 0, 0 }; in.grid.assign(80 * 80 * 80, SectionCell{});
    SectionMeshOut out; Section_Mesh(in, out);
    EXPECT_TRUE(out.pos.empty()); EXPECT_TRUE(out.glassRanges.empty()); EXPECT_EQ(out.skyCellReads, 0);
}
TEST(PlotSectionMesh, FaceCulling) {
    SectionInput in; in.key = { 0, 0, 0 }; in.grid.assign(80 * 80 * 80, SectionCell{});
    auto idx = [](Int3 c) { return ((c.z + 32) * 80 + (c.y + 32)) * 80 + (c.x + 32); };
    for (Int3 c : { Int3{ 0, 0, 0 }, Int3{ 1, 0, 0 } }) {
        in.grid[idx(c)].flags = kCellOccupied | kCellBlocksSky | kCellFull | kCellMeshed;
        in.grid[idx(c)].color = { 200, 100, 50, 255 };
    }
    in.ownCells = { { 0, 0, 0 }, { 1, 0, 0 } }; in.cellSky = { 1.0f, 1.0f };
    in.skyProbes = false; in.sunShut = false; in.partAo = false; in.splitGlass = false;
    SectionMeshOut out; Section_Mesh(in, out);
    EXPECT_EQ(out.pos.size() / 3, 60u); EXPECT_EQ(out.sky.size(), 2 * (out.pos.size() / 3));
}
TEST(PlotSectionMesh, LightProbesReadEachCellOnce) {
    SectionInput in; in.key = { 0, 0, 0 }; in.grid.assign(80 * 80 * 80, SectionCell{});
    SectionCell& cell = in.grid[((0 + 32) * 80 + (0 + 32)) * 80 + (0 + 32)];
    cell.flags = kCellOccupied | kCellBlocksSky | kCellFull | kCellMeshed; cell.color = { 200, 100, 50, 255 };
    in.ownCells = { { 0, 0, 0 } }; in.cellSky = { 1.0f };
    in.skyProbes = true; in.sunShut = true; in.partAo = true; in.aoStrength = 2.0f;
    SectionMeshOut out; Section_Mesh(in, out);
    EXPECT_FALSE(out.pos.empty()); EXPECT_GT(out.skyCellReads, 0); EXPECT_LE(out.skyCellReads, 3000);
    SectionMeshOut out2; Section_Mesh(in, out2);
    EXPECT_EQ(out2.skyCellReads, out.skyCellReads);
}
#endif // RAYLIBGAME_UNIT_TESTS
