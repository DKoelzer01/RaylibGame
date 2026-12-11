// (#3564 step B) Far LOD of plots: see plotfar.h. Pure data, no GL.
#include "plotfar.h"
#include <raymath.h> // Vector3Distance
#include <cmath>
#include <algorithm>
#include <map>
#include <unordered_set>

namespace {
// Face directions (plots.cpp:1027-1028): 0 -x, 1 +x, 2 -y, 3 +y, 4 -z, 5 +z.
const Vector3 kFaceN[6] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };
const Int3 kFaceD[6] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };
// Face-plane u,v axes, the other two cyclic (micromesh.h:10): x: u=y,v=z; y: u=z,v=x; z: u=x,v=y.
const int kFaceU[6] = { 1, 1, 2, 2, 0, 0 };
const int kFaceV[6] = { 2, 2, 0, 0, 1, 1 };
Vector3 FarAxisVec(const FarFrame& frame, int a) { return a == 0 ? frame.east : a == 1 ? frame.up : frame.north; }
int Int3Get(const Int3& k, int n) { return n == 0 ? k.x : n == 1 ? k.y : k.z; }
} // namespace

Int3 FarTileOfD(const DVec3& bodyLocal) {
    // Planet-scale positions stay double (DVec3): divide and floor in double, cast only at the end.
    return { (int)std::floor(bodyLocal.x / (double)kFarTileM),
             (int)std::floor(bodyLocal.y / (double)kFarTileM),
             (int)std::floor(bodyLocal.z / (double)kFarTileM) };
}

void FarMergeCells(const std::vector<FarCell>& cells, const FarFrame& frame, std::vector<FarQuad>& out) {
    // Occupied cells.
    std::unordered_set<Int3> occupied;
    occupied.reserve(cells.size());
    for (const FarCell& c : cells) occupied.insert(c.key);

    // Per face: exposed cells grouped by plane coordinate and packed colour, so cells at different depths cannot overwrite each other.
    for (int f = 0; f < 6; ++f) {
        const int a = f < 2 ? 0 : f < 4 ? 1 : 2;
        const int u = kFaceU[f], v = kFaceV[f];
        std::map<std::pair<int, unsigned int>, std::vector<const FarCell*>> groups;
        for (const FarCell& c : cells) {
            const Int3 nc = { c.key.x + kFaceD[f].x, c.key.y + kFaceD[f].y, c.key.z + kFaceD[f].z };
            if (occupied.count(nc)) continue; // the face is hidden
            const unsigned int packed = ((unsigned)c.color.r << 24) | ((unsigned)c.color.g << 16) | ((unsigned)c.color.b << 8) | c.color.a;
            groups[{ Int3Get(c.key, a), packed }].push_back(&c);
        }

        for (const auto& kv : groups) {
            const int p = kv.first.first; // its plane
            std::vector<const FarCell*> gcs = kv.second;
            // The face-plane bounds of the group.
            int uMin = Int3Get(gcs[0]->key, u), uMax = uMin, vMin = Int3Get(gcs[0]->key, v), vMax = vMin;
            for (const FarCell* c : gcs) {
                uMin = std::min(uMin, Int3Get(c->key, u)); uMax = std::max(uMax, Int3Get(c->key, u));
                vMin = std::min(vMin, Int3Get(c->key, v)); vMax = std::max(vMax, Int3Get(c->key, v));
            }
            const int w = uMax - uMin + 1, h = vMax - vMin + 1;
            std::vector<std::vector<const FarCell*>> g(h, std::vector<const FarCell*>(w, nullptr));
            for (const FarCell* c : gcs) g[Int3Get(c->key, v) - vMin][Int3Get(c->key, u) - uMin] = c;

            // Greedy merge, fixed scan.
            for (int vv = 0; vv < h; ++vv) {
                for (int uu = 0; uu < w; ++uu) {
                    if (!g[vv][uu]) continue; // empty slot: try the next one
                    int run = 0;
                    while (uu + run < w && g[vv][uu + run]) ++run;
                    int tall = 1;
                    while (vv + tall < h) {
                        bool all = true;
                        for (int m = 0; m < run; ++m) if (!g[vv + tall][uu + m]) { all = false; break; }
                        if (!all) break;
                        ++tall;
                    }
                    const int su = run, sv = tall;
                    const FarCell* c0 = g[vv][uu];

                    // Corner in cells, then metres.
                    int corner[3] = {};
                    corner[u] = uMin + uu;
                    corner[v] = vMin + vv;
                    corner[a] = p + (f & 1); // + faces put the corner at cell coordinate + 1 on the face axis (far side); - faces at the cell coordinate (FarQuad contract; micromesh.h:10).
                    float cornerM[3] = {};
                    for (int k = 0; k < 3; ++k) cornerM[k] = (float)corner[k] * kFarCellM;

                    FarQuad q;
                    q.origin = { cornerM[0], cornerM[1], cornerM[2] }; // plot metres
                    Vector3 eu = FarAxisVec(frame, u), ev = FarAxisVec(frame, v);
                    q.du = { eu.x * (float)su * kFarCellM, eu.y * (float)su * kFarCellM, eu.z * (float)su * kFarCellM }; // body-local metres
                    q.dv = { ev.x * (float)sv * kFarCellM, ev.y * (float)sv * kFarCellM, ev.z * (float)sv * kFarCellM };
                    q.normal = kFaceN[f];
                    const float shade = f == 3 ? 1.0f : f == 2 ? 0.7f : 0.85f + 0.05f * (f & 1); // plots.cpp:1367
                    q.color = { (unsigned char)(c0->color.r * shade), (unsigned char)(c0->color.g * shade), (unsigned char)(c0->color.b * shade), c0->color.a }; // plots.cpp:1368; alpha = pattern id
                    // Placed in the body-local doubles (frame.originD), not the render floats: at 60 km a float corner
                    // steps ~4 mm and a quad near a tile edge lands in the wrong tile.
                    DVec3 bl = frame.originD + DVec3(frame.east) * (double)q.origin.x + DVec3(frame.up) * (double)q.origin.y + DVec3(frame.north) * (double)q.origin.z + DVec3(q.du) * 0.5 + DVec3(q.dv) * 0.5; // body-local centre
                    q.tile = FarTileOfD(bl);
                    out.push_back(q);

                    for (int k = 0; k < sv; ++k) for (int m = 0; m < su; ++m) g[vv + k][uu + m] = nullptr; // clear the emitted rect (no cell emits twice)
                    uu += run;
                }
            }
        }
    }
}

// --- FarTileCache implementation ---

const FarPlotState* FarTileCache::plotState(uint32_t plotId) const {
    auto it = plots.find(plotId);
    return it != plots.end() ? &it->second : nullptr;
}

Int3 FarTileCache::tileOf(const DVec3& bodyLocal) const { return FarTileOfD(bodyLocal); }

DVec3 FarTileCache::tileAnchor(Int3 tile) const {
    return { (double)tile.x * (double)kFarTileM, (double)tile.y * (double)kFarTileM, (double)tile.z * (double)kFarTileM };
}

void FarTileCache::updateFrame(const Vector3& eyeRender, const std::vector<std::pair<Int3, Vector3>>& centresRender) {
    for (const auto& kv : centresRender) {
        const Int3& tileKey = kv.first;
        const Vector3& centre = kv.second;
        float d = Vector3Distance(eyeRender, centre);
        if (d > kFarTileOnM) {
            auto& ft = tiles[tileKey];
            ft.key = tileKey;
            ft.farActive = true;
        } else if (d < kFarTileOffM) {
            auto it = tiles.find(tileKey);
            if (it != tiles.end()) it->second.farActive = false;
        }
        // between bands: previous state holds (hysteresis)
    }
}

void FarTileCache::invalidatePlot(uint32_t plotId, uint64_t version, const FarFrame& frame, const std::vector<FarCell>& cells, const std::unordered_set<Int3>& tiles, std::unordered_set<Int3>& dirtyOut) {
    std::lock_guard<std::mutex> lock(m);
    auto it = plots.find(plotId);
    if (it != plots.end()) {
        for (const Int3& t : it->second.tiles) dirtyOut.insert(t);
    }
    plots[plotId] = { version, tiles, frame, cells };
    merged.erase(plotId);
    for (const Int3& t : tiles) dirtyOut.insert(t);
}

void FarTileCache::dropPlot(uint32_t plotId) {
    std::lock_guard<std::mutex> lock(m);
    plots.erase(plotId);
    merged.erase(plotId);
}

std::vector<FarQuad> FarTileCache::quadsFor(uint32_t plotId) {
    std::lock_guard<std::mutex> lock(m);
    auto pit = plots.find(plotId);
    if (pit == plots.end()) return {};
    auto mit = merged.find(plotId);
    if (mit != merged.end() && mit->second.first == pit->second.version) return mit->second.second;
    std::vector<FarQuad> quads;
    FarMergeCells(pit->second.cells, pit->second.frame, quads);
    merged[plotId] = { pit->second.version, quads };
    return quads;
}

void FarTileCache::bakeTile(Int3 tile, FarMeshData& out) {
    std::lock_guard<std::mutex> lock(m);
    for (const auto& kv : plots) {
        uint32_t id = kv.first;
        // Inline quadsFor logic (already holding the lock).
        auto mit = merged.find(id);
        std::vector<FarQuad> quads;
        if (mit != merged.end() && mit->second.first == kv.second.version) {
            quads = mit->second.second;
        } else {
            FarMergeCells(kv.second.cells, kv.second.frame, quads);
            merged[id] = { kv.second.version, quads };
        }
        FarBakeTile(quads, kv.second.frame, tile, out);
    }
}

// --- FarBakeTile ---

void FarBakeTile(const std::vector<FarQuad>& quads, const FarFrame& frame, Int3 tile, FarMeshData& out) {
    const double ax = (double)tile.x * (double)kFarTileM;
    const double ay = (double)tile.y * (double)kFarTileM;
    const double az = (double)tile.z * (double)kFarTileM;
    for (const FarQuad& q : quads) {
        if (q.tile.x != tile.x || q.tile.y != tile.y || q.tile.z != tile.z) continue;
        // Corner in body-local double.
        DVec3 o(q.origin.x, q.origin.y, q.origin.z);
        DVec3 c = frame.originD + DVec3(frame.east) * o.x + DVec3(frame.up) * o.y + DVec3(frame.north) * o.z;
        // du, dv: directions only (no anchor subtraction).
        DVec3 du(q.du.x, q.du.y, q.du.z);
        DVec3 dv(q.dv.x, q.dv.y, q.dv.z);
        // Four corners relative to tile anchor, in double.
        DVec3 corner = c - DVec3(ax, ay, az);
        DVec3 p0 = corner;
        DVec3 p1 = corner + du;
        DVec3 p2 = corner + dv;
        DVec3 p3 = corner + du + dv;
        // Winding: match EmitPoly (plots.cpp:1048-1061). The quad's outward normal is q.normal.
        // Cross product of (p1-p0) x (p2-p0) dot n; if > 0, flip triangles.
        Vector3 n = q.normal;
        DVec3 e1 = du, e2 = dv;
        double crx = e1.y * e2.z - e1.z * e2.y;
        double cry = e1.z * e2.x - e1.x * e2.z;
        double crz = e1.x * e2.y - e1.y * e2.x;
        double dot = crx * (double)n.x + cry * (double)n.y + crz * (double)n.z;
        bool flip = dot > 0.0;
        // Emit two triangles: (p0,p1,p2) and (p0,p2,p3), flipped if needed.
        const DVec3* tri[6];
        if (!flip) {
            tri[0] = &p0; tri[1] = &p1; tri[2] = &p2;
            tri[3] = &p0; tri[4] = &p2; tri[5] = &p3;
        } else {
            tri[0] = &p0; tri[1] = &p2; tri[2] = &p1;
            tri[3] = &p0; tri[4] = &p3; tri[5] = &p2;
        }
        for (int i = 0; i < 6; ++i) {
            const DVec3& p = *tri[i];
            out.pos.push_back((float)p.x);
            out.pos.push_back((float)p.y);
            out.pos.push_back((float)p.z);
            out.nrm.push_back(n.x);
            out.nrm.push_back(n.y);
            out.nrm.push_back(n.z);
            out.sky.push_back(0.0f);
            out.sky.push_back(0.0f);
            out.col.push_back(q.color.r);
            out.col.push_back(q.color.g);
            out.col.push_back(q.color.b);
            out.col.push_back(q.color.a);
        }
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
#include <raymath.h> // Vector3DotProduct in the tests below

TEST(PlotFarTile, TileOfFloorsNegatives) {
    EXPECT_EQ(FarTileOfD(DVec3(0.0, 0.0, 0.0)), (Int3{ 0, 0, 0 }));
    EXPECT_EQ(FarTileOfD(DVec3(127.9, -0.1, 256.0)), (Int3{ 0, -1, 2 })); // floor, not truncation: -0.1/128 floors to -1; 256/128 = 2
    EXPECT_EQ(FarTileOfD(DVec3(1000000.0, 0.0, -128.0)), (Int3{ 7812, 0, -1 })); // 1e6/128 = 7812.5 -> 7812; -128/128 = -1
}

TEST(PlotFarMerge, SingleCellIsSixQuads) {
    FarFrame frame = { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }; // body-local == plot metres
    const Color A = { 200, 100, 50, 255 };
    std::vector<FarCell> cells = { { { 0, 0, 0 }, A } };
    std::vector<FarQuad> out;
    FarMergeCells(cells, frame, out);
    ASSERT_EQ(out.size(), 6u);
    bool seen[6] = {};
    for (const FarQuad& q : out) {
        EXPECT_NEAR(sqrtf(Vector3DotProduct(q.du, q.du)), 0.5f, 1e-5f);
        EXPECT_NEAR(sqrtf(Vector3DotProduct(q.dv, q.dv)), 0.5f, 1e-5f);
        int f = -1;
        for (int i = 0; i < 6; ++i) if (q.normal.x == kFaceN[i].x && q.normal.y == kFaceN[i].y && q.normal.z == kFaceN[i].z) f = i;
        ASSERT_NE(f, -1);
        EXPECT_FALSE(seen[f]);
        seen[f] = true;
        const float faceOrigin = f == 1 || f == 3 || f == 5 ? 0.5f : 0.0f;
        for (int k = 0; k < 3; ++k) {
            const float want = kFaceN[f].x * (k == 0 ? 1.0f : 0.0f) + kFaceN[f].y * (k == 1 ? 1.0f : 0.0f) + kFaceN[f].z * (k == 2 ? 1.0f : 0.0f) != 0.0f ? faceOrigin : 0.0f;
            const float got = k == 0 ? q.origin.x : k == 1 ? q.origin.y : q.origin.z;
            EXPECT_NEAR(got, want, 1e-5f);
        }
        EXPECT_EQ(q.tile, (Int3{ 0, 0, 0 }));
    }
}

TEST(PlotFarMerge, TwoCellsMergeToSixQuads) {
    FarFrame frame = { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }; // body-local == plot metres
    const Color A = { 200, 100, 50, 255 };
    std::vector<FarCell> cells = { { { 0, 0, 0 }, A }, { { 1, 0, 0 }, A } };
    std::vector<FarQuad> out;
    FarMergeCells(cells, frame, out);
    ASSERT_EQ(out.size(), 6u);
    for (const FarQuad& q : out) {
        if (fabsf(q.normal.x) > 0.5f) {
            EXPECT_NEAR(sqrtf(Vector3DotProduct(q.du, q.du)), 0.5f, 1e-5f);
            EXPECT_NEAR(sqrtf(Vector3DotProduct(q.dv, q.dv)), 0.5f, 1e-5f);
            EXPECT_NEAR(q.origin.x, q.normal.x > 0.0f ? 1.0f : 0.0f, 1e-5f);
        } else {
            const float du = sqrtf(Vector3DotProduct(q.du, q.du)), dv = sqrtf(Vector3DotProduct(q.dv, q.dv));
            EXPECT_TRUE((fabsf(du - 1.0f) < 1e-5f && fabsf(dv - 0.5f) < 1e-5f) || (fabsf(du - 0.5f) < 1e-5f && fabsf(dv - 1.0f) < 1e-5f));
            if (q.normal.y < 0.0f) EXPECT_NEAR(q.origin.y, 0.0f, 1e-5f);
            if (q.normal.y > 0.0f) EXPECT_NEAR(q.origin.y, 0.5f, 1e-5f);
            if (q.normal.z < 0.0f) EXPECT_NEAR(q.origin.z, 0.0f, 1e-5f);
            if (q.normal.z > 0.0f) EXPECT_NEAR(q.origin.z, 0.5f, 1e-5f);
        }
    }
}

TEST(PlotFarMerge, DifferentColoursDoNotMerge) {
    FarFrame frame = { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }; // body-local == plot metres
    const Color A = { 200, 100, 50, 255 }, B = { 10, 20, 30, 255 };
    std::vector<FarCell> cells = { { { 0, 0, 0 }, A }, { { 1, 0, 0 }, B } };
    std::vector<FarQuad> out;
    FarMergeCells(cells, frame, out);
    ASSERT_EQ(out.size(), 10u);
    for (const FarQuad& q : out) {
        EXPECT_NEAR(sqrtf(Vector3DotProduct(q.du, q.du)), 0.5f, 1e-5f);
        EXPECT_NEAR(sqrtf(Vector3DotProduct(q.dv, q.dv)), 0.5f, 1e-5f);
    }
}

TEST(PlotFarMerge, HiddenFacesAreCulled) {
    FarFrame frame = { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }; // body-local == plot metres
    const Color A = { 200, 100, 50, 255 };
    std::vector<FarCell> cells;
    for (int x = 0; x <= 1; ++x) for (int y = 0; y <= 1; ++y) for (int z = 0; z <= 1; ++z) cells.push_back({ { x, y, z }, A });
    std::vector<FarQuad> out;
    FarMergeCells(cells, frame, out);
    ASSERT_EQ(out.size(), 6u);
    for (const FarQuad& q : out) {
        EXPECT_NEAR(sqrtf(Vector3DotProduct(q.du, q.du)), 1.0f, 1e-5f);
        EXPECT_NEAR(sqrtf(Vector3DotProduct(q.dv, q.dv)), 1.0f, 1e-5f);
        if (q.normal.x < 0.0f) EXPECT_NEAR(q.origin.x, 0.0f, 1e-5f);
        if (q.normal.x > 0.0f) EXPECT_NEAR(q.origin.x, 1.0f, 1e-5f);
    }
}

TEST(PlotFarMerge, CellsAtDifferentDepthsBothEmit) {
    FarFrame frame = { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }; // body-local == plot metres
    const Color A = { 200, 100, 50, 255 };
    std::vector<FarCell> cells = { { { 0, 0, 0 }, A }, { { 2, 0, 0 }, A } };
    std::vector<FarQuad> out;
    FarMergeCells(cells, frame, out);
    ASSERT_EQ(out.size(), 12u);
    float xf[4] = {};
    int nx = 0;
    for (const FarQuad& q : out) {
        EXPECT_NEAR(sqrtf(Vector3DotProduct(q.du, q.du)), 0.5f, 1e-5f);
        EXPECT_NEAR(sqrtf(Vector3DotProduct(q.dv, q.dv)), 0.5f, 1e-5f);
        if (fabsf(q.normal.x) > 0.5f) xf[nx++] = q.origin.x;
    }
    ASSERT_EQ(nx, 4);
    std::sort(xf, xf + 4);
    const float want[4] = { 0.0f, 0.5f, 1.0f, 1.5f };
    for (int i = 0; i < 4; ++i) EXPECT_NEAR(xf[i], want[i], 1e-5f);
}

TEST(PlotFarCache, TileOfIsStableAndFloorsNegatives) {
    FarTileCache c;
    EXPECT_EQ(c.tileOf(DVec3(0, 0, 0)), (Int3{ 0, 0, 0 }));
    EXPECT_EQ(c.tileOf(DVec3(127.999, 0, 0)), (Int3{ 0, 0, 0 }));
    EXPECT_EQ(c.tileOf(DVec3(128, 0, 0)), (Int3{ 1, 0, 0 }));
    EXPECT_EQ(c.tileOf(DVec3(-0.001, 0, 0)), (Int3{ -1, 0, 0 }));
    EXPECT_EQ(c.tileOf(DVec3(-1, 0, 0)), (Int3{ -1, 0, 0 }));
    EXPECT_EQ(c.tileAnchor(Int3{ 1, -2, 3 }), (DVec3(128, -256, 384)));
}

TEST(PlotFarCache, HysteresisHoldsBetweenBands) {
    FarTileCache c;
    std::vector<std::pair<Int3, Vector3>> centres = { { { 0, 0, 0 }, { 300, 0, 0 } } };
    Int3 tk = { 0, 0, 0 };
    c.updateFrame({ 0, 0, 0 }, centres);
    EXPECT_FALSE(c.tiles[tk].farActive); // d=300, between bands: stays false
    c.updateFrame({ 700, 0, 0 }, centres);
    EXPECT_TRUE(c.tiles[tk].farActive); // d=400 > kFarTileOnM(310)
    c.updateFrame({ 580, 0, 0 }, centres);
    EXPECT_TRUE(c.tiles[tk].farActive); // d=280, between bands: previous (true) holds
    c.updateFrame({ 500, 0, 0 }, centres);
    EXPECT_FALSE(c.tiles[tk].farActive); // d=200 < kFarTileOffM(250)
}

TEST(PlotFarCache, VersionChangeDirtiesTiles) {
    FarFrame frame = { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
    FarTileCache c;
    std::unordered_set<Int3> d1;
    c.invalidatePlot(7, 1, frame, {}, { { 0, 0, 0 } }, d1);
    ASSERT_EQ(d1.size(), 1u);
    EXPECT_EQ(d1.count(Int3{ 0, 0, 0 }), 1u);
    std::unordered_set<Int3> d2;
    c.invalidatePlot(7, 2, frame, {}, { { 1, 0, 0 } }, d2);
    EXPECT_EQ(d2.count(Int3{ 0, 0, 0 }), 1u); // old tile
    EXPECT_EQ(d2.count(Int3{ 1, 0, 0 }), 1u); // new tile
}

TEST(PlotFarCache, BakePlacesVerticesRelativeToAnchor) {
    FarFrame frame = { { 128.5, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { 128.5, 0, 0 } }; // originD the same corner in body-local doubles
    FarTileCache c;
    std::unordered_set<Int3> d;
    c.invalidatePlot(1, 1, frame, { FarCell{ { 0, 0, 0 }, { 255, 0, 0, 0 } } }, { { 1, 0, 0 } }, d);
    FarMeshData out;
    c.bakeTile(Int3{ 1, 0, 0 }, out);
    EXPECT_EQ(out.pos.size(), 108u);
    EXPECT_EQ(out.nrm.size(), 108u);
    EXPECT_EQ(out.sky.size(), 72u);
    EXPECT_EQ(out.col.size(), 144u); // 36 verts * 4 bytes each
    // every pos.x within [0.5, 1.0] and both 0.5 and 1.0 occur
    bool seen05 = false, seen10 = false;
    for (size_t i = 0; i < out.pos.size(); i += 3) {
        float px = out.pos[i];
        EXPECT_GE(px, 0.5f);
        EXPECT_LE(px, 1.0f);
        if (fabsf(px - 0.5f) < 1e-4f) seen05 = true;
        if (fabsf(px - 1.0f) < 1e-4f) seen10 = true;
    }
    EXPECT_TRUE(seen05);
    EXPECT_TRUE(seen10);
}
#endif
