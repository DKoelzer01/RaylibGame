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

// Body-local corner of a cell-corner in plot metres (FarQuad contract: origin.x*east + origin.y*up + origin.z*north + originD).
DVec3 FarCornerBL(const FarFrame& frame, const float cornerM[3]) {
    return frame.originD + DVec3(frame.east) * (double)cornerM[0] + DVec3(frame.up) * (double)cornerM[1] + DVec3(frame.north) * (double)cornerM[2];
}

// Can a greedy rectangle extend from its anchor corner to farCell without crossing a 128 m tile boundary?
// The anchor cell is always accepted; this checks only the extension. Pull in 1e-6 m along the
// extension axis so a corner exactly on the boundary stays in the lower tile.
bool FarRectFitsTile(const int farCell[3], const int anchorCell[3], int extAxis, const FarFrame& frame) {
    float anchorM[3] = {}, farM[3] = {};
    for (int k = 0; k < 3; ++k) { anchorM[k] = (float)anchorCell[k] * kFarCellM; farM[k] = (float)farCell[k] * kFarCellM; }
    const DVec3 anchorBL = FarCornerBL(frame, anchorM);
    const DVec3 c = FarCornerBL(frame, farM) - DVec3(FarAxisVec(frame, extAxis)) * 1e-6;
    return FarTileOfD(c) == FarTileOfD(anchorBL);
}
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
            if ((c.hidden >> f & 1) || occupied.count(nc)) continue; // the face is hidden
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

            // Greedy merge, fixed scan; rectangles never span a 128 m tile boundary.
            for (int vv = 0; vv < h; ++vv) {
                for (int uu = 0; uu < w; ++uu) {
                    if (!g[vv][uu]) continue; // empty slot: try the next one
                    // Corner in cells, then metres (needed for the tile-boundary check below).
                    int corner[3] = {};
                    corner[u] = uMin + uu;
                    corner[v] = vMin + vv;
                    corner[a] = p + (f & 1); // + faces put the corner at cell coordinate + 1 on the face axis (far side); - faces at the cell coordinate (FarQuad contract; micromesh.h:10).
                    float cornerM[3] = {};
                    for (int k = 0; k < 3; ++k) cornerM[k] = (float)corner[k] * kFarCellM;

                    int run = 1; // anchor cell always accepted
                    while (uu + run < w && g[vv][uu + run]) {
                        int far[3] = {};
                        for (int k = 0; k < 3; ++k) far[k] = corner[k];
                        far[u] += run + 1; // far corner of the candidate rectangle (one past the new cell)
                        if (!FarRectFitsTile(far, corner, u, frame)) break;
                        ++run;
                    }
                    int tall = 1;
                    while (vv + tall < h) {
                        bool all = true;
                        for (int m = 0; m < run; ++m) if (!g[vv + tall][uu + m]) { all = false; break; }
                        if (!all) break;
                        int far[3] = {};
                        for (int k = 0; k < 3; ++k) far[k] = corner[k];
                        far[v] += tall + 1; // far corner in the v direction (one past the new row)
                        if (!FarRectFitsTile(far, corner, v, frame)) break;
                        ++tall;
                    }
                    const int su = run, sv = tall;
                    const FarCell* c0 = g[vv][uu];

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
                    uu += run - 1; // --uu by the for-loop increment lands on the first unconsumed cell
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
    updateSections(plotId, version, 0, frame, tiles, true, { { Int3{ 0, 0, 0 }, cells } }, {}, dirtyOut);
}

void FarTileCache::updateSections(uint32_t plotId, uint64_t version, uint64_t serial, const FarFrame& frame, const std::unordered_set<Int3>& tiles, bool full,
                                  FarSectionCells&& changed, const std::unordered_set<Int3>& changedTiles, std::unordered_set<Int3>& dirtyOut) {
    std::lock_guard<std::mutex> lock(m);
    FarPlotState& st = plots[plotId];
    if (full) {
        for (const Int3& t : st.tiles) dirtyOut.insert(t);
        for (const Int3& t : tiles) dirtyOut.insert(t);
        st.sections.clear();
    } else
        for (const Int3& t : changedTiles) dirtyOut.insert(t);
    st.version = version;
    st.serial = serial;
    st.frame = frame;
    st.tiles = tiles;
    for (auto& [key, cells] : changed) {
        if (cells.empty()) { st.sections.erase(key); continue; }
        auto sec = std::make_shared<FarSection>();
        sec->cells = std::move(cells);
        st.sections[key] = std::move(sec);
    }
}

void FarTileCache::dropPlot(uint32_t plotId) {
    std::lock_guard<std::mutex> lock(m);
    plots.erase(plotId);
}

void FarTileCache::retireIfUnused(Int3 tile, const std::unordered_set<Int3>& usedTiles) {
    if (!usedTiles.count(tile)) tiles.erase(tile); // (#5601) no remaining plot reaches it: drop the entry, or farUpdate re-bakes the empty tile forever
}

// (#5492) The lock only covers the copy of the section pointers: the main thread's update never waits on a merge or a bake.
void FarTileCache::bakeTile(Int3 tile, FarMeshData& out) {
    std::vector<std::pair<FarFrame, std::vector<std::shared_ptr<FarSection>>>> work;
    {
        std::lock_guard<std::mutex> lock(m);
        work.reserve(plots.size());
        for (const auto& kv : plots) {
            std::vector<std::shared_ptr<FarSection>> secs;
            secs.reserve(kv.second.sections.size());
            for (const auto& s : kv.second.sections) secs.push_back(s.second);
            work.push_back({ kv.second.frame, std::move(secs) });
        }
    }
    for (const auto& [frame, secs] : work)
        for (const auto& sec : secs) {
            std::call_once(sec->once, [&] {
                FarMergeCells(sec->cells, frame, sec->quads);
                cellsMerged += (long)sec->cells.size();
            });
            FarBakeTile(sec->quads, frame, tile, out);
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
        // Winding: match EmitPoly (plots.cpp:1048-1061). q.normal is plot-space and the plot frame is
        // left-handed, so rotate it into body space (nb) before the winding test; du/dv are body-local.
        Vector3 nb = Vector3Add(Vector3Add(Vector3Scale(frame.east, q.normal.x), Vector3Scale(frame.up, q.normal.y)),
                                Vector3Scale(frame.north, q.normal.z));
        DVec3 e1 = du, e2 = dv;
        double crx = e1.y * e2.z - e1.z * e2.y;
        double cry = e1.z * e2.x - e1.x * e2.z;
        double crz = e1.x * e2.y - e1.y * e2.x;
        double dot = crx * (double)nb.x + cry * (double)nb.y + crz * (double)nb.z;
        // The face is outward-wound when (du x dv) . nb > 0; flip it otherwise so the emitted
        // geometric normal points along nb (body space).
        bool flip = dot < 0.0;
        // Emit two triangles split along the p0-p3 diagonal: (p0,p1,p3) and (p0,p3,p2),
        // reversed when flip is set; the old p0-p2 split left the region near p1 and p3 uncovered.
        const DVec3* tri[6];
        if (!flip) {
            tri[0] = &p0; tri[1] = &p1; tri[2] = &p3;
            tri[3] = &p0; tri[4] = &p3; tri[5] = &p2;
        } else {
            tri[0] = &p0; tri[1] = &p3; tri[2] = &p1;
            tri[3] = &p0; tri[4] = &p2; tri[5] = &p3;
        }
        for (int i = 0; i < 6; ++i) {
            const DVec3& p = *tri[i];
            out.pos.push_back((float)p.x);
            out.pos.push_back((float)p.y);
            out.pos.push_back((float)p.z);
            out.nrm.push_back(nb.x);
            out.nrm.push_back(nb.y);
            out.nrm.push_back(nb.z);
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

TEST(PlotFarSplit, GreedyRectangleStopsAtTileBoundary) {
    // Wall of ten same-colour cells along u (east), starting 1.1 m before the x = 128 m tile boundary:
    // the greedy rectangle may not run across it, or the quad would cover geometry the next tile has
    // to draw and the two tiles would show holes when they activate independently.
    FarFrame f;
    f.origin = Vector3{ 0, 0, 0 };
    f.east = Vector3{ 1, 0, 0 };
    f.up = Vector3{ 0, 1, 0 };
    f.north = Vector3{ 0, 0, -1 };
    f.originD = DVec3(126.9, 0.0, 10.0); // z = 10 keeps every cell in z-tile 0
    const Color A = { 200, 120, 60, 255 };
    std::vector<FarCell> cells;
    for (int i = 0; i < 10; ++i) cells.push_back({ { i, 0, 0 }, A }); // cell i spans body-local x = 126.9 + 0.5 i .. 127.4 + 0.5 i
    std::vector<FarQuad> quads;
    FarMergeCells(cells, f, quads);
    ASSERT_FALSE(quads.empty());

    // The body-local x extent of each quad.
    auto xExtent = [&](const FarQuad& q) -> std::pair<double, double> {
        const DVec3 c = f.originD + DVec3(Vector3Add(Vector3Add(
            Vector3Scale(f.east, q.origin.x), Vector3Scale(f.up, q.origin.y)),
            Vector3Scale(f.north, q.origin.z)));
        const DVec3 du(q.du.x, q.du.y, q.du.z), dv(q.dv.x, q.dv.y, q.dv.z);
        const double xs[4] = { c.x, c.x + du.x, c.x + dv.x, c.x + du.x + dv.x };
        return { *std::min_element(xs, xs + 4), *std::max_element(xs, xs + 4) };
    };

    // Assert 1: some quad ends at 127.9 and some starts at 127.9; some ends at 128.4 and some starts at 128.4.
    bool has1279End = false, has1279Start = false, has1284End = false, has1284Start = false;
    for (const FarQuad& q : quads) {
        auto [xmin, xmax] = xExtent(q);
        if (fabs(xmax - 127.9) < 1e-3) has1279End = true;
        if (fabs(xmin - 127.9) < 1e-3) has1279Start = true;
        if (fabs(xmax - 128.4) < 1e-3) has1284End = true;
        if (fabs(xmin - 128.4) < 1e-3) has1284Start = true;
    }
    EXPECT_TRUE(has1279End) << "no quad ends at x = 127.9";
    EXPECT_TRUE(has1279Start) << "no quad starts at x = 127.9";
    EXPECT_TRUE(has1284End) << "no quad ends at x = 128.4";
    EXPECT_TRUE(has1284Start) << "no quad starts at x = 128.4";

    // Assert 2: nothing long crosses a tile boundary.
    for (const FarQuad& q : quads) {
        auto [xmin, xmax] = xExtent(q);
        if (xmax - xmin > kFarCellM + 1e-3) {
            for (int m = 0; ; ++m) {
                if (128.0 * m <= xmin) continue;
                if (128.0 * m >= xmax) break;
                FAIL() << "quad x extent [" << xmin << ", " << xmax << "] crosses x = " << 128.0 * m;
                break;
            }
        }
    }

    // Assert 3: coverage - the union of x extents on one long side face covers [126.9, 131.9] with no gap.
    {
        std::vector<std::pair<double, double>> extents;
        for (const FarQuad& q : quads) {
            if (q.normal.z < -0.5f) extents.push_back(xExtent(q)); // one side face only (-z)
        }
        std::sort(extents.begin(), extents.end());
        ASSERT_FALSE(extents.empty());
        EXPECT_NEAR(extents.front().first, 126.9, 1e-3) << "first quad does not start at 126.9";
        for (size_t i = 1; i < extents.size(); ++i) {
            EXPECT_NEAR(extents[i].first, extents[i - 1].second, 1e-3)
                << "gap at x = " << extents[i].first;
        }
        EXPECT_NEAR(extents.back().second, 131.9, 1e-3) << "last quad does not end at 131.9";
    }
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

TEST(PlotFarBake, OutwardFaceWoundOutAndNormalPushedInBodySpace) {
    // Left-handed frame: north = up x east. The +z face's plot-space normal (0,0,1) rotates to nb = (0,0,-1)
    // in body space. The code keeps the vertex order when (du x dv) . nb > 0 and flips otherwise; here
    // (du x dv) . nb = -0.25 < 0, so the emitted order is flipped and the first triangle's geometric
    // normal (p1-p0) x (p2-p0) = (0,0,-0.25) dots nb positively.
    FarFrame f;
    f.origin = Vector3{ 0, 0, 0 };
    f.east = Vector3{ 1, 0, 0 };
    f.up = Vector3{ 0, 1, 0 };
    f.north = Vector3{ 0, 0, -1 };
    f.originD = DVec3(0.0, 0.0, 0.0);
    FarQuad q;
    q.origin = Vector3{ 0, 0, 0 };
    q.du = Vector3{ 0.5f, 0, 0 };
    q.dv = Vector3{ 0, 0.5f, 0 };
    q.normal = Vector3{ 0, 0, 1 };
    q.color = { 255, 0, 0, 255 };
    q.tile = FarTileOfD(DVec3(0.25, 0.25, 0.5));
    FarMeshData out;
    FarBakeTile({ q }, f, q.tile, out);
    ASSERT_EQ(out.pos.size(), 18u); // one quad emitted as 6 vertices (two triangles)
    ASSERT_EQ(out.nrm.size(), 18u);
    const Vector3 nb = { 0, 0, -1 };
    // First triangle: (p1-p0) x (p2-p0) must dot nb positively.
    const Vector3 p0 = { out.pos[0], out.pos[1], out.pos[2] };
    const Vector3 p1 = { out.pos[3], out.pos[4], out.pos[5] };
    const Vector3 p2 = { out.pos[6], out.pos[7], out.pos[8] };
    const Vector3 geom = Vector3CrossProduct(Vector3Subtract(p1, p0), Vector3Subtract(p2, p0));
    EXPECT_GT(Vector3DotProduct(geom, nb), 0.0f);
    // Every pushed normal equals nb (body space), not the plot-space q.normal.
    for (size_t i = 0; i < out.nrm.size(); i += 3) {
        EXPECT_NEAR(out.nrm[i], nb.x, 1e-4f);
        EXPECT_NEAR(out.nrm[i + 1], nb.y, 1e-4f);
        EXPECT_NEAR(out.nrm[i + 2], nb.z, 1e-4f);
    }
}

TEST(PlotFarBake, InwardWoundFaceIsFlippedToo) {
    // -z face: q.normal = (0,0,-1) rotates to nb = (0,0,1) in body space; the geometric normal
    // (du x dv) = (0,0,-0.25) dots nb negatively, so this triangle must flip as well.
    FarFrame f;
    f.origin = Vector3{ 0, 0, 0 };
    f.east = Vector3{ 1, 0, 0 };
    f.up = Vector3{ 0, 1, 0 };
    f.north = Vector3{ 0, 0, -1 };
    f.originD = DVec3(0.0, 0.0, 0.0);
    FarQuad q;
    q.origin = Vector3{ 0, 0.5f, 0 };
    q.du = Vector3{ 0.5f, 0, 0 };
    q.dv = Vector3{ 0, -0.5f, 0 };
    q.normal = Vector3{ 0, 0, -1 };
    q.color = { 255, 0, 0, 255 };
    q.tile = FarTileOfD(DVec3(0.25, 0.25, 0.5));
    FarMeshData out;
    FarBakeTile({ q }, f, q.tile, out);
    ASSERT_EQ(out.pos.size(), 18u);
    ASSERT_EQ(out.nrm.size(), 18u);
    const Vector3 nb = { 0, 0, 1 };
    const Vector3 p0 = { out.pos[0], out.pos[1], out.pos[2] };
    const Vector3 p1 = { out.pos[3], out.pos[4], out.pos[5] };
    const Vector3 p2 = { out.pos[6], out.pos[7], out.pos[8] };
    const Vector3 geom = Vector3CrossProduct(Vector3Subtract(p1, p0), Vector3Subtract(p2, p0));
    EXPECT_GT(Vector3DotProduct(geom, nb), 0.0f);
    for (size_t i = 0; i < out.nrm.size(); i += 3) {
        EXPECT_NEAR(out.nrm[i], nb.x, 1e-4f);
        EXPECT_NEAR(out.nrm[i + 1], nb.y, 1e-4f);
        EXPECT_NEAR(out.nrm[i + 2], nb.z, 1e-4f);
    }
}

TEST(PlotFarBake, QuadTrianglesCoverTheWholeQuad) {
    // du twice dv (0.5 m and 0.25 m): the two emitted triangles must cover the full rectangle, not
    // just the p0-p2 half, with both faces still wound outward.
    FarFrame f;
    f.origin = Vector3{ 0, 0, 0 };
    f.east = Vector3{ 1, 0, 0 };
    f.up = Vector3{ 0, 1, 0 };
    f.north = Vector3{ 0, 0, -1 };
    f.originD = DVec3(0.0, 0.0, 0.0);
    FarQuad q;
    q.origin = Vector3{ 0, 0, 0 };
    q.du = Vector3{ 0.5f, 0, 0 };
    q.dv = Vector3{ 0, 0.25f, 0 };
    q.normal = Vector3{ 0, 0, 1 };
    q.color = { 255, 0, 0, 255 };
    q.tile = FarTileOfD(DVec3(0.25, 0.125, 0.0));
    FarMeshData out;
    FarBakeTile({ q }, f, q.tile, out);
    ASSERT_EQ(out.pos.size(), 18u);
    ASSERT_EQ(out.nrm.size(), 18u);

    const DVec3 du = DVec3(q.du);
    const DVec3 dv = DVec3(q.dv);
    const DVec3 corner = f.originD + DVec3(f.east) * (double)q.origin.x + DVec3(f.up) * (double)q.origin.y + DVec3(f.north) * (double)q.origin.z;
    const double crx = du.y * dv.z - du.z * dv.y;
    const double cry = du.z * dv.x - du.x * dv.z;
    const double crz = du.x * dv.y - du.y * dv.x;
    const double quadArea = std::sqrt(crx * crx + cry * cry + crz * crz); // m^2

    // The baked positions are tile-relative floats.
    const double ax = (double)q.tile.x * (double)kFarTileM;
    const double ay = (double)q.tile.y * (double)kFarTileM;
    const double az = (double)q.tile.z * (double)kFarTileM;
    DVec3 v[6];
    for (int i = 0; i < 6; ++i) {
        v[i] = DVec3((double)out.pos[i * 3 + 0] + ax,
                     (double)out.pos[i * 3 + 1] + ay,
                     (double)out.pos[i * 3 + 2] + az);
    }

    auto area = [](const DVec3& a, const DVec3& b, const DVec3& c) {
        const DVec3 ab = b - a, ac = c - a;
        const double cx = ab.y * ac.z - ab.z * ac.y;
        const double cy = ab.z * ac.x - ab.x * ac.z;
        const double cz = ab.x * ac.y - ab.y * ac.x;
        return 0.5 * std::sqrt(cx * cx + cy * cy + cz * cz);
    };

    // 1. The two triangle areas cover the whole quad area.
    EXPECT_NEAR(area(v[0], v[1], v[2]) + area(v[3], v[4], v[5]), quadArea, 1e-4);

    // 2. X lies strictly inside one triangle. With the old p0-p2 split X is on edge p1-p2, so a
    //    point on an edge does not count.
    const DVec3 X = corner + du * 0.9 + dv * 0.1;
    // Barycentric weights with the standard cross-product formulas.
    auto barycentric = [&](const DVec3& a, const DVec3& b, const DVec3& c) {
        const DVec3 ab = b - a, ac = c - a, ax_ = X - a;
        const DVec3 cross_ab_ac = { ab.y * ac.z - ab.z * ac.y,
                                     ab.z * ac.x - ab.x * ac.z,
                                     ab.x * ac.y - ab.y * ac.x };
        const double denom2 = cross_ab_ac.x * cross_ab_ac.x + cross_ab_ac.y * cross_ab_ac.y + cross_ab_ac.z * cross_ab_ac.z;
        if (denom2 < 1e-12) return std::make_tuple(-1.0, -1.0, -1.0); // degenerate
        
        // w1 = area(a, X, c) / area(a, b, c)
        const DVec3 cross_ax_ac = { ax_.y * ac.z - ax_.z * ac.y,
                                     ax_.z * ac.x - ax_.x * ac.z,
                                     ax_.x * ac.y - ax_.y * ac.x };
        const double w1 = (cross_ax_ac.x * cross_ab_ac.x + cross_ax_ac.y * cross_ab_ac.y + cross_ax_ac.z * cross_ab_ac.z) / denom2;
        
        // w2 = area(a, b, X) / area(a, b, c)
        const DVec3 cross_ab_ax = { ab.y * ax_.z - ab.z * ax_.y,
                                     ab.z * ax_.x - ab.x * ax_.z,
                                     ab.x * ax_.y - ab.y * ax_.x };
        const double w2 = (cross_ab_ax.x * cross_ab_ac.x + cross_ab_ax.y * cross_ab_ac.y + cross_ab_ax.z * cross_ab_ac.z) / denom2;
        
        const double w0 = 1.0 - w1 - w2;

        return std::make_tuple(w0, w1, w2);
    };

    bool inside = false;
    for (int t = 0; t < 2; ++t) {
        auto [w0, w1, w2] = barycentric(v[t * 3], v[t * 3 + 1], v[t * 3 + 2]);
        if (w0 > 1e-6 && w1 > 1e-6 && w2 > 1e-6) inside = true;
    }
    EXPECT_TRUE(inside) << "X does not lie strictly inside either triangle";

    // 3. Each triangle is wound with its pushed normal.
    for (int t = 0; t < 2; ++t) {
        const DVec3& a = v[t * 3];
        const DVec3& b = v[t * 3 + 1];
        const DVec3& c = v[t * 3 + 2];
        const DVec3 ab = b - a, ac = c - a;
        const DVec3 geom = { ab.y * ac.z - ab.z * ac.y,
                             ab.z * ac.x - ab.x * ac.z,
                             ab.x * ac.y - ab.y * ac.x };
        const DVec3 n((double)out.nrm[t * 9 + 0],
                      (double)out.nrm[t * 9 + 1],
                      (double)out.nrm[t * 9 + 2]);
        EXPECT_GT(geom.x * n.x + geom.y * n.y + geom.z * n.z, 0.0) << "triangle " << t;
    }
}
#endif
