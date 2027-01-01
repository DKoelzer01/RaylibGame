// (#2516) PROBE, never merge: the time from the end of a dig stroke until the new ground is on screen, in a dug-out room
// at the timing table's "quiet" place. Run with --baked-preview <export> once with RAYLIBGAME_ROCK_DETAIL=0 and once =1.
// The stroke is #6170's (one dig r = 1.5 m, terrain/touched-table). "Seen": this step runs at the start of a frame,
// before worldUpdate, so a node found swapped here (builtEditRev) was drawn and presented in the frame before.
// Lines "dl,<stroke>,<drawn nodes>,<all nodes>,<first drawn ms>,<last drawn ms>,<last drawn frames>,<last of all ms>,<edit call ms>".
#include "scenario.h"
#include "bakedpreview.h"
#include "terraindeltas.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <string>
#include <unordered_set>
#include <vector>

namespace {
constexpr double kX = 16250, kY = 17140; // the "quiet" place, file metres
constexpr float kStroke = 1.5f;
constexpr int kStrokes = 10;

double NowMs() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

struct Watched { NodeKey key; bool drawn; bool done; };
struct State {
    Vector3 at{}, up{}, east{}, north{}, middle{};
    std::vector<Vector3> room, strokes;
    std::vector<Watched> nodes;
    int stroke = 0, frame = 0, settled = 0;
    bool waiting = false;
    uint64_t rev = 0;
    double t0 = 0, call = 0, firstDrawn = -1, lastDrawn = -1, lastAll = 0, prevFrame = 0;
    int lastDrawnFrames = 0;
    std::vector<double> idleFrames;
} st;
}

SCENARIO("preview/rockdiglat") {
    s.tags = { "preview", "local" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day", "--no-hud" };
    s.timeout = 800.0;
    s.needsRender = true;
    s.step("settle at the place", 400.0, [](ScenarioCtx& c) {
        if (!c.field->preview) { c.skip("no --baked-preview file"); return true; }
        const PlanetField& f = *c.field;
        const Vector3 dir = f.preview->toDir(kX, kY, f.radius);
        st.at = Vector3Scale(dir, f.radius + (float)f.preview->ground(dir, f.radius));
        st.up = Vector3Normalize(st.at);
        st.east = Vector3Normalize(Vector3Perpendicular(st.up));
        st.north = Vector3CrossProduct(st.up, st.east);
        st.middle = Vector3Subtract(st.at, Vector3Scale(st.up, 2.0f));
        gScenarioCamera = true;
        const Vector3 eye = Vector3Add(st.at, Vector3Add(Vector3Scale(st.up, 7.0f), Vector3Scale(st.east, 4.0f)));
        c.camera(eye, st.middle, st.up);
        c.waitingFor("the terrain at the place");
        if (++st.frame < 180 || c.t < 4.0 || !WorldIdle()) return false;
        return true;
    });
    s.step("dig the room", 200.0, [](ScenarioCtx& c) {
        // chunk_build_bench.cpp's room: 5 x 5 x 3 strokes of 1.2 m, 1.2 m apart, its middle 2 m under the surface point.
        std::vector<TerrainEdit> e;
        for (int i = -2; i <= 2; ++i)
            for (int j = -2; j <= 2; ++j)
                for (int k = -1; k <= 1; ++k) {
                    const Vector3 p = Vector3Add(st.middle, Vector3Add(Vector3Scale(st.east, 1.2f * i),
                        Vector3Add(Vector3Scale(st.north, 1.2f * j), Vector3Scale(st.up, 1.2f * k))));
                    st.room.push_back(p);
                    e.push_back({ p, 1.2f, -1.0f, true });
                }
        // Strokes into the room's walls, corners and floor, chosen on the plain ground (the same in both arms): the first
        // kStrokes candidates of which at least a fifth of the samples are solid ground outside the room.
        const float cand[][3] = { { 3.8f, 0, -0.6f }, { -3.8f, 0, -0.6f }, { 0, 3.8f, -0.6f }, { 0, -3.8f, -0.6f },
            { 3.2f, 3.2f, -0.6f }, { -3.2f, -3.2f, -0.6f }, { 3.2f, -3.2f, -0.6f }, { -3.2f, 3.2f, -0.6f },
            { 0, 0, -2.8f }, { 1.8f, 1.8f, -2.8f }, { -1.8f, -1.8f, -2.8f }, { 1.8f, -1.8f, -2.8f }, { -1.8f, 1.8f, -2.8f },
            { 3.8f, 1.8f, -1.6f }, { -3.8f, -1.8f, -1.6f }, { 1.8f, 3.8f, -1.6f }, { -1.8f, -3.8f, -1.6f } };
        const PlanetField& f = *c.field;
        for (const auto& o : cand) {
            const Vector3 p = Vector3Add(st.middle, Vector3Add(Vector3Scale(st.east, o[0]),
                Vector3Add(Vector3Scale(st.north, o[1]), Vector3Scale(st.up, o[2]))));
            int solid = 0, all = 0;
            for (int x = -3; x <= 3; ++x)
                for (int y = -3; y <= 3; ++y)
                    for (int z = -3; z <= 3; ++z) {
                        const Vector3 q = { p.x + 0.5f * x, p.y + 0.5f * y, p.z + 0.5f * z };
                        if (Vector3Distance(p, q) > kStroke) continue;
                        ++all;
                        bool dug = false;
                        for (const Vector3& r : st.room) dug = dug || Vector3Distance(r, q) < 1.2f;
                        solid += !dug && f.preview->solid(q, f.radius, 2.0f) > 0;
                    }
            if ((int)st.strokes.size() < kStrokes && solid * 5 >= all) {
                printf("dlstroke,%zu,east %.1f,north %.1f,up %.1f,solid %d of %d\n", st.strokes.size(), o[0], o[1], o[2], solid, all);
                st.strokes.push_back(p);
            }
        }
        c.check("ten strokes have ground to dig", (int)st.strokes.size() == kStrokes);
        ApplyTerrainEdits(*c.body, e.data(), e.size(), EditCause::Player);
        return true;
    });
    s.step("strokes", 400.0, [](ScenarioCtx& c) {
        Planetoid& p = *c.body;
        const double now = NowMs();
        const double frameMs = st.prevFrame > 0 ? now - st.prevFrame : 0;
        st.prevFrame = now;
        ++st.frame;
        if (!st.waiting) {
            c.waitingFor("an idle world");
            if (!WorldIdle()) { st.settled = 0; return false; }
            if (++st.settled < 60) { if (st.settled > 10) st.idleFrames.push_back(frameMs); return false; }
            if (st.stroke >= (int)st.strokes.size()) return true;
            std::unordered_map<NodeKey, uint32_t> before = p.requestedVersion;
            std::unordered_set<const Chunk*> drawn(p.drawList.begin(), p.drawList.end());
            const TerrainEdit e{ st.strokes[st.stroke], kStroke, -1.0f, true };
            st.t0 = NowMs();
            ApplyTerrainEdits(p, &e, 1, EditCause::Player);
            st.call = NowMs() - st.t0;
            st.rev = World_EditRevision(p);
            st.nodes.clear();
            for (const auto& [key, v] : p.requestedVersion) {
                auto b = before.find(key);
                if (b != before.end() && b->second == v) continue;
                auto it = p.nodes.find(key);
                if (it == p.nodes.end()) continue;
                st.nodes.push_back({ key, drawn.count(it->second.get()) > 0, false });
            }
            st.firstDrawn = st.lastDrawn = -1; st.lastAll = 0; st.frame = 0; st.waiting = true;
            return false;
        }
        c.waitingForWall("the stroke's nodes");
        const double since = now - st.t0;
        bool all = true, allDrawn = true;
        for (Watched& w : st.nodes) {
            if (!w.done) {
                auto it = p.nodes.find(w.key);
                if (it == p.nodes.end() || it->second->builtEditRev >= st.rev) {
                    w.done = true;
                    st.lastAll = since;
                    if (w.drawn) {
                        if (st.firstDrawn < 0) st.firstDrawn = since;
                        st.lastDrawn = since; st.lastDrawnFrames = st.frame;
                    }
                }
            }
            all = all && w.done;
            allDrawn = allDrawn && (w.done || !w.drawn);
        }
        if (!all && since < 30000) return false;
        int nDrawn = 0, left = 0;
        std::string levels;
        for (const Watched& w : st.nodes) { nDrawn += w.drawn; left += !w.done; levels += (w.drawn ? " L" : " l") + std::to_string(w.key.level); }
        printf("dl,%d,%d,%zu,%.1f,%.1f,%d,%.1f,%.1f\n", st.stroke, nDrawn, st.nodes.size(), st.firstDrawn, st.lastDrawn,
               st.lastDrawnFrames, st.lastAll, st.call);
        printf("dlnodes,%d,%s\n", st.stroke, levels.c_str());
        c.check("stroke " + std::to_string(st.stroke) + ": drawn nodes touched and every node arrived", nDrawn >= 1 && left == 0 && allDrawn);
        ++st.stroke; st.waiting = false; st.settled = 0;
        return false;
    });
    s.step("after", 60.0, [](ScenarioCtx& c) {
        std::vector<double> v = st.idleFrames;
        std::sort(v.begin(), v.end());
        printf("dlframe,median %.2f ms,p95 %.2f ms,of %zu idle frames,switch %s\n", v.empty() ? 0 : v[v.size() / 2],
               v.empty() ? 0 : v[v.size() * 95 / 100], v.size(), gBakedPreviewRockDetail ? "on" : "off");
        c.grab("room");
        return true;
    });
}
