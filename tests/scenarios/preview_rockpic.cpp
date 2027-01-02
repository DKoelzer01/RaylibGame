// (#2516) PROBE, never merge: day pictures of the rock detail at the 2b timing places, and number checks beside them.
// Run once with RAYLIBGAME_ROCK_DETAIL=0 and once with =1; the camera depends on the plain ground only, so both runs look
// from the same points. RAYLIBGAME_SLIDE_SHOTS=<folder> takes the pictures.
#include "scenario.h"
#include "bakedpreview.h"
#include "player.h"
#include "terraindeltas.h"
#include "trees.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <vector>

Vector3 gProbeSun{}; // PROBE: read by main.cpp

namespace {
struct Place { const char* name; double x, y; };
const Place kPlaces[] = { { "quiet", 16250, 17140 }, { "mixed", 18710, 16700 }, { "broken", 18030, 16700 },
                          { "bedded", 16844, 18036 }, { "bedded5", 18560, 17380 } };
Place gSpots[5]; // per place, where the detail changes most ground within 15 m (worked out from the file, not the switch)
struct View { Vector3 eye{}, target{}, up{}; float fovy = 0; };
View view;
float gFovy = 0;
int frames = 0;

Vector3 At(const PlanetField& f, double x, double y, double z) {
    return Vector3Scale(f.preview->toDir(x, y, f.radius), f.radius + (float)z);
}
double Ground(const PlanetField& f, double x, double y) { return f.preview->ground(f.preview->toDir(x, y, f.radius), f.radius); }
// Downhill direction of the plain ground at the place, in the file's metres.
void Downhill(const PlanetField& f, const Place& p, double& dx, double& dy) {
    const double gx = Ground(f, p.x + 4, p.y) - Ground(f, p.x - 4, p.y), gy = Ground(f, p.x, p.y + 4) - Ground(f, p.x, p.y - 4);
    const double n = std::max(1e-6, std::hypot(gx, gy));
    dx = -gx / n; dy = -gy / n;
}
// A camera `dist` m from the place, downhill of it: the first pitch with the eye over the ground and a clear line on the
// PLAIN ground (the same in both runs).
bool Camera(ScenarioCtx& c, const Place& p, float dist, View& out) {
    const PlanetField& f = *c.field;
    double dx, dy; Downhill(f, p, dx, dy);
    const double zt = Ground(f, p.x, p.y);
    const Vector3 target = At(f, p.x, p.y, zt);
    for (int pitch : { 25, 15, 35, 5, 45, 55, 65 }) {
        const double a = pitch * PI / 180.0, h = dist * std::cos(a), ez = zt + dist * std::sin(a);
        const double ex = p.x + dx * h, ey = p.y + dy * h, over = ez - Ground(f, ex, ey);
        if (over < 1.7) continue;
        const Vector3 eye = At(f, ex, ey, ez);
        bool clear = true;
        for (float t = 0.0f; clear && t < dist - 2.0f; t += 0.25f)
            clear = f.density(Vector3Lerp(eye, target, t / dist), nullptr, 2.0f) < ISO_LEVEL;
        if (!clear) continue;
        out = { eye, target, Vector3Normalize(eye), 0 };
        char line[200];
        snprintf(line, sizeof line, "camera %s %.0f m: pitch %d deg down, eye %.1f m over the ground under it, distance %.1f m, line clear",
                 p.name, dist, pitch, over, Vector3Distance(eye, target));
        c.note(line);
        return true;
    }
    c.check(std::string("a clear camera at ") + p.name + " " + std::to_string((int)dist), false);
    return false;
}

// Floating trees: each plant's base against the ground under it, read at a footprint (0: near mesh, 2: 2 m nodes).
void Trees(ScenarioCtx& c, const Place& p, Vector3 at) {
    if (!c.body->trees) { c.note("no tree system"); return; }
    std::vector<Plant> plants;
    c.body->trees->plantsNear(at, 200.0f, plants);
    // How many stand where the ground at footprint 0 is not the ground at footprint 2 (switch on: on the rock detail).
    int onDetail = 0;
    for (const Plant& pl : plants) {
        const Vector3 up = Vector3Normalize(pl.base);
        float top[2] = { -100.0f, -100.0f };
        for (int k = 0; k < 2; ++k)
            for (float h = 3.0f; h > -4.0f; h -= 0.02f)
                if (c.field->density(Vector3Add(pl.base, Vector3Scale(up, h)), c.body->edits.get(), 2.0f * k) >= ISO_LEVEL) { top[k] = h; break; }
        onDetail += std::fabs(top[0] - top[1]) > 0.03f;
    }
    c.note(std::string("plants ") + p.name + " on ground that differs between footprint 0 and 2: " + std::to_string(onDetail) + " of " + std::to_string(plants.size()));
    for (float fp : { 0.0f, 2.0f }) {
        int n = 0, over = 0, under = 0, none = 0; float worst = -100.0f, deepest = 100.0f; int trees = 0;
        for (const Plant& pl : plants) {
            const Vector3 up = Vector3Normalize(pl.base);
            float gap = -100.0f; // m of the base over the first solid point under it
            for (float h = 3.0f; h > -4.0f; h -= 0.02f)
                if (c.field->density(Vector3Add(pl.base, Vector3Scale(up, h)), c.body->edits.get(), fp) >= ISO_LEVEL) { gap = -h; break; }
            ++n; trees += pl.tree();
            if (gap < -99.0f) { ++none; continue; }
            worst = std::max(worst, gap); deepest = std::min(deepest, gap);
            over += gap > 0.05f; under += gap < -1.0f;
        }
        char line[240];
        snprintf(line, sizeof line, "plants %s footprint %.0f: %d (%d trees) within 200 m; base over the ground by more than 0.05 m: %d (largest %+.2f m); "
                 "more than 1 m under: %d (deepest %+.2f); no ground within 4 m under: %d", p.name, fp, n, trees, over, n ? worst : 0.0f, under, n ? deepest : 0.0f, none);
        c.note(line);
    }
}

// Floating rock and closed air pockets: 6-connected pieces of a 20 m box at 0.25 m that do not reach the box's faces.
// Also the share of samples where the switch's ground differs from the plain one.
void Pieces(ScenarioCtx& c, const Place& p, Vector3 at, const char* what) {
    constexpr int N = 81; constexpr float H = 0.25f;
    std::vector<uint8_t> s((size_t)N * N * N), seen(s.size(), 0);
    size_t differ = 0;
    const Vector3 o = Vector3AddValue(at, -H * (N / 2));
    for (int z = 0; z < N; ++z)
        for (int y = 0; y < N; ++y)
            for (int x = 0; x < N; ++x) {
                const Vector3 q = { o.x + x * H, o.y + y * H, o.z + z * H };
                s[((size_t)z * N + y) * N + x] = c.field->density(q, c.body->edits.get(), 0.0f) >= ISO_LEVEL;
                differ += (c.field->preview->solid(q, c.field->radius, 0.0f) > 0) != (c.field->preview->solid(q, c.field->radius, 2.0f) > 0);
            }
    struct Found { int count = 0; size_t samples = 0, largest = 0; } found[2];
    std::vector<int> stack, piece;
    for (int start = 0; start < (int)s.size(); ++start) {
        if (seen[start]) continue;
        const uint8_t kind = s[start];
        bool edge = false;
        size_t size = 0;
        stack.assign(1, start); seen[start] = 1;
        while (!stack.empty()) {
            const int k = stack.back(); stack.pop_back();
            ++size;
            const int q[3] = { k % N, k / N % N, k / N / N }, step[3] = { 1, N, N * N };
            for (int a = 0; a < 3; ++a) {
                if (q[a] == 0 || q[a] == N - 1) edge = true;
                for (int d : { -1, 1 }) {
                    if (q[a] + d < 0 || q[a] + d >= N) continue;
                    const int m = k + d * step[a];
                    if (!seen[m] && s[m] == kind) { seen[m] = 1; stack.push_back(m); }
                }
            }
        }
        if (edge) continue;
        Found& f = found[kind];
        ++f.count; f.samples += size; f.largest = std::max(f.largest, size);
    }
    char line[240];
    snprintf(line, sizeof line, "pieces %s %s: floating rock %d (%.2f m^3, largest %.2f), closed air %d (%.2f m^3, largest %.2f); "
             "rock detail changes solid/air at %zu of %zu samples", p.name, what, found[1].count, found[1].samples * H * H * H,
             found[1].largest * H * H * H, found[0].count, found[0].samples * H * H * H, found[0].largest * H * H * H, differ, s.size());
    c.note(line);
}

// The near (level 0) chunk meshes within 20 m: edges used by one triangle only (a hole, if the two sides of the same
// switch differ), with both ends within 16 m; and the vertices' materials there.
void Mesh(ScenarioCtx& c, const Place& p, Vector3 at, const char* what) {
    const TerrainDeltas none;
    const TerrainDeltas& edits = c.body->edits ? *c.body->edits : none;
    const float size = NodeKey{ 0, 0, 0, 0 }.size(), reach = 20.0f;
    auto of = [&](float v) { return (int)std::floor(v / size); };
    std::map<std::array<int, 3>, int> weld;
    std::map<std::pair<int, int>, int> edges;
    std::vector<Vector3> where;
    std::map<int, int> mats;
    for (int z = of(at.z - reach); z <= of(at.z + reach); ++z)
        for (int y = of(at.y - reach); y <= of(at.y + reach); ++y)
            for (int x = of(at.x - reach); x <= of(at.x + reach); ++x) {
                ChunkMeshData m;
                m.key = { 0, x, y, z };
                BuildChunkMesh(*c.field, edits, m);
                const Vector3 o = m.key.origin();
                std::vector<int> id(m.positions.size() / 3);
                for (size_t v = 0; v < id.size(); ++v) {
                    const Vector3 q = { o.x + m.positions[3 * v], o.y + m.positions[3 * v + 1], o.z + m.positions[3 * v + 2] };
                    // welded on a 2 mm grid (body-local, relative to `at`)
                    const std::array<int, 3> k = { (int)std::lround((q.x - at.x) * 500), (int)std::lround((q.y - at.y) * 500), (int)std::lround((q.z - at.z) * 500) };
                    auto [it, fresh] = weld.try_emplace(k, (int)where.size());
                    if (fresh) { where.push_back(q); if (v < m.matIds.size() && Vector3Distance(q, at) < 16.0f) ++mats[m.matIds[v]]; }
                    id[v] = it->second;
                }
                const size_t corners = m.indices.empty() ? id.size() : m.indices.size();
                for (size_t t = 0; t + 2 < corners; t += 3)
                    for (int e = 0; e < 3; ++e) {
                        const int a = id[m.indices.empty() ? t + e : m.indices[t + e]], b = id[m.indices.empty() ? t + (e + 1) % 3 : m.indices[t + (e + 1) % 3]];
                        if (a != b) ++edges[{ std::min(a, b), std::max(a, b) }];
                    }
            }
    int open = 0;
    for (const auto& [e, n] : edges) open += n == 1 && Vector3Distance(where[e.first], at) < 16.0f && Vector3Distance(where[e.second], at) < 16.0f;
    std::string line = std::string("mesh ") + p.name + " " + what + ": " + std::to_string(edges.size()) + " edges, open within 16 m " + std::to_string(open) + "; vertex materials";
    for (const auto& [m, n] : mats) line += " " + std::to_string(m) + ":" + std::to_string(n);
    c.note(line);
}

void Dig(ScenarioCtx& c, const Place& p) {
    const Vector3 at = At(*c.field, p.x, p.y, Ground(*c.field, p.x, p.y));
    double dx, dy; Downhill(*c.field, p, dx, dy);
    const double z = Ground(*c.field, p.x, p.y);
    const Vector3 side = Vector3Normalize(Vector3Subtract(At(*c.field, p.x - dy, p.y + dx, z), at));
    const Vector3 down = Vector3Normalize(Vector3Subtract(At(*c.field, p.x + dx, p.y + dy, Ground(*c.field, p.x + dx, p.y + dy)), at));
    std::vector<TerrainEdit> e;
    for (int i = -1; i <= 1; ++i)
        for (int j = -1; j <= 1; ++j)
            e.push_back({ Vector3Add(at, Vector3Add(Vector3Scale(side, 1.6f * i), Vector3Scale(down, 1.6f * j))), 1.2f, -1.0f, true });
    ApplyTerrainEdits(*c.body, e.data(), e.size(), EditCause::Test);
}

void Spot(ScenarioCtx& c, int i) {
    const PlanetField& f = *c.field;
    const Place& p = kPlaces[i];
    int best = -1;
    for (int dy = -15; dy <= 15; ++dy)
        for (int dx = -15; dx <= 15; ++dx) {
            const Vector3 at = At(f, p.x + dx, p.y + dy, Ground(f, p.x + dx, p.y + dy));
            int n = 0;
            for (int k = 0; k < 9 * 9 * 9; ++k) {
                const Vector3 q = { at.x + 0.4f * (k % 9 - 4), at.y + 0.4f * (k / 9 % 9 - 4), at.z + 0.4f * (k / 81 - 4) };
                n += (f.preview->solid(q, f.radius, 0.0f) > 0) != (f.preview->solid(q, f.radius, 2.0f) > 0);
            }
            if (n > best) { best = n; gSpots[i] = { p.name, p.x + dx, p.y + dy }; }
        }
    char line[160];
    snprintf(line, sizeof line, "spot %s at %.0f %.0f: %d of 729 samples round it change", p.name, gSpots[i].x, gSpots[i].y, best);
    c.note(line);
}

// One step per picture: fly there, wait for the world, note what is drawn over the place, grab.
// low: a sun 15 deg over the horizon, along the contour of the face (across it as the camera sees it); else the day sun.
void Picture(ScenarioDef& s, const Place* p, float dist, float fovy, std::string tag, bool numbers, bool low = false) {
    s.step("view " + tag, 240.0, [p, dist, fovy, tag, numbers, low](ScenarioCtx& c) {
        if (!c.field->preview) { c.skip("no --baked-preview file"); return true; }
        if (c.t < 0.05) {
            if (!Camera(c, *p, dist, view)) return true;
            if (gFovy == 0) gFovy = c.world.camera.fovy;
            frames = 0;
        }
        gScenarioCamera = true;
        gProbeSun = {};
        if (low) {
            double dx, dy; Downhill(*c.field, *p, dx, dy);
            const Vector3 up = Vector3Normalize(view.target);
            const Vector3 ahead = At(*c.field, p->x - dy, p->y + dx, Ground(*c.field, p->x, p->y));
            Vector3 along = Vector3Subtract(ahead, view.target);
            along = Vector3Normalize(Vector3Subtract(along, Vector3Scale(up, Vector3DotProduct(along, up))));
            const float a = 15.0f * DEG2RAD;
            gProbeSun = c.body->dirToWorld(Vector3Add(Vector3Scale(along, cosf(a)), Vector3Scale(up, sinf(a))));
            if (frames == 179) { // how the face meets this sun, and the day's
                char out[160];
                const Vector3 fn = c.field->normal(view.target, nullptr, 1.0f, 2.0f);
                snprintf(out, sizeof out, "low sun %s: %.1f deg to the plain face", tag.c_str(), asinf(Vector3DotProduct(c.body->dirToWorld(fn), Vector3Normalize(gProbeSun))) * RAD2DEG);
                c.note(out);
            }
        }
        c.camera(view.eye, view.target, view.up);
        player.forward = c.body->dirToWorld(view.up); // (aim at the sky: no aim marker over the place)
        c.world.camera.fovy = fovy > 0 ? fovy : gFovy;
        c.waitingFor("the terrain round the view");
        if (++frames < 180 || c.t < 4.0 || !WorldIdle()) return false;
        const DrawnOver d = World_DrawnOver(*c.body, view.target, 0);
        char line[160];
        snprintf(line, sizeof line, "drawn %s: finest level over the place %d (%d nodes), fov %.0f", tag.c_str(), d.finestLevel, d.nodes, c.world.camera.fovy);
        c.note(line);
        c.grab(tag);
        if (numbers) {
            Trees(c, *p, view.target);
            Pieces(c, *p, view.target, tag.c_str());
            Mesh(c, *p, view.target, tag.c_str());
        }
        return true;
    });
}
}

SCENARIO("preview/rockpic") {
    s.tags = { "preview", "local" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day", "--no-hud" };
    s.timeout = 3000.0;
    s.needsRender = true;
    s.step("settle", 300.0, [](ScenarioCtx& c) {
        if (!c.field->preview) { c.skip("no --baked-preview file"); return true; }
        if (c.T < 2.0 || !WorldIdle()) return false;
        c.note(std::string("rock detail switch ") + (gBakedPreviewRockDetail ? "on" : "off"));
        return true;
    });
    if (std::getenv("PROBE_ONLY_QUIET")) { Picture(s, &kPlaces[0], 50.0f, 0, "quiet-50m", false); return; } // (board 18376)
    for (const Place& p : kPlaces) {
        const std::string n = p.name;
        Picture(s, &p, 8.0f, 0, n + "-near", false);
        Picture(s, &p, 50.0f, 0, n + "-50m", true);
    }
    for (int i = 0; i < 5; ++i) {
        s.step("spot " + std::to_string(i), 60.0, [i](ScenarioCtx& c) {
            if (c.field->preview) Spot(c, i);
            return true;
        });
        Picture(s, &gSpots[i], 8.0f, 0, std::string(kPlaces[i].name) + "-spot", false);
    }
    for (int i : { 0, 1, 3 }) { // quiet, mixed, bedded again under a low sun
        const std::string n = kPlaces[i].name;
        Picture(s, &gSpots[i], 8.0f, 0, n + "-spot-low", false, true);
        Picture(s, &kPlaces[i], 50.0f, 0, n + "-50m-low", false, true);
    }
    for (int i : { 0, 3 }) { // a massive and a bedded face, dug: near, 50 m, and from where the dug node is coarse
        const Place* p = &kPlaces[i];
        const std::string n = std::string(p->name) + "-dug";
        s.step("dig " + n, 60.0, [p](ScenarioCtx& c) {
            if (c.field->preview) Dig(c, *p);
            return true;
        });
        Picture(s, p, 8.0f, 0, n + "-near", false);
        Picture(s, p, 50.0f, 0, n + "-50m", true);
        Picture(s, p, 180.0f, 14, n + "-180m", false);
        Picture(s, p, 330.0f, 8, n + "-330m", false);
    }
}
