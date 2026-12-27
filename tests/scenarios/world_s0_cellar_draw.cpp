// world/s0-cellar-draw (#6427): a roofed cellar is dug in flat dry ground and water is poured into it. Pictures from inside
// (no light, a torch in hand), over the closed roof (nothing of the cellar's water may show), with water poured on the roof
// as well, and after a hole is dug through the roof (which opens the cavity: its water is then the columns' own).
#include "scenario.h"
#include "factorywater.h"
#include "hotbar.h"
#include "inventory.h"
#include "player.h"
#include "playersession.h"
#include "s0_pit_rig.h"
#include "s0surface.h"
#include "s0world.h"
#include "weather.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {

constexpr float kFloorH = -6.5f; // the cellar's floor, m over the ground
struct State {
    Vector3 dir{}, east{}, north{};
    float ground = 0; // radius of the ground over the cellar
    bool found = false, poured = false;
} D;

// x m east, y m north, h m over the ground over the cellar
Vector3 At(float x, float y, float h) {
    const Vector3 flat = Vector3Add(Vector3Scale(D.dir, D.ground), Vector3Add(Vector3Scale(D.east, x), Vector3Scale(D.north, y)));
    return Vector3Scale(Vector3Normalize(flat), D.ground + h);
}

void Carve(ScenarioCtx& c, const std::vector<Vector3>& at, float r) {
    std::vector<TerrainEdit> e;
    for (Vector3 p : at) { TerrainEdit t{}; t.center = p; t.radius = r; t.carve = true; e.push_back(t); }
    ApplyTerrainEdits(*c.body, e.data(), e.size(), EditCause::Test);
}

float CellarDepth(ScenarioCtx& c) { // at the room's middle
    s0spot::Sample s;
    if (!s0world::Query(*c.body, At(0.0f, 0.0f, kFloorH + 1.0f), s) || !(s.surfM == s.surfM)) return 0.0f;
    return s.surfM - s.bedM;
}

void Torch(bool on) {
    PlayerSession& ses = LocalSession();
    ses.inventory.clear();
    ses.inventory.grid()[Inventory::kGrid] = InvSlot{ on ? "torch" : "", on ? 100 : 0, 0.0f };
    Hotbar_Press(0, false);
}

// TEMP: the published columns round the room, m over the box floor
void Dump(ScenarioCtx& c, const char* when) {
    const s0world::View v = s0world::Active()->view();
    const Vector3 d = D.dir;
    const float up = Vector3DotProduct(d, v.anchor.up);
    const int ci = (int)std::floor(Vector3DotProduct(d, v.anchor.east) / up * v.anchor.radius + 0.5f * v.regionNx) - v.originX;
    const int cj = (int)std::floor(Vector3DotProduct(d, v.anchor.north) / up * v.anchor.radius + 0.5f * v.regionNy) - v.originY;
    for (int j = cj - 5; j <= cj + 5; ++j) {
        std::string line = TextFormat("DUMP %s j%+d:", when, j - cj);
        for (int i = ci - 5; i <= ci + 5; ++i) {
            const s0snap::Column& col = v.now->at(i, j);
            line += TextFormat(" %c[%.1f/%.2f", col.box >= 0 ? 'b' : '-', col.bedM, col.depthM);
            for (const s0snap::CellarColumn& u : v.now->cellar)
                if (u.i == i && u.j == j) line += TextFormat("|%.1f/%.2f", u.bedM, u.depthM);
            line += "]";
        }
        printf("%s\n", line.c_str());
    }
    s0snap::Snapshot filled;
    s0surface::FillWindow(v, filled);
    const std::vector<uint8_t> covered = s0surface::Covered(v.loaded, filled.nx, filled.ny);
    const s0surface::Mesh m = s0surface::Build(filled, *v.groundUm, &covered);
    int shown = 0, tall = 0;
    for (const auto& t : m.tiles)
        for (int k = t.first; k + 2 < t.first + t.top + t.walls * 6; k += 3) {
            const s0surface::Vertex* a = &m.verts[k];
            const float lo = std::min({ a[0].z, a[1].z, a[2].z }), hi = std::max({ a[0].z, a[1].z, a[2].z });
            if (hi - lo < 0.5f || std::fabs(a[0].x - (ci + 0.5f)) > 6 || std::fabs(a[0].y - (cj + 0.5f)) > 6) continue;
            ++tall;
            if (shown++ < 24)
                printf("TALL %s %s (%+.1f,%+.1f,%.2f d%.2f) (%+.1f,%+.1f,%.2f d%.2f) (%+.1f,%+.1f,%.2f d%.2f)\n", when,
                       k >= t.first + t.top ? "wall" : "top", a[0].x - ci, a[0].y - cj, a[0].z, a[0].depth, a[1].x - ci, a[1].y - cj, a[1].z,
                       a[1].depth, a[2].x - ci, a[2].y - cj, a[2].z, a[2].depth);
        }
    printf("TALL %s count %d\n", when, tall);
    for (int j = cj - 3; j <= cj + 3; ++j) {
        std::string line = TextFormat("GROUND %s j%+d:", when, j - cj);
        for (int i = ci - 4; i <= ci + 4; ++i) line += TextFormat(" %.1f", (float)(*v.groundUm)[(size_t)j * v.now->nx + i] * 1e-6f);
        printf("%s\n", line.c_str());
    }
}

// One picture from eye to target once the world is idle, `torch` in hand or not.
void Picture(ScenarioDef& s, const char* name, Vector3 eye, Vector3 target, bool torch) { // eye, target: x, y, h
    s.step(name, 120.0, [name, eye, target, torch](ScenarioCtx& c) {
        if (!D.found) return true;
        gScenarioCamera = true;
        Weather_Force((int)WeatherKind::Clear);
        c.camera(At(eye.x, eye.y, eye.z), At(target.x, target.y, target.z), D.dir);
        if (c.frame % 30 == 0) Torch(torch);
        c.waitingFor("an idle world for the picture");
        if (c.t < 4.0 || !WorldIdle()) return false;
        // what the water is, at the room's middle and at the eye, in m over the ground
        for (const Vector3 p : { At(0.0f, 0.0f, kFloorH + 1.0f), At(eye.x, eye.y, eye.z) }) {
            s0spot::Sample w;
            const bool q = s0world::Query(*c.body, p, w);
            const float h = Vector3Length(p) - D.ground;
            c.note(TextFormat("%s: at %.1f m: answered %d, floor %.2f, water top %.2f, under water %d", name, h, (int)q,
                              q ? h - w.heightM + w.bedM : 0.0f, q && w.surfM == w.surfM ? h - w.heightM + w.surfM : -99.0f,
                              (int)(q && w.underwater)));
        }
        c.shot(name, 100.0);
        Dump(c, name);
        return true;
    });
}

} // namespace

SCENARIO("world/s0-cellar-draw") {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.timeout = 1200.0;
    s.needsRender = true;
    s.step("stand on flat dry ground", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        D = State{};
        D.found = s0rig::FlatDry(c, D.dir);
        if (!c.check("flat dry ground", D.found)) return true;
        const s0terrain::Frame f = s0terrain::FrameAt(D.dir);
        D.east = f.east;
        D.north = f.north;
        D.ground = c.field->radius + c.field->elevation(D.dir);
        s0rig::Stand(c, D.dir);
        return true;
    });
    s.step("the window", 300.0, [](ScenarioCtx& c) {
        return !D.found || (s0rig::WindowOver(*c.body, At(0, 0, 1.0f)) && c.t > 5.0 && WorldIdle());
    });
    s.step("dig a cellar 3 m under the ground", 60.0, [](ScenarioCtx& c) {
        if (!D.found) return true;
        std::vector<Vector3> at;
        for (float x = -2.0f; x <= 2.0f; x += 1.0f)
            for (float y = -2.0f; y <= 2.0f; y += 1.0f) at.push_back(At(x, y, kFloorH + 1.6f));
        Carve(c, at, 1.6f);
        return true;
    });
    s.step("pour into it", 120.0, [](ScenarioCtx& c) {
        if (!D.found) return true;
        c.waitingFor("the dig, then the water");
        if (c.t < 5.0 || !WorldIdle()) return false;
        if (!D.poured) {
            const int64_t um = factorywater::Pour(*c.body, At(0, 0, kFloorH + 1.0f), 25 * 1000000, 77);
            D.poured = um > 0;
            if (!D.poured && c.frame % 300 == 0) {
                s0spot::Sample sm;
                const bool q = s0world::Query(*c.body, At(0, 0, kFloorH + 1.0f), sm);
                c.note(TextFormat("pour refused: %lld; query %d, bed %.2f under the point, no window %d", (long long)um, (int)q,
                                  q ? sm.heightM - sm.bedM : 0.0f, (int)s0world::NoWindow(*c.body, At(0, 0, kFloorH + 1.0f))));
            }
            if (D.poured) c.note(TextFormat("poured %.2f m3 into the cellar", (double)um * 1e-6));
            return false;
        }
        if (c.t < 20.0 || !(CellarDepth(c) > 0.2f)) return false;
        c.check("the cellar holds water", true, TextFormat("%.2f m deep in the middle", CellarDepth(c)));
        return true;
    });
    const Vector3 corner{ -1.6f, -1.6f, -4.4f }, down{ 1.0f, 1.0f, -6.3f };
    Picture(s, "1_inside_no_light", corner, down, false);
    Picture(s, "2_inside_torch", corner, down, true);
    Picture(s, "3_inside_torch_wall", { 1.2f, 0.0f, -4.6f }, { -3.0f, 0.0f, -6.2f }, true);
    Picture(s, "4_inside_torch_ceiling", { -1.0f, -1.0f, -5.0f }, { 0.5f, 0.5f, -3.4f }, true);
    Picture(s, "5_over_closed_roof", { -5.0f, -5.0f, 6.0f }, { 0.0f, 0.0f, -1.0f }, false);
    s.step("pour on the roof", 120.0, [](ScenarioCtx& c) {
        if (!D.found) return true;
        if (c.t < 0.5 && factorywater::Pour(*c.body, At(0, 0, 0.3f), 2 * 1000000, 77) <= 0) c.note("the roof took no water");
        return c.t > 8.0;
    });
    Picture(s, "6_over_roof_water", { -5.0f, -5.0f, 6.0f }, { 0.0f, 0.0f, -1.0f }, false);
    Picture(s, "7_inside_under_roof_water", corner, down, true);
    s.step("surface off", 5.0, [](ScenarioCtx&) { s0surface::gNoWindowTilesForTest = true; return true; });
    Picture(s, "12_same_without_the_surface", corner, down, true);
    s.step("surface on", 5.0, [](ScenarioCtx&) { s0surface::gNoWindowTilesForTest = false; return true; });
    Picture(s, "13_same_again", corner, down, true);
    s.step("dig a hole through the roof", 120.0, [](ScenarioCtx& c) {
        if (!D.found) return true;
        if (c.t < 0.1) {
            std::vector<Vector3> at;
            for (float h = 0.5f; h >= -4.5f; h -= 0.6f) at.push_back(At(1.0f, 1.0f, h));
            Carve(c, at, 1.2f);
        }
        c.waitingFor("the dig");
        return c.t > 10.0 && WorldIdle();
    });
    Picture(s, "8_hole_from_above", { 2.6f, 2.6f, 2.6f }, { 0.6f, 0.6f, -5.0f }, false);
    Picture(s, "9_hole_from_above_torch", { 1.6f, 1.6f, -0.5f }, { 0.4f, 0.4f, -6.0f }, true);
    Picture(s, "10_inside_by_the_hole", corner, down, false);
    Picture(s, "11_inside_by_the_hole_torch", corner, down, true);
    s.step("done", 10.0, [](ScenarioCtx&) { gScenarioCamera = false; return true; });
}
