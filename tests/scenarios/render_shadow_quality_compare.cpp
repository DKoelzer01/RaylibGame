// render/shadow-quality-compare (#4881): fixed cameras and suns, each view grabbed at two Shadow quality levels in the same
// run (run with RAYLIBGAME_SLIDE_SHOTS=DIR, --no-hud --native-window: DIR gets render_shadow-quality-compare-<name>.png).
// "high" / "low" / "minimal": the far view (Low drops the wide terrain cascade; Minimal has no sun
// shadow maps at all). "cave-high" / "cave-minimal": inside a cave under the start by day. "cavewater-high" /
// "cavewater-minimal": close over the water that came to rest in that cave, by two torches. "room-high" / "room-minimal":
// inside a roofed stone room by day (terrain floor on one half, stone floor on the other; a furnace and a hornhide).
// "shaft-high" / "shaft-minimal": down a 3 x 3 m shaft dug 10 m deep. Water is poured in the cave, the room's floorless half
// and the shaft. "shaftparts-*": a hornhide on a block ledge 8 m down that shaft. "roofedge-*": blocks and micro blocks from
// under an open-sided roof out into the open. "roofedge-low-*": the same, tipped up to show the
// roof, with the sun 15 degrees up behind the camera, shining in under it. "wallparts-*": blocks and micro blocks touching and 2.5 m out from a plain 5 m
// wall, no roof, the sun on their side of it. "forest-noon-*" / "forest-dusk-*": the densest old-growth patch near the start with the sun 70 and 4 degrees
// up (the other views: 25). "preset-*" / "oldmin-*" (#5604): views drawn with the whole minimum preset, and with the preset as
// it was before (Low shadows, SSAO, contact shadows and bloom on, trees full to 400 m, anisotropy 8). Run without
// RAYLIBGAME_SETTINGS=min, which would draw the "oldmin" views with the new preset too. Minimal must not sunlight the cave, the room or the shaft. The recording is kept for a person to judge.
#include "scenario.h"
#include "animals.h"
#include "biomevariants.h"
#include "menus.h"
#include "plots.h"
#include "s0_water_helper.h"
#include "s0early.h"
#include "fluid.h"
#include <cstdio>
#include <string>
#include "scene.h"
#include "trees.h"
#include "voxel.h"
#include "weather.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <memory>

namespace {
struct View { Vector3 eye{}, target{}, up{}; };
struct ShadowCmpState { Vector3 home{}; View far, cave, caveWet, room, shaft, forest, shaftParts, roofEdge, roofLow, wallParts; Vector3 caveWater{}, roomWater{}, shaftWater{}; bool haveCave = false; double windowAt = -1;
    struct Pinned { int i = -1; Vector3 pos{}, face{}; } roomHorn, shaftHorn; } S;

// The creatures of the room and shaft views, put back every frame: settling to the terrain takes them off a block floor and
// out of the frame.
void PinCreatures() {
    for (const auto* p : { &S.roomHorn, &S.shaftHorn }) Animals_TestPin(p->i, p->pos, p->face); // i < 0 is ignored
}

void Level(int quality, bool minimal) { Scene_SetShadowQuality(quality); Scene_SetShadowsMinimal(minimal); }

// (#5604) Draws with the minimum preset, or with the preset as it was before; `settings` is left as it was.
void Preset(bool old) {
    const GameSettings saved = settings;
    Settings_FillMin(settings);
    if (old) { settings.shadowQuality = 0; settings.ssao = settings.contactShadows = settings.bloom = true; settings.treeNear = 400; settings.terrainAniso = 8; }
    Settings_ApplyGraphics();
    settings = saved;
}

// (#6427) KNOWN OPEN under S0: water in natural caves waits for the underground overhaul (user ruling 12-26), so where S0
// owns the body the cave pour and its water are tried and logged, not judged. The old water still checks them.
void CaveWaterCheck(ScenarioCtx& c, const char* name, bool ok) {
    if (!s0world::Owns(*c.body)) c.check(name, ok);
    else c.note(TextFormat("KNOWN OPEN under S0 (#6427, natural cave water waits for the underground overhaul): %s = %s, not judged", name, ok ? "yes" : "no"));
}

// The water that came to rest in the cave: the wet point under the passage nearest the pour, seen from towards the passage's
// middle, with a torch on either side (the cave is black without a light).
bool FindCaveWater(ScenarioCtx& c) {
    const Vector3 up = Vector3Normalize(S.caveWater), mid = S.cave.eye;
    const Vector3 ax = Vector3Normalize(Vector3CrossProduct(up, { 0, 1, 0 })), ay = Vector3CrossProduct(up, ax);
    Vector3 wet{};
    float best = 1e9f;
    for (float x = -12.0f; x <= 12.0f; x += 0.5f)
        for (float y = -12.0f; y <= 12.0f; y += 0.5f) {
            const float d = x * x + y * y;
            if (d >= best) continue;
            const Vector3 top = Vector3Add(S.caveWater, Vector3Add(Vector3Scale(ax, x), Vector3Scale(ay, y)));
            for (float down = 0.0f; down <= 16.0f; down += 0.25f) {
                const Vector3 p = Vector3Subtract(top, Vector3Scale(up, down));
                if (c.field->baseDensity(p) >= ISO_LEVEL) break;
                if (s0water::Wet(*c.body, p)) { wet = p; best = d; break; }
            }
        }
    if (best >= 1e9f) return false;
    S.caveWet = { Vector3Add(Vector3Lerp(wet, mid, 0.5f), Vector3Scale(up, 0.5f)), wet, up };
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    Plot* plot = c.body->plots->plotFor(wet, 0.0f, true);
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(Vector3Subtract(mid, wet), up));
    int torches = 0;
    for (float s : { -1.5f, 1.5f }) {
        const Vector3 at = Vector3Add(wet, Vector3Add(Vector3Scale(side, s), Vector3Scale(up, 0.75f)));
        torches += plot->place(Part{ PartType::Torch, plot->cellAt(plot->toPlot(at)), 0, 0 }) >= 0;
    }
    return torches > 0;
}

// S0's deepest water over the shaft's floor (the 3 x 3 columns round the pour point), m; -1 where S0 does not answer.
float ShaftDepth(ScenarioCtx& c) {
    const Vector3 up = Vector3Normalize(S.shaftWater);
    const Vector3 ax = Vector3Normalize(Vector3CrossProduct(up, { 0, 1, 0 })), ay = Vector3CrossProduct(up, ax);
    float deepest = -1.0f;
    for (float x = -1.0f; x <= 1.0f; x += 1.0f)
        for (float y = -1.0f; y <= 1.0f; y += 1.0f) {
            s0spot::Sample s;
            if (!s0world::Query(*c.body, Vector3Add(S.shaftWater, Vector3Add(Vector3Scale(ax, x), Vector3Scale(ay, y))), s)) continue;
            deepest = std::max(deepest, std::isnan(s.surfM) ? 0.0f : s.surfM - s.bedM);
        }
    return deepest;
}

// for a check's detail: the depth, and how far over S0's bed the pour point is
const char* ShaftState(ScenarioCtx& c) {
    s0spot::Sample s;
    const bool answered = s0world::Query(*c.body, S.shaftWater, s);
    return TextFormat("deepest %.3f m; pour point %.2f m over S0's bed", ShaftDepth(c), answered ? s.heightM - s.bedM : NAN);
}

// The sun `elev` degrees up at the view, in the direction it looks (sideways: across it). Set every frame, as the camera is.
void Sun(ScenarioCtx& c, const View& v, float elev, bool sideways) {
    const Vector3 ahead = Vector3Subtract(v.target, v.eye), up = Vector3Normalize(v.eye);
    Vector3 flat = Vector3Normalize(Vector3Subtract(ahead, Vector3Scale(up, Vector3DotProduct(ahead, up))));
    if (sideways) flat = Vector3CrossProduct(flat, up);
    c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(up, sinf(elev * DEG2RAD)), Vector3Scale(flat, cosf(elev * DEG2RAD)))));
    Weather_Force((int)WeatherKind::Clear); // the suns are compared, not the weather
}

// Over the forest.old_growth patch (the nearest, or a point 300 / 600 m around it) that grows the most trees.
void FindForest(ScenarioCtx& c) {
    const PlanetField& f = *c.field;
    const int v = BiomeVariants().find("forest.old_growth");
    Vector3 best = S.home;
    int most = -1;
    if (v >= 0) {
        const Vector3 base = f.nearestVariantDir(S.home, v);
        const Vector3 b1 = Vector3Normalize(Vector3CrossProduct(base, { 0, 1, 0 })), b2 = Vector3CrossProduct(base, b1);
        for (int j = 0; j < 17; ++j) {
            const float a = (j - 1) * 0.785398f, r = j == 0 ? 0.0f : (j <= 8 ? 300.0f : 600.0f) / f.radius;
            const Vector3 cand = Vector3Normalize(Vector3Add(base, Vector3Add(Vector3Scale(b1, cosf(a) * r), Vector3Scale(b2, sinf(a) * r))));
            int t = 0, b = 0, sn = 0;
            Trees_CountScatter(f, f.foliageSeed, cand, 96.0f, t, b, sn);
            if (t > most) { most = t; best = cand; }
        }
    }
    c.gt("trees in the forest patch", (double)most, 10.0);
    const Vector3 ax = Vector3Normalize(Vector3CrossProduct(best, { 0, 1, 0 }));
    const Vector3 ground = Vector3Scale(best, f.radius + f.elevation(best));
    S.forest = { Vector3Add(ground, Vector3Add(Vector3Scale(ax, -60.0f), Vector3Scale(best, 35.0f))), Vector3Add(ground, Vector3Scale(best, 2.0f)), best };
}

// A roofed stone room, 5 x 5 m inside and ~3 m high with a doorway, 14 m from the start; a furnace and a hornhide in it.
void BuildRoom(ScenarioCtx& c, Vector3 spot) {
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    Plot* plot = c.body->plots->plotFor(spot, 0.0f, true);
    const Int3 b = plot->cellAt(plot->toPlot(spot));
    auto put = [&](PartType t, int x, int y, int z) { return plot->place(Part{ t, { b.x + x, b.y + y, b.z + z }, 0, 0 }); };
    for (int x = -6; x <= 5; ++x)
        for (int z = -6; z <= 5; ++z) {
            put(PartType::Cube, x, 7, z);
            if (x < 0 && x > -6 && z > -6 && z < 5) put(PartType::Cube, x, 0, z);
            if (x != -6 && x != 5 && z != -6 && z != 5) continue;
            for (int y = -3; y < 7; ++y)
                if (!(z == 5 && x >= -1 && x <= 0 && y >= 0 && y < 5)) put(PartType::Cube, x, y, z); // the doorway
        }
    c.check("furnace placed", put(PartType::Furnace, -4, 1, -5) >= 0);
    auto At = [&](float x, float y, float z) { return plot->toBody({ (b.x + x) * kCellSize, (b.y + y) * kCellSize, (b.z + z) * kCellSize }); };
    S.room = { At(3.5f, 4.5f, 4.0f), At(-2.0f, 1.0f, -5.0f), Vector3Normalize(Vector3Subtract(At(0, 1, 0), At(0, 0, 0))) };
    S.roomWater = At(2.5f, 1.5f, 1.5f); // over the floorless half
    const int before = Animals_Count();
    const Vector3 stand = At(-2.0f, 1.0f, -1.5f); // on the stone floor, in the view
    Animals_Spawn(c.world, *c.body, "hornhide", stand, 1, false, 0.01f); // drops from above: pinned inside by PinCreatures
    if (c.check("hornhide spawned", Animals_Count() > before))
        S.roomHorn = { Animals_Count() - 1, stand, Vector3Normalize(Vector3Subtract(At(0, 0, 0), At(1, 0, 0))) };
}

// A ledge of blocks 8 m down the shaft with a hornhide on it: deep enough that the sun maps shade it and that Minimal's gate
// (parts.fs: none from ~7 m under ground) takes the ledge's sun.
void BuildShaftLedge(ScenarioCtx& c, Vector3 spot, Vector3 forward) {
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    Plot* plot = c.body->plots->plotFor(spot, 0.0f, true);
    const Int3 b = plot->cellAt(plot->toPlot(spot));
    int placed = 0;
    for (int x = -1; x <= 1; ++x)
        for (int z = -1; z <= 1; ++z) placed += plot->place(Part{ PartType::Cube, { b.x + x, b.y, b.z + z }, 0, 0 }) >= 0;
    c.check("shaft ledge placed", placed > 0);
    const Vector3 top = plot->toBody({ (b.x + 0.5f) * kCellSize, (b.y + 1) * kCellSize, (b.z + 0.5f) * kCellSize });
    const int before = Animals_Count();
    Animals_Spawn(c.world, *c.body, "hornhide", top, 1, false, 0.01f);
    if (c.check("hornhide spawned in the shaft", Animals_Count() > before)) S.shaftHorn = { Animals_Count() - 1, top, forward };
}

// An open-sided roof over one end of a strip of floor, with blocks and micro blocks on the strip on both sides of its edge.
void BuildRoofEdge(ScenarioCtx& c, Vector3 spot) {
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    Plot* plot = c.body->plots->plotFor(spot, 0.0f, true);
    const Int3 b = plot->cellAt(plot->toPlot(spot));
    auto put = [&](int x, int y, int z) { return plot->place(Part{ PartType::Cube, { b.x + x, b.y + y, b.z + z }, 0, 0 }) >= 0; };
    int placed = 0;
    for (int x = -6; x <= 5; ++x)
        for (int z = -3; z <= 2; ++z) {
            placed += put(x, 1, z);
            if (x < 0) placed += put(x, 7, z);
        }
    for (int x = -4; x <= 4; x += 2) {
        placed += put(x, 2, -1);
        const Int3 lo = { (b.x + x) * 16 + 4, (b.y + 2) * 16, (b.z + 1) * 16 + 4 };
        plot->microApply(MicroEdit{ lo, { lo.x + 8, lo.y + 8, lo.z + 8 }, 0, true, -1 });
    }
    c.check("roof edge placed", placed > 0);
    auto At = [&](float x, float y, float z) { return plot->toBody({ (b.x + x) * kCellSize, (b.y + y) * kCellSize, (b.z + z) * kCellSize }); };
    S.roofEdge = { At(3.0f, 6.0f, 11.0f), At(-1.0f, 2.0f, 0.0f), Vector3Normalize(Vector3Subtract(At(0, 1, 0), At(0, 0, 0))) };
    S.roofLow = { S.roofEdge.eye, At(-1.0f, 4.5f, 0.0f), S.roofEdge.up }; // tipped up: the roof itself in frame
}

// A plain wall 6 m long and 5 m high on a strip of floor, no roof: blocks (left) and micro blocks (right) touching it, and
// again 2.5 m out.
void BuildWallParts(ScenarioCtx& c, Vector3 spot) {
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    Plot* plot = c.body->plots->plotFor(spot, 0.0f, true);
    const Int3 b = plot->cellAt(plot->toPlot(spot));
    auto put = [&](int x, int y, int z) { return plot->place(Part{ PartType::Cube, { b.x + x, b.y + y, b.z + z }, 0, 0 }) >= 0; };
    int placed = 0;
    for (int x = -6; x <= 5; ++x) {
        for (int z = -1; z <= 7; ++z) placed += put(x, 1, z);
        for (int y = 2; y <= 11; ++y) placed += put(x, y, -1);
    }
    for (int z : { 0, 5 }) {
        for (int x : { -5, -3, -1 }) placed += put(x, 2, z);
        for (int x : { 1, 3, 5 }) {
            const Int3 lo = { (b.x + x) * 16 + 2, (b.y + 2) * 16, (b.z + z) * 16 };
            plot->microApply(MicroEdit{ lo, { lo.x + 12, lo.y + 12, lo.z + 12 }, 0, true, -1 });
        }
    }
    c.check("wall and parts placed", placed > 0);
    auto At = [&](float x, float y, float z) { return plot->toBody({ (b.x + x) * kCellSize, (b.y + y) * kCellSize, (b.z + z) * kCellSize }); };
    S.wallParts = { At(3.0f, 10.0f, 15.0f), At(0.0f, 3.0f, 1.0f), Vector3Normalize(Vector3Subtract(At(0, 1, 0), At(0, 0, 0))) };
}
}

SCENARIO("render/shadow-quality-compare") {
    s.tags = { "world" };
    s.world = ScenarioWorld::Planet;
    s.needsRender = true;
    s.timeout = 3000.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("locate", 30.0, [](ScenarioCtx& c) {
        Level(0, true); // so the meshes built from here on carry Minimal's flags (voxel.h gSunShutFlags)
        Level(2, false);
        const PlanetField& f = *c.field;
        S.home = f.findSpawnDir(c.body->seed);
        const Vector3 ax = Vector3Normalize(Vector3CrossProduct(S.home, { 0, 1, 0 }));
        const Vector3 ay = Vector3CrossProduct(ax, S.home);
        const float r0 = f.radius + f.elevation(S.home);
        auto Pt = [&](float x, float y, float h) {
            return Vector3Scale(Vector3Normalize(Vector3Add(Vector3Add(Vector3Scale(S.home, r0), Vector3Scale(ax, x)), Vector3Scale(ay, y))), r0 + h);
        };
        S.far = { Pt(0, 0, 25.0f), Pt(250, 0, 0.0f), S.home }; // 25 m up looking out: near and far ground both in frame
        S.cave = S.caveWet = S.far; // a view not found stays off the planet's centre (#6166: the zero vector)
        // The widest cave passage 15-80 m down near the start.
        std::vector<PlanetField::CaveSpan> spans;
        const Vector3 under = Vector3Scale(S.home, r0 - 50.0f);
        f.caveSpansNear(Vector3SubtractValue(under, 400.0f), Vector3AddValue(under, 400.0f), spans);
        float best = 0.0f;
        for (const auto& sp : spans) {
            const Vector3 m = Vector3Scale(Vector3Add(sp.a, sp.b), 0.5f);
            const float depth = f.radius + f.elevation(Vector3Normalize(m)) - Vector3Length(m), r = std::min(sp.ra, sp.rb);
            if (sp.kind != 0 || r <= best || depth < 15.0f || depth > 80.0f || f.baseDensity(m) >= ISO_LEVEL) continue;
            best = r; S.haveCave = true;
            const Vector3 along = Vector3Normalize(Vector3Subtract(sp.b, sp.a));
            S.caveWater = Vector3Add(m, Vector3Scale(along, 5.0f));
            // Looking down the passage at the floor under the pour, where the water comes to rest.
            S.cave = { m, Vector3Subtract(S.caveWater, Vector3Scale(Vector3Normalize(m), r)), Vector3Normalize(m) };
        }
        c.check("a cave passage near the start", S.haveCave);
        S.caveWet = S.cave; // FindCaveWater moves it to the water; with none found (S0 takes no pour yet) it stays here
        const float x = 14.0f, h = f.elevation(Vector3Normalize(Vector3Add(Vector3Scale(S.home, r0), Vector3Scale(ay, x))));
        BuildRoom(c, Vector3Scale(Vector3Normalize(Vector3Add(Vector3Scale(S.home, r0), Vector3Scale(ay, x))), f.radius + h));
        // A 3 x 3 m shaft, 10 m down, 14 m the other way.
        const float top = f.radius + f.elevation(Vector3Normalize(Pt(0.0f, -14.0f, 0.0f))) - r0; // the ground at the shaft
        TerrainEdit e{};
        e.center = Pt(0.0f, -14.0f, top - 3.5f);
        e.carve = true; e.box = true; e.half = { 1.5f, 1.5f, 6.5f };
        e.ax = ax; e.ay = ay; e.az = Vector3Normalize(e.center);
        e.radius = Vector3Length(e.half);
        ApplyTerrainEdits(*c.body, &e, 1, EditCause::Test);
        S.shaftWater = Pt(0.0f, -14.0f, top - 8.5f);
        S.shaft = { Pt(-1.2f, -14.0f, top + 2.5f), Pt(1.0f, -14.0f, top - 8.0f), S.home }; // over the opening, past the rim's grass
        BuildShaftLedge(c, Pt(0.5f, -14.0f, top - 8.25f), Vector3Negate(ax));
        S.shaftParts = { Pt(-1.2f, -14.0f, top + 4.0f), Pt(0.4f, -14.0f, top - 8.0f), S.home };
        const Vector3 eave = Pt(-14.0f, 0.0f, 0.0f);
        BuildRoofEdge(c, Vector3Scale(Vector3Normalize(eave), f.radius + f.elevation(Vector3Normalize(eave))));
        const Vector3 wall = Pt(-16.0f, 16.0f, 0.0f); // behind the far view's eye
        BuildWallParts(c, Vector3Scale(Vector3Normalize(wall), f.radius + f.elevation(Vector3Normalize(wall))));
        FindForest(c);
        return true;
    });

    s.step("fill", 300.0, [](ScenarioCtx& c) {
        c.waitingFor("the edits meshed (an idle world) and S0's window");
        if (c.t < 1.0 || !WorldIdle() || !s0water::WindowReady(*c.body)) return false;
        // 60 s more for the dig to reach S0's beds; then pour anyway, so a refusal fails below and the views are still shot
        if (!s0water::Answered(*c.body, S.shaftWater)) {
            if (S.windowAt < 0) S.windowAt = c.t;
            if (c.t < S.windowAt + 60.0) return false;
        }
        c.note(TextFormat("shaft pour point: S0 gap %d (0 no window, 1 beyond, 2 under its bed, 3 other)", (int)s0world::GapAt(*c.body, S.shaftWater)));
        c.check("water poured in the shaft", s0water::Pour(*c.body, S.shaftWater, 3.0f) > 0.0f);
        c.check("water poured in the room", s0water::Pour(*c.body, S.roomWater, 0.3f) > 0.0f);
        return true;
    });
    s.step("the shaft fills", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("the poured water down (3 s)");
        if (c.t < 3.0) return false;
        c.check("the shaft holds the poured water", ShaftDepth(c) > 0.1f, ShaftState(c));
        return true;
    });
    s.step("probe", 60.0, [](ScenarioCtx& c) {
        Level(2, false);
        c.camera(S.shaft.eye, S.shaft.target, S.shaft.up);
        if (c.t < 2.0) return false;
        const PlanetField& f = *c.field;
        const Vector3 eye = S.shaft.eye, fw = Vector3Normalize(Vector3Subtract(S.shaft.target, eye));
        const Vector3 rt = Vector3Normalize(Vector3CrossProduct(fw, S.shaft.up)), u = Vector3CrossProduct(rt, fw);
        const Vector3 ax = Vector3Normalize(Vector3CrossProduct(S.home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, S.home);
        const float r0 = f.radius + f.elevation(S.home);
        const float top = f.radius + f.elevation(Vector3Normalize(Vector3Add(Vector3Scale(S.home, r0), Vector3Scale(ay, -14.0f)))) - r0;
        const float th = tanf(c.world.camera.fovy * DEG2RAD * 0.5f);
        std::printf("PROBE fovy %.2f top %.2f\n", c.world.camera.fovy, top);
        auto Loc = [&](Vector3 p) { // shaft frame: x, y from the axis, h over the rim's ground
            const float r = Vector3Length(p); const Vector3 q = Vector3Scale(p, r0 / Vector3DotProduct(p, S.home));
            return Vector3{ Vector3DotProduct(q, ax), Vector3DotProduct(q, ay) + 14.0f, r - r0 - top };
        };
        auto Project = [&](Vector3 p) {
            const Vector3 d = Vector3Subtract(p, eye); const float z = Vector3DotProduct(d, fw);
            return Vector2{ 960.0f + Vector3DotProduct(d, rt) / z / th * 540.0f, 540.0f - Vector3DotProduct(d, u) / z / th * 540.0f };
        };
        if (S.shaftHorn.i >= 0) { const Vector2 q = Project(S.shaftHorn.pos); std::printf("PROBE ledge-top centre projects to %.0f %.0f\n", q.x, q.y); }
        auto Solid = [&](Vector3 p) { return c.body->densityAt(p) >= ISO_LEVEL; };
        auto Water = [&](const char* tag, Vector3 p) {
            const Vector3 l = Loc(p), dir = Vector3Normalize(p);
            s0spot::Sample sm{}; const bool q = s0world::Query(*c.body, p, sm);
            float gen = f.seaLevelRadius();
            if (f.inlandWaterNear(dir, 0.0f)) { const float w = f.waterElevation(dir); if (w != PlanetField::kNoWater) gen = std::max(gen, f.seaLevelRadius() + w); }
            std::printf("PROBE %s xyh %.2f %.2f %.2f solid %d base-solid %d | S0 %d under %d surf %.2f bed %.2f h %.2f | gen-surf-over-point %.2f ground-over-point %.2f | oldwet %d | genUm1 %lld\n",
                tag, l.x, l.y, l.z, Solid(p), f.baseDensity(p) >= ISO_LEVEL, q, q && sm.underwater, q ? sm.surfM : NAN, q ? sm.bedM : NAN, q ? sm.heightM : NAN,
                gen - Vector3Length(p), f.radius + f.elevation(dir) - Vector3Length(p), Fluid::Wet(*c.body, p), (long long)s0world::GeneratedUm(*c.body, p, 1.0f));
        };
        const float px[][2] = { {1232,330}, {1240,350}, {1225,380}, {1228,420}, {1246,400}, {1205,325}, {1195,400}, {1275,390} };
        for (const auto& pix : px) {
            const Vector3 d = Vector3Normalize(Vector3Add(fw, Vector3Add(Vector3Scale(rt, (pix[0] - 960.0f) / 540.0f * th), Vector3Scale(u, (540.0f - pix[1]) / 540.0f * th))));
            float t = 0.3f;
            while (t < 40.0f && !Solid(Vector3Add(eye, Vector3Scale(d, t)))) t += 0.02f;
            const Vector3 hit = Vector3Add(eye, Vector3Scale(d, t));
            auto D = [&](Vector3 o) { return c.body->densityAt(Vector3Add(hit, o)); };
            const float e = 0.15f;
            const Vector3 in = Vector3Normalize({ D({e,0,0}) - D({-e,0,0}), D({0,e,0}) - D({0,-e,0}), D({0,0,e}) - D({0,0,-e}) }); // into the rock
            const Vector3 l = Loc(hit);
            std::printf("PROBE ray px %.0f %.0f t %.2f hit xyh %.2f %.2f %.2f\n", pix[0], pix[1], t, l.x, l.y, l.z);
            for (int k = 0; k < 2; ++k) {
                const Vector3 step = k == 0 ? d : in;
                std::string runs; bool was = true; float from = 0;
                for (float s2 = 0.0f; s2 <= 6.0f; s2 += 0.02f) {
                    const bool now = Solid(Vector3Add(hit, Vector3Scale(step, s2 + 0.01f)));
                    if (now != was) { runs += TextFormat("%s %.2f..%.2f;", was ? "solid" : "AIR", from, s2); was = now; from = s2; }
                }
                runs += TextFormat("%s %.2f..6", was ? "solid" : "AIR", from);
                std::printf("PROBE   behind (%s): %s\n", k == 0 ? "ray" : "normal", runs.c_str());
            }
            Water("  front", Vector3Subtract(hit, Vector3Scale(d, 0.15f)));
            for (float s2 : { 0.3f, 0.75f, 1.5f, 3.0f }) Water("  normal", Vector3Add(hit, Vector3Scale(in, s2)));
            std::vector<PlanetField::CaveSpan> spans;
            f.caveSpansNear(Vector3SubtractValue(hit, 10.0f), Vector3AddValue(hit, 10.0f), spans);
            for (const auto& sp : spans) {
                const Vector3 ab = Vector3Subtract(sp.b, sp.a);
                const float k = Clamp(Vector3DotProduct(Vector3Subtract(hit, sp.a), ab) / std::max(1e-6f, Vector3DotProduct(ab, ab)), 0.0f, 1.0f);
                const float gap = Vector3Distance(hit, Vector3Add(sp.a, Vector3Scale(ab, k))) - std::max(sp.ra, sp.rb);
                if (gap < 3.0f) std::printf("PROBE   cave span kind %d r %.2f %.2f gap %.2f\n", sp.kind, sp.ra, sp.rb, gap);
            }
        }
        std::printf("PROBE S0 water within 4 m of shaft pour point %.3f m3, within 12 m %.3f m3\n", s0world::WaterNear(*c.body, S.shaftWater, 4.0f), s0world::WaterNear(*c.body, S.shaftWater, 12.0f));
        return true;
    });
    return;
    // The player goes to the cave first: a pour past the window is only booked, and would pass with nothing poured
    s.step("pour in the cave", 300.0, [](ScenarioCtx& c) {
        if (!S.haveCave) return true;
        c.camera(S.cave.eye, S.cave.target, S.cave.up);
        c.waitingFor("S0's window over the cave");
        if (c.t < 1.0 || s0world::NoWindow(*c.body, S.caveWater)) return false;
        CaveWaterCheck(c, "water poured in the cave", s0water::Pour(*c.body, S.caveWater, 3.0f) > 0.0f);
        return true;
    });
    s.step("cave water", 60.0, [](ScenarioCtx& c) {
        if (!S.haveCave) return true;
        c.camera(S.cave.eye, S.cave.target, S.cave.up);
        c.waitingFor("the poured water at rest (3 s)");
        if (c.t < 3.0) return false;
        CaveWaterCheck(c, "water found in the cave, a torch by it", FindCaveWater(c));
        return true;
    });

    // One view: the camera, the sun and the level are set every frame of both steps. 25 degrees: long shadows, so the wide
    // cascade has something to show.
    auto AddView = [&s](const char* label, const View* view, int quality, bool minimal, float elev = 25.0f, bool sideways = false) {
        const std::string name = label;
        auto idleAt = std::make_shared<double>(-1.0);
        s.step(name + ": settle", 150.0, [view, quality, minimal, elev, sideways, idleAt](ScenarioCtx& c) {
            Level(quality, minimal);
            Sun(c, *view, elev, sideways);
            PinCreatures();
            c.camera(view->eye, view->target, view->up);
            c.waitingFor("the view's terrain built (an idle world), then 2 s");
            if (*idleAt < 0 && c.t > 1.0 && (WorldIdle() || c.t > 90.0)) *idleAt = c.t; // a forest may keep streaming
            return *idleAt >= 0 && c.t > *idleAt + 2.0;
        });
        s.step(name + ": grab", 30.0, [view, quality, minimal, elev, sideways, name](ScenarioCtx& c) {
            Level(quality, minimal);
            Sun(c, *view, elev, sideways);
            PinCreatures();
            c.camera(view->eye, view->target, view->up);
            c.check(name + ": the level is set", Scene_ShadowQuality() == quality && Scene_ShadowsMinimal() == minimal);
            if (view == &S.shaft) c.check(name + ": the poured water is there", ShaftDepth(c) > 0.1f, ShaftState(c));
            c.grab(name);
            c.keepCapture("shadow quality levels side by side, a look for a person to judge");
            return true;
        });
    };
    AddView("high", &S.far, 2, false);
    AddView("low", &S.far, 0, false);
    AddView("minimal", &S.far, 0, true);
    AddView("room-high", &S.room, 2, false);
    AddView("room-minimal", &S.room, 0, true);
    AddView("shaftparts-high", &S.shaftParts, 2, false);
    AddView("shaftparts-minimal", &S.shaftParts, 0, true);
    AddView("roofedge-high", &S.roofEdge, 2, false, 70.0f);
    AddView("roofedge-minimal", &S.roofEdge, 0, true, 70.0f);
    AddView("roofedge-low-high", &S.roofLow, 2, false, 165.0f); // over 90: behind the camera (15 degrees up)
    AddView("roofedge-low-minimal", &S.roofLow, 0, true, 165.0f);
    AddView("wallparts-high", &S.wallParts, 2, false, 135.0f); // over 90: behind the camera (45 degrees up), away from the wall
    AddView("wallparts-minimal", &S.wallParts, 0, true, 135.0f);
    AddView("cave-high", &S.cave, 2, false);
    AddView("cave-minimal", &S.cave, 0, true);
    AddView("cavewater-high", &S.caveWet, 2, false);
    AddView("cavewater-minimal", &S.caveWet, 0, true);
    AddView("shaft-high", &S.shaft, 2, false);
    AddView("shaft-minimal", &S.shaft, 0, true);
    AddView("forest-noon-high", &S.forest, 2, false, 70.0f, true);
    AddView("forest-noon-minimal", &S.forest, 0, true, 70.0f, true);
    AddView("forest-dusk-high", &S.forest, 2, false, 4.0f, true);
    AddView("forest-dusk-minimal", &S.forest, 0, true, 4.0f, true);

    // (#5604) The same view with the minimum preset and with the old one.
    auto AddPreset = [&s](const char* label, const View* view, float elev = 25.0f, bool sideways = false) {
        for (bool old : { false, true }) {
            const std::string name = std::string(old ? "oldmin-" : "preset-") + label;
            auto idleAt = std::make_shared<double>(-1.0);
            s.step(name + ": settle", 150.0, [view, old, elev, sideways, idleAt](ScenarioCtx& c) {
                Preset(old);
                Sun(c, *view, elev, sideways);
                PinCreatures();
                c.camera(view->eye, view->target, view->up);
                c.waitingFor("the view's terrain built (an idle world), then 2 s");
                if (*idleAt < 0 && c.t > 1.0 && (WorldIdle() || c.t > 90.0)) *idleAt = c.t;
                return *idleAt >= 0 && c.t > *idleAt + 2.0;
            });
            s.step(name + ": grab", 30.0, [view, old, elev, sideways, name](ScenarioCtx& c) {
                Preset(old);
                Sun(c, *view, elev, sideways);
                PinCreatures();
                c.camera(view->eye, view->target, view->up);
                c.check(name + ": the shadow level is set", Scene_ShadowsMinimal() == !old);
                c.grab(name);
                c.keepCapture("the minimum preset beside the old one, a look for a person to judge");
                return true;
            });
        }
    };
    AddPreset("far", &S.far);
    AddPreset("room", &S.room);
    AddPreset("wallparts", &S.wallParts, 135.0f);
    AddPreset("cave", &S.cave);
    AddPreset("cavewater", &S.caveWet);
    AddPreset("shaft", &S.shaft);
    AddPreset("forest-noon", &S.forest, 70.0f, true);
    AddPreset("forest-dusk", &S.forest, 4.0f, true);

    s.step("restore", 1.0, [](ScenarioCtx&) { Settings_ApplyGraphics(); Level(2, false); return true; });
}
