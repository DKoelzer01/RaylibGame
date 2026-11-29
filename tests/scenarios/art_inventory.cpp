// art/inventory (#2451): every code-built model the game draws, one at a time at the same spot on the sandbox by day,
// each as a contact sheet of four views (front-right, back-right, back-left, front-left; 30 degrees up) labelled with what
// it is drawn from: instanced boxes and cylinders (instancebatch.h) and the plot's static part mesh. Subjects: every animal
// and creature species (animals.txt, a follow camera: pinned they fold into the rest pose) and every part type that is
// not a beam placement mode (plots.h). Out: shots/<kind>_<id>.png (compared with the share's baselines at 100%: reported,
// never failed, so a model swap shows its difference) and inventory.tsv in the run folder for the art inventory table.
// Trees, small flora, belts and held items have their own visual/ scenarios (tree-species, small-flora, belts, held-items).
#include "scenario.h"
#include "animals.h"
#include "buildtool.h"
#include "factory.h"
#include "instancebatch.h"
#include "plots.h"
#include "shaderprogress.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {
enum class Kind { Animal, Part };
struct Subject { Kind kind; std::string id, name; PartType type = PartType::Count; float extent = 1.0f; }; // extent: largest size (m)
std::vector<Subject> subjects;
Vector3 site{}, siteUp{}, siteEast{}, siteNorth{};
Plot* plot = nullptr;
int baseCubes = 0, baseCyls = 0;
FILE* tsv = nullptr;
int passed = 0, placedFail = 0;

// animals.txt: "id | Name | length height width | ...": the largest of the three sizes (m).
float AnimalExtent(const std::string& id) {
    std::ifstream f("resources/data/animals.txt");
    std::string line;
    while (std::getline(f, line)) {
        if (line.rfind(id + " ", 0) != 0 && line.rfind(id + "|", 0) != 0) continue;
        std::vector<std::string> cols;
        std::stringstream ss(line);
        std::string col;
        while (std::getline(ss, col, '|')) cols.push_back(col);
        if (cols.size() < 3) break;
        std::stringstream sz(cols[2]);
        float a = 0, b = 0, c = 0;
        sz >> a >> b >> c;
        return std::max({ a, b, c, 0.3f });
    }
    return 1.5f;
}

void List() {
    subjects.clear();
    for (const auto& s : Animals_SpeciesList()) subjects.push_back({ Kind::Animal, s.first, s.second, PartType::Count, AnimalExtent(s.first) });
    for (int t = 0; t < (int)PartType::Count; ++t) {
        const PartType pt = (PartType)t;
        if (IsBeam(pt)) continue; // a placement mode: a line of cubes
        subjects.push_back({ Kind::Part, PartSaveName(pt), PartName(pt), pt, 1.0f });
    }
}

// The camera for view v (0..3) around a centre, d metres off, 30 degrees up; kept 1.5 m over the ground.
void View(ScenarioCtx& c, Vector3 centre, float d, int v) {
    const float az = (35.0f + 90.0f * v) * DEG2RAD, el = 30.0f * DEG2RAD;
    const Vector3 flat = Vector3Add(Vector3Scale(siteEast, cosf(az)), Vector3Scale(siteNorth, sinf(az)));
    Vector3 eye = Vector3Add(centre, Vector3Add(Vector3Scale(flat, d * cosf(el)), Vector3Scale(siteUp, d * sinf(el))));
    const Vector3 ed = Vector3Normalize(eye);
    const float ground = c.field->radius + c.field->elevation(ed) + 1.5f;
    if (Vector3Length(eye) < ground) eye = Vector3Scale(ed, ground);
    c.camera(eye, centre, siteUp);
}

// One subject's run: placed, four views grabbed, the sheet composed and saved, removed.
struct Run { int index = -1; int phase = 0; long phaseFrame = 0; int animal = -1, part = -1; Vector3 centre{}; float d = 3.0f;
             Image tiles[4] = {}; int cubes = 0, cyls = 0, plotTris = 0; bool placed = false; } run;
constexpr int kSettleFrames = 10; // frames on a view before its grab: shadows and the batch caught up
constexpr int kTileW = 640, kTileH = 360, kLabelH = 36;

void Place(ScenarioCtx& c, const Subject& s) {
    run.placed = false; run.animal = run.part = -1;
    if (s.kind == Kind::Animal) {
        Animals_Reset();
        Animals_Spawn(c.world, *c.body, s.id, site, 1, false, 0.01f);
        run.placed = Animals_Count() > 0;
        run.animal = run.placed ? 0 : -1;
        run.d = std::clamp(1.8f * s.extent + 1.5f, 2.5f, 12.0f);
        run.centre = Vector3Add(site, Vector3Scale(siteUp, 0.45f * s.extent));
        return;
    }
    Part p{ s.type, { 0, 0, 0 }, 0, 0 };
    if (!BuildTool_Place(*c.body, *plot, p, false)) plot->place(p); // (rules a scenario needn't meet: claims, ruins)
    run.part = plot->partAt({ 0, 0, 0 });
    run.placed = run.part >= 0 && plot->parts[run.part].type == s.type;
    // The footprint's bounds (cells of 0.5 m) for the framing.
    std::vector<std::pair<Int3, CellShape>> cells;
    Plot::Footprint(p, cells);
    Vector3 lo = { 1e9f, 1e9f, 1e9f }, hi = { -1e9f, -1e9f, -1e9f };
    for (const auto& cs : cells) {
        lo = Vector3Min(lo, { (float)cs.first.x, (float)cs.first.y, (float)cs.first.z });
        hi = Vector3Max(hi, { cs.first.x + 1.0f, cs.first.y + 1.0f, cs.first.z + 1.0f });
    }
    if (cells.empty()) { lo = { 0, 0, 0 }; hi = { 1, 1, 1 }; }
    const Vector3 size = Vector3Scale(Vector3Subtract(hi, lo), kCellSize);
    const float extent = std::max({ size.x, size.y, size.z });
    subjects[run.index].extent = extent;
    // Details (chimneys, stacks, masts) reach past the footprint, mostly upward: aim a little above its middle, from further off.
    run.centre = Vector3Add(plot->toBody(Vector3Scale(Vector3Add(lo, hi), 0.5f * kCellSize)), Vector3Scale(siteUp, 0.3f * size.y));
    run.d = std::clamp(2.3f * extent + 1.5f, 2.5f, 24.0f);
    Factory::Sync(c.world);
}

void Remove(ScenarioCtx& c) {
    if (run.animal >= 0) Animals_Reset();
    if (run.part >= 0) { plot->remove(run.part); Factory::Sync(c.world); }
    run.animal = run.part = -1;
}

std::string FileName(const Subject& s) {
    std::string n = (s.kind == Kind::Animal ? "animal_" : "part_") + s.id;
    for (char& ch : n) if (!isalnum((unsigned char)ch) && ch != '_') ch = '_';
    return n;
}

void Compose(ScenarioCtx& c, const Subject& s) {
    Image sheet = GenImageColor(kTileW * 2, kTileH * 2 + kLabelH, { 24, 24, 28, 255 });
    for (int v = 0; v < 4; ++v) {
        if (!run.tiles[v].data) continue;
        ImageFormat(&run.tiles[v], PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
        ImageResize(&run.tiles[v], kTileW, kTileH);
        ImageDraw(&sheet, run.tiles[v], { 0, 0, (float)kTileW, (float)kTileH }, { (float)(v % 2) * kTileW, kLabelH + (float)(v / 2) * kTileH, (float)kTileW, (float)kTileH }, WHITE);
        UnloadImage(run.tiles[v]);
        run.tiles[v] = Image{};
    }
    const int tris = run.cubes * InstanceBatch_CubeTriangles() + run.cyls * InstanceBatch_CylinderTriangles() + run.plotTris;
    const std::string label = TextFormat("%s %s (%s): %d boxes, %d cylinders, %d part-mesh tris = %d triangles; %.1f m%s",
                                         s.kind == Kind::Animal ? "animal" : "part", s.id.c_str(), s.name.c_str(), run.cubes, run.cyls,
                                         run.plotTris, tris, s.extent, run.placed ? "" : " (NOT PLACED)");
    ImageDrawText(&sheet, label.c_str(), 10, 8, 20, RAYWHITE);
    c.shotImage(FileName(s), sheet, 100.0); // reported against the baseline, never failed: the look is meant to change (#2450)
    UnloadImage(sheet);
    if (tsv) fprintf(tsv, "%s\t%s\t%s\t%d\t%d\t%d\t%d\t%.2f\t%d\tshots/%s.png\n", s.kind == Kind::Animal ? "animal" : "part", s.id.c_str(),
                     s.name.c_str(), run.cubes, run.cyls, run.plotTris, tris, s.extent, run.placed ? 1 : 0, FileName(s).c_str());
    passed += run.placed ? 1 : 0;
    placedFail += run.placed ? 0 : 1;
}
}

SCENARIO("art/inventory") {
    s.tags = { "art", "local" }; // local: needs this PC's display, not in the runner's tiers; run by hand (#2451)
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day", "--no-hud" };
    s.env = { { "RAYLIBGAME_WEATHER_FORCE", "0" } }; // clear: rain streaks hide the subjects
    s.needsRender = true;
    s.record = false; // the sheets are the record
    s.timeout = 900.0;
    s.step("settle and clear the site", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play, an idle world and the shader toast gone (#2240: it draws over --no-hud)");
        if (c.T < 2.0 || !WorldIdle()) return false;
        const ShaderProgressView sp = ShaderProgress_Last();
        if (sp.visible && sp.alpha > 0.0f && c.t < 40.0) return false;
        Animals_SetNaturalSpawns(false);
        Animals_SetThreats(false);
        Animals_Reset();
        terrainTool.creative = true;
        const Vector3 dir = c.spawnDirLocal();
        siteUp = Vector3Normalize(dir);
        siteEast = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, siteUp));
        siteNorth = Vector3CrossProduct(siteUp, siteEast);
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(siteUp, c.field->radius), Vector3Scale(siteEast, 10.0f)));
        site = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(site, 0.0f, true);
        siteEast = plot->east; siteNorth = plot->north; siteUp = plot->up;
        List();
        c.note(TextFormat("%d subjects", (int)subjects.size()));
        tsv = fopen((Scenario_RunDir() + "/inventory.tsv").c_str(), "wb");
        if (tsv) fprintf(tsv, "kind\tid\tname\tboxes\tcylinders\tpart_mesh_tris\ttriangles\textent_m\tplaced\tsheet\n");
        return true;
    });
    s.step("the empty site's instance count", 10.0, [](ScenarioCtx& c) {
        View(c, Vector3Add(site, Vector3Scale(siteUp, 0.5f)), 4.0f, 0);
        if (c.t < 1.0) return false;
        InstanceBatch_LastCounts(baseCubes, baseCyls);
        c.note(TextFormat("baseline: %d boxes, %d cylinders with nothing placed", baseCubes, baseCyls));
        return true;
    });
    s.step("every model, four views each", 800.0, [](ScenarioCtx& c) {
        if (run.index < 0) { run.index = 0; run.phase = 0; }
        if (run.index >= (int)subjects.size()) return true;
        const Subject& sub = subjects[run.index];
        c.waitingFor(TextFormat("%d/%d %s, view %d", run.index + 1, (int)subjects.size(), sub.id.c_str(), run.phase));
        if (run.phase == 0) { Place(c, sub); run.phase = 1; run.phaseFrame = c.frame; }
        const int v = run.phase - 1;
        if (run.animal >= 0 && run.animal < Animals_Count()) // follow it: it wanders
            run.centre = Vector3Add(Animals_Position(run.animal), Vector3Scale(siteUp, 0.45f * sub.extent));
        View(c, run.centre, run.d, v);
        if (c.frame - run.phaseFrame < kSettleFrames) return false;
        if (v == 0) {
            int cu = 0, cy = 0;
            InstanceBatch_LastCounts(cu, cy);
            run.cubes = std::max(0, cu - baseCubes);
            run.cyls = std::max(0, cy - baseCyls);
            run.plotTris = run.part >= 0 ? plot->meshTriangles() : 0;
        }
        run.tiles[v] = LoadImageFromScreen();
        run.phaseFrame = c.frame;
        if (++run.phase <= 4) return false;
        Compose(c, sub);
        Remove(c);
        ++run.index;
        run.phase = 0;
        return false;
    });
    s.step("done", 1.0, [](ScenarioCtx& c) {
        if (tsv) { fclose(tsv); tsv = nullptr; }
        c.note(TextFormat("%d sheets, %d subjects not placed (their sheets say so)", passed + placedFail, placedFail));
        c.gt("models placed and drawn", passed, 0.0);
        return true;
    });
}
