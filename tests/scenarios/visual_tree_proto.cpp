// visual/tree-proto (#4838): a variant 2 Oak and a variant 14 Pine planted side by side on open flat ground, each seen along
// one heading from 5, 30, 140, 160, 390 and 410 m (the prototype's LOD switches are 150 and 400 m), then a walk along each
// line from 440 to 340 m. The cameras come from the terrain and the plant records only, so a run with RAYLIBGAME_TREE_PROTO=1
// and one without see the same places. --day (in the args) is a 45 degree sun; add --sun-elev 8 for a low one. For a capture
// job add --record-on-cue: recording starts at the first view.
#include "scenario.h"
#include "player.h"
#include "treeplants.h"
#include "trees.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace {
constexpr int kTrees = 2;
constexpr int kVariant[kTrees] = { 2, 14 };                  // Oak class 2, Pine class 2
const char* const kName[kTrees] = { "oak", "pine" };
constexpr float kTop[kTrees] = { 1.35f, 1.05f };             // the mesh's top over the record's trunk height
constexpr float kNominalTop[kTrees] = { 8.5f, 16.8f };       // m at scale 1, for the site search
constexpr float kApart = 14.0f;                              // m between the two lines
constexpr float kDistances[] = { 5.0f, 30.0f, 140.0f, 160.0f, 390.0f, 410.0f };
constexpr int kViews = sizeof(kDistances) / sizeof(kDistances[0]);
constexpr float kWalkFrom = 440.0f, kWalkTo = 340.0f, kWalkSpeed = 10.0f;

struct State {
    Vector3 at{}, heading{};        // the Oak's spot and the look heading (body-local)
    float baseFov = 60.0f;
    uint64_t id[kTrees] = {};
    Plant tree[kTrees]{};
} S;

Vector3 Side() { return Vector3Normalize(Vector3CrossProduct(S.heading, Vector3Normalize(S.at))); } // right of the heading
// The point `back` m short of the tree line and `right` m to its side, as a direction.
Vector3 DirAt(const PlanetField& f, Vector3 at, Vector3 heading, float back, float right) {
    const Vector3 up = Vector3Normalize(at), side = Vector3Normalize(Vector3CrossProduct(heading, up));
    return Vector3Normalize(Vector3Add(up, Vector3Add(Vector3Scale(heading, -back / f.radius), Vector3Scale(side, right / f.radius))));
}
// The eye d m short of a tree standing at `base`, level with its mid-crown (0.65 of its top), never under 1.7 m over ground.
Vector3 EyeFor(const PlanetField& f, Vector3 base, Vector3 heading, float top, float d) {
    const Vector3 up = Vector3Normalize(base);
    const Vector3 dir = Vector3Normalize(Vector3Subtract(up, Vector3Scale(heading, d / f.radius)));
    const float r = std::max(Vector3Length(base) + 0.65f * top, f.radius + f.elevation(dir) + 1.7f);
    return Vector3Scale(dir, r);
}
// How badly a site fails: blocked sight-line samples, eyes raised off their level, uneven ground at the trees, water.
float SiteCost(const PlanetField& f, Vector3 at, Vector3 heading, int* blocked = nullptr) {
    float cost = 0.0f;
    int hits = 0;
    for (int k = 0; k < kTrees; ++k) {
        const Vector3 dir = DirAt(f, at, heading, 0.0f, k * kApart);
        const float e = f.elevation(dir);
        if (e < 4.0f) return 1e9f;
        const Vector3 base = Vector3Scale(dir, f.radius + e);
        for (int i = 0; i < 8; ++i) {
            const float a = i * 0.785398f;
            cost += 20.0f * fabsf(f.elevation(DirAt(f, at, heading, 12.0f * cosf(a), k * kApart + 12.0f * sinf(a))) - e);
        }
        const float top = kNominalTop[k];
        for (float d : kDistances) {
            const Vector3 eye = EyeFor(f, base, heading, top, d);
            cost += 10.0f * (Vector3Length(eye) - Vector3Length(base) - 0.65f * top);
            const int n = std::max(10, (int)(d / 5.0f));
            for (float aimAt : { 0.2f, 0.5f }) {
                const Vector3 aim = Vector3Add(base, Vector3Scale(dir, aimAt * top));
                for (int i = 1; i < n; ++i) hits += f.density(Vector3Lerp(eye, aim, (float)i / n), nullptr) >= ISO_LEVEL;
            }
        }
    }
    if (blocked) *blocked = hits;
    return cost + 5.0f * hits;
}
void Aim(ScenarioCtx& c, int k, Vector3 eye, float fovDistance) {
    const Plant& p = S.tree[k];
    const float top = kTop[k] * p.height;
    // Far views narrow the field of view so the tree fills about two thirds of the frame's height.
    c.world.camera.fovy = fovDistance >= 100.0f ? std::clamp(2.0f * atanf(0.75f * top / fovDistance) * RAD2DEG, 1.5f, S.baseFov) : S.baseFov;
    c.camera(eye, Vector3Add(p.base, Vector3Scale(p.up, 0.5f * top)), p.up);
}
Vector3 ViewEye(const ScenarioCtx& c, int k, float d) { return EyeFor(*c.field, S.tree[k].base, S.heading, kTop[k] * S.tree[k].height, d); }
// 150 m over a view: the next move there is over the 40 m that makes the tree batches re-sort, so their LOD pick is the view's.
void Hop(ScenarioCtx& c, int k, float d) { Aim(c, k, Vector3Add(ViewEye(c, k, d), Vector3Scale(S.tree[k].up, 150.0f)), d); }
float SunElevation(const ScenarioCtx& c, Vector3 up) {
    return asinf(std::clamp(Vector3DotProduct(Vector3Normalize(c.world.sunDirection), c.body->dirToWorld(up)), -1.0f, 1.0f)) * RAD2DEG;
}
}

SCENARIO("visual/tree-proto") {
    s.tags = { "visual", "foliage", "planet" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day", "--no-hud" };
    s.env = { { "RAYLIBGAME_WEATHER_FORCE", "0" } }; // clear
    s.timeout = 900.0;
    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("choose the ground and plant", 60.0, [](ScenarioCtx& c) {
        if (!c.body->trees) { c.fail("no trees on the planet"); return true; }
        S = State{};
        S.baseFov = c.world.camera.fovy;
        const PlanetField& f = *c.field;
        const Vector3 home = f.findSpawnDir(c.body->seed);
        // The heading: right of the start's facing, so --day and --sun-elev (both set from that facing) light it from the side.
        Vector3 fw = c.body->dirToLocal(player.forward);
        fw = Vector3Normalize(Vector3Subtract(fw, Vector3Scale(home, Vector3DotProduct(fw, home))));
        const Vector3 heading0 = Vector3Normalize(Vector3CrossProduct(fw, home));
        const Vector3 e2 = Vector3Normalize(Vector3CrossProduct(heading0, home));
        float best = 1e30f;
        for (int i = 0; i < 160 && best > 1.0f; ++i) { // a spiral out to ~900 m: the sun's elevation stays within a degree
            const float r = 70.0f * sqrtf((float)i) / f.radius, a = i * 2.39996f;
            const Vector3 up = Vector3Normalize(Vector3Add(home, Vector3Add(Vector3Scale(heading0, r * cosf(a)), Vector3Scale(e2, r * sinf(a)))));
            const Vector3 h = Vector3Normalize(Vector3Subtract(heading0, Vector3Scale(up, Vector3DotProduct(heading0, up))));
            const Vector3 at = Vector3Scale(up, f.radius + f.elevation(up));
            const float cost = SiteCost(f, at, h);
            if (cost < best) { best = cost; S.at = at; S.heading = h; }
        }
        if (best >= 1e9f) { c.fail("no dry site within 900 m of the start"); return true; }
        int blocked = 0;
        SiteCost(f, S.at, S.heading, &blocked);
        c.note(TextFormat("site cost %.0f (uneven ground and raised eyes); sight-line samples inside terrain: %d", best, blocked));
        // No wild plant along either line, nor behind the trees (planted records are not cleared).
        for (float back = -100.0f; back <= kWalkFrom + 20.0f; back += 10.0f)
            for (float right : { -4.0f, kApart + 4.0f }) {
                const Vector3 d = DirAt(f, S.at, S.heading, back, right);
                c.body->trees->addClearing(Vector3Scale(d, f.radius + f.elevation(d)), 13.0f);
            }
        const TerrainDeltas none;
        for (int k = 0; k < kTrees; ++k) {
            Vector3 ground{};
            const Vector3 d = DirAt(f, S.at, S.heading, 0.0f, k * kApart);
            const bool planted = PlantedLocate(f, none, Vector3Scale(d, f.radius + f.elevation(d)), S.id[k], ground) &&
                                 gTreePlants.Add(c.body->netId, { S.id[k], kVariant[k], WorldTime() - 2.0 * kRegrowTime }); // full grown
            if (!c.check(TextFormat("the %s is planted", kName[k]), planted)) { c.fail("planting failed"); return true; }
        }
        return true;
    });
    s.step("the trees stand", 90.0, [](ScenarioCtx& c) {
        const Vector3 up = Vector3Normalize(S.at);
        c.camera(Vector3Add(S.at, Vector3Add(Vector3Scale(up, 20.0f), Vector3Scale(S.heading, -40.0f))), S.at, up);
        c.waitingFor("both planted trees in their built tiles, an idle world");
        if (c.t < 2.0 || !c.body->trees->findPlant(S.id[0], S.tree[0]) || !c.body->trees->findPlant(S.id[1], S.tree[1]) || !WorldIdle()) return false;
        for (int k = 0; k < kTrees; ++k)
            c.note(TextFormat("%s: variant %d, record height %.2f m, radius %.2f m, scale %.2f", kName[k], S.tree[k].variant, S.tree[k].height, S.tree[k].radius, S.tree[k].scale));
        const Vector3 sun = Vector3Normalize(c.body->dirToLocal(c.world.sunDirection));
        const float ahead = Vector3DotProduct(sun, S.heading), right = Vector3DotProduct(sun, Side());
        c.note(TextFormat("sun at the trees: elevation %.1f deg, azimuth %.0f deg from the view heading (positive: right)",
                          SunElevation(c, up), atan2f(right, ahead) * RAD2DEG));
        c.cue();
        return true;
    });
    for (int k = 0; k < kTrees; ++k)
        for (int v = 0; v < kViews; ++v) {
            const float d = kDistances[v];
            const std::string name = std::string(kName[k]) + " " + std::to_string((int)d) + " m";
            s.step("move to " + name, 30.0, [k, d](ScenarioCtx& c) { Hop(c, k, d); return c.t >= 0.5; });
            s.step(name, 60.0, [k, d](ScenarioCtx& c) {
                Aim(c, k, ViewEye(c, k, d), d);
                c.waitingFor("the view settled (an idle world)");
                if (c.t < 2.0 || (!WorldIdle() && c.t < 30.0)) return false;
                c.note(TextFormat("PROBE %s %.0f m, T %.2f, fovy %.2f: %s", kName[k], d, c.T, c.world.camera.fovy,
                                  c.body->trees->probeDraw(S.id[k], c.body->toLocal(c.world.camera.position)).c_str()));
                c.shot(std::string(kName[k]) + "-" + std::to_string((int)d) + "m" + (TreeProtoOn() ? "-proto" : "") +
                           (SunElevation(c, S.tree[k].up) < 20.0f ? "-low" : ""), 100.0); // judged by eye: never fails on looks
                return true;
            });
        }
    for (int k = 0; k < kTrees; ++k) {
        const std::string name = kName[k];
        s.step("move to the walk, " + name, 30.0, [k](ScenarioCtx& c) { Hop(c, k, kWalkFrom); return c.t >= 0.5; });
        s.step("wait for the walk, " + name, 60.0, [k](ScenarioCtx& c) {
            Aim(c, k, ViewEye(c, k, kWalkFrom), 400.0f);
            return c.t >= 1.5 && (WorldIdle() || c.t >= 30.0);
        });
        s.step("walk through 400 m, " + name, 60.0, [k](ScenarioCtx& c) {
            const float d = std::max(kWalkTo, kWalkFrom - kWalkSpeed * (float)c.t);
            Aim(c, k, ViewEye(c, k, d), 400.0f); // the field of view fixed, so only the distance changes
            return d <= kWalkTo;
        });
    }
    s.step("done", 1.0, [](ScenarioCtx& c) {
        c.world.camera.fovy = S.baseFov;
        c.keepCapture("tree prototype against today's trees (#4838): for a person to judge");
        return true;
    });
}
