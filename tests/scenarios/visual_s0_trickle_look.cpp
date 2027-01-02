// visual/s0-trickle-look: a narrow, shallow channel over a ledge, so the lip flow falls into the
// trickle range and the trickle face is pictured near and from 50 m. Picture only, no assertions.
#include "scenario.h"
#include "s0world.h"
#include "voxel.h"
#include "waterfalls.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>
#include <memory>
#include <string>

namespace {

constexpr int kRegion = 1024, kMid = kRegion / 2;
constexpr int kFallX = 40; // the ledge, m east of the start

struct TrickleChannel : s0sites::ColumnSource {
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const int x = cx * s0sites::kChunk + i - kMid, y = cy * s0sites::kChunk + j - kMid;
                const bool wet = x >= 0 && x < kFallX + 10 && y >= -1 && y < 1, upper = x < kFallX; // 2 m wide, 50 m long: a 40 m feed reach over the lip, inside the carve
                s0sites::Column c;
                c.bedUm = !wet ? 9000000 : upper ? 3000000 + (kFallX - x) * 20000 : 0; // 3.8 m at x=0 to 3.0 m at x=40, matching the carved upper floor 2 m under local ground; floorRadius is ground at x=40 minus 5 m, so the lower bed at 0 is 1 m above the drawn floor 6 m under ground and the pool starts dry
                c.depthUm = !wet ? 0 : upper ? 150000 : 0;             // 0.15 m over the ledge only: the pool starts dry, so only the trickle face is pictured
                out[j * s0sites::kChunk + i] = c;
            }
    }
};

struct State {
    s0world::Anchor anchor;
    bool haveAnchor = false;
} S;

static float lastQ = -1; // largest trickle q seen, m^2/s; -1 until one is seen

void SetSource() {
    s0world::SetMaker([](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
        const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
        const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(a.up, a.radius), Vector3Scale(a.east, (float)kFallX)));
        const float floor = a.radius + pf->elevation(d) - 5.0f; // ground at the ledge (x=40), not the anchor
        if (!S.haveAnchor) S.anchor = a;
        S.haveAnchor = true;
        return [floor](s0world::Region& r, std::string&) {
            r.source = std::make_shared<TrickleChannel>();
            r.cfg.regionNx = r.cfg.regionNy = kRegion;
            r.cfg.layers = 16;
            r.floorRadius = floor;
            return true;
        };
    });
}

// body-local, x m east and y m north of the first anchor, z m over the real ground there
Vector3 OnGround(ScenarioCtx& c, float x, float y, float z) {
    const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(S.anchor.up, S.anchor.radius),
                                                  Vector3Add(Vector3Scale(S.anchor.east, x), Vector3Scale(S.anchor.north, y))));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + z);
}

void ReportQ(ScenarioCtx& c, float q, const char* when) {
    c.metric("trickle face flow (m^2/s)", (double)q);
    c.note(TextFormat("trickle face flow %.5f m^2/s at %s (under the 0.05 m^2/s trickle limit)", q, when));
}

// One line per drop and trickle face of the built snapshot, once, at the near shot: a sheet comes one per
// surviving Drop, so the counts and q values explain how many window sheets appear.
void DumpDrops(ScenarioCtx& c) {
    static bool dumped = false;
    if (dumped) return;
    dumped = true;
    const s0world::World* w = s0world::Active();
    if (!w || !w->view().now) { c.check("trickle dump: snapshot available", false); return; }
    const s0snap::Snapshot& s = *w->view().now;
    const s0sites::Site* site = w->site();
    const double fedM3 = site ? (double)site->totalUm() * 1e-6 : -1.0; // 1e6 um = 1 m^3; -1: site() null, sim busy
    int wet = 0; // wet columns on the ledge: region x in [30,50), y in [-1,1)
    for (int j = kMid - 1; j < kMid + 1; ++j)
        for (int i = kMid + 30; i < kMid + 50; ++i) {
            const int wi = i - w->view().originX, wj = j - w->view().originY;
            if (wi >= 0 && wi < s.nx && wj >= 0 && wj < s.ny && s.col[(size_t)wj * s.nx + wi].depthM > 0.0f) ++wet;
        }
    float maxQ = -1.0f;
    for (const s0snap::Drop& d : s.drop) maxQ = std::max(maxQ, d.q);
    for (const s0snap::Drop& d : s.trickle) maxQ = std::max(maxQ, d.q);
    c.note(TextFormat("trickle-dump: tick %lld, fed %.3f m^3, sources %d, wet on ledge %d, max q %.5f m^2/s, %zu drops, %zu trickle", (long long)s.tick, fedM3, s0world::SourceCount(), wet, maxQ, s.drop.size(), s.trickle.size()));
    c.check("trickle dump: trickle entries present", !s.trickle.empty());
    c.check("trickle dump: a trickle sheet is drawn", Waterfalls_WindowSheets() > 0);
    for (const s0snap::Drop& d : s.drop)
        c.note(TextFormat("trickle-dump drop i=%d j=%d face=%d q=%.5f m^2/s", d.i, d.j, d.face, d.q));
    for (const s0snap::Drop& d : s.trickle)
        c.note(TextFormat("trickle-dump trickle i=%d j=%d face=%d q=%.5f m^2/s", d.i, d.j, d.face, d.q));
}

// Carve the drawn terrain itself (the ColumnSource only replaces the water's ground): two boxes open to the sky
// over the wet channel: a shallow one for x in [0, kFallX), floor 2 m under local ground, top 2 m over, and one
// for x in [kFallX, kFallX + 10], floor 6 m under local ground, top 2 m over. One flat-floored box erased the
// 4 m step in both the drawing and the setColumns water ground; the 4 m gap between the floors keeps it, with a
// foot at the bottom of the drop face.
void CarveLedge(ScenarioCtx& c) {
    TerrainEdit es[2]{};
    es[0].center = OnGround(c, 20.0f, 0.0f, 0.0f);
    es[0].carve = true; es[0].box = true; es[0].half = { 20.0f, 3.0f, 2.0f };
    es[1].center = OnGround(c, 45.0f, 0.0f, -2.0f);
    es[1].carve = true; es[1].box = true; es[1].half = { 5.0f, 3.0f, 4.0f };
    for (TerrainEdit& e : es) {
        e.ax = S.anchor.east; e.ay = S.anchor.north; e.az = S.anchor.up;
        e.radius = Vector3Length(e.half);
    }
    ApplyTerrainEdits(*c.body, es, 2, EditCause::Test);
}

// Empty the pool below the lip every frame, so only the trickle face is pictured, not a filling pool.
void DrainPool() {
    s0world::ForSave([&](uint64_t, s0sites::Site& w) { for (int y = kMid - 1; y < kMid + 1; ++y) for (int x = kMid + kFallX; x < kMid + kFallX + 10; ++x) if (w.loaded(x, y)) w.takeUm(x, y, 1000000000LL); });
}

void CheckFace(ScenarioCtx& c) {
    static bool checked = false;
    if (checked) return;
    checked = true;
    const s0world::World* w = s0world::Active();
    if (!w || !w->view().now) { c.check("trickle face: snapshot available", false); return; }
    const s0snap::Snapshot& s = *w->view().now;
    auto depthAt = [&](int x, int y) -> float {
        const int wi = kMid + x - w->view().originX, wj = kMid + y - w->view().originY;
        if (wi < 0 || wi >= s.nx || wj < 0 || wj >= s.ny) return -1.0f; // outside the snapshot: not measured
        return s.col[(size_t)wj * s.nx + wi].depthM;
    };
    for (const auto& p : std::vector<std::pair<int, int>>{{40, -1}, {40, 0}, {41, -1}, {41, 0}}) {
        const float d = depthAt(p.first, p.second);
        c.note(TextFormat("trickle face-foot (%d,%d) depth %.3f m", p.first, p.second, d));
        c.check(TextFormat("trickle face-foot (%d,%d) under 0.2 m", p.first, p.second), d >= 0.0f && d < 0.2f);
    }
    for (const auto& p : std::vector<std::pair<int, int>>{{35, -1}, {35, 0}, {38, -1}, {38, 0}, {39, -1}, {39, 0}}) {
        const float d = depthAt(p.first, p.second);
        c.note(TextFormat("trickle upper-bed (%d,%d) depth %.3f m", p.first, p.second, d));
        c.check(TextFormat("trickle upper-bed (%d,%d) under 0.2 m", p.first, p.second), d >= 0.0f && d < 0.2f);
    }
    const Vector3 centre = OnGround(c, (float)kFallX, 0.0f, -4.0f);
    const Vector3 world = c.body->toWorld(centre);
    const Vector3 forward = Vector3Subtract(c.world.camera.target, c.world.camera.position);
    const bool inFront = Vector3DotProduct(Vector3Subtract(world, c.world.camera.position), forward) > 0.0f;
    const Vector2 pixel = GetWorldToScreen(world, c.world.camera);
    c.note(TextFormat("trickle face centre pixel %.1f,%.1f (screen %d x %d)", pixel.x, pixel.y, GetScreenWidth(), GetScreenHeight()));
    c.check("trickle face centre in front of the near camera and on screen", inFront && pixel.x >= 0.0f && pixel.x < (float)GetScreenWidth() && pixel.y >= 0.0f && pixel.y < (float)GetScreenHeight());
}

void AtStart(ScenarioCtx& c) {
    if (S.haveAnchor) {
        c.camera(OnGround(c, -14.0f, -10.0f, 14.0f), OnGround(c, 4.0f, 0.0f, 0.0f), S.anchor.up);
        return;
    }
    const Vector3 d = c.spawnDirLocal();
    const Vector3 up = Vector3Normalize(Vector3CrossProduct(d, { 0.0f, 0.0f, 1.0f }));
    const float ground = c.field->radius + c.field->elevation(d);
    c.camera(Vector3Scale(d, ground + 20.0f), Vector3Scale(d, ground), up);
}

} // namespace

SCENARIO("visual/s0-trickle-look") {
    s.tags = { "visual", "water" };
    s.world = ScenarioWorld::Planet;
    s.needsRender = true;
    s.timeout = 900.0;
    s.args = { "--day", "--no-hud" }; // clean stills: no HUD, hands or crosshair
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_FALL_TRIAL", "1" } };
    s.step("to the ledge", 60.0, [](ScenarioCtx& c) {
        S = State{};
        lastQ = -1;
        AtStart(c);
        if (c.t < 3.0) return false;
        SetSource();
        return true;
    });
    s.step("carve a real ledge", 60.0, [](ScenarioCtx& c) {
        static bool carved = false;
        if (!S.haveAnchor) return false;
        if (!carved) { CarveLedge(c); carved = true; }
        c.waitingFor("the carved ledge built");
        return c.t > 3.0 && WorldIdle();
    });
    s.step("the trickle runs", 600.0, [](ScenarioCtx& c) {
        static bool reported = false;
        static float reportedT = 0.0f;
        static int source = -1; // a spring at the feed's head: 0.02 m^3/s over 2 m is q ~0.01 m^2/s at the lip, inside the trickle band
        if (source < 0) { // head of the feed: behind the near camera, on wet carved ground; retry while the window is not loaded
            source = s0world::AddSource(*c.body, OnGround(c, 5.0f, 0.0f, 1.0f), 0.02f, 6782);
            if (source >= 0) c.note(TextFormat("trickle source handle %d at x=5", source));
        }
        c.camera(OnGround(c, 31.0f, -2.0f, -4.0f), OnGround(c, kFallX, 0.0f, -4.0f), S.anchor.up);
        DrainPool();
        const s0world::World* w = s0world::Active();
        if (w && w->view().now && w->view().now->tick >= 40) {
            float q = -1.0f;
            for (const s0snap::Drop& d : w->view().now->trickle)
                if (d.q > 0.0f && d.q < 0.05f && d.q > q) q = d.q;
            if (q >= 0.0f) {
                lastQ = q;
                if (!reported) { ReportQ(c, q, "first seen"); reported = true; reportedT = c.t; }
            }
        }
        if (reported && c.t - reportedT >= 2.0f && (Waterfalls_WindowSheets() > 0 || c.t > 300.0f)) {
            if (lastQ >= 0.0f) ReportQ(c, lastQ, "the near shot");
            DumpDrops(c);
            c.note(TextFormat("shot 1_trickle_near: %d window sheets, q %.5f m^2/s", Waterfalls_WindowSheets(), lastQ));
            CheckFace(c);
            c.shot("1_trickle_near", 100.0);
            return true;
        }
        if (c.t > 300.0f) { // always take the shot, even if a flow was reported but no sheet appeared
            DumpDrops(c);
            c.note(TextFormat("shot 1_trickle_near: %d window sheets, q %.5f m^2/s", Waterfalls_WindowSheets(), lastQ));
            CheckFace(c);
            c.shot("1_trickle_near", 100.0);
            return true;
        }
        return false;
    });
    s.step("from 50 m", 60.0, [](ScenarioCtx& c) {
        c.camera(OnGround(c, kFallX - 50.0f, -4.0f, -4.0f), OnGround(c, kFallX, 0.0f, -4.0f), S.anchor.up);
        if (c.t < 2.0f) return false;
        if (lastQ >= 0.0f) ReportQ(c, lastQ, "the 50 m shot");
        c.note(TextFormat("shot 2_trickle_50m: %d window sheets, q %.5f m^2/s", Waterfalls_WindowSheets(), lastQ));
        c.shot("2_trickle_50m", 100.0);
        return true;
    });
}
