// (#6077) world/s0-window-move-capture: one S0 window move, captured across it. The camera and the recording
// (--record-on-cue, every frame) stay put on a flowing river while the player is teleported 70 m downstream, so
// the window is built anew once and the clip shows the move from the same view. The capture step logs a line
// per frame so the recording can be paired with the window's generation and tick at that frame.
#include "scenario.h"
#include "player.h"
#include "rivers.h"
#include "s0terrain.h"
#include "s0world.h"
#include "weather.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <set>
#include <string>
#include <vector>

namespace {

struct Site {
    Vector3 c{}, down{}, across{}; // body-local units
    float bed = 0, halfWidth = 0, slope = 0, depth = 0, fromSpawn = 0;
};

struct State {
    Site at;
    Vector3 eye{}, look{};
};

s0world::Anchor gAnchor;
bool gHaveAnchor = false;

// Made-up Channel source from world_s0_window_draw.cpp: 24 m wide, running east from the
// anchor. A real river site never moved the window here; this one moves like the soak's.
struct Channel : s0sites::ColumnSource {
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const int y = cy * s0sites::kChunk + j - 512;
                const bool wet = y >= -12 && y < 12;
                s0sites::Column c;
                c.bedUm = wet ? 4000000 : 8000000;
                c.depthUm = wet ? 2000000 : 0;
                out[j * s0sites::kChunk + i] = c;
            }
    }
};

void SetSource() {
    s0world::SetMaker([](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
        const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
        const float floor = a.radius + pf->elevation(a.up) - 5.0f;
        if (!gHaveAnchor) gAnchor = a;
        gHaveAnchor = true;
        return [floor](s0world::Region& r, std::string&) { r.source = std::make_shared<Channel>(); r.cfg.regionNx = r.cfg.regionNy = 1024; r.cfg.layers = 16; r.floorRadius = floor; return true; };
    });
}

// x m east, y m north of the anchor, z m over the ground there.
Vector3 OnGround(ScenarioCtx& c, float x, float y, float z) { const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(gAnchor.up, gAnchor.radius), Vector3Add(Vector3Scale(gAnchor.east, x), Vector3Scale(gAnchor.north, y)))); return Vector3Scale(d, c.field->radius + c.field->elevation(d) + z); }

// The river's own frame at the site: s metres downstream, t metres across, altitude above sea level.
Vector3 Dir(const Site& k, float R, float s, float t) {
    return Vector3Normalize(Vector3Add(k.c, Vector3Add(Vector3Scale(k.down, s / R), Vector3Scale(k.across, t / R))));
}
Vector3 At(const PlanetField& f, const Site& k, float s, float t, float alt) { return Vector3Scale(Dir(k, f.radius, s, t), f.radius + alt); }

// The nearest acceptable river point round the start, within 1600 m: narrow, carved, sloping, away from lakes.
bool FindSite(ScenarioCtx& c, Site& best) {
    const PlanetField& f = *c.field;
    const RiverNetwork* net = f.rivers();
    if (!net) return false;
    const float R = f.radius;
    const s0terrain::Frame frame = s0terrain::FrameAt(c.spawnDirLocal());
    float nearest = 0;
    for (float y = -1600.0f; y <= 1600.0f; y += 4.0f)
        for (float x = -1600.0f; x <= 1600.0f; x += 4.0f) {
            const Vector3 d = Vector3Normalize(Vector3Add(frame.up, Vector3Add(Vector3Scale(frame.east, x / R), Vector3Scale(frame.north, y / R))));
            const RiverNetwork::Hit hit = net->nearest(d, 40.0f);
            if (!hit.found || hit.dist > 2.0f || hit.halfWidth > 7.0f || hit.depth < 0.85f || hit.slope < 0.015f || hit.slope > 0.1f) continue;
            float level, outside;
            if (net->lakeAt(d, level, outside) && outside < RiverNetwork::kLakeMargin + 40.0f) continue;
            Site k;
            k.c = d;
            k.down = Vector3Normalize(Vector3Subtract(hit.down, Vector3Scale(d, Vector3DotProduct(hit.down, d))));
            k.across = Vector3Normalize(Vector3CrossProduct(k.down, d));
            k.bed = f.elevation(d, 0.0f);
            k.halfWidth = hit.halfWidth;
            k.slope = hit.slope;
            k.depth = hit.depth;
            k.fromSpawn = std::sqrt(x * x + y * y);
            if (!nearest || k.fromSpawn < nearest) { best = k; nearest = k.fromSpawn; }
        }
    if (!nearest) return false;
    char t[300];
    snprintf(t, sizeof t, "site: %.0f m from the start: half width %.1f m, carved %.2f m, slope %.3f, bed %.2f m",
             best.fromSpawn, best.halfWidth, best.depth, best.slope, best.bed);
    c.note(t);
    return true;
}

// Camera only, sun behind it, clear sky. Never player.position: a teleport set in the same step must survive to s0world::Frame.
void HoldCamera(ScenarioCtx& c, const State& st) {
    const Vector3 up = Vector3Normalize(st.eye);
    gScenarioCamera = true;
    c.world.camera.position = c.body->toWorld(st.eye);
    c.world.camera.target = c.body->toWorld(st.look);
    c.world.camera.up = c.body->dirToWorld(up);
    player.flyMode = true;
    Vector3 back = Vector3Subtract(st.eye, st.look);
    back = Vector3Normalize(Vector3Subtract(back, Vector3Scale(up, Vector3DotProduct(back, up))));
    const Vector3 sun = Vector3Normalize(Vector3Add(Vector3Scale(up, sinf(50.0f * DEG2RAD)), Vector3Scale(back, cosf(50.0f * DEG2RAD))));
    c.world.sunDirection = c.body->dirToWorld(sun);
    Weather_Force((int)WeatherKind::Clear);
}

// Camera where the step wants it, player with it (near enough that the window stays).
void Hold(ScenarioCtx& c, const State& st) {
    HoldCamera(c, st);
    player.position = c.world.renderOrigin + DVec3(c.body->toWorld(st.eye));
}

// The capture's running record: the first generation and origin, how far its ticks got before the move, and
// where the first new generation appeared, so the checks can tell exactly one move happened and the water kept
// flowing on both sides of it.
struct Cap {
    long startFrame = -1;
    uint64_t gen0 = 0;
    DVec3 origin0{};
    int64_t tick0 = 0, maxTickBefore = 0, tickAtSwap = 0, tickAfterSwap = 0;
    long swapFrame = -1;
    bool cued = false;
    double teleportT = -1.0, swapT = -1.0;
    std::set<uint64_t> distinct;
    bool triggered = false;
    long logged = 0;
    float dist = 70.0f; // downstream teleport distance; grows along the river while idle with no swap
    double lastAdvanceT = -1.0;
    bool sawBuilding = false;
};

void PlaceEast(ScenarioCtx& c) {
    // Player only, 80 m east along the channel; camera held. placeAt (not player.position)
    // sets velocity/flyMode/anchor the way the soak moves; called once.
    player.placeAt(c.world, *c.body, c.body->toWorld(OnGround(c, 80.0f, 0.0f, 0.3f)));
}

} // namespace

SCENARIO("world/s0-window-move-capture") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_FALLS_DRAW", "1" } };
    s.args = { "--day", "--no-hud", "--record-on-cue", "--record-every", "1" };
    s.timeout = 300.0;
    s.needsRender = true;
    s.record = true;
    auto st = std::make_shared<State>();
    auto cap = std::make_shared<Cap>();

    s.step("a flowing river site", 200.0, [st](ScenarioCtx& c) {
        *st = State{};
        if (!FindSite(c, st->at)) { c.fail("no site"); return true; }
        st->eye = At(*c.field, st->at, -10.0f, 0.0f, st->at.bed + 14.0f);
        st->look = At(*c.field, st->at, +10.0f, 0.0f, st->at.bed + 1.0f);
        Hold(c, *st);
        SetSource(); // before the window first builds round the player
        return true;
    });

    s.step("the window flows", 600.0, [st](ScenarioCtx& c) {
        Hold(c, *st);
        const s0world::World* w = s0world::Active();
        c.waitingFor("the S0 window flowing");
        return w && w->view().now && w->view().now->tick >= 200 && WorldIdle();
    });

    s.step("capture across one window move", 180.0, [st, cap](ScenarioCtx& c) {
        HoldCamera(c, *st); // camera only: Hold() would reset the player to the eye and undo the teleport
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now) return false;
        if (cap->startFrame < 0) {
            cap->startFrame = c.frame;
            cap->gen0 = w->view().generation;
            cap->origin0 = c.world.renderOrigin;
            cap->tick0 = w->view().now->tick;
            cap->maxTickBefore = cap->tick0;
            cap->swapFrame = -1;
            cap->distinct = { cap->gen0 };
        }
        const uint64_t gen = w->view().generation;
        const int64_t tick = w->view().now->tick;
        char t[128];
        snprintf(t, sizeof t, "capture frame %ld generation %llu tick %llu", c.frame, (unsigned long long)gen, (unsigned long long)tick);
        c.note(t);
        ++cap->logged;
        if (!cap->cued && c.frame - cap->startFrame >= 60) { cap->cued = true; c.cue(); } // about 1 s of pre-move frames
        if (!cap->triggered && c.frame - cap->startFrame >= 120) {
            cap->triggered = true;
            cap->teleportT = c.t;
            PlaceEast(c); // once; camera held
        }
        cap->distinct.insert(gen);
        if (gen == cap->gen0) cap->maxTickBefore = std::max(cap->maxTickBefore, tick);
        if (cap->swapFrame < 0 && gen != cap->gen0) { cap->swapFrame = c.frame; cap->swapT = c.t; cap->tickAtSwap = tick; }
        if (cap->swapFrame >= 0) cap->tickAfterSwap = std::max(cap->tickAfterSwap, tick);
        if (cap->triggered && cap->swapFrame < 0 && c.t - cap->teleportT >= 30.0) {
            const Vector3 local = c.body->toLocalD(player.position).toFloat();
            const auto& v = w->view();
            const float along = Vector3DotProduct(local, v.anchor.up);
            const float px = along > 0 ? Vector3DotProduct(local, v.anchor.east) / along * v.anchor.radius + 0.5f * v.regionNx : 0.0f;
            const float py = along > 0 ? Vector3DotProduct(local, v.anchor.north) / along * v.anchor.radius + 0.5f * v.regionNy : 0.0f;
            const float cx = v.originX + v.window / 2.0f, cy = v.originY + v.window / 2.0f;
            const s0sites::Site* site = w->site();
            c.fail(TextFormat("no window move 10 s after teleport at %.0f m downstream: player column (%.1f, %.1f), centre (%.1f, %.1f), offset (%.1f, %.1f), gen %llu, building %d (ever %d), moves %d, unsteady %d, stale %d",
                              (double)cap->dist, (double)px, (double)py, (double)cx, (double)cy, (double)(px - cx), (double)(py - cy),
                              (unsigned long long)gen, site && site->building() ? 1 : 0, cap->sawBuilding ? 1 : 0,
                              site ? site->moves() : -1, site ? site->unsteadyBuilds() : -1, site ? site->staleBuilds() : -1));
            return true;
        }
        return cap->swapT >= 0.0 && c.t - cap->swapT >= 3.0;
    });

    s.step("exactly one move", 30.0, [st, cap](ScenarioCtx& c) {
        Hold(c, *st);
        gScenarioCamera = false;
        c.check("exactly one window move", cap->distinct.size() == 2, TextFormat("%zu generations", cap->distinct.size()));
        c.check("the render origin moved", (c.world.renderOrigin - cap->origin0).length() > 0.0);
        c.check("at least 240 frames logged", cap->logged >= 240, TextFormat("%ld logged", cap->logged));
        c.check("the water ticked before the move", cap->maxTickBefore > cap->tick0,
                TextFormat("tick %lld -> %lld", (long long)cap->tick0, (long long)cap->maxTickBefore));
        c.check("the water ticked after the move", cap->tickAfterSwap > cap->tickAtSwap,
                TextFormat("tick %lld -> %lld", (long long)cap->tickAtSwap, (long long)cap->tickAfterSwap));
        return true;
    });
}
