// world/s0-window-walk-capture (#6077): what a player sees when the S0 water window moves while walking a river. The
// walker goes down the bank of the natural river of census link 331417 (seed 42) at 5 m/s of sim; the camera glides over
// the river behind the walker, looking downstream. Recording starts on the first walk frame (--record-on-cue) at a fixed
// 1/60 s sim step; the walk goes on for at least kRecordS and 2 s past the first new window move (site->moves() past its
// walk-start value). Nothing is torn down, so every recorded frame has S0. The game plugs in the planet's source itself.
#include "scenario.h"
#include "player.h"
#include "s0terrain.h"
#include "s0world.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

namespace {

constexpr float kBackM = 60.0f, kWalkM = 200.0f, kWalkMs = 5.0f; // the path starts kBackM upstream of the fall
constexpr float kBankM = 3.0f;                                   // the walker's distance from the river's edge
constexpr float kLeadM = 12.0f;                                  // path ahead of the walk's start, for the camera
constexpr float kRecordS = 20.5f;                                // sim s of walking at least (a GPU job records 20 s)

struct Point { Vector3 dir{}, side{}; float half = 0, level = 0; };
struct State {
    std::vector<Point> path; // every metre, downstream
    bool placed = false;
    int moves0 = -1;         // window moves before the walk
    Vector3 lastLocal{};     // body-local feet of the last Stand
    bool cued = false;       // the walk's first frame has run
    int samples = 0, wet = 0;
    int frames = 0;          // walk-step calls since the cue, i.e. recorded frames
    bool moved = false;      // site->moves() exceeded moves0 during the walk
    int moveFrame = 0;       // recorded frame number of the first such move
    double moveSim = 0.0;    // sim s (c.t) of the first such move
};

// body-local point `off` m out from the river's middle at path metre s, up m over the ground there
Vector3 Beside(const ScenarioCtx& c, const Point& p, float off, float up) {
    const float R = c.field->radius;
    const Vector3 d = Vector3Normalize(Vector3Add(p.dir, Vector3Scale(p.side, off / R)));
    return Vector3Scale(d, R + c.field->elevation(d) + up);
}
// The path at metre s (0: the walk's start), interpolated so nothing that follows it jumps.
Point At(const State& st, float s) {
    const float x = std::clamp(s + kLeadM, 0.0f, (float)st.path.size() - 1.0f);
    const size_t i = std::min((size_t)x, st.path.size() - 2);
    const float f = x - (float)i;
    const Point &a = st.path[i], &b = st.path[i + 1];
    Point p;
    p.dir = Vector3Normalize(Vector3Lerp(a.dir, b.dir, f));
    p.side = Vector3Normalize(Vector3Lerp(a.side, b.side, f));
    p.half = Lerp(a.half, b.half, f);
    p.level = Lerp(a.level, b.level, f);
    return p;
}
// The river's level (m above sea level) averaged over 8 m: a fall is a slope to the camera, not a step.
float Level(const State& st, float s) {
    float sum = 0.0f;
    for (int k = -4; k <= 4; ++k) sum += At(st, s + (float)k).level;
    return sum / 9.0f;
}

void MakePath(const ScenarioCtx& c, State& st) {
    const PlanetField& f = *c.field;
    const RiverNetwork* net = f.rivers();
    Vector3 at = s0terrain::DirAt(0.0f, 0.0f, f.radius);
    auto step = [&](float m) {
        const RiverNetwork::Hit h = net->nearest(at, 60.0f);
        if (h.found) at = Vector3Normalize(Vector3Add(at, Vector3Scale(h.down, m / f.radius)));
        return h;
    };
    for (int m = 0; m < (int)(kBackM + kLeadM); ++m) step(-1.0f);
    for (int m = 0; m <= (int)(kLeadM + kWalkM); ++m) {
        const RiverNetwork::Hit h = net->nearest(at, 60.0f);
        Point p;
        p.dir = at;
        p.side = Vector3Normalize(Vector3CrossProduct(at, h.down));
        p.half = h.halfWidth;
        p.level = h.level;
        st.path.push_back(p);
        step(1.0f);
    }
}

// The walker stands on the bank at path metre s. The camera is over the river behind the walker, 3 m above the water and
// any ground under its last few metres, looking downstream along the water.
void Stand(ScenarioCtx& c, State& st, float s) {
    const Point p = At(st, s);
    const Vector3 feet = Beside(c, p, p.half + kBankM, 0.5f);
    player.flyMode = true;
    player.position = c.body->toWorldD(DVec3(feet));
    player.velocity = c.body->surfaceVelocity(c.body->toWorld(feet));
    const float R = c.field->radius, back = s - 5.0f, on = s + 9.0f;
    float top = Level(st, back);
    for (int k = -3; k <= 3; ++k) top = std::max(top, c.field->elevation(At(st, back + (float)k).dir));
    const Vector3 eye = Vector3Scale(At(st, back).dir, R + top + 3.0f);
    const Vector3 ahead = Vector3Scale(At(st, on).dir, R + Level(st, on));
    c.world.camera.position = c.body->toWorld(eye);
    c.world.camera.target = c.body->toWorld(ahead);
    c.world.camera.up = c.body->dirToWorld(Vector3Normalize(eye));
    st.lastLocal = feet;
}

// Does S0 answer "water" at path metre s: just over the river bed (the spot's basin too) or just under its natural level?
void Sample(ScenarioCtx& c, State& st, float s) {
    const Point p = At(st, s);
    const float R = c.field->radius;
    ++st.samples;
    for (const float h : { c.field->elevation(p.dir) + 0.1f, p.level - 0.2f }) {
        s0spot::Sample smp;
        if (s0world::Query(*c.body, Vector3Scale(p.dir, R + h), smp) && smp.underwater) { ++st.wet; return; }
    }
}

} // namespace

SCENARIO("world/s0-window-walk-capture") {
    s.tags = { "world", "water", "s0cost" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 900.0;
    s.needsRender = true;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    s.args = { "--record-on-cue" };
    s.expectNoClip = true; // a picture from inside the ground shows nothing
    auto st = std::make_shared<State>();
    s.step("at the river", 300.0, [st](ScenarioCtx& c) {
        if (!st->placed) {
            MakePath(c, *st);
            const Point p = At(*st, 0.0f);
            player.placeAt(c.world, *c.body, c.body->toWorld(Beside(c, p, p.half + kBankM, 0.5f)));
            gScenarioCamera = true;
            st->placed = true;
        }
        Stand(c, *st, 0.0f);
        c.waitingForWall("the ground and S0");
        const s0world::World* w = s0world::Active();
        if (!(c.t > 2.0 && WorldIdle() && w && w->view().now && w->view().now->tick >= 200)) return false;
        st->samples = st->wet = 0;
        for (float m = 0.0f; m <= kWalkM; m += 5.0f) Sample(c, *st, m);
        if (st->wet <= 0 && c.wall <= 240.0) return false;
        if (st->wet <= 0) {
            const s0world::World* w3 = s0world::Active();
            const s0sites::Site* site3 = w3 ? w3->site() : nullptr;
            const std::string detail = "view tick " + std::to_string(w3 && w3->view().now ? (long long)w3->view().now->tick : -1LL)
                + ", wet " + std::to_string(st->wet) + "/" + std::to_string(st->samples)
                + ", site moves " + std::to_string(site3 ? site3->moves() : -1)
                + ", view originX " + std::to_string(w3 ? w3->view().originX : 0.0)
                + ", originY " + std::to_string(w3 ? w3->view().originY : 0.0);
            c.check("wet loaded window before walking", false, detail);
        }
        s0world::Wait();
        const s0world::World* w2 = s0world::Active();
        const s0sites::Site* site = w2 ? w2->site() : nullptr;
        st->moves0 = site ? site->moves() : -1;
        return true;
    });
    s.step("walk the bank", 300.0, [st](ScenarioCtx& c) {
        if (!st->cued) { // first frame: steady sim step, and recording from here on
            gFixedFrameTime = 1.0f / 60.0f;
            c.cue();
            st->cued = true;
        }
        ++st->frames;
        const float m = (float)c.t * kWalkMs; // sim seconds: the step deadline is sim time, so this tracks it
        Stand(c, *st, std::min(m, kWalkM));
        const s0world::World* w = s0world::Active();
        const s0sites::Site* site = w ? w->site() : nullptr;
        if (site && !st->moved && site->moves() > st->moves0) { // a new move, not the initial build's late line
            st->moved = true;
            st->moveFrame = st->frames;
            st->moveSim = c.t;
            std::printf("window move at recorded frame %d (moves %d, sim %.2f s); a capture keeping every Nth render frame has it at frame %d/N\n",
                        st->moveFrame, site->moves(), c.t, st->moveFrame);
        }
        if (st->moved && c.t >= std::max(st->moveSim + 2.0, (double)kRecordS)) { // the camera and S0 stay as they are
            c.check("a new window move during the walk", true, "moves0 " + std::to_string(st->moves0));
            c.check("recorded at least 3 s before the move", st->moveSim >= 3.0, "move at sim " + std::to_string(st->moveSim) + " s");
            return true;
        }
        if (m >= kWalkM) { // walked the whole path with no swap
            float offset = 0.0f;
            const s0world::World* w = s0world::Active();
            if (w && w->view().now) {
                const s0world::View& v = w->view();
                const s0world::Anchor& a = v.anchor;
                const float cx = (float)(v.originX + v.window / 2), cy = (float)(v.originY + v.window / 2);
                const Vector3 centreDir = Vector3Normalize(Vector3Add(Vector3Add(a.up, Vector3Scale(a.east, cx / a.radius)),
                                                                      Vector3Scale(a.north, cy / a.radius)));
                offset = Vector3Length(Vector3Subtract(Vector3Normalize(st->lastLocal), centreDir)) * a.radius;
            }
            s0world::Wait();
            const s0world::World* w2 = s0world::Active();
            const s0sites::Site* site = w2 ? w2->site() : nullptr;
            const std::string detail = "site " + std::string(site ? "not null" : "null") + ", site->moves() "
                + std::to_string(site ? site->moves() : -1) + ", moves0 " + std::to_string(st->moves0)
                + ", offset from window centre " + std::to_string(offset) + " m"
                + ", recorded frames " + std::to_string(st->frames) + ", sim " + std::to_string(c.t) + " s";
            c.check("a new window move during the walk", false, detail);
            return true;
        }
        return false;
    });
}
