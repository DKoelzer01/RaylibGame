// world/s0-window-walk-capture (#6077): one window move captured by walking, as world/s0-cost-window does on this branch.
// The same path along the natural river of census link 331417 (seed 42), at 5 m/s of sim. Recording starts on the first
// walk frame (--record-on-cue) and covers the walk until the first new window move (site->moves() past its
// walk-start value), then 2.0 sim s past it, at a fixed 1/60 s sim step.
#include "scenario.h"
#include "player.h"
#include "s0source.h"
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

s0world::Maker PlanetMaker() {
    return [](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
        const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
        return [pf, edits = body.edits, a](s0world::Region& out, std::string& why) {
            const s0source::Region reg = s0source::FitRegion(*pf, a.up, 1024, 1024);
            const auto src = s0source::Make(pf, edits, reg, &why);
            if (!src) return false;
            out.source = src; // the anchor's axes are the source's (s0terrain::FrameAt)
            out.cfg = reg.config();
            out.floorRadius = pf->radius + reg.floorM;
            return true;
        };
    };
}

// body-local point `off` m out from the river's middle at path metre s, up m over the ground there
Vector3 Beside(const ScenarioCtx& c, const Point& p, float off, float up) {
    const float R = c.field->radius;
    const Vector3 d = Vector3Normalize(Vector3Add(p.dir, Vector3Scale(p.side, off / R)));
    return Vector3Scale(d, R + c.field->elevation(d) + up);
}
const Point& At(const State& st, float s) { return st.path[(size_t)std::clamp((int)s, 0, (int)st.path.size() - 1)]; }

void MakePath(const ScenarioCtx& c, State& st) {
    const PlanetField& f = *c.field;
    const RiverNetwork* net = f.rivers();
    Vector3 at = s0terrain::DirAt(0.0f, 0.0f, f.radius);
    auto step = [&](float m) {
        const RiverNetwork::Hit h = net->nearest(at, 60.0f);
        if (h.found) at = Vector3Normalize(Vector3Add(at, Vector3Scale(h.down, m / f.radius)));
        return h;
    };
    for (int m = 0; m < (int)kBackM; ++m) step(-1.0f);
    for (int m = 0; m <= (int)kWalkM; ++m) {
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

// The walker stands on the bank at path metre s, the camera behind and above it.
void Stand(ScenarioCtx& c, State& st, float s, float end = kWalkM) {
    const Point& p = At(st, s);
    const Vector3 feet = Beside(c, p, p.half + kBankM, 0.5f);
    player.flyMode = true;
    player.position = c.body->toWorldD(DVec3(feet));
    player.velocity = c.body->surfaceVelocity(c.body->toWorld(feet));
    const Vector3 up = Vector3Normalize(feet);
    const Point& on = At(st, std::min(s + 6.0f, end));
    const Vector3 ahead = Beside(c, on, on.half, 0.0f);
    const Vector3 eye = Vector3Add(Beside(c, At(st, s - 4.0f), p.half + kBankM, 0.0f), Vector3Scale(up, 4.0f));
    c.world.camera.position = c.body->toWorld(eye);
    c.world.camera.target = c.body->toWorld(ahead);
    c.world.camera.up = c.body->dirToWorld(up);
    st.lastLocal = feet;
}

// Does S0 answer "water" at path metre s: just over the river bed (the spot's basin too) or just under its natural level?
void Sample(ScenarioCtx& c, State& st, float s) {
    const Point& p = At(st, s);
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
    auto st = std::make_shared<State>();
    s.step("at the river", 300.0, [st](ScenarioCtx& c) {
        if (!st->placed) {
            s0world::SetMaker(PlanetMaker());
            MakePath(c, *st);
            const Point& p = At(*st, 0.0f);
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
        (void)s0world::DiagTake(); // drain: only swaps from the walk count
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
            std::printf("window move at recorded frame %d (moves %d, sim %.2f s)\n", st->moveFrame, site->moves(), c.t);
        }
        if (st->moved && c.t - st->moveSim >= 2.0) { // 2.0 sim s past the first move, S0 still up
            c.check("a new window move during the walk", true, "moves0 " + std::to_string(st->moves0));
            c.check("recorded at least 3 s before the move", st->moveSim >= 3.0, "move at sim " + std::to_string(st->moveSim) + " s");
            gScenarioCamera = false;
            gFixedFrameTime = 1.0f / 60.0f;
            s0world::SetMaker(nullptr);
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
            gScenarioCamera = false;
            gFixedFrameTime = 1.0f / 60.0f;
            s0world::SetMaker(nullptr);
            return true;
        }
        return false;
    });
}
