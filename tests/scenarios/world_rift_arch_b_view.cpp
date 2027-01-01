// world/rift-arch-b-view (#3859): the grey box of the large rift arch at Terra's first rift end (seed 42), with a
// 1.75 m brick marker (player-sized) beside it, seen close from the front and back, at 45 degrees, and from 50 m.
// Run with --scenario-no-record and the recorder's own flags; the recording starts on cue.
#include "scenario.h"
#include "player.h"
#include "plots.h"
#include "structures.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
struct State { bool any = false; Vector3 at{}, start{}, middle{}, face{}, ground{}; RiftArch arch; } S;

Vector3 Ground(const ScenarioCtx& c, Vector3 near, float height) {
    const Vector3 d = Vector3Normalize(near);
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + height);
}
// How far the ground between the arch and a viewer at `dist` m on `face` rises over the straight line to the arch's
// middle (m): the side with less of it shows more of the arch.
float Blocked(const ScenarioCtx& c, Vector3 face, float dist) {
    const Vector3 eye = Ground(c, Vector3Add(S.ground, Vector3Scale(face, dist)), 1.7f);
    float worst = -1e9f;
    for (int i = 1; i < 40; ++i) {
        const Vector3 p = Vector3Lerp(eye, S.middle, (float)i / 40.0f);
        const Vector3 d = Vector3Normalize(p);
        worst = std::max(worst, c.field->radius + c.field->elevation(d) - Vector3Length(p));
    }
    return worst;
}
void Look(ScenarioCtx& c, float dist, float side, float lift = 0.0f) {
    const Vector3 up = Vector3Normalize(S.ground);
    const Vector3 perp = Vector3Normalize(Vector3CrossProduct(S.face, up));
    const Vector3 at = Vector3Add(Vector3Add(S.ground, Vector3Scale(S.face, dist)), Vector3Scale(perp, dist * side));
    const Vector3 eye = Ground(c, at, 1.7f + lift);
    c.camera(eye, S.middle, Vector3Normalize(eye));
}
}

SCENARIO("world/rift-arch-b-view") {
    s.tags = { "visual", "structures" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day", "--record-on-cue", "--sun-elev", "1" };
    s.env = { { "RAYLIBGAME_RIFT_ARCH", "rift_b" }, { "RAYLIBGAME_RIFT_ARCH_DUSK", "1" } };
    s.timeout = 600.0;
    s.needsRender = true;

    s.step("flown to the first rift end", 300.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and the ground at the rift built");
        if (c.T < 1.0) return false;
        static bool flown = false;
        if (!flown) {
            flown = true;
            S.any = Structures_TestRiftEnd(*c.body, 0, S.at, S.start);
            if (!c.check("Terra has a rift end", S.any)) { c.fail("no rift end"); return true; }
        }
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(Vector3Normalize(S.at), { 0, 1, 0 }));
        c.camera(Ground(c, Vector3Add(S.at, Vector3Scale(side, 20.0f)), 3.0f), S.at, Vector3Normalize(S.at));
        return c.t > 2.0 && WorldIdle();
    });
    s.step("the arch built and filled", 180.0, [](ScenarioCtx& c) {
        if (!S.any) return true;
        // The world builds sites only round a player on foot.
        static bool down = false, filled = false;
        if (!down) {
            down = true;
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(Vector3Normalize(S.at), { 0, 1, 0 }));
            player.flyMode = false;
            player.placeAt(c.world, *c.body, c.body->toWorld(Ground(c, Vector3Add(S.at, Vector3Scale(side, 20.0f)), 1.0f)));
        }
        Structures_RiftArch(*c.body, S.start, 0, S.arch);
        c.waitingFor(TextFormat("the arch built (skip '%s')", Structures_LastSkip()));
        if (!S.arch.plot || !c.body->plots || Structures_JobsPending() > 0) return false;
        Plot* plot = c.body->plots->byId(S.arch.plot);
        if (!plot) return false;
        if (!filled) {
            filled = true;
            Structures_TestFillRift(*c.body, S.start, 0);
            Structures_RiftArch(*c.body, S.start, 0, S.arch);
            int right = 0;
            Int3 lo{ 1 << 20, 1 << 20, 1 << 20 }, hi{ -(1 << 20), -(1 << 20), -(1 << 20) };
            for (const RiftPiece& rp : S.arch.pieces) {
                right += rp.state == RiftCell::Right ? 1 : 0;
                const Int3 o = rp.part.origin;
                lo = { std::min(lo.x, o.x), std::min(lo.y, o.y), std::min(lo.z, o.z) };
                hi = { std::max(hi.x, o.x), std::max(hi.y, o.y), std::max(hi.z, o.z) };
            }
            c.eq("pieces standing", right, (int)S.arch.pieces.size());
            const bool alongX = hi.x - lo.x >= hi.z - lo.z;
            const Vector3 mid{ (lo.x + hi.x + 1) * 0.5f * kCellSize, (lo.y + hi.y + 1) * 0.5f * kCellSize, (lo.z + hi.z + 1) * 0.5f * kCellSize };
            S.middle = plot->toBody(mid);
            S.ground = S.arch.ground;
            S.face = alongX ? plot->north : plot->east;
            // The marker: 1.75 m of red brick, 2 m beside a pier.
            const int u = (alongX ? hi.x : hi.z) + 5, w = alongX ? (lo.z + hi.z) / 2 : (lo.x + hi.x) / 2;
            const Int3 base = alongX ? Int3{ u, 0, w } : Int3{ w, 0, u };
            const Vector3 foot = plot->toBody({ (base.x + 0.5f) * kCellSize, 0.0f, (base.z + 0.5f) * kCellSize });
            const Vector3 d = Vector3Normalize(foot);
            const int y0 = (int)floorf(plot->toPlot(Vector3Scale(d, c.field->radius + c.field->elevation(d))).y / kCellSize + 0.5f);
            int placed = 0;
            const uint8_t brick = (uint8_t)BuildMaterialForItem("brick");
            for (int i = 0; i < 3; ++i) placed += plot->place({ PartType::Cube, { base.x, y0 + i, base.z }, 0, brick }) >= 0;
            placed += plot->place({ PartType::Slab, { base.x, y0 + 3, base.z }, 0, brick }) >= 0;
            c.eq("marker parts", placed, 4);
            const float a = Blocked(c, S.face, 200.0f) + Blocked(c, S.face, 50.0f);
            const float b = Blocked(c, Vector3Negate(S.face), 200.0f) + Blocked(c, Vector3Negate(S.face), 50.0f);
            if (b < a) S.face = Vector3Negate(S.face);
            c.note(TextFormat("ground over the sight line at 200 m on the chosen side: %.1f m", Blocked(c, S.face, 200.0f)));
        }
        Look(c, 10.0f, 0.0f);
        if (c.t <= 3.0 || !WorldIdle()) return false;
        // The sun direction is in world axes, the arch's ground in the body's.
        const Vector3 up = c.body->dirToWorld(Vector3Normalize(S.ground));
        const float sine = std::clamp(Vector3DotProduct(Vector3Normalize(c.world.sunDirection), up), -1.0f, 1.0f);
        const float measured = asinf(sine) * RAD2DEG;
        c.note(TextFormat("sun elevation at the arch: %.2f deg (requested 1)", measured));
        c.check("sun elevation at the arch within 0.5 deg of 1", fabsf(measured - 1.0f) <= 0.5f, TextFormat("measured %.2f deg", measured));
        return true;
    });
    // Front and back close-ups, a 45-degree view, and one from 50 m (the old 200 m back view was hidden by a rock).
    struct View { const char* label; float dist; float side; const char* grab; };
    for (const View v : { View{ "the front, close", 10.0f, 0.0f, "arch-b-front-10m" },
                          View{ "behind, close", -10.0f, 0.0f, "arch-b-back-10m" },
                          View{ "at 45 degrees", 15.0f, 1.0f, "arch-b-45deg" },
                          View{ "the front, 50 m", 50.0f, 0.0f, "arch-b-front-50m" },
                          View{ "the front, 200 m", 200.0f, 0.0f, "arch-b-front-200m" } }) {
        s.step(TextFormat("seen from %s", v.label), 120.0, [v](ScenarioCtx& c) {
            if (!S.any) return true;
            const float blocked = v.dist == 200.0f ? Blocked(c, S.face, 200.0f) : 0.0f;
            Look(c, v.dist, v.side, blocked > 0.0f ? blocked + 0.5f : 0.0f);
            static double since = -1.0;
            static const char* now = "";
            if (now != v.grab) { now = v.grab; since = -1.0; }
            if (since < 0.0) {
                if (c.t < 3.0 || !WorldIdle()) return false;
                since = c.t;
                c.cue();
            }
            if (c.t < since + 4.0) return false;
            c.grab(v.grab);
            return true;
        });
    }
}
