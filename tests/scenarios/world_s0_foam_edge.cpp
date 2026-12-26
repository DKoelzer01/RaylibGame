// tmp branch only (#6036): a natural river where the S0 window ends, pictures with the foam rules off / today / v6.
#include "scenario.h"
#include "player.h"
#include "s0terrain.h"
#include "s0world.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <memory>
#include <vector>
#include "water_foam_matrix.h"

namespace {

struct Point { Vector3 dir{}, side{}; float half = 0, level = 0; };

std::vector<Point> Path(const ScenarioCtx& c) { // every metre, downstream, from 72 m above the S0 test fall
    const PlanetField& f = *c.field;
    const RiverNetwork* net = f.rivers();
    Vector3 at = s0terrain::DirAt(0.0f, 0.0f, f.radius);
    auto step = [&](float m) {
        const RiverNetwork::Hit h = net->nearest(at, 60.0f);
        if (h.found) at = Vector3Normalize(Vector3Add(at, Vector3Scale(h.down, m / f.radius)));
        return h;
    };
    for (int m = 0; m < 72; ++m) step(-1.0f);
    std::vector<Point> path;
    for (int m = 0; m <= 300; ++m) {
        const RiverNetwork::Hit h = net->nearest(at, 60.0f);
        path.push_back({ at, Vector3Normalize(Vector3CrossProduct(at, h.down)), h.halfWidth, h.level });
        step(1.0f);
    }
    return path;
}

Vector3 Over(const ScenarioCtx& c, const Point& p, float off, float up) { // over the water or the ground, the higher
    const float R = c.field->radius;
    const Vector3 d = Vector3Normalize(Vector3Add(p.dir, Vector3Scale(p.side, off / R)));
    return Vector3Scale(d, R + std::max(c.field->elevation(d), p.level) + up);
}

} // namespace

SCENARIO("world/foam-edge") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    s.args = { "--day", "--no-hud", "--window", "1280", "720", "--native-window" };
    s.timeout = 850.0;
    s.record = false;
    s.needsRender = true;
    auto path = std::make_shared<std::vector<Point>>();
    s.step("at the river", 400.0, [path](ScenarioCtx& c) {
        if (path->empty()) {
            *path = Path(c);
            const Point& p = (*path)[12];
            player.placeAt(c.world, *c.body, c.body->toWorld(Over(c, p, p.half + 3.0f, 0.5f)));
            gScenarioCamera = true;
        }
        const Point& p = (*path)[12];
        const Vector3 feet = Over(c, p, p.half + 3.0f, 0.5f);
        player.flyMode = true;
        player.position = c.body->toWorldD(DVec3(feet));
        player.velocity = c.body->surfaceVelocity(c.body->toWorld(feet));
        c.camera(Over(c, p, p.half + 3.0f, 3.0f), Over(c, (*path)[40], 0.0f, 0.0f), Vector3Normalize(p.dir));
        c.waitingForWall("the ground and S0");
        const s0world::World* w = s0world::Active();
        s0world::Cover cover;
        return c.t > 2.0 && WorldIdle() && w && w->view().now && w->view().now->tick >= 1600 && s0world::CoverNow(*c.body, cover);
    });
    auto m = std::make_shared<foam::Matrix>();
    m->scene = "edge";
    s.step("pictures", 800.0, [path, m](ScenarioCtx& c) {
        if (m->cams.empty()) {
            s0world::Cover cover;
            if (!c.check("the window covers", s0world::CoverNow(*c.body, cover))) return true;
            const s0world::View v = s0world::Active()->view();
            const float R = cover.anchor.radius;
            auto column = [&](Vector3 d, float& x, float& y) {
                const float k = R / Vector3DotProduct(d, cover.anchor.up);
                x = Vector3DotProduct(d, cover.anchor.east) * k + 0.5f * cover.regionNx;
                y = Vector3DotProduct(d, cover.anchor.north) * k + 0.5f * cover.regionNy;
            };
            size_t edge = 0;
            for (size_t s = 12; s < path->size(); ++s) {
                float x, y;
                column((*path)[s].dir, x, y);
                if (x < cover.x0 || x >= cover.x1 || y < cover.y0 || y >= cover.y1) { edge = s; break; }
                const int i = (int)x - v.originX, j = (int)y - v.originY;
                if (s % 8 == 0 && i >= 0 && j >= 0 && i < v.now->nx && j < v.now->ny) {
                    const s0snap::Column& col = v.now->at(i, j);
                    char t[160];
                    snprintf(t, sizeof t, "s %zu: S0 depth %.2f m, speed %.2f m/s, half width %.1f", s, col.depthM, std::hypot(col.velX, col.velY), (*path)[s].half);
                    c.note(t);
                }
            }
            if (!c.check("the river leaves the window", edge > 40 && edge + 30 < path->size(), std::to_string(edge))) return true;
            c.note("the window ends at path metre " + std::to_string(edge));
            const Point &in = (*path)[edge - 14], &at = (*path)[edge], &out = (*path)[edge + 14];
            const Vector3 up = Vector3Normalize(at.dir);
            m->cams.push_back({ "walkin", Over(c, in, in.half * 0.8f, 1.7f), Over(c, (*path)[edge + 4], 0.0f, 0.0f), up });
            m->cams.push_back({ "walkout", Over(c, out, out.half * 0.8f, 1.7f), Over(c, (*path)[edge - 4], 0.0f, 0.0f), up });
            m->cams.push_back({ "above", Over(c, (*path)[edge - 6], 0.0f, 30.0f), Over(c, at, 0.0f, 0.0f), up });
        }
        return foam::Step(c, *m);
    });
}
