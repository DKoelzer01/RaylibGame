// tmp probe (#6014): what the window's fall sheets reach, build by build, after a teleport to the real fall. Not for a PR.
#include "scenario.h"
#include "fallstrands.h"
#include "s0surface.h"
#include "s0world.h"
#include "voxel.h"
#include "waterfalls.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <string>

namespace {
constexpr Vector3 kSpawn = { -0.0217068f, 0.3338621f, 0.9423720f }, kToward = { -0.0222400f, 0.3338621f, 0.9423595f };
uint64_t lastSerial = 0;
int builds = 0;
long long first = -1, printed = -1000;
void At(ScenarioCtx& c) {
    const Vector3 d = Vector3Normalize(kSpawn), t = Vector3Normalize(kToward);
    const float r = c.field->radius;
    c.camera(Vector3Scale(d, r + c.field->elevation(d) + 16.0f), Vector3Scale(t, r + c.field->elevation(t) + 1.0f), d);
}
}

SCENARIO("world/s0-probe-foot") {
    s.tags = { "world" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_FALLS_DRAW", "1" } };
    s.timeout = 900.0;
    s.needsRender = true;
    s.step("teleport", 60.0, [](ScenarioCtx& c) {
        At(c);
        if (c.t < 3.0) return false;
        s0world::SetMaker(s0world::PlanetMaker());
        return true;
    });
    s.step("watch", 600.0, [](ScenarioCtx& c) {
        At(c);
        const s0world::World* w = s0world::Active();
        const s0surface::Falls f = s0surface::WindowFalls();
        if (!w || !w->view().now || !f.sheets) return false;
        const s0snap::Snapshot& now = *w->view().now;
        if (first < 0) first = now.tick;
        const long long age = now.tick - first;
        if (f.serial != lastSerial && (builds < 12 || age - printed >= 80)) {
            lastSerial = f.serial;
            printed = age;
            ++builds;
            int wet = 0;
            for (const s0snap::Drop& d : now.drop) wet += d.q > 0 && d.lipDepthM > 0;
            c.note(TextFormat("build %d age %lld tick %lld ease %.2f: %zu sheets, %d wet drops", builds, age, (long long)now.tick,
                              s0surface::Window().ease, f.sheets->size(), wet));
            int n = 0;
            for (const fallstrands::Sheet& sh : *f.sheets) {
                if (n++ >= 6) break;
                const int i = sh.lipColumn[0].first, j = sh.lipColumn[0].second;
                for (const s0snap::Drop& d : now.drop) {
                    if (d.i != i || d.j != j || d.face != sh.face) continue;
                    std::string line = TextFormat("  sheet faces %d lip(%d,%d) face %d lips %zu: lipZ %.2f foot.z %.2f drop %.2f; landM %.2f q %.3f; beyond",
                                                  sh.faces, i, j, sh.face, sh.lips.size(), d.lipBedM + d.lipDepthM, sh.foot.z, sh.dropM, d.landM, d.q);
                    const int dx = (int)d.li - i, dy = (int)d.lj - j;
                    for (int k = 0; k <= 5; ++k) {
                        const int ci = d.li + dx * k, cj = d.lj + dy * k;
                        if (ci < 0 || cj < 0 || ci >= now.nx || cj >= now.ny) break;
                        const s0snap::Column& col = now.at(ci, cj);
                        line += TextFormat(" [bed %.2f d %.2f]", col.bedM, col.depthM);
                    }
                    c.note(line);
                }
            }
        }
        if (age < 1600) return false;
        s0world::SetMaker(nullptr);
        return true;
    });
}
