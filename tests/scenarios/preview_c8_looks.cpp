// scratch (never merged): pictures of the preview world from cameras given in RAYLIBGAME_C8_LOOKS="name,ex,ey,ez,lx,ly,lz;..."
#include "scenario.h"
#include "bakedpreview.h"
#include "player.h"
#include "world.h"
#include <raymath.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace {
struct Cam { std::string name; double e[3], l[3]; };
}

SCENARIO("preview/c8looks") {
    s.tags = { "preview", "local" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day", "--no-hud", "--preview-no-trees" };
    s.timeout = 1800.0;
    s.needsRender = true;
    static std::vector<Cam> cams;
    cams.clear();
    const char* v = getenv("RAYLIBGAME_C8_LOOKS");
    for (std::string all = v ? v : ""; !all.empty();) {
        const size_t at = all.find(';');
        const std::string one = all.substr(0, at);
        all = at == std::string::npos ? "" : all.substr(at + 1);
        char n[64]; Cam c;
        if (sscanf(one.c_str(), "%63[^,],%lf,%lf,%lf,%lf,%lf,%lf", n, &c.e[0], &c.e[1], &c.e[2], &c.l[0], &c.l[1], &c.l[2]) == 7) { c.name = n; cams.push_back(c); }
    }
    s.step("settle", 300.0, [](ScenarioCtx& c) { return !c.field->preview || (c.T >= 2.0 && WorldIdle()); });
    for (size_t i = 0; i < cams.size(); ++i)
        s.step("look " + cams[i].name, 200.0, [i](ScenarioCtx& c) {
            if (!c.field->preview) { c.skip("no file"); return true; }
            const Cam& k = cams[i];
            const auto local = [&](const double* p) { return Vector3Scale(c.field->preview->toDir(p[0], p[1], c.field->radius), c.field->radius + (float)p[2]); };
            static int frames = 0;
            static size_t placed = (size_t)-1;
            if (placed != i) { placed = i; frames = 0; }
            { static bool first; if (frames == 0) { first = true; } if (first) { player.placeAt(c.world, *c.body, c.body->toWorld(local(k.e))); first = false; } }
            player.position = c.world.renderOrigin + c.body->toWorld(local(k.e)); player.velocity = {}; // held in the air, without a loading screen each frame
            player.flyMode = true;
            const Vector3 eye = Vector3Add(c.body->toLocalD(player.position).toFloat(), Vector3Scale(Vector3Normalize(c.body->toLocalD(player.position).toFloat()), player.eyeHeight));
            player.forward = c.body->dirToWorld(Vector3Normalize(Vector3Subtract(local(k.l), eye)));
            if (++frames < 300 || c.t < 8.0 || !WorldIdle()) return false;
            c.grab(k.name.c_str());
            const Vector3 p = c.body->toLocalD(player.position).toFloat(); double x, y; c.field->preview->toStack(Vector3Normalize(p), c.field->radius, x, y);
            printf("c8: %s taken; feet %.0f %.0f %.1f, wanted %.0f %.0f %.1f, t %.1f frames %d\n", k.name.c_str(), x, y, Vector3Length(p) - c.field->radius, k.e[0], k.e[1], k.e[2], c.t, frames);
            return true;
        });
}
