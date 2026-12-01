// visual/siphon-stream (#2772): magic sight shows mana flowing into a siphon. In the sandbox (night), on the ley node
// nearest the start, a siphon 4 m off the node; the camera 6 m off watches the path from the node's glow to the siphon.
// With sight off the path is dark; with sight on a line of motes in the node's colour runs along it, arcing up.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "magic.h"
#include "magicmachines.h"
#include "magicsight.h"
#include "manafield.h"
#include "playersession.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <vector>

namespace {
Plot* plot = nullptr;
Vector3 nodeGround{}, nodeUp{}, east{}, pathMid{}, eye{};
double lumOff = 0.0;

// Mean luminance (0..255) of the screen box round body-local `at`, `half` px each way.
double LumAround(ScenarioCtx& c, Vector3 at, int half) {
    const Vector2 s = GetWorldToScreen(c.body->toWorld(at), c.world.camera);
    Image im = LoadImageFromScreen();
    ImageFormat(&im, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    const Color* p = (const Color*)im.data;
    double sum = 0.0; int n = 0;
    for (int y = std::max(0, (int)s.y - half); y < std::min(im.height, (int)s.y + half); ++y)
        for (int x = std::max(0, (int)s.x - half); x < std::min(im.width, (int)s.x + half); ++x) { const Color k = p[y * im.width + x]; sum += 0.2126 * k.r + 0.7152 * k.g + 0.0722 * k.b; ++n; }
    UnloadImage(im);
    return n ? sum / n : 0.0;
}
void Watch(ScenarioCtx& c) {
    c.camera(eye, pathMid, nodeUp);
    Factory::Sync(c.world);
    MagicMachines_Update(c.world, c.T);
}
}

SCENARIO("visual/siphon-stream") {
    s.tags = { "visual", "magic", "machines" };
    s.world = ScenarioWorld::Sandbox;
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 120.0;
    s.step("a siphon 4 m off the nearest ley node", 15.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        const ManaField* f = Magic_Field(c.world);
        if (!c.check("the mana field (RAYLIBGAME_MAGIC)", f != nullptr)) return true;
        std::vector<ManaNode> nodes;
        const Vector3 start = c.spawnDirLocal();
        f->nodesNear(start, 3000.0f, nodes);
        if (!c.check("a node within 3 km of the start", !nodes.empty())) return true;
        const ManaNode* best = &nodes[0];
        for (const ManaNode& n : nodes) if (Vector3DotProduct(n.dir, start) > Vector3DotProduct(best->dir, start)) best = &n;
        nodeUp = best->dir;
        nodeGround = Vector3Scale(nodeUp, c.field->radius + c.field->elevation(nodeUp) + 0.05f);
        east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, nodeUp));
        terrainTool.creative = true;
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(nodeGround, 0.0f, true);
        if (!c.check("the siphon placed", BuildTool_Place(*c.body, *plot, { PartType::ManaSiphon, { 8, 0, 0 }, 0 }, false))) return true;
        Factory::Sync(c.world);
        // The path's middle: half way from the node's glow (1.5 m up) to the siphon (about 4 m east), raised by the arc.
        const Vector3 glow = Vector3Add(nodeGround, Vector3Scale(nodeUp, 1.5f));
        const Vector3 siphonTop = Vector3Add(plot->toBody({ 9 * kCellSize, 1 * kCellSize, 1 * kCellSize }), Vector3Scale(nodeUp, 0.5f));
        pathMid = Vector3Add(Vector3Scale(Vector3Add(glow, siphonTop), 0.5f), Vector3Scale(nodeUp, kSiphonArcM));
        const Vector3 north = Vector3Normalize(Vector3CrossProduct(nodeUp, east));
        eye = Vector3Add(pathMid, Vector3Add(Vector3Scale(north, -6.0f), Vector3Scale(nodeUp, 1.0f)));
        MagicSight_SetShown(LocalSession().magic, false);
        return true;
    });
    s.step("sight off", 20.0, [](ScenarioCtx& c) {
        Watch(c);
        c.waitingFor("the world idle round the node");
        if (c.t < 1.0 || !WorldIdle()) return false;
        lumOff = LumAround(c, pathMid, 80);
        c.metric("luminance on the path, sight off", lumOff, "/255", false);
        return true;
    });
    s.step("sight on: mana flows into the siphon", 6.0, [](ScenarioCtx& c) {
        Watch(c);
        MagicPlayerState& m = LocalSession().magic;
        if (!m.sight) MagicSight_Learn(m);
        m.pool = m.poolMax;
        MagicSight_SetShown(m, true);
        if (c.t < 1.0) return false;
        const double lumOn = LumAround(c, pathMid, 80);
        c.metric("luminance on the path, sight on", lumOn, "/255", false);
        c.gt("a stream is drawn", MagicMachines_StreamsDrawn(), 0.5);
        c.gt("the motes light the path", lumOn - lumOff, 1.0);
        return true;
    });
}
