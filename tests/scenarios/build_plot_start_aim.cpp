// build/plot-start-aim (#1771): a new plot takes its frame from the view; the next part joins it; a
// straight-down view keeps the cardinal frame. Deterministic since probe job 20261218-010831949-3161.
#include "scenario.h"
#include "buildtool.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <vector>
namespace {
Vector3 feet0{}, up{}, dirH{}, east0{};
std::vector<uint32_t> oldIds;
double n0 = 0.0;
Plot* plot1 = nullptr;
int phase = 0;
int idleWait = 0;
}
SCENARIO("build/plot-start-aim") {
    s.tags = { "world", "build" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 300.0;
    s.step("a new plot faces the view, 45 degrees off north", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.t < 0.05) { phase = 0; idleWait = 0; }
        if (c.t < 1.0) return false;
        if (!WorldIdle()) {
            if (++idleWait > 600) { // 600 frames at the fixed 1/60 s: a hard cap, never an unbounded wait
                c.check("the world went idle within 600 frames after 1 s of play", false);
                return true;
            }
            return false;
        }
        if (phase == 0) {
            terrainTool.creative = true;
            feet0 = c.body->toLocalD(player.position).toFloat();
            up = Vector3Normalize(feet0);
            east0 = Vector3CrossProduct({ 0, 1, 0 }, up);
            if (Vector3Length(east0) < 0.1f) east0 = { 1, 0, 0 };
            east0 = Vector3Normalize(east0);
            const Vector3 north0 = Vector3CrossProduct(up, east0);
            dirH = Vector3Normalize(Vector3Add(Vector3Scale(north0, 0.70710678f), Vector3Scale(east0, 0.70710678f)));
            if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
            n0 = (double)c.body->plots->plots.size();
            oldIds.clear();
            for (const auto& pl : c.body->plots->plots) oldIds.push_back(pl->id);
            c.camera(Vector3Add(feet0, Vector3Scale(up, 1.6f)), Vector3Add(feet0, Vector3Scale(dirH, 4.0f)), up);
            phase = 1;
            return false;
        }
        if (phase == 1) {
            buildTool.active = true; buildTool.orientManual = false; buildTool.part = (int)PartType::Cube;
            PlayerInput in; in.press(Act::Secondary); BuildTool_Update(c.world, in, true);
            plot1 = nullptr;
            for (const auto& pl : c.body->plots->plots)
                if (std::find(oldIds.begin(), oldIds.end(), pl->id) == oldIds.end()) { plot1 = pl.get(); break; }
            c.check("a new plot appeared", plot1 != nullptr);
            phase = 2;
            return false;
        }
        if (!plot1) return true;
        c.near("the new plot's north is the view heading", Vector3DotProduct(plot1->north, dirH), 1.0, 0.001);
        c.eq("the new plot holds the one cube", (double)plot1->partCount(), 1.0);
        c.eq("one plot more than at spawn", (double)c.body->plots->plots.size(), n0 + 1.0);
        return true;
    });
    s.step("the next part joins that plot", 20.0, [](ScenarioCtx& c) {
        if (c.t < 0.05) phase = 0;
        if (!plot1) { c.check("plot1 exists after step 1", false); return true; }
        const Vector3 site = Vector3Add(feet0, Vector3Scale(dirH, 4.0f));
        c.camera(Vector3Add(Vector3Add(site, Vector3Scale(east0, 2.5f)), Vector3Scale(up, 1.6f)),
                 Vector3Add(site, Vector3Scale(east0, 1.5f)), up);
        if (phase == 0) { phase = 1; return false; }
        buildTool.active = true; buildTool.orientManual = false; buildTool.part = (int)PartType::Cube;
        PlayerInput in; in.press(Act::Secondary); BuildTool_Update(c.world, in, true);
        c.eq("still one plot", (double)c.body->plots->plots.size(), n0 + 1.0);
        c.eq("the plot holds two cubes", (double)plot1->partCount(), 2.0);
        return true;
    });
    s.step("a straight-down view keeps the cardinal frame", 20.0, [](ScenarioCtx& c) {
        if (c.t < 0.05) phase = 0;
        if (!plot1) { c.check("plot1 exists after step 1", false); return true; }
        const Vector3 far = Vector3Add(feet0, Vector3Scale(dirH, 12.0f));
        const Vector3 eye = Vector3Add(far, Vector3Scale(up, 1.6f));
        c.camera(eye, Vector3Add(eye, Vector3Scale(up, -4.0f)), up);
        if (phase == 0) { phase = 1; return false; }
        buildTool.active = true; buildTool.orientManual = false; buildTool.part = (int)PartType::Cube;
        PlayerInput in; in.press(Act::Secondary); BuildTool_Update(c.world, in, true);
        Plot* plot2 = nullptr;
        for (const auto& pl : c.body->plots->plots)
            if (pl->id != plot1->id && std::find(oldIds.begin(), oldIds.end(), pl->id) == oldIds.end()) { plot2 = pl.get(); break; }
        c.check("a new plot appeared at the far straight-down aim", plot2 != nullptr);
        if (!plot2) return true;
        Vector3 e2 = Vector3CrossProduct({ 0, 1, 0 }, plot2->up);
        if (Vector3Length(e2) < 0.1f) e2 = { 1, 0, 0 };
        e2 = Vector3Normalize(e2);
        const Vector3 n2 = Vector3CrossProduct(plot2->up, e2);
        c.near("the far plot keeps the cardinal east", Vector3DotProduct(plot2->east, e2), 1.0, 0.001);
        c.near("the far plot keeps the cardinal north", Vector3DotProduct(plot2->north, n2), 1.0, 0.001);
        c.eq("two plots more than at spawn", (double)c.body->plots->plots.size(), n0 + 2.0);
        return true;
    });
    s.step("done", 2.0, [](ScenarioCtx&) { buildTool.active = false; return true; });
}
