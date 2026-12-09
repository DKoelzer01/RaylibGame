// visual/free-objects (#3289 P7): free-placed objects drawn. One of each catalog kind (crate, barrel, lantern, candle, table,
// book pile) on its own stone block, each at another yaw, added with Plot::addFree (no placement tool yet, P8). In the
// sandbox by day; the camera looks down at the row from the open side. Checks: every kind meshed and drawn in the lit pass
// and the near shadow cascade; a plot with no free objects draws none. Then a light check: 1,000 crates added, frame time
// with and without them (metrics; -O1 agent builds give indicative numbers only).
// Shots: free_objects (front), free_objects_side.
#include "scenario.h"
#include "freecatalog.h"
#include "freegeom.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <chrono>
#include <cmath>

namespace {
Plot* plot = nullptr;
FreeDrawStats before;
int kinds = 0;
double frameMs[2] = { 0.0, 0.0 };
long frames0 = 0;
std::chrono::steady_clock::time_point wall0;
FreeDrawStats bench0;

void Front(ScenarioCtx& c) { c.camera(plot->toBody({ 4.4f, 3.4f, 7.2f }), plot->toBody({ 4.4f, 1.0f, 0.5f }), plot->up); }
void Side(ScenarioCtx& c) { c.camera(plot->toBody({ -2.2f, 2.2f, 3.2f }), plot->toBody({ 3.0f, 1.1f, 0.5f }), plot->up); }
void Wide(ScenarioCtx& c) { c.camera(plot->toBody({ 9.5f, 7.0f, 8.0f }), plot->toBody({ 9.5f, 0.5f, -7.0f }), plot->up); }

FreeObj Obj(int kind, Vector3 centre, float yawDeg, Int3 anchor) {
    FreeObj o;
    o.kind = (uint16_t)kind;
    o.pos[0] = (int32_t)lroundf(centre.x * 128.0f);
    o.pos[1] = (int32_t)lroundf(centre.y * 128.0f);
    o.pos[2] = (int32_t)lroundf(centre.z * 128.0f);
    const float h = 0.5f * yawDeg * DEG2RAD;
    const float q[4] = { 0.0f, sinf(h), 0.0f, cosf(h) };
    FreeRot_Encode(q, o.rot);
    o.anchor = anchor;
    return o;
}

// A frame-time window: call with start = true once, then each frame until it returns true (n frames done).
bool Window(ScenarioCtx& c, bool start, int n, double& outMs) {
    // wall-clock: frame time is what this light check measures; the frames' count, not the clock, ends the window.
    if (start) { frames0 = c.frame; wall0 = std::chrono::steady_clock::now(); return false; }
    if (c.frame - frames0 < n) return false;
    outMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - wall0).count() / (double)(c.frame - frames0); // wall-clock: a frame-time metric
    return true;
}
}

SCENARIO("visual/free-objects") {
    s.tags = { "visual", "build", "free-objects" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 120.0;
    s.needsRender = true;
    s.step("six stone blocks and one free object of each kind on them", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        kinds = FreeCatalog_Count();
        c.eq("six free kinds in the catalog", kinds, 6);
        const int stone = BuildMaterialForItem("stone_brick");
        before = FreeDraw_Stats();
        for (int k = 0; k < kinds; ++k) {
            // A 1 m block (2 x 2 x 2 cells) at x 3k: its top is y 1 m, its centre x (3k + 1) * 0.5 m, z 0.5 m.
            const bool placed = plot->place(Part{ PartType::Block, { 3 * k, 0, 0 }, 0, (uint8_t)std::max(0, stone) }) >= 0;
            c.check(TextFormat("block %d placed", k), placed && plot->partAt({ 3 * k + 1, 1, 1 }) >= 0);
        }
        Front(c);
        return true;
    });
    s.step("a plot with no free objects draws none", 5.0, [](ScenarioCtx& c) {
        Front(c);
        c.waitingFor("0.5 s of frames");
        if (c.t < 0.5) return false;
        const FreeDrawStats& st = FreeDraw_Stats();
        c.eq("no free draws without free objects", (double)(st.drawCalls - before.drawCalls + st.depthCalls - before.depthCalls), 0.0);
        before = st;
        for (int k = 0; k < kinds; ++k) {
            const FreeKind* fk = FreeCatalog_Get(k);
            if (!fk) continue;
            const Vector3 centre = { (3 * k + 1) * 0.5f, 1.0f + 0.5f * fk->box[1], 0.5f };
            plot->addFree(Obj(k, centre, 20.0f + 25.0f * (float)k, { 3 * k, 1, 0 }));
        }
        c.eq("six free objects on the plot", (double)plot->freeObjs.size(), 6.0);
        return true;
    });
    s.step("drawn, lit and shadowed: front", 10.0, [](ScenarioCtx& c) {
        Front(c);
        c.waitingFor("1 s for the meshes and the light");
        if (c.t < 1.0) return false;
        const FreeDrawStats& st = FreeDraw_Stats();
        c.eq("one rebuild for the six", (double)(st.rebuilds - before.rebuilds), 1.0);
        c.eq("six objects meshed", (double)(st.objectsBuilt - before.objectsBuilt), 6.0);
        c.gt("lit-pass draws", (double)(st.drawCalls - before.drawCalls), 10.0);
        c.gt("near-cascade shadow draws", (double)(st.depthCalls - before.depthCalls), 10.0);
        c.note(TextFormat("free mesh build %.3f ms for %lld objects", st.buildMs - before.buildMs, st.objectsBuilt - before.objectsBuilt));
        c.shot("free_objects", 100.0);
        Side(c);
        return true;
    });
    s.step("side", 5.0, [](ScenarioCtx& c) {
        Side(c);
        c.waitingFor("0.5 s at the side");
        if (c.t < 0.5) return false;
        c.shot("free_objects_side", 100.0);
        Wide(c);
        return true;
    });
    // The light check: frames with the six objects (the baseline), then with 1,000 crates more in view.
    s.step("frame time with six objects", 15.0, [](ScenarioCtx& c) {
        static bool started = false;
        Wide(c);
        c.waitingFor("120 frames");
        if (!started) { started = true; Window(c, true, 120, frameMs[0]); return false; }
        return Window(c, false, 120, frameMs[0]);
    });
    s.step("1,000 crates added", 10.0, [](ScenarioCtx& c) {
        Wide(c);
        const FreeKind* crate = FreeCatalog_Get(FreeCatalog_Find("crate"));
        if (!c.check("the crate kind exists", crate != nullptr)) return true;
        // A 40 x 25 grid behind the row, 0.8 m apart, resting on the ground plane of the plot (y = half the crate).
        for (int i = 0; i < 1000; ++i)
            plot->addFree(Obj(FreeCatalog_Find("crate"), { -6.0f + 0.8f * (float)(i % 40), 0.5f * crate->box[1], -2.0f - 0.8f * (float)(i / 40) },
                              (float)(i * 37 % 90), { 0, 0, 0 }));
        bench0 = FreeDraw_Stats();
        Wide(c);
        return true;
    });
    s.step("frame time with 1,006 objects", 15.0, [](ScenarioCtx& c) {
        static int phase = 0;
        Wide(c);
        c.waitingFor("a settle frame, then 120 frames");
        if (phase == 0) { phase = 1; return false; } // the rebuild happens in this frame's draw
        if (phase == 1) { phase = 2; Window(c, true, 120, frameMs[1]); return false; }
        if (!Window(c, false, 120, frameMs[1])) return false;
        const FreeDrawStats& st = FreeDraw_Stats();
        c.eq("one rebuild for the 1,006", (double)(st.rebuilds - bench0.rebuilds), 1.0);
        c.metric("free_build_ms_1006", st.buildMs - bench0.buildMs, "ms");
        c.metric("free_draws_per_frame", (double)(st.drawCalls - bench0.drawCalls) / (double)std::max(1L, c.frame - frames0 + 1), "");
        c.metric("frame_ms_6_objects", frameMs[0], "ms");
        c.metric("frame_ms_1006_objects", frameMs[1], "ms");
        c.timingLt("1,000 crates add under 2 ms a frame", frameMs[1] - frameMs[0], 2.0);
        c.note(TextFormat("frame %.2f ms with 6 objects, %.2f ms with 1,006 (the same wide view); rebuild %.2f ms",
                          frameMs[0], frameMs[1], st.buildMs - bench0.buildMs));
        return true;
    });
}
