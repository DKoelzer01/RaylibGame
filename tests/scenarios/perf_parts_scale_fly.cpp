// perf/parts-scale-fly (#3564): one plot filled with N parts (default 30000; RAYLIBGAME_PARTS_N), then the camera pulls
// straight back from over the plot to 1000 m and back: 600 frames, constant speed, always looking at the plot centre,
// above the roof line, in --day light. The capture shows the near/far part transition (far sections draw as solid-colour
// tiles, glass keeps its alpha): the recording starts at the flight (--record-on-cue + c.cue()). Reported only (perf
// tag); expectNoClip (#1442) fails the run if a frame has the camera inside solid ground.
#include "scenario.h"
#include "plots.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <memory>

namespace {
constexpr long kFlightFrames = 600;              // 300 out, 300 back (1/60 s frames)
constexpr float kNear = 12.0f, kFar = 1000.0f;   // m from the plot centre
struct St {
    long frames = 0; float maxD = 0.0f; int placed = 0, glass = 0;
    Vector3 center{}, up{}, north{};
};
St st;
}

SCENARIO("perf/parts-scale-fly") {
    s.tags = { "perf" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 180.0;
    s.args = { "--day", "--record-on-cue" }; // daylight (the bench day's sun); the recording starts at the flight
    s.expectNoClip = true;
    s.step("fill one plot", 60.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        int n = 30000;
        if (const char* e = getenv("RAYLIBGAME_PARTS_N")) n = std::max(100, atoi(e));
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 at = Vector3Scale(dir, c.field->radius + c.field->elevation(dir) + 0.05f);
        Plot* plot = c.body->plots->plotFor(at, 0.0f, true);
        const int W = (int)ceilf(sqrtf((float)n * 4.0f / 3.0f)), H = std::max(1, n / W); // a 4:3 plot
        for (int j = 0; j < H && st.placed < n; ++j)
            for (int i = 0; i < W && st.placed < n; ++i) {
                const uint8_t mat = (i < 3 || i >= W - 3 || j < 3 || j >= H - 3) ? 3 : 0; // glass border (kBuildMaterials 3)
                const PartType t = (mat == 0 && j % 10 == 3) ? PartType::Slope : PartType::Cube;
                if (plot->place({ t, { i, 0, j }, 0, mat }) >= 0) { ++st.placed; if (mat == 3) ++st.glass; }
            }
        c.metric("parts", (double)st.placed, "");
        c.metric("glass cells", (double)st.glass, "", false);
        c.check("the parts placed", st.placed >= n * 9 / 10, TextFormat("%d of %d", st.placed, n));
        st.center = plot->toBody(Vector3{ (float)(W * 0.25f), 1.0f, (float)(H * 0.25f) }); // the plot centre, body-local
        st.up = plot->up; st.north = plot->north;
        c.waitingFor("the plot's meshes build");
        return c.T > 3.0;
    });
    s.step("pull out to 1 km and back", 60.0, [](ScenarioCtx& c) {
        if (st.frames == 0) c.cue(); // the recording's first frame is the flight's first
        const float half = (float)kFlightFrames * 0.5f, ff = (float)st.frames;
        const float d = kNear + (kFar - kNear) * (ff <= half ? ff / half : ((float)kFlightFrames - ff) / half);
        const float h = 10.0f + 0.2f * d; // above the roof line, the pitch down over the plot
        st.maxD = std::max(st.maxD, d);
        c.camera(Vector3Add(st.center, Vector3Add(Vector3Scale(st.north, d), Vector3Scale(st.up, h))), st.center, st.up);
        if (++st.frames >= kFlightFrames) {
            c.eq("flight frames", (double)st.frames, (double)kFlightFrames);
            c.between("the pull-back reached about 1 km", (double)st.maxD, 950.0, 1050.0);
            return true;
        }
        c.waitingFor("the pull-back");
        return false;
    });
}
